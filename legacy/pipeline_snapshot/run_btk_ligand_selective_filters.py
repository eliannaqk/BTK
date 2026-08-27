#!/usr/bin/env python3
"""
BTK ligand-selective nanobody filtering pipeline.

Six-stage filter replacing the generic competition-based flow:
  stage0_basic          – merge manifest + holo metrics, min holo iPTM
  stage1_confident      – interface pLDDT / H3 pLDDT thresholds
  stage2_hotspots       – hotspot contact count from holo metrics
  stage3_ligand_sel     – join differential results, filter on pass_ligand_selective
  stage4_diverse        – sequence clustering at 99% identity
  stage5_developability – N-glyco, deamidation, extra Cys, charge checks
"""
from __future__ import annotations

import argparse
import json
from pathlib import Path
from typing import Dict, List, Optional, Sequence, Tuple

import numpy as np
import pandas as pd


def parse_args(argv: Optional[Sequence[str]] = None) -> argparse.Namespace:
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--manifest", type=Path, required=True, help="Round manifest CSV with design_id and binder_seq.")
    p.add_argument("--holo-metrics", type=Path, required=True, help="Holo AF3 metrics CSV.")
    p.add_argument("--differential", type=Path, required=True, help="Differential (ligand selectivity) CSV.")
    p.add_argument("--out-dir", type=Path, required=True, help="Directory for stage CSVs.")
    p.add_argument("--hotspot-min-hits", type=int, default=2, help="Minimum hotspot contacts to pass (default: 2).")
    p.add_argument(
        "--resume-existing",
        action="store_true",
        help="Reuse existing stage0 rows by design_id and only fill in missing metrics.",
    )
    return p.parse_args(argv)


def safe_float(value: object) -> float:
    try:
        return float(value)
    except Exception:
        return float("nan")


def write_csv(df: pd.DataFrame, path: Path) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    if "iptm" in df.columns:
        df = df.sort_values("iptm", ascending=False)
    elif "iptm_holo" in df.columns:
        df = df.sort_values("iptm_holo", ascending=False)
    df.to_csv(path, index=False)
    print(f"[stage] wrote {len(df)} rows -> {path}")


def pair_identity(seq_a: str, seq_b: str) -> float:
    if not seq_a or not seq_b or len(seq_a) != len(seq_b):
        return 0.0
    matches = sum(1 for a, b in zip(seq_a, seq_b) if a == b)
    return matches / len(seq_a)


def select_representative(indices: List[int], df: pd.DataFrame) -> int:
    """Pick the best representative from a cluster based on delta_iptm, then iptm."""
    def score(idx: int) -> Tuple[float, float, float]:
        row = df.iloc[idx]
        delta = safe_float(row.get("delta_iptm"))
        iptm = safe_float(row.get("iptm_holo", row.get("iptm")))
        iplddt = safe_float(row.get("interface_iplddt_holo", row.get("iplDDT_10A")))
        return (
            1.0 if np.isnan(delta) else -float(delta),
            1.0 if np.isnan(iptm) else -float(iptm),
            1.0 if np.isnan(iplddt) else -float(iplddt),
        )
    return sorted(indices, key=score)[0]


def has_ngly_motif(seq: str) -> bool:
    for i in range(len(seq) - 2):
        if seq[i] == "N" and seq[i + 1] != "P" and seq[i + 2] in {"S", "T"}:
            return True
    return False


def has_deamidation(seq: str) -> bool:
    return any(motif in seq for motif in ("NG", "DG", "NS", "DS"))


def extra_cysteines(seq: str) -> bool:
    return seq.count("C") > 2


def net_charge(seq: str) -> int:
    positives = sum(seq.count(x) for x in "KR")
    negatives = sum(seq.count(x) for x in "DE")
    return positives - negatives


def parse_bool(value: object) -> bool:
    return str(value).strip().lower() in {"1", "true", "yes", "y"}


def main(argv: Optional[Sequence[str]] = None) -> int:
    args = parse_args(argv)
    out_dir = args.out_dir.resolve()
    out_dir.mkdir(parents=True, exist_ok=True)

    manifest = pd.read_csv(args.manifest).drop_duplicates("design_id")
    manifest["binder_seq"] = manifest.get("binder_seq", "").fillna("")

    metrics = pd.read_csv(args.holo_metrics)
    for col in ("iptm", "ptm", "plddt", "iplDDT_10A", "H3_avg_pLDDT", "iplddt", "ipae", "pae"):
        if col in metrics.columns:
            metrics[col] = pd.to_numeric(metrics[col], errors="coerce")

    merged = metrics.merge(
        manifest[["design_id", "binder_seq"]].rename(columns={"binder_seq": "manifest_seq"}),
        on="design_id",
        how="left",
    )
    if "binder_seq" not in merged.columns and "manifest_seq" in merged.columns:
        merged["binder_seq"] = merged["manifest_seq"]
    merged.drop(columns=["manifest_seq"], errors="ignore", inplace=True)

    # --- Stage 0: all holo metrics ---
    write_csv(merged, out_dir / "stage0_all_metrics.csv")

    # --- Stage 1: basic iPTM + confidence ---
    stage1 = merged[
        (merged["iptm"] >= 0.40)
        & (merged["iplDDT_10A"] >= 73.0)
    ].copy()
    write_csv(stage1, out_dir / "stage1_basic_filters.csv")

    # --- Stage 2: confident binders ---
    stage2 = stage1[
        (stage1["iplDDT_10A"] >= 90.0) | (stage1["H3_avg_pLDDT"] >= 90.0)
    ].copy()
    write_csv(stage2, out_dir / "stage2_confident.csv")

    # --- Stage 2b: hotspot contacts ---
    stage2b = stage2.copy()
    hotspot_min_hits = max(0, args.hotspot_min_hits)
    if hotspot_min_hits > 0:
        if "hotspot_hit_count" not in stage2b.columns:
            raise SystemExit("hotspot_hit_count column missing from holo metrics CSV.")
        stage2b["hotspot_hit_count"] = pd.to_numeric(stage2b["hotspot_hit_count"], errors="coerce").fillna(0)
        stage2b = stage2b[stage2b["hotspot_hit_count"] >= hotspot_min_hits].copy()
    write_csv(stage2b, out_dir / "stage2b_hotspots.csv")

    # --- Stage 3: ligand selectivity ---
    diff = pd.read_csv(args.differential)
    diff_cols = [
        "design_id", "iptm_holo", "iptm_apo", "delta_iptm",
        "ipae_holo", "ipae_apo", "delta_ipae",
        "interface_iplddt_holo", "interface_iplddt_apo", "delta_iplddt",
        "otsu_threshold", "pass_ligand_selective",
    ]
    available_cols = [c for c in diff_cols if c in diff.columns]
    stage3 = stage2b.merge(diff[available_cols].drop_duplicates("design_id"), on="design_id", how="left")
    stage3["pass_ligand_selective"] = stage3.get("pass_ligand_selective", False).map(parse_bool)
    write_csv(stage3, out_dir / "stage3_ligand_selective_all.csv")

    stage3_pass = stage3[stage3["pass_ligand_selective"] == True].copy()  # noqa: E712
    stage3_fail = stage3[stage3["pass_ligand_selective"] != True].copy()
    write_csv(stage3_pass, out_dir / "stage3_ligand_selective_pass.csv")
    write_csv(stage3_fail, out_dir / "stage3_ligand_selective_fail.csv")

    # --- Stage 4: diversity clustering (annotation only, not a gate) ---
    seqs = stage3_pass["binder_seq"].fillna("").tolist()
    clusters: List[List[int]] = []
    for idx in range(len(seqs)):
        placed = False
        for cluster in clusters:
            if pair_identity(seqs[idx], seqs[cluster[0]]) >= 0.99:
                cluster.append(idx)
                placed = True
                break
        if not placed:
            clusters.append([idx])

    # Annotate ALL designs with cluster_id, cluster_size, and is_cluster_rep
    cluster_id_map: Dict[int, int] = {}
    cluster_size_map: Dict[int, int] = {}
    cluster_rep_map: Dict[int, bool] = {}
    for cid, cluster in enumerate(clusters):
        rep = select_representative(cluster, stage3_pass)
        for idx in cluster:
            cluster_id_map[idx] = cid
            cluster_size_map[idx] = len(cluster)
            cluster_rep_map[idx] = (idx == rep)

    stage4 = stage3_pass.copy()
    stage4["cluster_id"] = [cluster_id_map.get(i, -1) for i in range(len(stage4))]
    stage4["cluster_size"] = [cluster_size_map.get(i, 1) for i in range(len(stage4))]
    stage4["is_cluster_rep"] = [cluster_rep_map.get(i, False) for i in range(len(stage4))]
    write_csv(stage4, out_dir / "stage4_diverse.csv")

    # Also write cluster-representative-only view for quick reference
    stage4_reps = stage4[stage4["is_cluster_rep"] == True].copy()  # noqa: E712
    write_csv(stage4_reps, out_dir / "stage4_diverse_reps.csv")

    # --- Stage 5: developability (runs on ALL stage3 pass designs) ---
    records: List[Dict[str, object]] = []
    for _, row in stage4.iterrows():
        seq = str(row.get("binder_seq", "") or "")
        charge = net_charge(seq)
        charge_flag = charge > 12
        glyco = has_ngly_motif(seq)
        deamid = has_deamidation(seq)
        cysteine = extra_cysteines(seq)
        developability_pass = not (glyco or cysteine or charge_flag)
        payload = row.to_dict()
        payload.update({
            "glycosylation_flag": glyco,
            "deamidation_flag": deamid,
            "extra_cys_flag": cysteine,
            "net_charge": charge,
            "charge_flag": charge_flag,
            "developability_pass": developability_pass,
        })
        records.append(payload)

    extra_cols = ["glycosylation_flag", "deamidation_flag", "extra_cys_flag", "net_charge", "charge_flag", "developability_pass"]
    stage5_columns = list(stage4.columns) + extra_cols
    stage5 = pd.DataFrame(records, columns=stage5_columns)
    write_csv(stage5, out_dir / "stage5_developability.csv")

    stage5_pass = stage5[stage5["developability_pass"] == True].copy()  # noqa: E712
    write_csv(stage5_pass, out_dir / "stage5_developability_pass.csv")

    # --- Tallies ---
    tallies = {
        "stage0_all_metrics": int(len(merged)),
        "stage1_basic_filters": int(len(stage1)),
        "stage2_confident": int(len(stage2)),
        "stage2b_hotspots": int(len(stage2b)),
        "stage3_ligand_selective_all": int(len(stage3)),
        "stage3_ligand_selective_pass": int(len(stage3_pass)),
        "stage4_diverse": int(len(stage4)),
        "stage5_developability": int(len(stage5)),
        "stage5_developability_pass": int(stage5["developability_pass"].fillna(False).astype(bool).sum()),
    }
    (out_dir / "tallies.json").write_text(json.dumps(tallies, indent=2), encoding="utf-8")

    # --- Correlations ---
    corr_rows = []
    for left, right in [
        ("iptm", "delta_iptm"), ("iplDDT_10A", "delta_iptm"),
        ("iptm", "iptm_apo"), ("delta_iptm", "delta_iplddt"),
    ]:
        if left in stage3.columns and right in stage3.columns:
            subset = stage3[[left, right]].replace([np.inf, -np.inf], np.nan).dropna()
            if not subset.empty:
                corr_rows.append({
                    "left": left, "right": right, "n": int(len(subset)),
                    "pearson": float(subset[left].corr(subset[right], method="pearson")),
                    "spearman": float(subset[left].corr(subset[right], method="spearman")),
                })
    (out_dir / "correlations.json").write_text(json.dumps(corr_rows, indent=2), encoding="utf-8")

    print(f"\nFilter summary:")
    for stage, count in tallies.items():
        print(f"  {stage}: {count}")

    return 0


if __name__ == "__main__":
    raise SystemExit(main())
