#!/usr/bin/env python3
"""
Compute ligand-selectivity metrics by comparing holo (target+binder+ligand) vs
apo (target+binder) AF3 predictions.

For each nanobody, computes deltas in iPTM, iPAE, and interface pLDDT between
the holo and apo conditions.  Applies Otsu thresholding on the chosen delta
metric to classify ligand-selective binders.
"""
from __future__ import annotations

import argparse
import csv
import json
import math
from pathlib import Path
from typing import Optional, Sequence

import numpy as np


def parse_args(argv: Optional[Sequence[str]] = None) -> argparse.Namespace:
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--holo-metrics", type=Path, required=True, help="Holo condition metrics CSV.")
    p.add_argument("--apo-metrics", type=Path, required=True, help="Apo condition metrics CSV.")
    p.add_argument("--output", type=Path, required=True, help="Output CSV with differential metrics.")
    p.add_argument("--otsu-metric", type=str, default="delta_iptm", help="Column to threshold (default: delta_iptm).")
    p.add_argument("--otsu-bins", type=int, default=32, help="Histogram bins for Otsu (default: 32).")
    p.add_argument(
        "--fallback-threshold",
        type=float,
        default=0.05,
        help="Minimum threshold floor if Otsu yields a value below this (default: 0.05).",
    )
    p.add_argument(
        "--min-holo-iptm",
        type=float,
        default=0.40,
        help="Minimum holo iPTM to include in analysis (default: 0.40).",
    )
    p.add_argument("--summary-json", type=Path, default=None, help="Optional path for JSON summary report.")
    return p.parse_args(argv)


def read_csv(path: Path) -> list[dict[str, str]]:
    with path.open(newline="") as fh:
        return list(csv.DictReader(fh))


def safe_float(val: str) -> Optional[float]:
    try:
        v = float(val)
        return v if math.isfinite(v) else None
    except (ValueError, TypeError):
        return None


def otsu_threshold(values: Sequence[float], bins: int = 32) -> float:
    """Otsu's method for automatic threshold selection."""
    hist, edges = np.histogram(values, bins=bins)
    centers = (edges[:-1] + edges[1:]) / 2
    total = hist.sum()
    sum_total = (hist * centers).sum()
    sumB = 0.0
    wB = 0.0
    max_var, thresh = -1.0, float(centers[0])
    for i in range(len(hist)):
        wB += hist[i]
        if wB == 0:
            continue
        wF = total - wB
        if wF == 0:
            break
        sumB += hist[i] * centers[i]
        mB = sumB / wB
        mF = (sum_total - sumB) / wF
        var_between = wB * wF * (mB - mF) ** 2
        if var_between > max_var:
            max_var, thresh = var_between, float(centers[i])
    return thresh


def main(argv: Optional[Sequence[str]] = None) -> None:
    args = parse_args(argv)

    holo_rows = read_csv(args.holo_metrics)
    apo_rows = read_csv(args.apo_metrics)

    # Index by design_id
    holo_by_id: dict[str, dict[str, str]] = {}
    for row in holo_rows:
        did = row.get("design_id", "").strip()
        if did:
            holo_by_id[did] = row

    apo_by_id: dict[str, dict[str, str]] = {}
    for row in apo_rows:
        did = row.get("design_id", "").strip()
        if did:
            apo_by_id[did] = row

    # Merge on design_id
    all_ids = sorted(set(holo_by_id) & set(apo_by_id))
    merged: list[dict[str, object]] = []
    for did in all_ids:
        h = holo_by_id[did]
        a = apo_by_id[did]

        iptm_h = safe_float(h.get("iptm", ""))
        iptm_a = safe_float(a.get("iptm", ""))
        ipae_h = safe_float(h.get("ipae", ""))
        ipae_a = safe_float(a.get("ipae", ""))
        iplddt_h = safe_float(h.get("interface_iplddt", ""))
        iplddt_a = safe_float(a.get("interface_iplddt", ""))
        plddt_h = safe_float(h.get("plddt", ""))
        plddt_a = safe_float(a.get("plddt", ""))
        ranking_h = safe_float(h.get("ranking_score", ""))
        ranking_a = safe_float(a.get("ranking_score", ""))

        # Skip if holo iPTM below minimum
        if iptm_h is None or iptm_h < args.min_holo_iptm:
            continue

        delta_iptm = (iptm_h - iptm_a) if (iptm_h is not None and iptm_a is not None) else None
        # Lower iPAE is better, so positive delta_ipae means holo is better
        delta_ipae = (ipae_a - ipae_h) if (ipae_a is not None and ipae_h is not None) else None
        delta_iplddt = (iplddt_h - iplddt_a) if (iplddt_h is not None and iplddt_a is not None) else None

        merged.append({
            "design_id": did,
            "binder_seq": h.get("binder_seq", ""),
            "iptm_holo": iptm_h,
            "iptm_apo": iptm_a,
            "delta_iptm": delta_iptm,
            "ipae_holo": ipae_h,
            "ipae_apo": ipae_a,
            "delta_ipae": delta_ipae,
            "interface_iplddt_holo": iplddt_h,
            "interface_iplddt_apo": iplddt_a,
            "delta_iplddt": delta_iplddt,
            "plddt_holo": plddt_h,
            "plddt_apo": plddt_a,
            "ranking_score_holo": ranking_h,
            "ranking_score_apo": ranking_a,
            "model_path_holo": h.get("model_path", ""),
            "model_path_apo": a.get("model_path", ""),
            "hotspot_hit_count_holo": h.get("hotspot_hit_count", ""),
            "hotspot_hit_labels_holo": h.get("hotspot_hit_labels", ""),
        })

    # Compute Otsu threshold on the chosen metric
    delta_values = [
        float(row[args.otsu_metric])
        for row in merged
        if row.get(args.otsu_metric) is not None
    ]

    if len(delta_values) >= 4:
        threshold = otsu_threshold(delta_values, bins=args.otsu_bins)
        threshold = max(threshold, args.fallback_threshold)
    else:
        threshold = args.fallback_threshold
        print(f"WARNING: Only {len(delta_values)} valid values for Otsu; using fallback threshold {threshold}")

    # Classify
    for row in merged:
        val = row.get(args.otsu_metric)
        if val is not None:
            row["pass_ligand_selective"] = val >= threshold
        else:
            row["pass_ligand_selective"] = False
        row["otsu_threshold"] = threshold

    # Write output
    args.output.parent.mkdir(parents=True, exist_ok=True)
    fieldnames = [
        "design_id", "binder_seq",
        "iptm_holo", "iptm_apo", "delta_iptm",
        "ipae_holo", "ipae_apo", "delta_ipae",
        "interface_iplddt_holo", "interface_iplddt_apo", "delta_iplddt",
        "plddt_holo", "plddt_apo",
        "ranking_score_holo", "ranking_score_apo",
        "model_path_holo", "model_path_apo",
        "hotspot_hit_count_holo", "hotspot_hit_labels_holo",
        "otsu_threshold", "pass_ligand_selective",
    ]
    with args.output.open("w", newline="") as fh:
        writer = csv.DictWriter(fh, fieldnames=fieldnames, extrasaction="ignore")
        writer.writeheader()
        writer.writerows(merged)

    n_pass = sum(1 for r in merged if r.get("pass_ligand_selective"))
    n_total = len(merged)
    print(f"Ligand selectivity analysis complete:")
    print(f"  Designs with both holo+apo: {n_total}")
    print(f"  Otsu threshold ({args.otsu_metric}): {threshold:.4f}")
    print(f"  Pass ligand-selective: {n_pass}/{n_total}")

    if args.summary_json:
        args.summary_json.parent.mkdir(parents=True, exist_ok=True)
        summary = {
            "total_designs": n_total,
            "pass_ligand_selective": n_pass,
            "otsu_metric": args.otsu_metric,
            "otsu_threshold": threshold,
            "fallback_threshold": args.fallback_threshold,
            "min_holo_iptm": args.min_holo_iptm,
            "holo_only_count": len(holo_by_id) - len(all_ids),
            "apo_only_count": len(apo_by_id) - len(all_ids),
            "delta_iptm_mean": float(np.mean(delta_values)) if delta_values else None,
            "delta_iptm_std": float(np.std(delta_values)) if delta_values else None,
        }
        args.summary_json.write_text(json.dumps(summary, indent=2), encoding="utf-8")


if __name__ == "__main__":
    main()
