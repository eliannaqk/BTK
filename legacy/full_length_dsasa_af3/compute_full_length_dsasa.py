#!/usr/bin/env python3
"""Compute full-length BTK AF3 holo-minus-apo per-residue dSASA."""

from __future__ import annotations

import csv
import json
import math
import os
import shutil
from datetime import datetime
from pathlib import Path
from typing import Any

import biotite.structure as struc
import biotite.structure.io.pdbx as pdbx
import numpy as np
import pandas as pd
from biotite.structure import filter_amino_acids, sasa, superimpose


RUN_ROOT = Path(
    os.environ.get(
        "BTK_FL_DSASA_RUN_ROOT",
        "/home/eqk3/scratch_pi_ji225/eqk3/btk_full_length_dsasa_af3",
    )
)
REPORT_ROOT = Path("/home/eqk3/MDK_mber/BTK/reports/full_length_dsasa")
KD_HOLO_CIF = Path("/home/eqk3/MDK_mber/BTK/data/btk/structures/8fd9_btk_acalabrutinib.cif")

PATCHES = {
    "patch1_clobe_compact": [516, 544, 551, 555, 572, 573, 574, 517],
    "patch3_alphaC_compact": [485, 488, 491, 484, 490, 493, 620, 483],
    "patch4_nlobe": [398, 400, 408, 425, 466, 409, 418, 439],
    "full_length_survivor_clobe": [555, 566, 567, 569, 570, 573, 603, 607, 608, 611, 613, 615],
}

PATCH_LABELS = {
    "patch1_clobe_compact": "Legacy KD-P1: C-lobe compact",
    "patch3_alphaC_compact": "Legacy KD-P3: alphaC/HRD compact",
    "patch4_nlobe": "Legacy KD-P4: N-lobe compact",
    "full_length_survivor_clobe": "FL-survivor C-lobe lead footprint",
}

ALGORITHMIC_PATCH_CONFIGS = [
    {
        "algorithm_id": "fl_kd_drug_opening",
        "prefix": "FL-KD-OPEN",
        "label": "Full-length kinase-domain drug-opened patches",
        "intent": (
            "Primary design candidates: kinase-domain surface regions that become more solvent "
            "exposed in full-length holo BTK than in full-length apo BTK."
        ),
        "direction": "positive",
        "domain_min": 391,
        "domain_max": 659,
        "threshold": 10.0,
        "sasa_column": "sasa_holo",
        "sasa_threshold": 20.0,
        "score_mode": "positive",
        "cluster_radius_angstrom": 12.0,
        "max_cluster_residues": 10,
        "recommended_hotspot_count": 8,
        "max_clusters": 8,
        "color": "#f97316",
    },
    {
        "algorithm_id": "fl_all_drug_opening",
        "prefix": "FL-ALL-OPEN",
        "label": "Full-length all-domain drug-opened patches",
        "intent": (
            "Survey set across the complete full-length BTK model; useful for seeing whether "
            "drug-induced openings are mostly kinase-domain-local or elsewhere in the protein."
        ),
        "direction": "positive",
        "domain_min": None,
        "domain_max": None,
        "threshold": 10.0,
        "sasa_column": "sasa_holo",
        "sasa_threshold": 20.0,
        "score_mode": "positive",
        "cluster_radius_angstrom": 12.0,
        "max_cluster_residues": 10,
        "recommended_hotspot_count": 8,
        "max_clusters": 8,
        "color": "#38bdf8",
    },
    {
        "algorithm_id": "fl_kd_absolute_shift",
        "prefix": "FL-KD-DIFF",
        "label": "Full-length kinase-domain absolute-difference patches",
        "intent": (
            "Differential geometry candidates: kinase-domain regions with the largest absolute "
            "SASA change, including mixed surfaces where some residues open while neighbors close."
        ),
        "direction": "absolute",
        "domain_min": 391,
        "domain_max": 659,
        "threshold": 20.0,
        "sasa_column": "max_sasa",
        "sasa_threshold": 20.0,
        "score_mode": "absolute",
        "cluster_radius_angstrom": 12.0,
        "max_cluster_residues": 10,
        "recommended_hotspot_count": 8,
        "max_clusters": 8,
        "color": "#a78bfa",
    },
    {
        "algorithm_id": "fl_all_drug_closing",
        "prefix": "FL-ALL-CLOSE",
        "label": "Full-length drug-buried patches",
        "intent": (
            "Contrast/avoidance set: regions that are exposed in apo full-length BTK but become "
            "less exposed in the holo model."
        ),
        "direction": "negative",
        "domain_min": None,
        "domain_max": None,
        "threshold": 10.0,
        "sasa_column": "sasa_apo",
        "sasa_threshold": 20.0,
        "score_mode": "absolute",
        "cluster_radius_angstrom": 12.0,
        "max_cluster_residues": 10,
        "recommended_hotspot_count": 8,
        "max_clusters": 8,
        "color": "#ef4444",
    },
]


def read_manifest() -> dict[str, dict[str, str]]:
    manifest = RUN_ROOT / "manifest.tsv"
    with manifest.open() as handle:
        rows = list(csv.DictReader(handle, delimiter="\t"))
    return {row["condition"]: row for row in rows}


def resolve_output(row: dict[str, str], key: str, pattern: str) -> Path:
    expected = Path(row[key])
    if expected.exists():
        return expected
    job_dir = Path(row["job_output_dir"])
    candidates = sorted(job_dir.glob(pattern))
    if not candidates:
        candidates = sorted(job_dir.rglob(pattern))
    if not candidates:
        raise FileNotFoundError(f"Could not find {pattern} in {job_dir}")
    return candidates[0]


def load_chain_a(path: Path) -> struc.AtomArray:
    cif = pdbx.CIFFile.read(str(path))
    block = list(cif.values())[0]
    atoms = pdbx.get_structure(block, model=1)
    protein = atoms[filter_amino_acids(atoms)]
    chain_a = protein[protein.chain_id == "A"]
    if len(chain_a) == 0:
        chains = ",".join(str(item) for item in np.unique(protein.chain_id))
        raise ValueError(f"No chain A protein atoms in {path}; protein chains={chains}")
    return chain_a


def align_by_ca(mobile: struc.AtomArray, target: struc.AtomArray) -> tuple[struc.AtomArray, float]:
    mobile_ca = mobile[mobile.atom_name == "CA"]
    target_ca = target[target.atom_name == "CA"]
    common = sorted(set(mobile_ca.res_id.tolist()) & set(target_ca.res_id.tolist()))
    if not common:
        raise ValueError("No shared CA residue ids for apo/holo alignment")
    mobile_matched = mobile_ca[np.isin(mobile_ca.res_id, common)]
    target_matched = target_ca[np.isin(target_ca.res_id, common)]
    mobile_matched = mobile_matched[np.argsort(mobile_matched.res_id)]
    target_matched = target_matched[np.argsort(target_matched.res_id)]
    fitted, transform = superimpose(target_matched, mobile_matched)
    return transform.apply(mobile), float(struc.rmsd(target_matched, fitted))


def residue_sasa(atoms: struc.AtomArray) -> dict[int, dict[str, Any]]:
    atom_sasa = sasa(atoms, probe_radius=1.4, point_number=100)
    output = {}
    for rid in struc.get_residues(atoms)[0]:
        mask = atoms.res_id == rid
        output[int(rid)] = {
            "res_name": str(atoms.res_name[mask][0]),
            "sasa": float(np.nansum(atom_sasa[mask])),
        }
    return output


def patch_names(res_id: int) -> str:
    names = [PATCH_LABELS.get(name, name) for name, residues in PATCHES.items() if res_id in residues]
    return ";".join(names)


def summarize_patches(df: pd.DataFrame) -> list[dict[str, Any]]:
    summaries = []
    for name, residues in PATCHES.items():
        subset = df[df["res_id"].isin(residues)].copy()
        if subset.empty:
            summaries.append(
                {
                    "patch": name,
                    "patch_label": PATCH_LABELS.get(name, name),
                    "residues": residues,
                    "observed_count": 0,
                }
            )
            continue
        summaries.append(
            {
                "patch": name,
                "patch_label": PATCH_LABELS.get(name, name),
                "residues": residues,
                "observed_count": int(len(subset)),
                "mean_sasa_holo": round(float(subset["sasa_holo"].mean()), 2),
                "mean_sasa_apo": round(float(subset["sasa_apo"].mean()), 2),
                "mean_dsasa": round(float(subset["dsasa_holo_minus_apo"].mean()), 2),
                "max_dsasa": round(float(subset["dsasa_holo_minus_apo"].max()), 2),
                "exposed_holo_count": int((subset["sasa_holo"] >= 20.0).sum()),
                "more_exposed_count": int((subset["dsasa_holo_minus_apo"] >= 5.0).sum()),
            }
        )
    return summaries


def cluster_positive_dsasa(df: pd.DataFrame, holo_atoms: struc.AtomArray) -> list[dict[str, Any]]:
    candidates = df[(df["dsasa_holo_minus_apo"] >= 10.0) & (df["sasa_holo"] >= 20.0)].copy()
    if candidates.empty:
        return []
    ca = holo_atoms[holo_atoms.atom_name == "CA"]
    coord_by_res = {int(atom.res_id): atom.coord for atom in ca}
    residues = [int(rid) for rid in candidates["res_id"] if int(rid) in coord_by_res]
    seen = set()
    clusters = []
    for start in residues:
        if start in seen:
            continue
        queue = [start]
        component = []
        seen.add(start)
        while queue:
            current = queue.pop()
            component.append(current)
            current_coord = coord_by_res[current]
            for other in residues:
                if other in seen:
                    continue
                if np.linalg.norm(current_coord - coord_by_res[other]) <= 15.0:
                    seen.add(other)
                    queue.append(other)
        sub = candidates[candidates["res_id"].isin(component)]
        clusters.append(
            {
                "residues": sorted(component),
                "n_residues": int(len(component)),
                "total_dsasa": round(float(sub["dsasa_holo_minus_apo"].sum()), 2),
                "mean_dsasa": round(float(sub["dsasa_holo_minus_apo"].mean()), 2),
                "max_dsasa": round(float(sub["dsasa_holo_minus_apo"].max()), 2),
            }
        )
    clusters.sort(key=lambda item: (-item["total_dsasa"], -item["n_residues"]))
    for index, cluster in enumerate(clusters, start=1):
        cluster["cluster_id"] = index
    return clusters


def hotspot_string(residues: list[int]) -> str:
    return ",".join(f"A{res_id}" for res_id in residues)


def residue_label_map(df: pd.DataFrame) -> dict[int, str]:
    return {
        int(row.res_id): f"{str(row.res_name)}{int(row.res_id)}"
        for row in df[["res_id", "res_name"]].itertuples(index=False)
    }


def filter_algorithm_candidates(df: pd.DataFrame, config: dict[str, Any]) -> pd.DataFrame:
    work = df.copy()
    work["max_sasa"] = work[["sasa_holo", "sasa_apo"]].max(axis=1)
    if config["domain_min"] is not None:
        work = work[work["res_id"] >= int(config["domain_min"])]
    if config["domain_max"] is not None:
        work = work[work["res_id"] <= int(config["domain_max"])]

    delta = work["dsasa_holo_minus_apo"]
    threshold = float(config["threshold"])
    if config["direction"] == "positive":
        work = work[delta >= threshold]
    elif config["direction"] == "negative":
        work = work[delta <= -threshold]
    elif config["direction"] == "absolute":
        work = work[delta.abs() >= threshold]
    else:
        raise ValueError(f"Unsupported dSASA direction: {config['direction']}")

    sasa_column = str(config["sasa_column"])
    work = work[work[sasa_column] >= float(config["sasa_threshold"])]
    if config["score_mode"] == "positive":
        work = work.assign(_score=work["dsasa_holo_minus_apo"])
    elif config["score_mode"] == "absolute":
        work = work.assign(_score=work["dsasa_holo_minus_apo"].abs())
    else:
        raise ValueError(f"Unsupported score mode: {config['score_mode']}")
    return work.sort_values("_score", ascending=False)


def algorithm_selection_rule(config: dict[str, Any]) -> str:
    domain = (
        f"residue id {config['domain_min']}-{config['domain_max']}"
        if config["domain_min"] is not None
        else "all full-length BTK residues"
    )
    direction = {
        "positive": f"dSASA_holo_minus_apo >= +{config['threshold']:.1f} A^2",
        "negative": f"dSASA_holo_minus_apo <= -{config['threshold']:.1f} A^2",
        "absolute": f"|dSASA_holo_minus_apo| >= {config['threshold']:.1f} A^2",
    }[config["direction"]]
    sasa_label = {
        "sasa_holo": "holo SASA",
        "sasa_apo": "apo SASA",
        "max_sasa": "max(holo SASA, apo SASA)",
    }[config["sasa_column"]]
    return (
        f"Select {domain} with {direction} and {sasa_label} >= "
        f"{config['sasa_threshold']:.1f} A^2."
    )


def build_algorithmic_patch_set(
    df: pd.DataFrame,
    holo_atoms: struc.AtomArray,
    config: dict[str, Any],
) -> dict[str, Any]:
    """Generate compact, non-transitive dSASA patches from full-length holo CA geometry."""
    candidates = filter_algorithm_candidates(df, config)
    coord_by_res = ca_coord_map(holo_atoms)
    label_by_res = residue_label_map(df)
    candidate_residues = [int(res_id) for res_id in candidates["res_id"] if int(res_id) in coord_by_res]
    unassigned = set(candidate_residues)
    clusters = []
    radius = float(config["cluster_radius_angstrom"])
    max_cluster_residues = int(config["max_cluster_residues"])
    recommended_hotspot_count = int(config["recommended_hotspot_count"])

    while unassigned:
        remaining = candidates[candidates["res_id"].isin(unassigned)].sort_values("_score", ascending=False)
        if remaining.empty:
            break
        seed = int(remaining.iloc[0]["res_id"])
        seed_coord = coord_by_res[seed]
        in_radius = [
            res_id
            for res_id in candidate_residues
            if res_id in unassigned and float(np.linalg.norm(coord_by_res[res_id] - seed_coord)) <= radius
        ]
        if not in_radius:
            unassigned.remove(seed)
            continue

        ranked = candidates[candidates["res_id"].isin(in_radius)].sort_values("_score", ascending=False)
        selected = [int(res_id) for res_id in ranked["res_id"].head(max_cluster_residues).tolist()]
        for res_id in in_radius:
            unassigned.discard(res_id)

        sub = df[df["res_id"].isin(selected)].copy()
        sub = sub.assign(_score=sub["dsasa_holo_minus_apo"].abs())
        if config["score_mode"] == "positive":
            sub = sub.sort_values("dsasa_holo_minus_apo", ascending=False)
        else:
            sub = sub.sort_values("_score", ascending=False)
        recommended = [int(res_id) for res_id in sub["res_id"].head(recommended_hotspot_count).tolist()]
        selected_sorted = sorted(selected)
        seed_row = df[df["res_id"] == seed].iloc[0]
        distances = [float(np.linalg.norm(coord_by_res[res_id] - seed_coord)) for res_id in selected]
        total_dsasa = float(sub["dsasa_holo_minus_apo"].sum())
        total_abs_dsasa = float(sub["dsasa_holo_minus_apo"].abs().sum())
        clusters.append(
            {
                "seed_residue": seed,
                "seed_label": label_by_res.get(seed, str(seed)),
                "seed_dsasa": round(float(seed_row["dsasa_holo_minus_apo"]), 2),
                "residues": selected_sorted,
                "residue_labels": [label_by_res.get(res_id, str(res_id)) for res_id in selected_sorted],
                "hotspot_string": hotspot_string(selected_sorted),
                "recommended_residues": recommended,
                "recommended_hotspot_string": hotspot_string(recommended),
                "n_residues": int(len(selected_sorted)),
                "total_dsasa": round(total_dsasa, 2),
                "mean_dsasa": round(float(sub["dsasa_holo_minus_apo"].mean()), 2),
                "max_dsasa": round(float(sub["dsasa_holo_minus_apo"].max()), 2),
                "min_dsasa": round(float(sub["dsasa_holo_minus_apo"].min()), 2),
                "total_abs_dsasa": round(total_abs_dsasa, 2),
                "mean_abs_dsasa": round(float(sub["dsasa_holo_minus_apo"].abs().mean()), 2),
                "rank_score": round(total_dsasa if config["score_mode"] == "positive" else total_abs_dsasa, 2),
                "max_seed_ca_distance": round(float(max(distances)), 2) if distances else 0.0,
            }
        )

    clusters.sort(key=lambda item: (-float(item["rank_score"]), -int(item["n_residues"])))
    clusters = clusters[: int(config["max_clusters"])]
    for index, cluster in enumerate(clusters, start=1):
        cluster["cluster_id"] = index
        cluster["label"] = f"{config['prefix']}-{index:02d}: {cluster['seed_label']}"

    return {
        "algorithm_id": config["algorithm_id"],
        "label": config["label"],
        "intent": config["intent"],
        "selection_rule": algorithm_selection_rule(config),
        "cluster_generation_rule": (
            "Greedy compact spatial clustering on full-length holo AF3 CA coordinates: "
            "seed each patch from the highest unassigned dSASA score, include unassigned "
            f"candidate residues within {radius:.1f} A of that seed without transitive expansion, "
            f"trim to the top {max_cluster_residues} residues by score, and rank clusters by "
            "total dSASA or total absolute dSASA depending on the set."
        ),
        "cluster_radius_angstrom": radius,
        "max_cluster_residues": max_cluster_residues,
        "recommended_hotspot_count": recommended_hotspot_count,
        "candidate_count": int(len(candidate_residues)),
        "color": config["color"],
        "clusters": clusters,
    }


def build_algorithmic_patch_sets(df: pd.DataFrame, holo_atoms: struc.AtomArray) -> list[dict[str, Any]]:
    return [build_algorithmic_patch_set(df, holo_atoms, config) for config in ALGORITHMIC_PATCH_CONFIGS]


def ca_coord_map(atoms: struc.AtomArray) -> dict[int, np.ndarray]:
    ca = atoms[atoms.atom_name == "CA"]
    return {int(res_id): coord for res_id, coord in zip(ca.res_id.tolist(), ca.coord)}


def pairwise_distances(coords: list[np.ndarray]) -> np.ndarray:
    values = []
    for i, coord_i in enumerate(coords):
        for coord_j in coords[i + 1 :]:
            values.append(float(np.linalg.norm(coord_i - coord_j)))
    return np.array(values, dtype=float)


def radius_of_gyration(coords: list[np.ndarray]) -> float | None:
    if not coords:
        return None
    arr = np.array(coords, dtype=float)
    center = arr.mean(axis=0)
    return float(np.sqrt(np.mean(np.sum((arr - center) ** 2, axis=1))))


def compare_hotspot_geometry(kd_holo: struc.AtomArray, fl_holo: struc.AtomArray) -> dict[str, Any]:
    """Compare hotspot geometry in isolated KD 8FD9 versus full-length AF3 holo BTK."""
    fl_aligned, rmsd = align_by_ca(fl_holo, kd_holo)
    kd_coords = ca_coord_map(kd_holo)
    fl_coords = ca_coord_map(fl_aligned)
    patch_rows = []
    for patch, residues in PATCHES.items():
        common = [res for res in residues if res in kd_coords and res in fl_coords]
        kd_patch = [kd_coords[res] for res in common]
        fl_patch = [fl_coords[res] for res in common]
        if len(common) < 2:
            patch_rows.append(
                {
                    "patch": patch,
                    "residues": common,
                    "observed_count": len(common),
                    "note": "Need at least two shared CA atoms for geometry comparison.",
                }
            )
            continue
        kd_pairwise = pairwise_distances(kd_patch)
        fl_pairwise = pairwise_distances(fl_patch)
        shifts = [float(np.linalg.norm(kd_coords[res] - fl_coords[res])) for res in common]
        patch_rows.append(
            {
                "patch": patch,
                "residues": common,
                "observed_count": len(common),
                "pairwise_distance_rmsd": round(float(np.sqrt(np.mean((kd_pairwise - fl_pairwise) ** 2))), 3),
                "mean_ca_shift_after_kd_alignment": round(float(np.mean(shifts)), 3),
                "max_ca_shift_after_kd_alignment": round(float(np.max(shifts)), 3),
                "kd_radius_gyration": round(radius_of_gyration(kd_patch) or 0.0, 3),
                "fl_radius_gyration": round(radius_of_gyration(fl_patch) or 0.0, 3),
            }
        )
    return {
        "reference": "8FD9 kinase-domain holo chain A versus full-length AF3 holo chain A",
        "fl_to_kd_alignment_rmsd_ca": round(rmsd, 3),
        "patches": patch_rows,
    }


def safe_summary_value(path: Path, key: str) -> float | None:
    try:
        value = json.loads(path.read_text()).get(key)
        out = float(value)
    except Exception:
        return None
    return None if math.isnan(out) else out


def main() -> None:
    rows = read_manifest()
    REPORT_ROOT.mkdir(parents=True, exist_ok=True)
    resolved = {}
    for condition in ("apo", "holo"):
        row = rows[condition]
        model = resolve_output(row, "model_cif_path", f"{row['job_name']}*_model.cif")
        summary = resolve_output(row, "summary_json_path", f"{row['job_name']}*_summary_confidences.json")
        copied_model = REPORT_ROOT / f"full_length_{condition}_af3.cif"
        copied_summary = REPORT_ROOT / f"full_length_{condition}_af3_summary_confidences.json"
        shutil.copy2(model, copied_model)
        shutil.copy2(summary, copied_summary)
        resolved[condition] = {
            "model": model,
            "summary": summary,
            "copied_model": copied_model,
            "copied_summary": copied_summary,
        }
    shutil.copy2(KD_HOLO_CIF, REPORT_ROOT / "kinase_domain_8fd9_holo.cif")

    apo = load_chain_a(resolved["apo"]["model"])
    holo = load_chain_a(resolved["holo"]["model"])
    kd_holo = load_chain_a(KD_HOLO_CIF)
    apo_aligned, rmsd = align_by_ca(apo, holo)
    apo_sasa = residue_sasa(apo_aligned)
    holo_sasa = residue_sasa(holo)
    common = sorted(set(apo_sasa) & set(holo_sasa))

    output_rows = []
    for rid in common:
        dsasa = holo_sasa[rid]["sasa"] - apo_sasa[rid]["sasa"]
        output_rows.append(
            {
                "res_id": rid,
                "res_name": holo_sasa[rid]["res_name"],
                "sasa_holo": round(holo_sasa[rid]["sasa"], 2),
                "sasa_apo": round(apo_sasa[rid]["sasa"], 2),
                "dsasa_holo_minus_apo": round(dsasa, 2),
                "patch_designations": patch_names(rid),
            }
        )

    df = pd.DataFrame(output_rows).sort_values("dsasa_holo_minus_apo", ascending=False)
    csv_path = REPORT_ROOT / "full_length_af3_dsasa.csv"
    df.to_csv(csv_path, index=False)

    summary = {
        "generated_at": datetime.now().astimezone().isoformat(),
        "run_root": str(RUN_ROOT),
        "source_paths": {
            condition: {key: str(value) for key, value in values.items()}
            for condition, values in resolved.items()
        },
        "n_common_residues": int(len(common)),
        "alignment_rmsd_ca": round(rmsd, 3),
        "apo_iptm": safe_summary_value(resolved["apo"]["summary"], "iptm"),
        "holo_iptm": safe_summary_value(resolved["holo"]["summary"], "iptm"),
        "more_exposed_count_dsasa_ge_5_sasa_ge_20": int(
            ((df["dsasa_holo_minus_apo"] >= 5.0) & (df["sasa_holo"] >= 20.0)).sum()
        ),
        "less_exposed_count_dsasa_le_neg5": int((df["dsasa_holo_minus_apo"] <= -5.0).sum()),
        "top_more_exposed": df.head(20).to_dict(orient="records"),
        "top_less_exposed": df.sort_values("dsasa_holo_minus_apo").head(20).to_dict(orient="records"),
        "patch_designation_labels": PATCH_LABELS,
        "patch_summaries": summarize_patches(df),
        "positive_dsasa_clusters": cluster_positive_dsasa(df, holo),
        "algorithmic_patch_generation": {
            "method": "full_length_holo_minus_apo_dsasa_compact_seed_clusters",
            "definition": (
                "Compute per-residue SASA on aligned full-length AF3 apo and holo chain A, "
                "then use dSASA_holo_minus_apo = holo SASA - apo SASA. Positive dSASA marks "
                "regions that become more exposed with acalabrutinib bound; negative dSASA "
                "marks regions that become less exposed. Algorithmic design patches are compact "
                "greedy clusters from residues with the largest dSASA differences, using holo CA "
                "coordinates and no transitive expansion."
            ),
            "source_structures": {
                "holo": str(resolved["holo"]["model"]),
                "apo": str(resolved["apo"]["model"]),
            },
        },
        "algorithmic_patch_sets": build_algorithmic_patch_sets(df, holo),
        "hotspot_geometry_comparison": compare_hotspot_geometry(kd_holo, holo),
        "outputs": {
            "csv": str(csv_path),
            "holo_cif": str(REPORT_ROOT / "full_length_holo_af3.cif"),
            "apo_cif": str(REPORT_ROOT / "full_length_apo_af3.cif"),
            "kd_holo_cif": str(REPORT_ROOT / "kinase_domain_8fd9_holo.cif"),
        },
    }
    summary_path = REPORT_ROOT / "full_length_dsasa_summary.json"
    summary_path.write_text(json.dumps(summary, indent=2), encoding="utf-8")
    print(f"[write] {csv_path}")
    print(f"[write] {summary_path}")
    print(f"[copy] {summary['outputs']['holo_cif']}")
    print(f"[copy] {summary['outputs']['apo_cif']}")


if __name__ == "__main__":
    main()
