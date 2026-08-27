#!/usr/bin/env python
"""Measure matched target-only ESMFold2 BTK holo/apo structural differences."""

from __future__ import annotations

import argparse
import csv
import json
import math
from pathlib import Path
from statistics import mean, median
from typing import Any

import gemmi
import numpy as np


HOTSPOTS = (161, 172, 173, 175, 176, 179, 209, 213, 214, 217, 219, 221)
CYSLIG_TARGET_POSITION = 87  # 8FD9 C481, given the kinase-domain offset.


def _coord(atom: gemmi.Atom) -> np.ndarray:
    return np.asarray((atom.pos.x, atom.pos.y, atom.pos.z), dtype=float)


def _chain_a(path: Path) -> list[dict[str, np.ndarray]]:
    structure = gemmi.read_structure(str(path))
    residues: list[dict[str, np.ndarray]] = []
    for residue in structure[0]["A"]:
        atoms = {atom.name: _coord(atom) for atom in residue}
        if "CA" in atoms:
            residues.append(atoms)
    if len(residues) != 271:
        raise ValueError(f"Expected 271 BTK residues in {path}, found {len(residues)}")
    return residues


def _xqq_heavy_atoms(path: Path) -> list[np.ndarray]:
    structure = gemmi.read_structure(str(path))
    for chain in structure[0]:
        for residue in chain:
            if residue.name == "XQQ":
                return [_coord(atom) for atom in residue if atom.element.name != "H"]
    return []


def _kabsch(moving: np.ndarray, reference: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
    moving_center = moving.mean(axis=0)
    reference_center = reference.mean(axis=0)
    u, _, vt = np.linalg.svd((moving - moving_center).T @ (reference - reference_center))
    correction = np.eye(3)
    correction[2, 2] = np.sign(np.linalg.det(u @ vt))
    rotation = u @ correction @ vt
    return rotation, reference_center - moving_center @ rotation


def _rmsd(a: np.ndarray, b: np.ndarray) -> float:
    return float(np.sqrt(np.mean(np.sum((a - b) ** 2, axis=1))))


def _row(path: Path, target_id: str) -> dict[str, Any]:
    for row in json.loads(path.read_text()):
        if row.get("target_id") == target_id:
            return row
    raise KeyError(f"Missing {target_id} in {path}")


def _cif(run_root: Path, model_seed: int, target_id: str) -> Path:
    return run_root / f"seed_{model_seed}" / "targets" / target_id / "structures" / f"{target_id}_esmfold2.cif"


def _compare(run_root: Path, model_seed: int) -> dict[str, Any]:
    holo_path = _cif(run_root, model_seed, "btk_target_only_holo_xqq")
    apo_path = _cif(run_root, model_seed, "btk_target_only_apo")
    holo_residues, apo_residues = _chain_a(holo_path), _chain_a(apo_path)
    holo_ca = np.asarray([residue["CA"] for residue in holo_residues])
    apo_ca = np.asarray([residue["CA"] for residue in apo_residues])
    rotation, translation = _kabsch(apo_ca, holo_ca)
    apo_aligned = apo_ca @ rotation + translation
    hotspot_indices = np.asarray([position - 1 for position in HOTSPOTS])
    holo_ligand = _xqq_heavy_atoms(holo_path)
    cys_sg = holo_residues[CYSLIG_TARGET_POSITION - 1].get("SG")
    cys_distance = None if not holo_ligand or cys_sg is None else min(float(np.linalg.norm(atom - cys_sg)) for atom in holo_ligand)
    summary_path = run_root / f"seed_{model_seed}" / "esmfold2_vs_af3_summary.json"
    holo_metrics = _row(summary_path, "btk_target_only_holo_xqq")
    apo_metrics = _row(summary_path, "btk_target_only_apo")
    return {
        "esmfold2_model_seed": model_seed,
        "holo_cif": str(holo_path),
        "apo_cif": str(apo_path),
        "btk_ca_rmsd_a": _rmsd(apo_aligned, holo_ca),
        "n_lobe_ca_rmsd_a": _rmsd(apo_aligned[:86], holo_ca[:86]),
        "c_lobe_ca_rmsd_a": _rmsd(apo_aligned[86:], holo_ca[86:]),
        "c_lobe_hotspot_ca_rmsd_a": _rmsd(apo_aligned[hotspot_indices], holo_ca[hotspot_indices]),
        "holo_xqq_present": bool(holo_ligand),
        "holo_xqq_min_c481_sg_distance_a": cys_distance,
        "holo_esmfold2_ptm": holo_metrics.get("esmfold2_ptm"),
        "apo_esmfold2_ptm": apo_metrics.get("esmfold2_ptm"),
        "delta_esmfold2_ptm_holo_minus_apo": None if holo_metrics.get("esmfold2_ptm") is None or apo_metrics.get("esmfold2_ptm") is None else float(holo_metrics["esmfold2_ptm"]) - float(apo_metrics["esmfold2_ptm"]),
        "holo_esmfold2_mean_plddt": holo_metrics.get("esmfold2_mean_plddt_0_100"),
        "apo_esmfold2_mean_plddt": apo_metrics.get("esmfold2_mean_plddt_0_100"),
    }


def _summary(rows: list[dict[str, Any]]) -> dict[str, Any]:
    result: dict[str, Any] = {"n_matched_pairs": len(rows), "model_seeds": [row["esmfold2_model_seed"] for row in rows]}
    for field in ("btk_ca_rmsd_a", "n_lobe_ca_rmsd_a", "c_lobe_ca_rmsd_a", "c_lobe_hotspot_ca_rmsd_a", "delta_esmfold2_ptm_holo_minus_apo", "holo_xqq_min_c481_sg_distance_a"):
        values = [float(row[field]) for row in rows if row.get(field) is not None and math.isfinite(float(row[field]))]
        result[field] = None if not values else {"mean": mean(values), "median": median(values), "minimum": min(values), "maximum": max(values)}
    return result


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--run-root", type=Path, required=True)
    parser.add_argument("--model-seeds", type=int, nargs="+", default=[0, 1, 2, 3, 4])
    args = parser.parse_args()
    rows = [_compare(args.run_root, seed) for seed in args.model_seeds]
    out_dir = args.run_root / "analysis"
    out_dir.mkdir(parents=True, exist_ok=True)
    with (out_dir / "esmfold2_target_only_holo_apo_pairs.csv").open("w", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=list(rows[0]))
        writer.writeheader()
        writer.writerows(rows)
    (out_dir / "esmfold2_target_only_holo_apo_summary.json").write_text(json.dumps(_summary(rows), indent=2, sort_keys=True) + "\n")
    print(f"[write] {out_dir / 'esmfold2_target_only_holo_apo_pairs.csv'}")
    print(f"[write] {out_dir / 'esmfold2_target_only_holo_apo_summary.json'}")


if __name__ == "__main__":
    main()
