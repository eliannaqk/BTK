"""Protein-only per-residue delta-SASA calculations.

Ligands and all other non-amino-acid components are removed from both input
structures. Positive delta-SASA therefore reports conformational exposure in
the holo protein conformation rather than burial by the ligand itself.
"""

from __future__ import annotations

import csv
import hashlib
import json
from pathlib import Path
from typing import Any, Iterable

import biotite.structure as struc
import numpy as np
from biotite.structure import filter_amino_acids, sasa, superimpose
from biotite.structure.io import pdb, pdbx


def sha256_file(path: Path) -> str:
    """Return the SHA-256 digest for *path*."""
    digest = hashlib.sha256()
    with path.open("rb") as handle:
        for chunk in iter(lambda: handle.read(1024 * 1024), b""):
            digest.update(chunk)
    return digest.hexdigest()


def _load_first_model(path: Path) -> Any:
    suffix = path.suffix.lower()
    if suffix in {".cif", ".mmcif"}:
        cif_file = pdbx.CIFFile.read(str(path))
        if not cif_file:
            raise ValueError(f"No data blocks found in {path}")
        return pdbx.get_structure(list(cif_file.values())[0], model=1)
    if suffix in {".pdb", ".ent"}:
        return pdb.PDBFile.read(str(path)).get_structure(model=1)
    raise ValueError(f"Unsupported structure format for {path}; use CIF/mmCIF or PDB")


def load_protein_chain(path: Path | str, chain_id: str) -> Any:
    """Load one protein chain from the first model of a CIF/mmCIF/PDB file."""
    structure_path = Path(path).expanduser().resolve()
    if not structure_path.is_file():
        raise FileNotFoundError(structure_path)
    atoms = _load_first_model(structure_path)
    protein = atoms[filter_amino_acids(atoms)]
    chain = protein[protein.chain_id == chain_id]
    if len(chain) == 0:
        chains = sorted(set(str(value) for value in protein.chain_id.tolist()))
        raise ValueError(
            f"No protein atoms for chain {chain_id!r} in {structure_path}; "
            f"available protein chains={chains}"
        )
    return chain


def residue_sasa(
    atoms: Any,
    *,
    probe_radius: float = 1.4,
    point_number: int = 100,
) -> dict[int, dict[str, Any]]:
    """Sum atom-level SASA by residue author number."""
    if point_number < 4:
        raise ValueError("point_number must be at least 4")
    atom_sasa = sasa(atoms, probe_radius=probe_radius, point_number=point_number)
    residue_ids, residue_names = struc.get_residues(atoms)
    output: dict[int, dict[str, Any]] = {}
    for residue_id, residue_name in zip(residue_ids.tolist(), residue_names.tolist()):
        numeric_id = int(residue_id)
        if numeric_id in output:
            raise ValueError(
                f"Duplicate residue number {numeric_id}; select one chain and avoid insertion-code collisions"
            )
        mask = atoms.res_id == residue_id
        output[numeric_id] = {
            "res_name": str(residue_name),
            "sasa": float(np.nansum(atom_sasa[mask])),
        }
    return output


def ca_coordinates(atoms: Any) -> dict[int, np.ndarray]:
    """Return one CA coordinate per residue author number."""
    coordinates: dict[int, np.ndarray] = {}
    for atom in atoms[atoms.atom_name == "CA"]:
        residue_id = int(atom.res_id)
        if residue_id in coordinates:
            raise ValueError(f"Multiple CA atoms for residue {residue_id}")
        coordinates[residue_id] = np.asarray(atom.coord, dtype=float)
    return coordinates


def ca_alignment_rmsd(mobile: Any, target: Any) -> tuple[float | None, int]:
    """Return CA RMSD after matching by residue number, plus match count."""
    mobile_ca = ca_coordinates(mobile)
    target_ca = ca_coordinates(target)
    common = sorted(set(mobile_ca) & set(target_ca))
    if len(common) < 3:
        return None, len(common)
    mobile_coords = np.stack([mobile_ca[residue_id] for residue_id in common])
    target_coords = np.stack([target_ca[residue_id] for residue_id in common])
    fitted, _ = superimpose(target_coords, mobile_coords)
    return float(struc.rmsd(target_coords, fitted)), len(common)


def compute_delta_sasa(
    holo_path: Path | str,
    apo_path: Path | str,
    *,
    holo_chain: str = "A",
    apo_chain: str = "A",
    probe_radius: float = 1.4,
    point_number: int = 100,
) -> tuple[list[dict[str, Any]], dict[str, Any]]:
    """Compute matched residue SASA and `holo - apo` delta-SASA.

    Residues are matched by author residue number. Residue identity mismatches
    are retained and explicitly flagged because engineered BTK constructs can
    differ from apo or canonical sequences.
    """
    holo = load_protein_chain(holo_path, holo_chain)
    apo = load_protein_chain(apo_path, apo_chain)
    holo_values = residue_sasa(
        holo, probe_radius=probe_radius, point_number=point_number
    )
    apo_values = residue_sasa(
        apo, probe_radius=probe_radius, point_number=point_number
    )
    common = sorted(set(holo_values) & set(apo_values))
    if not common:
        raise ValueError("Holo and apo structures have no shared residue numbers")

    rows: list[dict[str, Any]] = []
    for residue_id in common:
        holo_name = str(holo_values[residue_id]["res_name"])
        apo_name = str(apo_values[residue_id]["res_name"])
        holo_sasa = float(holo_values[residue_id]["sasa"])
        apo_sasa = float(apo_values[residue_id]["sasa"])
        rows.append(
            {
                "res_id": residue_id,
                "holo_res_name": holo_name,
                "apo_res_name": apo_name,
                "sequence_match": holo_name == apo_name,
                "sasa_holo": round(holo_sasa, 4),
                "sasa_apo": round(apo_sasa, 4),
                "delta_sasa": round(holo_sasa - apo_sasa, 4),
            }
        )
    rows.sort(key=lambda row: (-float(row["delta_sasa"]), int(row["res_id"])))

    rmsd, matched_ca_count = ca_alignment_rmsd(apo, holo)
    holo_file = Path(holo_path).expanduser().resolve()
    apo_file = Path(apo_path).expanduser().resolve()
    summary = {
        "definition": "protein-only SASA(holo conformation) - protein-only SASA(apo conformation)",
        "non_protein_atoms_included": False,
        "probe_radius_angstrom": probe_radius,
        "point_number": point_number,
        "holo": {
            "path": str(holo_file),
            "chain": holo_chain,
            "sha256": sha256_file(holo_file),
            "residue_count": len(holo_values),
        },
        "apo": {
            "path": str(apo_file),
            "chain": apo_chain,
            "sha256": sha256_file(apo_file),
            "residue_count": len(apo_values),
        },
        "common_residue_count": len(common),
        "identity_mismatch_count": sum(not bool(row["sequence_match"]) for row in rows),
        "matched_ca_count": matched_ca_count,
        "ca_alignment_rmsd_angstrom": None if rmsd is None else round(rmsd, 4),
        "positive_delta_ge_5_holo_sasa_ge_20_count": sum(
            float(row["delta_sasa"]) >= 5.0 and float(row["sasa_holo"]) >= 20.0
            for row in rows
        ),
        "positive_delta_ge_10_holo_sasa_ge_20_count": sum(
            float(row["delta_sasa"]) >= 10.0 and float(row["sasa_holo"]) >= 20.0
            for row in rows
        ),
    }
    return rows, summary


def write_csv(rows: Iterable[dict[str, Any]], path: Path | str) -> None:
    """Write a non-empty sequence of dictionaries to CSV."""
    output_path = Path(path)
    materialized = list(rows)
    if not materialized:
        raise ValueError("Cannot write an empty CSV")
    output_path.parent.mkdir(parents=True, exist_ok=True)
    with output_path.open("w", newline="", encoding="utf-8") as handle:
        writer = csv.DictWriter(handle, fieldnames=list(materialized[0]))
        writer.writeheader()
        writer.writerows(materialized)


def write_json(value: Any, path: Path | str) -> None:
    """Write deterministic indented JSON."""
    output_path = Path(path)
    output_path.parent.mkdir(parents=True, exist_ok=True)
    output_path.write_text(
        json.dumps(value, indent=2, sort_keys=True) + "\n", encoding="utf-8"
    )
