#!/usr/bin/env python3
"""Rank local kinase-domain holo-open surface patches from matched dSASA.

The primary signal is measured on the exact 271-residue 8FD9 target in five
matched ESMFold2 BTK+XQQ versus apo folds. Full-length AF3 and 8FD9-versus-
1K2P crystal dSASA values are retained as independent context, not averaged
with the exact-target signal. The principal patch is a non-transitive 20 A
local surface-plane neighborhood around a meaningful exact-target dSASA seed:
residues must be on the same solvent-facing side and remain within a shallow
normal offset. The plane is defined by a residue's solvent-exposed atom
centroid and its C-alpha-to-surface direction. A raw C-alpha sphere is also retained only as a
diagnostic, because it can join opposite faces of a thin kinase domain.
"""

from __future__ import annotations

import argparse
import csv
import json
from pathlib import Path
from statistics import mean, median
from typing import Any

import biotite.structure as struc
import biotite.structure.io.pdbx as pdbx
import numpy as np
from biotite.structure import filter_amino_acids, sasa


DEFAULT_RUN_ROOT = Path(
    "/home/eqk3/project_pi_mg269/eqk3/esmfold2_scratch/outputs/"
    "btk_esmfold2_target_only_holo_apo_20260719T201220Z"
)
DEFAULT_FULL_LENGTH = Path(
    "/home/eqk3/MDK_mber/BTK/reports/full_length_dsasa/full_length_af3_dsasa.csv"
)
DEFAULT_CRYSTAL = Path(
    "/home/eqk3/MDK_mber/BTK/data/btk/dsasa_analysis_results.csv"
)
PDB_OFFSET = 394


def _load_chain_a(path: Path) -> struc.AtomArray:
    cif = pdbx.CIFFile.read(str(path))
    atoms = pdbx.get_structure(list(cif.values())[0], model=1)
    protein = atoms[filter_amino_acids(atoms)]
    chain_a = protein[protein.chain_id == "A"]
    residue_ids = struc.get_residues(chain_a)[0]
    if len(residue_ids) != 271 or list(residue_ids) != list(range(1, 272)):
        raise ValueError(f"Expected 271 target positions 1..271 in {path}, found {len(residue_ids)}")
    return chain_a


def _residue_sasa(atoms: struc.AtomArray) -> dict[int, tuple[str, float]]:
    values = sasa(atoms, probe_radius=1.4, point_number=100)
    result: dict[int, tuple[str, float]] = {}
    for residue_id in struc.get_residues(atoms)[0]:
        mask = atoms.res_id == residue_id
        result[int(residue_id)] = (str(atoms.res_name[mask][0]), float(np.nansum(values[mask])))
    return result


def _ca_coordinates(atoms: struc.AtomArray) -> dict[int, np.ndarray]:
    ca = atoms[atoms.atom_name == "CA"]
    result = {int(atom.res_id): np.asarray(atom.coord, dtype=float) for atom in ca}
    if len(result) != 271:
        raise ValueError(f"Expected one CA for every target position, found {len(result)}")
    return result


def _surface_points_and_normals(
    atoms: struc.AtomArray,
    ca_coordinates: dict[int, np.ndarray],
) -> tuple[dict[int, np.ndarray], dict[int, np.ndarray]]:
    """Return a solvent-facing point and outward normal for every residue.

    Atom SASA weights select the exposed side of a residue.  A C-alpha to this
    point vector is a local, readily auditable approximation to its surface
    normal; the kinase-C-alpha-centroid vector is used only as a degenerate
    fallback.
    """
    atom_sasa = np.nan_to_num(sasa(atoms, probe_radius=1.4, point_number=100), nan=0.0)
    domain_centroid = np.mean(np.stack(list(ca_coordinates.values())), axis=0)
    surface_points: dict[int, np.ndarray] = {}
    normals: dict[int, np.ndarray] = {}
    for position, ca in ca_coordinates.items():
        mask = atoms.res_id == position
        weights = atom_sasa[mask]
        coords = np.asarray(atoms.coord[mask], dtype=float)
        if float(weights.sum()) > 0:
            point = np.average(coords, axis=0, weights=weights)
        else:
            point = ca
        normal = point - ca
        if float(np.linalg.norm(normal)) < 1e-6:
            normal = ca - domain_centroid
        normals[position] = normal / np.linalg.norm(normal)
        surface_points[position] = point
    return surface_points, normals


def _cif(run_root: Path, seed: int, state: str) -> Path:
    target = "btk_target_only_holo_xqq" if state == "holo" else "btk_target_only_apo"
    return run_root / f"seed_{seed}" / "targets" / target / "structures" / f"{target}_esmfold2.cif"


def _source_table(path: Path, holo_column: str, dsasa_column: str) -> dict[int, dict[str, float | str]]:
    with path.open(newline="") as handle:
        result: dict[int, dict[str, float | str]] = {}
        for row in csv.DictReader(handle):
            result[int(row["res_id"])] = {
                "res_name": row["res_name"],
                "holo_sasa": float(row[holo_column]),
                "dsasa": float(row[dsasa_column]),
            }
    return result


def _round(value: float | None, digits: int = 3) -> float | None:
    return None if value is None else round(float(value), digits)


def _meaningful(*, dsasa: float | None, holo_sasa: float | None, threshold: float) -> bool:
    return dsasa is not None and holo_sasa is not None and dsasa >= threshold and holo_sasa >= 20.0


def _patches(
    rows: list[dict[str, Any]],
    coordinates: dict[int, np.ndarray],
    radius: float,
    *,
    plane_half_thickness: float | None = None,
    minimum_normal_cosine: float | None = None,
    normals: dict[int, np.ndarray] | None = None,
) -> list[dict[str, Any]]:
    by_position = {int(row["target_position"]): row for row in rows}
    remaining = {
        int(row["target_position"])
        for row in rows
        if bool(row["meaningful_exact_esmfold2"])
    }
    if normals is None:
        domain_centroid = np.mean(np.stack(list(coordinates.values())), axis=0)
        normals = {
            position: (coordinate - domain_centroid) / np.linalg.norm(coordinate - domain_centroid)
            for position, coordinate in coordinates.items()
        }
    patches = []
    while remaining:
        center = max(
            remaining,
            key=lambda position: (
                float(by_position[position]["exact_esm_dsasa_mean"]),
                float(by_position[position]["exact_esm_holo_sasa_mean"]),
                -position,
            ),
        )
        def _in_neighborhood(position: int) -> bool:
            displacement = coordinates[position] - coordinates[center]
            if plane_half_thickness is None:
                return float(np.linalg.norm(displacement)) <= radius
            normal_offset = abs(float(np.dot(displacement, normals[center])))
            tangential_radius = float(
                np.linalg.norm(displacement - np.dot(displacement, normals[center]) * normals[center])
            )
            normal_cosine = float(np.dot(normals[position], normals[center]))
            return (
                tangential_radius <= radius
                and normal_offset <= plane_half_thickness
                and normal_cosine >= float(minimum_normal_cosine)
            )

        members = sorted(position for position in remaining if _in_neighborhood(position))
        member_rows = [by_position[position] for position in members]
        remaining.difference_update(members)
        patches.append(
            {
                "center_target_position": center,
                "center_pdb_residue": center + PDB_OFFSET,
                "center_residue": by_position[center]["target_residue"],
                "in_plane_radius_angstrom": radius,
                "plane_half_thickness_angstrom": plane_half_thickness,
                "minimum_outward_normal_cosine": minimum_normal_cosine,
                "meaningful_exact_esm_member_count": len(member_rows),
                "member_target_positions": members,
                "member_pdb_residues": [position + PDB_OFFSET for position in members],
                "member_residue_labels": [f"{row['target_residue']}{row['target_position']}" for row in member_rows],
                "exact_esm_dsasa_sum": _round(sum(float(row["exact_esm_dsasa_mean"]) for row in member_rows)),
                "exact_esm_dsasa_mean": _round(mean(float(row["exact_esm_dsasa_mean"]) for row in member_rows)),
                "exact_esm_holo_sasa_sum": _round(sum(float(row["exact_esm_holo_sasa_mean"]) for row in member_rows)),
                "full_length_meaningful_member_count": sum(bool(row["meaningful_full_length_af3"]) for row in member_rows),
                "crystal_meaningful_member_count": sum(bool(row["meaningful_crystal_kd"]) for row in member_rows),
                "three_source_meaningful_member_count": sum(bool(row["meaningful_all_three_sources"]) for row in member_rows),
                "full_length_dsasa_sum": _round(
                    sum(float(row["full_length_dsasa"]) for row in member_rows if row["full_length_dsasa"] is not None)
                ),
                "crystal_dsasa_sum": _round(
                    sum(float(row["crystal_dsasa"]) for row in member_rows if row["crystal_dsasa"] is not None)
                ),
            }
        )
    patches.sort(
        key=lambda row: (
            -int(row["three_source_meaningful_member_count"]),
            -int(row["meaningful_exact_esm_member_count"]),
            -float(row["exact_esm_dsasa_sum"]),
        )
    )
    for index, patch in enumerate(patches, start=1):
        patch["patch_rank"] = index
    return patches


def _surface_connected_components(
    rows: list[dict[str, Any]],
    coordinates: dict[int, np.ndarray],
    connection_radius: float,
    coverage_radius: float,
) -> list[dict[str, Any]]:
    """Find continuous positive-dSASA surface groups without through-protein jumps.

    Meaningful residues are connected only by local C-alpha steps.  We then
    retain whether one member can cover the entire connected group with a 20 A
    C-alpha footprint.  This complements the tangent-plane disk: it prevents
    a single large disk from being interpreted as one epitope when its
    positive residues are not locally connected.
    """
    by_position = {int(row["target_position"]): row for row in rows}
    unvisited = {
        position
        for position, row in by_position.items()
        if bool(row["meaningful_exact_esmfold2"])
    }
    components: list[dict[str, Any]] = []
    while unvisited:
        seed = min(unvisited)
        unvisited.remove(seed)
        queue = [seed]
        members: list[int] = []
        while queue:
            position = queue.pop()
            members.append(position)
            neighbors = [
                candidate
                for candidate in unvisited
                if float(np.linalg.norm(coordinates[position] - coordinates[candidate])) <= connection_radius
            ]
            for candidate in neighbors:
                unvisited.remove(candidate)
                queue.append(candidate)
        members.sort()
        member_rows = [by_position[position] for position in members]
        maximum_distance_by_center = {
            center: max(float(np.linalg.norm(coordinates[center] - coordinates[position])) for position in members)
            for center in members
        }
        covering_centers = [
            center for center, maximum_distance in maximum_distance_by_center.items() if maximum_distance <= coverage_radius
        ]
        components.append(
            {
                "connection_ca_angstrom": connection_radius,
                "coverage_radius_ca_angstrom": coverage_radius,
                "meaningful_exact_esm_member_count": len(member_rows),
                "member_target_positions": members,
                "member_pdb_residues": [position + PDB_OFFSET for position in members],
                "member_residue_labels": [f"{row['target_residue']}{row['target_position']}" for row in member_rows],
                "exact_esm_dsasa_sum": _round(sum(float(row["exact_esm_dsasa_mean"]) for row in member_rows)),
                "exact_esm_holo_sasa_sum": _round(sum(float(row["exact_esm_holo_sasa_mean"]) for row in member_rows)),
                "full_length_meaningful_member_count": sum(bool(row["meaningful_full_length_af3"]) for row in member_rows),
                "crystal_meaningful_member_count": sum(bool(row["meaningful_crystal_kd"]) for row in member_rows),
                "three_source_meaningful_member_count": sum(bool(row["meaningful_all_three_sources"]) for row in member_rows),
                "covering_center_target_positions": sorted(covering_centers),
                "covering_center_pdb_residues": [position + PDB_OFFSET for position in sorted(covering_centers)],
                "minimum_member_center_maximum_ca_distance_angstrom": _round(min(maximum_distance_by_center.values())),
                "maximum_member_pair_ca_distance_angstrom": _round(max(maximum_distance_by_center.values())),
            }
        )
    components.sort(
        key=lambda row: (
            -int(row["three_source_meaningful_member_count"]),
            -int(row["meaningful_exact_esm_member_count"]),
            -float(row["exact_esm_dsasa_sum"]),
        )
    )
    for index, component in enumerate(components, start=1):
        component["component_rank"] = index
    return components


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--run-root", type=Path, default=DEFAULT_RUN_ROOT)
    parser.add_argument("--full-length-csv", type=Path, default=DEFAULT_FULL_LENGTH)
    parser.add_argument("--crystal-csv", type=Path, default=DEFAULT_CRYSTAL)
    parser.add_argument("--out-dir", type=Path, required=True)
    parser.add_argument("--model-seeds", type=int, nargs="+", default=[0, 1, 2, 3, 4])
    parser.add_argument("--radius-ca-angstrom", type=float, default=20.0)
    parser.add_argument("--plane-half-thickness-angstrom", type=float, default=7.0)
    parser.add_argument("--minimum-normal-cosine", type=float, default=0.25)
    parser.add_argument("--surface-connectivity-ca-angstrom", type=float, default=9.0)
    parser.add_argument("--minimum-dsasa", type=float, default=5.0)
    parser.add_argument("--minimum-positive-fraction", type=float, default=0.8)
    args = parser.parse_args()
    if (
        args.radius_ca_angstrom <= 0
        or args.plane_half_thickness_angstrom <= 0
        or args.surface_connectivity_ca_angstrom <= 0
        or not -1 <= args.minimum_normal_cosine <= 1
        or args.minimum_dsasa <= 0
        or not 0 < args.minimum_positive_fraction <= 1
    ):
        raise ValueError("radius, dSASA threshold, and positive fraction must be positive")

    full_length = _source_table(args.full_length_csv, "sasa_holo", "dsasa_holo_minus_apo")
    crystal = _source_table(args.crystal_csv, "sasa_bound", "dsasa")
    per_seed: list[dict[int, tuple[str, float, float]]] = []
    reference_coordinates: dict[int, np.ndarray] | None = None
    reference_surface_points: dict[int, np.ndarray] | None = None
    reference_surface_normals: dict[int, np.ndarray] | None = None
    for seed in args.model_seeds:
        holo_atoms = _load_chain_a(_cif(args.run_root, seed, "holo"))
        apo_atoms = _load_chain_a(_cif(args.run_root, seed, "apo"))
        holo_sasa, apo_sasa = _residue_sasa(holo_atoms), _residue_sasa(apo_atoms)
        per_seed.append(
            {
                position: (
                    holo_sasa[position][0],
                    holo_sasa[position][1],
                    holo_sasa[position][1] - apo_sasa[position][1],
                )
                for position in range(1, 272)
            }
        )
        if reference_coordinates is None:
            reference_coordinates = _ca_coordinates(holo_atoms)
            reference_surface_points, reference_surface_normals = _surface_points_and_normals(
                holo_atoms, reference_coordinates
            )
    assert reference_coordinates is not None and reference_surface_points is not None and reference_surface_normals is not None

    rows: list[dict[str, Any]] = []
    for position in range(1, 272):
        values = [seed[position] for seed in per_seed]
        target_residue = str(values[0][0])
        holo_values = [float(value[1]) for value in values]
        dsasa_values = [float(value[2]) for value in values]
        pdb_residue = position + PDB_OFFSET
        full = full_length.get(pdb_residue)
        crystal_row = crystal.get(pdb_residue)
        positive_fraction = sum(value > 0 for value in dsasa_values) / len(dsasa_values)
        exact_holo = mean(holo_values)
        exact_dsasa = mean(dsasa_values)
        meaningful_exact = (
            exact_dsasa >= args.minimum_dsasa
            and exact_holo >= 20.0
            and positive_fraction >= args.minimum_positive_fraction
        )
        full_holo = None if full is None else float(full["holo_sasa"])
        full_dsasa = None if full is None else float(full["dsasa"])
        crystal_holo = None if crystal_row is None else float(crystal_row["holo_sasa"])
        crystal_dsasa = None if crystal_row is None else float(crystal_row["dsasa"])
        meaningful_full = _meaningful(dsasa=full_dsasa, holo_sasa=full_holo, threshold=args.minimum_dsasa)
        meaningful_crystal = _meaningful(dsasa=crystal_dsasa, holo_sasa=crystal_holo, threshold=args.minimum_dsasa)
        rows.append(
            {
                "target_position": position,
                "pdb_residue": pdb_residue,
                "target_residue": target_residue,
                "exact_esm_holo_sasa_mean": _round(exact_holo),
                "exact_esm_holo_sasa_median": _round(median(holo_values)),
                "exact_esm_dsasa_mean": _round(exact_dsasa),
                "exact_esm_dsasa_median": _round(median(dsasa_values)),
                "exact_esm_dsasa_min": _round(min(dsasa_values)),
                "exact_esm_dsasa_max": _round(max(dsasa_values)),
                "exact_esm_positive_seed_count": int(sum(value > 0 for value in dsasa_values)),
                "exact_esm_positive_fraction": _round(positive_fraction),
                "full_length_residue": None if full is None else str(full["res_name"]),
                "full_length_holo_sasa": _round(full_holo),
                "full_length_dsasa": _round(full_dsasa),
                "crystal_residue": None if crystal_row is None else str(crystal_row["res_name"]),
                "crystal_holo_sasa": _round(crystal_holo),
                "crystal_dsasa": _round(crystal_dsasa),
                "meaningful_exact_esmfold2": meaningful_exact,
                "meaningful_full_length_af3": meaningful_full,
                "meaningful_crystal_kd": meaningful_crystal,
                "meaningful_all_three_sources": meaningful_exact and meaningful_full and meaningful_crystal,
            }
        )

    planar_patches = _patches(
        rows,
        reference_surface_points,
        args.radius_ca_angstrom,
        plane_half_thickness=args.plane_half_thickness_angstrom,
        minimum_normal_cosine=args.minimum_normal_cosine,
        normals=reference_surface_normals,
    )
    raw_ca_patches = _patches(rows, reference_coordinates, args.radius_ca_angstrom)
    connected_components = _surface_connected_components(
        rows,
        reference_coordinates,
        args.surface_connectivity_ca_angstrom,
        args.radius_ca_angstrom,
    )
    args.out_dir.mkdir(parents=True, exist_ok=True)
    rows.sort(key=lambda row: int(row["target_position"]))
    with (args.out_dir / "btk_kinase_dsasa_all_residues.csv").open("w", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=list(rows[0]))
        writer.writeheader()
        writer.writerows(rows)
    with (args.out_dir / "btk_kinase_dsasa_20a_planar_surface_patches.csv").open("w", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=list(planar_patches[0]) if planar_patches else ["patch_rank"])
        writer.writeheader()
        writer.writerows(planar_patches)
    with (args.out_dir / "btk_kinase_dsasa_20a_ca_sphere_diagnostic.csv").open("w", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=list(raw_ca_patches[0]) if raw_ca_patches else ["patch_rank"])
        writer.writeheader()
        writer.writerows(raw_ca_patches)
    with (args.out_dir / "btk_kinase_dsasa_9a_connected_surface_components.csv").open("w", newline="") as handle:
        writer = csv.DictWriter(
            handle, fieldnames=list(connected_components[0]) if connected_components else ["component_rank"]
        )
        writer.writeheader()
        writer.writerows(connected_components)
    summary = {
        "method": {
            "exact_target": "five matched target-only ESMFold2 BTK+XQQ versus BTK apo folds",
            "primary_meaningful_definition": {
                "mean_dsasa_holo_minus_apo_at_least_a2": args.minimum_dsasa,
                "holo_sasa_at_least_a2": 20.0,
                "positive_dsasa_fraction_at_least": args.minimum_positive_fraction,
            },
            "patch_geometry": "greedy non-transitive local surface-plane neighborhoods of meaningful exact-target residues; each plane normal is its CA-to-SASA-weighted-exposed-atom-centroid outward vector",
            "in_plane_radius_angstrom": args.radius_ca_angstrom,
            "plane_half_thickness_angstrom": args.plane_half_thickness_angstrom,
            "minimum_outward_normal_cosine": args.minimum_normal_cosine,
            "raw_ca_sphere_diagnostic": "separate output; not suitable for epitope selection on its own",
            "connected_surface_components": {
                "meaning": "meaningful exact-target residues joined by local CA steps, with a 20 A single-center coverage check",
                "connection_ca_angstrom": args.surface_connectivity_ca_angstrom,
                "coverage_radius_ca_angstrom": args.radius_ca_angstrom,
            },
            "pdb_mapping": "exact target position + 394",
            "context_sources": {
                "full_length_af3": str(args.full_length_csv),
                "crystal_kd": str(args.crystal_csv),
            },
        },
        "model_seeds": args.model_seeds,
        "meaningful_exact_esmfold2_residue_count": sum(bool(row["meaningful_exact_esmfold2"]) for row in rows),
        "meaningful_all_three_source_residue_count": sum(bool(row["meaningful_all_three_sources"]) for row in rows),
        "planar_patches": planar_patches,
        "raw_ca_sphere_diagnostic_patches": raw_ca_patches,
        "connected_surface_components": connected_components,
    }
    (args.out_dir / "btk_kinase_dsasa_20a_planar_surface_patches.json").write_text(
        json.dumps(summary, indent=2, sort_keys=True) + "\n"
    )
    print(
        json.dumps(
            {
                "planar_patch_count": len(planar_patches),
                "connected_surface_component_count": len(connected_components),
                **summary,
            },
            indent=2,
            sort_keys=True,
        )
    )


if __name__ == "__main__":
    main()
