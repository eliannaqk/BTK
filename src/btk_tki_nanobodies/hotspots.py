"""Rank and spatially group positive delta-SASA residues."""

from __future__ import annotations

import csv
from pathlib import Path
from typing import Any, Iterable

import numpy as np

from .dsasa import ca_coordinates, load_protein_chain


def _first(row: dict[str, str], keys: tuple[str, ...]) -> str:
    for key in keys:
        value = row.get(key)
        if value not in {None, ""}:
            return str(value)
    raise ValueError(f"None of the required columns {keys} is present")


def read_dsasa_csv(path: Path | str) -> list[dict[str, Any]]:
    """Normalize maintained and historical dSASA CSV schemas."""
    with Path(path).open(newline="", encoding="utf-8") as handle:
        raw_rows = list(csv.DictReader(handle))
    normalized: list[dict[str, Any]] = []
    for raw in raw_rows:
        residue_id = int(_first(raw, ("res_id", "residue_id")))
        normalized.append(
            {
                "res_id": residue_id,
                "res_name": _first(
                    raw, ("holo_res_name", "res_name", "residue_name")
                ),
                "sasa_holo": float(_first(raw, ("sasa_holo", "sasa_bound"))),
                "sasa_apo": float(_first(raw, ("sasa_apo",))),
                "delta_sasa": float(
                    _first(raw, ("delta_sasa", "dsasa_holo_minus_apo", "dsasa"))
                ),
                "sequence_match": str(raw.get("sequence_match", "true")).lower()
                not in {"false", "0", "no"},
            }
        )
    return normalized


def load_prior_hotspots(path: Path | str | None) -> dict[int, list[str]]:
    """Return prior set IDs keyed by PDB/full-length residue number."""
    if path is None:
        return {}
    with Path(path).open(newline="", encoding="utf-8") as handle:
        rows = list(csv.DictReader(handle))
    output: dict[int, list[str]] = {}
    for row in rows:
        residue_id = int(row["pdb_author_residue"])
        output.setdefault(residue_id, []).append(str(row["set_id"]))
    return output


def assign_lobe(residue_id: int, *, n_lobe_end: int = 477) -> str:
    """Assign a coarse kinase lobe from PDB/canonical numbering."""
    return "N-lobe" if residue_id <= n_lobe_end else "C-lobe"


def rank_hotspots(
    rows: Iterable[dict[str, Any]],
    *,
    min_delta_sasa: float = 10.0,
    min_holo_sasa: float = 20.0,
    prior_hotspots: dict[int, list[str]] | None = None,
    require_sequence_match: bool = False,
    n_lobe_end: int = 477,
) -> list[dict[str, Any]]:
    """Filter and rank exposed holo-open residues."""
    prior = prior_hotspots or {}
    selected: list[dict[str, Any]] = []
    for row in rows:
        if float(row["delta_sasa"]) < min_delta_sasa:
            continue
        if float(row["sasa_holo"]) < min_holo_sasa:
            continue
        if require_sequence_match and not bool(row.get("sequence_match", True)):
            continue
        residue_id = int(row["res_id"])
        selected.append(
            {
                **row,
                "lobe": assign_lobe(residue_id, n_lobe_end=n_lobe_end),
                "previously_used": residue_id in prior,
                "previous_set_ids": ";".join(sorted(set(prior.get(residue_id, [])))),
            }
        )
    selected.sort(
        key=lambda row: (
            bool(row["previously_used"]),
            -float(row["delta_sasa"]),
            -float(row["sasa_holo"]),
            int(row["res_id"]),
        )
    )
    for rank, row in enumerate(selected, start=1):
        row["rank_unused_first"] = rank
    return selected


def compact_seed_patches(
    ranked_rows: Iterable[dict[str, Any]],
    coordinates: dict[int, np.ndarray],
    *,
    radius_angstrom: float = 15.0,
    max_members: int = 10,
) -> list[dict[str, Any]]:
    """Create non-transitive seed neighborhoods in holo CA geometry."""
    rows = [row for row in ranked_rows if int(row["res_id"]) in coordinates]
    by_id = {int(row["res_id"]): row for row in rows}
    remaining = set(by_id)
    patches: list[dict[str, Any]] = []
    while remaining:
        seed = min(
            remaining,
            key=lambda residue_id: (
                bool(by_id[residue_id]["previously_used"]),
                -float(by_id[residue_id]["delta_sasa"]),
                residue_id,
            ),
        )
        neighbors = [
            residue_id
            for residue_id in remaining
            if float(np.linalg.norm(coordinates[residue_id] - coordinates[seed]))
            <= radius_angstrom
        ]
        neighbors.sort(
            key=lambda residue_id: (
                bool(by_id[residue_id]["previously_used"]),
                -float(by_id[residue_id]["delta_sasa"]),
                residue_id,
            )
        )
        members = neighbors[:max_members]
        remaining.difference_update(neighbors)
        patches.append(
            {
                "patch_rank": len(patches) + 1,
                "seed_res_id": seed,
                "seed_label": f"{by_id[seed]['res_name']}{seed}",
                "lobe": by_id[seed]["lobe"],
                "member_res_ids": ";".join(str(value) for value in sorted(members)),
                "member_labels": ";".join(
                    f"{by_id[value]['res_name']}{value}" for value in sorted(members)
                ),
                "member_count": len(members),
                "unused_member_count": sum(
                    not bool(by_id[value]["previously_used"]) for value in members
                ),
                "total_delta_sasa": round(
                    sum(float(by_id[value]["delta_sasa"]) for value in members), 4
                ),
                "radius_angstrom": radius_angstrom,
            }
        )
    patches.sort(
        key=lambda row: (
            -int(row["unused_member_count"]),
            -float(row["total_delta_sasa"]),
        )
    )
    for rank, patch in enumerate(patches, start=1):
        patch["patch_rank"] = rank
    return patches


def load_ca_coordinates(path: Path | str, chain_id: str) -> dict[int, np.ndarray]:
    """Load holo CA coordinates for patch construction."""
    return ca_coordinates(load_protein_chain(path, chain_id))
