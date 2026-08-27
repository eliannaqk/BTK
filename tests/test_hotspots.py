"""Tests for hotspot ranking and spatial patch construction."""

from pathlib import Path

from btk_tki_nanobodies.hotspots import (
    compact_seed_patches,
    load_ca_coordinates,
    load_prior_hotspots,
    rank_hotspots,
    read_dsasa_csv,
)


ROOT = Path(__file__).resolve().parents[1]


def test_historical_schema_and_prior_annotation() -> None:
    rows = read_dsasa_csv(ROOT / "data/crystal_kd_holo_minus_apo_dsasa.csv")
    prior = load_prior_hotspots(ROOT / "data/previously_used_hotspots.csv")
    ranked = rank_hotspots(rows, prior_hotspots=prior)
    assert ranked
    assert any(row["previously_used"] for row in ranked)
    assert any(not row["previously_used"] for row in ranked)
    first_used = next(index for index, row in enumerate(ranked) if row["previously_used"])
    assert all(not row["previously_used"] for row in ranked[:first_used])


def test_compact_patches_are_nonempty() -> None:
    rows = read_dsasa_csv(ROOT / "data/crystal_kd_holo_minus_apo_dsasa.csv")
    prior = load_prior_hotspots(ROOT / "data/previously_used_hotspots.csv")
    ranked = rank_hotspots(rows, prior_hotspots=prior)
    coordinates = load_ca_coordinates(ROOT / "data/8fd9_btk_acalabrutinib_holo.cif", "A")
    patches = compact_seed_patches(ranked, coordinates, radius_angstrom=15.0)
    assert patches
    assert all(1 <= patch["member_count"] <= 10 for patch in patches)
