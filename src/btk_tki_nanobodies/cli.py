"""Command-line interfaces for the maintained package."""

from __future__ import annotations

import argparse
from pathlib import Path

from .dsasa import compute_delta_sasa, write_csv, write_json
from .hotspots import (
    compact_seed_patches,
    load_ca_coordinates,
    load_prior_hotspots,
    rank_hotspots,
    read_dsasa_csv,
)


def compute_dsasa_main() -> None:
    """Run matched protein-only delta-SASA from the command line."""
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--holo", type=Path, required=True)
    parser.add_argument("--apo", type=Path, required=True)
    parser.add_argument("--holo-chain", default="A")
    parser.add_argument("--apo-chain", default="A")
    parser.add_argument("--probe-radius", type=float, default=1.4)
    parser.add_argument("--point-number", type=int, default=100)
    parser.add_argument("--output", type=Path, required=True)
    parser.add_argument("--summary", type=Path, required=True)
    args = parser.parse_args()
    rows, summary = compute_delta_sasa(
        args.holo,
        args.apo,
        holo_chain=args.holo_chain,
        apo_chain=args.apo_chain,
        probe_radius=args.probe_radius,
        point_number=args.point_number,
    )
    write_csv(rows, args.output)
    write_json(summary, args.summary)
    print(f"wrote {len(rows)} residues to {args.output}")


def rank_hotspots_main() -> None:
    """Rank positive delta-SASA residues and build compact holo patches."""
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--input", type=Path, required=True)
    parser.add_argument("--holo-structure", type=Path, required=True)
    parser.add_argument("--holo-chain", default="A")
    parser.add_argument("--prior-hotspots", type=Path)
    parser.add_argument("--min-delta-sasa", type=float, default=10.0)
    parser.add_argument("--min-holo-sasa", type=float, default=20.0)
    parser.add_argument("--require-sequence-match", action="store_true")
    parser.add_argument("--n-lobe-end", type=int, default=477)
    parser.add_argument("--patch-radius", type=float, default=15.0)
    parser.add_argument("--max-patch-members", type=int, default=10)
    parser.add_argument("--output", type=Path, required=True)
    parser.add_argument("--summary", type=Path, required=True)
    args = parser.parse_args()

    rows = read_dsasa_csv(args.input)
    prior = load_prior_hotspots(args.prior_hotspots)
    ranked = rank_hotspots(
        rows,
        min_delta_sasa=args.min_delta_sasa,
        min_holo_sasa=args.min_holo_sasa,
        prior_hotspots=prior,
        require_sequence_match=args.require_sequence_match,
        n_lobe_end=args.n_lobe_end,
    )
    if not ranked:
        raise SystemExit("No residues passed the hotspot thresholds")
    coordinates = load_ca_coordinates(args.holo_structure, args.holo_chain)
    patches = compact_seed_patches(
        ranked,
        coordinates,
        radius_angstrom=args.patch_radius,
        max_members=args.max_patch_members,
    )
    write_csv(ranked, args.output)
    write_json(
        {
            "input": str(args.input.resolve()),
            "holo_structure": str(args.holo_structure.resolve()),
            "min_delta_sasa": args.min_delta_sasa,
            "min_holo_sasa": args.min_holo_sasa,
            "require_sequence_match": args.require_sequence_match,
            "ranked_residue_count": len(ranked),
            "unused_residue_count": sum(not row["previously_used"] for row in ranked),
            "patch_method": "non-transitive CA neighborhood around ranked seed",
            "patches": patches,
        },
        args.summary,
    )
    print(f"wrote {len(ranked)} residues and {len(patches)} patches")
