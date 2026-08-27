#!/usr/bin/env python3
"""Stage matched official-AF3 BTK holo/apo inputs and a task manifest."""

from __future__ import annotations

import argparse
import csv
import json
import re
from pathlib import Path


REPO_ROOT = Path(__file__).resolve().parents[1]
DEFAULT_KD_FASTA = REPO_ROOT / "data/btk_kinase_domain_8fd9_construct.fasta"
DEFAULT_FL_FASTA = REPO_ROOT / "data/btk_full_length_p35991.fasta"
VALID_SEQUENCE = re.compile(r"^[A-Z]+$")


def read_fasta(path: Path) -> list[tuple[str, str]]:
    """Read a FASTA and return ordered `(identifier, sequence)` pairs."""
    records: list[tuple[str, str]] = []
    identifier: str | None = None
    chunks: list[str] = []
    for line in path.read_text(encoding="utf-8").splitlines():
        line = line.strip()
        if not line:
            continue
        if line.startswith(">"):
            if identifier is not None:
                records.append((identifier, "".join(chunks)))
            identifier = line[1:].split()[0]
            chunks = []
        else:
            if identifier is None:
                raise ValueError(f"Sequence before FASTA header in {path}")
            chunks.append(line)
    if identifier is not None:
        records.append((identifier, "".join(chunks)))
    if not records:
        raise ValueError(f"No FASTA records in {path}")
    for record_id, sequence in records:
        if not VALID_SEQUENCE.fullmatch(sequence):
            raise ValueError(f"Invalid protein sequence for {record_id!r} in {path}")
    return records


def safe_id(value: str) -> str:
    """Convert an identifier to an AF3/job-safe stable token."""
    token = re.sub(r"[^A-Za-z0-9_.-]+", "_", value).strip("_.-")
    if not token:
        raise ValueError(f"Identifier {value!r} has no safe characters")
    return token


def protein(component_id: str, sequence: str) -> dict:
    """Return an AF3 dialect-4 full-pipeline protein component."""
    return {
        "protein": {
            "id": component_id,
            "sequence": sequence,
            "modifications": [],
            "unpairedMsa": None,
            "pairedMsa": None,
            "templates": None,
        }
    }


def build_input(
    *,
    name: str,
    target_sequence: str,
    binder_sequence: str | None,
    holo: bool,
    model_seeds: list[int],
) -> dict:
    sequences = [protein("A", target_sequence)]
    if binder_sequence is not None:
        sequences.append(protein("B", binder_sequence))
    if holo:
        sequences.append({"ligand": {"id": "C", "ccdCodes": ["XQQ"]}})
    return {
        "dialect": "alphafold3",
        "version": 4,
        "name": name,
        "sequences": sequences,
        "modelSeeds": model_seeds,
        "bondedAtomPairs": None,
        "userCCD": None,
    }


def parse_seeds(value: str) -> list[int]:
    seeds = [int(item) for item in value.split(",") if item.strip()]
    if not seeds or any(seed < 0 for seed in seeds):
        raise ValueError("Provide one or more non-negative comma-separated model seeds")
    return seeds


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--kinase-fasta", type=Path, default=DEFAULT_KD_FASTA)
    parser.add_argument("--full-length-fasta", type=Path, default=DEFAULT_FL_FASTA)
    parser.add_argument(
        "--binder-fasta",
        type=Path,
        help="Optional multi-FASTA. Omit for target-only delta-SASA pairs.",
    )
    parser.add_argument("--output-root", type=Path, required=True)
    parser.add_argument("--model-seeds", default="817950683")
    args = parser.parse_args()

    kinase_records = read_fasta(args.kinase_fasta.resolve())
    full_length_records = read_fasta(args.full_length_fasta.resolve())
    if len(kinase_records) != 1 or len(full_length_records) != 1:
        raise ValueError("Target FASTA files must each contain exactly one sequence")
    kinase_sequence = kinase_records[0][1]
    full_length_sequence = full_length_records[0][1]
    if len(kinase_sequence) != 271 or len(full_length_sequence) != 659:
        raise ValueError(
            f"Expected kinase/full-length lengths 271/659; found "
            f"{len(kinase_sequence)}/{len(full_length_sequence)}"
        )
    binders: list[tuple[str, str | None]] = [("target_only", None)]
    if args.binder_fasta:
        binders = [(safe_id(name), sequence) for name, sequence in read_fasta(args.binder_fasta)]

    output_root = args.output_root.expanduser().resolve()
    input_root = output_root / "input"
    cache_root = output_root / "cache"
    raw_cache_root = output_root / "cache_raw"
    output_dir = output_root / "output"
    for path in (input_root, cache_root, raw_cache_root, output_dir):
        path.mkdir(parents=True, exist_ok=True)

    conditions = [
        ("kd_holo", kinase_sequence, True),
        ("kd_apo", kinase_sequence, False),
        ("fl_holo", full_length_sequence, True),
        ("fl_apo", full_length_sequence, False),
    ]
    seeds = parse_seeds(args.model_seeds)
    rows: list[dict[str, str | int]] = []
    for binder_id, binder_sequence in binders:
        for condition, target_sequence, holo in conditions:
            job_name = safe_id(f"btk_{condition}_{binder_id}")
            json_path = input_root / f"{job_name}.json"
            json_path.write_text(
                json.dumps(
                    build_input(
                        name=job_name,
                        target_sequence=target_sequence,
                        binder_sequence=binder_sequence,
                        holo=holo,
                        model_seeds=seeds,
                    ),
                    indent=2,
                )
                + "\n",
                encoding="utf-8",
            )
            rows.append(
                {
                    "task_index": len(rows),
                    "condition": condition,
                    "design_id": binder_id,
                    "job_name": job_name,
                    "json_path": str(json_path),
                    "cache_json_path": str(cache_root / f"{job_name}_data.json"),
                    "summary_json_path": str(
                        output_dir / job_name / f"{job_name}_summary_confidences.json"
                    ),
                    "model_cif_path": str(output_dir / job_name / f"{job_name}_model.cif"),
                }
            )

    manifest = output_root / "manifest.tsv"
    with manifest.open("w", newline="", encoding="utf-8") as handle:
        writer = csv.DictWriter(handle, fieldnames=list(rows[0]), delimiter="\t")
        writer.writeheader()
        writer.writerows(rows)
    print(f"staged {len(rows)} AF3 tasks under {output_root}")
    print(manifest)


if __name__ == "__main__":
    main()
