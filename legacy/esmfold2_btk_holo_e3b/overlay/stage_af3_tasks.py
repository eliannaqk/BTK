#!/usr/bin/env python3
"""Stage official AF3 holo or apo jobs from BTK ESMFold2 candidates."""

from __future__ import annotations

import argparse
import csv
import subprocess
import sys
from pathlib import Path


def _read_candidates(path: Path) -> list[dict[str, str]]:
    with path.open(newline="") as handle:
        rows = list(csv.DictReader(handle))
    required = {"design_id", "binder_seq"}
    if not rows:
        return []
    if not required.issubset(rows[0]):
        raise ValueError(f"candidate CSV must contain {sorted(required)}")
    seen: set[str] = set()
    result: list[dict[str, str]] = []
    for row in rows:
        design_id = str(row.get("design_id") or "").strip()
        sequence = str(row.get("binder_seq") or "").strip()
        if not design_id or not sequence:
            continue
        if design_id in seen:
            raise ValueError(f"duplicate AF3 design id {design_id!r}")
        seen.add(design_id)
        result.append({"design_id": design_id, "binder_seq": sequence})
    return result


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--kind", choices=("holo", "apo"), required=True)
    parser.add_argument("--candidates", type=Path, required=True)
    parser.add_argument("--af3-root", type=Path, required=True)
    parser.add_argument("--template", type=Path, required=True)
    parser.add_argument("--job-prefix", required=True)
    parser.add_argument("--stage-script", type=Path, required=True)
    parser.add_argument("--model-seed", default="817950683")
    args = parser.parse_args()
    candidates = _read_candidates(args.candidates.resolve())
    if not candidates:
        print("no candidates to stage")
        return
    af3_root = args.af3_root.resolve()
    fasta = af3_root / "input" / f"{args.kind}_binders.fasta"
    fasta.parent.mkdir(parents=True, exist_ok=True)
    with fasta.open("w") as handle:
        for row in candidates:
            handle.write(f">{row['design_id']}\n{row['binder_seq']}\n")
    subprocess.run(
        [
            sys.executable,
            str(args.stage_script.resolve()),
            "--template-json",
            str(args.template.resolve()),
            "--binder-fasta",
            str(fasta),
            "--af3-root",
            str(af3_root),
            "--job-prefix",
            args.job_prefix,
            "--seeds",
            str(args.model_seed),
        ],
        check=True,
    )
    task_manifest = af3_root / "task_manifest.tsv"
    with task_manifest.open("w", newline="") as handle:
        writer = csv.DictWriter(
            handle,
            delimiter="\t",
            fieldnames=[
                "task_index",
                "design_id",
                "job_name",
                "json_path",
                "cache_json_path",
                "summary_json_path",
                "job_output_dir",
            ],
        )
        writer.writeheader()
        for index, row in enumerate(candidates):
            job_name = f"{args.job_prefix}_{row['design_id']}"
            writer.writerow(
                {
                    "task_index": index,
                    "design_id": row["design_id"],
                    "job_name": job_name,
                    "json_path": str(af3_root / "input" / args.job_prefix / job_name / f"{job_name}.json"),
                    "cache_json_path": str(af3_root / "cache" / f"{job_name}_data.json"),
                    "summary_json_path": str(af3_root / "output" / job_name / f"{job_name}_summary_confidences.json"),
                    "job_output_dir": str(af3_root / "output" / job_name),
                }
            )
    print(task_manifest)


if __name__ == "__main__":
    main()
