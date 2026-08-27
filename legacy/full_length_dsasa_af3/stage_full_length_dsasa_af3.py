#!/usr/bin/env python3
"""Stage AF3 apo/holo full-length BTK inputs for differential SASA analysis."""

from __future__ import annotations

import csv
import json
import os
from pathlib import Path


HUMAN_BTK_FULL = (
    "MAAVILESIFLKRSQQKKKTSPLNFKKRLFLLTVHKLSYYEYDFERGRRGSKKGSIDVEK"
    "ITCVETVVPEKNPPPERQIPRRGEESSEMEQISIIERFPYPFQVVYDEGPLYVFSPTEEL"
    "RKRWIHQLKNVIRYNSDLVQKYHPCFWIDGQYLCCSQTAKNAMGCQILENRNGSLKPGSS"
    "HRKTKKPLPPTPEEDQILKKPLPPEPAAAPVSTSELKKVVALYDYMPMNANDLQLRKGDE"
    "YFILEESNLPWWRARDKNGQEGYIPSNYVTEAEDSIEMYEWYSKHMTRSQAEQLLKQEGK"
    "EGGFIVRDSSKAGKYTVSVFAKSTGDPQGVIRHYVVCSTPQSQYYLAEKHLFSTIPELIN"
    "YHQHNSAGLISRLKYPVSQQNKNAPSTAGLGYGSWEIDPKDLTFLKELGTGQFGVVKYGK"
    "WRGQYDVAIKMIKEGSMSEDEFIEEAKVMMNLSHEKLVQLYGVCTKQRPIFIITEYMANG"
    "CLLNYLREMRHRFQTQQLLEMCKDVCEAMEYLESKQFLHRDLAARNCLVNDQGVVKVSDF"
    "GLSRYVLDDEYTSSVGSKFPVRWSPPEVLMYSKFSSKSDIWAFGVLMWEIYSLGKMPYER"
    "FTNSETAEHIAQGLRLYRPHLASEKVYTIMYSCWHEKADERPTFKILLSNILDVMDEES"
)

RUN_ROOT = Path(
    os.environ.get(
        "BTK_FL_DSASA_RUN_ROOT",
        "/home/eqk3/scratch_pi_ji225/eqk3/btk_full_length_dsasa_af3",
    )
)
SEED = 817950683


def build_af3_json(condition: str) -> dict:
    """Build an AF3 dialect-4 JSON for full-length BTK apo or holo."""
    name = f"btk_full_length_{condition}_af3_dsasa"
    sequences = [
        {
            "protein": {
                "id": "A",
                "sequence": HUMAN_BTK_FULL,
                "modifications": [],
                "unpairedMsa": None,
                "pairedMsa": None,
                "templates": None,
            }
        }
    ]
    if condition == "holo":
        sequences.append({"ligand": {"id": "C", "ccdCodes": ["XQQ"]}})
    return {
        "dialect": "alphafold3",
        "version": 4,
        "name": name,
        "sequences": sequences,
        "modelSeeds": [SEED],
        "bondedAtomPairs": None,
        "userCCD": None,
    }


def main() -> None:
    if len(HUMAN_BTK_FULL) != 659:
        raise ValueError(f"Expected full-length BTK length 659, got {len(HUMAN_BTK_FULL)}")
    input_root = RUN_ROOT / "input"
    cache_root = RUN_ROOT / "cache"
    output_root = RUN_ROOT / "output"
    for path in (input_root, cache_root, RUN_ROOT / "cache_raw", output_root):
        path.mkdir(parents=True, exist_ok=True)

    rows = []
    for task_index, condition in enumerate(["apo", "holo"]):
        job_name = f"btk_full_length_{condition}_af3_dsasa"
        job_input_dir = input_root / job_name
        job_output_dir = output_root / job_name
        job_input_dir.mkdir(parents=True, exist_ok=True)
        json_path = job_input_dir / f"{job_name}.json"
        json_path.write_text(json.dumps(build_af3_json(condition), indent=2), encoding="utf-8")
        rows.append(
            {
                "task_index": task_index,
                "condition": condition,
                "job_name": job_name,
                "json_path": json_path,
                "cache_json_path": cache_root / f"{job_name}_data.json",
                "summary_json_path": job_output_dir / f"{job_name}_summary_confidences.json",
                "model_cif_path": job_output_dir / f"{job_name}_model.cif",
                "job_output_dir": job_output_dir,
            }
        )

    manifest = RUN_ROOT / "manifest.tsv"
    with manifest.open("w", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=list(rows[0].keys()), delimiter="\t")
        writer.writeheader()
        writer.writerows(rows)
    print(f"[stage] run_root={RUN_ROOT}")
    print(f"[stage] manifest={manifest}")
    for row in rows:
        print(f"[stage] {row['condition']} json={row['json_path']}")


if __name__ == "__main__":
    main()
