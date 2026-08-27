#!/usr/bin/env python3
"""Aggregate BTK holo panel results and expose E3-B candidates to AF3."""

from __future__ import annotations

import argparse
import csv
import json
from pathlib import Path


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--campaign-root", type=Path, required=True)
    args = parser.parse_args()
    root = args.campaign_root.resolve()
    manifest = json.loads((root / "campaign_manifest.json").read_text())
    has_oob = "oob" in manifest.get("arms", [])
    rows = []
    missing = []
    for seed in manifest["seeds"]:
        e3b_path = root / f"seed_{seed}" / "e3b" / "result.json"
        oob_path = root / f"seed_{seed}" / "oob" / "result.json"
        if not e3b_path.exists() or (has_oob and not oob_path.exists()):
            missing.append(str(seed))
            continue
        e3b = json.loads(e3b_path.read_text())
        oob = json.loads(oob_path.read_text()) if has_oob else None
        e3b_score = float(e3b["primary_heldout_btk_vhh_mean_distogram_iptm_proxy"])
        row = {
            "seed": int(seed),
            "design_id": f"{manifest['study_id']}_seed{seed}",
            "trajectory_name": f"{manifest['study_id']}_seed{seed}",
            "binder_index": "0",
            "binder_seq": e3b["selected_binder_sequence"],
            "btk_vhh_distogram_iptm_proxy": e3b_score,
            "iptm": e3b_score,
            "i_ptm": e3b_score,
            "generator_btk_vhh_inversion_distogram_iptm_proxy": float(e3b["selected_btk_vhh_inversion_distogram_iptm_proxy"]),
            "oob_btk_vhh_distogram_iptm_proxy": "",
            "e3b_minus_oob_btk_vhh_distogram_iptm_proxy": "",
            "result_json": str(e3b_path),
        }
        if oob is not None:
            oob_score = float(oob["primary_heldout_btk_vhh_mean_distogram_iptm_proxy"])
            row["oob_btk_vhh_distogram_iptm_proxy"] = oob_score
            row["e3b_minus_oob_btk_vhh_distogram_iptm_proxy"] = e3b_score - oob_score
        rows.append(row)
    if missing:
        raise RuntimeError(f"panel is incomplete; missing OOB or E3-B results for seeds: {', '.join(missing)}")
    rows.sort(key=lambda row: (-float(row["iptm"]), int(row["seed"])))
    fields = list(rows[0]) if rows else ["seed", "design_id", "trajectory_name", "binder_index", "binder_seq", "iptm", "i_ptm"]
    for filename in ("panel_results.csv", "accepted.csv"):
        with (root / filename).open("w", newline="") as handle:
            writer = csv.DictWriter(handle, fieldnames=fields)
            writer.writeheader()
            writer.writerows(rows)
    threshold = float(manifest["af3_confirmation"]["generator_min_btk_vhh_distogram_iptm_proxy"])
    comparison = str(manifest["af3_confirmation"].get("generator_score_comparison", "greater_or_equal"))
    if comparison not in {"strictly_greater", "greater_or_equal"}:
        raise ValueError(f"unsupported generator score comparison {comparison!r}")
    if comparison == "strictly_greater":
        af3_rows = [row for row in rows if float(row["iptm"]) > threshold]
    else:
        af3_rows = [row for row in rows if float(row["iptm"]) >= threshold]
    with (root / "af3_candidates.csv").open("w", newline="") as handle:
        writer = csv.DictWriter(
            handle,
            fieldnames=["design_id", "binder_seq", "generator_btk_vhh_distogram_iptm_proxy"],
        )
        writer.writeheader()
        for row in af3_rows:
            writer.writerow({"design_id": row["design_id"], "binder_seq": row["binder_seq"], "generator_btk_vhh_distogram_iptm_proxy": row["iptm"]})
    summary = {
        "panel_seed_count": len(rows),
        "af3_candidate_count": len(af3_rows),
        "generator_min_btk_vhh_distogram_iptm_proxy": threshold,
        "generator_score_comparison": comparison,
        "af3_candidates_csv": str(root / "af3_candidates.csv"),
    }
    (root / "panel_summary.json").write_text(json.dumps(summary, indent=2, sort_keys=True) + "\n")
    print(json.dumps(summary, sort_keys=True))


if __name__ == "__main__":
    main()
