#!/usr/bin/env python3
"""Select AF3-holo-confirmed BTK VHHs for mandatory apo confirmation."""

from __future__ import annotations

import argparse
import csv
import json
from pathlib import Path


def _float(value: str | None) -> float | None:
    try:
        return None if value in {None, ""} else float(value)
    except ValueError:
        return None


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--candidates", type=Path, required=True)
    parser.add_argument("--holo-metrics", type=Path, required=True)
    parser.add_argument("--output", type=Path, required=True)
    parser.add_argument("--minimum-iptm", type=float, default=0.80)
    parser.add_argument("--strict-minimum-iptm", action="store_true", help="Require native AF3 target--VHH iPTM strictly above the threshold.")
    parser.add_argument("--minimum-hotspot-hits", type=int, default=2)
    parser.add_argument("--summary", type=Path, required=True)
    args = parser.parse_args()
    with args.candidates.open(newline="") as handle:
        candidates = {row["design_id"]: row for row in csv.DictReader(handle) if row.get("design_id")}
    with args.holo_metrics.open(newline="") as handle:
        metrics = {row["design_id"]: row for row in csv.DictReader(handle) if row.get("design_id")}
    selected = []
    for design_id, candidate in candidates.items():
        metric = metrics.get(design_id, {})
        iptm = _float(metric.get("iptm_interface"))
        hits = _float(metric.get("hotspot_hit_count"))
        if iptm is None or hits is None:
            continue
        iptm_passes = iptm > args.minimum_iptm if args.strict_minimum_iptm else iptm >= args.minimum_iptm
        if iptm_passes and hits >= args.minimum_hotspot_hits:
            selected.append({"design_id": design_id, "binder_seq": candidate["binder_seq"], "holo_btk_vhh_iptm": iptm, "holo_hotspot_hit_count": int(hits)})
    selected.sort(key=lambda row: (-float(row["holo_btk_vhh_iptm"]), row["design_id"]))
    args.output.parent.mkdir(parents=True, exist_ok=True)
    with args.output.open("w", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=["design_id", "binder_seq", "holo_btk_vhh_iptm", "holo_hotspot_hit_count"])
        writer.writeheader()
        writer.writerows(selected)
    args.summary.write_text(
        json.dumps(
            {
                "generator_candidate_count": len(candidates),
                "holo_metric_count": len(metrics),
                "apo_confirmation_count": len(selected),
                "minimum_holo_iptm": args.minimum_iptm,
                "holo_iptm_comparison": "strictly_greater" if args.strict_minimum_iptm else "greater_or_equal",
                "minimum_c_lobe_hotspot_hits": args.minimum_hotspot_hits,
            },
            indent=2,
            sort_keys=True,
        )
        + "\n"
    )
    print(len(selected))


if __name__ == "__main__":
    main()
