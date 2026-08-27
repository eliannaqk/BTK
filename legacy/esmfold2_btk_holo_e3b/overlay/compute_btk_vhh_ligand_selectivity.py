#!/usr/bin/env python3
"""Compare AF3 BTK--VHH chain-pair iPTM in holo and apo conditions.

The holo request contains XQQ as a third component. This campaign therefore
uses AF3's A--B chain-pair iPTM, not the complex-wide iPTM, for both the holo
gate and holo-minus-apo selectivity score.
"""

from __future__ import annotations

import argparse
import csv
import json
import math
from pathlib import Path
from typing import Any

import numpy as np


def _read_csv(path: Path) -> list[dict[str, str]]:
    with path.open(newline="") as handle:
        return list(csv.DictReader(handle))


def _float(value: object) -> float | None:
    try:
        result = float(value)
    except (TypeError, ValueError):
        return None
    return result if math.isfinite(result) else None


def _otsu_threshold(values: list[float], bins: int) -> float:
    histogram, edges = np.histogram(values, bins=bins)
    centers = (edges[:-1] + edges[1:]) / 2
    total = int(histogram.sum())
    sum_total = float((histogram * centers).sum())
    sum_background = 0.0
    weight_background = 0.0
    best_variance = -1.0
    threshold = float(centers[0])
    for index, count in enumerate(histogram):
        weight_background += int(count)
        if weight_background == 0:
            continue
        weight_foreground = total - weight_background
        if weight_foreground == 0:
            break
        sum_background += float(count) * float(centers[index])
        mean_background = sum_background / weight_background
        mean_foreground = (sum_total - sum_background) / weight_foreground
        variance = weight_background * weight_foreground * (mean_background - mean_foreground) ** 2
        if variance > best_variance:
            best_variance = variance
            threshold = float(centers[index])
    return threshold


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--holo-metrics", type=Path, required=True)
    parser.add_argument("--apo-metrics", type=Path, required=True)
    parser.add_argument("--candidates", type=Path, required=True, help="Apo-candidate CSV with design_id and binder_seq.")
    parser.add_argument("--output", type=Path, required=True)
    parser.add_argument("--summary-json", type=Path, required=True)
    parser.add_argument("--otsu-bins", type=int, default=32)
    parser.add_argument("--fallback-threshold", type=float, default=0.05)
    parser.add_argument("--minimum-holo-btk-vhh-iptm", type=float, default=0.80)
    parser.add_argument("--strict-minimum-holo-btk-vhh-iptm", action="store_true", help="Require holo chain-pair iPTM strictly above the threshold.")
    args = parser.parse_args()

    candidates = {row["design_id"]: row for row in _read_csv(args.candidates) if row.get("design_id")}
    holo = {row["design_id"]: row for row in _read_csv(args.holo_metrics) if row.get("design_id")}
    apo = {row["design_id"]: row for row in _read_csv(args.apo_metrics) if row.get("design_id")}
    rows: list[dict[str, Any]] = []
    for design_id in sorted(set(candidates) & set(holo) & set(apo)):
        holo_iptm = _float(holo[design_id].get("iptm_interface"))
        apo_iptm = _float(apo[design_id].get("iptm_interface"))
        holo_passes = holo_iptm is not None and (
            holo_iptm > args.minimum_holo_btk_vhh_iptm
            if args.strict_minimum_holo_btk_vhh_iptm
            else holo_iptm >= args.minimum_holo_btk_vhh_iptm
        )
        if not holo_passes or apo_iptm is None:
            continue
        rows.append(
            {
                "design_id": design_id,
                "binder_seq": candidates[design_id].get("binder_seq", ""),
                "btk_vhh_iptm_holo": holo_iptm,
                "btk_vhh_iptm_apo": apo_iptm,
                "delta_btk_vhh_iptm": holo_iptm - apo_iptm,
                "holo_complex_iptm": _float(holo[design_id].get("iptm")),
                "apo_complex_iptm": _float(apo[design_id].get("iptm")),
                "holo_hotspot_hit_count": holo[design_id].get("hotspot_hit_count", ""),
                "holo_hotspot_hit_labels": holo[design_id].get("hotspot_hit_residues", ""),
                "holo_model_path": holo[design_id].get("model_path", ""),
                "apo_model_path": apo[design_id].get("model_path", ""),
            }
        )
    deltas = [float(row["delta_btk_vhh_iptm"]) for row in rows]
    threshold = max(_otsu_threshold(deltas, args.otsu_bins), args.fallback_threshold) if len(deltas) >= 4 else args.fallback_threshold
    for row in rows:
        row["selectivity_threshold"] = threshold
        row["pass_ligand_selective"] = bool(float(row["delta_btk_vhh_iptm"]) >= threshold)
    args.output.parent.mkdir(parents=True, exist_ok=True)
    fieldnames = [
        "design_id", "binder_seq", "btk_vhh_iptm_holo", "btk_vhh_iptm_apo", "delta_btk_vhh_iptm",
        "holo_complex_iptm", "apo_complex_iptm", "holo_hotspot_hit_count", "holo_hotspot_hit_labels",
        "holo_model_path", "apo_model_path", "selectivity_threshold", "pass_ligand_selective",
    ]
    with args.output.open("w", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=fieldnames)
        writer.writeheader()
        writer.writerows(rows)
    args.summary_json.write_text(
        json.dumps(
            {
                "metric": "AF3 chain_pair_iptm[target A][binder B]",
                "ligand_excluded_from_metric": True,
                "total_designs": len(rows),
                "pass_ligand_selective": sum(bool(row["pass_ligand_selective"]) for row in rows),
                "minimum_holo_btk_vhh_iptm": args.minimum_holo_btk_vhh_iptm,
                "minimum_holo_btk_vhh_iptm_comparison": "strictly_greater" if args.strict_minimum_holo_btk_vhh_iptm else "greater_or_equal",
                "selectivity_threshold": threshold,
            },
            indent=2,
            sort_keys=True,
        )
        + "\n"
    )
    print(f"wrote {len(rows)} BTK--VHH interface rows")


if __name__ == "__main__":
    main()
