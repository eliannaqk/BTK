#!/usr/bin/env python3
"""Compare nominated full-length BTK hotspots with kinase-domain-only exposure.

The full-length AF3 dSASA workflow nominates residues that become more exposed
in ligand-bound full-length BTK. This script asks a separate question: which of
those residues are also exposed to a similar degree in the isolated kinase-domain
holo reference used by the original patch analysis?
"""

from __future__ import annotations

import json
from datetime import datetime
from pathlib import Path
from typing import Any

import pandas as pd


REPO_ROOT = Path(__file__).resolve().parents[1]
REPORT_ROOT = REPO_ROOT / "reports" / "full_length_dsasa"
FULL_LENGTH_DSASA_CSV = REPORT_ROOT / "full_length_af3_dsasa.csv"
KD_ONLY_DSASA_CSV = REPO_ROOT / "data" / "btk" / "dsasa_analysis_results.csv"
OUT_CSV = REPORT_ROOT / "kd_only_exposure_overlap.csv"
OUT_JSON = REPORT_ROOT / "kd_only_exposure_overlap_summary.json"

EXPOSED_THRESHOLD = 20.0
SIMILAR_RATIO_LOW = 0.5
SIMILAR_RATIO_HIGH = 2.0
FULL_HOLO_OPEN_THRESHOLD = 5.0

PATCHES: list[dict[str, Any]] = [
    {
        "patch_id": "strict_alphaC_holo_open",
        "patch_label": "Strict alphaC holo-open",
        "category": "candidate",
        "residues": [489, 490, 487, 492, 484],
        "note": "Primary full-length holo-open alphaC recommendation.",
    },
    {
        "patch_id": "alphaC_plus_A593",
        "patch_label": "alphaC plus A593 bridge",
        "category": "candidate",
        "residues": [489, 490, 487, 492, 484, 593],
        "note": "alphaC recommendation with the optional C-lobe bridge residue.",
    },
    {
        "patch_id": "distal_clobe_strict",
        "patch_label": "Distal C-lobe holo-open",
        "category": "candidate",
        "residues": [617, 618, 624, 588],
        "note": "Distal C-lobe full-length holo-open recommendation.",
    },
    {
        "patch_id": "distal_clobe_plus_bridge",
        "patch_label": "Distal C-lobe plus bridge",
        "category": "candidate",
        "residues": [617, 618, 624, 588, 593, 595],
        "note": "Distal C-lobe recommendation with A593/A595 bridge expansion.",
    },
    {
        "patch_id": "nlobe_mini",
        "patch_label": "N-lobe holo-open mini-patch",
        "category": "candidate",
        "residues": [444, 448, 424],
        "note": "Small N-lobe patch tied to full-length regulatory-domain contact changes.",
    },
    {
        "patch_id": "patch1_edge",
        "patch_label": "Patch1 edge holo-open",
        "category": "candidate",
        "residues": [551, 543, 548, 560],
        "note": "Patch1 edge recommendation; lower priority because nearby residues close in holo.",
    },
    {
        "patch_id": "alphaC_side_micro",
        "patch_label": "alphaC-side micro-patch",
        "category": "candidate",
        "residues": [496, 497],
        "note": "Small alphaC-side expansion candidate.",
    },
    {
        "patch_id": "avoid_old_patch3_closing",
        "patch_label": "Avoid old patch3 closing residues",
        "category": "avoid",
        "residues": [488, 491],
        "note": "Accessible in some contexts but more exposed in apo full-length BTK.",
    },
    {
        "patch_id": "avoid_patch1_closing_neighbors",
        "patch_label": "Avoid patch1 closing neighbors",
        "category": "avoid",
        "residues": [571, 572, 574],
        "note": "Nearby patch1 residues that close or become regulatory-domain contacted in holo.",
    },
]


def load_merged_table() -> pd.DataFrame:
    full_length = pd.read_csv(FULL_LENGTH_DSASA_CSV)
    kd_only = pd.read_csv(KD_ONLY_DSASA_CSV).rename(
        columns={
            "sasa_bound": "kd_holo_sasa",
            "sasa_apo": "kd_apo_sasa",
            "dsasa": "kd_holo_minus_apo_dsasa",
        }
    )
    return full_length.merge(
        kd_only[["res_id", "kd_holo_sasa", "kd_apo_sasa", "kd_holo_minus_apo_dsasa"]],
        on="res_id",
        how="left",
    )


def classify_residue(row: pd.Series) -> dict[str, Any]:
    ratio = (
        float(row["sasa_holo"]) / float(row["kd_holo_sasa"])
        if pd.notna(row["kd_holo_sasa"]) and float(row["kd_holo_sasa"]) > 0.0
        else None
    )
    both_exposed = (
        pd.notna(row["sasa_holo"])
        and pd.notna(row["kd_holo_sasa"])
        and float(row["sasa_holo"]) >= EXPOSED_THRESHOLD
        and float(row["kd_holo_sasa"]) >= EXPOSED_THRESHOLD
    )
    similar_holo_exposure = (
        bool(both_exposed)
        and ratio is not None
        and SIMILAR_RATIO_LOW <= ratio <= SIMILAR_RATIO_HIGH
    )
    full_holo_open = (
        pd.notna(row["dsasa_holo_minus_apo"])
        and float(row["dsasa_holo_minus_apo"]) >= FULL_HOLO_OPEN_THRESHOLD
    )
    return {
        "full_over_kd_holo_sasa_ratio": round(ratio, 3) if ratio is not None else None,
        "holo_sasa_abs_diff": round(abs(float(row["sasa_holo"]) - float(row["kd_holo_sasa"])), 2)
        if pd.notna(row["kd_holo_sasa"])
        else None,
        "both_holo_exposed": bool(both_exposed),
        "similar_holo_exposure": bool(similar_holo_exposure),
        "full_length_holo_open": bool(full_holo_open),
    }


def residue_use(category: str, classified: dict[str, Any]) -> str:
    if category == "avoid":
        return "avoid_direction"
    if classified["similar_holo_exposure"] and classified["full_length_holo_open"]:
        return "keep"
    if classified["both_holo_exposed"] and classified["full_length_holo_open"]:
        return "exposed_but_context_shifted"
    if classified["full_length_holo_open"]:
        return "full_length_only_open"
    return "weak_or_not_holo_open"


def summarize_patch(patch: dict[str, Any], rows: pd.DataFrame) -> dict[str, Any]:
    keep_rows = rows[rows["residue_use"] == "keep"]
    similar_rows = rows[rows["similar_holo_exposure"]]
    both_rows = rows[rows["both_holo_exposed"]]
    n_residues = int(len(rows))
    similar_fraction = float(len(similar_rows) / n_residues) if n_residues else 0.0
    mean_full_holo = float(rows["full_length_holo_sasa"].mean()) if n_residues else 0.0
    mean_full_dsasa = float(rows["full_length_holo_minus_apo_dsasa"].mean()) if n_residues else 0.0

    if patch["category"] == "avoid":
        priority = "avoid"
    elif similar_fraction >= 0.75 and mean_full_holo >= 70.0 and mean_full_dsasa >= 5.0:
        priority = "primary"
    elif similar_fraction >= 0.5 and mean_full_dsasa >= 5.0:
        priority = "secondary"
    elif len(keep_rows) >= 1:
        priority = "expansion_only"
    else:
        priority = "not_recommended"

    return {
        "patch_id": patch["patch_id"],
        "patch_label": patch["patch_label"],
        "category": patch["category"],
        "priority": priority,
        "n_residues": n_residues,
        "n_both_holo_exposed": int(len(both_rows)),
        "n_similar_holo_exposure": int(len(similar_rows)),
        "similar_holo_exposure_fraction": round(similar_fraction, 3),
        "mean_full_length_holo_sasa": round(mean_full_holo, 2),
        "mean_kd_only_holo_sasa": round(float(rows["kd_only_holo_sasa"].mean()), 2),
        "mean_full_length_holo_minus_apo_dsasa": round(mean_full_dsasa, 2),
        "mean_kd_only_holo_minus_apo_dsasa": round(float(rows["kd_only_holo_minus_apo_dsasa"].mean()), 2),
        "mean_full_over_kd_holo_sasa_ratio": round(
            float(rows["full_over_kd_holo_sasa_ratio"].mean()), 3
        ),
        "similar_hotspot_string": ",".join(f"A{int(res_id)}" for res_id in similar_rows["res_id"].tolist()),
        "keep_hotspot_string": ",".join(f"A{int(res_id)}" for res_id in keep_rows["res_id"].tolist()),
        "note": patch["note"],
    }


def main() -> None:
    merged = load_merged_table()
    rows: list[dict[str, Any]] = []

    for patch in PATCHES:
        for res_id in patch["residues"]:
            source = merged[merged["res_id"] == res_id]
            if source.empty:
                raise ValueError(f"Residue A{res_id} was not found in merged dSASA tables")
            row = source.iloc[0]
            classified = classify_residue(row)
            rows.append(
                {
                    "patch_id": patch["patch_id"],
                    "patch_label": patch["patch_label"],
                    "category": patch["category"],
                    "res_id": int(row["res_id"]),
                    "hotspot": f"A{int(row['res_id'])}",
                    "res_name": row["res_name"],
                    "full_length_holo_sasa": round(float(row["sasa_holo"]), 2),
                    "full_length_apo_sasa": round(float(row["sasa_apo"]), 2),
                    "full_length_holo_minus_apo_dsasa": round(
                        float(row["dsasa_holo_minus_apo"]), 2
                    ),
                    "kd_only_holo_sasa": round(float(row["kd_holo_sasa"]), 2),
                    "kd_only_apo_sasa": round(float(row["kd_apo_sasa"]), 2),
                    "kd_only_holo_minus_apo_dsasa": round(
                        float(row["kd_holo_minus_apo_dsasa"]), 2
                    ),
                    **classified,
                    "residue_use": residue_use(patch["category"], classified),
                }
            )

    out = pd.DataFrame(rows)
    out.to_csv(OUT_CSV, index=False)

    summaries = [
        summarize_patch(patch, out[out["patch_id"] == patch["patch_id"]].copy())
        for patch in PATCHES
    ]
    payload = {
        "generated_at": datetime.now().astimezone().isoformat(),
        "inputs": {
            "full_length_dsasa_csv": str(FULL_LENGTH_DSASA_CSV),
            "kd_only_dsasa_csv": str(KD_ONLY_DSASA_CSV),
        },
        "outputs": {
            "residue_csv": str(OUT_CSV),
            "summary_json": str(OUT_JSON),
        },
        "method": {
            "both_holo_exposed": (
                f"full-length holo SASA >= {EXPOSED_THRESHOLD:.1f} A^2 and "
                f"KD-only holo/bound SASA >= {EXPOSED_THRESHOLD:.1f} A^2"
            ),
            "similar_holo_exposure": (
                "both_holo_exposed plus full-length-holo/KD-only-holo SASA ratio "
                f"between {SIMILAR_RATIO_LOW:.2f} and {SIMILAR_RATIO_HIGH:.2f}"
            ),
            "full_length_holo_open": (
                f"full-length holo-minus-apo dSASA >= {FULL_HOLO_OPEN_THRESHOLD:.1f} A^2"
            ),
        },
        "patch_summaries": summaries,
    }
    OUT_JSON.write_text(json.dumps(payload, indent=2), encoding="utf-8")
    print(f"[write] {OUT_CSV}")
    print(f"[write] {OUT_JSON}")


if __name__ == "__main__":
    main()
