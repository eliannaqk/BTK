#!/usr/bin/env python3
"""Run ligand-aware BTK holo OOB/E3-B arms from a campaign manifest."""

from __future__ import annotations

import argparse
import hashlib
import json
import os
import sys
import time
from pathlib import Path
from typing import Any

from btk_holo_design import design_btk_holo_vhh


CORE = Path("/home/eqk3/generatorESMFold/oob-e1e3b-core")
HELDOUT = {"ESMFold2-Experimental", "ESMFold2-Experimental-Cutoff2025"}


def _write_json(path: Path, value: Any) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(json.dumps(value, indent=2, sort_keys=True) + "\n")


def _sha256(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as handle:
        for chunk in iter(lambda: handle.read(1024 * 1024), b""):
            digest.update(chunk)
    return digest.hexdigest()


def _import_tutorial() -> tuple[Any, Any]:
    if str(CORE) not in sys.path:
        sys.path.insert(0, str(CORE))
    from scripts.run_oob_e1_e3b_campaign import _configure_process, _import_tutorial as import_tutorial

    _configure_process()
    return import_tutorial()


def _read_manifest(path: Path) -> dict[str, Any]:
    manifest = json.loads(path.read_text())
    if not str(manifest.get("study_id") or "").startswith("btk_8fd9_xqq_"):
        raise ValueError("unexpected BTK holo E3-B study id")
    fixed = manifest["fixed_inputs"]
    if fixed["binder_prompt_runtime"].count("#") != 36:
        raise ValueError("BTK runtime prompt must have 36 mutable CDR positions")
    hotspots = [int(position) for position in fixed["hotspot_target_positions_1based"]]
    if not hotspots or len(hotspots) != len(set(hotspots)):
        raise ValueError("BTK hotspot positions must be a non-empty unique set")
    if any(position < 1 or position > len(fixed["target_sequence"]) for position in hotspots):
        raise ValueError("BTK hotspot lies outside the exact target sequence")
    if manifest["objective"] != {"optimizer": "sgd", "e3b_weight": 0.5, "e3b_num_contacts": 2, "e3b_contact_cutoff_angstrom": 15.0}:
        raise ValueError("BTK campaign must retain the approved SGD E3-B contract")
    arms = manifest.get("arms")
    if not isinstance(arms, list) or not arms or len(arms) != len(set(arms)):
        raise ValueError("BTK manifest arms must be a non-empty unique list")
    if set(arms) - {"oob", "e3b"} or "e3b" not in arms:
        raise ValueError("BTK manifest arms must contain E3-B and may optionally contain OOB")
    return manifest


def _canonical_trajectory(result: dict[str, Any]) -> dict[str, Any]:
    trajectory = json.loads(json.dumps(result["trajectory"]))
    for item in trajectory.values():
        item.pop("time", None)
        item.pop("peak_allocated_gib", None)
    return trajectory


def _result_path(output_root: Path, seed: int, arm: str) -> Path:
    return output_root / f"seed_{seed}" / arm / "result.json"


def _run_arm(tutorial: Any, designer: Any, manifest: dict[str, Any], output_root: Path, seed: int, arm: str) -> dict[str, Any]:
    result_path = _result_path(output_root, seed, arm)
    if result_path.exists():
        return json.loads(result_path.read_text())
    if arm not in {"oob", "e3b", "oob_repeat", "e3b_repeat"}:
        raise ValueError(f"unsupported arm {arm!r}")
    weight = float(manifest["objective"]["e3b_weight"]) if arm in {"e3b", "e3b_repeat"} else 0.0
    running = result_path.parent / "running.json"
    _write_json(running, {"seed": seed, "arm": arm, "started_unix": time.time()})
    fixed = manifest["fixed_inputs"]
    result = design_btk_holo_vhh(
        tutorial=tutorial,
        designer=designer,
        target_sequence=fixed["target_sequence"],
        binder_prompt=fixed["binder_prompt_runtime"],
        hotspot_positions=tuple(fixed["hotspot_target_positions_1based"]),
        e3b_weight=weight,
        seed=seed,
    )
    result.update(
        {
            "study_id": manifest["study_id"],
            "arm": arm,
            "approved_objective": manifest["objective"],
            "source_core": str(CORE),
            "source_core_head": os.popen(f"git -C {CORE} rev-parse HEAD").read().strip(),
        }
    )
    _write_json(result_path, result)
    running.unlink(missing_ok=True)
    return result


def _seeds_for_shard(manifest: dict[str, Any], mode: str, shard_index: int, shard_count: int) -> list[int]:
    seeds = [int(seed) for seed in manifest["seeds"]]
    if mode == "smoke":
        if shard_index != 0 or shard_count != 1:
            raise ValueError("smoke mode accepts only shard 0 of 1")
        return [seeds[0]]
    if mode != "panel":
        raise ValueError("mode must be smoke or panel")
    if not (0 <= shard_index < shard_count <= len(seeds)):
        raise ValueError("invalid panel shard range")
    return seeds[shard_index::shard_count]


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--manifest", type=Path, required=True)
    parser.add_argument("--output-root", type=Path, required=True)
    parser.add_argument("--mode", choices=("smoke", "panel"), required=True)
    parser.add_argument("--shard-index", type=int, default=0)
    parser.add_argument("--shard-count", type=int, default=1)
    args = parser.parse_args()
    manifest = _read_manifest(args.manifest.resolve())
    args.output_root.mkdir(parents=True, exist_ok=True)
    tutorial, modal_mode = _import_tutorial()
    import torch

    torch.use_deterministic_algorithms(True, warn_only=True)
    designer = tutorial.ESMFold2Design()
    designer.load(use_scaling_critics=False)
    arms = set(manifest["arms"])
    for seed in _seeds_for_shard(manifest, args.mode, args.shard_index, args.shard_count):
        if args.mode == "smoke":
            e3b = _run_arm(tutorial, designer, manifest, args.output_root, seed, "e3b")
            if "oob" in arms:
                reference = _run_arm(tutorial, designer, manifest, args.output_root, seed, "oob")
                repeat = _run_arm(tutorial, designer, manifest, args.output_root, seed, "oob_repeat")
                repeat_arm = "oob_repeat"
            else:
                reference = e3b
                repeat = _run_arm(tutorial, designer, manifest, args.output_root, seed, "e3b_repeat")
                repeat_arm = "e3b_repeat"
            check = {
                "repeat_arm": repeat_arm,
                "same_selected_sequence": reference["selected_binder_sequence"] == repeat["selected_binder_sequence"],
                "same_selected_btk_vhh_proxy": reference["selected_btk_vhh_inversion_distogram_iptm_proxy"] == repeat["selected_btk_vhh_inversion_distogram_iptm_proxy"],
                "same_trajectory_without_runtime_metrics": _canonical_trajectory(reference) == _canonical_trajectory(repeat),
                "e3b_gradient": e3b["gradient_diagnostic"],
                "modal_import_mode": modal_mode,
            }
            _write_json(args.output_root / "smoke_check.json", check)
            if not all(check[key] for key in ("same_selected_sequence", "same_selected_btk_vhh_proxy", "same_trajectory_without_runtime_metrics")):
                raise RuntimeError(f"deterministic BTK holo OOB repeat failed: {check}")
        else:
            for arm in manifest["arms"]:
                _run_arm(tutorial, designer, manifest, args.output_root, seed, arm)
    provenance = {
        "manifest": str(args.manifest.resolve()),
        "manifest_sha256": _sha256(args.manifest.resolve()),
        "core": str(CORE),
        "core_head": os.popen(f"git -C {CORE} rev-parse HEAD").read().strip(),
        "modal_import_mode": modal_mode,
        "arms": manifest["arms"],
    }
    _write_json(args.output_root / f"runner_{args.mode}_shard_{args.shard_index}.json", provenance)


if __name__ == "__main__":
    main()
