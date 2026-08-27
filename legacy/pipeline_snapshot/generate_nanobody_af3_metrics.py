#!/usr/bin/env python3
"""Generate AF3 metrics for a two-chain target+binder nanobody campaign."""

from __future__ import annotations

import argparse
import csv
import json
import math
import re
from pathlib import Path
from statistics import mean
from typing import Dict, List, Optional, Sequence, Tuple

from Bio.PDB import MMCIFParser, NeighborSearch, Selection


def parse_args(argv: Optional[Sequence[str]] = None) -> argparse.Namespace:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--manifest", type=Path, required=True, help="CSV with design_id and binder_seq columns.")
    parser.add_argument("--run-root", type=Path, required=True, help="AF3 output root containing one directory per job.")
    parser.add_argument("--job-prefix", type=str, required=True, help="AF3 job prefix used when staging jobs.")
    parser.add_argument("--output", type=Path, required=True, help="Destination CSV.")
    parser.add_argument(
        "--resume-existing",
        action="store_true",
        help="Reuse existing output rows by design_id and only compute missing metrics.",
    )
    parser.add_argument(
        "--hotspot-residues",
        type=str,
        default="",
        help=(
            "Optional target hotspot residue specification, for example "
            "'D31,D32,K34,E36,K41-K43,Q46,R48,K51,Y86,D87-K91,N92,E95'."
        ),
    )
    parser.add_argument(
        "--hotspot-contact-cutoff",
        type=float,
        default=5.0,
        help="Any-atom contact cutoff in Angstrom for counting hotspot hits.",
    )
    parser.add_argument("--target-chain", type=str, default="A", help="Target chain ID in AF3 outputs.")
    parser.add_argument("--binder-chain", type=str, default="B", help="Binder chain ID in AF3 outputs.")
    return parser.parse_args(argv)


def safe_float(value: object) -> Optional[float]:
    try:
        if value in {"", None}:
            return None
        return float(value)
    except Exception:
        return None


def read_manifest(path: Path) -> List[Dict[str, str]]:
    with path.open() as handle:
        return list(csv.DictReader(handle))


def load_existing_records(path: Path) -> Dict[str, Dict[str, object]]:
    if not path.exists():
        return {}
    with path.open() as handle:
        reader = csv.DictReader(handle)
        out: Dict[str, Dict[str, object]] = {}
        for row in reader:
            design_id = str(row.get("design_id") or "").strip()
            if not design_id:
                continue
            out[design_id] = dict(row)
    return out


def parse_hotspot_positions(spec: str) -> List[int]:
    ordered: List[int] = []
    seen: set[int] = set()
    normalized = str(spec or "").replace("\u2013", "-").replace("\u2014", "-")
    for raw_token in normalized.split(","):
        token = raw_token.strip()
        if not token:
            continue
        numbers = [int(piece) for piece in re.findall(r"\d+", token)]
        if not numbers:
            continue
        if "-" in token and len(numbers) >= 2:
            start = numbers[0]
            end = numbers[-1]
            step = 1 if end >= start else -1
            seq = range(start, end + step, step)
        else:
            seq = [numbers[0]]
        for pos in seq:
            if pos in seen:
                continue
            seen.add(pos)
            ordered.append(pos)
    return ordered


def existing_row_has_hotspot_metrics(
    row: Dict[str, object],
    *,
    hotspot_spec: str,
    hotspot_total_count: int,
    hotspot_contact_cutoff: float,
) -> bool:
    required = ("hotspot_hit_count", "hotspot_total_count", "hotspot_contact_cutoff")
    for field in required:
        value = row.get(field, "")
        if value is None or str(value).strip() == "":
            return False
    if str(row.get("hotspot_spec") or "").strip() != str(hotspot_spec or "").strip():
        return False
    if int(safe_float(row.get("hotspot_total_count")) or -1) != int(hotspot_total_count):
        return False
    stored_cutoff = safe_float(row.get("hotspot_contact_cutoff"))
    if stored_cutoff is None or not math.isclose(float(stored_cutoff), float(hotspot_contact_cutoff), rel_tol=0.0, abs_tol=1e-6):
        return False
    return True


def best_sample(ranking_path: Path) -> Optional[Tuple[int, int, float]]:
    best: Optional[Tuple[int, int, float]] = None
    with ranking_path.open() as handle:
        reader = csv.DictReader(handle)
        for row in reader:
            try:
                score = float(row["ranking_score"])
                seed = int(row["seed"])
                sample = int(row["sample"])
            except Exception:
                continue
            if best is None or score > best[2]:
                best = (seed, sample, score)
    return best


def mean_chain_plddt(conf: Dict[str, object], chain_id: str) -> Optional[float]:
    atom_chain_ids = conf.get("atom_chain_ids") or []
    atom_plddts = conf.get("atom_plddts") or []
    vals = [float(plddt) for plddt, cid in zip(atom_plddts, atom_chain_ids) if cid == chain_id]
    if not vals:
        return None
    return float(mean(vals))


def interface_iplddt(chain_binder, chain_target, radius: float = 10.0) -> Optional[float]:
    atoms = Selection.unfold_entities(chain_target, "A")
    ns = NeighborSearch(atoms)
    plddts: List[float] = []
    for residue in chain_binder:
        if residue.id[0] != " " or "CA" not in residue:
            continue
        if ns.search(residue["CA"].coord, radius):
            plddts.append(float(residue["CA"].bfactor))
    if not plddts:
        return None
    return float(sum(plddts) / len(plddts))


def _residue_label(residue) -> str:
    name = str(residue.get_resname() or "").strip().upper()
    one_letter = {
        "ALA": "A",
        "ARG": "R",
        "ASN": "N",
        "ASP": "D",
        "CYS": "C",
        "GLN": "Q",
        "GLU": "E",
        "GLY": "G",
        "HIS": "H",
        "ILE": "I",
        "LEU": "L",
        "LYS": "K",
        "MET": "M",
        "PHE": "F",
        "PRO": "P",
        "SER": "S",
        "THR": "T",
        "TRP": "W",
        "TYR": "Y",
        "VAL": "V",
    }.get(name, name[:1] or "X")
    seqnum = int(residue.id[1])
    icode = str(residue.id[2] or "").strip()
    return f"{one_letter}{seqnum}{icode}" if icode else f"{one_letter}{seqnum}"


def hotspot_hits(chain_target, chain_binder, hotspot_positions: Sequence[int], radius: float = 5.0) -> Tuple[List[int], List[str]]:
    ordered_positions = [int(pos) for pos in hotspot_positions]
    if not ordered_positions:
        return [], []
    binder_atoms = [
        atom
        for atom in Selection.unfold_entities(chain_binder, "A")
        if getattr(atom.get_parent(), "id", ("",))[0] == " "
    ]
    if not binder_atoms:
        return [], []
    ns = NeighborSearch(binder_atoms)
    hotspot_set = set(ordered_positions)
    hits: Dict[int, str] = {}
    for residue in chain_target:
        if residue.id[0] != " ":
            continue
        seqnum = int(residue.id[1])
        if seqnum not in hotspot_set or seqnum in hits:
            continue
        atoms = list(residue.get_atoms())
        if not atoms:
            continue
        if any(ns.search(atom.coord, radius) for atom in atoms):
            hits[seqnum] = _residue_label(residue)
    hit_positions = [pos for pos in ordered_positions if pos in hits]
    hit_labels = [hits[pos] for pos in hit_positions]
    return hit_positions, hit_labels


def infer_h3_window(sequence: str) -> Tuple[int, int]:
    start = sequence.find("YYC")
    if start == -1:
        return max(0, len(sequence) - 15), len(sequence)
    start += 3
    end = sequence.find("WGQG", start)
    if end == -1:
        end = len(sequence)
    return start, end


def h3_avg_plddt(chain_binder, sequence: str) -> Optional[float]:
    residues = [res for res in chain_binder if res.id[0] == " "]
    plddts = [float(res["CA"].bfactor) for res in residues if "CA" in res]
    start, end = infer_h3_window(sequence)
    start = min(start, len(plddts))
    end = min(end, len(plddts))
    window = plddts[start:end]
    if not window:
        return None
    return float(sum(window) / len(window))


def job_paths(run_root: Path, job_name: str) -> Dict[str, Path]:
    job_dir = run_root / job_name
    ranking = job_dir / f"{job_name}_ranking_scores.csv"
    summary = job_dir / f"{job_name}_summary_confidences.json"
    conf = job_dir / f"{job_name}_confidences.json"
    data = job_dir / f"{job_name}_data.json"
    return {
        "job_dir": job_dir,
        "ranking": ranking,
        "summary": summary,
        "conf": conf,
        "data": data,
    }


def load_json(path: Path) -> Dict[str, object]:
    return json.loads(path.read_text(encoding="utf-8"))


def compute_row(
    *,
    manifest_row: Dict[str, str],
    run_root: Path,
    job_prefix: str,
    target_chain: str,
    binder_chain: str,
    hotspot_positions: Sequence[int],
    hotspot_contact_cutoff: float,
) -> Dict[str, object]:
    design_id = str(manifest_row["design_id"])
    binder_seq = str(manifest_row["binder_seq"])
    job_name = f"{job_prefix}_{design_id}"
    paths = job_paths(run_root, job_name)
    missing = [str(path) for key, path in paths.items() if key != "job_dir" and not path.exists()]
    if missing:
        raise FileNotFoundError(f"Missing AF3 outputs for {design_id}: {', '.join(missing)}")

    summary = load_json(paths["summary"])
    conf = load_json(paths["conf"])
    best = best_sample(paths["ranking"])
    if best is None:
        raise RuntimeError(f"Could not parse ranking CSV for {design_id}")
    seed, sample, best_score = best

    sample_dir = paths["job_dir"] / f"seed-{seed}_sample-{sample}"
    model_path = sample_dir / f"{job_name}_seed-{seed}_sample-{sample}_model.cif"
    if not model_path.exists():
        model_path = paths["job_dir"] / f"{job_name}_model.cif"
    if not model_path.exists():
        raise FileNotFoundError(f"Model file missing for {design_id}: {model_path}")

    parser = MMCIFParser(QUIET=True)
    structure = parser.get_structure(design_id, str(model_path))
    model = next(structure.get_models())
    chain_target_obj = model[target_chain]
    chain_binder_obj = model[binder_chain]

    chain_iptm = summary.get("chain_iptm") or []
    chain_pair_iptm = summary.get("chain_pair_iptm") or []
    chain_pair_pae = summary.get("chain_pair_pae_min") or []

    target_iptm = chain_iptm[0] if len(chain_iptm) > 0 else None
    binder_iptm = chain_iptm[1] if len(chain_iptm) > 1 else None
    interface_iptm = None
    if len(chain_pair_iptm) > 0 and len(chain_pair_iptm[0]) > 1:
        interface_iptm = chain_pair_iptm[0][1]
    interface_pae = None
    if len(chain_pair_pae) > 0 and len(chain_pair_pae[0]) > 1:
        interface_pae = chain_pair_pae[0][1]

    binder_plddt = mean_chain_plddt(conf, binder_chain)
    interface_plddt = interface_iplddt(chain_binder_obj, chain_target_obj)
    h3_plddt = h3_avg_plddt(chain_binder_obj, binder_seq)
    h3_start, h3_end = infer_h3_window(binder_seq)
    hotspot_hit_positions, hotspot_hit_residues = hotspot_hits(
        chain_target_obj,
        chain_binder_obj,
        hotspot_positions,
        radius=hotspot_contact_cutoff,
    )

    out = {
        "design_id": design_id,
        "run_dir": str(paths["job_dir"].relative_to(run_root)),
        "model_path": str(model_path),
        "iptm": safe_float(summary.get("iptm")),
        "ptm": safe_float(summary.get("ptm")),
        "plddt": binder_plddt,
        "iptm_binder": safe_float(binder_iptm),
        "iptm_target": safe_float(target_iptm),
        "iptm_interface": safe_float(interface_iptm),
        "iplddt": interface_plddt,
        "ipae": safe_float(interface_pae),
        "pae": None,
        "ranking_score": best_score,
        "seed": seed,
        "sample": sample,
        "summary_json": str(paths["summary"]),
        "confidences_json": str(paths["conf"]),
        "data_json": str(paths["data"]),
        "iplDDT_10A": interface_plddt,
        "H3_avg_pLDDT": h3_plddt,
        "H3_length": max(0, h3_end - h3_start),
        "hotspot_total_count": len(hotspot_positions),
        "hotspot_hit_count": len(hotspot_hit_positions),
        "hotspot_hit_positions": ",".join(str(pos) for pos in hotspot_hit_positions),
        "hotspot_hit_residues": ",".join(hotspot_hit_residues),
        "hotspot_spec": ",".join(str(pos) for pos in hotspot_positions),
        "hotspot_contact_cutoff": float(hotspot_contact_cutoff),
    }
    return out


def main(argv: Optional[Sequence[str]] = None) -> int:
    args = parse_args(argv)
    manifest_rows = read_manifest(args.manifest)
    existing_records = load_existing_records(args.output) if args.resume_existing else {}
    hotspot_positions = parse_hotspot_positions(args.hotspot_residues)
    hotspot_spec = ",".join(str(pos) for pos in hotspot_positions)
    manifest_ids = {
        str(row.get("design_id") or "").strip()
        for row in manifest_rows
        if str(row.get("design_id") or "").strip()
    }
    existing_records = {design_id: row for design_id, row in existing_records.items() if design_id in manifest_ids}
    if hotspot_positions:
        existing_records = {
            design_id: row
            for design_id, row in existing_records.items()
            if existing_row_has_hotspot_metrics(
                row,
                hotspot_spec=hotspot_spec,
                hotspot_total_count=len(hotspot_positions),
                hotspot_contact_cutoff=float(args.hotspot_contact_cutoff),
            )
        }
    records: List[Dict[str, object]] = []
    for row in manifest_rows:
        design_id = str(row.get("design_id") or "").strip()
        if design_id and design_id in existing_records:
            continue
        try:
            records.append(
                compute_row(
                    manifest_row=row,
                    run_root=args.run_root,
                    job_prefix=args.job_prefix,
                    target_chain=args.target_chain,
                    binder_chain=args.binder_chain,
                    hotspot_positions=hotspot_positions,
                    hotspot_contact_cutoff=float(args.hotspot_contact_cutoff),
                )
            )
        except Exception as exc:
            print(f"[warn] skipping {row.get('design_id', 'unknown')}: {exc}")

    fieldnames = [
        "design_id",
        "run_dir",
        "model_path",
        "iptm",
        "ptm",
        "plddt",
        "iptm_binder",
        "iptm_target",
        "iptm_interface",
        "iplddt",
        "ipae",
        "pae",
        "ranking_score",
        "seed",
        "sample",
        "summary_json",
        "confidences_json",
        "data_json",
        "iplDDT_10A",
        "H3_avg_pLDDT",
        "H3_length",
        "hotspot_total_count",
        "hotspot_hit_count",
        "hotspot_hit_positions",
        "hotspot_hit_residues",
        "hotspot_spec",
        "hotspot_contact_cutoff",
    ]
    merged_by_id: Dict[str, Dict[str, object]] = {}
    for design_id, row in existing_records.items():
        merged_by_id[design_id] = {field: row.get(field, "") for field in fieldnames}
    for rec in records:
        design_id = str(rec.get("design_id") or "").strip()
        if not design_id:
            continue
        merged_by_id[design_id] = {field: rec.get(field, "") for field in fieldnames}
    merged_records = list(merged_by_id.values())
    merged_records.sort(key=lambda rec: safe_float(rec.get("iptm")) or 0.0, reverse=True)
    args.output.parent.mkdir(parents=True, exist_ok=True)
    with args.output.open("w", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=fieldnames)
        writer.writeheader()
        writer.writerows(merged_records)
    print(
        f"[write] {args.output} ({len(merged_records)} rows; reused {len(existing_records)}, "
        f"computed {len(records)})"
    )
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
