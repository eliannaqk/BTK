#!/usr/bin/env python3
"""Stage and launch AlphaFold3 jobs for MDK complexes with VHH nanobodies and ions."""

from __future__ import annotations

import argparse
import json
import os
import string
import subprocess
from dataclasses import dataclass
from pathlib import Path
from typing import Dict, Iterable, Iterator, List, Optional, Sequence, Tuple

import yaml
from Bio import PDB
from Bio.PDB.Polypeptide import PPBuilder

REPO_ROOT = Path(__file__).resolve().parents[1]
DEFAULT_TEMPLATE = REPO_ROOT / "data" / "frameworks" / "AF3_MDK_LRP1_integrin_Ca_Mn_complex.json"
DEFAULT_AF3_ROOT = REPO_ROOT / "af3_workspace"
DEFAULT_MODEL_DIR = Path("/home/eqk3/project_pi_mg269/eqk3/alphafold3")
DEFAULT_DB_DIR = Path("/home/eqk3/project_pi_mg269/eqk3/public_databases")


@dataclass
class JobSpec:
    design_id: str
    job_name: str
    group_name: str
    json_path: Path
    binder_sequence: str


def load_yaml(path: Path) -> Dict:
    with path.open("r", encoding="utf-8") as handle:
        return yaml.safe_load(handle)


def get_campaign_root(config: Dict) -> Path:
    base = Path(config.get("output", {}).get("base_dir", "results"))
    if not base.is_absolute():
        base = (Path.cwd() / base).resolve()
    campaign = config.get("output", {}).get("campaign", "af3_complex_runs")
    return base / campaign


def load_fasta(path: Path) -> List[Tuple[str, str]]:
    records: List[Tuple[str, str]] = []
    header: Optional[str] = None
    seq_chunks: List[str] = []
    with path.open("r", encoding="utf-8") as handle:
        for raw in handle:
            line = raw.strip()
            if not line:
                continue
            if line.startswith(">"):
                if header is not None and seq_chunks:
                    records.append((header, "".join(seq_chunks)))
                header = line[1:].split()[0]
                seq_chunks = []
            else:
                seq_chunks.append(line)
        if header is not None and seq_chunks:
            records.append((header, "".join(seq_chunks)))
    return records


def load_template(path: Path) -> Dict:
    payload = json.loads(path.read_text())
    if isinstance(payload, list):
        if not payload:
            raise ValueError("Template JSON list is empty")
        payload = payload[0]
    if "sequences" not in payload:
        raise ValueError("Template JSON missing sequences key")
    return payload


def _alpha_id_generator() -> Iterator[str]:
    letters = string.ascii_uppercase
    n = 0
    while True:
        value = n
        chars: List[str] = []
        while True:
            chars.append(letters[value % 26])
            value = value // 26 - 1
            if value < 0:
                break
        yield "".join(reversed(chars))
        n += 1


def _build_alphafold3_sequences(template: Dict, binder_sequence: str) -> List[Dict]:
    sequences: List[Dict] = []
    id_gen = _alpha_id_generator()
    binder_found = False

    for entry in template["sequences"]:
        if "proteinChain" in entry:
            chain = entry["proteinChain"]
            name = chain.get("name", "").lower()
            sequence = binder_sequence if name == "binder" else chain["sequence"]
            if name == "binder":
                binder_found = True
            templates = _build_structure_templates(chain, sequence)
            has_template = bool(templates)
            skip_msa = str(chain.get("skipMsaWhenTemplated", "")).lower() in {"1", "true", "yes", "y"}
            msa_value = "" if has_template and skip_msa else None
            protein_payload = {
                "id": next(id_gen),
                "sequence": sequence,
                "modifications": [],
                "unpairedMsa": msa_value,
                "pairedMsa": msa_value,
                "templates": templates if templates else None,
            }
            sequences.append({"protein": protein_payload})
        elif "ion" in entry:
            ion = entry["ion"]
            count = int(ion.get("count", 1))
            for _ in range(count):
                ligand_payload = {
                    "id": next(id_gen),
                    "ccdCodes": [ion["ion"]],
                }
                sequences.append({"ligand": ligand_payload})
        elif "ligand" in entry:
            lig = entry["ligand"]
            ccd_codes = lig.get("ccdCodes", [])
            count = int(lig.get("count", 1))
            for _ in range(count):
                ligand_payload = {
                    "id": next(id_gen),
                    "ccdCodes": list(ccd_codes),
                }
                sequences.append({"ligand": ligand_payload})
        else:
            raise ValueError(f"Unsupported template entry structure: {entry}")

    if not binder_found:
        raise RuntimeError("Template JSON does not define a binder proteinChain")

    return sequences


def write_job_json(af3_root: Path, group_name: str, job_name: str, request: Dict) -> Path:
    run_dir = af3_root / "input" / group_name / job_name
    run_dir.mkdir(parents=True, exist_ok=True)
    json_path = run_dir / f"{job_name}.json"
    json_path.write_text(json.dumps(request, indent=2))
    return json_path


def _resolve_src_root(af3_root: Path) -> Path:
    env = os.environ.get("AF3_CODE_ROOT")
    if env:
        candidate = Path(env).expanduser().resolve()
        src_root = candidate if candidate.name == "alphafold3_src" else candidate / "alphafold3_src"
        if src_root.exists():
            return src_root
    return af3_root / "alphafold3_src"


def run_af3_job(
    af3_root: Path,
    group_name: str,
    job_name: str,
    json_path: Path,
    *,
    run_data_pipeline: bool,
) -> None:
    src_root = _resolve_src_root(af3_root)
    model_root = _resolve_model_dir()
    db_dirs = _resolve_db_dirs()
    output_dir = af3_root / "output" / group_name / job_name
    output_dir.mkdir(parents=True, exist_ok=True)
    cmd = [
        "python",
        "run_alphafold.py",
        f"--json_path={json_path}",
        f"--model_dir={model_root}",
        f"--output_dir={output_dir}",
        f"--run_data_pipeline={'true' if run_data_pipeline else 'false'}",
        "--run_inference=true",
    ]
    cmd.extend(f"--db_dir={db_dir}" for db_dir in db_dirs)
    env = os.environ.copy()
    env.setdefault("MODEL_DIR", str(model_root))
    env.setdefault("DB_DIR", ":".join(str(db_dir) for db_dir in db_dirs))
    subprocess.run(cmd, cwd=str(src_root), check=True, env=env)


def analyse_job(
    af3_root: Path,
    group_name: str,
    job_name: str,
    design_id: str,
    binder_sequence: str,
    output_root: Path,
) -> Dict[str, object]:
    output_dir = af3_root / "output" / group_name / job_name
    predictions = sorted(output_dir.rglob("*.cif")) or sorted(output_dir.rglob("*.pdb"))
    analysis_dir = output_root / "af3" / group_name / job_name
    analysis_dir.mkdir(parents=True, exist_ok=True)
    report = {
        "design_id": design_id,
        "job_name": job_name,
        "binder_length": len(binder_sequence),
        "prediction_path": str(predictions[0]) if predictions else None,
        "prediction_count": len(predictions),
    }
    (analysis_dir / "af3_metadata.json").write_text(json.dumps(report, indent=2))
    return report


def stage_jobs(
    template: Dict,
    binders: Iterable[Tuple[str, str]],
    job_prefix: str,
    seeds: Sequence[str],
    af3_root: Path,
) -> List[JobSpec]:
    specs: List[JobSpec] = []
    seed_values = [int(seed) for seed in (seeds or ["817950683"])]
    template_user_ccd = template.get("userCCD")
    if template_user_ccd is None:
        user_ccd: Optional[str] = None
    elif isinstance(template_user_ccd, str):
        user_ccd = template_user_ccd
    elif isinstance(template_user_ccd, list):
        user_ccd = "\n".join(str(item) for item in template_user_ccd)
    else:
        raise ValueError("Template userCCD must be a string or list of strings.")

    for design_id, sequence in binders:
        job_name = f"{job_prefix}_{design_id}"
        sequences = _build_alphafold3_sequences(template, sequence)
        request = {
            "dialect": "alphafold3",
            "version": 4,
            "name": job_name,
            "sequences": sequences,
            "modelSeeds": seed_values,
            "bondedAtomPairs": template.get("bondedAtomPairs"),
            "userCCD": user_ccd if user_ccd else None,
        }
        json_path = write_job_json(af3_root, job_prefix, job_name, request)
        specs.append(
            JobSpec(
                design_id=design_id,
                job_name=job_name,
                group_name=job_prefix,
                json_path=json_path,
                binder_sequence=sequence,
            )
        )
    return specs


def _resolve_model_dir() -> Path:
    candidate = os.environ.get("MODEL_DIR")
    model_root = Path(candidate).expanduser().resolve() if candidate else DEFAULT_MODEL_DIR
    if not (model_root / "af3.bin").exists():
        raise FileNotFoundError(f"AlphaFold3 weights not found at {model_root / 'af3.bin'}")
    return model_root


def _resolve_db_dirs() -> List[Path]:
    candidate = os.environ.get("DB_DIR")
    db_strings = [segment for segment in (candidate.split(":") if candidate else []) if segment]
    db_dirs = [Path(segment).expanduser().resolve() for segment in db_strings] if db_strings else [DEFAULT_DB_DIR]
    resolved: List[Path] = []
    for directory in db_dirs:
        if not directory.exists():
            raise FileNotFoundError(f"AlphaFold3 database directory not found: {directory}")
        resolved.append(directory)
    return resolved


def _build_structure_templates(chain: Dict, sequence: str) -> List[Dict]:
    template_info = chain.get("structureTemplate")
    if not template_info:
        return []
    chain_name = chain.get("name", "").lower()
    if chain_name == "binder" and chain.get("sequence") != sequence:
        return []
    path_value = template_info.get("mmcifPath") or template_info.get("path")
    if not path_value:
        raise ValueError("structureTemplate must define either 'mmcifPath' or 'path'")
    template_path = Path(path_value).expanduser().resolve()
    if template_path.suffix.lower() == ".pdb":
        template_path = template_path.with_suffix(".cif")
    if not template_path.exists():
        raise FileNotFoundError(f"Template structure not found: {template_path}")
    chain_id = template_info.get("chain", "A")
    template_entry = _generate_template_entry(template_path, chain_id, sequence)
    return [template_entry]


def _generate_template_entry(mmcif_path: Path, chain_id: str, sequence: str) -> Dict:
    parser = PDB.MMCIFParser(QUIET=True)
    structure = parser.get_structure(mmcif_path.stem, str(mmcif_path))
    model = next(structure.get_models(), None)
    if model is None:
        raise ValueError(f"No model records found in template {mmcif_path}")
    try:
        chain = model[chain_id]
    except KeyError as exc:
        raise ValueError(f"Chain '{chain_id}' not present in template {mmcif_path}") from exc
    residues = [res for res in chain if res.id[0] == " "]
    builder = PPBuilder()
    template_sequence = "".join(str(peptide.get_sequence()) for peptide in builder.build_peptides(chain))
    if template_sequence != sequence:
        raise ValueError(
            f"Template sequence from {mmcif_path} (chain {chain_id}) does not match the expected sequence."
        )
    indices = list(range(len(sequence)))
    if len(residues) != len(indices):
        raise ValueError(f"Residue count mismatch in template {mmcif_path}: {len(residues)} vs {len(indices)}")
    return {
        "mmcifPath": str(mmcif_path),
        "queryIndices": indices,
        "templateIndices": indices,
    }


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser(
        description="Run AlphaFold3 staging/execution for MDK/LRP1/integrin complexes with VHH nanobodies."
    )
    parser.add_argument("--config", type=Path, default=Path("config.yaml"), help="Campaign configuration (used to locate output root).")
    parser.add_argument("--template-json", type=Path, default=DEFAULT_TEMPLATE, help="AlphaFold3 request template JSON.")
    parser.add_argument("--binder-fasta", type=Path, required=True, help="FASTA file with binder sequences.")
    parser.add_argument("--af3-root", type=Path, default=DEFAULT_AF3_ROOT, help="Working directory containing alphafold3_src and I/O folders.")
    parser.add_argument("--job-prefix", type=str, default="af3_complex_mdk", help="Prefix for staged jobs and output folders.")
    parser.add_argument("--seeds", type=str, nargs="*", default=["817950683"], help="Model seeds to use for AF3 inference.")
    parser.add_argument("--run-af3", action="store_true", help="Execute AF3 after staging.")
    parser.add_argument("--analyse", action="store_true", help="Write simple metadata summary after inference completes.")
    parser.add_argument(
        "--skip-data-pipeline",
        action="store_true",
        help="Skip running the AlphaFold3 data pipeline (MSAs/templates) before inference.",
    )
    return parser.parse_args()


def main() -> None:
    args = parse_args()
    config_path = args.config.expanduser().resolve()
    if config_path.exists():
        config = load_yaml(config_path)
    else:
        config = {"output": {"base_dir": "results", "campaign": "af3_complex_runs"}}
    campaign_root = get_campaign_root(config)
    template = load_template(args.template_json.expanduser().resolve())
    binders = load_fasta(args.binder_fasta.expanduser().resolve())
    if not binders:
        raise RuntimeError("No binder sequences supplied.")
    seeds = [str(seed) for seed in (args.seeds or ["817950683"])]
    specs = stage_jobs(template, binders, args.job_prefix, seeds, args.af3_root.expanduser().resolve())
    for spec in specs:
        print(f"[stage] {spec.job_name} -> {spec.json_path}")
    if args.run_af3:
        for spec in specs:
            print(f"[run] {spec.job_name}")
            run_af3_job(
                args.af3_root.expanduser().resolve(),
                spec.group_name,
                spec.job_name,
                spec.json_path,
                run_data_pipeline=not args.skip_data_pipeline,
            )
    if args.analyse:
        for spec in specs:
            print(f"[analyse] {spec.job_name}")
            analyse_job(
                af3_root=args.af3_root.expanduser().resolve(),
                group_name=spec.group_name,
                job_name=spec.job_name,
                design_id=spec.design_id,
                binder_sequence=spec.binder_sequence,
                output_root=campaign_root,
            )


if __name__ == "__main__":
    main()
