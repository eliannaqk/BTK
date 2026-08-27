#!/usr/bin/env python3
"""Validate the GitHub handoff without modifying it."""

from __future__ import annotations

import hashlib
import json
import re
import sys
from pathlib import Path


ROOT = Path(__file__).resolve().parents[1]
MAX_GITHUB_FILE_BYTES = 100_000_000
REQUIRED = [
    "README.md",
    "AGENTS.md",
    "pyproject.toml",
    "summary.text",
    "MANIFEST.sha256",
    "docs/PROJECT_STATUS.md",
    "docs/FILTERING.md",
    "docs/WORKFLOW.md",
    "data/btk_kinase_domain_8fd9_construct.fasta",
    "data/btk_full_length_p35991.fasta",
    "data/8fd9_btk_acalabrutinib_holo.cif",
    "data/1k2p_btk_apo.cif",
    "data/full_length_btk_xqq_holo_af3.cif",
    "data/full_length_btk_apo_af3.cif",
    "data/previously_used_hotspots.csv",
    "data/btk_round023_best.json",
    "website/index.html",
    "website/FILTERING.html",
    "website/btk_cif_data.json",
    "website/btk_fl_cif_data.json",
    "src/btk_tki_nanobodies/dsasa.py",
    "workflow/stage_af3_pairs.py",
]
SECRET_PATTERNS = {
    "Hugging Face token": re.compile(r"hf_[A-Za-z0-9]{20,}"),
    "Tavily token": re.compile(r"tvly-[A-Za-z0-9_-]{20,}"),
    "hard-coded W&B token": re.compile(
        r"WANDB_API_KEY\s*=\s*['\"][A-Za-z0-9_-]{20,}['\"]"
    ),
    "private key": re.compile(r"-----BEGIN (?:RSA |OPENSSH |EC )?PRIVATE KEY-----"),
}


def fasta_length(path: Path) -> int:
    sequence = "".join(
        line.strip()
        for line in path.read_text(encoding="utf-8").splitlines()
        if line.strip() and not line.startswith(">")
    )
    if not re.fullmatch(r"[A-Z]+", sequence):
        raise ValueError(f"Invalid FASTA sequence in {path}")
    return len(sequence)


def digest(path: Path) -> str:
    value = hashlib.sha256()
    with path.open("rb") as handle:
        for chunk in iter(lambda: handle.read(1024 * 1024), b""):
            value.update(chunk)
    return value.hexdigest()


def manifest_rows() -> dict[str, str]:
    output: dict[str, str] = {}
    manifest = ROOT / "MANIFEST.sha256"
    for line in manifest.read_text(encoding="utf-8").splitlines():
        if not line.strip():
            continue
        checksum, relative = line.split("  ", 1)
        output[relative] = checksum
    return output


def main() -> int:
    errors: list[str] = []
    for relative in REQUIRED:
        if not (ROOT / relative).is_file():
            errors.append(f"missing required file: {relative}")

    expected_lengths = {
        "data/btk_kinase_domain_8fd9_construct.fasta": 271,
        "data/btk_full_length_p35991.fasta": 659,
    }
    for relative, expected in expected_lengths.items():
        path = ROOT / relative
        if path.is_file():
            observed = fasta_length(path)
            if observed != expected:
                errors.append(f"{relative}: expected FASTA length {expected}, found {observed}")

    ignored_parts = {".git", ".pytest_cache", "__pycache__", ".ruff_cache", ".mypy_cache"}
    files = []
    for path in ROOT.rglob("*"):
        relative = path.relative_to(ROOT)
        if not path.is_file() or ignored_parts.intersection(relative.parts):
            continue
        if path.suffix in {".pyc", ".pyo"} or any(part.endswith(".egg-info") for part in relative.parts):
            continue
        files.append(path)
    for path in files:
        relative = path.relative_to(ROOT)
        if path.stat().st_size >= MAX_GITHUB_FILE_BYTES:
            errors.append(f"GitHub file limit exceeded: {relative} ({path.stat().st_size} bytes)")
        if path.is_symlink() and path.resolve().is_absolute():
            errors.append(f"absolute symlink is not portable: {relative} -> {path.resolve()}")
        if path.suffix == ".json":
            try:
                json.loads(path.read_text(encoding="utf-8"))
            except Exception as exc:  # noqa: BLE001 - aggregate validator errors
                errors.append(f"invalid JSON: {relative}: {exc}")
        if path.suffix.lower() in {
            ".md",
            ".txt",
            ".text",
            ".py",
            ".sh",
            ".sbatch",
            ".json",
            ".yml",
            ".yaml",
            ".toml",
        }:
            try:
                text = path.read_text(encoding="utf-8")
            except UnicodeDecodeError:
                continue
            for label, pattern in SECRET_PATTERNS.items():
                if pattern.search(text):
                    errors.append(f"possible {label} in {relative}")

    manifest_path = ROOT / "MANIFEST.sha256"
    if manifest_path.is_file():
        rows = manifest_rows()
        expected_files = {
            str(path.relative_to(ROOT))
            for path in files
            if path != manifest_path
        }
        if set(rows) != expected_files:
            missing = sorted(expected_files - set(rows))
            extra = sorted(set(rows) - expected_files)
            if missing:
                errors.append(f"manifest missing {len(missing)} files; first={missing[:3]}")
            if extra:
                errors.append(f"manifest lists {len(extra)} absent files; first={extra[:3]}")
        for relative, expected in rows.items():
            path = ROOT / relative
            if path.is_file() and digest(path) != expected:
                errors.append(f"manifest digest mismatch: {relative}")

    if errors:
        for error in errors:
            print(f"ERROR: {error}", file=sys.stderr)
        return 1
    largest = max(files, key=lambda path: path.stat().st_size)
    print(
        f"verified {len(files)} files; largest={largest.relative_to(ROOT)} "
        f"({largest.stat().st_size / 1_000_000:.1f} MB)"
    )
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
