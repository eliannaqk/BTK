#!/usr/bin/env python3
"""Regenerate MANIFEST.sha256 for the BTK repository.

Mirrors the file-selection rules in scripts/verify_repository.py exactly, so
that `python scripts/verify_repository.py` passes immediately afterwards.

Run from anywhere; paths are resolved relative to the repository root:

    python scripts/generate_manifest.py

Note that the walk does NOT respect .gitignore, which matches the verifier.
Anything sitting under results/ is therefore included. Clear results/ (or
commit from a clean clone) before regenerating, or the manifest will record
local scratch files.
"""

from __future__ import annotations

import hashlib
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
MANIFEST = ROOT / "MANIFEST.sha256"
IGNORED_PARTS = {".git", ".pytest_cache", "__pycache__", ".ruff_cache", ".mypy_cache"}


def digest(path: Path) -> str:
    value = hashlib.sha256()
    with path.open("rb") as handle:
        for chunk in iter(lambda: handle.read(1024 * 1024), b""):
            value.update(chunk)
    return value.hexdigest()


def manifest_files() -> list[Path]:
    selected: list[Path] = []
    for path in ROOT.rglob("*"):
        relative = path.relative_to(ROOT)
        if not path.is_file() or IGNORED_PARTS.intersection(relative.parts):
            continue
        if path.suffix in {".pyc", ".pyo"}:
            continue
        if any(part.endswith(".egg-info") for part in relative.parts):
            continue
        if path == MANIFEST:
            continue
        selected.append(path)
    return selected


def main() -> int:
    rows = [
        f"{digest(path)}  {path.relative_to(ROOT).as_posix()}"
        for path in manifest_files()
    ]
    rows.sort(key=lambda row: row.split("  ", 1)[1])
    MANIFEST.write_text("\n".join(rows) + "\n", encoding="utf-8")
    print(f"wrote {len(rows)} rows to {MANIFEST.relative_to(ROOT)}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
