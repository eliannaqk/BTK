# Command-line scripts

- `compute_dsasa.py`: maintained protein-only holo-minus-apo per-residue SASA.
- `generate_manifest.py`: regenerate `MANIFEST.sha256` using the same file
  selection as `verify_repository.py`.
- `rank_hotspots.py`: threshold, prior-use annotation, lobe assignment, and
  spatial patching.
- `verify_repository.py`: required files, FASTA lengths, JSON parsing, file
  size, absolute symlink, credential-pattern, and manifest checks.

Install the package with `python -m pip install -e '.[dev]'` before running
these scripts from another directory.
