# Collaborator and agent instructions

- Begin by reading `README.md`, `docs/PROJECT_STATUS.md`, and the end of
  `summary.text`.
- Treat apo exclusion as a required gate, not an optional follow-up.
- Use AF3 target-chain `A` and binder-chain `B` chain-pair iPTM for holo/apo
  comparisons; do not substitute complex-wide iPTM when ligand `C` is present.
- Keep kinase-domain construct positions, PDB author residue numbers, and
  canonical full-length numbering explicit in every result.
- Do not commit model weights, databases, MSA/template caches, raw trajectories,
  credentials, or files larger than 100 MB.
- Put generated outputs in `results/`, update the nearest `README.md`, record
  exact commands and input paths, and append a dated entry to `summary.text`.
- Run `pytest` and `python scripts/verify_repository.py` before committing.
- Never put access tokens or API keys in scripts, Slurm files, documentation,
  command history pasted into issues, or committed environment files.
