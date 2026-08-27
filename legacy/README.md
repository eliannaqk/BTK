# Historical implementation snapshots

These files preserve the exact prior methods and campaign contracts. They are
included so a collaborator can audit what generated the checked-in evidence.
Many scripts retain original cluster-specific paths or external dependencies
and are not the portable public interface.

- `pipeline_snapshot/`: BindCraft/AF3/filtering entry-point snapshots.
- `bindcraft_campaigns/`: prior campaign YAMLs and AF3 templates.
- `crystal_dsasa/`: original 8FD9-versus-1K2P analysis and PyMOL scenes.
- `full_length_dsasa_af3/`: original AF3 target-state staging/analysis.
- `esmfold2_btk_holo_e3b/`: complete BTK-specific ligand-aware ESMFold2
  overlay, loss specifications, tests, and Slurm orchestration.

Use the maintained `src/`, `scripts/`, and `workflow/` code for new portable
work. Never run a legacy job without reviewing its paths, account, partition,
and environment.
