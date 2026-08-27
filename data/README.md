# Data inventory

This directory contains compact, inspectable inputs and summarized results.
Raw AF3/ESMFold2 outputs, MSAs, caches, model weights, and databases are not
included.

## Sequences

- `btk_kinase_domain_8fd9_construct.fasta`: exact engineered chain-A 8FD9
  construct, PDB author residues 395-665, 271 aa, including a six-His tag.
- `btk_full_length_p35991.fasta`: 659-aa human BTK sequence used in the
  full-length AF3 work.
- `btk_selected_test_panel_10.fasta` and name map: historical 10-sequence
  selected/test panel. This panel is not identical to the two current
  round-023 send-forward rows.

## Structures

See `structure_manifest.csv`. Experimental PDB entries are included for
8FD9/XQQ holo, 1K2P apo, and 8FF0/tirabrutinib holo. The full-length structures
are AF3 predictions and must not be labeled as PDB structures.

## Delta-SASA and hotspots

- `crystal_kd_holo_minus_apo_dsasa.csv`: original 8FD9 chain-A versus 1K2P
  chain-A protein-only dSASA table.
- `full_length_holo_minus_apo_dsasa.csv`: matched full-length AF3 table.
- `exact_target_esmfold2_dsasa_*`: five-seed exact-construct summaries and
  spatial surface analyses.
- `previously_used_hotspots.csv`: explicit construct/PDB/canonical mappings
  for prior campaign surfaces. Check this before defining an
  "underexplored" arm.

The historical tables use one of `dsasa`, `dsasa_holo_minus_apo`, or a named
exact-target column. The maintained scripts normalize the first two common
schemas; the ESMFold2 consensus table is already a multi-seed aggregate and is
kept as its original schema.

## Candidate/filter records

- `btk_round023_best.json`: corrected nine-row panel shown first on the
  website.
- `filter_config_20260622.json`: historical controller settings retained for
  provenance. It contains owner-specific source paths and is not a portable
  execution config.

All copied artifacts are integrity-covered by the repository-level
`MANIFEST.sha256`.
