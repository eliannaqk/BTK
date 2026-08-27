# Original crystal delta-SASA work

`dsasa_conformation_analysis.py` calculated protein-only residue SASA for 8FD9
chain A and 1K2P chain A, then wrote the historical table now exported as
`data/crystal_kd_holo_minus_apo_dsasa.csv`. `epitope_patch_analysis.py`
clustered positive residues. The PyMOL scripts reproduce the original visual
inspection scenes.

These scripts expect their original directory layout. Use the maintained
path-independent `scripts/compute_dsasa.py` and `scripts/rank_hotspots.py` for
new work.
