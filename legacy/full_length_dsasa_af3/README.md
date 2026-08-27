# Original full-length target-state workflow

This snapshot staged one full-length BTK apo/holo AF3 pair, ran the historical
two-stage jobs, calculated residue delta-SASA, generated spatial patches, and
compared exposure with 8FD9. Checked-in result copies are under `data/` and
`website/full_length_dsasa/`.

The source scripts contain original absolute paths. For new inputs, use
`workflow/stage_af3_pairs.py`, the current two-stage Slurm templates, and the
maintained delta-SASA package.
