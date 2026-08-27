# Portable workflow components

This directory contains new path-independent staging code and reviewable Slurm
templates. It does not contain AF3 code, parameters, databases, or cached
features.

## Stage matched AF3 inputs

Target-only pairs for delta-SASA:

```bash
python workflow/stage_af3_pairs.py --output-root /scratch/USER/btk_target_states
```

Candidate validation pairs:

```bash
python workflow/stage_af3_pairs.py \
  --binder-fasta data/btk_selected_test_panel_10.fasta \
  --output-root /scratch/USER/btk_candidate_states
```

The script creates kinase-domain/full-length holo/apo JSONs with target `A`,
binder `B` when supplied, and XQQ ligand `C` in holo. Protein MSA/template
fields remain `null`, instructing the official AF3 data pipeline to generate
normal full features. `pairedMsa` also remains available to that pipeline.

## AF3 two-stage execution

1. Submit `cache_af3.sbatch` as a CPU array over every manifest row. It
   requests 8 CPUs and 32 GB, explicitly disables GPU/JAX CUDA execution, and
   writes exact cached `*_data.json` files.
2. Run `prepare_af3_shards.py` after every cache exists. For a large screen,
   use three shards by default.
3. Submit `infer_af3_packed.sbatch` as an H200 array over shards. Each task
   launches one AF3 process with `--input_dir`, so one model initialization
   handles multiple folds.

Required environment variables are checked by each script. Review the normal
QOS `pi_mg269` account/partition directives for the collaborator's account.
Use priority partitions only when explicitly authorized.

`filter_spec.json` is the machine-readable companion to
`docs/FILTERING.md`. The exact historical filtering scripts are retained in
`legacy/pipeline_snapshot/`; the ESMFold2 campaign-specific holo/apo gate is in
`legacy/esmfold2_btk_holo_e3b/overlay/`.
