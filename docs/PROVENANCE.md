# Provenance

## Source workspace

This export was assembled from:

```text
/nfs/roberts/project/pi_mg269/eqk3/nanobody_work/BTK
```

That mount was at 100% capacity on 2026-08-27, so the GitHub-ready repository
was staged at:

```text
/home/eqk3/btk_tki_conditional_nanobodies
```

## Exported artifact map

| Export artifact | Source path |
|---|---|
| `website/index.html` | `reports/btk_nanobody_dashboard.html` |
| `website/btk_*cif_data.json` | `reports/btk_*cif_data.json` |
| `data/8fd9_btk_acalabrutinib_holo.cif` | `data/btk/structures/8fd9_btk_acalabrutinib.cif` |
| `data/1k2p_btk_apo.cif` | `data/btk/extra_structures/1k2p_btk_apo.cif` |
| `data/8ff0_btk_tirabrutinib_holo.cif` | `data/btk/structures/8ff0_btk_tirabrutinib.cif` |
| full-length AF3 structures/tables | `reports/full_length_dsasa/` |
| crystal KD dSASA | `data/btk/dsasa_analysis_results.csv` |
| exact-target ESMFold2 dSASA | `esmfold2_btk_holo_e3b/analysis/kinase_dsasa_surface_20a/` |
| corrected candidate panel | `reports/btk_round023_best.json` |
| selected/test FASTA | `data/btk_round011_selected_10 (4).fasta` |
| prior ligand-aware generator | `esmfold2_btk_holo_e3b/` |
| historical pipeline snapshots | `handoff/pipeline_snapshot/` |

The full-length target-only AF3 dSASA run originally lived at
`/home/eqk3/scratch_pi_ji225/eqk3/btk_full_length_dsasa_af3`. Its checked-in
model and result copies are included, so the scratch directory is not required
to inspect the result.

The completed target-only ESMFold2 five-seed control originally lived at
`/home/eqk3/project_pi_mg269/eqk3/esmfold2_scratch/outputs/btk_esmfold2_target_only_holo_apo_20260719T201220Z`.
Its summarized per-residue tables and exact analysis code are included; the
large raw model directory is intentionally excluded.

The 15-seed E3-B/AF3 campaign root was
`/home/eqk3/project_pi_mg269/eqk3/esmfold2_scratch/outputs/btk_8fd9_xqq_clobe_e3b_sgd_20260719T151443Z`.
The later approved surface campaign root was
`/home/eqk3/project_pi_mg269/eqk3/esmfold2_scratch/outputs/btk_8fd9_xqq_clobe_surface_e3b_sgd_6h_20260720T023935Z`.

## Source revisions

The historical mBER/AF3 checkout recorded by the earlier handoff was commit
`de5cbdb24a2173c6dfb5cb4a150dc8abffa8fdd1` from
`git@github.com:eliannaqk/mdk_nanobody.git`.

The ESMFold2 binder-generator source base was recorded as Biohub `esm` commit
`cf002f1d2fb9220a0918fc8c5ea4e3b56d28fbaf`. The BTK-specific implementation
was an add-only overlay; the shared core was not modified.

`legacy/` preserves inspectable snapshots and original absolute paths. New
work should use `src/`, `scripts/`, and `workflow/`, then record a new commit
and artifact manifest.

`MANIFEST.sha256` is generated after validation and is the integrity record for
the export itself.
