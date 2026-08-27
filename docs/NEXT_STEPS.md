# Prioritized next steps

## 1. Close the evidence gap for current leads

Run matched full-length apo AF3 for
`BTK_8FD9_kdholo_nlobe_overlap_ci05_1888480_binder0` and `binder1` using the
same feature mode, AF3 version, seeds, and chain assignments as their
full-length holo results. Recompute contact consistency in both states. Do not
order them as ligand-selective leads until this is complete.

## 2. Replicate full-length target-only delta-SASA

Generate a matched multi-seed full-length BTK+XQQ/BTK-only AF3 panel. Report
per-residue delta-SASA median, dispersion, sign consistency, local kinase CA
motion, and interdomain contacts. This tests whether the current single-pair
full-length openings are reproducible or are domain-packing variability.

## 3. Generate distinct underexplored-lobe arms

- C-lobe state-gated arm: center on exact-target T149/Y157 while offering the
  adjacent nine-residue surface for a usable VHH footprint.
- N-lobe arm: use new positive delta-SASA residues not already saturated by
  prior A424/A444/A448 campaigns and add an early full-length occlusion gate.
- Distal/edge diversity arm: only advance patches that are spatially compact,
  solvent exposed in holo, and positive in at least two structural contexts.

Keep the arms separate in manifests so their success rates and failure modes
remain interpretable.

## 4. Use a dual-state objective or early negative screen

Holo-only optimization is insufficient. Add an apo anti-interface term only
after defining and testing its mathematics, or perform frequent matched apo
AF3 screens during generation. Preserve an immutable holo-only baseline for a
deterministic comparison.

## 5. Test more than one TKI state

Use 8FF0/tirabrutinib as an independent holo structure to ask whether a
candidate recognizes an acalabrutinib-specific state, a shared covalent-TKI
state, or BTK regardless of ligand. Do not pool ligands without labeling the
mechanistic question.

## 6. Experimental validation

Predeclare and run a matrix containing:

- isolated BTK kinase domain: apo and TKI-bound;
- full-length BTK: apo and TKI-bound;
- target-matched negative controls and unrelated kinases where appropriate;
- intracellular expression/localization checks for the administration format;
  and
- replicate binding curves or a justified non-binding detection limit.

The experimental acceptance threshold is intentionally not invented here; it
must be set from assay capability and program requirements before testing.
