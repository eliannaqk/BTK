# Results and limitations

## Structural inputs

- 8FD9 is an experimental acalabrutinib-bound BTK kinase-domain structure.
  The chain-A construct is engineered and ends with six histidines.
- 1K2P supplies the apo kinase-domain comparison. It has two protein chains;
  the prior analysis used chain A.
- 8FF0 is included as a second TKI-bound structure (tirabrutinib) for future
  ligand-generalization work, not as a current matched apo/holo result.
- The full-length holo/apo structures are AF3 predictions, not experimental
  structures. The checked-in pair uses one seed and should be replicated.

## Delta-SASA evidence

The original crystal comparison and the full-length AF3 comparison are stored
as CSVs in `data/`. The exact-target ESMFold2 tables summarize five matched
target-only seeds. The strongest compact C-lobe consensus supports T149/Y157
as state-gating anchors, but the broader nine-residue surface contains members
that are exposed without being consistently holo-open.

The full-length AF3 pair has a global CA alignment RMSD of about 17.5 A. This
reflects large domain rearrangement between the two predictions and can change
kinase-surface occlusion. Treat its delta-SASA as a hypothesis-generating
context, not a precise quantitative measurement; replicate across matched
seeds and inspect local kinase alignment and domain contacts.

## Binder evidence

The dashboard includes strong predicted kinase-domain holo/apo separations.
Many legacy alpha-C/N-lobe binders nevertheless lose the interface in
full-length holo BTK. Two corrected round-023 N-lobe designs retain predicted
full-length holo interfaces, but they still lack checked-in full-length apo
results. The recent C-lobe E3-B pilot illustrates the main failure mode: high
holo AF3 confidence with equally high apo confidence.

## Important technical caveats

- Protein-only delta-SASA detects conformational opening. It deliberately does
  not measure direct ligand burial or require a correct TKI pose.
- Crystal-to-crystal delta-SASA combines ligand state, engineered mutations,
  crystal packing, missing residues, and construct differences.
- AF3 and ESMFold2 confidence metrics are not binding free energies and can be
  overconfident for both holo and apo states.
- A ligand included by CCD code is not necessarily in the crystallographic
  pose. The prior ESMFold2 control did not specify the acalabrutinib covalent
  bond and only confirmed proximity to C481.
- MM/GBSA values in the website are comparative endpoint scores from predicted
  coordinates; they are not experimental Delta G or Kd.
- The website is a curated subset. Counts must not be interpreted as campaign
  success rates without the source manifests.
- The current computational thresholds are triage rules. The assay-level
  definition of "must not bind apo BTK" still requires an experimental limit
  of detection and a predeclared selectivity requirement.
