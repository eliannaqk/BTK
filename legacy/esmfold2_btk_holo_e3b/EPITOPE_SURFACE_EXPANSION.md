# BTK C-lobe holo epitope: exposed-surface expansion

Status: **structural discovery only; no generator loss or runner change is
authorized or active**.

## Question

The strict dSASA consensus leaves only T149 and Y157 as ligand-state gates.
This pass asks a different, complementary question: which nearby residues form
a large, physically usable *holo* nanobody surface around those gates?

## Evidence and selection

The table combines three no-VHH structural contexts:

1. mean protein-only solvent-accessible surface area (SASA) over the five
   matched exact-target ESMFold2 `BTK+XQQ` folds;
2. holo SASA from the full-length BTK AF3 comparison; and
3. holo SASA from the 8FD9-versus-1K2P kinase-domain structural comparison.

The surface envelope contains residues in the same local C-lobe patch (within
13 A CA distance of T149 or Y157 in the holo ESMFold2 structure) with large
holo exposure across all three contexts. dSASA is deliberately reported
separately: exposure defines an epitope surface, whereas reproducible positive
dSASA defines a state-selective gate.

| Surface membership | Exact target position | 8FD9 residue | Exact-target ESM holo SASA, mean (A2) | Full-length AF3 holo SASA (A2) | Crystal KD holo SASA (A2) | dSASA interpretation |
|---|---:|---|---:|---:|---:|---|
| Anchor surface; state-supported | 149 | A543 / T149 | 40.65 | 31.69 | 19.63 | positive in all three comparisons |
| Anchor surface | 150 | A544 / R150 | 89.93 | 83.47 | 123.31 | positive in exact ESM (4/5 seeds) and crystal, but negative in full-length AF3 |
| Anchor surface | 153 | A547 / L153 | 92.93 | 89.99 | 89.35 | exposed holo surface, but apo-favored in the crystal comparison |
| Anchor surface | 154 | A548 / D154 | 52.02 | 47.19 | 69.76 | exposed holo surface, but not a state gate |
| Anchor surface | 155 | A549 / D155 | 107.06 | 106.56 | 107.68 | exposed holo surface, but not a state gate |
| Anchor surface | 156 | A550 / E156 | 80.93 | 75.03 | 81.57 | positive in exact ESM (5/5 seeds) and crystal, but negative in full-length AF3 |
| Anchor surface; state-supported | 157 | A551 / Y157 | 74.88 | 78.27 | 79.78 | positive in all three comparisons |
| Anchor surface | 158 | A552 / T158 | 52.44 | 46.67 | 45.25 | exposed holo surface, but apo-favored |
| Anchor surface | 159 | A553 / S159 | 49.17 | 31.91 | 44.51 | positive in exact ESM (5/5 seeds), but apo-favored in the other comparisons |

The nine-residue envelope has a summed exact-target holo SASA of about
640 A2. This is a per-residue solvent-exposure sum, not an interface buried
surface-area measurement, but is large enough to support a conventional VHH
CDR interface.

## Proposed generator anchor surface

For the generator, use one compact, equal-weight C-lobe target surface:

`H_surface = {T149, R150, L153, D154, D155, E156, Y157, T158, S159}`

These map to 8FD9 chain-A residues
`A543,A544,A547,A548,A549,A550,A551,A552,A553`. The residues occupy one local
C-lobe surface rather than a stitched-together set of distant sites. T149 and
Y157 are retained because they are the only two members with dSASA support in
all three state comparisons; they do **not** receive a special loss weight in
this single-surface proposal.

The existing E3-B loss treats every member of `H_surface` in precisely the
same way: for each target residue, it rewards its two best predicted VHH
contacts within the existing 15 A contact-bin convention. Thus this is a
surface-anchor objective, not a new gate/support or direct-XQQ objective.

Because that objective is evaluated only in holo generation, ligand
selectivity remains an external AF3 criterion: retain a candidate only when
the holo complex covers this surface and the apo AF3 prediction does not retain
the BTK--VHH interface. The anchor surface alone cannot prove apo exclusion.

## Deliberate exclusions

- The old `T161`/A555 C-lobe region is not part of this envelope: exact-target
  ESMFold2 gives it negative dSASA and it belongs to the apo-compatible legacy
  footprint.
- XQQ is present in the holo folding input but is not an anchor. Its pose is
  not fixed to the crystal during ESMFold2 or AF3 inference, so a direct
  ligand-contact objective would be unsupported without a separately approved
  ligand-pose method.

## Consequence for the generator

This document does **not** modify the draft E3-B specification. Replacing its
current two-residue mask with the nine-residue `H_surface` above requires an
updated complete loss specification and explicit user approval before code or
a campaign is changed.
