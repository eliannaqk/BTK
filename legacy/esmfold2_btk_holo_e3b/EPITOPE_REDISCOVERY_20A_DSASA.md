# BTK kinase-domain dSASA epitope rediscovery (2026-07-21)

## Question

Identify a kinase-domain surface containing several reproducibly more exposed
residues in the XQQ holo state than in apo, within one practical 20 A
footprint. This is discovery evidence only; it does not change the generator
loss or the immutable core.

## Evidence and criteria

The primary signal is protein-only SASA from five paired ESMFold2 structures
of the exact 271-residue BTK target, with and without XQQ. A residue is
meaningful when its mean holo-minus-apo dSASA is at least +5 A2, its mean holo
SASA is at least 20 A2, and at least 4/5 matched structure pairs have positive
dSASA. Full-length holo/apo AF3 and the kinase-domain crystal comparison are
kept as independent confirmation; their values are not averaged into the
primary measurement.

To avoid treating residues across the protein interior as one epitope, positive
residues must form a continuous surface group through local 9 A C-alpha steps.
The resulting group must be coverable by a single 20 A C-alpha footprint.

## Result

Only one multi-residue group is both compact and supported beyond the exact
ESMFold2 ensemble:

| role | exact target position / 8FD9 numbering | result |
| --- | --- | --- |
| robust, state-selective core | T149 / A543; Y157 / A551 | positive in all five ESMFold2 pairs and in both independent contexts: T149 +6.06 / +13.01 / +12.39 A2 and Y157 +7.95 / +42.61 / +55.73 A2 (exact ESMFold2 / full-length AF3 / crystal) |
| C-lobe surface group | E119, R126, D127, T149, R150, E156, Y157, S159, S182 / A513, A520, A521, A543, A544, A550, A551, A553, A576 | 9 meaningful exact-ESMFold2 residues, total +56.37 A2; all are locally connected and one 20 A footprint covers the group (best maximum reach 14.40 A) |

The non-core members are useful as *low-weight surface-shape anchors* only.
They are not individually reliable selectivity hot spots because their
full-length AF3 or crystal dSASA signs disagree. The established C-lobe surface
therefore remains the correct primary epitope; T149 and Y157 remain the only
high-weight state-selective hotspot pair.

## Alternative epitope screen

The only separate compact ESMFold2 group is an N-lobe patch:

`M56, N57, Q65, Y67` (A450, A451, A459, A461): four exact-ESMFold2-positive
residues, total +33.19 A2, maximum cover radius 7.95 A.

It has no meaningful positive members in full-length AF3 or the crystal
comparison, so it is not a justified replacement epitope. If explored at all,
it should be a clearly labelled experimental arm with automatic holo/apo AF3
gating, never a change to the production C-lobe loss.

All remaining positive groups contain two or fewer residues and are not viable
nanobody epitope surfaces.

## Reproducible outputs

Run `analysis/discover_btk_kinase_dsasa_surface_patches.py`. The generated
tables are under `analysis/kinase_dsasa_surface_20a/`; the key compact-group
table is `btk_kinase_dsasa_9a_connected_surface_components.csv`.
