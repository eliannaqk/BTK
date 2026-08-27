# BTK ligand-selective epitope rediscovery: dSASA consensus pass

Status: **discovery complete; no generator hotspot change is active**

## Why the prior footprint is retired for selectivity

The completed target-only ESMFold2 control predicts the original 12-residue
C-lobe footprint to be geometrically conserved between BTK+XQQ and BTK apo:
the five-seed hotspot CA RMSD is 0.62 A mean (0.69 A median). The existing
full-length AF3 dSASA table independently gives that footprint a mean
`holo SASA - apo SASA` of only +0.93 A2, with only 3/12 residues more exposed
by at least 5 A2. It remains a stable epitope, but not a state-selective one.

## Sources and common eligibility rule

The new pass intersected three state comparisons, all measured without a VHH:

1. **Exact 8FD9 kinase target, ESMFold2:** five matched target-only folds of
   `BTK+XQQ` and `BTK apo`, with per-residue protein-only SASA. A residue must
   have positive dSASA in every seed and holo SASA of at least 20 A2.
2. **Full-length BTK AF3:** the existing `reports/full_length_dsasa/` table;
   a residue must have full-length holo SASA >=20 A2 and positive dSASA >=10
   A2.
3. **Kinase-domain crystal comparison:** the existing 8FD9-bound versus
   1K2P-apo dSASA table; a residue must have positive dSASA.

All three sources are structural-model evidence, not measured accessibility or
binding. Full-length AF3 and 8FD9 differ at a few sequence positions, so the
exact 8FD9 target sequence is the tie-breaker for eligibility.

## Proposed C-lobe holo-open micro-patch

| 8FD9 PDB residue | Exact ESM target position | Exact target residue | Full-length dSASA (A2) | Crystal KD dSASA (A2) | Exact-target ESM dSASA, mean (A2) | ESM positive seeds | Holo SASA, ESM mean (A2) |
|---|---:|---|---:|---:|---:|---:|---:|
| A543 | 149 | T149 | +13.01 (full-length model has conservative S543) | +12.39 | +6.06 | 5/5 | 40.65 |
| A551 | 157 | Y157 | +42.61 | +55.73 | +7.95 | 5/5 | 74.88 |

The two holo CA positions are 7.91 A apart in 8FD9, giving a compact
two-residue C-lobe epitope. Their nearest XQQ heavy-atom distances are 8.21 A
(A543/T149) and 12.20 A (A551/Y157): near enough to report ligand-associated
surface opening, but neither is a direct ligand-contact objective.

**Recommendation:** evaluate this exact pair as `T149,Y157` in the 271-aa
8FD9 target. Do not use `S543` as a sequence identity: it is only the
full-length AF3 residue at the same numbered site; the generator target
actually contains T149 and the five-seed ESMFold2 result was measured on
T149.

## Rejected alternatives

- **Old full-length-survivor C-lobe footprint:** state-conserved as described
  above.
- **FL-KD-OPEN-01 alphaC/HRD patch (A484/A487/A489/A490/A492/A593):** strongly
  positive in one full-length AF3 pair but negative in the exact-target
  ESMFold2 comparison at every or most seeds; several positions also disagree
  with the crystal KD comparison.
- **FL-KD-OPEN-02 distal patch (A588/A617/A618/A624):** only A624 is positive
  in the exact-target ESMFold2 average; A617 is a Tyr in the full-length model
  but Pro223 in the exact 8FD9 target, so it is not a safe hotspot transfer.
- **N-lobe A424/A444/A448 set:** full-length positive but exact-target
  ESMFold2-negative, so it is not a ligand-opened surface in the generator
  target.
- **A528:** positive across sources but only one direct-drug-proximal residue
  (3.60 A to XQQ); it is retained as an observation, not a nanobody epitope.

## Required next step

`LOSS_SPEC_CLOBE_HOLO_OPEN_DRAFT.md` defines the proposed E3-B hotspot change.
It requires explicit user approval before implementation, smoke, or campaign
submission. The shared `oob-e1e3b-core` remains untouched.
