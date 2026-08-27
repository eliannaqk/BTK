# Loss specification: BTK C-lobe holo-open micro-patch E3-B

Status: **draft — explicit user approval required before implementation**  
Owner/approval: pending  
Source provenance: `EPITOPE_REDISCOVERY.md`; existing E3-B implementation in
`/home/eqk3/generatorESMFold/oob-e1e3b-core/cookbook/tutorials/binder_design_losses.py`
at source base `cf002f1d2fb9220a0918fc8c5ea4e3b56d28fbaf`.

## Objective

Replace the state-conserved 12-residue C-lobe footprint with the compact
drug-opened surface `{T149, Y157}` of the exact 271-aa 8FD9 target. This is
an epitope-only E3-B arm: it does not add a direct XQQ-contact term, apo loss,
new optimizer, or core modification.

## Inputs and conventions

| Symbol | Meaning | Shape / convention |
|---|---|---|
| `D` | Holo ESMFold2 distogram logits | `[batch, 393, 393, R]` after explicit BTK+VHH protein extraction from the full `[BTK, XQQ, VHH]` fold |
| `A` | BTK protein-A indices | exactly target positions 1..271 |
| `L` | XQQ atom-tokenized indices | present during fold; excluded from every E3-B pair |
| `B` | VHH protein-B indices | 122 positions; all eligible for E3-B contacts while only the 36 CDR positions receive sequence-logit gradients |
| `H_open` | New C-lobe hotspot set | exact target positions `(149, 157)`; source PDB numbers A543 and A551 |
| `c` | Contact cutoff | 15.0 A |
| `k` | Contacts retained per hotspot | 2 |
| `w` | E3-B weight | 0.5, unchanged from the completed pilot |

## Mathematical definition

For every `(h,b)` in `H_open x B`, use the existing upstream conditional
contact distribution over bins with center `<15 A` and its cross-entropy
`ell_hb`. The proposed term is exactly the existing E3-B reduction:

`L_E3B_open = 0.5 * mean over h in H_open [mean of the two lowest ell_hb over b in B]`.

The total structural objective is unchanged from the approved holo overlay:

`L_struct = 0.5 L_intra(B,B) + 0.5 L_inter(A,B) + 0.2 L_glob(B,B) + L_E3B_open`.

The existing pPPL branch, legacy SGD normalization, temperature schedule,
component layout, and ligand exclusion are unchanged. The minimized direction
is unchanged.

## Edge cases and numerical behavior

- Require exactly the two unique positions 149 and 157, both within target A.
- Require nonempty `A`, `B`, and contact-bin set; use `min(2, |B|)` for top-k.
- XQQ never enters `H_open`, the target mask, or the VHH contact candidates.
- Preserve the current 64/128-bin behavior and the existing `-1e7` mask for
  non-contact bins. No new detach, epsilon, clipping, or coordinate template
  is introduced.
- The current AF3 holo→apo gate remains required. This structural epitope
  rationale is not a selectivity claim.

## Worked micro-example

For T149, suppose the two lowest VHH pair losses are `0.8` and `1.2`; for
Y157, they are `0.6` and `1.0`. The unweighted E3-B mean is
`((0.8+1.2)/2 + (0.6+1.0)/2)/2 = 0.9`; the weighted contribution is `0.45`.
Lower values continue to be favored exactly as in the current E3-B formula.

## Verification plan

- **Mapping/value test:** reject any PDB-number input and prove target indices
  149 and 157 map to T and Y in the exact 271-aa input.
- **Gradient test:** finite/nonzero CDR gradient from the active term and zero
  masked framework gradient.
- **Layout test:** confirm 271 BTK, 35 XQQ, and 122 VHH tokens; confirm XQQ is
  excluded from all loss masks.
- **One-step H200 smoke:** compare current-holo E3-B versus this single causal
  epitope change on the same seed, recording term values and gradient norms.
- **Matched 15-seed panel:** current-holo E3-B control versus the holo-open
  micro-patch arm, followed by the existing AF3 holo then apo gate for all
  generator-qualified micro-patch designs.
