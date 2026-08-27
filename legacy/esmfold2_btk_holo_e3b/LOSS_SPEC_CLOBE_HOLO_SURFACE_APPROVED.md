# Loss specification: BTK C-lobe holo surface E3-B

Status: **approved for the 2026-07-19 six-hour E3-B campaign**  
Approval: user instruction, “kick off a 6 hour e3b campaign” after the exact
surface and existing E3-B formula were presented.  
Scope: campaign-local overlay only; the immutable
`/home/eqk3/generatorESMFold/oob-e1e3b-core` is not modified.  
Source provenance: [EPITOPE_SURFACE_EXPANSION.md](EPITOPE_SURFACE_EXPANSION.md)
and the unchanged E3-B implementation in
`cookbook/tutorials/binder_design_losses.py` at core revision
`cf002f1d2fb9220a0918fc8c5ea4e3b56d28fbaf`.

## Objective

Anchor VHH CDR design to one compact, solvent-exposed BTK C-lobe surface in
the BTK+XQQ holo fold. This is an equal-weight surface-contact E3-B arm. It
does not introduce a direct XQQ-contact term, apo loss, alternate optimizer,
or any shared-core modification.

## Inputs, masks, and constants

| Symbol | Meaning | Shape / convention |
|---|---|---|
| `D` | Holo ESMFold2 distogram logits after protein extraction | `[batch,393,393,R]`, ordered BTK A (271) then VHH B (122) |
| `A` | BTK protein-A positions | exactly `1..271` of the 8FD9 sequence |
| `L` | XQQ ligand tokens | present in every forward; excluded before `D` and from all E3-B pairs |
| `B` | VHH protein-B positions | 122 positions; all are contact candidates; only 36 CDR prompt positions receive logit gradients |
| `H_surface` | Equal-weight BTK anchor surface | `(149,150,153,154,155,156,157,158,159)` |
| PDB mapping | Target-position mapping for `H_surface` | `A543,A544,A547,A548,A549,A550,A551,A552,A553` |
| `c` | Contact cutoff | 15.0 A, unchanged |
| `k` | Contacts retained per target surface residue | 2, or `min(2, |B|)` |
| `w` | E3-B weight | 0.5, unchanged |

`D` is extracted from the full `[BTK A, XQQ L, VHH B]` fold by retaining only
the explicit protein rows/columns. Thus the ligand conditions the model input,
but no atom-tokenized XQQ index can be mistaken for an E3-B hotspot.

## Mathematical definition

For each `(h,b)` in `H_surface x B`, let `ell_hb` be the unchanged upstream
conditional contact cross-entropy over all distogram bins whose center is less
than `c=15 A`. Let `TopK_2` return the two lowest values along VHH position
`b`. The minimized E3-B term is:

`L_E3B_surface = 0.5 * mean_{h in H_surface}(mean(TopK_2({ell_hb | b in B}))).`

The total structural loss is unchanged:

`L_struct = 0.5 L_intra(B,B) + 0.5 L_inter(A,B) + 0.2 L_glob(B,B) + L_E3B_surface.`

The total SGD update additionally retains the existing pseudo-perplexity
gradient contribution at its unchanged coefficient of `0.05` after the
upstream normalized-gradient operation. Temperature, 150-step schedule,
critic set, legacy-SGD learning-rate schedule, contact-bin conventions,
and differentiable path are otherwise unchanged.

### Worked shape/value example

For one batch, `H_surface` has nine residues and `B` has 122 positions, so the
pair-loss tensor has shape `[1,9,122]`. If the two lowest losses for the nine
surface residues average to
`[0.8, 1.0, 0.7, 1.2, 0.9, 0.6, 0.5, 1.1, 0.7]`, their mean is `0.8333` and
the weighted E3-B contribution is `0.4167`. Lower pair losses remain favored.

## Edge cases and numerical behavior

- Require the nine unique indices above, all within `A`; reject duplicate,
  empty, or out-of-range surface masks before model loading.
- Require nonempty `A`, `B`, and contact-bin set. Use `min(k, |B|)` for top-k.
- Preserve the upstream `-1e7` masking for non-contact bins, concrete 64/128
  distogram-bin behavior, softmax numerics, and all existing detach/epsilon
  choices. No coordinate restraint, ligand pose constraint, clipping, or new
  nondifferentiable reduction is added.
- The XQQ ligand is fixed with respect to sequence logits; only VHH CDR logits
  receive nonzero gradients. The gradient diagnostic must show finite,
  nonzero mutable CDR gradients and zero masked-framework gradients.

## Six-hour production contract and AF3 follow-up

- One deterministic H200 smoke repeats the E3-B arm on seed 7601. The selected
  sequence, held-out BTK--VHH distogram-iPTM proxy, and trajectory excluding
  runtime statistics must match exactly.
- One priority H200 then runs the E3-B-only 58-seed panel (seeds 7601--7658),
  with a six-hour Slurm limit and 64 GiB requested host memory. The smoke result
  is reused as the first panel member; 57 additional trajectories are run.
- A result enters official AF3 holo staging only when its **held-out
  BTK--VHH distogram iPTM proxy is strictly greater than 0.80**. This is a
  generator screening proxy, not AF3 native iPTM.
- Holo AF3 uses the chain-A--chain-B native interface iPTM; candidates above
  0.80 with at least two 5 A contacts to `H_surface` automatically receive apo
  AF3. The final selectivity score is AF3 A--B holo iPTM minus apo iPTM; XQQ
  is excluded from that metric.
