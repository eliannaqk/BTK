# Loss specification: BTK holo C-lobe differential core E3-B

Status: **approved for deterministic strict-core smoke validation**  
Owner/approval: user approval, “yes sounds great” (2026-07-21).  
Scope: a future campaign-local manifest only; no change to
`/home/eqk3/generatorESMFold/oob-e1e3b-core`.  
Source provenance: [EPITOPE_REDISCOVERY_20A_DSASA.md](EPITOPE_REDISCOVERY_20A_DSASA.md)
and the unchanged E3-B implementation in
`cookbook/tutorials/binder_design_losses.py` at core revision
`cf002f1d2fb9220a0918fc8c5ea4e3b56d28fbaf`.

## Objective

Replace the completed campaign's equal-weight nine-residue C-lobe **surface**
mask with only the two residues that have positive holo-minus-apo dSASA in all
three independent analyses. The term promotes VHH CDR contact to the
ligand-dependent C-lobe core while preserving the existing BTK+XQQ input,
SGD update, CDR mutation mask, and all upstream E3-B mathematics.

## Inputs and conventions

| Symbol | Tensor / meaning | Shape and convention |
| --- | --- | --- |
| `D` | Holo ESMFold2 protein distogram logits | `[batch,393,393,R]`, after extracting only BTK A (271) and VHH B (122) from the full `[BTK A, XQQ L, VHH B]` fold |
| `L` | XQQ ligand tokens | Present in every model forward; excluded before `D` and excluded from every E3-B pair |
| `B` | VHH positions | 122 contact candidates; only the 36 CDR prompt positions carry sequence-logit gradients |
| `H_core` | differential BTK C-lobe target positions | `(149, 157)`, mapping to 8FD9 chain A residues `(543, 551)` / T149 and Y157 |
| `c` | E3-B contact cutoff | `15.0 A`, unchanged |
| `k` | retained VHH contacts per target residue | `2`, or `min(2, |B|)`, unchanged |
| `w` | E3-B weight | `0.5`, unchanged |

The residue choice is evidence-led: T149 has dSASA `+6.06 / +13.01 / +12.39
A2`, and Y157 `+7.95 / +42.61 / +55.73 A2`, in exact-target ESMFold2 /
full-length AF3 / kinase-domain crystal comparisons, respectively. Both are
positive in all five matched ESMFold2 holo/apo pairs.

## Mathematical definition

For each `(h,b)` in `H_core x B`, let `ell_hb` be the unchanged upstream
conditional-contact cross-entropy across distogram bins whose centers are
less than `c`. Let `TopK_2` return the two smallest values across VHH position
`b`. The added E3-B term is:

`L_E3B_core = 0.5 * mean_{h in H_core}(mean(TopK_2({ell_hb | b in B}))).`

The total structural objective remains:

`L_struct = 0.5 L_intra(B,B) + 0.5 L_inter(A,B) + 0.2 L_glob(B,B) + L_E3B_core.`

The total SGD update retains the current pseudo-perplexity contribution with
coefficient `0.05` after the upstream normalized-gradient operation. The
temperature schedule, 150 steps, critics, learning-rate schedule, and all
distogram-bin conventions remain unchanged.

## Worked micro-example

For one batch, the E3-B pair-loss tensor changes from `[1,9,122]` in the
completed surface arm to `[1,2,122]`. If the two target-wise TopK means are
`[0.60, 0.90]`, then `L_E3B_core = 0.5 * mean([0.60,0.90]) = 0.375`.
Lower contact loss remains favored. T149 and Y157 receive equal weight; no
other BTK residue receives an E3-B epitope weight.

## Edge cases and numerical behavior

- Require exactly the unique target indices `(149,157)`, each within the
  271-residue BTK sequence; fail before model loading for an empty, duplicate,
  or out-of-range set.
- Require nonempty BTK and VHH protein token masks and at least one contact
  distogram bin. Use `min(k, |B|)` if the binder is shorter than two residues.
- Preserve the upstream contact-bin mask, softmax/dtype behavior, `-1e7`
  non-contact mask, detach points, and epsilon choices.
- XQQ remains fixed with respect to sequence logits. The smoke diagnostic
  must show finite, nonzero CDR gradients from `L_E3B_core` and zero gradients
  at fixed framework positions.

## Schedule and validation interaction

- Apply `L_E3B_core` at weight `0.5` on every existing 150 SGD steps; no
  ramp, apo-negative term, direct ligand-contact term, or optimizer change.
- This specification changes **only the generator E3-B target mask**. AF3
  should report contacts to both T149/Y157 as a separate core-contact metric;
  any change to the prior AF3 surface-contact gate is out of scope here and
  requires its own explicit decision.
- Compare the strict-core arm against the completed nine-residue surface arm
  on matched deterministic seeds, with automatic holo then apo AF3 applied to
  the same generator-confidence threshold.

## Verification plan

- Value test: confirm the overlay passes `(149,157)` in the documented order
  and yields the upstream E3-B scalar on a deterministic forward.
- Gradient test: E3-B gradient is finite/nonzero on mutable CDR positions and
  zero on fixed framework positions.
- Mask test: ligand tokens are excluded; an empty/duplicate/out-of-range core
  mask fails before the model forward.
- Deterministic test: repeat one seed with identical sequence, core E3-B
  trajectory, and held-out BTK--VHH proxy.
- Comparison: a new matched-seed strict-core versus completed surface-arm
  panel, followed by the unchanged official AF3 holo/apo selectivity workflow.
