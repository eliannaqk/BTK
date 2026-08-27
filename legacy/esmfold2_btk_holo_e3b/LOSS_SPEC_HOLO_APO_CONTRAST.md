# Loss specification: BTK ligand-conditioned holo/apo contrast E3-B

Status: **draft — explicit user approval required before implementation**  
Owner/approval: pending  
Source provenance: this is a new BTK-local overlay proposal motivated by the
2026-07-19 AF3 pilot. It retains the upstream E3-B formula defined in
`/home/eqk3/generatorESMFold/oob-e1e3b-core/cookbook/tutorials/binder_design_losses.py`
unchanged and adds no code to that immutable core.

## Objective

The completed holo-only pilot found two high-confidence C-lobe binders, but
both also bind apo BTK by AF3. Holo conditioning alone therefore does not
teach ligand selectivity. This proposed arm uses the *same mutable VHH CDR
logits* in two forward passes per SGD step:

1. promote the existing E3-B C-lobe interaction in the XQQ holo state; and
2. penalize any predicted BTK--VHH contact in the no-XQQ apo state.

XQQ remains structural context only. No term rewards direct VHH--XQQ contact.

## Inputs and conventions

| Symbol | Tensor/meaning | Shape and convention |
|---|---|---|
| `D_H` | holo predicted distogram logits | full `[1, 271 + 35 + 122, 271 + 35 + 122, R]` token tensor; protein submatrix is explicitly extracted in `[BTK A, VHH B]` order |
| `D_A` | apo predicted distogram logits | `[1, 271 + 122, 271 + 122, R]` protein tensor in the same `[BTK A, VHH B]` order |
| `A` | BTK residue indices | positions `1..271` in each protein submatrix |
| `B` | VHH residue indices | positions `272..393` in each protein submatrix; all positions are eligible for structural pairs, but only CDR1 27--35, CDR2 48--58, and CDR3 96--111 receive sequence-logit gradients |
| `H` | holo E3-B hotspot indices | BTK positions `161,172,173,175,176,179,209,213,214,217,219,221` |
| `z^S_ij(r)` | distogram logit for state `S` in `{H,A}` and bin `r` | `R` is the critic's actual output width (64 or 128), with its current 2--52 A bin-center reconstruction |
| `C_15` | contact bins | `C_15 = {r : d_r < 15 A}` |
| `K_A` | apo anti-contact top-k | proposed fixed value `24` ordered BTK--VHH residue pairs |

The holo input is `[BTK protein A, XQQ ligand L, VHH protein B]`; the apo
input is `[BTK protein A, VHH protein B]`. The two layouts are never aligned
by a token-length offset: each uses explicit component masks and is reduced to
its BTK/VHH protein submatrix before loss computation.

## Mathematical definition

The existing, unchanged holo structural objective is

`L_H = 0.5 L_intra(B,B) + 0.5 L_inter(A,B) + 0.2 L_glob(B,B) + 0.5 L_E3B(H,B)`.

Here `L_E3B` is exactly the upstream 15 A conditional-contact cross-entropy,
averaged over the two lowest-loss VHH positions for each C-lobe hotspot. The
loss uses `H x B` only; it excludes the XQQ atom tokens.

For every apo BTK--VHH protein pair, define ordinary (not contact-conditioned)
contact probability

`p_A(i,j) = sum over r in C_15 of softmax(z^A_ij)(r)` for `(i,j) in A x B`.

Let `T_A` be the 24 largest values among all `p_A(i,j)`. Define the apo
anti-contact loss

`L_apo = mean over p in T_A of p`.

The proposed minimized structural objective is

`L_contrast = L_H + 0.5 L_apo`.

The unchanged ESMC pseudo-perplexity gradient is added exactly as in the pilot:
the SGD update direction is

`normalize(gradient L_contrast) + 0.05 normalize(gradient L_pPPL)`

under the existing mutable-CDR gradient mask. `L_apo` has a positive sign:
minimization reduces the strongest predicted apo BTK--VHH contacts. A first
step gradient diagnostic will report the E3-B and apo-term norms separately;
the campaign stops before a panel if either term is nonfinite or if all CDR
gradients are zero.

For final-sequence selection, every held-out critic must run both states. The
primary generator ranking is the mean held-out differential protein-interface
proxy

`S_diff = mean_heldout(S_H - S_A)`,

where each `S` is the existing BTK--VHH distogram iPTM proxy computed solely
from its state-specific protein submatrix. Holo score is retained as a hard
floor rather than allowing a nonbinding sequence to win on difference alone.

## Edge cases and numerical behavior

- Require all 12 hotspot positions to be in `A` and all `A`, `B`, and contact
  bin sets to be nonempty. Fail before a model forward otherwise.
- `K_A` is clamped to `min(24, |A|*|B|)`; with the fixed inputs it is 24.
- `p_A` is a direct softmax-sum in model dtype; no detach, clipping, or new
  epsilon is introduced. The top-k reduction remains differentiable at all
  non-tied entries, like E3-B's existing top-k reduction.
- XQQ has no apo token and is never included in `L_apo`; the holo ligand is
  excluded before `L_H` is evaluated.
- Both forward passes reuse the identical soft VHH distribution and per-step
  model choice/seed. Each autograd call is separate because compiled folding
  buffers cannot safely retain a graph across diagnostics.
- This is a contrastive *generator proxy*, not proof of ligand selectivity.
  Official AF3 holo then apo remains the required acceptance test.

## Worked micro-example

If the 24 largest apo contact probabilities begin
`{0.90, 0.80, 0.30, ...}`, and their mean is `0.25`, then the proposed apo
contribution is `0.5 * 0.25 = 0.125`. Moving the strongest two probabilities
to `0.20` and `0.10` lowers that contribution; moving them higher raises it.
In parallel, holo E3-B still lowers its C-lobe 15 A contact loss. Thus the
desired direction is high holo C-lobe confidence and low apo interface
probability, not generic loss of BTK binding.

## Verification plan

- **Value test:** a hand-constructed 64-bin apo distogram gives the expected
  15 A contact probabilities and top-24 mean; repeat for 128 bins.
- **Gradient test:** finite, nonzero gradients at mutable CDR logits from
  both `L_E3B` and `L_apo`; zero post-mask framework gradient.
- **Mask test:** reject ligand inclusion in either protein loss submatrix and
  reject invalid apo/holo component layouts.
- **No-op/ablation test:** the approved current holo-only E3-B overlay returns
  unchanged results when this contrast arm is not selected.
- **One-step H200 diagnostic:** inspect loss values, gradient norms, peak
  memory, and the holo/apo differential proxy before panel submission.
- **Comparison:** matched 15-seed holo-only E3-B control versus contrast E3-B
  arm, followed by AF3 holo/apo for every generator-qualified contrast design.
  A larger production cohort is contingent on this comparison producing AF3
  ligand-selective survivors.
