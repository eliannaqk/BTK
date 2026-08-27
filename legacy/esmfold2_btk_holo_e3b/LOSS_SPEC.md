# Loss specification: BTK holo C-lobe E3-B mask adaptation

Status: **approved for add-only overlay implementation**  
Owner/approval: user approval in conversation, 2026-07-17  
Source provenance: existing E3-B implementation in
`/home/eqk3/generatorESMFold/oob-e1e3b-core/cookbook/tutorials/binder_design_losses.py`
at source base `cf002f1d2fb9220a0918fc8c5ea4e3b56d28fbaf`; this document
changes component masks only, not the E3-B formula, cutoff, top-k reduction,
or SGD update.

## Objective

Condition VHH generation on the BTK kinase-domain holo input (BTK plus XQQ)
and steer it toward the proven C-lobe footprint. XQQ must be present in the
folding input but must not itself be an E3-B hotspot or a rewarded interface
target. This keeps the intended mechanism as recognition of the ligand-bound
BTK surface rather than generic direct ligand capture.

## Inputs and conventions

| Symbol | Meaning | Shape / convention |
|---|---|---|
| `D` | Predicted distogram logits | `[batch, token, token, bin]` |
| `A` | BTK protein-A token mask | exactly 271 protein tokens |
| `L` | XQQ ligand token mask | one or more atom-tokenized entries |
| `B` | VHH protein-B token mask | exactly 122 protein tokens |
| `H` | C-lobe hotspot mask | subset of `A`; positions 161, 172, 173, 175, 176, 179, 209, 213, 214, 217, 219, 221 |
| `c` | E3-B contact cutoff | 15.0 Angstrom |
| `k` | Contacts retained per hotspot | 2 |
| `w` | E3-B weight | 0.5 |

PDB residues in the historical YAML are not ESMFold2 sequence positions.
`inputs/c_lobe_hotspots.tsv` is the authoritative conversion. `A`, `L`, and
`B` are disjoint; all E3-B pairs are in `H x B`, never `L x B`.

## Mathematical definition

For a pair `(h, b)`, let `z_hb(r)` be its distogram logits and `d_r` the
fixed bin centers. Let `C = {r : d_r < c}`. The existing conditional-contact
distribution and pair loss are

`q_hb(r) = softmax(z_hb(r) - 1e7 * 1[r not in C])`

`ell_hb = - sum_r q_hb(r) log softmax(z_hb)(r)`.

For every hotspot `h` in `H`, retain the two lowest `ell_hb` values over every
VHH position `b` in `B` (framework positions remain eligible), then minimize

`L_E3B = w * mean_h(mean of lowest-k_b ell_hb)`.

The OOB structural total keeps its current coefficients, with its
inter-contact mask changed from the inferred non-binder prefix to `A` only:

`L_struct = 0.5 L_intra(B,B) + 0.5 L_inter(A,B) + 0.2 L_glob(B,B) + L_E3B`.

The existing pPPL branch and legacy SGD gradient normalization are unchanged.
The loss sign is unchanged: the optimizer minimizes this scalar.

## Edge cases and numerical behavior

- Require nonempty `A`, `B`, and `H`; fail before model execution otherwise.
- Require `H subset A`; fail if a ligand or VHH token is nominated as a
  hotspot.
- For `k > |B|`, use `min(k, |B|)`, matching existing E3-B behavior.
- XQQ may contain multiple atom tokens; it is excluded by masks, never by an
  assumed fixed length.
- Contact logits retain the existing `-1e7` non-contact-bin masking and use
  the model dtype/device. No new epsilon, clipping, or detached operation is
  introduced.
- A zero E3-B weight must route through the untouched two-protein OOB code;
  the new three-component path is not claimed bit-identical to a two-component
  fold because the molecular input differs.

## Worked micro-example

With one hotspot `h`, four VHH positions `{b1,b2,b3,b4}`, and pair losses
`{3.0, 0.8, 1.2, 2.0}`, the unweighted hotspot term is the mean of the two
lowest values, `(0.8 + 1.2) / 2 = 1.0`; the weighted contribution is `0.5`.
If the ligand has ten tokens, none can enter this set because the candidate
mask is `B`, not the all-nonbinder prefix.

## Verification plan

- **Value test:** hand-constructed three-component masks reproduce the same
  top-two E3-B scalar as the existing pair-loss formula.
- **Gradient test:** the E3-B gradient is finite at all mutable CDR logits and
  zero at fixed framework logits after the standard gradient mask.
- **Mask/empty-set test:** reject cross-component overlap; return no active
  E3-B term only for the documented zero-weight OOB configuration.
- **No-op test:** exact two-protein OOB regression remains unchanged.
- **15-seed comparison:** matched holo OOB versus holo E3-B SGD, 7421--7435;
  confidence metrics are screening proxies, followed by AF3 holo/apo testing.
