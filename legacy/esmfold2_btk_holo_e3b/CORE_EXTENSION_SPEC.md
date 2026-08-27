# Core extension specification: BTK kinase + XQQ holo input

Status: **approved for add-only overlay implementation**  
Owner/approval: user approval in conversation, 2026-07-17  
Date: 2026-07-17  
Target runner: `/home/eqk3/generatorESMFold/oob-e1e3b-core` at
`cf002f1d2fb9220a0918fc8c5ea4e3b56d28fbaf`  
Implementation location: `overlay/` in this BTK campaign directory, importing
the shared core read-only; never the shared core checkout.

## Why an overlay is required

The current tutorial is explicitly a two-protein-chain design path:

- `fold_and_get_distogram()` builds only `ProteinInput` objects from
  `target_sequence|binder_sequence`.
- `res_type_soft` is constructed by concatenating fixed target amino-acid
  rows and soft binder amino-acid rows.
- OOB intra/inter-contact, globularity, E3-B masks, and the confidence proxy
  infer chain membership from a final `binder_length` suffix.

`LigandInput(id="L", ccd=["XQQ"])` is supported by ESMFold2 input
preparation, but it is atom-tokenized. Appending it naively would make its
tokens part of the inferred target and would silently reward VHH--XQQ contact
or index C-lobe hotspots incorrectly.

## Approved-if-implemented input layout

Construct each differentiable ESMFold2 input in this order:

```python
StructurePredictionInput(
    sequences=[
        ProteinInput(id="A", sequence=BTK_8FD9_CHAIN_A, msa=None),
        LigandInput(id="L", ccd=["XQQ"]),
        ProteinInput(id="B", sequence=argmax_vhh_sequence, msa=None),
    ]
)
```

VHH is intentionally last, which makes its protein-token region contiguous
and preserves the existing logit-to-sequence relationship. Chain labels are
an ESMFold2-internal contract; AF3 downstream templates retain their existing
`A` target, `B` binder, `C` ligand convention.

Before writing the overlay, inspect the actual prepared tensors from this
exact SPI and the installed model's `res_type_soft` path. The overlay must
construct a full-token soft representation that:

1. retains fixed hard identities for BTK protein tokens;
2. injects differentiable soft amino-acid rows only for the VHH protein
   tokens;
3. leaves every atom-tokenized XQQ ligand entry hard and correctly aligned;
4. never assumes that number of ligand tokens equals one.

Do not use the existing `target_one_hot || padded_design` concatenation for
this case without proving its shape and token alignment.

## Required explicit layout object

The experimental overlay must derive a `ComponentLayout` from prepared
features, with boolean masks or index arrays for:

| Field | Required meaning |
|---|---|
| `btk_protein_mask` | all and only chain-A protein tokens (271) |
| `ligand_mask` | all and only atom-tokenized XQQ entries |
| `binder_mask` | all and only chain-B VHH protein tokens (122) |
| `cdr_mutable_mask` | VHH positions 27--35, 48--58, and 96--111 |
| `hotspot_mask` | BTK positions from `inputs/c_lobe_hotspots.tsv` only |

All loss and reporting functions must consume this layout rather than derive a
target prefix using `full_length - binder_length`. The two-protein path must
continue to use the original statements and remain bit-identical.

## Objective behavior

- Keep the tutorial's SGD optimizer and its legacy temperature-scaled update.
- Retain OOB binder intra-contact and globularity terms on VHH only.
- Change OOB inter-contact to score **BTK protein A versus VHH B**, excluding
  XQQ from the target mask.
- Retain E3-B exactly as the existing top-two full-VHH contact objective, but
  index its hotspots from `hotspot_mask` and its candidates from
  `binder_mask`.
- Do not add a direct XQQ contact term. XQQ supplies holo context; rewarding
  direct ligand contact would produce a different and less selective design
  question.
- The generator's selection/held-out screen must use the BTK--VHH-only
  distogram iPTM proxy calculated after explicit protein-submatrix extraction.
  Do not use the model's complex-wide iPTM scalar because that may incorporate
  the third XQQ component. The optional CDR-only proxy is not required. The
  overlay reconstructs the legacy 2--52 A bin-center convention for the
  actual critic bin count (64 release or 128 experimental), since the shared
  128-bin proxy cannot score the release critic safely.

The complementary apo state is a downstream AF3 screen in this first arm, not
a negative training loss. A simultaneous holo/apo contrastive objective would
be a separate proposed loss and requires a separate approval.

## Required verification before a campaign

1. **CPU input preflight:** `load_ccd()` resolves XQQ; the SPI prepares; masks
   are disjoint and exhaustive across the three components; C-lobe residue
   letters and token indices match `c_lobe_hotspots.tsv`.
2. **Unit tests:** existing two-protein OOB test is unchanged; new layout test
   proves no ligand token enters the BTK or hotspot masks; E3-B selects only
   BTK-hotspot-to-VHH pairs; only mutable CDR logits receive gradients.
3. **One-step H200 diagnostic (seed 7421):** finite forward/loss/gradients,
   nonzero CDR gradients, no fixed-framework update, and an XQQ component in
   the predicted complex.
4. **Deterministic smoke:** holo OOB, holo E3-B-SGD, then holo OOB repeat.
   The two OOB trajectories must agree after runtime-only fields are removed.
5. **Holo-context gate:** compare target-only versus target+XQQ folds against
   the 8FD9/1K2P conformational markers before interpreting the ligand input
   as meaningful conditioning. If adding XQQ does not produce a detectable,
   reproducible holo-context effect, stop before the 15-seed panel.
6. **Matched panel:** OOB versus E3-B, seeds 7421--7435, same source snapshot,
   runtime controls, prompt, target, ligand, and scorer set.

## Non-goals / protected behavior

- No change to `/home/eqk3/generatorESMFold/oob-e1e3b-core` at this stage.
- No change to the immutable upstream baseline.
- No reuse of legacy BindCraft loss weights as ESMFold2 loss weights.
- No claim that ESMFold2 confidence or the holo input proves binding,
  selectivity, or ligand-induced conformational locking.
