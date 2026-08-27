# BTK ESMFold2 holo E3-B campaign setup

Status: **15-seed generator and AF3 holo/apo validation complete; target-only
matched ESMFold2 holo/apo control complete.** The shared ESMFold2 core remains
read-only; the ligand-aware path lives only in the add-only `overlay/` directory
below.

This directory is the campaign record for restarting BTK VHH design with the
ESMFold2 binder tutorial's unchanged SGD update and E3-B hotspot objective.
The runner remains the external codebase
`/home/eqk3/generatorESMFold/oob-e1e3b-core`; it is deliberately not edited
here. Its source base is Biohub `esm` commit
`cf002f1d2fb9220a0918fc8c5ea4e3b56d28fbaf`.

## Executable campaign path

The add-only implementation is in `overlay/`; it uses a three-component
ESMFold2 input (BTK chain A, XQQ, VHH chain B), builds masks from prepared
tokens, and extracts an ordered BTK+VHH loss submatrix. XQQ is present during
folding but cannot be rewarded as an OOB or E3-B contact.

Run `jobs/submit_btk_holo_e3b_campaign.sh` from a Slurm login host. It creates
a fresh output root under
`/home/eqk3/project_pi_mg269/eqk3/esmfold2_scratch/outputs/` and submits:

1. a deterministic smoke gate (holo OOB, holo E3-B, holo OOB repeat);
2. a matched 15-seed OOB versus E3-B H200 panel;
3. aggregation and generator confidence gating;
4. official AF3 holo cache/inference for generator candidates;
5. AF3 holo gating (BTK chain-A--VHH chain-B iPTM >= 0.80 and at least two
   C-lobe hotspot contacts; XQQ excluded from this score);
6. official AF3 apo cache/inference for every holo survivor; and
7. ligand-selectivity comparison (`holo - apo` metrics).

AF3 stages are submitted by dependency jobs. Their candidate manifests, task
manifests, metrics, selectivity table, and Slurm logs stay below that one
campaign root. The shared core source is checksum/status-captured only.

### Current launch

The original 2026-07-17 normal-QOS chain was superseded before it started.
The current launcher targets `prio_ji225`: `priority_gpu` for H200 work and
`priority` for CPU cache/gating work.
Current priority output root:
`/home/eqk3/project_pi_mg269/eqk3/esmfold2_scratch/outputs/btk_8fd9_xqq_clobe_e3b_sgd_20260719T151443Z`.
The initial smoke job is `18863063`; dependent panel array, aggregation, and
holo-AF3 staging jobs are `18863064`, `18863065`, and `18863066`. The exact
dependency IDs, source hashes, and protected-core dirty-state record are in
that root's `submission.json` and `provenance/` directory.

### Approved six-hour holo-surface E3-B campaign

The new production surface is the one local C-lobe epitope
`T149,R150,L153,D154,D155,E156,Y157,T158,S159` (8FD9
`A543,A544,A547,A548,A549,A550,A551,A552,A553`). It is specified in
`LOSS_SPEC_CLOBE_HOLO_SURFACE_APPROVED.md` and uses the unchanged E3-B/SGD
math with all nine residues treated equally. This is not a core change.

Launcher: `jobs/submit_btk_holo_surface_e3b_6h_campaign.sh`. It runs a
deterministic E3-B/repeat smoke on seed 7601, then one 64-GiB H200 for a
six-hour 58-seed E3-B-only panel. A design enters AF3 only when its held-out
BTK--VHH distogram-iPTM proxy is **strictly above 0.80**. Holo AF3 is then
scored by native chain-A--chain-B iPTM; native holo survivors above 0.80 with
at least two surface contacts automatically receive apo AF3. GPU AF3
inference is packed into up to three cached-input H200 shards, and final
selectivity remains holo A--B iPTM minus apo A--B iPTM.

Active output root:
`/home/eqk3/project_pi_mg269/eqk3/esmfold2_scratch/outputs/btk_8fd9_xqq_clobe_surface_e3b_sgd_6h_20260720T023935Z`.
Its smoke, six-hour panel, aggregate, and AF3 staging jobs are `18902483`,
`18902484`, `18902485`, and `18902486`, respectively. All use `prio_ji225`;
the downstream jobs are dependency-held until the preceding stage succeeds.

## Completed holo-only pilot

The priority 15-seed matched panel completed: E3-B improved the held-out
BTK--VHH generator proxy over OOB on all 15 paired seeds and supplied three
AF3 holo entrants. AF3 confirmed C-lobe holo interfaces for seeds 7424
(chain-pair BTK--VHH iPTM 0.89; 7/12 hotspots) and 7432 (0.85; 8/12), while
7427 failed the holo interface gate. Matched apo AF3 gave chain-pair iPTMs
of 0.89 and 0.80 for seeds 7424 and 7432, respectively. Both fail the
predeclared 0.05 holo-minus-apo selectivity threshold; this is zero
ligand-selective survivors, not evidence of selectivity.

`LOSS_SPEC_HOLO_APO_CONTRAST.md` is a draft for the next, dual-state
BTK-local E3-B arm. It requires explicit user approval before any code or H200
run; the shared core remains untouched.

`EPITOPE_REDISCOVERY.md` records the subsequent three-source dSASA discovery
pass. It rejects the state-conserved 12-residue footprint and nominates an
exact-target C-lobe holo-open micro-patch at T149/Y157. The corresponding
unchanged-math E3-B draft is `LOSS_SPEC_CLOBE_HOLO_OPEN_DRAFT.md`; it is not
implemented or runnable until explicitly approved.

The completed panel has 15 matched E3-B and OOB arms. E3-B won all 15
held-out BTK--VHH interface-proxy comparisons (mean delta +0.1783); seed 7424
is the sole held-out result above 0.80 (0.8131). All three generator entrants
completed holo AF3; only 7424 and 7432 advanced to apo AF3 and both failed the
ligand-selectivity criterion described above.

## Target-only ESMFold2 holo/apo control

Before comparing VHH complexes, array `18876613_[0-4]` refolded the exact
271-aa BTK chain with XQQ and without XQQ, but no nanobody in either state.
Each matched ESMFold2 seed used 20 loops, 100 sampling steps, five diffusion
samples, and pTM sample selection. After apo-to-holo BTK alignment, the
five-seed median whole-BTK, C-lobe, and C-lobe-hotspot CA RMSDs were 0.72 A,
0.75 A, and 0.69 A, respectively (means 0.72 A, 0.75 A, and 0.62 A). Eleven
of twelve hotspots moved <=0.96 A in every seed; T161 is the exception,
moving 1.37 A on average (maximum 1.92 A). XQQ was present in all holo folds
and lay 3.92 A mean minimum distance from C481 SG, but no covalent bond was
specified. Therefore the patch is geometrically stable for a C-lobe binder,
but ESMFold2 does not show a large ligand-specific rearrangement there to
support a ligand-selectivity mechanism by itself. The local static inputs and
comparator are in `analysis/`; output is
`/home/eqk3/project_pi_mg269/eqk3/esmfold2_scratch/outputs/btk_esmfold2_target_only_holo_apo_20260719T201220Z`.

## Chosen biological contract

- **Target:** the exact prior 8FD9 kinase-domain chain-A construct: 271 aa,
  PDB residues 395--665, including its terminal six-His (`HHHHHH`) tag.
- **Holo context:** acalabrutinib, CCD `XQQ`.
- **Design chain:** the 122-aa VHH framework used in the established BTK
  C-lobe campaign; only CDR1 (27--35), CDR2 (48--58), and CDR3 (96--111) are
  mutable.
- **Steering epitope:** the full-length-survivor C-lobe footprint, not the
  newer N-lobe confirmation arm. Its source PDB positions and exact
  sequence-index mapping are in `inputs/c_lobe_hotspots.tsv`.
- **Selectivity claim:** the generator is conditioned on the holo complex,
  but holo-only generation is not evidence of ligand selectivity. Every
  generator-gated VHH is automatically subject to matched kinase-domain
  holo/apo AF3 validation. Full-length holo/apo AF3 remains a downstream
  follow-up for ligand-selective kinase-domain survivors.

The C-lobe is selected because it is the established lineage with a final
survivor after holo/apo, developability, orthogonal, and full-length filtering.
The evidence and the existing scoring thresholds remain in
`../handoff/HANDOFF.md` and `../handoff/SCORING_RUBRIC.md`.

## Staged inputs

| Item | Campaign-local record | Authoritative prior source |
|---|---|---|
| Exact kinase sequence | `inputs/btk_8fd9_chain_a.fasta` | `../handoff/templates/btk_holo_template.json` |
| Protein + ligand + VHH chain contract | `inputs/holo_components.json` | `../handoff/templates/btk_holo_template.json` |
| VHH display/runtime prompts | `inputs/vhh_cdr_prompt.fasta` | `../jobs/vhh_settings_btk_patch1_clobe_flsurv_devclean.yml` |
| C-lobe PDB-to-sequence map | `inputs/c_lobe_hotspots.tsv` | same YAML and `../data/btk/structures/pdb/8fd9_btk_chainA.pdb` |
| Immutable source and input hashes | `inputs/PROVENANCE.sha256`, `inputs/PROVENANCE.md` | paths listed in those files |
| Proposed campaign contract | `CAMPAIGN_SPEC.json` | this staged record |
| Core adaptation contract and tests | `CORE_EXTENSION_SPEC.md`, `overlay/`, `test/` | source-level design and add-only implementation |
| E3-B mask/loss specification | `LOSS_SPEC.md` | source-level design, not implementation |

## Required implementation boundary

The current tutorial is a two-protein-chain generator. It constructs only
`ProteinInput` values, writes a soft residue tensor for a target-prefix /
binder-suffix layout, and derives all masks from `binder_length`. Adding XQQ
therefore cannot be a one-line append: XQQ has atom-tokenized ligand entries
and would otherwise be mistaken for target residues by the OOB interface loss,
E3-B mask, and confidence proxy.

`CORE_EXTENSION_SPEC.md` defines the minimal experimental overlay: use the
ordered input `[BTK protein A, XQQ ligand L, mutable VHH B]`, keep VHH last,
and replace every length-derived target/binder assumption with explicit token
masks. The E3-B hotspot set and the OOB inter-contact loss must address **BTK
protein tokens only**; XQQ supplies structural context and is not a rewarded
direct-contact epitope.

Implementation is confined to this BTK-specific `overlay/`; it never modifies
`oob-e1e3b-core`. The unmodified two-protein tutorial remains untouched, and
the new token-layout invariants are covered by `test/test_btk_holo_layout.py`.

## Campaign sequence

1. User approved `CORE_EXTENSION_SPEC.md` and `LOSS_SPEC.md` on 2026-07-17.
2. The approved component-layout overlay and CPU-only layout tests are in this
   campaign directory; the shared core is an immutable dependency.
3. Run a CPU input/CCD preflight; then the submitted H200 smoke performs the
   first-step gradient diagnostic with seed 7421 and checks a deterministic
   holo OOB repeat.
4. If the smoke passes, the dependency submits the matched 15-seed holo
   OOB-versus-E3-B SGD panel (`7421`--`7435`).
5. The dependency then stages official KD holo AF3 (BTK+XQQ+VHH) for E3-B
   generator survivors, gates on holo iPTM/hotspot hits, and stages KD apo
   AF3 for every holo survivor before producing the selectivity table.
6. Full-length holo/apo AF3 is intentionally downstream of this KD screen and
   must be staged as a separate follow-up before experimental ordering.

Large artifacts belong under
`/home/eqk3/project_pi_mg269/eqk3/esmfold2_scratch/outputs/`, using a new
timestamped `btk_holo_e3b_*` root. Do not put model outputs in this shared
campaign directory or in the runner checkout.

## Deliberately out of scope

- No core edits or worktree: `oob-e1e3b-core` is used only as a runner.
- No apo-negative generator objective or direct ligand-contact reward. Either
  would be a new loss design requiring a separate approval gate.
- No automatic full-length AF3 in this first dependency chain; it follows only
  after kinase-domain ligand-selective survivors are available.
- No copied ligand parameters: ESMFold2 resolves `XQQ` from its own CCD
  resources and AF3 receives `XQQ` through its template JSON.
