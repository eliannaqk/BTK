# Project status

Status date: 2026-08-27. All results below are computational unless explicitly
stated otherwise.

## Biological objective

Design a nanobody that:

1. binds the BTK kinase domain when a small-molecule TKI is bound;
2. does not bind BTK when the TKI is absent; and
3. retains the desired holo interface in full-length BTK in the cellular
   context, where other BTK domains can occlude a kinase-domain epitope.

The current reference holo state uses acalabrutinib, AF3 CCD `XQQ`. The
kinase-domain-only screen is a discovery step; full-length holo and apo
validation are required before experimental nomination.

## Current candidate evidence

The most recent checked-in website snapshot is the corrected round-023 panel
updated 2026-07-02. Its two computational send-forward candidates are:

| Candidate | KD holo iPTM | KD apo iPTM | KD delta | FL holo global iPTM | FL holo A-B iPTM | Contact consistency |
|---|---:|---:|---:|---:|---:|---|
| `BTK_8FD9_kdholo_nlobe_overlap_ci05_1888480_binder0` | 0.88 | 0.50 | 0.38 | 0.90 | 0.88 | pass |
| `BTK_8FD9_kdholo_nlobe_overlap_ci05_1888480_binder1` | 0.89 | 0.54 | 0.35 | 0.86 | 0.84 | pass |

These values come from `data/btk_round023_best.json` and are visible in
`website/index.html`. They show good predicted kinase-domain selectivity and
full-length holo compatibility. They do **not** yet establish the project
goal: full-length apo predictions are absent from this panel, and no matched
experimental binding assay is included.

## Lessons from prior campaigns

- N-lobe and alpha-C surfaces show the largest conformational signal in some
  kinase-domain comparisons, but many binders lose their interface in the
  full-length context. The round-023 pair above are predicted exceptions that
  need full-length apo confirmation.
- C-lobe surfaces are more compatible with full-length BTK, but generally
  provide a smaller ligand-dependent structural signal.
- A later holo-only ESMFold2 E3-B pilot generated two AF3-confirmed holo
  binders (seeds 7424 and 7432). Their BTK-A/VHH-B chain-pair iPTMs were
  0.89/0.85 in holo and 0.89/0.80 in apo, giving deltas 0.00/0.05. Neither
  passed the declared strict `delta > 0.05` selectivity rule.
- The target-only ESMFold2 control found little holo/apo rearrangement in the
  legacy 12-residue C-lobe footprint. This explains why holo-only generation
  can create good BTK binders without creating ligand dependence.

## Current delta-SASA hypothesis

Three no-VHH structural contexts were cross-referenced:

1. five matched exact-construct ESMFold2 BTK+XQQ versus BTK-only predictions;
2. one matched full-length AF3 holo/apo pair; and
3. experimental 8FD9 holo versus 1K2P apo kinase-domain structures.

The compact C-lobe state-gating pair with positive support across all three is:

| Exact 271-aa target | 8FD9 PDB | Canonical full length | Interpretation |
|---|---|---|---|
| `T149` | `A543` | `S543` | engineered T/S identity difference; keep mappings explicit |
| `Y157` | `A551` | `Y551` | state-supported anchor |

The surrounding proposed holo surface is exact-target
`T149,R150,L153,D154,D155,E156,Y157,T158,S159`, mapping to 8FD9 residues
`A543,A544,A547,A548,A549,A550,A551,A552,A553`. Only T149/Y157 have the
three-context state-opening evidence; the other residues enlarge the physical
surface and must not be described as individually state selective.

## Claim boundary

AF3 iPTM, ESMFold2 confidence, delta-SASA, Rosetta, Boltz, MINT, and MM/GBSA
are prioritization evidence. None proves binding, non-binding, intracellular
accessibility, or TKI-dependent selectivity. A final positive result requires
matched holo/apo experiments with both isolated kinase domain and full-length
BTK.
