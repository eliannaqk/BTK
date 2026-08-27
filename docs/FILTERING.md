# Filtering contract

The filter order encodes the biological goal. A high holo iPTM alone is not a
successful result.

## Required computational gates

| Stage | Metric | Continue | Reject or hold |
|---|---|---|---|
| Epitope discovery | Protein-only `delta-SASA = holo - apo` | Positive delta, holo SASA at least 20 A2, compact surface, and support in more than one structural context | Buried holo residues, isolated/non-compact hits, or signal from only one unstable model |
| Generation | Held-out BTK-VHH interface proxy | Prefer `> 0.80`; record the exact proxy implementation | Generator-selected score only, missing held-out check, or direct reward for contacting XQQ without a validated ligand pose |
| KD holo AF3 | Native `chain_pair_iptm[A][B]` and epitope contacts | iPTM at least 0.80 and at least two intended hotspot contacts | Low iPTM or wrong surface |
| KD apo AF3 | Native `chain_pair_iptm[A][B]` | Apo below 0.80 and `holo - apo > 0.05`; larger separation is better | Apo at least 0.80 or delta at most 0.05 |
| Full-length holo AF3 | Global and `chain_pair_iptm[A][B]`, interface pLDDT/ipAE, contact map | Both iPTM values at least 0.80 and kinase-domain contact consistency passes | Interface lost, non-kinase binding, or occluded epitope |
| Full-length apo AF3 | `chain_pair_iptm[A][B]` under the matched protocol | Lower than full-length holo with a meaningful margin; use the same strict `>0.05` delta as a minimum triage rule | High apo confidence, no separation, or missing result at ordering time |
| Developability/diversity | Sequence liabilities and clustering | No major liability and retain diverse representatives | Duplicate families or severe liabilities |
| Experiment | Matched binding with and without TKI | Detectable holo binding and apo non-binding to a predeclared assay limit in both KD and full length | Apo binding or loss of full-length holo binding |

The historical controller used adaptive Otsu selection with a fallback minimum
delta of 0.05. For small panels, Otsu is unstable; apply the fixed rule and
show raw holo/apo values. For the E3-B pilot the declared requirement was
strictly greater than 0.05, so a delta exactly equal to 0.05 failed.

## Metric definitions

- `chain_pair_iptm[A][B]`: AF3 target-chain A to binder-chain B interface
  confidence. This is the canonical comparison because holo complexes also
  contain ligand chain/component C.
- Complex-wide `iPTM`: useful audit field, but not a substitute for the A-B
  interface because ligand-related terms can change it.
- `delta_iPTM`: matched holo A-B iPTM minus apo A-B iPTM using the same model
  version, features, seeds, target sequence, binder sequence, and scoring code.
- `contact consistency`: whether the full-length model retains the intended
  kinase-domain contact footprint without gaining excessive non-kinase
  contacts.
- `delta-SASA`: per-residue protein-only SASA in the holo conformation minus
  protein-only SASA in the apo conformation. Positive values identify a
  ligand-associated opening. Ligand atoms are removed before both SASA
  calculations.

## Filters displayed on the website

`website/index.html` contains two related but different universes:

- corrected round-023: 9 final computational candidates, 3 with full-length
  holo iPTM at least 0.80, and 2 with both full-length confidence and contact
  consistency;
- legacy round-011: 42 rows that passed the historical five-stage
  ligand-selective/developability pipeline.

The website is a curated set, not the complete generated universe. A row
labeled `Legacy final` should not be assumed to pass current full-length
holo/apo criteria. Sort or filter on source round, KD holo, KD apo, delta,
full-length A-B iPTM, recommendation, and contact status together.

## Required reporting fields

Every new candidate table must include:

- stable design ID and exact VHH sequence;
- target sequence/construct identifier and residue-numbering system;
- holo and apo AF3 model version, feature mode, model seeds, and input hashes;
- A-B chain-pair iPTM, complex-wide iPTM, interface pLDDT/ipAE, and contacts;
- holo-minus-apo values without rounding before thresholding;
- kinase-domain and full-length results in both ligand states;
- pass/fail reason at every stage; and
- paths or artifact identifiers for inputs, caches, outputs, and metric scripts.
