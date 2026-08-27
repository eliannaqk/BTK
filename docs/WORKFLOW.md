# Reproducible workflow

## 1. Pin the biological inputs

Choose one TKI and record its CCD code, structure source, covalent-bond policy,
and target construct. The current reference is acalabrutinib (`XQQ`). Use:

- `data/btk_kinase_domain_8fd9_construct.fasta` for the exact engineered
  271-aa 8FD9 construct, including its six-His tag;
- `data/btk_full_length_p35991.fasta` for canonical 659-aa human BTK; and
- `data/structure_manifest.csv` for structure roles and caveats.

Do not silently replace exact target position 149 (`T`) with canonical residue
543 (`S`), or mix construct positions with PDB author numbering.

## 2. Generate matched target-only structures

For every new ligand/construct comparison, run official AF3 with the normal
full data pipeline for all protein chains. Use the same model version and
model seeds for holo and apo. If features do not already exist for the exact
inputs, run a CPU cache stage with at least 8 CPUs and 32 GB, then packed GPU
inference from the cached `*_data.json` files.

`workflow/stage_af3_pairs.py` creates matched kinase-domain/full-length
holo/apo JSONs. The Slurm examples deliberately separate CPU caching from GPU
inference. They are templates: provide cluster paths through environment
variables and review account/partition settings before submission.

AF3 can generate paired MSA features where useful when `pairedMsa` is left for
the full data pipeline. Do not replace the primary analysis with a
single-sequence/no-template control.

## 3. Compute protein-only delta-SASA

Run `scripts/compute_dsasa.py` separately on the matched kinase-domain and
full-length pairs. The maintained code:

- keeps the first model and selected protein chain;
- removes ligand, water, ions, and other hetero components;
- calculates per-atom SASA with a 1.4 A probe;
- sums atom SASA by author residue number;
- reports holo SASA, apo SASA, delta, residue-identity agreement, and CA
  alignment RMSD for audit; and
- records input SHA-256 hashes.

SASA is invariant to rigid-body alignment. The alignment RMSD is a diagnostic,
not an input to SASA.

## 4. Build compact epitope hypotheses

Use `scripts/rank_hotspots.py` with a default minimum delta-SASA of 10 A2 and
minimum holo SASA of 20 A2. Spatial patches are non-transitive neighborhoods
around the strongest unused seed; this avoids joining two protein faces by a
long chain of pairwise contacts.

Cross-reference `data/previously_used_hotspots.csv`. Prioritize genuinely
underexplored surfaces while retaining at least one state-supported anchor.
Check local surface orientation visually; a raw CA sphere can cross a thin
kinase domain and should not be treated as a final epitope definition.

## 5. Generate binders

Generate separate, labeled arms rather than mixing hypotheses:

- N-lobe state-change arm, with an explicit full-length occlusion penalty or
  early full-length gate;
- C-lobe state-gated arm centered on T149/Y157 and its adjacent physical
  surface; and
- optional underexplored distal/edge surfaces supported by new delta-SASA.

For ligand-aware ESMFold2 generation, keep components ordered as BTK target,
XQQ context, then VHH. Mask BTK, ligand, and binder tokens explicitly. Do not
allow the direct BTK-VHH objective to interpret XQQ atom tokens as target
residues. The exact prior implementation is retained under
`legacy/esmfold2_btk_holo_e3b/`.

## 6. Apply KD holo then KD apo AF3 gates

Run holo AF3 first only as an efficiency gate. Every holo survivor must receive
matched apo AF3 automatically. Compare target A/binder B chain-pair iPTM, not
complex-wide iPTM. Require intended hotspot contacts and retain all raw values.

## 7. Apply full-length holo and apo gates

Run both full-length states for every kinase-domain-selective candidate before
ordering. Confirm that the same kinase-domain surface is contacted and that
non-kinase contacts do not dominate. A full-length holo-only success is
incomplete.

## 8. Select diverse experimental candidates

After required structural gates, cluster sequences and retain family
representatives. Use Boltz, MINT, Rosetta, and MM/GBSA only as secondary
tie-breakers. Predeclare the experimental holo-affinity and apo non-binding
detection thresholds before measuring candidates.

## 9. Record the run

For every run, store:

- immutable inputs and a manifest;
- exact command lines and source revision/content hashes;
- cache and output locations;
- Slurm job IDs and final states;
- metric/filter tables with rejection reasons; and
- a dated `summary.text` entry.
