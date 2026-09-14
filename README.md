# BTK TKI-conditional nanobody project

This repository is the portable handoff for designing nanobodies that bind the
BTK kinase domain only when a small-molecule tyrosine-kinase inhibitor (TKI) is
bound. The current reference ligand is acalabrutinib (`XQQ`). The negative
design requirement is equally important: a candidate must not retain a BTK
interface in the apo condition.

Start here:

1. Open the [current binder dashboard](website/index.html). When viewing a
   local checkout, serve it with `python -m http.server` as shown below.
2. Read [project status](docs/PROJECT_STATUS.md) before interpreting any
   candidate as ligand selective.
3. Read the explicit [filtering contract](docs/FILTERING.md).
4. Follow the [reproducible workflow](docs/WORKFLOW.md) to extend the work.

## Current outcome

- The latest dashboard snapshot (2026-07-02) contains 51 curated designs: 42
  legacy round-011 designs and 9 corrected round-023 designs.
- Two round-023 N-lobe candidates are the current computational send-forward
  leads. They have kinase-domain holo/apo separation and full-length holo
  support, but **full-length apo validation and experimental binding data are
  still required**.
- The more recent ESMFold2 E3-B pilot produced two kinase-domain holo binders,
  but both retained high apo AF3 chain-pair iPTM. That pilot therefore had
  zero ligand-selective survivors under its declared criterion.
- A three-context delta-SASA analysis identified a compact C-lobe state-gating
  pair at exact 8FD9 construct positions `T149/Y157` (PDB residues
  `A543/A551`; canonical full-length identities `S543/Y551`). The surrounding
  nine-residue holo surface is the current C-lobe expansion hypothesis.
- No computational score in this repository proves binding or non-binding.
  Final claims require matched holo/apo experiments on kinase-domain and
  full-length BTK.

## View the website

The structure viewers use relative `fetch()` calls and must be served over
HTTP:

```bash
cd website
python -m http.server 8787 --bind 127.0.0.1
```

Open <http://127.0.0.1:8787/>. The first panel shows the corrected round-023
best candidates and the full table exposes kinase-domain holo/apo iPTM,
full-length holo scores, interface confidence, contact consistency, Boltz,
MINT, Rosetta, MM/GBSA terms, sequences, and available structures. The page's
filtering overview is supplemented by `website/FILTERING.html` and
`docs/FILTERING.md`.

## Recreate the captured ESMFold2 environment

The root `requirements.txt` is a full, pinned snapshot of
`/home/eqk3/ESMFold2/.venv`, captured with Python 3.12.11. It is intended for
Linux/CUDA 12 systems and is separate from the small dependency set needed by
the portable BTK utilities. Two commit-pinned dependencies are private GitHub
repositories, so installation requires SSH access to the `eliannaqk` account.
Model weights, AlphaFold databases, feature caches, and other large runtime
data are not included.

```bash
git clone git@github.com:eliannaqk/BTK.git
cd BTK
python3.12 -m venv .venv
source .venv/bin/activate
python -m pip install --upgrade pip==26.1.2
python -m pip install -r requirements.txt
```

For only the portable BTK analysis tools and tests, use
`python -m pip install -e '.[dev]'` instead.

## Recompute delta-SASA

The maintained implementation removes ligand, water, and all other
non-protein atoms before calculating SASA in each conformation. Thus positive
`delta_sasa = SASA(holo protein conformation) - SASA(apo protein
conformation)` measures conformational exposure rather than direct burial by
the ligand.

```bash
python -m pip install -e '.[dev]'
python scripts/compute_dsasa.py \
  --holo data/8fd9_btk_acalabrutinib_holo.cif \
  --apo data/1k2p_btk_apo.cif \
  --holo-chain A --apo-chain A \
  --output results/crystal_kd_dsasa_recomputed.csv \
  --summary results/crystal_kd_dsasa_recomputed.json

python scripts/rank_hotspots.py \
  --input results/crystal_kd_dsasa_recomputed.csv \
  --holo-structure data/8fd9_btk_acalabrutinib_holo.cif \
  --prior-hotspots data/previously_used_hotspots.csv \
  --output results/crystal_kd_ranked_hotspots.csv \
  --summary results/crystal_kd_ranked_hotspots.json
```

The checked-in reference tables remain under `data/`; generated files belong
under the ignored `results/` directory.

## Repository map

| Path | Purpose |
|---|---|
| `website/` | Most recent dashboard snapshot and bundled structures; GitHub Pages entry point |
| `docs/` | Project state, filtering, workflow, limitations, next work, and provenance |
| `data/` | Compact sequences, PDB/AF3 structures, dSASA results, hotspot inventory, and candidates |
| `src/` | Reusable, path-independent delta-SASA and hotspot code |
| `scripts/` | Command-line entry points and repository verifier |
| `workflow/` | Portable AF3 input staging and two-stage Slurm templates |
| `legacy/` | Exact prior scripts/configs retained for audit; not the portable API |
| `tests/` | CPU-only deterministic tests |

## GitHub and storage

The repository is about 63 MB because the interactive dashboard includes two
approximately 29 MB CIF bundles. The largest individual files are below
GitHub's 100 MB file limit, so Git LFS is not required for this snapshot.
Model weights, AF3 databases, MSAs, feature caches, raw trajectories, and
scratch outputs are intentionally excluded.

No license has been selected. Add an appropriate license before making the
repository available for reuse. The handoff is pushed to
<https://github.com/eliannaqk/BTK>; see [GitHub setup](docs/GITHUB_SETUP.md)
for the one-time Pages setting required to publish the dashboard.
