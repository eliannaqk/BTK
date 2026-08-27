# BTK dashboard website

`index.html` is the most recent checked-in best-binder dashboard, updated
2026-07-02. It contains the corrected round-023 panel at the top and the
legacy round-011 curated designs below. `FILTERING.html` explains which scores
are required and which evidence is still missing.

Serve this directory rather than opening `index.html` directly because the 3D
viewer fetches local structure bundles:

```bash
cd website
python -m http.server 8787 --bind 127.0.0.1
```

The two approximately 29 MB JSON files bundle kinase-domain and full-length
structures. They are generated assets but remain below GitHub's 100 MB
per-file limit. `full_length_dsasa/` supplies the structures and downloadable
tables used by `btk_hotspot_designations.html`.

The original dashboard was generated from the scripts and paths documented in
the source workspace's `reports/README.md`. This export is a static snapshot;
new result rows require rebuilding the HTML and structure bundles, then
updating this README and the repository `summary.text`.
