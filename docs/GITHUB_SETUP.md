# GitHub setup

The handoff is pushed to the public repository
<https://github.com/eliannaqk/BTK> on branch `main`. Review the current public
data-sharing status and choose a license before inviting reuse outside the
collaboration.

## Validate the local export

```bash
cd /home/eqk3/btk_tki_conditional_nanobodies
python -m pip install -e '.[dev]'
pytest
python scripts/verify_repository.py
```

The dashboard is approximately 60 MB because its structure bundles are
committed. Confirm the largest file remains below 100 MB:

```bash
find . -type f -printf '%s\t%p\n' | sort -nr | head
```

## Clone and update

```bash
git clone git@github.com:eliannaqk/BTK.git
cd BTK
python scripts/verify_repository.py
```

Before pushing updates, refresh `summary.text`, the README in every changed
folder, and `MANIFEST.sha256`; then run the verifier and tests. Do not commit
credentials or cluster caches.

## GitHub Pages

GitHub requires an owner or maintainer to perform the one-time Pages setup:

1. Open **Settings → Pages** in `eliannaqk/BTK`.
2. Under **Build and deployment**, set **Source** to **GitHub Actions**.
3. Open **Actions → Deploy dashboard to GitHub Pages → Run workflow**.

`.github/workflows/pages.yml` is manual-only until that setup is complete; the
repository workflow token cannot create the Pages site. A successful run will
publish `website/` at <https://eliannaqk.github.io/BTK/>. The deployed root is
the best-binder dashboard, and its filtering explanation is at
`/BTK/FILTERING.html`.

If Pages is not wanted, the manual workflow can remain unused or be deleted.
The website can always be viewed locally with `python -m http.server`.
