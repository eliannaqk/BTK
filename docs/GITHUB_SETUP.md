# GitHub setup

Nothing has been pushed. Review data-sharing permissions and choose a license
before making the repository public.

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

## Initialize and push after review

```bash
cd /home/eqk3/btk_tki_conditional_nanobodies
git init -b main
git add .
git status --short
git commit -m "Initial BTK TKI-conditional nanobody handoff"
git remote add origin git@github.com:eliannaqk/BTK.git
git push -u origin main
```

Do not commit credentials. If a private remote already exists, verify it with
`git remote -v` before pushing.

## GitHub Pages

`.github/workflows/pages.yml` publishes the `website/` directory when changes
reach `main`. In the GitHub repository settings, set Pages source to GitHub
Actions. The deployed root is the best-binder dashboard; the filtering
explanation is at `/FILTERING.html`.

If Pages is not wanted, delete the Pages workflow before the first push. The
website can always be viewed locally with `python -m http.server`.
