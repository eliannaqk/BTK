# Workflow notes

- CI uses a clean Python 3.11 environment and installs only declared package
  dependencies.
- Pages is manual-only and uploads only `website/`, not the data, legacy code,
  or cluster paths. An owner must first select **GitHub Actions** under
  **Settings → Pages**; see `docs/GITHUB_SETUP.md`.
- Neither workflow has cluster credentials or access to AF3 resources.
