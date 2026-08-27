# GitHub automation

`workflows/ci.yml` validates the Python package and export on pushes/PRs.
`workflows/pages.yml` manually deploys the static `website/` directory after
an owner selects **GitHub Actions** under **Settings → Pages**. See
`docs/GITHUB_SETUP.md` for the one-time setup.
