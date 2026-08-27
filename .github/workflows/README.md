# Workflow notes

- CI uses a clean Python 3.11 environment and installs only declared package
  dependencies.
- Pages uploads only `website/`, not the data, legacy code, or cluster paths.
- Neither workflow has cluster credentials or access to AF3 resources.
