# Releasing

The rules are the shared standard's
[releasing](https://github.com/samhughes-fea/repository-guidelines/blob/main/standards/releasing.md) and
[versioning](https://github.com/samhughes-fea/repository-guidelines/blob/main/standards/versioning.md): a release is a pull request
titled `chore(release): prepare X.Y.Z`, and the synced `release.yml` tags and
releases its squash commit when it merges. Never push or move a tag by hand.

This repository's specifics:

- `__version__` lives in `src/bem/__init__.py`; `pyproject.toml` reads it from
  there.
- The release PR moves the `## [Unreleased]` notes in `CHANGELOG.md` under
  `## [X.Y.Z] - YYYY-MM-DD`, and sets `version` and `date-released` in
  `CITATION.cff`.
- 0.2.0 was set in the package but never tagged; the first release PR prepares
  0.2.0 with everything to date.
- PyPI: not published.
