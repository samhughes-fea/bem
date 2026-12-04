# D1 · Workflow, tests and documentation

## Tests

```bash
pip install -e ".[dev]"
pytest -q
```

`.github/workflows/pytest.yml` runs the suite on Python 3.11 and 3.12 for every pull
request and every push to `main`.

## Documentation

The site is built with Sphinx from the Markdown under `docs/` and the docstrings:

```bash
pip install -e ".[docs]"
sphinx-build -W --keep-going -b html docs docs/_build/html
```

`.github/workflows/docs.yml` builds it on every pull request with warnings as errors
and publishes it to GitHub Pages from `main` (Settings > Pages > Source must be
"GitHub Actions"). The U pages that describe behaviour include their text from
`README.md`, so the README stays the single source until those sections move into the
manual; renaming a README heading that a page includes fails the build.

## Boundaries

What bem owns, and what belongs to the other tools, is recorded in tidalshell's
[`repos.toml`](https://github.com/samhughes-fea/tidalshell/blob/wind/repos.toml) and
[boundaries](https://github.com/samhughes-fea/tidalshell/blob/wind/docs/boundaries.md).
