# D1 · Workflow, tests and documentation

## Tests

```bash
pip install -e ".[dev]"
pip install -r requirements/lint.txt
ruff check .
mypy
pytest -q
```

`.github/workflows/tests.yml` calls the suite's shared test workflow
([ci](https://github.com/samhughes-fea/repository-guidelines/blob/main/standards/ci.md)): lint, the type check, the
tests on Python 3.11 to 3.13 and a clean wheel install. Its values are bem's entry
in the guidelines' `repos.yml`. The XFOIL test skips unless `XFOIL_PATH` is set.

## Documentation

The site is built with Sphinx from the Markdown under `docs/` and the docstrings:

```bash
pip install -e ".[docs]"
sphinx-build -W --keep-going -b html docs docs/_build/html
```

`.github/workflows/docs.yml` builds it on every pull request with warnings as errors,
runs the docstring examples and the docstring coverage check, checks the links
weekly, and publishes it to GitHub Pages from `main` (Settings > Pages > Source must be
"GitHub Actions"). The U pages that describe behaviour include their text from
`README.md`, so the README stays the single source until those sections move into the
manual; renaming a README heading that a page includes fails the build.

## Boundaries

What bem owns is in [`SCOPE.md`](https://github.com/samhughes-fea/bem/blob/main/SCOPE.md). Its place among
the other tools is its `layer` in the guidelines'
[`repos.yml`](https://github.com/samhughes-fea/repository-guidelines/blob/main/repos.yml), under the shared
[architecture](https://github.com/samhughes-fea/repository-guidelines/blob/main/standards/architecture.md#across-the-suite) rules.
