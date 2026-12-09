# D1 · Workflow, tests and documentation

## Tests

```bash
pip install -e ".[dev]"
pip install -r requirements/lint.txt
ruff check .
mypy
pytest -q
python scripts/snapshots.py   # the public-API snapshot (--update after a deliberate change)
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

## Public-API snapshot

`tests/golden/api.json` lists every name in the package's `__all__` with its call
signature and its public methods' signatures, and `tests/test_api_snapshot.py`
compares the package with it. Adding a name or an optional parameter after the
existing ones passes; removing or changing one fails until it has been deprecated
for a release
([API stability](https://github.com/samhughes-fea/repository-guidelines/blob/main/standards/api-stability.md)).
A new public name goes into the snapshot in the pull request that adds it. After a
deliberate change, run `python scripts/snapshots.py --update`, label the pull request
`golden-change` and say why in `CHANGELOG.md`.

## Typing

mypy checks the whole package in the `lint` job, at the levels of the shared
[typing standard](https://github.com/samhughes-fea/repository-guidelines/blob/main/standards/typing.md),
set in `pyproject.toml`.

| Level | mypy settings | Modules |
|-------|---------------|---------|
| 3, strict | `disallow_untyped_defs`, `disallow_incomplete_defs`, `check_untyped_defs` | all of `bem` |
| 2, checked bodies | `check_untyped_defs`, `warn_unused_ignores` | none |
| 1, default | annotated functions only | none |

The package started at level 3, so there is no next step: a new module is written at
level 3 too.

## Boundaries

What bem owns is in [`SCOPE.md`](https://github.com/samhughes-fea/bem/blob/main/SCOPE.md). Its place among
the other tools is its `layer` in the guidelines'
[`repos.yml`](https://github.com/samhughes-fea/repository-guidelines/blob/main/repos.yml), under the shared
[architecture](https://github.com/samhughes-fea/repository-guidelines/blob/main/standards/architecture.md#across-the-suite) rules.

`tests/test_import_boundary.py` checks both: it fails if the package imports a tool it
may not, or if a module imports one in its own or a higher layer. Its docstring draws
the module layers; a new module gets a layer there in the pull request that adds it.
