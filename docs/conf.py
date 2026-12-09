"""Sphinx project for the bem manual and API reference.

Build: ``pip install -e ".[docs]"`` then
``sphinx-build -W --keep-going -b html docs docs/_build/html``.

The manual follows the shared documentation standard
(https://github.com/samhughes-fea/repository-guidelines/blob/main/standards/documentation.md):
U use, R reference theory, V validation and D development.
``docs/api/`` documents the package's ``__all__`` with
autodoc, so the reference is the docstrings. ``docs.yml`` publishes the site to
GitHub Pages from ``main``.
"""

from __future__ import annotations

import ast
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))

_init = ast.parse((ROOT / "src" / "bem" / "__init__.py").read_text())
_versions = [
    n.value.value
    for n in _init.body
    if isinstance(n, ast.Assign) and any(getattr(t, "id", "") == "__version__" for t in n.targets)
]
if _versions:
    release = _versions[0]
else:
    import tomllib

    release = tomllib.loads((ROOT / "pyproject.toml").read_text())["project"]["version"]
version = release

project = "bem"
copyright = "Sam Hughes"
author = "Sam Hughes"

extensions = [
    "myst_parser",
    "sphinx.ext.autodoc",
    "sphinx.ext.napoleon",
    "sphinx.ext.viewcode",
    "sphinx_copybutton",
    "sphinxcontrib.mermaid",
    "sphinxcontrib.bibtex",
]

source_suffix = {".md": "markdown"}
root_doc = "index"
exclude_patterns = ["_build", "Thumbs.db", ".DS_Store", "README.md"]

autodoc_default_options = {"members": True, "member-order": "bysource", "show-inheritance": True}
autodoc_typehints = "signature"
autodoc_preserve_defaults = True
add_module_names = False
napoleon_numpy_docstring = True

myst_enable_extensions = ["amsmath", "colon_fence", "deflist", "dollarmath"]
myst_heading_anchors = 3
myst_fence_as_directive = ["mermaid"]
suppress_warnings = ["myst.xref_missing"]

# One bibliography for the four manuals, printed in R0; author-year citations,
# written {cite:t}`key` (textual) or {cite:p}`key` (parenthetical).
bibtex_bibfiles = ["references.bib"]
bibtex_default_style = "plain"
bibtex_reference_style = "author_year"

html_theme = "furo"
html_title = f"bem {release}"
html_copy_source = False
html_show_sourcelink = False
html_theme_options = {
    "source_repository": "https://github.com/samhughes-fea/bem/",
    "source_branch": "main",
    "source_directory": "docs/",
    # The colours of the implicit-geometry-kernel site, so the suite reads as one family.
    "light_css_variables": {"color-brand-primary": "#041E42", "color-brand-content": "#007288"},
    "dark_css_variables": {"color-brand-primary": "#9DC3E6", "color-brand-content": "#5CC2D6"},
}
copybutton_prompt_text = r">>> |\$ "
copybutton_prompt_is_regexp = True

linkcheck_anchors_ignore_for_url = [r"https://github\.com/"]
linkcheck_retries = 2
linkcheck_timeout = 30
