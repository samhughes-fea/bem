"""bem's import boundaries, inside the package and across the suite.

bem is in layer 1 of the suite (its `layer` in the guidelines' repos.yml): it
imports no other tool and depends on NumPy alone. It reports forces in the
geometry kernel's blade frame by convention, not by importing it.

Inside the package, modules form down-only layers; a module imports only modules
in a lower layer:

    4  rotor
    3  load
    2  pressure
    1  ning, xfoil
    0  finite_plate, losses, polars, stage_log, water

Imports under ``if TYPE_CHECKING:`` are for annotations only and are not counted.
Every other import is checked, including ones inside functions.
"""

import ast
import sys
from pathlib import Path

SRC = Path(__file__).resolve().parents[1] / "src"
PACKAGE = "bem"
ROOT = SRC / PACKAGE
# Every tool in the suite, by import name. bem is in the bottom layer, so it imports none of them.
SUITE = {"implicit_geometry_kernel", "laminate_constitutive_model", "plybook", "shell_fem",
         "anisotropic_section_model", "onedfem", "rotor_dynamics"}
THIRD_PARTY = {"numpy"}
LAYERS = {
    "finite_plate": 0,
    "losses": 0, "polars": 0, "stage_log": 0, "water": 0,
    "ning": 1, "xfoil": 1,
    "pressure": 2,
    "load": 3,
    "rotor": 4,
}


def _type_checking_lines(tree):
    """Line numbers inside ``if TYPE_CHECKING:`` blocks."""
    lines = set()
    for node in ast.walk(tree):
        if isinstance(node, ast.If) and getattr(node.test, "id", getattr(node.test, "attr", None)) == "TYPE_CHECKING":
            for child in node.body:
                lines.update(range(child.lineno, (child.end_lineno or child.lineno) + 1))
    return lines


def _imports(path):
    tree = ast.parse(path.read_text(encoding="utf-8"), filename=str(path))
    skip = _type_checking_lines(tree)
    for node in ast.walk(tree):
        if getattr(node, "lineno", None) in skip:
            continue
        if isinstance(node, ast.Import):
            for alias in node.names:
                yield alias.name, node.lineno
        elif isinstance(node, ast.ImportFrom) and node.module and not node.level:
            yield node.module, node.lineno
        elif isinstance(node, ast.ImportFrom) and node.level:
            yield f"{PACKAGE}.{node.module or ''}".rstrip("."), node.lineno


def _modules():
    return sorted(p for p in ROOT.glob("*.py") if p.stem != "__init__")


def test_imports_no_other_tool():
    found = [f"{p.relative_to(SRC)}:{line} imports {target}"
             for p in sorted(ROOT.rglob("*.py")) for target, line in _imports(p)
             if target.split(".")[0] in SUITE]
    assert found == []


def test_imports_only_numpy_and_the_standard_library():
    allowed = THIRD_PARTY | set(sys.stdlib_module_names) | {PACKAGE}
    found = [f"{p.relative_to(SRC)}:{line} imports {target}"
             for p in sorted(ROOT.rglob("*.py")) for target, line in _imports(p)
             if target.split(".")[0] not in allowed]
    assert found == []


def test_every_module_has_a_layer():
    """A new module is given a layer here, and in the diagram above, in the pull request that adds it."""
    assert {p.stem for p in _modules()} == set(LAYERS)


def test_modules_import_down_only():
    found = []
    for path in _modules():
        own = LAYERS[path.stem]
        for target, line in _imports(path):
            parts = target.split(".")
            if parts[0] != PACKAGE or len(parts) < 2 or parts[1] == path.stem:
                continue
            if LAYERS.get(parts[1], own + 1) >= own:
                found.append(f"{path.relative_to(SRC)}:{line} imports {target} (layer {own} -> {LAYERS.get(parts[1])})")
    assert found == []
