"""XFOIL driver: script building, subprocess running, output parsing and result caching.

The section is a unit-chord coordinate table (leading edge at the origin,
upper trailing edge to lower trailing edge) supplied by the caller; bem does
not build geometry. XFOIL is located through the ``XFOIL_PATH`` environment
variable, an explicit path, or ``PATH``. It is an optional external tool:
nothing else in bem needs it.
"""

from __future__ import annotations

import hashlib
import json
import os
import shutil
import subprocess
import tempfile
from dataclasses import dataclass
from pathlib import Path

import numpy as np

from bem.polars import Polar, PolarExtrapolator, ViternaExtrapolator

FloatArray = np.ndarray


class XfoilError(RuntimeError):
    """XFOIL could not be run or produced unusable output."""


@dataclass(frozen=True)
class XfoilPolar:
    """An XFOIL polar sweep: angle of attack in degrees with ``Cl``, ``Cd`` and ``Cm``."""
    alpha_deg: FloatArray
    cl: FloatArray
    cd: FloatArray
    cm: FloatArray


@dataclass(frozen=True)
class XfoilCp:
    """Surface pressure coefficient, ordered upper TE -> LE -> lower TE."""

    x: FloatArray
    y: FloatArray
    cp: FloatArray
    alpha_deg: float
    converged: bool = True

    def split(self) -> tuple[FloatArray, FloatArray, FloatArray, FloatArray]:
        """``(x_upper, cp_upper, x_lower, cp_lower)`` each sorted by increasing x."""
        le = int(np.argmin(self.x))
        xu, cu = self.x[: le + 1][::-1], self.cp[: le + 1][::-1]
        xl, cl = self.x[le:], self.cp[le:]
        return xu, cu, xl, cl


# ----------------------------------------------------------------------------- scripts
class XfoilScriptBuilder:
    """Keystroke scripts for XFOIL's interactive menus."""

    def __init__(self, n_panels: int = 200, iterations: int = 200) -> None:
        self.n_panels = n_panels
        self.iterations = iterations

    def _preamble(self, coord_file: str, re: float, ncrit: float) -> list[str]:
        return [
            "PLOP", "G", "",  # graphics off
            f"LOAD {coord_file}",
            "PPAR", f"N {self.n_panels}", "", "",
            "OPER", f"VISC {re:.6g}", f"ITER {self.iterations}",
            "VPAR", f"N {ncrit:g}", "",
        ]

    def polar(self, coord_file: str, re: float, ncrit: float, alpha_min: float,
              alpha_max: float, step: float, polar_file: str) -> str:
        """The keystroke script for an alpha sweep from 0 up to ``alpha_max``, then down to ``alpha_min``."""
        lines = self._preamble(coord_file, re, ncrit)
        lines += ["PACC", polar_file, "",
                  f"ASEQ 0 {alpha_max:g} {step:g}", "INIT",
                  f"ASEQ {-step:g} {alpha_min:g} {-step:g}",
                  "PACC", "", "QUIT"]
        return "\n".join(lines) + "\n"

    def cp(self, coord_file: str, re: float, ncrit: float, alpha: float, cp_file: str,
           point_file: str) -> str:
        """Approach ``alpha`` in 1-degree steps, then solve it with polar accumulation on.

        XFOIL does not echo its input, so the transcript cannot attribute a convergence
        failure to a particular point; PACC, however, records a point only if it converged,
        so ``point_file`` is the exact convergence signal for the target angle.
        """
        lines = self._preamble(coord_file, re, ncrit)
        approach = 1.0 if alpha >= 0 else -1.0
        if abs(alpha) > 2.0:
            lines.append(f"ASEQ 0 {alpha - approach:g} {approach:g}")
        lines += ["PACC", point_file, "", f"ALFA {alpha:g}", "PACC",
                  f"CPWR {cp_file}", "", "QUIT"]
        return "\n".join(lines) + "\n"


# ----------------------------------------------------------------------------- parsing
class XfoilOutputParser:
    """Parses XFOIL polar (PACC) and CPWR files."""

    def parse_polar(self, text: str) -> XfoilPolar:
        """The converged points of a polar (PACC) file, sorted by angle and without repeats."""
        rows = []
        started = False
        for line in text.splitlines():
            if line.strip().startswith("------"):
                started = True
                continue
            if not started or not line.strip():
                continue
            parts = line.split()
            try:
                rows.append([float(v) for v in parts[:5]])
            except ValueError:
                continue
        if not rows:
            raise XfoilError("XFOIL polar contains no converged points")
        a = np.asarray(rows)
        a = a[np.argsort(a[:, 0])]
        _, keep = np.unique(a[:, 0], return_index=True)
        a = a[keep]
        return XfoilPolar(a[:, 0], a[:, 1], a[:, 2], a[:, 4])

    def parse_cp(self, text: str, alpha: float) -> XfoilCp:
        """The Cp distribution of a CPWR file at ``alpha`` degrees."""
        rows = []
        for line in text.splitlines():
            s = line.strip()
            if not s or s.startswith("#") or s[0].isalpha():
                continue
            try:
                rows.append([float(v) for v in s.split()])
            except ValueError:
                continue
        if not rows:
            raise XfoilError("XFOIL Cp file is empty")
        a = np.asarray(rows)
        if a.shape[1] >= 3:
            return XfoilCp(a[:, 0], a[:, 1], a[:, 2], alpha)
        return XfoilCp(a[:, 0], np.zeros(a.shape[0]), a[:, 1], alpha)


# ----------------------------------------------------------------------------- running
class XfoilRunner:
    """Runs XFOIL on a keystroke script inside a working directory."""

    def __init__(self, executable: str | None = None, timeout: float = 60.0) -> None:
        self.executable = executable or os.environ.get("XFOIL_PATH") or shutil.which("xfoil")
        self.timeout = timeout

    @property
    def available(self) -> bool:
        """Whether the XFOIL executable exists."""
        return bool(self.executable) and Path(str(self.executable)).exists()

    def run(self, script: str, workdir: Path) -> str:
        """XFOIL's standard output for ``script``, run in ``workdir``; raises ``XfoilError`` when XFOIL is missing or times out."""
        if not self.available:
            raise XfoilError("XFOIL executable not found (set XFOIL_PATH)")
        try:
            proc = subprocess.run([str(self.executable)], input=script, text=True,
                                  capture_output=True, cwd=workdir, timeout=self.timeout,
                                  check=False)
        except subprocess.TimeoutExpired as exc:
            raise XfoilError(f"XFOIL timed out after {self.timeout} s") from exc
        return proc.stdout


class XfoilCache:
    """JSON cache keyed by a hash of (geometry, Re, Ncrit, request)."""

    def __init__(self, root: str | Path | None) -> None:
        self.root = Path(root) if root else None

    @staticmethod
    def key(coords: FloatArray, *args: object) -> str:
        """A short hash of the coordinates (to 7 decimals) and the request arguments."""
        h = hashlib.sha256(np.round(coords, 7).tobytes())
        h.update(json.dumps([str(a) for a in args]).encode())
        return h.hexdigest()[:20]

    def get(self, key: str) -> dict[str, list[float]] | None:
        """The cached entry for ``key``, or ``None`` when there is no cache or no entry."""
        if self.root is None:
            return None
        f = self.root / f"{key}.json"
        return json.loads(f.read_text()) if f.exists() else None

    def put(self, key: str, data: dict[str, object]) -> None:
        """Store ``data`` under ``key``; does nothing without a cache directory."""
        if self.root is None:
            return
        self.root.mkdir(parents=True, exist_ok=True)
        (self.root / f"{key}.json").write_text(json.dumps(data))


# ----------------------------------------------------------------------------- facade
class XfoilAnalysis:
    """Polar sweeps and Cp distributions with caching and non-convergence fallback."""

    def __init__(self, runner: XfoilRunner | None = None,
                 scripts: XfoilScriptBuilder | None = None,
                 parser: XfoilOutputParser | None = None,
                 cache: XfoilCache | None = None) -> None:
        self.runner = runner or XfoilRunner()
        self.scripts = scripts or XfoilScriptBuilder()
        self.parser = parser or XfoilOutputParser()
        self.cache = cache or XfoilCache(None)

    @staticmethod
    def _write_coords(path: Path, coords: FloatArray) -> None:
        lines = ["bem_section"] + [f"{x:.7f} {y:.7f}" for x, y in coords]
        path.write_text("\n".join(lines) + "\n")

    def polar(self, coords: FloatArray, re: float, ncrit: float, alpha_min: float,
              alpha_max: float, step: float) -> XfoilPolar:
        """An alpha sweep on ``coords`` at Reynolds number ``re`` and ``ncrit``, from the cache when it has one."""
        key = self.cache.key(coords, "polar", re, ncrit, alpha_min, alpha_max, step)
        hit = self.cache.get(key)
        if hit is not None:
            return XfoilPolar(*(np.asarray(hit[k]) for k in ("alpha", "cl", "cd", "cm")))
        with tempfile.TemporaryDirectory() as tmp:
            wd = Path(tmp)
            self._write_coords(wd / "foil.dat", coords)
            self.runner.run(self.scripts.polar("foil.dat", re, ncrit, alpha_min, alpha_max,
                                               step, "polar.txt"), wd)
            f = wd / "polar.txt"
            if not f.exists():
                raise XfoilError("XFOIL wrote no polar file")
            pol = self.parser.parse_polar(f.read_text())
        self.cache.put(key, {"alpha": pol.alpha_deg.tolist(), "cl": pol.cl.tolist(),
                             "cd": pol.cd.tolist(), "cm": pol.cm.tolist()})
        return pol

    def cp(self, coords: FloatArray, re: float, ncrit: float, alpha: float,
           max_retries: int = 4, step: float = 0.25) -> XfoilCp:
        """Cp at ``alpha``; if XFOIL does not converge, the nearest converged neighbouring
        angle is used and the result is flagged ``converged=False``."""
        for k in range(max_retries + 1):
            for sign in ((1,) if k == 0 else (-1, 1)):
                a = alpha + sign * k * step
                try:
                    out = self._cp_once(coords, re, ncrit, a)
                except XfoilError:
                    continue
                return XfoilCp(out.x, out.y, out.cp, a, converged=k == 0)
        raise XfoilError(f"XFOIL Cp did not converge near alpha={alpha:.2f}")

    def _converged_at(self, point_file: Path, alpha: float) -> bool:
        try:
            pol = self.parser.parse_polar(point_file.read_text())
        except XfoilError:
            return False  # empty accumulator: the target point did not converge
        return bool(np.any(np.abs(pol.alpha_deg - alpha) < 5e-4))

    def _cp_once(self, coords: FloatArray, re: float, ncrit: float, alpha: float) -> XfoilCp:
        key = self.cache.key(coords, "cp", re, ncrit, round(alpha, 4))
        hit = self.cache.get(key)
        if hit is not None:
            return XfoilCp(np.asarray(hit["x"]), np.asarray(hit["y"]), np.asarray(hit["cp"]),
                           alpha)
        with tempfile.TemporaryDirectory() as tmp:
            wd = Path(tmp)
            self._write_coords(wd / "foil.dat", coords)
            self.runner.run(self.scripts.cp("foil.dat", re, ncrit, alpha, "cp.txt", "pt.txt"),
                            wd)
            f, pt = wd / "cp.txt", wd / "pt.txt"
            if not f.exists() or not pt.exists() or not self._converged_at(pt, alpha):
                raise XfoilError(f"XFOIL did not converge at alpha={alpha:.3f}")
            out = self.parser.parse_cp(f.read_text(), alpha)
        self.cache.put(key, {"x": out.x.tolist(), "y": out.y.tolist(), "cp": out.cp.tolist()})
        return out


def xfoil_polar(analysis: XfoilAnalysis, coords: FloatArray, reynolds: float, ncrit: float,
                alpha_min_deg: float, alpha_max_deg: float, step_deg: float,
                extrapolator: PolarExtrapolator | None = None) -> Polar:
    """An XFOIL alpha sweep of ``coords``, extended to ±180° (Viterna by default)."""
    swept = analysis.polar(coords, reynolds, ncrit, alpha_min_deg, alpha_max_deg, step_deg)
    return (extrapolator or ViternaExtrapolator()).extend(
        Polar(np.radians(swept.alpha_deg), swept.cl, swept.cd, swept.cm))
