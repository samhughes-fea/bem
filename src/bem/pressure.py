"""Chordwise pressure coefficient at the solved angle of attack.

A :class:`CpProvider` gives ``Cp(x/c)`` on each face of a station's section
at the angle of attack and Reynolds number the BEM solve found. The curves
are returned on the load case with no mesh: mapping them onto a surface is
the caller's job.

``cn`` is the section's chord-normal force coefficient
``Cl cos α + Cd sin α``, the part of the section force a surface-normal
pressure integrates to. It differs in sign from ``Cl`` where drag dominates,
for example a cylindrical root with ``Cl = 0``.
"""

from __future__ import annotations

from abc import ABC, abstractmethod
from collections.abc import Mapping
from dataclasses import dataclass

import numpy as np

from bem.xfoil import XfoilAnalysis


@dataclass(frozen=True)
class CpCurve:
    """Cp on each face versus x/c, each sorted by increasing x/c.

    ``alpha_deg`` is the angle the curve was computed at. ``converged`` is
    False when XFOIL did not converge at the asked angle and a neighbouring
    angle was used.
    """

    x_upper: np.ndarray
    cp_upper: np.ndarray
    x_lower: np.ndarray
    cp_lower: np.ndarray
    alpha_deg: float
    converged: bool = True

    def at(self, xc: np.ndarray, upper: np.ndarray) -> np.ndarray:
        """Cp at chord positions ``xc`` on the upper (True) or lower face."""
        cu = np.interp(xc, self.x_upper, self.cp_upper)
        cl = np.interp(xc, self.x_lower, self.cp_lower)
        return np.where(upper, cu, cl)

    @property
    def cp_min(self) -> float:
        """The lowest Cp on either face."""
        return float(min(self.cp_upper.min(), self.cp_lower.min()))


class CpProvider(ABC):
    """Chordwise Cp of the section labelled ``aerofoil`` at ``alpha_deg``."""

    @abstractmethod
    def curve(self, aerofoil: str, alpha_deg: float, reynolds: float, cn: float) -> CpCurve:
        """The chordwise Cp at ``alpha_deg``, Reynolds number ``reynolds`` and normal force ``cn``."""


class XfoilCpProvider(CpProvider):
    """XFOIL's viscous Cp on the caller's section coordinates.

    ``sections`` maps each aerofoil label to its unit-chord coordinates
    (leading edge at the origin, upper trailing edge to lower trailing edge).
    """

    def __init__(self, sections: Mapping[str, np.ndarray], ncrit: float,
                 analysis: XfoilAnalysis | None = None) -> None:
        self.sections = dict(sections)
        self.ncrit = ncrit
        self.analysis = analysis or XfoilAnalysis()

    def curve(self, aerofoil: str, alpha_deg: float, reynolds: float, cn: float) -> CpCurve:
        """XFOIL's Cp on the coordinates of ``aerofoil``; raises ``ValueError`` for an unknown label."""
        try:
            coords = self.sections[aerofoil]
        except KeyError as exc:
            raise ValueError(f"no section coordinates for aerofoil {aerofoil!r}") from exc
        out = self.analysis.cp(coords, reynolds, self.ncrit, alpha_deg)
        xu, cu, xl, cll = out.split()
        return CpCurve(xu, cu, xl, cll, out.alpha_deg, out.converged)


class ThinAerofoilCpProvider(CpProvider):
    """Thin-aerofoil loading ``ΔCp = Cp_lower − Cp_upper = (2 cn / π) √((1 − x) / x)``.

    It integrates to ``cn`` to within 2.8 %: the leading-edge singularity is
    cut at ``x = 0.002``. The two faces share it equally except that the
    pressure face never exceeds stagnation (``Cp ≤ 1``); the rest goes to the
    suction face. Used when XFOIL is not available and in tests.
    """

    def curve(self, aerofoil: str, alpha_deg: float, reynolds: float, cn: float) -> CpCurve:
        """The thin-aerofoil Cp shape scaled to ``cn``, on 201 cosine-spaced points."""
        x = 0.5 * (1 - np.cos(np.linspace(0.0, np.pi, 201)))
        xs = np.maximum(x, 2e-3)
        dcp = 2.0 * cn / np.pi * np.sqrt((1.0 - xs) / xs)
        face = np.minimum(0.5 * np.abs(dcp), 1.0)  # the pressure face, at most stagnation
        if cn >= 0.0:
            lower, upper = face, face - dcp
        else:
            upper, lower = face, face + dcp
        return CpCurve(x, upper, x, lower, alpha_deg)


class StallAwareCpProvider(CpProvider):
    """``attached`` within ±``stall_deg`` of zero incidence, a separated shape beyond.

    The angle is wrapped to (−180°, 180°], so reversed flow counts as
    separated. The separated shape is uniform Cp on each face in the
    proportion ``windward : leeward`` (base pressure), scaled to integrate to
    ``cn``; the windward face is the one that gives ``cn`` its sign (the lower
    face for ``cn > 0``). Parked, reversed-flow and post-stall sections have a
    near-zero lift coefficient, which an attached shape cannot represent.
    """

    def __init__(self, attached: CpProvider, stall_deg: float = 12.0, windward: float = 1.0,
                 leeward: float = -0.6) -> None:
        self.attached = attached
        self.stall_deg = stall_deg
        self.windward = windward
        self.leeward = leeward

    def curve(self, aerofoil: str, alpha_deg: float, reynolds: float, cn: float) -> CpCurve:
        """The attached provider's curve within stall, else the separated shape scaled to ``cn``."""
        wrapped = (alpha_deg + 180.0) % 360.0 - 180.0
        if abs(wrapped) <= self.stall_deg:
            return self.attached.curve(aerofoil, alpha_deg, reynolds, cn)
        x = np.array([0.0, 1.0])
        m = abs(cn) / (self.windward - self.leeward)
        # normal force = integral of (Cp_lower - Cp_upper) = cn
        hi, lo = ((m * self.leeward, m * self.windward) if cn >= 0.0
                  else (m * self.windward, m * self.leeward))
        return CpCurve(x, np.full(2, hi), x, np.full(2, lo), alpha_deg)
