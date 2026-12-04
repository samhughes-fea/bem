"""Section polars: tables, Viterna extrapolation and spanwise interpolation.

A :class:`Polar` is lift, drag and pitching moment against angle of attack
(radians, strictly increasing). :class:`ViternaExtrapolator` extends a
measured or computed polar to ±180°. :class:`StationPolars` holds polars at
radial stations and interpolates the coefficients linearly in radius; its
:meth:`~StationPolars.section_polar` is the ``(aerofoil, alpha)`` callable
:func:`bem.aerodynamic_load_case` takes.
"""

from __future__ import annotations

from abc import ABC, abstractmethod
from collections.abc import Mapping, Sequence
from dataclasses import dataclass
from typing import TYPE_CHECKING

import numpy as np

if TYPE_CHECKING:
    from bem.load import SectionPolar

#: Drag coefficient of the circular root section (subcritical cylinder).
CYLINDER_CD = 0.5


@dataclass(frozen=True)
class Polar:
    """Lift, drag and pitching moment against angle of attack.

    ``alpha`` is in radians and strictly increasing. ``cm`` is positive
    nose-up. A missing ``cm`` is stored as zeros: a polar without a moment
    coefficient, not a measured zero.
    """

    alpha: np.ndarray
    cl: np.ndarray
    cd: np.ndarray
    cm: np.ndarray | None = None

    def __post_init__(self) -> None:
        alpha = np.asarray(self.alpha, dtype=np.float64)
        cl = np.asarray(self.cl, dtype=np.float64)
        cd = np.asarray(self.cd, dtype=np.float64)
        cm = (np.zeros(alpha.shape, dtype=np.float64) if self.cm is None
              else np.asarray(self.cm, dtype=np.float64))
        if alpha.ndim != 1 or alpha.size < 2:
            raise ValueError("a polar needs at least two angles of attack")
        if not (cl.shape == cd.shape == cm.shape == alpha.shape):
            raise ValueError("alpha, cl, cd and cm must have the same length")
        if np.any(np.diff(alpha) <= 0.0):
            raise ValueError("alpha must be strictly increasing")
        object.__setattr__(self, "alpha", alpha)
        object.__setattr__(self, "cl", cl)
        object.__setattr__(self, "cd", cd)
        object.__setattr__(self, "cm", cm)

    def at(self, alpha: np.ndarray | float) -> tuple[np.ndarray, np.ndarray]:
        """``(cl, cd)`` interpolated linearly, constant beyond the table."""
        a = np.asarray(alpha, dtype=np.float64)
        return np.interp(a, self.alpha, self.cl), np.interp(a, self.alpha, self.cd)

    def cm_at(self, alpha: np.ndarray | float) -> np.ndarray:
        """``Cm`` interpolated linearly, constant beyond the table."""
        a = np.asarray(alpha, dtype=np.float64)
        return np.interp(a, self.alpha, np.asarray(self.cm))

    @staticmethod
    def cylinder(cd: float = CYLINDER_CD) -> Polar:
        """A circular section: no lift, constant drag, no moment."""
        a = np.radians(np.array([-180.0, 180.0]))
        return Polar(a, np.zeros(2), np.full(2, cd), np.zeros(2))

    def blended(self, other: Polar, weight: float) -> Polar:
        """``weight * self + (1 - weight) * other`` on the union of both alpha grids.

        Both tables are linear between their points, so the blend is exact
        on the union grid.
        """
        a = np.union1d(self.alpha, other.alpha)
        c1, d1 = self.at(a)
        c2, d2 = other.at(a)
        return Polar(a, weight * c1 + (1 - weight) * c2, weight * d1 + (1 - weight) * d2,
                     weight * self.cm_at(a) + (1 - weight) * other.cm_at(a))


class PolarExtrapolator(ABC):
    """Extends a measured or computed polar to the full ±180° range."""

    @abstractmethod
    def extend(self, polar: Polar) -> Polar:
        """The polar extended to the full ±180° range of angle of attack."""


class ViternaExtrapolator(PolarExtrapolator):
    """Viterna–Corrigan post-stall model, flat-plate behaviour beyond ±90°.

    ``cd_max = 1.11 + 0.018 AR``. Between stall and 90° (on both sides of
    zero lift) the Viterna–Corrigan branch, from 90° to 180° a flat plate
    with ``Cl = 0.7 cd_max sin α cos α`` and ``Cd = cd_max sin² α + 0.02``,
    mirrored for negative angles. ``Cm`` beyond the measured range is zero:
    the model has none.
    """

    def __init__(self, aspect_ratio: float = 10.0, n_points: int = 36) -> None:
        self.cd_max = 1.11 + 0.018 * aspect_ratio
        self.n_points = n_points

    def _branch(self, a: np.ndarray, a_s: float, cl_s: float, cd_s: float
                ) -> tuple[np.ndarray, np.ndarray]:
        b1 = self.cd_max
        a1 = b1 / 2.0
        b2 = (cd_s - self.cd_max * np.sin(a_s) ** 2) / np.cos(a_s)
        a2 = (cl_s - self.cd_max * np.sin(a_s) * np.cos(a_s)) * np.sin(a_s) / np.cos(a_s) ** 2
        cl = a1 * np.sin(2 * a) + a2 * np.cos(a) ** 2 / np.sin(a)
        cd = b1 * np.sin(a) ** 2 + b2 * np.cos(a)
        return cl, cd

    def extend(self, polar: Polar) -> Polar:
        """The polar extended to ±180° by Viterna–Corrigan, then a flat plate."""
        a, cl, cd = polar.alpha, polar.cl, polar.cd
        cm = np.asarray(polar.cm, dtype=np.float64)
        k_hi = int(np.argmax(cl))
        k_lo = int(np.argmin(cl))
        a_hi, a_lo = a[k_hi], a[k_lo]
        n = self.n_points
        up = np.linspace(a_hi, np.pi / 2, n)[1:]
        cl_up, cd_up = self._branch(up, a_hi, cl[k_hi], cd[k_hi])
        dn = np.linspace(-a_lo, np.pi / 2, n)[1:] if a_lo < 0 else np.zeros(0)
        cl_dn, cd_dn = (self._branch(dn, -a_lo, -cl[k_lo], cd[k_lo]) if dn.size
                        else (np.zeros(0), np.zeros(0)))
        back = np.linspace(np.pi / 2, np.pi, n)[1:]
        cl_b = 0.7 * self.cd_max * np.sin(back) * np.cos(back)
        cd_b = self.cd_max * np.sin(back) ** 2 + 0.02
        alpha = np.concatenate([-back[::-1], -dn[::-1], a[k_lo:k_hi + 1], up, back])
        cl_all = np.concatenate([-cl_b[::-1], -cl_dn[::-1], cl[k_lo:k_hi + 1], cl_up, cl_b])
        cd_all = np.concatenate([cd_b[::-1], cd_dn[::-1], cd[k_lo:k_hi + 1], cd_up, cd_b])
        cm_all = np.concatenate([np.zeros_like(back), np.zeros_like(dn), cm[k_lo:k_hi + 1],
                                 np.zeros_like(up), np.zeros_like(back)])
        order = np.argsort(alpha)
        alpha, cl_all, cd_all, cm_all = (
            alpha[order], cl_all[order], cd_all[order], cm_all[order])
        keep = np.concatenate([[True], np.diff(alpha) > 1e-9])
        return Polar(alpha[keep], cl_all[keep], cd_all[keep], cm_all[keep])


def thin_aerofoil_polar(cl_alpha: float = 2 * np.pi, alpha0_deg: float = -2.0,
                        stall_deg: float = 12.0, cd0: float = 0.01, k: float = 0.01,
                        extrapolator: PolarExtrapolator | None = None) -> Polar:
    """Thin-aerofoil lift ``cl_alpha (α − α0)`` with parabolic drag ``cd0 + k Cl²``.

    Attached within ±``stall_deg`` of zero lift, Viterna post-stall beyond:
    an analytic stand-in for a computed polar when off-design and parked
    cases need stall.
    """
    a0 = np.radians(alpha0_deg)
    a_s = np.radians(stall_deg)
    a = np.linspace(a0 - a_s, a0 + a_s, 41)
    cl = cl_alpha * (a - a0)
    return (extrapolator or ViternaExtrapolator()).extend(Polar(a, cl, cd0 + k * cl**2))


class StationPolars:
    """Polars at radii, with the coefficients interpolated linearly in radius.

    Beyond the end radii the end polar is used. One polar is used at every
    radius.
    """

    def __init__(self, radii: Sequence[float], polars: Sequence[Polar]) -> None:
        if len(radii) != len(polars) or not polars:
            raise ValueError("need one polar per radius")
        order = np.argsort(np.asarray(radii, dtype=np.float64), kind="stable")
        self.radii = np.asarray(radii, dtype=np.float64)[order]
        self.polars = [polars[int(i)] for i in order]

    def coefficients(self, alpha: np.ndarray | float, r: np.ndarray | float
                     ) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
        """``(cl, cd, cm)`` at angles of attack ``alpha`` [rad] and radii ``r`` [m]."""
        a = np.atleast_1d(np.asarray(alpha, dtype=np.float64))
        radius = np.broadcast_to(np.asarray(r, dtype=np.float64), a.shape)
        if self.radii.size == 1:
            cl, cd = self.polars[0].at(a)
            return cl, cd, self.polars[0].cm_at(a)
        cl = np.empty(a.shape)
        cd = np.empty(a.shape)
        cm = np.empty(a.shape)
        j = np.clip(np.searchsorted(self.radii, radius) - 1, 0, self.radii.size - 2)
        w = np.clip((radius - self.radii[j]) / (self.radii[j + 1] - self.radii[j]), 0.0, 1.0)
        for k in np.unique(j):
            sel = j == k
            c0, d0 = self.polars[k].at(a[sel])
            c1, d1 = self.polars[k + 1].at(a[sel])
            m0 = self.polars[k].cm_at(a[sel])
            m1 = self.polars[k + 1].cm_at(a[sel])
            cl[sel] = (1 - w[sel]) * c0 + w[sel] * c1
            cd[sel] = (1 - w[sel]) * d0 + w[sel] * d1
            cm[sel] = (1 - w[sel]) * m0 + w[sel] * m1
        return cl, cd, cm

    def section_polar(self, radius_of: Mapping[str, float]) -> SectionPolar:
        """The ``(aerofoil, alpha) -> (Cl, Cd, Cm)`` callable for the solver.

        ``radius_of`` maps each aerofoil label of the outer shape to the
        radius its coefficients are interpolated at, usually the station's
        own radius with one label per station.
        """
        radii = {name: float(value) for name, value in radius_of.items()}

        def polar(aerofoil: str, alpha_rad: float) -> tuple[float, float, float]:
            try:
                radius = radii[aerofoil]
            except KeyError as exc:
                raise ValueError(f"no radius for aerofoil {aerofoil!r}") from exc
            cl, cd, cm = self.coefficients(alpha_rad, radius)
            return float(cl[0]), float(cd[0]), float(cm[0])

        return polar
