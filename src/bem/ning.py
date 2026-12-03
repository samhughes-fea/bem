"""Ning's guaranteed-convergence residual for one station.

Ning (2014), "A simple solution method for the blade element momentum
equations with guaranteed convergence", Wind Energy 17, 1327-1345, writes the
BEM equations as one residual in the inflow angle ``φ``. With a bracket the
root is found by Brent's method and always exists where the BEM equations
have a solution.

Windmill and momentum region (``φ > 0``)::

    R(φ) = sin φ / (1 - a) - (Vx / Vy) (cos φ - σ Ct / (4 F sin φ))

Propeller-brake region (``φ < 0``)::

    R(φ) = sin φ (1 - k) - (Vx / Vy) cos φ (1 - k')

with ``k = σ Cn / (4 F sin² φ)`` and ``k' = σ Ct / (4 F sin φ cos φ)``. ``Vx`` is
the axial free stream and ``Vy`` the in-plane inflow (``Ω r`` plus any
in-plane free stream). The axial induction comes from the same ``k`` the
fixed-point iteration uses, with Buhl's correction when it is selected.
"""

from __future__ import annotations

import math
from collections.abc import Callable
from dataclasses import dataclass

import numpy as np

from bem.losses import axial_induction

# The scan for sign changes of the windmill residual: geometric near φ = 0,
# where pure momentum sends R to +inf, then uniform to π/2.
_EPS = 1e-6
_GRID = np.concatenate([
    np.geomspace(_EPS, 0.05, 40),
    np.linspace(0.05, 0.5 * math.pi, 120)[1:],
])
_XTOL = 1e-14
_RTOL = 4.0 * np.finfo(np.float64).eps
_MAX_ITERATIONS = 100


@dataclass(frozen=True)
class NingStation:
    """What the residual needs at one station.

    ``coefficients(φ)`` returns ``(Cl, Cd)`` at the angle of attack that
    inflow angle gives. ``loss_factor(φ)`` is Prandtl's ``F`` or 1.
    """

    radius: float
    solidity: float
    axial_speed: float
    in_plane_speed: float
    coefficients: Callable[[float], tuple[float, float]]
    loss_factor: Callable[[float], float]
    buhl: bool


def _loading(phi: float, station: NingStation) -> tuple[float, float, float, float]:
    """``(k, k', F, Ct)`` at inflow angle ``φ``; IEEE inf or nan where singular."""

    cl, cd = station.coefficients(phi)
    sine = np.float64(math.sin(phi))
    cosine = np.float64(math.cos(phi))
    normal = cl * cosine + cd * sine
    tangent = cl * sine - cd * cosine
    factor = np.float64(station.loss_factor(phi))
    with np.errstate(divide="ignore", invalid="ignore"):
        k = station.solidity * normal / (4.0 * factor * sine * sine)
        k_prime = station.solidity * tangent / (4.0 * factor * sine * cosine)
    return float(k), float(k_prime), float(factor), float(tangent)


def _inverse_one_minus_a(k: float, factor: float, buhl: bool) -> float:
    """``1 / (1 - a)``, exact for classic momentum (``1 + k``), finite at ``φ = π/2``."""

    if not math.isfinite(k):
        return math.nan
    if not buhl or k <= 2.0 / 3.0:
        return 1.0 + k
    a = axial_induction(k, factor, buhl=True)
    return 1.0 / (1.0 - a) if a != 1.0 else math.inf


def windmill_residual(phi: float, station: NingStation) -> float:
    """Ning's windmill residual at ``φ > 0``. Zero at a BEM solution."""

    k, _, factor, tangent = _loading(phi, station)
    inverse = _inverse_one_minus_a(k, factor, station.buhl)
    sine = math.sin(phi)
    ratio = station.axial_speed / station.in_plane_speed
    with np.errstate(divide="ignore", invalid="ignore"):
        swirl = np.float64(station.solidity * tangent) / np.float64(4.0 * factor * sine)
    return float(sine * inverse - ratio * (math.cos(phi) - swirl))


def brake_residual(phi: float, station: NingStation) -> float:
    """Ning's propeller-brake residual at ``φ < 0``."""

    k, k_prime, _, _ = _loading(phi, station)
    ratio = station.axial_speed / station.in_plane_speed
    return math.sin(phi) * (1.0 - k) - ratio * math.cos(phi) * (1.0 - k_prime)


def solve_ning(station: NingStation) -> tuple[float, float, float]:
    """``(φ, a, a')`` at the physical root of Ning's residual.

    With a high-induction correction ``R(0+)`` is finite and ``(ε, π/2]``
    brackets the root. With pure momentum ``R(0+) = +inf`` and the windmill
    root lies between two sign changes. Every bracket is solved and the
    lowest-induction root (largest ``φ``) is kept. With no windmill root the
    station is in the propeller-brake state, bracketed by ``[-π/4, -ε]``.

    Raises
    ------
    RuntimeError
        ``no blade-element momentum root at z = ...`` when neither region
        brackets a root.
    """

    values = [windmill_residual(float(phi), station) for phi in _GRID]
    roots = [
        brent(lambda phi: windmill_residual(phi, station), float(_GRID[j]), float(_GRID[j + 1]))
        for j in range(_GRID.size - 1)
        if math.isfinite(values[j]) and math.isfinite(values[j + 1])
        and values[j] * values[j + 1] < 0.0
    ]
    if roots:
        phi = max(roots)
    else:
        low, high = -0.25 * math.pi, -_EPS
        f_low = brake_residual(low, station)
        f_high = brake_residual(high, station)
        if not (math.isfinite(f_low) and math.isfinite(f_high)) or f_low * f_high > 0.0:
            raise RuntimeError(
                f"no blade-element momentum root at z = {station.radius}")
        phi = brent(lambda value: brake_residual(value, station), low, high)
    k, k_prime, factor, _ = _loading(phi, station)
    if phi > 0.0:
        a = axial_induction(k, factor, buhl=station.buhl)
    else:
        a = k / (k - 1.0)
    return phi, a, k_prime / (1.0 - k_prime)


def brent(f: Callable[[float], float], xa: float, xb: float) -> float:
    """Brent's root of ``f`` on a sign-changing bracket ``[xa, xb]``.

    The same algorithm and stopping rule as SciPy's ``brentq`` (Brent 1973,
    as in its C implementation): ``|step| < (xtol + rtol |x|) / 2`` with
    ``xtol = 1e-14`` and ``rtol = 4 eps``.
    """

    xpre, xcur = xa, xb
    fpre, fcur = f(xpre), f(xcur)
    if fpre == 0.0:
        return xpre
    if fcur == 0.0:
        return xcur
    if fpre * fcur > 0.0:
        raise ValueError("brent needs a sign change on the bracket")
    xblk = fblk = spre = scur = 0.0
    for _ in range(_MAX_ITERATIONS):
        if fpre != 0.0 and fcur != 0.0 and (fpre < 0.0) != (fcur < 0.0):
            xblk, fblk = xpre, fpre
            spre = scur = xcur - xpre
        if abs(fblk) < abs(fcur):
            xpre, xcur, xblk = xcur, xblk, xcur
            fpre, fcur, fblk = fcur, fblk, fcur
        delta = 0.5 * (_XTOL + _RTOL * abs(xcur))
        sbis = 0.5 * (xblk - xcur)
        if fcur == 0.0 or abs(sbis) < delta:
            return xcur
        if abs(spre) > delta and abs(fcur) < abs(fpre):
            if xpre == xblk:
                stry = -fcur * (xcur - xpre) / (fcur - fpre)
            else:
                dpre = (fpre - fcur) / (xpre - xcur)
                dblk = (fblk - fcur) / (xblk - xcur)
                stry = -fcur * (fblk * dblk - fpre * dpre) / (dblk * dpre * (fblk - fpre))
            if 2.0 * abs(stry) < min(abs(spre), 3.0 * abs(sbis) - delta):
                spre, scur = scur, stry
            else:
                spre, scur = sbis, sbis
        else:
            spre, scur = sbis, sbis
        xpre, fpre = xcur, fcur
        if abs(scur) > delta:
            xcur += scur
        else:
            xcur += delta if sbis > 0.0 else -delta
        fcur = f(xcur)
    raise RuntimeError("brent did not converge")
