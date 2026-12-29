"""Water loads on a blade section: added mass, buoyancy and the cavitation margin.

Coefficients per unit span at each station, from numbers the caller supplies:
chord and displaced area from the geometry, density, depth and vapour pressure
from the site. Nothing here is a default value for a site, and nothing is placed
on a mesh or a beam: the structural models assemble the coefficients.

The added mass is the potential-flow flat plate of :doc:`R7 </r/R7_water>`, not
a measured coefficient. Every function takes scalars or arrays that broadcast
together and returns an array, or a float when every argument is a scalar.
"""

from __future__ import annotations

import warnings

import numpy as np
import numpy.typing as npt

__all__ = [
    "buoyancy_per_length",
    "cavitation_margin",
    "plate_added_inertia_per_length",
    "plate_added_mass_per_length",
]


def _finite(name: str, value: npt.ArrayLike, *, positive: bool = False) -> np.ndarray:
    a = np.asarray(value, dtype=np.float64)
    if not np.all(np.isfinite(a)) or np.any(a < 0.0) or (positive and np.any(a == 0.0)):
        raise ValueError(f"{name} must be finite and {'> 0' if positive else '>= 0'}, got {value!r}")
    return a


def _out(value: np.ndarray | np.floating) -> np.ndarray | float:
    return float(value) if np.ndim(value) == 0 else np.asarray(value)


def plate_added_mass_per_length(density_kg_m3: npt.ArrayLike, chord_m: npt.ArrayLike) -> np.ndarray | float:
    """Added mass per unit span of a flat plate moving normal to its chord, ``ρ π (c/2)²`` (kg/m).

    It acts at the mid-chord. Motion along the chord carries none here,
    though a section of thickness ratio ``τ`` has about ``τ²`` of this value.

    >>> round(plate_added_mass_per_length(1000.0, 2.0), 3)
    3141.593
    """
    rho = _finite("density_kg_m3", density_kg_m3)
    c = _finite("chord_m", chord_m)
    return _out(rho * np.pi * (c / 2.0) ** 2)


def plate_added_inertia_per_length(density_kg_m3: npt.ArrayLike, chord_m: npt.ArrayLike,
                                   thickness_ratio: npt.ArrayLike | None = None) -> np.ndarray | float:
    """Added pitch inertia per unit span about the mid-chord, ``ρ π (c/2)⁴ (1 − τ²)² / 8`` (kg·m²/m).

    ``thickness_ratio`` is the section's thickness over its chord, ``τ``, from 0 to 1.
    Pass 0 for a flat plate, which is 13 % too heavy for a section 24 % thick and 42 % too
    heavy at 40 %. Leaving it out still gives the flat plate, with a ``DeprecationWarning``:
    it is required from 0.5.0. The factor is exact for an ellipse: a round section, ``τ = 1``,
    turns without moving water. About the mid-chord the inertia does not couple with
    :func:`plate_added_mass_per_length`, which needs no such factor.

    >>> round(plate_added_inertia_per_length(1000.0, 2.0, thickness_ratio=0.0), 3)
    392.699
    >>> round(plate_added_inertia_per_length(1000.0, 2.0, thickness_ratio=0.24), 3)
    348.763
    """
    rho = _finite("density_kg_m3", density_kg_m3)
    c = _finite("chord_m", chord_m)
    if thickness_ratio is None:
        warnings.warn("plate_added_inertia_per_length without thickness_ratio is deprecated: it takes the section "
                      "as a flat plate, too heavy for a thick one; it is required from 0.5.0 (0 for a flat plate)",
                      DeprecationWarning, stacklevel=2)
        thickness_ratio = 0.0
    tau = _finite("thickness_ratio", thickness_ratio)
    if np.any(tau > 1.0):
        raise ValueError(f"thickness_ratio must be finite and from 0 to 1, got {thickness_ratio!r}")
    return _out(rho * np.pi * (c / 2.0) ** 4 / 8.0 * (1.0 - tau**2) ** 2)


def buoyancy_per_length(density_kg_m3: npt.ArrayLike, displaced_area_m2: npt.ArrayLike,
                        gravity_m_s2: npt.ArrayLike) -> np.ndarray | float:
    """Buoyancy per unit span of a submerged section, ``ρ A g`` (N/m), against gravity.

    ``displaced_area_m2`` is the area inside the outer surface for a sealed
    section, or the area of the solid material for a flooded one; the force acts
    at that area's centroid. ``gravity_m_s2`` is the magnitude of gravity.

    >>> round(buoyancy_per_length(1025.0, 0.1, 9.81), 3)
    1005.525
    """
    rho = _finite("density_kg_m3", density_kg_m3)
    area = _finite("displaced_area_m2", displaced_area_m2)
    g = _finite("gravity_m_s2", gravity_m_s2)
    return _out(rho * area * g)


def cavitation_margin(cp_min: npt.ArrayLike, relative_speed_m_s: npt.ArrayLike, depth_m: npt.ArrayLike, *,
                      density_kg_m3: npt.ArrayLike, vapour_pressure_pa: npt.ArrayLike,
                      surface_pressure_pa: npt.ArrayLike, gravity_m_s2: npt.ArrayLike) -> np.ndarray | float:
    """Cavitation number plus the lowest pressure coefficient, ``σ + Cp,min``; negative means cavitation.

    ``σ = (p_surface + ρ g h − p_vapour) / (½ ρ W²)`` at depth ``h`` below the
    free surface and relative speed ``W``. ``cp_min`` is :attr:`bem.CpCurve.cp_min`
    of each station's pressure, and ``relative_speed_m_s`` the load case's.
    Pass the shallowest depth the station reaches for the smallest margin.

    >>> round(cavitation_margin(-2.0, 10.0, 5.0, density_kg_m3=1000.0, vapour_pressure_pa=2000.0,
    ...                         surface_pressure_pa=101000.0, gravity_m_s2=10.0), 6)
    0.98
    """
    cp = np.asarray(cp_min, dtype=np.float64)
    if not np.all(np.isfinite(cp)):
        raise ValueError(f"cp_min must be finite, got {cp_min!r}")
    w = _finite("relative_speed_m_s", relative_speed_m_s, positive=True)
    h = _finite("depth_m", depth_m)
    rho = _finite("density_kg_m3", density_kg_m3, positive=True)
    p_v = _finite("vapour_pressure_pa", vapour_pressure_pa)
    p_s = _finite("surface_pressure_pa", surface_pressure_pa)
    g = _finite("gravity_m_s2", gravity_m_s2)
    p_static = p_s + rho * g * h
    sigma = (p_static - p_v) / (0.5 * rho * w**2)
    return _out(sigma + cp)
