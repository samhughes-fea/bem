"""Rotor totals from one blade's load case.

The rotor is ``n_blades`` copies of the solved blade: thrust and torque are
the blade's rotor-plane loads integrated over the annuli and multiplied by
the blade count. Under sheared or yawed inflow that is the rotor as if every
blade stood at the solved blade's azimuth, not an azimuth average.
"""

from __future__ import annotations

import math
from dataclasses import dataclass

import numpy as np

from bem.load import AerodynamicLoadCase, OuterShape


@dataclass(frozen=True)
class RotorLoads:
    """Thrust, torque, power and their coefficients.

    ``reference_speed_m_s`` is the disc-averaged axial free stream (weighted
    by annulus area, ``r dr``) that normalises ``power_coefficient`` and
    ``thrust_coefficient``; for uniform inflow it is the free stream. The
    disc is ``π R_tip²``.
    """

    thrust_n: float
    torque_nm: float
    power_w: float
    power_coefficient: float
    thrust_coefficient: float
    reference_speed_m_s: float


def rotor_loads(case: AerodynamicLoadCase, outer_shape: OuterShape) -> RotorLoads:
    """Integrate the load case over the annuli of ``outer_shape``.

    Thrust is ``B Σ F_n dr`` and torque ``B Σ F_t r dr`` with ``F_n`` and
    ``F_t`` the case's normal and tangential force per unit span, ``r`` the
    station radius and ``dr`` the annulus width. Power is torque times rotor
    speed (zero for a parked rotor).

    Raises
    ------
    ValueError
        When the outer shape has no annulus widths or no tip radius, or its
        stations are not the case's stations.
    """

    if outer_shape.width_m is None:
        raise ValueError("rotor totals need width_m on the outer shape")
    if outer_shape.tip_radius_m is None:
        raise ValueError("rotor totals need tip_radius_m on the outer shape")
    radius = np.asarray(outer_shape.r_m, dtype=np.float64)
    if radius.shape != case.r_m.shape or not np.array_equal(radius, case.r_m):
        raise ValueError("the load case was not solved at these outer-shape stations")
    width = np.asarray(outer_shape.width_m, dtype=np.float64)
    point = case.operating_point
    blades = point.n_blades
    normal = np.asarray(case.normal_force_n_per_m, dtype=np.float64)
    tangential = np.asarray(case.tangential_force_n_per_m, dtype=np.float64)
    thrust = float(blades * np.sum(normal * width))
    torque = float(blades * np.sum(tangential * radius * width))
    power = torque * point.rotor_speed_rad_s
    axial, _ = point.station_speeds(radius.size)
    weight = radius * width
    reference = float(np.sum(np.asarray(axial) * weight) / np.sum(weight))
    density = point.inflow.density_kg_m3
    area = math.pi * outer_shape.tip_radius_m ** 2
    return RotorLoads(
        thrust_n=thrust,
        torque_nm=torque,
        power_w=power,
        power_coefficient=power / (0.5 * density * area * reference ** 3),
        thrust_coefficient=thrust / (0.5 * density * area * reference ** 2),
        reference_speed_m_s=reference,
    )
