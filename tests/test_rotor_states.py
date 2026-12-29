"""Physics checks for the rotor states and the rotor totals.

Moved with the solver from the orchestrator: the Glauert optimum rotor, the BEM
residual at every station, the momentum identity, Ning's fallback against
the iteration, uniform station inflow against the scalar inflow, yaw that
reverses the root inflow, and the parked rotor.
"""

from __future__ import annotations

import math

import numpy as np
import pytest

from bem import (
    FALLBACK_NING,
    LOSS_PRANDTL_BUHL,
    Inflow,
    OperatingPoint,
    OuterShape,
    StationInflow,
    aerodynamic_load_case,
    rotor_loads,
)
from bem.load import _ning_problem, _Problem
from bem.ning import solve_ning, windmill_residual

# Glauert optimum rotor power coefficient with wake rotation (Manwell et al., Table 3.2)
GLAUERT_CP = {5.0: 0.570, 7.5: 0.582, 10.0: 0.585}


def _thin(aerofoil: str, alpha_rad: float) -> tuple[float, float, float]:
    del aerofoil
    return 2.0 * math.pi * alpha_rad, 0.0, 0.0


def glauert_rotor(tsr: float, n: int = 200, blades: int = 3, cl_design: float = 1.0
                  ) -> tuple[OuterShape, OperatingPoint]:
    """Ideal rotor with wake rotation (optimum twist and chord), Cd = 0, no losses."""
    r_tip, speed = 10.0, 1.0
    edges = np.linspace(0.02 * r_tip, r_tip, n + 1)
    r = 0.5 * (edges[1:] + edges[:-1])
    phi = 2.0 / 3.0 * np.arctan(r_tip / (tsr * r))
    chord = 8 * np.pi * r / (blades * cl_design) * (1 - np.cos(phi))
    twist = np.degrees(phi - cl_design / (2 * np.pi))
    shape = OuterShape(r_m=r, chord_m=chord, twist_deg=twist, aerofoil=["thin"] * n,
                       hub_radius_m=float(edges[0]), tip_radius_m=r_tip, width_m=np.diff(edges))
    point = OperatingPoint(Inflow(speed, 1.0), tsr * speed / r_tip, 0.0, blades)
    return shape, point


@pytest.mark.parametrize("tsr", sorted(GLAUERT_CP))
def test_bem_recovers_glauert_optimum(tsr: float) -> None:
    shape, point = glauert_rotor(tsr)
    case = aerodynamic_load_case(shape, point, _thin, fallback=FALLBACK_NING)
    outer = case.r_m > 5.0
    assert np.all(np.abs(case.axial_induction[outer] - 1 / 3) < 0.02)
    # the annuli start at 2 % radius, so the integral misses only a sliver of the hub region
    cp = rotor_loads(case, shape).power_coefficient
    assert cp == pytest.approx(GLAUERT_CP[tsr], abs=0.01)
    assert cp < 16 / 27


@pytest.mark.parametrize("tsr", [3.0, 6.0, 10.0])
def test_every_station_solves_the_bem_residual(tsr: float) -> None:
    """The iteration has a spurious stationary point at a' = -1; none is returned."""
    shape, point = glauert_rotor(tsr)
    case = aerodynamic_load_case(shape, point, _thin, fallback=FALLBACK_NING)
    for i, phi in enumerate(case.inflow_angle_rad):
        assert abs(windmill_residual(float(phi), _ning_problem(_problem(shape, point, i)))) < 1e-6
    assert np.all(case.tangential_induction > -1.0 + 1e-6)
    assert np.all((case.inflow_angle_rad > 0) & (case.inflow_angle_rad < np.pi / 2))


def test_momentum_identity() -> None:
    """Without losses, annulus thrust equals 4 pi r rho V^2 a (1 - a) dr (classic branch)."""
    shape, point = glauert_rotor(6.0)
    case = aerodynamic_load_case(shape, point, _thin, fallback=FALLBACK_NING)
    a = case.axial_induction
    momentum = 4 * np.pi * case.r_m * 1.0 * 1.0 * a * (1 - a)
    np.testing.assert_allclose(3 * case.normal_force_n_per_m, momentum, rtol=1e-5)


def _problem(shape: OuterShape, point: OperatingPoint, i: int, loss: str = "none") -> _Problem:
    return _Problem(
        radius=shape.r_m[i], chord=shape.chord_m[i], twist_deg=shape.twist_deg[i],
        aerofoil=shape.aerofoil[i], speed=point.inflow.speed_m_s,
        in_plane=point.rotor_speed_rad_s * shape.r_m[i], density=point.inflow.density_kg_m3,
        pitch_deg=point.pitch_deg, n_blades=point.n_blades, polar=_thin, loss_model=loss,
        hub_radius=shape.hub_radius_m, tip_radius=shape.tip_radius_m)


def test_ning_matches_the_iteration() -> None:
    shape, point = glauert_rotor(6.0, n=40)
    case = aerodynamic_load_case(shape, point, _thin, fallback=FALLBACK_NING)
    for i in (5, 20, 35):
        assert not case.used_fallback[i]
        phi, a, _ = solve_ning(_ning_problem(_problem(shape, point, i)))
        assert phi == pytest.approx(case.inflow_angle_rad[i], abs=1e-6)
        assert a == pytest.approx(case.axial_induction[i], abs=1e-6)


def test_a_stationary_point_that_is_not_a_solution_is_refused() -> None:
    """Near the Glauert root the iteration settles on points that are not BEM solutions.

    The residual check refuses them. The default raises; Ning solves them.
    """
    shape, point = glauert_rotor(6.0)
    with pytest.raises(RuntimeError, match="not a solution at r = ") as caught:
        aerodynamic_load_case(shape, point, _thin)
    assert caught.value.radius in shape.r_m
    case = aerodynamic_load_case(shape, point, _thin, fallback=FALLBACK_NING)
    assert case.used_fallback.any()
    assert np.all(case.axial_induction < 1.0)


# blade-numbers: public-inputs, chord and twist from Bir, Lawson and Li (2011), Table 4; the flow and the polar are written here
def test_ning_solves_a_station_the_iteration_cannot() -> None:
    """The cancelled-wind station of the RM1 cut-in raises by default and is solved by Ning."""
    omega = 11.5 * math.pi / 30.0
    shape = OuterShape(r_m=(10.0,), chord_m=(0.626,), twist_deg=(2.18,), aerofoil=("af9",))
    point = OperatingPoint(Inflow(0.5, 1025.0), omega, 0.0, 2)

    def polar(aerofoil: str, alpha_rad: float) -> tuple[float, float, float]:
        return 0.1, 0.02, 0.0

    with pytest.raises(RuntimeError, match="relative velocity vanished"):
        aerodynamic_load_case(shape, point, polar)
    case = aerodynamic_load_case(shape, point, polar, fallback=FALLBACK_NING)
    assert case.used_fallback.tolist() == [True]
    assert case.relative_speed_m_s[0] > 0.0
    assert math.isfinite(case.lift_n_per_m[0])


def _rotor(loss: str = LOSS_PRANDTL_BUHL) -> OuterShape:
    r = np.linspace(3.0, 12.5, 12)
    return OuterShape(r_m=r, chord_m=np.ones(12), twist_deg=np.linspace(15, 2, 12),
                      aerofoil=["thin"] * 12, hub_radius_m=1.0, tip_radius_m=13.0,
                      width_m=np.full(12, 0.8))


def _drag_polar(aerofoil: str, alpha_rad: float) -> tuple[float, float, float]:
    cl = 2.0 * math.pi * alpha_rad
    return cl, 0.01 + 0.01 * cl * cl, 0.0


def test_uniform_station_inflow_matches_the_scalar_inflow() -> None:
    shape = _rotor()
    scalar = OperatingPoint(Inflow(2.5, 1025.0), 1.05, 0.0, 3)
    station = OperatingPoint(Inflow(2.5, 1025.0), 1.05, 0.0, 3,
                             StationInflow([2.5] * 12))
    kwargs = {"loss_model": LOSS_PRANDTL_BUHL, "fallback": FALLBACK_NING}
    a = rotor_loads(aerodynamic_load_case(shape, scalar, _drag_polar, **kwargs), shape)
    b = rotor_loads(aerodynamic_load_case(shape, station, _drag_polar, **kwargs), shape)
    assert b.thrust_n == pytest.approx(a.thrust_n, rel=1e-12)
    assert b.power_coefficient == pytest.approx(a.power_coefficient, rel=1e-12)
    assert a.reference_speed_m_s == pytest.approx(2.5)


def test_reversed_in_plane_inflow_takes_free_stream_loads() -> None:
    """Yaw whose in-plane part exceeds Ω r (root) is outside the annular momentum domain."""
    shape = _rotor()
    r = np.asarray(shape.r_m)
    omega = 0.3
    tangential = np.where(r < 6.0, -2.0 * omega * r, 0.0)
    point = OperatingPoint(Inflow(3.0, 1025.0), omega, 0.0, 3,
                           StationInflow([3.0] * 12, tangential))
    case = aerodynamic_load_case(shape, point, _drag_polar, loss_model=LOSS_PRANDTL_BUHL,
                                 fallback=FALLBACK_NING)
    free = r < 6.0
    np.testing.assert_array_equal(case.free_stream, free)
    in_plane = omega * r + tangential
    phi = np.arctan2(3.0, in_plane)
    cl = 2 * np.pi * (phi - np.radians(np.asarray(shape.twist_deg)))
    cd = 0.01 + 0.01 * cl**2
    q = 0.5 * 1025.0 * (9.0 + in_plane**2)
    np.testing.assert_allclose(case.normal_force_n_per_m[free],
                               (q * (cl * np.cos(phi) + cd * np.sin(phi)))[free], rtol=1e-12)
    assert np.all(case.axial_induction[free] == 0.0)
    assert not case.used_fallback[free].any()
    plain = aerodynamic_load_case(shape, OperatingPoint(Inflow(3.0, 1025.0), omega, 0.0, 3),
                                  _drag_polar, loss_model=LOSS_PRANDTL_BUHL,
                                  fallback=FALLBACK_NING)
    np.testing.assert_allclose(case.normal_force_n_per_m[~free],
                               plain.normal_force_n_per_m[~free], rtol=1e-6)


def test_parked_rotor_is_free_stream_drag() -> None:
    """Parked: φ = 90°, α = 90° − twist, no induction; F_n = q c Cd, F_t = q c Cl."""
    shape = _rotor()
    speed = np.linspace(3.0, 4.0, 12)
    point = OperatingPoint(Inflow(3.5, 1025.0), 0.0, 0.0, 3, StationInflow(speed))
    case = aerodynamic_load_case(shape, point, _drag_polar, loss_model=LOSS_PRANDTL_BUHL)
    alpha = 0.5 * np.pi - np.radians(np.asarray(shape.twist_deg))
    cl = 2 * np.pi * alpha
    cd = 0.01 + 0.01 * cl**2
    np.testing.assert_allclose(case.angle_of_attack_rad, alpha)
    np.testing.assert_allclose(case.normal_force_n_per_m, 0.5 * 1025.0 * speed**2 * cd,
                               rtol=1e-12)
    np.testing.assert_allclose(case.tangential_force_n_per_m, 0.5 * 1025.0 * speed**2 * cl,
                               rtol=1e-12)
    assert np.all(case.axial_induction == 0.0) and not case.free_stream.any()
    assert all(len(history) == 0 for history in case.convergence_history)
    totals = rotor_loads(case, shape)
    assert totals.power_w == 0.0 and totals.power_coefficient == 0.0


def test_rotor_totals_need_widths_and_matching_stations() -> None:
    shape = _rotor()
    point = OperatingPoint(Inflow(2.5, 1025.0), 1.05, 0.0, 3)
    case = aerodynamic_load_case(shape, point, _drag_polar)
    bare = OuterShape(r_m=shape.r_m, chord_m=shape.chord_m, twist_deg=shape.twist_deg,
                      aerofoil=shape.aerofoil, hub_radius_m=1.0, tip_radius_m=13.0)
    with pytest.raises(ValueError, match="width_m"):
        rotor_loads(case, bare)
    with pytest.raises(ValueError, match="station inflow must have one value per"):
        aerodynamic_load_case(
            shape, OperatingPoint(Inflow(2.5), 1.0, 0.0, 3, StationInflow([2.5])), _drag_polar)


def test_unknown_fallback_is_refused() -> None:
    shape = _rotor()
    with pytest.raises(ValueError, match="fallback"):
        aerodynamic_load_case(shape, OperatingPoint(Inflow(2.5), 1.0, 0.0, 3), _drag_polar,
                              fallback="brent")
