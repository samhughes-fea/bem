"""bem reproduces the BEM solver the orchestrator used to carry.

``data/native_bem_parity.json`` records that solver (relaxed fixed point,
Ning's fallback, parked rotor, free-stream annuli, rotor totals) on one
12-station rotor and a tabulated stalled polar. Each case covers a path:
uniform, pitched, sheared and yawed inflow, yaw that reverses the in-plane
inflow at the root, parked rotors, heavily loaded stations that need the
fallback, and the propeller-brake state.
"""

from __future__ import annotations

import json
import math
from pathlib import Path

import numpy as np
import pytest

from bem import (
    FALLBACK_NING,
    Inflow,
    OperatingPoint,
    OuterShape,
    StationInflow,
    aerodynamic_load_case,
    rotor_loads,
)

DATA = json.loads((Path(__file__).parent / "data" / "native_bem_parity.json").read_text())
ROTOR = DATA["rotor"]
ALPHA = np.asarray(DATA["polar"]["alpha"])
CL = np.asarray(DATA["polar"]["cl"])
CD = np.asarray(DATA["polar"]["cd"])
CASES = {case["name"]: case for case in DATA["cases"]}


def _polar(aerofoil: str, alpha_rad: float) -> tuple[float, float, float]:
    assert aerofoil == "stalled"
    return float(np.interp(alpha_rad, ALPHA, CL)), float(np.interp(alpha_rad, ALPHA, CD)), 0.0


def _shape() -> OuterShape:
    n = len(ROTOR["r"])
    return OuterShape(
        r_m=ROTOR["r"],
        chord_m=ROTOR["chord"],
        twist_deg=[math.degrees(t) for t in ROTOR["twist_rad"]],
        aerofoil=["stalled"] * n,
        hub_radius_m=ROTOR["r_hub"],
        tip_radius_m=ROTOR["r_tip"],
        width_m=ROTOR["dr"],
    )


def _solve(case: dict):
    point = OperatingPoint(
        inflow=Inflow(speed_m_s=case["velocity"][0], density_kg_m3=case["rho"]),
        rotor_speed_rad_s=case["omega"],
        pitch_deg=math.degrees(case["pitch_rad"]),
        n_blades=ROTOR["n_blades"],
        station_inflow=StationInflow(case["velocity"], case["tangential"]),
    )
    shape = _shape()
    load = aerodynamic_load_case(
        shape, point, _polar, loss_model=case["loss_model"], fallback=FALLBACK_NING)
    return load, rotor_loads(load, shape)


@pytest.mark.parametrize("name", sorted(CASES))
def test_station_state_and_loads_match_the_native_solver(name: str) -> None:
    case = CASES[name]
    load, _ = _solve(case)
    tol = {"rtol": 1e-7, "atol": 1e-9}
    np.testing.assert_allclose(load.inflow_angle_rad, case["phi"], **tol)
    np.testing.assert_allclose(load.angle_of_attack_rad, case["alpha"], **tol)
    np.testing.assert_allclose(load.axial_induction, case["a"], **tol)
    np.testing.assert_allclose(load.tangential_induction, case["a_prime"], **tol)
    np.testing.assert_allclose(load.relative_speed_m_s, case["w"], **tol)
    np.testing.assert_allclose(load.lift_coefficient, case["cl"], **tol)
    np.testing.assert_allclose(load.drag_coefficient, case["cd"], **tol)
    scale = max(1.0, float(np.max(np.abs(case["dfn_dr"]))))
    np.testing.assert_allclose(load.normal_force_n_per_m, case["dfn_dr"], rtol=1e-7,
                               atol=1e-9 * scale)
    np.testing.assert_allclose(load.tangential_force_n_per_m, case["dft_dr"], rtol=1e-7,
                               atol=1e-9 * scale)
    np.testing.assert_array_equal(load.free_stream, case["free_stream"])


@pytest.mark.parametrize("name", sorted(CASES))
def test_rotor_totals_match_the_native_solver(name: str) -> None:
    case = CASES[name]
    _, totals = _solve(case)
    assert totals.thrust_n == pytest.approx(case["thrust"], rel=1e-7)
    assert totals.torque_nm == pytest.approx(case["torque"], rel=1e-7, abs=1e-6)
    assert totals.power_w == pytest.approx(case["power"], rel=1e-7, abs=1e-6)
    assert totals.power_coefficient == pytest.approx(case["cp"], rel=1e-7, abs=1e-12)
    assert totals.thrust_coefficient == pytest.approx(case["ct"], rel=1e-7)


def test_the_cases_cover_every_path() -> None:
    solved = {name: _solve(case)[0] for name, case in CASES.items()}
    assert any(load.used_fallback.any() for load in solved.values())
    assert any(load.free_stream.any() for load in solved.values())
    assert (solved["propeller_brake"].inflow_angle_rad < 0.0).any()
    assert solved["parked_axial"].operating_point.rotor_speed_rad_s == 0.0
    np.testing.assert_array_equal(solved["parked_yawed"].axial_induction, 0.0)
