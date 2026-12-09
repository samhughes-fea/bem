"""Polars, XFOIL parsing and chordwise pressure.

``data/native_polar_parity.json`` records the polar and Cp code the orchestrator
used to carry (Viterna, the root-cylinder blend, spanwise interpolation, the
thin-aerofoil and stall-aware Cp shapes); bem must reproduce it.
"""

from __future__ import annotations

import json
import math
import os
from pathlib import Path

import numpy as np
import pytest

from bem import (
    FALLBACK_NING,
    LOSS_PRANDTL_BUHL,
    CpCurve,
    CpProvider,
    Inflow,
    OperatingPoint,
    OuterShape,
    Polar,
    StallAwareCpProvider,
    StationPolars,
    ThinAerofoilCpProvider,
    ViternaExtrapolator,
    XfoilAnalysis,
    aerodynamic_load_case,
    thin_aerofoil_polar,
    xfoil_polar,
)
from bem.xfoil import XfoilOutputParser, XfoilRunner

DATA = json.loads((Path(__file__).parent / "data" / "native_polar_parity.json").read_text())


def _polar(d: dict) -> Polar:
    return Polar(np.asarray(d["alpha"]), np.asarray(d["cl"]), np.asarray(d["cd"]),
                 np.asarray(d["cm"]))


def _same(a: Polar, b: Polar) -> None:
    for name in ("alpha", "cl", "cd", "cm"):
        np.testing.assert_allclose(getattr(a, name), getattr(b, name), rtol=1e-13, atol=1e-15)


def test_viterna_matches_the_native_extrapolation() -> None:
    v = DATA["viterna"]
    got = ViternaExtrapolator(v["aspect_ratio"], v["n_points"]).extend(_polar(DATA["measured"]))
    _same(got, _polar(v["polar"]))


def test_thin_aerofoil_polar_and_cylinder_blend_match_native() -> None:
    stalled = thin_aerofoil_polar()
    _same(stalled, _polar(DATA["stalled_analytic"]))
    _same(stalled.blended(Polar.cylinder(), DATA["blend_weight"]), _polar(DATA["blend"]))


def test_spanwise_interpolation_matches_native() -> None:
    s = DATA["station_polars"]
    stalled = _polar(DATA["stalled_analytic"])
    polars = StationPolars(s["radii"], [Polar.cylinder(), _polar(DATA["blend"]), stalled])
    cl, cd, cm = polars.coefficients(np.asarray(s["query_alpha"]), np.asarray(s["query_r"]))
    np.testing.assert_allclose(cl, s["cl"], rtol=1e-13, atol=1e-15)
    np.testing.assert_allclose(cd, s["cd"], rtol=1e-13, atol=1e-15)
    np.testing.assert_allclose(cm, s["cm"], rtol=1e-13, atol=1e-15)
    section = polars.section_polar({"mid": 6.0})
    expected = polars.coefficients(0.1, 6.0)
    assert section("mid", 0.1) == pytest.approx(tuple(float(c[0]) for c in expected))
    with pytest.raises(ValueError, match="no radius"):
        section("tip", 0.1)


def test_stall_aware_thin_cp_matches_native() -> None:
    provider = StallAwareCpProvider(ThinAerofoilCpProvider())
    for row in DATA["stall_aware_thin_cp"]:
        c = provider.curve("s", row["alpha_deg"], 1e6, row["cn"])
        for name in ("x_upper", "cp_upper", "x_lower", "cp_lower"):
            np.testing.assert_allclose(getattr(c, name), row[name], rtol=1e-13, atol=1e-15)


def test_viterna_extends_to_full_circle() -> None:
    a = np.radians(np.arange(-8, 16.5, 0.5))
    cl = np.minimum(2 * np.pi * a, 1.4 - 0.5 * np.maximum(a - np.radians(12), 0))
    pol = ViternaExtrapolator().extend(Polar(a, cl, 0.01 + 0.02 * a**2))
    assert pol.alpha[0] <= -np.pi + 0.1 and pol.alpha[-1] >= np.pi - 0.1
    assert np.all(np.diff(pol.alpha) > 0)
    c90, d90 = pol.at(np.array([np.pi / 2]))
    assert abs(c90[0]) < 0.05
    assert d90[0] == pytest.approx(1.29, abs=0.01)


def test_station_polar_interpolation() -> None:
    a = np.radians(np.array([-10.0, 10.0]))
    p1 = Polar(a, np.array([-1.0, 1.0]), np.array([0.01, 0.01]))
    p2 = Polar(a, np.array([-2.0, 2.0]), np.array([0.03, 0.03]))
    cl, cd, _ = StationPolars([1.0, 3.0], [p1, p2]).coefficients(np.radians(10.0), 2.0)
    assert cl[0] == pytest.approx(1.5) and cd[0] == pytest.approx(0.02)


def test_stalled_polar_peaks_then_decays() -> None:
    p = thin_aerofoil_polar(stall_deg=12.0, alpha0_deg=-2.0)
    a = np.radians(np.arange(-2.0, 60.0, 0.5))
    cl, _ = p.at(a)
    k = int(np.argmax(cl))
    assert np.degrees(a[k]) == pytest.approx(10.0, abs=0.6)
    assert cl[-1] < cl[k]
    assert p.at(np.radians(90.0))[1] > 1.0  # flat-plate drag


def test_stall_aware_cp_shape() -> None:
    prov = StallAwareCpProvider(ThinAerofoilCpProvider(), stall_deg=12.0)
    attached = prov.curve("s", 6.0, 1e6, 0.8)
    assert attached.cp_upper.min() < -1.0
    assert attached.cp_lower.max() <= 1.0
    for cn in (0.8, -0.8):
        c = prov.curve("s", 6.0, 1e6, cn)
        # the leading-edge singularity is cut at x = 0.002: 2.8 % of the loading is not there
        dcp = c.cp_lower - c.cp_upper
        integral = float(np.sum(0.5 * (dcp[1:] + dcp[:-1]) * np.diff(c.x_lower)))
        assert integral == pytest.approx(
            0.972 * cn, rel=1e-3)
    sep = prov.curve("s", 80.0, 1e6, 1.6)
    assert sep.cp_lower == pytest.approx(1.0) and sep.cp_upper == pytest.approx(-0.6)
    rev = prov.curve("s", -193.0, 1e6, 0.4)
    assert rev.cp_lower == pytest.approx(0.25) and rev.cp_upper == pytest.approx(-0.15)


class _Recording(CpProvider):
    def __init__(self) -> None:
        self.calls: list[tuple[str, float, float, float]] = []

    def curve(self, aerofoil: str, alpha_deg: float, reynolds: float, cn: float) -> CpCurve:
        self.calls.append((aerofoil, alpha_deg, reynolds, cn))
        return ThinAerofoilCpProvider().curve(aerofoil, alpha_deg, reynolds, cn)


def test_load_case_carries_reynolds_and_cp_at_the_solved_alpha() -> None:
    r = np.linspace(3.0, 12.5, 6)
    labels = [f"s{i}" for i in range(6)]
    shape = OuterShape(r_m=r, chord_m=np.linspace(1.4, 0.6, 6), twist_deg=np.linspace(15, 2, 6),
                       aerofoil=labels, hub_radius_m=2.5, tip_radius_m=13.0)
    polars = StationPolars([3.0, 12.5], [thin_aerofoil_polar(), thin_aerofoil_polar()])
    point = OperatingPoint(Inflow(2.5, 1025.0, 1.08e-3), 1.0, 0.0, 3)
    provider = _Recording()
    case = aerodynamic_load_case(shape, point, polars.section_polar(dict(zip(labels, r))),
                                 loss_model=LOSS_PRANDTL_BUHL, fallback=FALLBACK_NING,
                                 pressure=provider)
    assert case.reynolds is not None
    np.testing.assert_allclose(
        case.reynolds, 1025.0 * case.relative_speed_m_s * np.asarray(shape.chord_m) / 1.08e-3)
    assert len(case.pressure) == 6
    for i, (name, alpha, re, cn) in enumerate(provider.calls):
        al = case.angle_of_attack_rad[i]
        assert name == labels[i]
        assert alpha == pytest.approx(math.degrees(al))
        assert re == pytest.approx(case.reynolds[i])
        assert cn == pytest.approx(case.lift_coefficient[i] * math.cos(al)
                                   + case.drag_coefficient[i] * math.sin(al))


def test_pressure_needs_viscosity() -> None:
    shape = OuterShape(r_m=(5.0,), chord_m=(1.0,), twist_deg=(5.0,), aerofoil=("a",))
    with pytest.raises(ValueError, match="viscosity"):
        aerodynamic_load_case(shape, OperatingPoint(Inflow(2.5, 1025.0), 1.0, 0.0, 3),
                              lambda name, alpha: (1.0, 0.01, 0.0),
                              pressure=ThinAerofoilCpProvider())


POLAR_TEXT = """
       XFOIL         Version 6.99

 Calculated polar for: bem_section

 1 1 Reynolds number fixed          Mach number fixed

 xtrf =   1.000 (top)        1.000 (bottom)
 Mach =   0.000     Re =     3.000 e 6     Ncrit =   9.000

   alpha    CL        CD       CDp       CM     Top_Xtr  Bot_Xtr
  ------ -------- --------- --------- -------- -------- --------
   0.000   0.0000   0.00540   0.00084   0.0000   0.6250   0.6250
   5.000   0.5571   0.00672   0.00174  -0.0010   0.2851   0.9850
  -5.000  -0.5571   0.00672   0.00174   0.0010   0.9850   0.2851
"""

CP_TEXT = """#    x        y        Cp
  1.00000  0.00126  0.24000
  0.50000  0.05000 -0.60000
  0.00000  0.00000  1.00000
  0.50000 -0.05000 -0.20000
  1.00000 -0.00126  0.24000
"""


def test_xfoil_parser() -> None:
    p = XfoilOutputParser()
    pol = p.parse_polar(POLAR_TEXT)
    assert pol.alpha_deg.tolist() == [-5.0, 0.0, 5.0]
    assert pol.cl[2] == pytest.approx(0.5571)
    assert pol.cm[0] == pytest.approx(0.0010)
    cp = p.parse_cp(CP_TEXT, 5.0)
    xu, cu, xl, cl = cp.split()
    assert xu[0] == 0.0 and xl[-1] == 1.0
    assert cu[1] == pytest.approx(-0.6) and cl[1] == pytest.approx(-0.2)


def naca4(code: str, n: int = 121) -> np.ndarray:
    """NACA 4-digit section, unit chord, closed trailing edge, upper TE -> LE -> lower TE."""
    m, p, t = int(code[0]) / 100, int(code[1]) / 10, int(code[2:]) / 100
    beta = np.linspace(0.0, np.pi, n)
    x = 0.5 * (1 - np.cos(beta))
    yt = 5 * t * (0.2969 * np.sqrt(x) - 0.1260 * x - 0.3516 * x**2 + 0.2843 * x**3
                  - 0.1036 * x**4)
    if m == 0.0:
        yc = np.zeros_like(x)
    else:
        yc = np.where(x < p, m / p**2 * (2 * p * x - x**2),
                      m / (1 - p) ** 2 * (1 - 2 * p + 2 * p * x - x**2))
    upper = np.column_stack([x, yc + yt])[::-1]
    lower = np.column_stack([x, yc - yt])[1:]
    return np.vstack([upper, lower])


@pytest.mark.external
@pytest.mark.skipif(not XfoilRunner().available, reason="XFOIL not installed (XFOIL_PATH)")
def test_xfoil_naca0012_lift() -> None:
    """NACA 0012, Re 3e6, Ncrit 9, α 5°: XFOIL 6.99 gives CL = 0.5503."""
    analysis = XfoilAnalysis()
    pol = analysis.polar(naca4("0012"), 3e6, 9.0, -2.0, 6.0, 1.0)
    assert float(np.interp(5.0, pol.alpha_deg, pol.cl)) == pytest.approx(0.5503, rel=0.005)
    extended = xfoil_polar(analysis, naca4("0012"), 3e6, 9.0, -2.0, 6.0, 1.0)
    assert extended.alpha[0] < -3.0 and extended.alpha[-1] > 3.0
    assert os.environ.get("XFOIL_PATH") or XfoilRunner().executable


def test_viterna_branch_meets_the_stall_point_and_the_flat_plate() -> None:
    """(R5.5)-(R5.6): the branch passes through (alpha_s, Cl_s, Cd_s) and reaches (0, Cd_max) at 90 deg."""
    v = ViternaExtrapolator(aspect_ratio=10.0)
    a_s, cl_s, cd_s = math.radians(14.0), 1.3, 0.03
    cl, cd = v._branch(np.array([a_s, 0.5 * math.pi]), a_s, cl_s, cd_s)
    assert cl[0] == pytest.approx(cl_s, rel=1e-12) and cd[0] == pytest.approx(cd_s, rel=1e-12)
    assert abs(cl[1]) < 1e-12 and cd[1] == pytest.approx(1.11 + 0.18, rel=1e-12)
