"""The water loads of R7 against independent forms and limits (V6)."""

import numpy as np
import pytest

import bem

SITE = {"density_kg_m3": 1025.0, "vapour_pressure_pa": 1700.0, "surface_pressure_pa": 101325.0,
        "gravity_m_s2": 9.81}


def _plate_potential_energy(chord, order):
    """Added mass and inertia (unit density) from the plate's surface potential.

    With x = b cos θ along the plate, the jump of the velocity potential is
    2 b sin θ for unit normal velocity and b² sin θ cos θ for unit pitch rate
    about mid-chord; the added mass is its integral against the plate's motion.
    """
    b = chord / 2.0
    s, w = np.polynomial.legendre.leggauss(order)
    theta = 0.5 * np.pi * (s + 1.0)
    dx = 0.5 * np.pi * w * b * np.sin(theta)
    x = b * np.cos(theta)
    heave_jump = 2.0 * b * np.sin(theta)
    pitch_jump = b**2 * np.sin(theta) * np.cos(theta)
    return np.sum(heave_jump * dx), np.sum(pitch_jump * x * dx), np.sum(heave_jump * x * dx)


@pytest.mark.parametrize("chord", [0.3, 1.0, 4.5])
def test_plate_coefficients_match_the_surface_potential(chord):
    mass, inertia, coupling = _plate_potential_energy(chord, 40)
    assert bem.plate_added_mass_per_length(1025.0, chord) == pytest.approx(1025.0 * mass, rel=1e-12)
    assert bem.plate_added_inertia_per_length(1025.0, chord, 0.0) == pytest.approx(1025.0 * inertia, rel=1e-12)
    assert abs(coupling) < 1e-12 * chord**3  # heave and pitch do not couple about mid-chord


def _section_pitch_inertia(thickness, panels=200):
    """Added pitch inertia (unit density and chord) of an ellipse turning in still fluid, by source panels."""
    t = 2.0 * np.pi * np.arange(panels + 1) / panels
    x, y = 0.5 * np.cos(t), 0.5 * thickness * np.sin(t)
    dx, dy = np.diff(x), np.diff(y)
    length = np.hypot(dx, dy)
    tx, ty, nx, ny = dx / length, dy / length, dy / length, -dx / length
    xm, ym = 0.5 * (x[1:] + x[:-1]), 0.5 * (y[1:] + y[:-1])
    ax, ay = xm[:, None] - x[:-1], ym[:, None] - y[:-1]
    along, off = ax * tx + ay * ty, ax * nx + ay * ny
    np.fill_diagonal(off, 0.0)
    turn = np.arctan2(off, along - length) - np.arctan2(off, along)
    np.fill_diagonal(turn, np.pi)
    turn = (turn + np.pi) % (2.0 * np.pi) - np.pi
    np.fill_diagonal(turn, np.pi)  # on the panel's outer face
    near, far = along**2 + off**2, (along - length) ** 2 + off**2
    slide = 0.5 * np.log(near / far)
    velocity = (slide * (tx * nx[:, None] + ty * ny[:, None]) + turn * (nx * nx[:, None] + ny * ny[:, None]))
    potential = 0.5 * (along * np.log(near) - (along - length) * np.log(far)) - length + off * turn
    normal = xm * ny - ym * nx
    source = np.linalg.solve(velocity, normal)
    return -float(np.sum(normal * length * (potential @ source)))


@pytest.mark.parametrize("ratio", [0.12, 0.24, 0.4, 0.7, 1.0])
def test_pitch_inertia_of_a_thick_section_is_the_ellipse_s(ratio):
    """Issue 42, WL-001: the flat plate's inertia times (1 - t^2)^2, against flow round the section."""
    plate = bem.plate_added_inertia_per_length(1.0, 1.0, thickness_ratio=0.0)
    corrected = bem.plate_added_inertia_per_length(1.0, 1.0, thickness_ratio=ratio)
    assert corrected == pytest.approx(_section_pitch_inertia(ratio), abs=0.01 * plate)


def test_pitch_inertia_without_a_thickness_warns_and_stays_the_flat_plate_s():
    with pytest.warns(DeprecationWarning, match="required from 0.5.0"):
        left_out = bem.plate_added_inertia_per_length(1000.0, 2.0)
    assert left_out == bem.plate_added_inertia_per_length(1000.0, 2.0, thickness_ratio=0.0)


def test_buoyancy_is_the_pressure_integral_round_the_section():
    """Hydrostatic pressure integrated round an ellipse gives ρ g A upwards and nothing sideways."""
    a, b, depth = 0.8, 0.15, 12.0
    t = 2.0 * np.pi * np.arange(400) / 400
    pressure = SITE["density_kg_m3"] * SITE["gravity_m_s2"] * (depth - b * np.sin(t))
    # outward normal times arc length: (b cos t, a sin t) dt
    force = -np.array([np.sum(pressure * b * np.cos(t)), np.sum(pressure * a * np.sin(t))]) * 2.0 * np.pi / 400
    expected = bem.buoyancy_per_length(SITE["density_kg_m3"], np.pi * a * b, SITE["gravity_m_s2"])
    assert force[1] == pytest.approx(expected, rel=1e-10)
    assert abs(force[0]) < 1e-9 * expected


def test_cavitation_margin_is_zero_when_the_lowest_pressure_is_the_vapour_pressure():
    w, depth = np.array([6.0, 9.0, 14.0]), np.array([20.0, 12.0, 4.0])
    rho = SITE["density_kg_m3"]
    p_static = SITE["surface_pressure_pa"] + rho * SITE["gravity_m_s2"] * depth
    cp_at_vapour = (SITE["vapour_pressure_pa"] - p_static) / (0.5 * rho * w**2)
    np.testing.assert_allclose(bem.cavitation_margin(cp_at_vapour, w, depth, **SITE), 0.0, atol=1e-12)
    assert np.all(bem.cavitation_margin(cp_at_vapour - 0.1, w, depth, **SITE) < 0.0)
    assert np.all(bem.cavitation_margin(cp_at_vapour, w, depth + 1.0, **SITE) > 0.0)


def test_arrays_broadcast_and_scalars_return_floats():
    chords = np.array([0.0, 1.0, 2.0])
    mass = bem.plate_added_mass_per_length(1000.0, chords)
    assert mass.shape == (3,) and mass[0] == 0.0 and mass[2] == pytest.approx(4.0 * mass[1])
    assert isinstance(bem.plate_added_mass_per_length(1000.0, 1.0), float)
    assert isinstance(bem.buoyancy_per_length(1000.0, 1.0, 9.81), float)


@pytest.mark.parametrize("call", [
    lambda: bem.plate_added_mass_per_length(-1.0, 1.0),
    lambda: bem.plate_added_inertia_per_length(1000.0, -1.0, thickness_ratio=0.0),
    lambda: bem.plate_added_inertia_per_length(1000.0, 1.0, thickness_ratio=1.2),
    lambda: bem.plate_added_inertia_per_length(1000.0, 1.0, thickness_ratio=-0.1),
    lambda: bem.buoyancy_per_length(1000.0, np.nan, 9.81),
    lambda: bem.cavitation_margin(-1.0, 0.0, 5.0, **SITE),
    lambda: bem.cavitation_margin(-1.0, 5.0, -1.0, **SITE),
    lambda: bem.cavitation_margin(np.inf, 5.0, 1.0, **SITE),
])
def test_inputs_out_of_range_are_refused(call):
    with pytest.raises(ValueError, match="must be finite"):
        call()
