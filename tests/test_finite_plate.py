"""The added mass of a plate of finite span (R8) against exact solutions, convergence and measurements (V7)."""

import numpy as np
import pytest

import bem

# A blade-like outline: 7.5 mean chords long, widest at a sixth of its length, m.
BLADE_SPAN = [0.0, 0.25, 1.25, 7.5]
BLADE_CHORD = [0.7, 0.7, 1.5, 0.5]


def _elliptic_e(m):
    """Complete elliptic integral of the second kind; the trapezoidal rule converges at once on a periodic integrand."""
    t = np.pi * np.arange(400) / 400
    return 0.5 * np.pi * np.mean(np.sqrt(1.0 - m * np.sin(t) ** 2))


def _ellipse(half_span, half_chord, **panels):
    x = half_span * np.cos(np.linspace(np.pi, 0.0, 401))
    return bem.finite_plate_added_mass(1.0, x, 2.0 * half_chord * np.sqrt(np.clip(1.0 - (x / half_span) ** 2, 0, None)),
                                       thickness_ratio=0.0, **panels)


def _cantilever(k, s):
    """Bending mode k (1, 2, 3) of a uniform cantilever at s = x / L."""
    beta = (1.875104069, 4.694091133, 7.854757438)[k - 1]
    ratio = (np.cosh(beta) + np.cos(beta)) / (np.sinh(beta) + np.sin(beta))
    return np.cosh(beta * s) - np.cos(beta * s) - ratio * (np.sinh(beta * s) - np.sin(beta * s))


@pytest.mark.parametrize("half_span", [1.0, 3.0, 5.0])
def test_elliptic_disc_in_heave_is_exact(half_span):
    """A tapered outline with pointed ends: 4 pi rho a b^2 / (3 E), Lamb's ellipsoid at zero thickness."""
    exact = 4.0 * np.pi / 3.0 * half_span / _elliptic_e(1.0 - 1.0 / half_span**2)
    assert _ellipse(half_span, 1.0).heave_kg.sum() == pytest.approx(exact, rel=3e-3)


def test_circular_disc_rocking_about_either_axis_is_exact():
    """16 rho a^5 / 45 whether the span or the chord turns: heave rows and pitch rows agree."""
    disc = _ellipse(1.0, 1.0)
    assert disc.span_m @ disc.heave_kg @ disc.span_m == pytest.approx(16.0 / 45.0, rel=5e-3)
    assert disc.pitch_kg_m2.sum() == pytest.approx(16.0 / 45.0, rel=5e-3)


def test_circular_disc_bent_along_the_span_is_exact():
    """w = x^2 on the unit disc, a bending shape. In spheroidal coordinates

        jump = 2 s [ 0.2 (2/pi) - 0.2 (8/(9 pi)) (1 - 2.5 r^2) + 0.5 (16/(15 pi)) r^2 cos 2t ],  s = sqrt(1 - r^2).
    """
    x, w = np.polynomial.legendre.leggauss(40)
    s = 0.5 * (x + 1.0)  # r dr = -s ds
    r2 = 1.0 - s**2
    mean = 2.0 * s * (0.4 / np.pi - 1.6 / (9.0 * np.pi) * (1.0 - 2.5 * r2))
    second = 2.0 * s * 8.0 / (15.0 * np.pi) * r2
    # w = r^2/2 + r^2 cos 2t / 2, integrated over t
    exact = np.sum(0.5 * w * s * (np.pi * r2 * mean + 0.5 * np.pi * r2 * second))
    assert exact == pytest.approx(88.0 / 525.0, rel=1e-12)
    for panels, tolerance in (({}, 7e-3), ({"rows": 96, "columns": 16}, 4e-3)):  # and closing on it
        disc = _ellipse(1.0, 1.0, **panels)
        shape = disc.span_m**2
        assert shape @ disc.heave_kg @ shape == pytest.approx(exact, rel=tolerance)


def test_a_long_plate_tends_to_strip_theory():
    factors, pitches = [], []
    for length in (10.0, 40.0):
        plate = bem.finite_plate_added_mass(1025.0, [0.0, length], [1.0, 1.0], rows=96, thickness_ratio=0.0)
        factors.append(plate.heave_factor(np.ones(96)))
        pitches.append(plate.pitch_kg_m2.sum() / (length * bem.plate_added_inertia_per_length(1025.0, 1.0, 0.0)))
        strip = length * bem.plate_added_mass_per_length(1025.0, 1.0)
        assert plate.strip_heave_kg.sum() == pytest.approx(strip, rel=1e-3)
    assert 1.0 - factors[1] == pytest.approx(0.25 * (1.0 - factors[0]), rel=0.05)  # the ends' share falls as 1/L
    assert factors[1] > 0.985 and pitches[1] > 0.995


@pytest.mark.parametrize("columns", [3, 8])
def test_the_middle_of_an_endless_plate_is_exact_for_any_number_of_columns(columns):
    plate = bem.finite_plate_added_mass(1.0, [0.0, 400.0], [1.0, 1.0], rows=60, columns=columns, thickness_ratio=0.0)
    width = plate.strip_heave_kg[30] / bem.plate_added_mass_per_length(1.0, 1.0)
    assert plate.heave_kg[30].sum() == pytest.approx(plate.strip_heave_kg[30], rel=1e-5)
    assert plate.pitch_kg_m2[30].sum() == pytest.approx(width * bem.plate_added_inertia_per_length(1.0, 1.0, 0.0), rel=1e-5)


def test_the_matrices_are_symmetric_positive_and_converged_on_a_blade_outline():
    plate = bem.finite_plate_added_mass(1000.0, BLADE_SPAN, BLADE_CHORD, thickness_ratio=0.0)
    fine = bem.finite_plate_added_mass(1000.0, BLADE_SPAN, BLADE_CHORD, rows=96, columns=16, thickness_ratio=0.0)
    for matrix in (plate.heave_kg, plate.pitch_kg_m2):
        np.testing.assert_array_equal(matrix, matrix.T)
        assert np.linalg.eigvalsh(matrix).min() > 0.0
    for mode in (1, 2, 3):
        coarse_factor, fine_factor = (p.heave_factor(_cantilever(mode, p.span_m / 7.5)) for p in (plate, fine))
        assert coarse_factor == pytest.approx(fine_factor, rel=4e-3)


def test_thickness_corrects_pitch_and_leaves_heave():
    """Issue 42, WL-001: a long plate takes the ellipse's coefficient, and a round root adds no pitch inertia."""
    thin, thick = (bem.finite_plate_added_mass(1.0, [0.0, 400.0], [1.0, 1.0], rows=60, thickness_ratio=t)
                   for t in (0.0, [0.4, 0.4]))
    width = thin.strip_heave_kg[30] / bem.plate_added_mass_per_length(1.0, 1.0)
    assert thick.pitch_kg_m2[30].sum() == pytest.approx(
        width * bem.plate_added_inertia_per_length(1.0, 1.0, thickness_ratio=0.4), rel=1e-5)
    np.testing.assert_array_equal(thick.heave_kg, thin.heave_kg)
    one_value = bem.finite_plate_added_mass(1.0, [0.0, 400.0], [1.0, 1.0], rows=60, thickness_ratio=0.4)
    np.testing.assert_array_equal(one_value.pitch_kg_m2, thick.pitch_kg_m2)

    blade = bem.finite_plate_added_mass(1000.0, BLADE_SPAN, BLADE_CHORD, thickness_ratio=[1.0, 1.0, 0.3, 0.2])
    root = blade.span_m < BLADE_SPAN[1]
    assert np.count_nonzero(root) > 3 and np.all(blade.pitch_kg_m2[root] == 0.0)
    np.testing.assert_array_equal(blade.pitch_kg_m2, blade.pitch_kg_m2.T)
    assert np.linalg.eigvalsh(blade.pitch_kg_m2[~root][:, ~root]).min() > 0.0


def test_a_chord_that_jumps_needs_more_rows():
    """Over a jump in a fifth of a chord, 96 rows settle the third bending shape to 1%."""
    span, chord = [0.0, 1.0, 1.2, 7.5], [0.6, 0.6, 1.5, 0.6]
    factors = [plate.heave_factor(_cantilever(3, plate.span_m / 7.5)) for plate in
               (bem.finite_plate_added_mass(1.0, span, chord, rows=rows, thickness_ratio=0.0) for rows in (96, 192))]
    assert factors[0] == pytest.approx(factors[1], rel=0.01)


def test_each_mode_has_its_own_factor():
    """Higher bending modes move less water; no single coefficient per station serves them all."""
    plate = bem.finite_plate_added_mass(1000.0, BLADE_SPAN, BLADE_CHORD, thickness_ratio=0.0)
    factors = [plate.heave_factor(_cantilever(mode, plate.span_m / 7.5)) for mode in (1, 2, 3)]
    assert 0.97 > factors[0] > factors[1] + 0.02 and factors[1] > factors[2] + 0.05
    assert plate.heave_factor(-3.0 * plate.span_m) == pytest.approx(plate.heave_factor(plate.span_m), rel=1e-12)


@pytest.mark.parametrize("taper, measured", [(2.5, 0.765), (5.0, 0.615)])
def test_measured_inertia_of_tapered_plates(taper, measured):
    """Gracey (1941), Figure 14: rolling inertia over that of the rectangle of the same span (4 mean chords) and area."""
    tip = 2.0 / (1.0 + taper)
    tapered = bem.finite_plate_added_mass(1.0, [-2.0, 0.0, 2.0], [tip, taper * tip, tip], thickness_ratio=0.0)
    rectangle = bem.finite_plate_added_mass(1.0, [-2.0, 2.0], [1.0, 1.0], thickness_ratio=0.0)
    roll = [p.span_m @ p.heave_kg @ p.span_m for p in (tapered, rectangle)]
    strip = [p.strip_heave_kg @ p.span_m**2 for p in (tapered, rectangle)]
    assert roll[0] / roll[1] == pytest.approx(measured, rel=0.04)
    assert strip[0] / strip[1] < 0.86 * measured  # strip theory takes too much off


# Lindholm et al. (1965), steel cantilevers 203.2 mm wide and 4.84 mm thick, Hz in air and in water, as quoted by
# later papers (V7). Kind and order of each mode.
MEASURED = {
    5.0: [("bend", 1, 3.84, 1.78), ("bend", 2, 24.20, 11.50), ("twist", 1, 39.10, 24.20), ("bend", 3, 68.10, 33.50),
          ("twist", 2, 121.00, 75.26)],
    1.0: [("bend", 1, 99.5, 51.4), ("twist", 1, 243.0, 154.0)],
}


@pytest.mark.parametrize("aspect, tolerance", [(5.0, 0.035), (1.0, 0.15)])
def test_measured_drop_in_frequency_from_air_to_water(aspect, tolerance):
    chord, thickness, steel = 0.2032, 0.00484, 7830.0
    length = aspect * chord
    plate = bem.finite_plate_added_mass(1000.0, [0.0, length], [chord, chord], thickness_ratio=0.0)
    s = plate.span_m / length
    strip = plate.strip_heave_kg.sum() / (steel * chord * thickness * length)
    for kind, order, air, water in MEASURED[aspect]:
        if kind == "bend":
            shape, matrix = _cantilever(order, s), plate.heave_kg
            own = steel * chord * thickness * length  # the shape's mean square is 1
            assert 1.0 / np.sqrt(1.0 + strip) < water / air  # strip theory: too low in every bending mode
        else:
            shape, matrix = np.sin((order - 0.5) * np.pi * s), plate.pitch_kg_m2
            own = steel * thickness * chord**3 / 12.0 * length / 2.0
        ratio = 1.0 / np.sqrt(1.0 + shape @ matrix @ shape / own)
        assert ratio == pytest.approx(water / air, rel=tolerance)


@pytest.mark.parametrize("change, message", [
    ({"density_kg_m3": -1.0}, "density"),
    ({"span_m": [0.0]}, "span_m"),
    ({"span_m": [0.0, 2.0, 1.0]}, "span_m"),
    ({"chord_m": [1.0, 1.0]}, "chord_m must hold"),
    ({"chord_m": [1.0, 0.0, 1.0]}, "chord_m must be > 0"),
    ({"chord_m": [0.0, 0.0, 0.0]}, "chord_m must be > 0"),
    ({"thickness_ratio": [0.2, 0.2]}, "thickness_ratio"),
    ({"thickness_ratio": [1.1, 0.2, 0.2]}, "thickness_ratio"),
    ({"thickness_ratio": [np.nan, 0.2, 0.2]}, "thickness_ratio"),
    ({"thickness_ratio": -0.1}, "thickness_ratio"),
    ({"rows": 1}, "rows must be"),
    ({"columns": 2}, "columns at least 3"),
])
def test_inputs_out_of_range_are_refused(change, message):
    good = {"density_kg_m3": 1000.0, "span_m": [0.0, 1.0, 2.0], "chord_m": [1.0, 1.0, 1.0], "thickness_ratio": 0.2}
    with pytest.raises(ValueError, match=message):
        bem.finite_plate_added_mass(**(good | change))


def test_the_thickness_is_required():
    with pytest.raises(TypeError, match="thickness_ratio"):
        bem.finite_plate_added_mass(1000.0, [0.0, 5.0], [1.0, 1.0])


@pytest.mark.parametrize("shape", [np.ones(5), np.zeros(48), np.full(48, np.nan)])
def test_a_shape_that_does_not_fit_is_refused(shape):
    with pytest.raises(ValueError, match="shape must hold"):
        bem.finite_plate_added_mass(1000.0, [0.0, 5.0], [1.0, 1.0], thickness_ratio=0.0).heave_factor(shape)
