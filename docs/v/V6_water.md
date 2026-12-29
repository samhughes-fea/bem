# V6 · Water loads

## Scope

Checks [R7](../r/R7_water.md): the flat plate's added mass and inertia, the buoyancy and
the cavitation margin.

## Method

- **Added mass and inertia.** The integrals of the potential jump in (R7.1) and (R7.2),
  by 40-point Gauss quadrature, for chords of 0.3, 1 and 4.5 m, and the cross term.
- **Thick sections.** The pitch inertia (R7.6) against source panels round ellipses 12 to 100% thick.
- **Buoyancy.** Hydrostatic pressure summed round an ellipse, $1.6 \times 0.3$ m at 12 m
  depth, against (R7.3).
- **Cavitation.** The margin at the $C_p$ that brings the local pressure to the vapour
  pressure, for three speeds and depths; its sign on either side.

## Results

| Check | Result |
|---|---|
| Added mass and added inertia | $10^{-12}$ relative |
| Heave–pitch cross term about mid-chord | zero to $10^{-12} c^3$ |
| Pitch inertia of ellipses 12, 24, 40, 70 and 100% thick | within 1% of the plate's |
| Buoyancy; sideways force | $10^{-10}$ relative; zero to $10^{-9}$ of the buoyancy |
| Margin at the vapour pressure | zero to $10^{-12}$; negative below it, positive when deeper |

## Limits

These are checks of the closed forms. No margin is compared with an observed inception.
The strip coefficients are compared with measured plates in [V7](V7_finite_plate.md).

## In CI

| Check | Tolerance in the test |
|---|---|
| Plate coefficients | $10^{-12}$ relative (`test_plate_coefficients_match_the_surface_potential`) |
| Thick sections in pitch | 1% of the plate's inertia (`test_pitch_inertia_of_a_thick_section_is_the_ellipse_s`) |
| Buoyancy | $10^{-10}$ relative (`test_buoyancy_is_the_pressure_integral_round_the_section`) |
| Cavitation margin | $10^{-12}$ (`test_cavitation_margin_is_zero_when_the_lowest_pressure_is_the_vapour_pressure`) |
| Thickness left out in pitch | warns, and returns the flat plate exactly (`test_pitch_inertia_without_a_thickness_warns_and_stays_the_flat_plate_s`) |
| Shapes and refused inputs | exact (`test_arrays_broadcast_and_scalars_return_floats`, `test_inputs_out_of_range_are_refused`) |

All in `tests/test_water.py`.
