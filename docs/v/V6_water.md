# V6 · Water loads

## Scope

Checks [R7](../r/R7_water.md): the flat plate's added mass and inertia, the added mass along the chord, the buoyancy and
the cavitation margin.

## Method

- **Added mass and inertia.** The integrals of the potential jump in (R7.1) and (R7.2),
  by 40-point Gauss quadrature, for chords of 0.3, 1 and 4.5 m, and the cross term.
- **Thick sections.** The pitch inertia (R7.6) against source panels round ellipses 12 to 100% thick.
- **Motion along the chord.** (R7.8) against exact values: ellipses 6 to 100% thick, $\rho\pi(\tau b)^2$; a square of
  half side 1, $4.754\rho$ {cite:p}`newman1977`; and Joukowski aerofoils $z = s + 1/s$ from a circle of radius $R$, for which the
  conformal map gives $\rho\,[2\pi(R^2 - 1) - A]$ with $A$ the section's area. The aerofoils are 12 to 22% thick, symmetric and
  cambered, with sharp trailing edges.
- **The edgewise added mass against other codes.** Not in CI, from the independent check in
  [issue 49](https://github.com/samhughes-fea/bem/issues/49): numerical conformal mapping of nine sections of a public blade, and
  a boundary element solution of that whole blade ([R7](../r/R7_water.md), section 6).
- **Outlines that cross themselves.** Swapped points, crossed surfaces, points sorted by $x$ and a single point through the other surface.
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
| Edgewise added mass, 100 points: ellipses; aerofoils; square | 0.02%; 0.04% symmetric, 0.2% cambered; 0.2% |
| The same with 200 points | 0.005%; 0.01%, 0.04%; 0.06% |
| Edgewise added mass against conformal mapping | within 0.05% on eight sections; the ninth is round and exact |
| Outlines that cross themselves | all refused, in either direction |
| Buoyancy; sideways force | $10^{-10}$ relative; zero to $10^{-9}$ of the buoyancy |
| Margin at the vapour pressure | zero to $10^{-12}$; negative below it, positive when deeper |

## Limits

By kind, these are checks of the equations and the numerics, and code to code for the conformal mapping and the whole blade. None is a validation:
the edgewise added mass is not compared with a measurement. No margin is compared with an observed inception.
The strip coefficients are compared with measured plates in [V7](V7_finite_plate.md).

## In CI

| Check | Tolerance in the test |
|---|---|
| Plate coefficients | $10^{-12}$ relative (`test_plate_coefficients_match_the_surface_potential`) |
| Thick sections in pitch | 1% of the plate's inertia (`test_pitch_inertia_of_a_thick_section_is_the_ellipse_s`) |
| Edgewise added mass of ellipses | 0.1% (`test_edgewise_added_mass_of_an_ellipse_is_exact`) |
| Edgewise added mass of aerofoils | 0.3%, and at least halved by twice the points (`test_edgewise_added_mass_of_an_aerofoil_is_exact`) |
| Edgewise added mass of a square | 0.5% (`test_edgewise_added_mass_of_a_square_is_exact`) |
| Order, direction, closure and scale of the outline | $10^{-9}$ (`test_edgewise_added_mass_does_not_depend_on_how_the_outline_is_written`) |
| Outlines that cross themselves; sound ones | refused; not refused (`test_an_outline_that_crosses_itself_is_refused`, `test_sound_outlines_are_not_refused`) |
| Buoyancy | $10^{-10}$ relative (`test_buoyancy_is_the_pressure_integral_round_the_section`) |
| Cavitation margin | $10^{-12}$ (`test_cavitation_margin_is_zero_when_the_lowest_pressure_is_the_vapour_pressure`) |
| Thickness left out in pitch | warns, and returns the flat plate exactly (`test_pitch_inertia_without_a_thickness_warns_and_stays_the_flat_plate_s`) |
| Shapes and refused inputs | exact (`test_arrays_broadcast_and_scalars_return_floats`, `test_inputs_out_of_range_are_refused`, `test_an_outline_that_is_no_section_is_refused`) |

All in `tests/test_water.py`.
