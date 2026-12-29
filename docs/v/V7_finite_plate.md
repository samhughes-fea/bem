# V7 · Added mass of a plate of finite span

## Scope

Checks [R8](../r/R8_finite_plate.md), the added mass of the whole outline as one plate, and
shows how far strip theory ([R7](../r/R7_water.md)) is from it.

## Method and results

### Equations: exact solutions

Potential flow round an elliptic disc is known in closed form {cite:p}`lamb1932`. An
ellipse is a tapered outline with pointed ends.

| Check | Error, 48 × 8 panels |
|---|---|
| Heave of ellipses of span/chord 1, 3 and 5, $4\pi\rho a b^2 / 3E$ | 0.25%, 0.04%, −0.02% |
| Circular disc rocking along the span, $16\rho a^5/45$ | 0.5% |
| The same disc rocking along the chord, from the pitch matrix | −0.2% |
| Circular disc bent as $w = x^2$, $88\rho a^7/525$ | 0.6% |

The last is a bending shape, solved in oblate spheroidal coordinates. A blunt disc is the
hardest case: 96 × 16 panels bring it to 0.35%.

### Numerics

- The middle row of a plate 400 chords long gives (R7.1) and (R7.2) to $10^{-5}$, with 3 columns or 8.
- Plates 10 and 40 chords long: what the ends take off falls as one over the length, and the pitch inertia
  tends to (R7.2).
- Both matrices are symmetric and positive definite.
- On a blade-like outline (7.5 mean chords long, widest at a sixth of its length) the added mass of three bending
  shapes changes by 0.2% or less from 48 × 8 to 96 × 16 panels.
- A second calculation of a tapered outline, with square-cornered panels on a stepped edge and extrapolated to zero size,
  agrees within 0.25% on two bending shapes. It is not in CI.

### Code to code

The frequencies of uniform steel cantilevers 1 to 10 chords long, against the doublet-panel solution of
shell-fem's [Example 49](https://github.com/samhughes-fea/shell-fem/tree/main/examples/49_vibration_in_water).
Strip theory's error in first and second bending comes out as 7.6 and 9.3% at five chords (there 7.6 and 9.4%) and as 4.0 and
4.7% at ten (there 4.0 and 4.8%). Both are potential flow with panels, so this checks the program, not the physics.

### Code to code: thick bodies

An independent solution of the plate, with linear jumps on triangles, agrees with (R8.4). A boundary element solution of the closed
body gives the limits for thick blades in [R8, section 6](../r/R8_finite_plate.md). Both are in
[issue 42](https://github.com/samhughes-fea/bem/issues/42), not in CI. The pitch correction (R8.8) returns (R7.6) on a
long plate and zero over a round root; on a short blade it has no reference to compare with.

### Measurement: tapered plates

Gracey {cite:p}`gracey1941` swung plates of span 4 mean chords in a vacuum tank. His Figure 14 gives
the rolling inertia of a tapered plate over that of the rectangle of the same span and area, read here
from the graph.

| Root/tip chord | Measured | (R8.4) | Strip theory |
|---|---|---|---|
| 2.5 | 0.765 | 0.740 | 0.645 |
| 5 | 0.615 | 0.602 | 0.511 |

### Measurement: cantilevers in water

Lindholm, Kana, Chu and Abramson {cite:p}`lindholm1965` measured steel cantilevers 203.2 mm wide and
4.84 mm thick in air and in water. The ratio of the two frequencies isolates the water. Here it uses the
beam's mode shapes in air.

| Span/chord | Mode | Measured, water/air | (R8.4) | Strip theory |
|---|---|---|---|---|
| 5 | first bending | 0.464 | 0.474 (+2.3%) | 0.438 (−5.5%) |
| 5 | second bending | 0.475 | 0.479 (+0.9%) | 0.438 (−7.8%) |
| 5 | third bending | 0.492 | 0.496 (+0.7%) | 0.438 (−11.0%) |
| 5 | first twist | 0.619 | 0.630 (+1.8%) | 0.623 (+0.6%) |
| 5 | second twist | 0.622 | 0.633 (+1.7%) | 0.623 (+0.1%) |
| 1 | first bending | 0.517 | 0.586 (+13%) | 0.438 (−15%) |
| 1 | first twist | 0.634 | 0.665 (+5.0%) | 0.623 (−1.7%) |

**These values are second-hand.** The 1965 paper is not open; the numbers are those quoted by Wu et al.
(2009) for the square plate and by Yildizdag et al. (2019) for the long one, as collected in shell-fem's Example 49.
Another paper quotes frequencies in air up to 3% lower for the square plate.

On the long plate the bending error falls from between 5 and 11% to between 1 and 2%. On the square plate
(R8.4) is as far above the test as strip theory is below it. Other potential-flow solutions are too, so the
gap is not in the panels. [Issue 43](https://github.com/samhughes-fea/bem/issues/43) traces part of it, and most of the long plate's in bending, to the thickness and square edges of the measured plates, which (R8.4) leaves out; the rest is not explained. A blade is nearer the long plate. In twist, strip theory lands closer to the
test: potential flow lifts every mode 1 to 2% above it, and in twist the strip error happens to cancel that.

## What strip theory costs

$J$ of (R8.6) for the first three bending shapes of a uniform cantilever, and the most the frequency can then be out, $\sqrt J - 1$.

| Outline | $J$ | Largest frequency error |
|---|---|---|
| Uniform, 5 chords | 0.82, 0.80, 0.73 | −9%, −11%, −15% |
| Uniform, 10 chords | 0.90, 0.89, 0.86 | −5%, −6%, −7% |
| Uniform, 20 chords | 0.95, 0.95, 0.93 | −3%, −3%, −3% |
| Blade-like, 7.5 mean chords | 0.95, 0.92, 0.85 | −2%, −4%, −8% |

Taper helps the first mode, because less water moves at a narrow tip.

## Limits

The plate reads low in frequency on a thick blade ([R8, section 6](../r/R8_finite_plate.md)). No blade has been compared with a measurement in water. The measured cantilevers are uniform and thin,
and the measured tapered plates are rigid.

## In CI

All in `tests/test_finite_plate.py`.

| Check | Tolerance in the test |
|---|---|
| Elliptic discs in heave | 0.3% (`test_elliptic_disc_in_heave_is_exact`) |
| Circular disc rocking | 0.5% (`test_circular_disc_rocking_about_either_axis_is_exact`) |
| Circular disc bent | 0.7%, and 0.4% on finer panels (`test_circular_disc_bent_along_the_span_is_exact`) |
| Middle of an endless plate | $10^{-5}$ (`test_the_middle_of_an_endless_plate_is_exact_for_any_number_of_columns`) |
| Ends of a long plate | 5% of what they take off (`test_a_long_plate_tends_to_strip_theory`) |
| Symmetry, sign and convergence | exact; 0.4% (`test_the_matrices_are_symmetric_positive_and_converged_on_a_blade_outline`) |
| Thickness in pitch | $10^{-5}$ on a long plate; exactly zero over a round root (`test_thickness_corrects_pitch_and_leaves_heave`) |
| A chord that jumps, 96 rows | 1% (`test_a_chord_that_jumps_needs_more_rows`) |
| Factors differ between modes | by at least 0.02 and 0.05 (`test_each_mode_has_its_own_factor`) |
| Measured tapered plates | 4% (`test_measured_inertia_of_tapered_plates`) |
| Measured cantilevers | 3.5% on the long plate, 15% on the square one (`test_measured_drop_in_frequency_from_air_to_water`) |
| Refused inputs | exact (`test_inputs_out_of_range_are_refused`, `test_a_shape_that_does_not_fit_is_refused`) |
