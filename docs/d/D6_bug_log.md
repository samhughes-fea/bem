# D6 · Bug log

**Audience: internal.** The curated record of defects, by area, under the shared
[bug log rules](https://github.com/samhughes-fea/repository-guidelines/blob/main/standards/documentation.md#bug-and-feature-logs):
an entry is written when the defect is found (status **Open**, symptom, evidence,
issue), completed in the pull request that fixes it (root cause, fix, the test that
fails before the fix, status **Fixed**), and never deleted. GitHub Issues stays the
live tracker. An intended design change is not a bug. A pull request labelled `bug`
must change this page; the shared `conventional / bug-log` check fails it otherwise.

| ID | Area | Summary | Status | PR | Release |
|---|---|---|---|---|---|
| [LD-001](#ld-001) | loads | Cut-in station at z = 2.35 m stopped with "did not converge" while its residual was still falling | Fixed | #2 | next |
| [LD-002](#ld-002) | loads | Stations from z = 3.55 m on the same cut-in settled on induction (1, −1) and the error did not say so | Fixed | #3 | next |
| [WL-001](#wl-001) | water loads | The added pitch inertia ignores the section's thickness, and R8 said that thickness hardly matters | Fixed as an option; the default is unchanged | #44 | next |
| [WL-002](#wl-002) | water loads | The edgewise added mass took an outline that crosses itself and gave a wrong number without an error | Fixed | #50 | next |

Areas: `LD` loads (the blade-element momentum iteration), `PL` polars, `LS` losses, `WL` water loads, `DC` documentation, `PK` packaging and releases.

The page was added on 2026-12-05. LD-001 and LD-002 are recorded from their pull
requests, which hold the evidence.

## Loads (LD)

### LD-001

**Status:** Fixed in #2 (2026-11-15).

**Symptom.** Cases `2.1@U_in` and `4.1@U_in` (rated rotor speed at cut-in) stopped with
`blade-element momentum did not converge at z = 2.35`.

**Evidence.** At that station the half-step iteration reached the 80-iteration cap with
a residual of 1.04e-12, still falling, approaching an ordinary annular balance (axial
induction 0.23558, tangential −0.002617, inflow angle 0.135 rad).

**Root cause.** The iteration cap (80) was too low for this slow contraction. Further
out, the iteration approached induction (1, −1), where the relative wind vanishes, but
the guard inside the step was evaluated just off that point and did not see it.

**Fix.** `_MAX_ITERATIONS` is 400 in `src/bem/load.py`; the tolerance and the
half-step update are unchanged. The vanished-wind error is checked on the induction
that would be returned. A residual that never settles still raises `did not converge`.

**Verification.** `tests/test_aerodynamic_load_case.py::test_rm1_radius_2_35_m_reaches_the_annular_balance`,
`test_a_cancelled_relative_wind_is_not_accepted`, and
`tests/test_stage_log.py::test_a_station_that_does_not_converge_keeps_its_error`.

### LD-002

**Status:** Fixed in #3 (2026-11-15).

**Symptom.** After LD-001, the same cut-in cases stopped at z = 3.55 m with
`relative velocity vanished`, and the error did not say which induction caused it.

**Evidence.** From 3.55 m outward the iteration settles on induction (1, −1), which
cancels the relative wind.

**Root cause.** The error carried only the radius, so the failing fixed point could not
be read from it.

**Fix.** The `RuntimeError` keeps its message and now carries the axial and tangential
induction and the radius. The station is neither returned as a load nor dropped.

**Verification.** `tests/test_aerodynamic_load_case.py::test_cut_in_at_3_55_m_keeps_the_induction_that_cancelled_the_wind`.

## Water loads (WL)

### WL-001

**Status:** Fixed in #44 as an option (2026-12-29). The owner then decided that the thickness is required (issue 46):
at once in `finite_plate_added_mass`, and from 0.5.0 in the released `plate_added_inertia_per_length`, which warns until then.

**Symptom.** `plate_added_inertia_per_length` (since 0.3.0) and `pitch_kg_m2` of `finite_plate_added_mass`
(unreleased) are too heavy for thick sections: 13% at 24% thickness, 42% at 40%, and a round root should
have none. Twist frequencies in water come out low. R8 said that the plate stands for a thick blade, and gave
the effect of thickness in bending as 0.8 to 3.6%.

**Evidence.** Issue 42. The pitch inertia of an ellipse is the plate's times $(1-\tau^2)^2$; source panels round
ellipses confirm it. A round bar bent in a wave of 5 chords carries 15% less water than the plate gives.

**Root cause.** (R7.2) was derived for a plate and used for blades without a stated limit on thickness. R8 took
the heave coefficient's independence of thickness for pitch as well, and took its bending limits from a body that moves without bending.

**Fix.** Both functions take `thickness_ratio`. R7, R8 and the docstrings state the error without it, and R8 the
error in bending per mode. The error in bending stays as a stated limit.

**Verification.** `tests/test_water.py::test_pitch_inertia_of_a_thick_section_is_the_ellipse_s` and
`tests/test_finite_plate.py::test_thickness_corrects_pitch_and_leaves_heave`.

**Stored results.** None in this repository use the pitch inertia of a thick section.

### WL-002

**Status:** Fixed in #50 (2026-12-29). Never released.

**Symptom.** `edgewise_added_mass_per_length` accepted an outline with points out of order or surfaces that cross, and returned a
wrong number. On a symmetric section 24% thick: 15% too low with two points swapped, 13% too low with the surfaces crossed near
the trailing edge, and 6 to 75% too low with the points sorted by $x$.

**Evidence.** Issue 49, with a script.

**Root cause.** The only check on the shape was that it encloses an area. (R7.7) holds for an outline that goes round the section once.

**Fix.** The outline is refused when the angles its sides subtend at the middle of any side do not sum to $2\pi$, or when two sides
cross. The first alone misses a point that pokes through the other surface by less than half a side. Points that repeat
to round-off are dropped first, so that an outline closed by hand is not refused.

**Verification.** `tests/test_water.py::test_an_outline_that_crosses_itself_is_refused` fails before the fix;
`test_sound_outlines_are_not_refused` guards against refusing too much. Values for sound outlines are unchanged to round-off.

**Stored results.** None: nothing used the function yet.
