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
Areas: `LD` loads (the blade-element momentum iteration), `PL` polars, `LS` losses, `DC` documentation, `PK` packaging and releases.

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
