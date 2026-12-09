# V5 · Polars and chordwise pressure

## Scope

Checks [R5](../r/R5_polars.md) and [R6](../r/R6_pressure.md): the polar tables, their
extrapolation, blending and interpolation, and the chordwise pressure shapes.

## Method

- **Viterna continuity.** (R5.4)–(R5.5) evaluated at a stall point
  ($14°$, $C_l = 1.3$, $C_d = 0.03$) and at $90°$, against (R5.6).
- **Full circle.** A measured-like polar with stall at $12°$ extended to $\pm 180°$:
  strictly increasing angles, $C_l(90°) \approx 0$, $C_d(90°) = C_{d,\max} = 1.29$ for
  $\mathcal A = 10$. The thin-aerofoil polar's lift peak near $10°$ (stall $12°$ from
  $\alpha_0 = -2°$) and its decay.
- **Interpolation.** Two polars at $r = 1$ and 3 m, read at 2 m: the mean.
- **Thin-aerofoil pressure.** The trapezoidal integral of $\Delta C_p$ over the 201
  points against (R6.3), for $c_n = \pm 0.8$; the pressure face at most 1 and a suction
  peak below $-1$.
- **Separated shape.** At $80°$ with $c_n = 1.6$: $C_p = 1$ and $-0.6$. At $-193°$
  (reversed flow) with $c_n = 0.4$: $0.25$ and $-0.15$, from (R6.5).
- **Wiring.** A recording provider shows the solver calls it with each station's
  solved $\alpha$, $\mathit{Re}$ of (R1.13) and $c_n$ of (R6.1); without a viscosity it is
  refused.
- **Parity.** `tests/data/native_polar_parity.json` records the predecessor's Viterna
  extension, thin-aerofoil polar, root-cylinder blend, spanwise interpolation and
  stall-aware pressure.
- **XFOIL.** NACA 0012 at $\mathit{Re} = 3 \times 10^6$, $N_\mathrm{crit} = 9$,
  $\alpha = 5°$: XFOIL 6.99 gives $C_l = 0.5503$.

## Results

| Check | Result |
|---|---|
| Viterna branch at the stall point and at $90°$ | $10^{-12}$ relative; $C_l(90°)$ below $10^{-12}$ |
| Full-circle table | covers $\pm 180°$, increasing; $|C_l(90°)| < 0.05$, $C_d(90°) = 1.29 \pm 0.01$ |
| Thin-aerofoil polar | peak at $10° \pm 0.6°$, then lower; $C_d(90°) > 1$ |
| Interpolation at the mid radius | the mean, exact |
| Thin-aerofoil integral | $0.972\,c_n$ to $10^{-3}$, as (R6.3) predicts ($0.9717$) |
| Separated shape | exact |
| Parity with the predecessor | $10^{-13}$ relative |
| XFOIL NACA 0012 | within 0.5 % of 0.5503 where XFOIL is installed |

## Limits

XFOIL is not installed in CI, so its test is skipped there and runs only where
`XFOIL_PATH` or `PATH` finds it. The XFOIL output parser is tested on a recorded
output. No polar is compared with wind-tunnel data.

## In CI

| Check | Tolerance in the test |
|---|---|
| Viterna continuity | $10^{-12}$ relative (`test_viterna_branch_meets_the_stall_point_and_the_flat_plate`) |
| Full circle; thin polar | as above (`test_viterna_extends_to_full_circle`, `test_stalled_polar_peaks_then_decays`) |
| Interpolation | `pytest.approx` (`test_station_polar_interpolation`) |
| Pressure shapes | $10^{-3}$ relative on the integral; exact on the separated values (`test_stall_aware_cp_shape`) |
| Wiring | `pytest.approx` (`test_load_case_carries_reynolds_and_cp_at_the_solved_alpha`, `test_pressure_needs_viscosity`) |
| Parity | $10^{-13}$ relative (`test_viterna_matches_the_native_extrapolation`, `test_thin_aerofoil_polar_and_cylinder_blend_match_native`, `test_spanwise_interpolation_matches_native`, `test_stall_aware_thin_cp_matches_native`) |
| XFOIL | 0.5 % relative, skipped without XFOIL (`test_xfoil_naca0012_lift`); parser (`test_xfoil_parser`) |

All in `tests/test_polars_and_pressure.py`.
