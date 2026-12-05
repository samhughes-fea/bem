# V4 · Parity with the predecessor solver

## Scope

Checks [R1](../r/R1_station_balance.md)–[R4](../r/R4_rotor_totals.md) together: bem
reproduces the BEM solver it replaced, which the orchestrator carried before the
suite was split into tools, on every path through the solver.

## Method

`tests/data/native_bem_parity.json` records the predecessor's results (relaxation 0.3,
tolerance $10^{-10}$, Ning's fallback) on one twelve-station, three-blade rotor
($R_h = 2.5$ m, $R = 13$ m) with a tabulated stalled polar (the thin-aerofoil polar of
[R5](../r/R5_polars.md) with Viterna post-stall), in thirteen states:

| State | Loss model | Path exercised |
|---|---|---|
| uniform rated; uniform pitched | Prandtl and Buhl | annular balance; pitch |
| sheared; yawed | Prandtl and Buhl | station inflow |
| yaw reverses the root | Prandtl and Buhl | four free-stream stations |
| parked axial; parked yawed | Prandtl and Buhl | parked rotor |
| high TSR | none, Prandtl, Prandtl and Buhl | heavy loading |
| very high TSR | none, Prandtl and Buhl | Ning's fallback at nine stations |
| propeller brake | none | Ning's brake residual at all twelve stations |

bem solves each state with the same inputs and is compared station by station
(inflow angle, angle of attack, inductions, relative speed, polar coefficients,
$F_n$, $F_t$, the free-stream flags) and in total (thrust, torque, power, $C_P$, $C_T$).
The two solvers use different relaxations and tolerances, so agreement shows that
both reach the same root, not that they share an implementation.

## Results

| Quantity | Largest relative difference over all states |
|---|---|
| Axial induction | $1.3 \times 10^{-9}$ |
| Inflow angle | $9 \times 10^{-10}$ |
| $F_n$ | $1.7 \times 10^{-9}$ |
| Thrust | $6 \times 10^{-10}$ |
| $C_P$ | $5 \times 10^{-11}$ |
| Free-stream flags | identical |

## Limits

Parity is with a solver of the same theory; it guards against regression and shows the
move between repositories changed nothing. It is not an independent validation of the
theory, which [V2](V2_glauert_rotor.md) provides for the ideal rotor.

## In CI

| Check | Tolerance in the test |
|---|---|
| Station state and loads | $10^{-7}$ relative, $10^{-9}$ absolute (scaled for forces) (`test_station_state_and_loads_match_the_native_solver`) |
| Rotor totals | $10^{-7}$ relative (`test_rotor_totals_match_the_native_solver`) |
| Every path is exercised | fallback, free stream, propeller brake and parked present (`test_the_cases_cover_every_path`) |

All in `tests/test_native_parity.py`.
