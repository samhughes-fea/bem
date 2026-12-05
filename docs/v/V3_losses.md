# V3 · Losses and the high-induction correction

## Scope

Checks [R3](../r/R3_losses.md): Prandtl's factor (R3.1)–(R3.3), Buhl's correction
(R3.4)–(R3.5), and their effect on solved stations.

## Method

- **Prandtl.** (R3.1)–(R3.3) evaluated by hand at $r = 10$ m, $\phi = 0.3$, $B = 3$,
  $R_h = 2$ m, $R = 20$ m; the limits $\phi \to 0$ ($F = 1$), $r = R$ with the tip term
  only and $r = R_h$ with the hub term only ($F = 0$).
- **Buhl.** At the switch $k = 2/3$ with $F = 1$ the corrected branch must give
  $a = 0.4$, the classical value, and just above it the same to $10^{-6}$; below the
  switch it is the classical $k/(1+k)$; above it, it must differ from the classical
  value, exceed 0.4 and rise with $k$.
- **Solved stations.** A two-station rotor with and without Prandtl loss; a heavily
  loaded inboard station with Prandtl and with Prandtl and Buhl.

## Results

| Check | Result |
|---|---|
| Prandtl factor against the hand value | to `pytest.approx` default ($10^{-6}$ relative) |
| Limits $\phi \to 0$, tip, hub | 1, 0, 0 |
| Buhl at the switch and just above | 0.4, and 0.4 to $10^{-6}$ |
| Buhl below the switch | $k/(1+k)$ |
| Buhl above the switch | above 0.4, differs from classical, increasing over $k = 0.7, 1, 2, 5$ |
| Prandtl on a solved rotor | $F$ smaller at the outer station, both below 1; outer drag reduced |
| Buhl on a loaded station ($a > 0.4$ under Prandtl alone) | $a$ changes; $F$ unchanged |
| Default model | $F = 1$ at every station |

## Limits

These check the formulas and their wiring. Whether Prandtl and Buhl are accurate for a
given rotor is a question for measured data, which no test here has.

## In CI

| Check | Tolerance in the test |
|---|---|
| Prandtl closed form and limits | `pytest.approx` (`test_prandtl_factor_matches_the_closed_form`) |
| Buhl continuity and monotonicity | `pytest.approx`; $10^{-6}$ absolute (`test_buhl_meets_momentum_at_the_switch_and_rises_above_it`) |
| Effect on stations | inequalities (`test_prandtl_reduces_the_tip_loss_factor_and_the_induction`, `test_buhl_changes_a_high_induction_station`) |
| Default and refusals | exact (`test_default_annular_solve_keeps_a_loss_factor_of_one`, `test_prandtl_without_hub_and_tip_is_refused`, `test_unknown_loss_model_is_refused`, `test_hub_and_tip_must_cover_the_stations`) |

All in `tests/test_losses.py`.
