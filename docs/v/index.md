# V · Validation

The V manual is the evidence that bem computes what the [R manual](../r/index.md)
derives. Each V document evaluates the code against a closed form, a published result
or an independent computation, states the error measured, and names the test that
keeps the check in CI. Each R document links to the V document that checks it, and
each V document links back.

## Documents

| Key | Title | Checks | R | Tests |
|---|---|---|---|---|
| [V1](V1_station_checks.md) | Single stations | Zero-lift closed form, parked and free-stream loads, the blade frame under pitch, regression stations, iteration history | [R1](../r/R1_station_balance.md) | `test_aerodynamic_load_case.py`, `test_rotor_states.py`, `test_convergence_history.py` |
| [V2](V2_glauert_rotor.md) | The Glauert optimum rotor | Power coefficient against the published optimum, $a = 1/3$, the momentum identity, the residual at every station, Ning against the iteration | [R1](../r/R1_station_balance.md), [R2](../r/R2_ning_residual.md), [R4](../r/R4_rotor_totals.md) | `test_rotor_states.py` |
| [V3](V3_losses.md) | Losses and the high-induction correction | Prandtl's closed form and limits, Buhl's continuity and monotonicity, their effect on solved stations | [R3](../r/R3_losses.md) | `test_losses.py` |
| [V4](V4_native_parity.md) | Parity with the predecessor solver | Thirteen operating states covering every path, station by station and in total | R1–R4 | `test_native_parity.py` |
| [V5](V5_polars_pressure.md) | Polars and chordwise pressure | Viterna continuity and full circle, interpolation and blends, the thin-aerofoil integral, the separated shape, XFOIL | [R5](../r/R5_polars.md), [R6](../r/R6_pressure.md) | `test_polars_and_pressure.py` |
| [V6](V6_water.md) | Water loads | The plate's added mass and inertia from the potential, the edgewise added mass of exact sections, buoyancy from the pressure integral, the margin at the vapour pressure | [R7](../r/R7_water.md) | `test_water.py` |
| [V7](V7_finite_plate.md) | Added mass of a plate of finite span | Exact solutions of elliptic and circular discs, the long plate, convergence, measured tapered plates, measured cantilevers in water | [R8](../r/R8_finite_plate.md) | `test_finite_plate.py` |

No check yet compares a rotor with measured loads or with another BEM code on a
published reference rotor; that is the next validation to add.

```{toctree}
:maxdepth: 1
:caption: V documents

V1_station_checks
V2_glauert_rotor
V3_losses
V4_native_parity
V5_polars_pressure
V6_water
V7_finite_plate
```
