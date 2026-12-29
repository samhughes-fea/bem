# R · Reference theory

The R manual derives what bem computes. Each R document states the problem, the
definitions and assumptions, the derivation equation by equation, the algorithm, the
function that implements it, its limits, the V document that checks it and its
references. Equations are numbered by document, (R1.9), and symbols are listed in
[R0](R0_notation.md).

## Documents

| Key | Title | Implemented in | Checked in |
|---|---|---|---|
| [R0](R0_notation.md) | Notation, abbreviations and bibliography | – | – |
| [R1](R1_station_balance.md) | Blade-element momentum at one station | `aerodynamic_load_case` | [V1](../v/V1_station_checks.md), [V2](../v/V2_glauert_rotor.md), [V4](../v/V4_native_parity.md) |
| [R2](R2_ning_residual.md) | Ning's guaranteed-convergence residual | `aerodynamic_load_case(fallback="ning")` | [V2](../v/V2_glauert_rotor.md), [V4](../v/V4_native_parity.md) |
| [R3](R3_losses.md) | Tip and hub loss and the high-induction correction | `aerodynamic_load_case(loss_model=...)` | [V3](../v/V3_losses.md), [V4](../v/V4_native_parity.md) |
| [R4](R4_rotor_totals.md) | Rotor totals | `rotor_loads` | [V2](../v/V2_glauert_rotor.md), [V4](../v/V4_native_parity.md) |
| [R5](R5_polars.md) | Section polars | `Polar`, `ViternaExtrapolator`, `thin_aerofoil_polar`, `StationPolars` | [V5](../v/V5_polars_pressure.md) |
| [R6](R6_pressure.md) | Chordwise pressure | `ThinAerofoilCpProvider`, `StallAwareCpProvider`, `XfoilCpProvider` | [V5](../v/V5_polars_pressure.md) |
| [R7](R7_water.md) | Water loads | `plate_added_mass_per_length`, `plate_added_inertia_per_length`, `edgewise_added_mass_per_length`, `buoyancy_per_length`, `cavitation_margin` | [V6](../v/V6_water.md) |
| [R8](R8_finite_plate.md) | Added mass of a plate of finite span | `finite_plate_added_mass` | [V7](../v/V7_finite_plate.md) |

```{toctree}
:maxdepth: 1
:caption: R documents

R0_notation
R1_station_balance
R2_ning_residual
R3_losses
R4_rotor_totals
R5_polars
R6_pressure
R7_water
R8_finite_plate
```
