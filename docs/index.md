# bem

Steady blade-element momentum for one blade: the outer shape, inflow, rotor speed and pitch in, an aerodynamic load case in the kernel's blade frame out, with the section polars and chordwise pressure it uses. It also gives the added mass, buoyancy and cavitation margin of a blade in water. No mesh, no structural stiffness and no rotor assembly.

The documentation follows the suite's shared
[documentation standard](https://github.com/samhughes-fea/repository-guidelines/blob/main/standards/documentation.md):
**U** says how to use the package, **R** derives what it computes, **V** is the
evidence that it computes it correctly, and **D** records how it is developed.

## Start here

- **Loads on a blade:** the [quick start](u/U1_quick_start.md), the station balance
  [R1](r/R1_station_balance.md) and its checks [V1](v/V1_station_checks.md).
- **A difficult operating point** (heavily loaded, yawed, parked): losses and the
  high-induction correction [R3](r/R3_losses.md), Ning's fallback
  [R2](r/R2_ning_residual.md), and the evidence [V2](v/V2_glauert_rotor.md),
  [V3](v/V3_losses.md), [V4](v/V4_native_parity.md).
- **Polars and surface pressure:** [R5](r/R5_polars.md), [R6](r/R6_pressure.md) and
  [V5](v/V5_polars_pressure.md).
- **A blade in water:** [U9](u/U9_water.md), [R7](r/R7_water.md), [R8](r/R8_finite_plate.md), [V6](v/V6_water.md) and [V7](v/V7_finite_plate.md).

How bem fits with the other tools of the suite, and what it must never hold, is
in the shared [repository types](https://github.com/samhughes-fea/repository-guidelines/blob/main/standards/repo-types.md)
and [architecture](https://github.com/samhughes-fea/repository-guidelines/blob/main/standards/architecture.md#across-the-suite)
standards; its layer is its entry in the guidelines'
[`repos.yml`](https://github.com/samhughes-fea/repository-guidelines/blob/main/repos.yml).

```{toctree}
:maxdepth: 2

u/index
r/index
v/index
d/index
```
