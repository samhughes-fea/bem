# Scope

**Type: tool** ([repository types](https://github.com/samhughes-fea/repository-guidelines/blob/main/standards/repo-types.md)),
layer 1 of the suite: it imports no other tool.

`bem` is steady blade-element momentum for one blade: the outer shape, inflow,
rotor speed and pitch in, an aerodynamic load case out.

## In scope

- The annular momentum balance at each station, with Ning's guaranteed-convergence
  fallback, parked and free-stream stations.
- Tip and hub loss and the high-induction correction.
- Sheared and yawed inflow, given per station.
- Rotor totals: thrust, torque, power and their coefficients.
- Section polars: tables, Viterna extrapolation, the cylinder and blends, spanwise
  interpolation, and XFOIL sweeps on coordinates the caller supplies.
- Chordwise pressure at each station's solved angle of attack.

## Out of scope

| Topic | Where it belongs |
| --- | --- |
| Blade geometry, section coordinates and frames | [implicit-geometry-kernel](https://github.com/samhughes-fea/implicit-geometry-kernel) |
| Structural models, sections and modes | [shell-fem](https://github.com/samhughes-fea/shell-fem), [anisotropic-section-model](https://github.com/samhughes-fea/anisotropic-section-model), [1d-fem](https://github.com/samhughes-fea/1d-fem) |
| Rotor assembly and modal response | [rotor-dynamics](https://github.com/samhughes-fea/rotor-dynamics) |
| Unsteady aerodynamics, wake models and CFD | not planned |
| Load cases for one design campaign | the orchestrator |
