# Scope

**Type: tool** ([repository types](https://github.com/samhughes-fea/repository-guidelines/blob/main/standards/repo-types.md)),
layer 1 of the suite: it imports no other tool.

`bem` is the steady fluid loads on one blade, in air or water, without a mesh. Its core
is blade-element momentum: the outer shape, inflow, rotor speed and pitch in, an
aerodynamic load case out.

## In scope

- The annular momentum balance at each station, with Ning's guaranteed-convergence
  fallback, parked and free-stream stations.
- Tip and hub loss and the high-induction correction.
- Sheared and yawed inflow, given per station.
- Rotor totals: thrust, torque, power and their coefficients.
- Section polars: tables, Viterna extrapolation, the cylinder and blends, spanwise
  interpolation, and XFOIL sweeps on coordinates the caller supplies.
- Chordwise pressure at each station's solved angle of attack.
- Water loads per station: added mass normal to and along the chord, added pitch inertia,
  buoyancy, and the cavitation margin, from the chord, section outline, displaced area,
  density and depth the caller supplies.
- The added mass of the blade's outline as one flat plate of finite span, as a matrix
  between rows along the span. Its panels are internal: no mesh goes in or out.

## Out of scope

| Topic | Where it belongs |
| --- | --- |
| Blade geometry, section coordinates and frames | [implicit-geometry-kernel](https://github.com/samhughes-fea/implicit-geometry-kernel) |
| Element matrices of the added mass and buoyancy, structural models, sections and modes | [shell-fem](https://github.com/samhughes-fea/shell-fem), [anisotropic-section-model](https://github.com/samhughes-fea/anisotropic-section-model), [1d-fem](https://github.com/samhughes-fea/1d-fem) |
| Rotor assembly and modal response | [rotor-dynamics](https://github.com/samhughes-fea/rotor-dynamics) |
| Water density, depth, waves and current at a site | the orchestrator |
| Unsteady aerodynamics, wake models and CFD | not planned |
| Load cases for one design campaign | the orchestrator |
