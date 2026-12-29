# Architecture

How bem is put together: what each module does, how an outer shape and an operating
point become an aerodynamic load case, and the rules that keep its imports pointing
down. Scope (what belongs here at all) is in
[SCOPE.md](https://github.com/samhughes-fea/bem/blob/main/SCOPE.md); the reasons behind
the big choices are in [docs/decisions/](docs/decisions/README.md).

## Data flow

```mermaid
flowchart LR
    S[OuterShape<br/>radius, chord, twist, aerofoil names] --> L[aerodynamic_load_case]
    O[OperatingPoint<br/>inflow, rotor speed, pitch, blades] --> L
    P[SectionPolar<br/>tables, Viterna, XFOIL] --> L
    L -->|each station| N[annular balance<br/>losses, Ning fallback]
    N --> C[AerodynamicLoadCase<br/>section forces in B, induction, Cp]
    C --> R[rotor_loads<br/>thrust, torque, power]
```

1. **Inputs.** `OuterShape` holds the blade's stations (radius, chord, twist and the
   aerofoil name at each); `OperatingPoint` holds the `Inflow`, rotor speed, pitch,
   blade count and, for sheared or yawed inflow, a `StationInflow`.
2. **Polars.** The `SectionPolar` callable gives lift, drag and moment for an aerofoil
   and angle of attack. `Polar` tables come from the caller, from
   `thin_aerofoil_polar` or from XFOIL (`xfoil_polar`); `ViternaExtrapolator` extends
   them past stall and `StationPolars` interpolates them along the span.
3. **Solve.** `aerodynamic_load_case` solves each station: free stream for a parked
   rotor or a station outside the momentum domain, otherwise the annular momentum
   balance with an optional Prandtl and Buhl loss model (`losses`) and, with
   `fallback="ning"`, Ning's guaranteed-convergence residual (`ning`).
4. **Out.** `AerodynamicLoadCase` holds the section forces in the geometry kernel's
   blade frame B, the induction and its history, and the chordwise pressure from a
   `CpProvider` (`pressure`). `rotor_loads` sums one blade's case into rotor totals.

## Modules

Bottom layer first. Each module imports only modules above it in this table; the
layers are `finite_plate`, `losses`, `polars`, `stage_log`, `water` (0) < `ning`, `xfoil` (1) < `pressure` (2) <
`load` (3) < `rotor` (4).

| Module | Role | Depends on |
|--------|------|------------|
| `finite_plate` | Added mass of the blade's outline as one plate of finite span, by vortex rings. | — |
| `losses` | Prandtl tip and hub loss, Buhl's high-induction correction. | — |
| `stage_log` | Wall-clock stage reports on one shared logger. | — |
| `water` | Added mass, buoyancy and the cavitation margin per station: closed forms on the caller's numbers, and panels round the caller's outline for the edgewise added mass. | — |
| `ning` | Ning's guaranteed-convergence residual for one station. | `losses` |
| `polars` | `Polar`, Viterna extrapolation, spanwise interpolation, the thin-aerofoil polar. | — (names `load.SectionPolar` for type checking only) |
| `xfoil` | The XFOIL driver: scripts, runs, parsing, caching. | `polars` |
| `pressure` | Chordwise pressure: `CpCurve` and the `CpProvider` family. | `xfoil` |
| `load` | The inputs, `aerodynamic_load_case` and `AerodynamicLoadCase`. | `losses`, `ning`, `pressure`, `stage_log` |
| `rotor` | Rotor totals from one blade's load case. | `load` |

The package's `__init__.py` re-exports every public name (its `__all__`); import from
`bem`, not from a module.

## Layering rules

- Imports point down the table above. The one upward name, `SectionPolar` in
  `polars`, is imported only under `TYPE_CHECKING`.
- `src/` needs NumPy and the standard library only. XFOIL is an external program,
  run as a subprocess when the caller asks for it (`XFOIL_PATH`); nothing needs it at
  import time.
- bem is layer 1 of the suite and imports no other tool. `tests/test_import_boundary.py`
  checks both rules, including imports inside functions.
- Section forces leave in the kernel's blade frame B; no other frame is reported.
  The old names before B are read-only deprecated aliases
  ([stability](docs/u/U8_stability.md)).

## Where to look

| To change | Start in |
|-----------|----------|
| The momentum balance, station paths | `load.py`, `_Station` |
| Loss models | `losses.py` |
| Convergence fallback | `ning.py` |
| Polars and stall extrapolation | `polars.py` |
| XFOIL runs | `xfoil.py` |
| Chordwise pressure | `pressure.py` |
| Rotor totals | `rotor.py` |
| Water loads | `water.py`, `finite_plate.py` |
