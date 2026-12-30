# bem

[![tests](https://github.com/samhughes-fea/bem/actions/workflows/tests.yml/badge.svg?branch=main)](https://github.com/samhughes-fea/bem/actions/workflows/tests.yml)
[![CodeQL](https://github.com/samhughes-fea/bem/actions/workflows/codeql.yml/badge.svg?branch=main)](https://github.com/samhughes-fea/bem/actions/workflows/codeql.yml)
[![docs](https://github.com/samhughes-fea/bem/actions/workflows/docs.yml/badge.svg?branch=main)](https://samhughes-fea.github.io/bem/)
[![docs audit](https://github.com/samhughes-fea/bem/actions/workflows/doc-audit.yml/badge.svg?branch=main)](https://github.com/samhughes-fea/bem/actions/workflows/doc-audit.yml)
[![release](https://img.shields.io/github/v/tag/samhughes-fea/bem?label=release&sort=semver)](https://github.com/samhughes-fea/bem/releases)
[![python](https://img.shields.io/python/required-version-toml?tomlFilePath=https://raw.githubusercontent.com/samhughes-fea/bem/main/pyproject.toml)](pyproject.toml)
[![licence](https://img.shields.io/github/license/samhughes-fea/bem?label=licence)](LICENSE)
[![Ruff](https://img.shields.io/endpoint?url=https://raw.githubusercontent.com/astral-sh/ruff/main/assets/badge/v2.json)](https://github.com/astral-sh/ruff)

Steady fluid loads on one blade: blade-element momentum, section polars, chordwise
pressure, and the added mass, buoyancy and cavitation margin of a blade in water.

**Documentation: <https://samhughes-fea.github.io/bem/>** (use and development
manuals, and the API reference). What belongs here: [SCOPE.md](SCOPE.md); rules for
changing it: [AGENTS.md](AGENTS.md) and [CONTRIBUTING.md](CONTRIBUTING.md).

## Contract

The input is the outer shape along the span — chord, twist and aerofoil — together with the inflow, the rotor speed and the pitch.

The output is an aerodynamic load case: distributed lift, drag and pitch moment in the blade frame, with the operating point recorded on the case.

This is blade-element momentum, with the section polars and chordwise pressure it uses. There is no mesh, no structural stiffness and no rotor assembly. Shell meshes, the anisotropic section model and 1d-fem are not inputs and are not imported. Chord, twist and aerofoil are passed in as spanwise tables, so implicit-geometry-kernel is not a dependency.

## Blade frame

Forces are reported in the blade frame B of [implicit-geometry-kernel](https://github.com/samhughes-fea/implicit-geometry-kernel), which defines the frames for every tool in the suite: `X` flapwise toward the suction side, `Y` edgewise from leading edge to trailing edge, `Z` along the span from root to tip, right-handed. B is pitched with the blade. bem has no blade root, so the span coordinate is `r`, the distance from the rotor axis in metres (along `Z`).

Axial inflow lies along `+X`: the freestream meets the pressure side. Positive rotor speed moves the section nose-first, so the relative wind from rotation lies along `+Y`.

Positive twist and positive pitch rotate the nose toward the axial inflow, the same sense as the kernel's twist. Both are subtracted from the inflow angle. Pitch also rotates B about the span, turning `+Y` toward `+X`. Twist changes the angle of attack and does not rotate the frame the forces are reported in.

Lift and drag are the section forces perpendicular to and along the relative wind. The load case reports those magnitudes and their resultant in B: `force_X_n_per_m` (flapwise) and `force_Y_n_per_m` (edgewise). Pitch moment is per unit span, positive nose-up (a moment about `+Z`, turning the leading edge toward the suction side), and is `0.5 ρ W² c² Cm` from the polar.

The force acts at, and the moment is about, the point on the chord line that the polar's `Cm` refers to. State it with `OuterShape(reference_chord_fraction=...)`: the distance from the leading edge over the chord, one value per station. In a windIO file it is each aerofoil's `aerodynamic_center`. The load case carries the same values beside the moment, and no load changes. Left out, it stays `None` on the load case: bem does not assume a quarter chord. Polars that are blended or interpolated must share one point, because bem does not move a `Cm`. `xfoil_polar` gives `Cm` about 0.25.

Before B, the blade frame was labelled in the kernel's Cartesian order: `z_m`, and `x` along the chord, `y` to the suction side. `z_m` on the outer shape and the load case, and `force_x_n_per_m` and `force_y_n_per_m` on the load case, still read as deprecated aliases of `r_m`, `force_Y_n_per_m` and `force_X_n_per_m`. The outer shape is built with `r_m=`.

The default balance is the steady annular momentum solution, with no tip loss, hub loss or turbulent-wake correction. `loss_model="prandtl"` applies Prandtl tip and hub loss. `loss_model="prandtl_buhl"` applies that loss and Buhl's high-induction correction. Neither is the default. Those variants need `hub_radius_m` and `tip_radius_m` on the outer shape. The loss factor at each station is stored on the load case.

## Rotor states

Each station takes one of three paths.

* **Parked.** Zero rotor speed is a parked rotor. There is no induction: the section sees the free stream in its own plane, `φ = atan2(axial, in-plane)`, which is 90° for purely axial inflow.
* **Free stream.** A rotating station whose axial or in-plane inflow is not positive (yaw whose in-plane part exceeds `Ω r` near the root) is outside the annular momentum domain. It takes the same free-stream load and is flagged in `free_stream`.
* **Annular balance.** Every other station is solved by the half-step iteration on `(a, a')`. A stationary point is accepted only if it solves Ning's BEM residual with `0 < φ < π/2`. The iteration can settle on `a = 1` (`φ = 0`) or `a' = -1`, which are not solutions.

By default a station whose iteration fails raises. `fallback="ning"` instead solves it with Ning's guaranteed-convergence residual in the inflow angle (Ning 2014, *Wind Energy* 17, 1327–1345): the windmill root with the lowest induction, or the propeller-brake root (`φ < 0`) when there is no windmill root. Those stations are flagged in `used_fallback`.

## Sheared and yawed inflow

`OperatingPoint(station_inflow=StationInflow(axial_m_s, tangential_m_s))` gives the free stream at each station: the axial component (a sheared current or wind profile, wave orbital velocity) and the in-plane component along the direction of rotation, positive where it adds to `Ω r` (yaw at the loaded blade's azimuth). `inflow` still carries the density, and its speed is recorded as the reference speed.

## Rotor totals

`rotor_loads(case, outer_shape)` integrates the case over the annuli: thrust `B Σ F_n dr`, torque `B Σ F_t r dr`, power `Q Ω`, and the power and thrust coefficients on the disc `π R_tip²`. It needs `width_m` (the annulus width at each station) and `tip_radius_m` on the outer shape. The coefficients use the disc-averaged axial free stream, weighted by `r dr`. Under sheared or yawed inflow the totals are the rotor as if every blade stood at the solved blade's azimuth.

`normal_force_n_per_m` and `tangential_force_n_per_m` on the load case are the section resultant in the rotor plane, per blade: along the rotor axis (`L cos φ + D sin φ`) and in the plane of rotation (`L sin φ − D cos φ`).

`operating_point` stores the inflow, rotor speed, pitch and blade count. Inflow angle, angle of attack, induction, the loss factor and the induction iteration history are stored at each station. Each station history is `(n_iterations, 3)`: axial induction, tangential induction and residual. The pitching moment is taken from the polar's `Cm`.

## Polars and chordwise pressure

`Polar` is a table of `Cl`, `Cd` and `Cm` against angle of attack in radians. `ViternaExtrapolator` extends a polar to ±180° (Viterna–Corrigan to 90°, flat plate beyond). `Polar.cylinder()` is the circular root section and `Polar.blended` blends two tables, for example across the root transition. `StationPolars` holds polars at radii and interpolates the coefficients linearly in radius; `section_polar({label: radius})` gives the `(aerofoil, alpha)` callable the solver takes. `thin_aerofoil_polar()` is an analytic polar with Viterna stall for tests and studies without XFOIL.

XFOIL is optional. `XfoilAnalysis` runs alpha sweeps and Cp distributions on unit-chord section coordinates the caller supplies (leading edge at the origin, upper trailing edge to lower trailing edge), with a JSON cache. `xfoil_polar` turns a sweep into a Viterna-extended `Polar`. bem never builds section geometry: the coordinates come from the caller.

`aerodynamic_load_case(..., pressure=provider)` stores on the load case the chordwise Cp of each station at its solved angle of attack and Reynolds number (`ρ W c / μ`, which needs `Inflow(dynamic_viscosity_pa_s=...)`). Providers are `XfoilCpProvider` (XFOIL on the caller's coordinates, keyed by aerofoil label), `ThinAerofoilCpProvider` (thin-aerofoil loading that integrates to `cn`) and `StallAwareCpProvider` (a separated flat-plate shape beyond stall). The curves have no mesh: mapping them onto a surface belongs to the caller.

`tests/test_polars_and_pressure.py` checks Viterna, the cylinder blend, spanwise interpolation and the Cp shapes against values recorded from the code the orchestrator used to carry.

## Water loads

These functions give what a blade in water carries. All but the last work station by station: they take numbers or arrays, and the caller supplies the chord, displaced area, density, depth and pressures.

* `plate_added_mass_per_length(ρ, c)` is `ρ π (c/2)²`, the added mass of a flat plate moving normal to its chord. It acts at the mid-chord.
* `plate_added_inertia_per_length(ρ, c, τ)` is `ρ π (c/2)⁴ (1 − τ²)² / 8`, the added pitch inertia about the mid-chord of a section with thickness ratio `τ`. Pass 0 for a flat plate, which is too heavy for a thick section: 13% at 24% thickness, 42% at 40%. Leaving `τ` out still gives the flat plate, with a warning; it is required from 0.5.0.
* `edgewise_added_mass_per_length(ρ, c, outline)` is the added mass of the section moving along its chord, from the points `(x, y)` round its real shape. On a light hollow blade it lowers the edgewise frequencies a lot. Call it once per station where the section changes.
* `buoyancy_per_length(ρ, A, g)` is `ρ A g`, against gravity, through the centroid of the displaced area.
* `cavitation_margin(cp_min, relative_speed, depth, ...)` is the cavitation number plus the lowest pressure coefficient. A negative margin means cavitation.

```python
import numpy as np
from bem import cavitation_margin, plate_added_mass_per_length

mass = plate_added_mass_per_length(1025.0, np.array([1.6, 1.1, 0.7]))  # kg/m at three stations
margin = cavitation_margin(
    cp_min=np.array([-1.2, -1.5, -1.8]),
    relative_speed_m_s=np.array([4.0, 7.0, 10.0]),
    depth_m=np.array([28.0, 25.0, 22.0]),
    density_kg_m3=1025.0, vapour_pressure_pa=1700.0, surface_pressure_pa=101325.0, gravity_m_s2=9.81,
)
```

For the edgewise added mass, give the outline in any unit, with `x` along the chord. Take 100 points or more, closer together at both edges. The outline must span the whole chord and have its twist removed; one that crosses itself is refused. On a twisted blade use it with `finite_plate_added_mass` (below) for the flapwise motion, because the strip coefficients give wrong mode shapes there.

```python
from bem import edgewise_added_mass_per_length

turn = np.linspace(0.0, 2.0 * np.pi, 201)
outline = np.column_stack([np.cos(turn), 0.24 * np.sin(turn)])  # an ellipse 24% thick; use the section's own points
edgewise = edgewise_added_mass_per_length(1025.0, 1.1, outline)  # kg/m
```

The added mass is potential flow, not a measured coefficient. Putting these numbers on beam or shell elements belongs to the structural models.

`plate_added_mass_per_length` treats each strip as part of an endless plate. That counts too much water in bending: a steel plate five chords long comes out 8% low in its first bending frequency and 12% low in its third. `finite_plate_added_mass` is the option that lets the water flow along the span and round the tips:

```python
from bem import finite_plate_added_mass

plate = finite_plate_added_mass(1025.0, span_m=[0.0, 2.0, 10.0], chord_m=[1.6, 1.6, 0.7],
                                thickness_ratio=[0.4, 0.4, 0.18])
shape = (plate.span_m / 10.0) ** 2      # normal displacement of the mid-chord where the plate asks for it
force = plate.heave_kg @ shape          # inertia force on each row for that acceleration, N
factor = plate.heave_factor(shape)      # added mass in this shape over strip theory's
```

* `heave_kg` and `pitch_kg_m2` are symmetric matrices between the rows at `span_m`. One pair serves every mode. A structural model with shape functions `N` at `span_m` adds `N.T @ heave_kg @ N` to its mass matrix.
* `heave_factor` is for a model that takes only a mass per unit length. Scale `plate_added_mass_per_length` by it and solve once per bending mode, because each mode has its own factor.
* `thickness_ratio`, one value or one per station, is required. It corrects `pitch_kg_m2` and leaves `heave_kg` as it is. Pass 0 for a flat plate.
* Use it on smooth outlines at least five chords long. On a real thick blade the first four bending frequencies come out 1 to 2% low. Twist and sweep hardly matter. R8 in the [manual](https://samhughes-fea.github.io/bem/) has the limits, and V7 holds the comparison with measurements.

## Public API

```python
from bem import Inflow, OperatingPoint, OuterShape, aerodynamic_load_case

outer = OuterShape(
    r_m=(10.0, 20.0),
    chord_m=(1.5, 1.5),
    twist_deg=(0.0, 0.0),
    aerofoil=("plate", "plate"),
)
point = OperatingPoint(
    inflow=Inflow(speed_m_s=8.0, density_kg_m3=1.25),
    rotor_speed_rad_s=1.2,
    pitch_deg=0.0,
    n_blades=3,
)

def polar(aerofoil: str, alpha_rad: float) -> tuple[float, float, float]:
    return 0.0, 0.04, 0.02  # Cl, Cd, Cm; Cm is positive nose-up

case = aerodynamic_load_case(outer, point, polar)
# labelled variant: Prandtl tip and hub loss and Buhl's correction
# case = aerodynamic_load_case(outer, point, polar, loss_model="prandtl_buhl")
# Ning's fallback instead of an error where the iteration fails
# case = aerodynamic_load_case(outer, point, polar, fallback="ning")
```

`tests/test_native_parity.py` checks the solver against the BEM the orchestrator used to carry, on uniform, pitched, sheared and yawed inflow, parked rotors, heavily loaded stations and the propeller-brake state. Station loads and rotor totals agree to a relative 1e-7.

A polar may use `alpha_rad`. `Cm` is about the point that `reference_chord_fraction` states. The solver does not replace it with zero.

## Licence

MIT, see [LICENSE](LICENSE).
