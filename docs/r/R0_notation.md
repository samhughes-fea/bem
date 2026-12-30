# R0 · Notation, abbreviations and bibliography

This document fixes the symbols, units and conventions used by every R document,
expands the abbreviations of all four manuals, and holds the bibliography. A symbol
defined here keeps its meaning everywhere; a document that needs a new symbol adds it
here in the same change.

## Conventions

1. **Units.** SI. Angles are radians in equations and in the solver's polar callable;
   twist, pitch and the Cp providers' angle are given in degrees.
2. **Frames.** The rotor plane: the axial direction along the rotor axis, the in-plane
   direction along the section's motion. The blade frame B of the geometry kernel:
   $X$ flapwise toward the suction side, $Y$ edgewise toward the trailing edge, $Z$
   along the span, pitched with the blade ([U3](../u/U3_blade_frame.md)).
3. **Signs.** Twist $\beta$ is positive when it turns the nose toward the axial inflow;
   pitch $\theta_p$ likewise. The pitching moment is positive nose-up,
   about the point on the chord line that the polar's $C_m$ refers to.
4. **Equations and figures** are numbered within their document and carry its key:
   (R1.4), Figure R1.1.
5. **Citations** are author and year, for example {cite:t}`ning2014`; the entries are
   listed at the end of this document.

## Symbols

| Symbol | Meaning | Unit | Defined in |
|---|---|---|---|
| $r$, $\Delta r$ | Station radius from the rotor axis; width of its annulus | m | [R1](R1_station_balance.md), [R4](R4_rotor_totals.md) |
| $R_h$, $R$ | Hub and tip radius | m | [R3](R3_losses.md) |
| $c$, $\beta$ | Chord and twist of the section | m, rad | R1 |
| $B$ | Number of blades | – | R1 |
| $\Omega$, $\theta_p$ | Rotor speed and collective pitch | rad/s, rad | R1 |
| $\rho$, $\mu$ | Fluid density and dynamic viscosity | kg/m³, Pa·s | R1 |
| $V_x$ | Axial free stream at the station | m/s | (R1.1) |
| $V_t$ | In-plane free stream along the section's motion | m/s | (R1.1) |
| $V_y$ | In-plane inflow $\Omega r + V_t$ | m/s | (R1.1) |
| $a$, $a'$ | Axial and tangential induction factors | – | (R1.1) |
| $\phi$ | Inflow angle, from the rotor plane to the relative wind | rad | (R1.2) |
| $\alpha$ | Angle of attack | rad | (R1.3) |
| $W$ | Relative wind speed | m/s | (R1.2) |
| $C_l, C_d, C_m$ | Section lift, drag and moment coefficients | – | (R1.4) |
| $C_n, C_t$ | Force coefficients normal to and in the rotor plane | – | (R1.5) |
| $L, D, M$ | Lift, drag (N/m) and pitching moment (N·m/m) per unit span | – | (R1.4) |
| $F_n, F_t$ | Normal (thrust) and tangential (driving) force per unit span | N/m | (R1.5) |
| $F_X, F_Y$ | Section force in the blade frame B | N/m | (R1.12) |
| $\sigma$ | Local solidity $Bc/(2\pi r)$ | – | (R1.8) |
| $F$ | Prandtl loss factor ($F = 1$ without loss) | – | [R3](R3_losses.md) |
| $k, k'$ | Ning's axial and tangential loading parameters | – | (R1.9), (R1.11) |
| $\mathcal R(\phi)$ | Ning's residual | – | [R2](R2_ning_residual.md) |
| $T, Q, P$ | Rotor thrust, torque and power | N, N·m, W | [R4](R4_rotor_totals.md) |
| $C_T, C_P$ | Thrust and power coefficients | – | (R4.5) |
| $\bar V$ | Disc-averaged axial free stream | m/s | (R4.4) |
| $C_{d,\max}$, $\mathcal A$ | Viterna's maximum drag and the aspect ratio it is built from | – | [R5](R5_polars.md) |
| $C_p$, $\Delta C_p$ | Pressure coefficient and its jump across the chord | – | [R6](R6_pressure.md) |
| $c_n$ | Chord-normal force coefficient $C_l\cos\alpha + C_d\sin\alpha$ | – | (R6.1) |
| $\mathit{Re}$ | Section Reynolds number $\rho W c/\mu$ | – | (R1.13) |
| $b$ | Half chord $c/2$ in the added mass | m | [R7](R7_water.md) |
| $m_a$, $I_a$ | Added mass and added pitch inertia per unit span | kg/m, kg·m²/m | (R7.1), (R7.2) |
| $A$, $q_b$ | Displaced area and buoyancy per unit span | m², N/m | (R7.3) |
| $g$, $h$ | Gravity and depth below the free surface | m/s², m | (R7.4) |
| $p_s$, $p_v$ | Pressure at the free surface and vapour pressure | Pa | (R7.4) |
| $w$, $\mu$ (in R8) | Normal velocity of the plate; its potential jump. In R1 $\mu$ is the viscosity | m/s, m²/s | [R8](R8_finite_plate.md) |
| $\tau$ | Thickness of the section over its chord | – | (R7.6) |
| $m_e$, $\phi$, $C$ | Edgewise added mass per unit span, the velocity potential for unit speed along the chord and the section's outline | kg/m, m, – | (R7.7), (R7.8) |
| $\mathbf M$, $J$ | Added mass matrix over rows along the span; added mass of a shape over that of strip theory | kg, – | (R8.4), (R8.6) |
| $\sigma$ (in R7) | Cavitation number; in R1 and R2 it is the solidity | – | (R7.4) |

## Abbreviations

| Abbreviation | Meaning |
|---|---|
| BEM | Blade-element momentum |
| CFD | Computational fluid dynamics |
| RM1 | The US Department of Energy Reference Model 1 tidal turbine, a public reference design |
| TSR | Tip-speed ratio $\Omega R / V_x$ |
| XFOIL | Drela's viscous–inviscid aerofoil analysis code |
| U, R, V, D | The use, reference, validation and development manuals |

## Bibliography

```{bibliography}
:all:
```
