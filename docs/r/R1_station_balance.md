# R1 · Blade-element momentum at one station

## 1. Problem

At each radial station of one blade, given the section (chord, twist, aerofoil), the
free stream there, the rotor speed, the pitch and the blade count, find the induced
velocities that make the forces on the blade element equal the momentum lost by the
fluid through its annulus, and report the section forces.

## 2. Definitions and assumptions

1. **Annular independence.** Each annulus $[r - \tfrac12 \Delta r, r + \tfrac12 \Delta r]$
   is in steady momentum balance on its own; no radial flow between annuli.
2. **Steady.** No dynamic inflow, no dynamic stall, no wake memory.
3. The section forces are those of the two-dimensional polar at the local angle of
   attack, supplied by the caller as $(C_l, C_d, C_m)(\alpha)$.
4. The axial induction $a$ slows the axial free stream $V_x$; the tangential induction
   $a'$ adds swirl to the in-plane inflow $V_y = \Omega r + V_t$, which it scales as a
   whole.
5. By default there is no tip or hub loss ($F = 1$) and no high-induction correction;
   [R3](R3_losses.md) adds them.

## 3. Derivation

**Velocity triangle.** The section sees the axial and in-plane components

\begin{equation*}
U_a = V_x (1 - a), \qquad U_t = V_y (1 + a') ,
\tag{R1.1}
\end{equation*}

so the relative wind and the inflow angle, measured from the rotor plane, are

\begin{equation*}
W = \sqrt{U_a^2 + U_t^2}, \qquad \phi = \operatorname{atan2}(U_a, U_t) .
\tag{R1.2}
\end{equation*}

The chord sits at $\beta + \theta_p$ from the rotor plane, so the angle of attack is

\begin{equation*}
\alpha = \phi - (\beta + \theta_p) .
\tag{R1.3}
\end{equation*}

**Blade element.** From the polar at $\alpha$, the forces per unit span are

\begin{equation*}
L = \tfrac12 \rho W^2 c\, C_l, \qquad D = \tfrac12 \rho W^2 c\, C_d, \qquad M = \tfrac12 \rho W^2 c^2\, C_m ,
\tag{R1.4}
\end{equation*}

with lift normal to $W$ and drag along it. Resolve them onto the rotor axis (thrust)
and into the plane of rotation (driving torque):

\begin{equation*}
F_n = \tfrac12 \rho W^2 c\, C_n, \quad C_n = C_l \cos\phi + C_d \sin\phi ;
\qquad
F_t = \tfrac12 \rho W^2 c\, C_t, \quad C_t = C_l \sin\phi - C_d \cos\phi .
\tag{R1.5}
\end{equation*}

The $B$ blades put on an annulus the thrust and torque

\begin{equation*}
\mathrm dT = B F_n \,\mathrm dr, \qquad \mathrm dQ = B F_t\, r \,\mathrm dr .
\tag{R1.6}
\end{equation*}

**Momentum.** By the axial and angular momentum theorems on the annulus
{cite:p}`burton2011`, with the loss factor $F$ of [R3](R3_losses.md),

\begin{equation*}
\mathrm dT = 4 \pi r \rho V_x^2\, a (1 - a)\, F \,\mathrm dr, \qquad
\mathrm dQ = 4 \pi r^2 \rho\, V_x (1 - a)\, V_y\, a'\, F \,\mathrm dr .
\tag{R1.7}
\end{equation*}

**Axial balance.** Equate the thrusts of (R1.6) and (R1.7), substitute
$W^2 = V_x^2 (1-a)^2 / \sin^2\phi$ from (R1.1) and (R1.2), and divide by
$4 \pi r \rho V_x^2 (1 - a) F$. With the local solidity

\begin{equation*}
\sigma = \frac{B c}{2 \pi r}
\tag{R1.8}
\end{equation*}

this leaves

\begin{equation*}
\frac{a}{1 - a} = k, \qquad k = \frac{\sigma C_n}{4 F \sin^2\phi} ,
\tag{R1.9}
\end{equation*}

so

\begin{equation*}
a = \frac{k}{1 + k} = \frac{\sigma C_n}{4 F \sin^2\phi + \sigma C_n} .
\tag{R1.10}
\end{equation*}

**Tangential balance.** Equate the torques, substitute
$W^2 = U_a U_t / (\sin\phi \cos\phi)$ and divide by $4 \pi r^2 \rho V_x (1-a) V_y F$:

\begin{equation*}
\frac{a'}{1 + a'} = k', \qquad k' = \frac{\sigma C_t}{4 F \sin\phi \cos\phi},
\qquad a' = \frac{k'}{1 - k'} = \frac{\sigma C_t}{4 F \sin\phi\cos\phi - \sigma C_t} .
\tag{R1.11}
\end{equation*}

(R1.10) and (R1.11) give new inductions from old through $\phi$ and the polar; their
fixed point is the BEM solution.

**Blade frame.** In the rotor plane the section force is $F_n$ along the axis and
$-F_t$ along $+Y$ at zero pitch (the edgewise axis points to the trailing edge, against
the motion). Pitch turns B about $Z$ by $\theta_p$, so

\begin{equation*}
F_Y = -F_t \cos\theta_p + F_n \sin\theta_p, \qquad F_X = F_t \sin\theta_p + F_n \cos\theta_p .
\tag{R1.12}
\end{equation*}

At $\theta_p = 0$ this is $F_X = F_n$, $F_Y = -F_t$. When the inflow carries a viscosity
the section Reynolds number is

\begin{equation*}
\mathit{Re} = \rho W c / \mu .
\tag{R1.13}
\end{equation*}

**States outside the balance.** A parked rotor ($\Omega = 0$) is not a momentum disc.
A rotating station with $V_x \le 0$ or $V_y \le 0$ (yaw whose in-plane part reverses
the inflow near the root) is outside the annular momentum domain and is flagged
`free_stream`. Both take $a = a' = 0$, so the section sees the free stream alone,
$\phi = \operatorname{atan2}(V_x, V_y)$, which for a parked rotor in axial flow is
$\pi/2$ with $\alpha = \pi/2 - \beta - \theta_p$.

## 4. Algorithm

The fixed point of (R1.10)–(R1.11) is found by a relaxed iteration from $a = a' = 0$:

\begin{equation*}
a_{m+1} = a_m + \tfrac12 \bigl(a^*_m - a_m\bigr), \qquad
a'_{m+1} = a'_m + \tfrac12 \bigl(a'^*_m - a'_m\bigr),
\tag{R1.14}
\end{equation*}

where $(a^*_m, a'^*_m)$ is (R1.10)–(R1.11) evaluated at $(a_m, a'_m)$. It stops when

\begin{equation*}
\max\bigl(|a^*_m - a_m|,\; |a'^*_m - a'_m|\bigr) < 10^{-12}
\tag{R1.15}
\end{equation*}

and returns $(a^*_m, a'^*_m)$, or fails after 400 iterations. Every iterate is kept in
the load case's `convergence_history`.

| Step | Operation |
|---|---|
| Route | parked, free stream or annular balance, as above |
| Iterate | (R1.14) until (R1.15); a singular denominator in (R1.10)–(R1.11) or $W \to 0$ ends it |
| Accept | the converged $\phi$ must lie in $(0, \pi/2)$ and make Ning's residual ([R2](R2_ning_residual.md)) smaller than $10^{-9}$ |
| Fall back | with `fallback="ning"`, a station that fails or is refused is solved by [R2](R2_ning_residual.md) and flagged `used_fallback`; otherwise it raises |
| Loads | (R1.4), (R1.5), (R1.12), (R1.13) at the solved inductions |

The acceptance test exists because the map (R1.10)–(R1.11) has stationary points that
are not solutions: $a = 1$ ($\phi = 0$, no axial wind) and $a' = -1$ ($\phi = \pi/2$, no
in-plane wind). The iteration can settle on them near heavily loaded stations.

## 5. Implementation

{py:func}`~bem.aerodynamic_load_case` takes an {py:class}`~bem.OuterShape`, an
{py:class}`~bem.OperatingPoint` (with an {py:class}`~bem.Inflow` and optionally a
{py:class}`~bem.StationInflow`) and the polar callable, and returns an
{py:class}`~bem.AerodynamicLoadCase`. The private `_momentum_step` evaluates
(R1.1)–(R1.12) and `_induction_targets` (R1.10)–(R1.11); `_iterate` is (R1.14)–(R1.15).

## 6. Limits

- Assumptions 1 and 2: no radial flow, no unsteady or skewed-wake effects. Sheared and
  yawed inflow enter only through the local $V_x$ and $V_t$ of one azimuth.
- Without [R3](R3_losses.md)'s correction, (R1.10) holds only for light loading: the
  momentum relation (R1.7) is invalid in the turbulent-wake state, roughly $a > 0.4$.
- Without tip loss the load near the tip is too high.
- The relaxation (R1.14) contracts linearly; a slowly converging station may need many
  of its 400 iterations, and one that does not converge raises unless the fallback is on.
- A parked or free-stream station's load is that of the free stream; no induction is
  modelled there.

## 7. Verification

Closed-form stations, a parked pitched station and regression stations:
[V1](../v/V1_station_checks.md). The Glauert optimum rotor, the momentum identity
(R1.7) and the residual at every station: [V2](../v/V2_glauert_rotor.md). Every path
against the predecessor solver: [V4](../v/V4_native_parity.md).

## 8. References

{cite:t}`burton2011`, section 3.5, and {cite:t}`manwell2009`, chapter 3, for the
blade-element and momentum relations; {cite:t}`ning2014` for the form of (R1.9) and
(R1.11) in $k$ and $k'$.
