# R4 · Rotor totals

## 1. Problem

From one blade's load case, find the rotor's thrust, torque, power and their
coefficients.

## 2. Definitions and assumptions

1. The rotor is $B$ copies of the solved blade: under sheared or yawed inflow, every
   blade is taken to stand at the solved blade's azimuth.
2. Each station stands for an annulus of width $\Delta r_i$ given on the outer shape;
   the load per unit span is constant across it.
3. The disc is $\pi R^2$, with $R$ the tip radius.

## 3. Derivation

Integrate (R1.6) over the annuli with the midpoint rule:

\begin{equation*}
T = B \sum_i F_{n,i}\, \Delta r_i ,
\tag{R4.1}
\end{equation*}

\begin{equation*}
Q = B \sum_i F_{t,i}\, r_i\, \Delta r_i ,
\tag{R4.2}
\end{equation*}

\begin{equation*}
P = Q\, \Omega ,
\tag{R4.3}
\end{equation*}

so a parked rotor has $P = 0$. Under non-uniform inflow the coefficients are
normalised by the axial free stream averaged over the disc, weighting each annulus by
its area $2\pi r_i \Delta r_i$:

\begin{equation*}
\bar V = \frac{\sum_i V_{x,i}\, r_i\, \Delta r_i}{\sum_i r_i\, \Delta r_i} ,
\tag{R4.4}
\end{equation*}

which is $V_x$ itself for uniform inflow. Then

\begin{equation*}
C_T = \frac{T}{\tfrac12 \rho \pi R^2 \bar V^2}, \qquad C_P = \frac{P}{\tfrac12 \rho \pi R^2 \bar V^3} .
\tag{R4.5}
\end{equation*}

A limiting case: with no losses, (R4.1) for each annulus equals the momentum thrust
(R1.7) at the solved $a$, which is how [V2](../v/V2_glauert_rotor.md) checks it.

## 4. Algorithm

Check that the outer shape has widths and a tip radius and that its stations are the
load case's; then (R4.1)–(R4.5).

## 5. Implementation

{py:func}`~bem.rotor_loads` returns a {py:class}`~bem.RotorLoads`.

## 6. Limits

- Assumption 1: not an azimuth average. A sheared or yawed rotor's totals are those of
  the solved azimuth, multiplied by $B$; average several azimuths outside bem.
- The midpoint rule is first-order in the station spacing where the load varies fast
  (near the tip); refine the stations there.
- The disc area uses the tip radius whether or not the annuli reach the hub, so the
  coefficients include the hub's area.

## 7. Verification

The Glauert optimum power coefficient and the momentum identity:
[V2](../v/V2_glauert_rotor.md); thirteen operating states against the predecessor
solver: [V4](../v/V4_native_parity.md).

## 8. References

{cite:t}`manwell2009`, chapter 3, for the coefficients.
