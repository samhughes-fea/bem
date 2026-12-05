# R6 · Chordwise pressure

## 1. Problem

At each station's solved angle of attack, give the pressure coefficient along the
chord on each face of the section, consistent with the section's normal force, for a
caller that maps it onto a surface.

## 2. Definitions and assumptions

1. $x$ is the chordwise position over the chord, $0$ at the leading edge.
2. The pressure jump across the chord integrates to the chord-normal force
   coefficient $c_n$, (R6.1) below, which differs in sign from $C_l$ where drag
   dominates (a cylindrical root with $C_l = 0$).
3. The pressure face never exceeds stagnation, $C_p \le 1$.

## 3. Derivation

The section force normal to the chord is the integral of the pressure jump,

\begin{equation*}
c_n = C_l \cos\alpha + C_d \sin\alpha = \int_0^1 \Delta C_p \,\mathrm dx, \qquad
\Delta C_p = C_{p,\mathrm{lower}} - C_{p,\mathrm{upper}} .
\tag{R6.1}
\end{equation*}

**Thin aerofoil.** Thin-aerofoil theory gives the flat-plate loading
{cite:p}`katz2001`

\begin{equation*}
\Delta C_p(x) = \frac{2 c_n}{\pi} \sqrt{\frac{1 - x}{x}} ,
\tag{R6.2}
\end{equation*}

and since $\int_0^1 \sqrt{(1 - x)/x}\,\mathrm dx = \pi/2$, (R6.2) satisfies (R6.1) exactly.
The square-root singularity at the leading edge is cut: $x$ is replaced by
$\max(x, \varepsilon)$ with $\varepsilon = 0.002$. The integral lost is

\begin{equation*}
\frac{\int_0^\varepsilon \sqrt{\tfrac{1 - x}{x}}\,\mathrm dx - \varepsilon \sqrt{\tfrac{1 - \varepsilon}{\varepsilon}}}{\pi/2}
\approx \frac{2\sqrt\varepsilon}{\pi} = 2.85\,\% ,
\tag{R6.3}
\end{equation*}

and the trapezoidal sum on the 201 cosine-spaced points used gives $0.9717\,c_n$. The
jump is shared between the faces: for $c_n \ge 0$ the lower (pressure) face takes
$\min(\tfrac12 |\Delta C_p|, 1)$ and the upper face the rest,

\begin{equation*}
C_{p,\mathrm{lower}} = \min\bigl(\tfrac12 |\Delta C_p|, 1\bigr), \qquad
C_{p,\mathrm{upper}} = C_{p,\mathrm{lower}} - \Delta C_p ,
\tag{R6.4}
\end{equation*}

with the faces exchanged for $c_n < 0$.

**Separated flow.** Beyond $\pm\alpha_\mathrm{st}$ of zero incidence (the angle wrapped to
$(-180°, 180°]$, so reversed flow counts as separated) an attached shape cannot carry
the near-zero lift of a stalled, parked or reversed section. The pressure is then
uniform on each face, windward $C_w$ and leeward $C_\ell$ (base pressure), scaled to
(R6.1):

\begin{equation*}
C_{p,\mathrm{windward}} = m\, C_w, \qquad C_{p,\mathrm{leeward}} = m\, C_\ell, \qquad
m = \frac{|c_n|}{C_w - C_\ell} ,
\tag{R6.5}
\end{equation*}

with the windward face the lower one for $c_n > 0$. The defaults are $C_w = 1$,
$C_\ell = -0.6$, $\alpha_\mathrm{st} = 12°$.

**XFOIL.** For a section whose coordinates the caller supplies, XFOIL's viscous
panel solution {cite:p}`drela1989` gives $C_p$ at the station's $\alpha$ and
$\mathit{Re}$ (R1.13). Where XFOIL does not converge at $\alpha$ the nearest converged
angle among $\alpha \pm 0.25°, \pm 0.5°, \dots, \pm 1°$ is used and the curve is
flagged `converged=False`.

## 4. Algorithm

[R1](R1_station_balance.md) solves the stations, then calls the provider once per
station with the aerofoil label, $\alpha$ in degrees, $\mathit{Re}$ and $c_n$ of (R6.1).
The curves are returned on the load case, sorted by $x$ on each face; no mesh is built.

## 5. Implementation

{py:class}`~bem.ThinAerofoilCpProvider` (R6.2)–(R6.4),
{py:class}`~bem.StallAwareCpProvider` (R6.5) around any attached provider,
{py:class}`~bem.XfoilCpProvider` with {py:class}`~bem.XfoilAnalysis`; each returns a
{py:class}`~bem.CpCurve`. The `pressure` argument of
{py:func}`~bem.aerodynamic_load_case` takes one; it needs the inflow viscosity.

## 6. Limits

- (R6.2) is a flat plate: no thickness or camber, so no suction peak shape and no
  pressure recovery; the faces' split (R6.4) is a modelling choice, not theory.
- The thin-aerofoil curve integrates to $0.972\,c_n$, (R6.3).
- (R6.5) is uniform on each face: no separation point and no leading-edge suction.
- XFOIL is an external program, not installed with bem; its results depend on its
  version, the panel count and $N_\mathrm{crit}$.

## 7. Verification

The integral (R6.3), the face limits, the separated shape and the provider wiring:
[V5](../v/V5_polars_pressure.md).

## 8. References

{cite:t}`katz2001`, chapter 5, for thin-aerofoil theory; {cite:t}`drela1989` for XFOIL.
