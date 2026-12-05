# R5 · Section polars

## 1. Problem

Supply the solver's $(C_l, C_d, C_m)(\alpha)$ at every station over the whole range of
angle of attack a rotor meets, including stall, reversed flow and a parked blade, from
measured or computed polars that cover only the attached range.

## 2. Definitions and assumptions

1. A polar is a table of $C_l, C_d, C_m$ against strictly increasing $\alpha$, linear
   between its points.
2. Beyond the attached range the section behaves as Viterna and Corrigan's post-stall
   model up to $90°$ and as a flat plate beyond {cite:p}`viterna1982`.
3. Coefficients vary linearly in radius between stations that carry a polar.

## 3. Derivation

**Table.** Between table points the coefficients are linear in $\alpha$; beyond the
ends they are held constant:

\begin{equation*}
C(\alpha) = C_i + \frac{\alpha - \alpha_i}{\alpha_{i+1} - \alpha_i}\,(C_{i+1} - C_i),
\quad \alpha_i \le \alpha \le \alpha_{i+1} .
\tag{R5.1}
\end{equation*}

**Cylinder and blends.** A circular root section has no lift, no moment and a constant
drag, $C_d = 0.5$ by default (subcritical). A transition section is the blend of two
polars with weight $w$,

\begin{equation*}
C = w\, C^{(1)} + (1 - w)\, C^{(2)} ,
\tag{R5.2}
\end{equation*}

evaluated on the union of both tables' angles. Both tables are linear between their
points, so (R5.2) on the union grid is exact.

**Viterna–Corrigan.** Take the stall point as the table's maximum lift,
$(\alpha_s, C_{l,s}, C_{d,s})$, and the drag at $90°$ from the aspect ratio
$\mathcal A$ {cite:p}`viterna1982`:

\begin{equation*}
C_{d,\max} = 1.11 + 0.018\, \mathcal A .
\tag{R5.3}
\end{equation*}

For $\alpha_s < \alpha \le \pi/2$ the model is

\begin{equation*}
C_l = A_1 \sin 2\alpha + A_2 \frac{\cos^2\alpha}{\sin\alpha}, \qquad
C_d = B_1 \sin^2\alpha + B_2 \cos\alpha ,
\tag{R5.4}
\end{equation*}

with $B_1 = C_{d,\max}$ and $A_1 = B_1/2$ fixed by the flat plate at $90°$, and $A_2$,
$B_2$ chosen to pass through the stall point:

\begin{equation*}
A_2 = \bigl(C_{l,s} - C_{d,\max} \sin\alpha_s \cos\alpha_s\bigr) \frac{\sin\alpha_s}{\cos^2\alpha_s}, \qquad
B_2 = \frac{C_{d,s} - C_{d,\max} \sin^2\alpha_s}{\cos\alpha_s} .
\tag{R5.5}
\end{equation*}

Substituting $\alpha = \alpha_s$ in (R5.4) with (R5.5) returns $C_{l,s}$ and $C_{d,s}$,
and $\alpha = \pi/2$ returns

\begin{equation*}
C_l(\tfrac{\pi}{2}) = 0, \qquad C_d(\tfrac{\pi}{2}) = C_{d,\max} ,
\tag{R5.6}
\end{equation*}

so the branch is continuous at both ends. The negative side uses the table's minimum
lift $(\alpha_{s-}, C_{l,s-})$ mirrored: (R5.4) at $-\alpha$ with $(-\alpha_{s-}, -C_{l,s-})$,
and the sign of $C_l$ restored. From $90°$ to $180°$ the section is a flat plate,

\begin{equation*}
C_l = 0.7\, C_{d,\max} \sin\alpha\cos\alpha, \qquad C_d = C_{d,\max} \sin^2\alpha + 0.02 ,
\tag{R5.7}
\end{equation*}

mirrored for negative angles. $C_m$ is zero outside the table: the model has none.

**Thin-aerofoil polar.** An analytic stand-in for a computed polar: attached within
$\pm\alpha_\mathrm{st}$ of zero lift,

\begin{equation*}
C_l = C_{l\alpha} (\alpha - \alpha_0), \qquad C_d = C_{d0} + K C_l^2 ,
\tag{R5.8}
\end{equation*}

on 41 points, extended by (R5.3)–(R5.7). The defaults are $C_{l\alpha} = 2\pi$,
$\alpha_0 = -2°$, $\alpha_\mathrm{st} = 12°$, $C_{d0} = K = 0.01$.

**Spanwise interpolation.** Between stations $r_j \le r \le r_{j+1}$ carrying polars,

\begin{equation*}
C(\alpha, r) = (1 - w)\, C^{(j)}(\alpha) + w\, C^{(j+1)}(\alpha), \qquad
w = \frac{r - r_j}{r_{j+1} - r_j} \in [0, 1] ,
\tag{R5.9}
\end{equation*}

with the end polar used beyond the end radii.

## 4. Algorithm

`ViternaExtrapolator.extend` builds the full-circle table: the measured part between
the minimum- and maximum-lift points, (R5.4) on 35 points from each stall point to
$90°$, (R5.7) on 35 points from $90°$ to $180°$ on each side, sorted, with duplicate
angles (closer than $10^{-9}$ rad) removed.

## 5. Implementation

{py:class}`~bem.Polar` ((R5.1), the cylinder and (R5.2)),
{py:class}`~bem.ViternaExtrapolator` ((R5.3)–(R5.7)), {py:func}`~bem.thin_aerofoil_polar`
(R5.8), {py:class}`~bem.StationPolars` (R5.9), whose `section_polar` is the callable
{py:func}`~bem.aerodynamic_load_case` takes. {py:func}`~bem.xfoil_polar` extends an
XFOIL sweep ([R6](R6_pressure.md)) with the same extrapolator.

## 6. Limits

- Viterna's model is a fit to post-stall data of wind-turbine aerofoils, not a
  prediction; the stall point is taken as the table's maximum lift, so a table that
  stops before stall extrapolates from too low an angle, and table points beyond the
  minimum- and maximum-lift angles are discarded and replaced by the model.
- The drag has a step of $0.02$ at $90°$: (R5.6) gives $C_{d,\max}$, (R5.7) gives
  $C_{d,\max} + 0.02$, and the step is spread over one table interval (about $2.6°$
  with the default 36 points).
- Linear interpolation in $\alpha$ and in $r$ is first-order; it is exact only for
  tables that are themselves piecewise linear.
- No Reynolds-number, rotational (stall delay) or unsteady effects.

## 7. Verification

Continuity of (R5.4)–(R5.6), the full-circle table, the drag at $90°$, interpolation
and blends, and parity with the predecessor code: [V5](../v/V5_polars_pressure.md).

## 8. References

{cite:t}`viterna1982` for the post-stall model.
