# R8 · Added mass of a plate of finite span

## 1. Problem

Give the added mass of a blade in bending with the water that flows along the span and
round the tips, for any mode, from the chord at each station.

(R7.1) takes each chordwise strip as part of an endless plate moving as one. Real water
escapes round the tip and between parts of the blade that move in opposite directions,
so the strip value is too high. The excess grows with the mode: it depends on the
length of the bending wave against the chord, not on the station.

## 2. Choice of method

| Method | Depends on the mode | Tapered outline | Verdict |
|---|---|---|---|
| Strip theory, (R7.1) {cite:p}`theodorsen1935` | no | yes | the default; too heavy in bending |
| One factor for the aspect ratio, as measured on rigid plates {cite:p}`gracey1941` | no | rectangles only | one number cannot fit two modes |
| A reduction factor for each mode, as for ship hulls {cite:p}`lewis1929,eatocktaylor1973` | yes | through a table for similar hulls | needs the mode before the answer; leaves out the coupling between modes |
| Load of an endless strip bent in a sine wave, or a full matrix between modes {cite:p}`gulsacan2024` | yes | uniform plates | shows that the load is not local, and that a local model has no coupling between modes |
| **The whole plate as a lifting surface without a wake** | yes, by itself | yes | chosen |

Eatock Taylor {cite:p}`eatocktaylor1973` found that the hull factor depends on the
mode shape, and so on the structure. Gulsacan and Aureli {cite:p}`gulsacan2024` found the
terms between modes to reach 30 to 40% of the diagonal on a square plate in a viscous
fluid. Both point the same way: the water's load is a matrix along the span, and the mode should come out
of the structural solve. For a plate that matrix takes a tenth of a second, so nothing
simpler is worth its error.

## 3. Definitions and assumptions

1. The blade is a flat plate with a straight mid-chord line. Its chord is linear between the
   given stations. Both ends are free edges.
2. Inviscid, incompressible, unbounded water at rest; small motions; no wake, no free
   surface. This is the limit of fast vibration, where the added mass does not depend on
   frequency.
3. A row of the plate moves as a rigid line: heave $w(x)$ normal to the plate at the
   mid-chord and pitch rate $q(x)$ about the mid-chord line, $x$ along the span and $y$ across it.

## 4. Derivation

**The flow.** The potential is that of doublets on the plate of strength $\mu$, the jump
across it, zero on every edge. Their normal velocity equals the plate's
{cite:p}`newman1977`:

\begin{equation*}
-\frac{1}{4\pi} \iint_S
\frac{\mu(x', y')}{\bigl[(x-x')^2 + (y-y')^2\bigr]^{3/2}}\, \mathrm dx'\,\mathrm dy' = w(x) + q(x)\, y ,
\tag{R8.1}
\end{equation*}

the integral taken as its finite part. The fluid's kinetic energy is

\begin{equation*}
T = \frac{\rho}{2} \iint_S \mu\, (w + q\,y) \,\mathrm dx\,\mathrm dy .
\tag{R8.2}
\end{equation*}

**Panels.** With $\mu$ constant on a panel, its flow is that of a vortex ring on its edges.
Let $\mathbf a$ and $\mathbf b$ run from the ends of one straight side to the point. In the plane of the plate the side gives

\begin{equation*}
v = \frac{\mu}{4\pi}\, \frac{(\mathbf a \times \mathbf b)\,(a + b)}{a b\,(a b + \mathbf a \cdot \mathbf b)} ,
\tag{R8.3}
\end{equation*}

and the four sides sum to the matrix $\mathbf A$ of normal velocity at each control point per unit jump.

**Matrices.** Let $\mathbf R$ repeat a value of each row on its panels, $\mathbf S$ hold the panel
areas and $\mathbf Y$ the distances from the mid-chord line, at the control point and, barred, at the panel's
centre. Then $2T = \mathbf w^\mathsf T \mathbf M_h \mathbf w + \mathbf q^\mathsf T \mathbf M_p \mathbf q$ with

\begin{equation*}
\mathbf M_h = \rho\, \mathbf R^\mathsf T \mathbf S \mathbf A^{-1} \mathbf R , \qquad
\mathbf M_p = \rho\, \mathbf R^\mathsf T \bar{\mathbf Y} \mathbf S \mathbf A^{-1} \mathbf Y \mathbf R .
\tag{R8.4}
\end{equation*}

The outline is symmetric about the mid-chord line, so heave and pitch do not couple.
(R8.1) is self-adjoint; the panels keep that only to their own error, so the symmetric
part is returned.

**In a structural model.** With the heave at the rows $\mathbf w = \mathbf N \dot{\mathbf u}$, $\mathbf N$ the
model's shape functions read at the rows, its mass matrix gains

\begin{equation*}
\mathbf N^\mathsf T \mathbf M_h \mathbf N .
\tag{R8.5}
\end{equation*}

The matrix is full along the span: every heave freedom couples with every other.

**One factor per mode.** For a model that takes only a coefficient per unit span, the
added mass of a shape over that of strip theory is

\begin{equation*}
J(\mathbf w) = \frac{\mathbf w^\mathsf T \mathbf M_h \mathbf w}{\int m_a w^2 \,\mathrm dx} .
\tag{R8.6}
\end{equation*}

A run with $J m_a$ has the right water in that mode only. If the strip water weighs $\kappa$
times the blade in the shape, the strip frequency is out by the factor

\begin{equation*}
\frac{f_\text{strip}}{f} = \sqrt{\frac{1 + \kappa J}{1 + \kappa}} \;\ge\; \sqrt J .
\tag{R8.7}
\end{equation*}

## 5. Algorithm

The edges of the panels are at $\cos(i\pi/n)$ and the control points at $\cos((i+\tfrac12)\pi/n)$,
both across the chord and along the span: two interleaved cosine sets, as in Lan's quasi-vortex-lattice
{cite:p}`lan1974`. Across the chord of an endless plate, (R8.4) then returns (R7.1) and
(R7.2) exactly from three panels up. The default of 48 rows of 8 panels is solved directly.
Implemented in {py:func}`~bem.finite_plate_added_mass`; $J$ is
{py:meth}`~bem.FinitePlateAddedMass.heave_factor`.

## 6. Limits

Each was measured with a separate calculation on a blade outline 7.5 mean chords long.

| Left out | Effect on the added mass in bending |
|---|---|
| Twist, 11° between root and tip | below 0.02% |
| Sweep of the mid-chord line, 2% of the span | below 0.15% |
| Thickness, 24% of the chord (an ellipsoid, exactly) | 0.8% less than the plate |
| A round section over the whole blade (likewise) | 3.6% less than the plate |

- The strip coefficient of an elliptic section does not depend on its thickness, so the plate stands for a thick blade.
- Motion along the chord still carries no added mass.
- The hub, the other blades, a free surface, viscosity and the wake of a blade in a current are left out.
- A plate that bends across its chord does not move in rigid rows; its chordwise modes are outside (R8.4).

## 7. Verification

[V7](../v/V7_finite_plate.md).

## 8. References

{cite:t}`newman1977` and {cite:t}`lamb1932` for the potential flow, {cite:t}`lan1974` for the spacing.
