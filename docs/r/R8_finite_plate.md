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

**Thickness in pitch.** The added pitch inertia of an ellipse with half axes $b$ and $\tau b$ is
$\rho\pi b^4 (1-\tau^2)^2/8$, that of the plate times $(1-\tau^2)^2$ ([R7](R7_water.md), (R7.6)). With $\tau$ given at
the stations and $\mathbf D = \operatorname{diag}(1-\tau^2)$ at the rows, $\mathbf M_p$ becomes

\begin{equation*}
\mathbf D\, \mathbf M_p\, \mathbf D .
\tag{R8.8}
\end{equation*}

It is symmetric, exact for a long blade of one section, and zero over a round root. The correction is
two-dimensional: how thickness changes the flow along the span in pitch is left out. The caller must give $\tau$; 0 is a flat plate.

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

**Use.** Smooth outlines at least five chords long. On a square plate the first bending frequency
in water is 13% above the measurement ([V7](../v/V7_finite_plate.md)). Take 96 rows instead of 48 where the
chord jumps within a fifth of a chord: 48 rows put up to 1.6% too much mass in the first six bending shapes there,
against less than 0.9% on smooth outlines.

**Twist and sweep.** Measured with a separate calculation on a blade outline 7.5 mean chords long.

| Left out | Effect on the added mass in bending |
|---|---|
| Twist, 11° between root and tip | below 0.02% |
| Sweep of the mid-chord line, 2% of the span | below 0.15% |

**Thickness in bending.** The strip coefficient of an ellipse in heave does not depend on its thickness, but the flow
along the span does. A thick section moves less water than the plate, and the shorter the bending wave the less. A round bar bent
in a wave has an exact answer, $-K_1(ka)/\bigl(ka\,K_1'(ka)\bigr)$ of strip theory, with $a$ its radius and $k$ the wave number:

| Wave length, chords | Plate over round bar |
|---|---|
| 20 | 3% high |
| 10 | 7% high |
| 5 | 15% high |
| 3 | 23% high |

On a thick blade the plate therefore reads low in frequency, more so in higher modes. For an outline 7.5 mean chords long, round at the root
and 21% thick at the tip (an assumed thickness, no twist), against a boundary element solution of the closed body:

| Bending mode | 1 | 2 | 3 | 4 | 5 | 6 |
|---|---|---|---|---|---|---|
| (R8.4), frequency error | −0.1% | −0.3% | −1.0% | −1.9% | −2.6% | −3.1% |
| Strip theory, frequency error | −3.6% | −8.0% | −11.7% | −15.2% | −18.6% | −21.6% |

Those two rows come from the independent check in [issue 42](https://github.com/samhughes-fea/bem/issues/42), which took elliptic sections. Real aerofoils carry
less in heave than a plate, about 4% less on the public blade of [issue 49](https://github.com/samhughes-fea/bem/issues/49). With that blade's own sections and twist:

| Bending mode | 1 | 2 | 3 | 4 |
|---|---|---|---|---|
| (R8.4), empty blade | −1.3% | −1.2% | −1.5% | −1.8% |
| (R8.4), full of water | −1.1% | −1.0% | −1.2% | −1.6% |
| Strip theory, empty blade | −4.7% | −8.8% | −12.3% | −15.1% |

All of these compare one calculation with another, not with a measurement.

**Thickness in pitch.** With $\tau$ given as 0 the inertia of a thick section is too heavy by 3% at $\tau = 0.12$, 13% at 0.24, 42% at 0.4 and 284% at 0.7,
and a round root should have none. With the section's own $\tau$, see the limits of (R7.6).

**Also left out.**

- Motion along the chord moves no water here. Add {py:func}`~bem.edgewise_added_mass_per_length` for it ([R7](R7_water.md), (R7.8)); on a twisted blade the two belong together.
- The hub, the other blades, a free surface, viscosity and the wake of a blade in a current are left out.
- A plate that bends across its chord does not move in rigid rows; its chordwise modes are outside (R8.4).

## 7. Verification

[V7](../v/V7_finite_plate.md).

## 8. References

{cite:t}`newman1977` and {cite:t}`lamb1932` for the potential flow, {cite:t}`lan1974` for the spacing.
