# R7 · Water loads

## 1. Problem

For one blade in water, give at each station the added mass, the buoyancy and the
margin against cavitation, as numbers per unit span that a structural model
assembles or a design check reads.

## 2. Definitions and assumptions

1. For the added mass the flow is inviscid, unbounded and two-dimensional, with small motions and no free surface.
   The section is a flat plate of chord $c = 2b$ normal to the chord and in pitch, and its own outline along the chord.
2. The displaced area $A$ is what the section keeps water out of: the area inside the
   outer surface for a sealed blade, the solid material alone for a flooded one.
3. $h$ is the depth below the free surface, $p_s$ the pressure at the surface, $p_v$ the
   vapour pressure and $g$ the magnitude of gravity. All are the caller's.

## 3. Derivation

**Added mass.** With $x = b\cos\theta$ along the plate, unit velocity normal to it gives a
jump in velocity potential across it of $2b\sin\theta$. The kinetic energy of the fluid
is that of a mass per unit span {cite:p}`newman1977,theodorsen1935`

\begin{equation*}
m_a = \rho \int_{-b}^{b} 2 b \sin\theta \,\mathrm dx = \rho \pi b^2 = \rho\pi\Bigl(\frac c2\Bigr)^2 ,
\tag{R7.1}
\end{equation*}

acting at the mid-chord. Unit pitch rate about the mid-chord gives a jump
$b^2 \sin\theta\cos\theta$ and an added inertia per unit span

\begin{equation*}
I_a = \rho \int_{-b}^{b} b^2 \sin\theta\cos\theta\; x \,\mathrm dx = \frac{\rho\pi b^4}{8}
    = \frac{\rho\pi}{8}\Bigl(\frac c2\Bigr)^4 .
\tag{R7.2}
\end{equation*}

**Thickness.** For an ellipse with half axes $b$ and $\tau b$, where $\tau$ is the thickness over the chord, the heave
coefficient is still (R7.1), and the pitch inertia is {cite:p}`newman1977`

\begin{equation*}
I_a = \frac{\rho\pi b^4}{8}\,(1-\tau^2)^2 .
\tag{R7.6}
\end{equation*}

It falls to nothing for a circle, which turns in ideal fluid without moving it. The plate is $\tau = 0$.

The cross term $\int 2b\sin\theta\, x\,\mathrm dx$ vanishes by symmetry, so about the
mid-chord heave and pitch do not couple. Motion along the plate moves no fluid.

**Motion along the chord.** A section with thickness does move fluid. Let $x$ run along the chord and
$\mathbf n = (n_x, n_y)$ point out of the outline $C$. For unit velocity along $x$ the potential $\phi$ outside has
$\partial\phi/\partial n = n_x$ on $C$ and no circulation. Green's identity at a point just inside $C$ gives
{cite:p}`newman1977`

\begin{equation*}
\oint_C \phi\, \mathrm d\theta = \oint_C n_x \ln r \,\mathrm ds ,
\tag{R7.7}
\end{equation*}

with $r$ the distance from that point and $\mathrm d\theta$ the angle that $\mathrm ds$ subtends there. The added mass per
unit span is

\begin{equation*}
m_e = -\rho \oint_C \phi\, n_x \,\mathrm ds .
\tag{R7.8}
\end{equation*}

For an ellipse it is $\rho\pi(\tau b)^2$, which is $\tau^2$ of (R7.1).

**Buoyancy.** The hydrostatic pressure integrated round the section is, by the
divergence theorem,

\begin{equation*}
q_b = \rho g A ,
\tag{R7.3}
\end{equation*}

against gravity, through the centroid of $A$.

**Cavitation.** Water boils where the local pressure $p_s + \rho g h + \tfrac12\rho W^2 C_p$
falls to $p_v$. With the cavitation number

\begin{equation*}
\sigma = \frac{p_s + \rho g h - p_v}{\tfrac12 \rho W^2} ,
\tag{R7.4}
\end{equation*}

that happens first where $C_p$ is lowest, so the margin is

\begin{equation*}
\sigma + C_{p,\min} ,
\tag{R7.5}
\end{equation*}

and a negative margin means cavitation.

## 4. Algorithm

Each function evaluates its closed form at every station; arguments broadcast.
$C_{p,\min}$ comes from the station's pressure curve ([R6](R6_pressure.md)) and $W$ from
the solved balance ([R1](R1_station_balance.md)).

(R7.7) is solved with $\phi$ constant on each side of the outline and the point at the side's middle; both integrals
over a side are in closed form. $m_e/(\rho c^2)$ depends on the shape alone, so one solve serves every chord.

## 5. Implementation

{py:func}`~bem.plate_added_mass_per_length` (R7.1),
{py:func}`~bem.plate_added_inertia_per_length` (R7.6), which is (R7.2) at $\tau = 0$,
{py:func}`~bem.edgewise_added_mass_per_length` (R7.7)–(R7.8),
{py:func}`~bem.buoyancy_per_length` (R7.3) and
{py:func}`~bem.cavitation_margin` (R7.4)–(R7.5).

## 6. Limits

- (R7.1) and (R7.2) leave out thickness, tip effects, viscosity, reduced frequency,
  the free surface and neighbouring blades. They are not fitted to a test. In bending they
  count too much water, more so in higher modes; [R8](R8_finite_plate.md) has the flow along
  the span and round the tips.
- Thickness left out, or given as 0, means the thin plate, (R7.2). It is too heavy in pitch by 3% on a section 12% thick, 13% at 24% and 42% at 40%, and
  wrong altogether at a round root. Leaving it out warns, and is refused from 0.5.0 ([U8](../u/U8_stability.md)).
- (R7.6) is an ellipse's. A symmetric NACA section of the same thickness carries more, because its thickness lies forward:
  2% more at 24% thick and 8% more at 40%. Its heave mass is 2% and 3% below (R7.1).
- Without (R7.8) in the structural model, edgewise frequencies in water come out too high, and for a light hollow blade far
  too high: 43 to 51% in the first three modes of the public blade in
  [issue 45](https://github.com/samhughes-fea/bem/issues/45) when empty, 10 to 11% when full of water.
- (R7.8) takes each section as part of an endless blade moving as one, so it is too heavy: water escapes round the tip, and it also flows
  along a blade that bends. The tip accounts for a half to two thirds of the excess, so a tip correction alone would not close it. Against a
  boundary element solution of that whole blade, with its twist, the same three frequencies read 1.7, 3.2 and 4.5% low when
  empty, and 0.6, 1.1 and 1.6% low when full ([issue 49](https://github.com/samhughes-fea/bem/issues/49)).
- Use (R7.8) together with the whole-plate matrix of [R8](R8_finite_plate.md) for motion normal to the chord. Those figures were
  obtained that way. With the strips of (R7.1) instead, twist mixes the second and third edgewise modes with flapwise ones, and their shapes come out wrong.
- The outline must span the whole chord, have its twist removed and have its points bunched at both edges. It is scaled to the chord by its
  length along $x$: one that stops at 98% of the chord reads 3.6% too high, and one turned by 13° about twice too high. On a section 24% thick, 100 points
  even in $x$ read 0.8% high, and 100 bunched at the edges 0.03% low. An outline that crosses itself is refused.
- (R7.8) takes the shape, not only the thickness: against the ellipse, a symmetric NACA section has 8% less, and that
  blade's 24% thick aerofoil 14% less. Camber adds to it, so a thin cambered section can have more than the ellipse.
- A cambered section also couples motion along and normal to the chord. No term is needed for it: it is below 0.5% of (R7.1)
  on that blade's sections, and moves its frequencies by less than 0.02%.
- (R7.5) marks the start of cavitation on a smooth section in steady flow. It says
  nothing of its extent, erosion or the loss of lift, and it is only as good as the
  suction peak in $C_p$: a thin-aerofoil curve cuts that peak (R6.3).

## 7. Verification

The plate coefficients against the integrals above, (R7.6) against the flow round an ellipse, (R7.8)
against exact solutions for ellipses, Joukowski aerofoils and a square, the buoyancy against the pressure
integral round an ellipse, and the margin at the vapour pressure:
[V6](../v/V6_water.md).

## 8. References

{cite:t}`newman1977` and {cite:t}`theodorsen1935` for the plate's added mass.
