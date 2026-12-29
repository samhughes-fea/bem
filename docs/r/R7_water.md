# R7 · Water loads

## 1. Problem

For one blade in water, give at each station the added mass, the buoyancy and the
margin against cavitation, as numbers per unit span that a structural model
assembles or a design check reads.

## 2. Definitions and assumptions

1. The section is a flat plate of chord $c = 2b$ for the added mass: inviscid,
   unbounded, two-dimensional flow, small motions, no free surface.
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

The cross term $\int 2b\sin\theta\, x\,\mathrm dx$ vanishes by symmetry, so about the
mid-chord heave and pitch do not couple. Motion along the plate moves no fluid.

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

## 5. Implementation

{py:func}`~bem.plate_added_mass_per_length` (R7.1),
{py:func}`~bem.plate_added_inertia_per_length` (R7.2),
{py:func}`~bem.buoyancy_per_length` (R7.3) and
{py:func}`~bem.cavitation_margin` (R7.4)–(R7.5).

## 6. Limits

- (R7.1) and (R7.2) leave out thickness, tip effects, viscosity, reduced frequency,
  the free surface and neighbouring blades. They are not fitted to a test. In bending they
  count too much water, more so in higher modes; [R8](R8_finite_plate.md) has the flow along
  the span and round the tips.
- (R7.5) marks the start of cavitation on a smooth section in steady flow. It says
  nothing of its extent, erosion or the loss of lift, and it is only as good as the
  suction peak in $C_p$: a thin-aerofoil curve cuts that peak (R6.3).

## 7. Verification

The plate coefficients against the integrals above, the buoyancy against the pressure
integral round an ellipse, and the margin at the vapour pressure:
[V6](../v/V6_water.md).

## 8. References

{cite:t}`newman1977` and {cite:t}`theodorsen1935` for the plate's added mass.
