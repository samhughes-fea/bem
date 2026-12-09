# R3 · Tip and hub loss and the high-induction correction

## 1. Problem

Correct [R1](R1_station_balance.md)'s momentum balance for a finite number of blades
(tip and hub loss) and for heavily loaded stations where momentum theory fails.

## 2. Definitions and assumptions

1. The loss factor $F$ multiplies the momentum side (R1.7): the annulus-averaged
   induction is $F$ times the induction at the blade.
2. The high-induction correction replaces (R1.10) when $k > 2/3$, that is $a > 0.4$.
3. Both are opt-in: `loss_model="prandtl"` applies $F$, `"prandtl_buhl"` applies $F$
   and the correction. The default `"none"` is $F = 1$ without correction.

## 3. Derivation

**Prandtl's factor** {cite:p}`burton2011`. For $B$ blades the wake's helical sheets let
the flow round the tip and the root; Prandtl's approximation gives

\begin{equation*}
F_\mathrm{tip} = \frac{2}{\pi} \arccos e^{-f_\mathrm{tip}}, \qquad
f_\mathrm{tip} = \frac{B}{2}\, \frac{R - r}{r\, |\sin\phi|} ,
\tag{R3.1}
\end{equation*}

\begin{equation*}
F_\mathrm{hub} = \frac{2}{\pi} \arccos e^{-f_\mathrm{hub}}, \qquad
f_\mathrm{hub} = \frac{B}{2}\, \frac{r - R_h}{R_h\, |\sin\phi|} ,
\tag{R3.2}
\end{equation*}

\begin{equation*}
F = F_\mathrm{tip}\, F_\mathrm{hub} .
\tag{R3.3}
\end{equation*}

Two limits check (R3.1)–(R3.3): at the tip $f_\mathrm{tip} = 0$ and $F = 0$; as
$\sin\phi \to 0$, $f \to \infty$ and $F \to 1$. $F$ enters (R1.9)–(R1.11) through $k$ and
$k'$.

**High-induction correction.** Above $a \approx 0.4$ the wake is turbulent and the
momentum thrust $4 a (1 - a) F$ falls while measured thrust rises. {cite:t}`buhl2005`
replaces it by a parabola tangent to it at $a = 0.4$ that reaches the measured thrust
coefficient at $a = 1$. Written in Ning's $k$ {cite:p}`ning2014`, with

\begin{equation*}
g_1 = 2Fk - \bigl(\tfrac{10}{9} - F\bigr), \qquad
g_2 = 2Fk - F\bigl(\tfrac43 - F\bigr), \qquad
g_3 = 2Fk - \bigl(\tfrac{25}{9} - 2F\bigr) ,
\tag{R3.4}
\end{equation*}

the axial induction for $k > 2/3$ is

\begin{equation*}
a = \frac{g_1 - \sqrt{g_2}}{g_3}, \qquad \text{or } a = 1 - \frac{1}{2\sqrt{g_2}} \text{ as } g_3 \to 0 ,
\tag{R3.5}
\end{equation*}

the second form being the limit of the first, used when $|g_3| < 10^{-6}$. A limiting
case: at the switch $k = 2/3$ with $F = 1$, $g_1 = 11/9$, $g_2 = 1$, $g_3 = 5/9$ and
$a = 0.4 = k/(1+k)$, so the two branches meet.

## 4. Algorithm

$F$ is evaluated at the current $\phi$ in every step of [R1](R1_station_balance.md)'s
iteration and of [R2](R2_ning_residual.md)'s residual. Under `"prandtl_buhl"` the axial
target is (R1.10) for $k \le 2/3$ and (R3.5) above. The tangential target is (R1.11)
in every model.

## 5. Implementation

`bem.losses.prandtl_factor` is (R3.1)–(R3.3) and `bem.losses.axial_induction`
(R1.10) or (R3.4)–(R3.5); the model is chosen by the `loss_model` argument of
{py:func}`~bem.aerodynamic_load_case`, which records it on the load case with the
per-station $F$ in {py:attr}`~bem.AerodynamicLoadCase.loss_factor`.

## 6. Limits

- Prandtl's factor is an approximation for a lightly loaded rotor with a helical wake
  of constant pitch.
- A station at the tip radius has $F = 0$, so (R1.10) gives $a = 1$ and the relative
  wind vanishes: the station raises `relative velocity vanished`, and with the fallback
  `no blade-element momentum root`. Stations must lie strictly inside the tip (and
  outside the hub) when loss is on.
- Buhl's parabola is an empirical fit to wind-turbine data; its validity for other
  rotors (tidal turbines, propellers) is not established here.
- Prandtl loss needs the outer shape's hub and tip radii; without them it is refused.

## 7. Verification

The closed forms and limits of (R3.1)–(R3.5), and their effect on a solved station:
[V3](../v/V3_losses.md); every model against the predecessor solver:
[V4](../v/V4_native_parity.md).

## 8. References

{cite:t}`burton2011`, section 3.8, for Prandtl's factor; {cite:t}`buhl2005` for the
correction; {cite:t}`ning2014` for both in terms of $k$.
