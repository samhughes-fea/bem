# R2 · Ning's guaranteed-convergence residual

## 1. Problem

Solve the station balance of [R1](R1_station_balance.md) where its fixed-point
iteration fails or settles on a point that is not a solution, by a method that finds a
root whenever one exists.

## 2. Definitions and assumptions

1. [R1](R1_station_balance.md)'s assumptions, with $V_x > 0$ and $V_y > 0$ (a rotating
   station inside the annular momentum domain).
2. $k(\phi)$ and $k'(\phi)$ of (R1.9) and (R1.11), with the polar evaluated at
   $\alpha = \phi - \beta - \theta_p$ and $F$ at $\phi$.
3. In the windmill state $\phi \in (0, \pi/2]$; in the propeller-brake state
   $\phi \in [-\pi/4, 0)$.

## 3. Derivation

{cite:t}`ning2014` eliminates the inductions and writes the balance as one equation in
$\phi$. From (R1.1) and (R1.2), $\tan\phi = U_a / U_t$, which rearranges to

\begin{equation*}
\frac{\sin\phi}{1 - a} = \frac{V_x}{V_y}\, \frac{\cos\phi}{1 + a'} .
\tag{R2.1}
\end{equation*}

(R1.11) gives $1/(1 + a') = 1 - k'$, and (R1.9) gives $1/(1 - a) = 1 + k$. Substituting
both, and $k' \cos\phi = \sigma C_t / (4 F \sin\phi)$, gives the windmill residual

\begin{equation*}
\mathcal R(\phi) = \frac{\sin\phi}{1 - a(\phi)} - \frac{V_x}{V_y}\Bigl(\cos\phi - \frac{\sigma C_t}{4 F \sin\phi}\Bigr),
\qquad \phi > 0 ,
\tag{R2.2}
\end{equation*}

with $1/(1 - a) = 1 + k$ under classical momentum and the inverse of [R3](R3_losses.md)'s
corrected $a$ above the switch. A root of (R2.2) is a solution of (R1.9)–(R1.11), and
$\mathcal R$ is continuous between its singularities, so a sign change brackets a
solution. In the propeller-brake state the momentum relation is written with
$a = k/(k - 1)$, and the residual becomes

\begin{equation*}
\mathcal R_b(\phi) = \sin\phi\,(1 - k) - \frac{V_x}{V_y} \cos\phi\, (1 - k'),
\qquad \phi < 0 .
\tag{R2.3}
\end{equation*}

At the root the inductions follow from $k$ and $k'$:

\begin{equation*}
a = \begin{cases} k/(1 + k) \text{ or [R3]'s corrected value} & \phi > 0, \\ k/(k - 1) & \phi < 0, \end{cases}
\qquad a' = \frac{k'}{1 - k'} .
\tag{R2.4}
\end{equation*}

## 4. Algorithm

| Step | Operation |
|---|---|
| Scan | evaluate (R2.2) on 159 points: 40 geometric from $10^{-6}$ to $0.05$ rad, where classical momentum sends $\mathcal R \to +\infty$ as $\phi \to 0^+$, then uniform to $\pi/2$ |
| Bracket | every interval whose ends are finite and of opposite sign |
| Solve | Brent's method on each bracket {cite:p}`brent1973`, stopping when the step is below $\tfrac12(10^{-14} + 4 \epsilon_\mathrm{mach} |\phi|)$, at most 100 iterations |
| Choose | the largest root (the lowest induction) |
| Brake | with no windmill root, Brent on (R2.3) over $[-\pi/4, -10^{-6}]$; no sign change there raises `no blade-element momentum root` |
| Close | (R2.4), then [R1](R1_station_balance.md)'s loads at those inductions |

The same residual (R2.2) is [R1](R1_station_balance.md)'s acceptance test for a
converged iterate.

## 5. Implementation

`bem.ning.solve_ning` (scan, bracket, choose), `windmill_residual` (R2.2),
`brake_residual` (R2.3) and `brent`, the same algorithm and stopping rule as SciPy's
`brentq`. {py:func}`~bem.aerodynamic_load_case` calls it with `fallback="ning"` and
marks the station in {py:attr}`~bem.AerodynamicLoadCase.used_fallback`.

## 6. Limits

- Two roots inside one scan interval give no sign change and are missed; the grid is
  fine near $\phi = 0$, where that is most likely.
- Choosing the largest root picks the lightly loaded solution where several exist.
- The propeller-brake bracket stops at $-45°$.
- Outside the annular momentum domain ($V_x \le 0$ or $V_y \le 0$) the residual is not
  used; [R1](R1_station_balance.md)'s free-stream load is.

## 7. Verification

Ning against the iteration where both converge, stations only Ning solves, and the
residual at every station: [V2](../v/V2_glauert_rotor.md). The fallback and
propeller-brake paths against the predecessor solver: [V4](../v/V4_native_parity.md).

## 8. References

{cite:t}`ning2014` for the residual and its bracketing; {cite:t}`brent1973` for the
root finder.
