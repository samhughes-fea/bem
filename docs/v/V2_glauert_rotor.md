# V2 · The Glauert optimum rotor

## Scope

Checks [R1](../r/R1_station_balance.md), [R2](../r/R2_ning_residual.md) and
[R4](../r/R4_rotor_totals.md) on a whole rotor whose answer is known: the optimum rotor
with wake rotation.

## Method

Glauert's optimum rotor for a design tip-speed ratio $\lambda$ has, at local speed ratio
$\lambda_r = \lambda r / R$, the inflow angle and chord {cite:p}`manwell2009`

\begin{equation*}
\phi = \tfrac23 \arctan\frac{1}{\lambda_r}, \qquad
c = \frac{8 \pi r}{B C_l} (1 - \cos\phi) ,
\end{equation*}

with twist $\beta = \phi - \alpha_d$ for a design lift $C_l = 1$ on a thin aerofoil
($C_l = 2\pi\alpha$, $C_d = 0$). Three blades, $R = 10$ m, unit free stream and density,
200 annuli from $0.02 R$ to $R$, no losses, `fallback="ning"`. The axial induction
should be $1/3$ away from the root and the power coefficient that of the optimum rotor,
tabulated by {cite:t}`manwell2009`, table 3.2: 0.570, 0.582 and 0.585 at $\lambda = 5$,
7.5 and 10.

## Results

<!-- blade-numbers: public-inputs, Glauert's optimum rotor; the RM1 row gives no number -->

| Check | Result |
|---|---|
| $C_P$ at $\lambda = 5$, 7.5, 10 | 0.5704, 0.5808, 0.5852 against 0.570, 0.582, 0.585; all below Betz's 16/27 |
| $\max |a - 1/3|$ for $r > R/2$ | 0.0036, 0.0017, 0.0010 |
| Momentum identity: $B F_n$ against $4\pi r \rho V^2 a(1-a)$, (R1.6) = (R1.7) | $3 \times 10^{-12}$ relative at every station, $\lambda = 6$ |
| Ning's residual (R2.2) at every solved station, $\lambda = 3$, 6, 10 | below $10^{-6}$; $a' > -1$ and $0 < \phi < \pi/2$ everywhere |
| Ning against the iteration where both converge | $\phi$ and $a$ agree to $10^{-6}$ |
| Stations where the iteration settles on a non-solution | refused by default; solved by the fallback (28, 18 and 12 of the 200 stations at $\lambda = 5$, 7.5, 10) |
| RM1 cut-in station, cancelled wind | solved by the fallback with a positive relative wind |

## Limits

The optimum rotor tests the ideal, loss-free, drag-free balance. The difference of
about 0.001 in $C_P$ is the hub sliver below $0.02 R$ and the rounding of the published
table.

## In CI

| Check | Tolerance in the test |
|---|---|
| $C_P$ | 0.01 absolute; below 16/27 (`test_bem_recovers_glauert_optimum`) |
| $a = 1/3$ | 0.02 absolute for $r > 5$ m (`test_bem_recovers_glauert_optimum`) |
| Momentum identity | $10^{-5}$ relative (`test_momentum_identity`) |
| Residual at every station | $10^{-6}$ (`test_every_station_solves_the_bem_residual`) |
| Ning against the iteration | $10^{-6}$ absolute (`test_ning_matches_the_iteration`) |
| Non-solutions refused; fallback | the error and the flags (`test_a_stationary_point_that_is_not_a_solution_is_refused`, `test_ning_solves_a_station_the_iteration_cannot`) |

All in `tests/test_rotor_states.py`.
