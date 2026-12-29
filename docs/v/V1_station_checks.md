# V1 · Single stations

## Scope

Checks [R1](../r/R1_station_balance.md) station by station: the momentum balance
(R1.9)–(R1.11) where it has a closed form, the routing of parked and free-stream
stations, the blade-frame transformation (R1.12), and the iteration's history.

## Method

- **Zero lift.** With $C_l = 0$, $C_n = C_d \sin\phi$ and $C_t = -C_d \cos\phi$, so (R1.10)
  and (R1.11) give
  $a = \sigma C_d / (4 \sin\phi + \sigma C_d)$ and $a' = -a$. Both velocity components
  of (R1.1) then scale by $1 - a$, so $\phi$ is the zero-induction angle
  $\operatorname{atan2}(V_x, \Omega r)$ and the balance closes in one line. Two stations,
  $r = 10$ and $20$ m, $c = 1.5$ m, $C_d = 0.04$, $C_m = 0.02$.
- **Parked and pitched.** $\Omega = 0$, $\theta_p = 10°$: $\phi = 90°$, $\alpha = 80°$,
  $F_n = D$, $F_t = L$, and (R1.12) gives $F_Y = -L\cos\theta_p + D\sin\theta_p$,
  $F_X = L\sin\theta_p + D\cos\theta_p$.
- **Parked rotor.** Twelve stations under a sheared axial stream: $F_n = q c C_d$,
  $F_t = q c C_l$ at $\alpha = 90° - \beta$, and zero power.
- **Reversed root inflow.** Yaw with $V_t = -2\Omega r$ inboard of 6 m: those stations are
  flagged free stream and carry the free-stream load; the outboard stations match the
  unyawed rotor.
- **Regression stations.** The RM1 station at $r = 2.35$ m (hub 1 m plus the station at
  1.35 m, $c = 1.610$ m, $\beta = 12.86°$, 0.5 m/s, 11.5 rpm, two blades, seawater) that
  needs more than 80 half-steps; the RM1 cut-in station at 10 m where the induction
  cancels the relative wind.
  <!-- blade-numbers: public-inputs, chord and twist from Bir, Lawson and Li (2011), Table 4; the flow and the constant polar are in the test -->
- **History.** The last row of each station's history is the solved induction and the
  residual (R1.15) never increases.

## Results

<!-- blade-numbers: public-inputs, chord and twist from Bir, Lawson and Li (2011), Table 4; the flow and the constant polar are in the test -->

| Check | Result |
|---|---|
| Zero-lift $a$, $a'$, $\phi$, drag, moment, $F_X$, $F_Y$ against the closed form | $10^{-9}$ relative |
| Parked pitched station against (R1.12) | $10^{-12}$ relative |
| Parked rotor $F_n$, $F_t$; power | $10^{-12}$ relative; exactly zero |
| Reversed root: free-stream load; outboard stations | $10^{-12}$; $10^{-6}$ relative to the unyawed rotor |
| RM1 2.35 m: $a$, $a'$, $\phi$; lift | $0.235580190404$, $-0.002617489547$, $0.134589876552$ to $10^{-12}$; $669.457$ N/m to $10^{-4}$ |
| RM1 cut-in at 10 m | raises `relative velocity vanished`, with the induction on the error |
| History last row against the solved induction | $10^{-12}$ relative |

## Limits

The regression values of the RM1 stations are bem's own and the predecessor's, not an
independent solution; they pin behaviour that was hard to reach (slow convergence,
cancelled wind).

## In CI

| Check | Tolerance in the test |
|---|---|
| Zero lift | $10^{-9}$ relative (`test_uniform_chord_zero_twist_matches_hand_calculation`) |
| Parked pitched station | $10^{-12}$ relative (`test_parked_pitched_station_turns_the_rotor_plane_forces_into_b`) |
| Parked rotor | $10^{-12}$ relative (`test_parked_rotor_is_free_stream_drag`) |
| Reversed root | $10^{-12}$ and $10^{-6}$ relative (`test_reversed_in_plane_inflow_takes_free_stream_loads`) |
| RM1 stations | as above (`test_rm1_radius_2_35_m_reaches_the_annular_balance`, `test_a_cancelled_relative_wind_is_not_accepted`, `test_cut_in_at_3_55_m_keeps_the_induction_that_cancelled_the_wind`) |
| History | $10^{-12}$ relative (`tests/test_convergence_history.py`) |
| Docstring example | runs as a doctest in `docs.yml` |
