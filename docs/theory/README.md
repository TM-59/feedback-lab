# Theory handbook

Why the models are correct, from the repository alone: every law and formula the code relies on, each stated in Markdown **with a figure**, its assumptions, a derivation outline or a reference, the place in the code that implements it, and the test that checks it numerically within a stated tolerance.

- Conventions: SI units; time $t$ in seconds; the unit step starts at $t = 0$ from rest; $\zeta$ is the damping ratio, $\omega_n$ the natural frequency in rad/s, $\sigma = \zeta\omega_n$ and $\omega_d = \omega_n\sqrt{1 - \zeta^2}$; the samples are $y_k = y(k\,\Delta t)$.
- The reference responses are the closed forms, written out in the tests independently of `src/control.c`; every measured quantity (overshoot, peak time, envelope, settling time) is taken from the simulated samples, never from the formulas.
- Figures and the numbers quoted in the text are produced by the code itself: `make theory-figs` rewrites [figures/](figures/) and [figures/values.md](figures/values.md).
- `make theory-check` fails when a statement has no figure, a link or figure is broken, a referenced function or test no longer exists, or a public function is missing from the tables below.

## Pages

1. [Second-order step response and PID tuning](01-second-order-step.md) — overshoot and peak time, the envelope and the settling time, PID gains placed for a chosen damping ratio and natural frequency
2. [The Routh–Hurwitz stability criterion](02-routh-hurwitz.md) — the number of unstable roots from the coefficients, the special cases, the limits of a gain
3. [The root locus](03-root-locus.md) — the angle and magnitude conditions, where the branches start and end, asymptotes and breakaway points
4. [Bode plot and stability margins](04-bode-margins.md) — magnitude and phase of the open loop, how much gain and phase may be lost
5. [The Nyquist stability criterion](05-nyquist.md) — stability as a count of turns around $-1$, for unstable plants and delays
6. [Controllability and pole placement](06-state-feedback.md) — when the input reaches every state, and the feedback that puts all poles where they are wanted

## How the pieces depend on each other

```mermaid
flowchart TD
    S01["S01 overshoot exp(-zeta pi / sqrt(1 - zeta^2)), peak time pi / omega_d"] --> S03["S03 PID by pole placement: the tuned loop is the second-order system; integral action removes the offset"]
    S02["S02 envelope exp(-zeta omega_n t), settling time 4 / (zeta omega_n)"] --> S03
    S04["S04 Routh: sign changes in the first column = roots in the right half-plane"] --> S03
    S05["S05 root locus: angle of G = 180 degrees, K = 1 / abs(G)"] --> S06["S06 branches from the poles to the zeros or the asymptotes"]
    S04 --> S05
    S07["S07 Bode plot: magnitudes and angles of the poles and zeros add up"] --> S08["S08 gain margin and phase margin"]
    S01 --> S08
    S05 --> S08
    S09["S09 Nyquist: unstable closed-loop poles = unstable open-loop poles + clockwise turns around -1"] --> S10["S10 integrator with delay: stable for K T below pi / 2"]
    S08 --> S09
    S04 --> S09
    S11["S11 controllable: b, A b, ..., A^(n-1) b span the state space"] --> S12["S12 Ackermann: one feedback gives any characteristic polynomial"]
    S02 --> S12
```

## Coverage: statement → page → figure → code → test

| ID | Statement | Page | Figure | Code | Test |
|---|---|---|---|---|---|
| S01 | The step response of $\ddot y + 2\zeta\omega_n\dot y + \omega_n^2 y = \omega_n^2$ with $0 < \zeta < 1$ peaks at $t_p = \pi / \omega_d$ with the overshoot $M_p = \exp(-\zeta\pi / \sqrt{1 - \zeta^2})$; for $\zeta \ge 1$ it does not overshoot | [1](01-second-order-step.md) | `figures/step.svg` | `src/control.c#second_order_step`, `src/control.c#extrema` | `tests/test_control.c#test_overshoot_and_peak_time` |
| S02 | $\lvert y - 1 \rvert \le e^{-\zeta\omega_n t} / \sqrt{1 - \zeta^2}$, the extrema decay as $e^{-\zeta\omega_n t}$, and the settling time of four time constants is $4 / (\zeta\omega_n)$; the 2 % settling time is at most $\ln(1 / (0.02\sqrt{1 - \zeta^2})) / (\zeta\omega_n)$ | [1](01-second-order-step.md) | `figures/envelope.svg` | `src/control.c#extrema`, `src/control.c#envelope_rate`, `src/control.c#settling_time` | `tests/test_control.c#test_settling_envelope` |
| S03 | On a mass–damper, $K_p = m\omega_n^2$ and $K_d = 2\zeta\omega_n m - b$ (derivative on the measurement) make the loop the second-order system of S01 and S02; a constant disturbance leaves the offset $d / K_p$, which any stabilising $K_i > 0$ removes | [1](01-second-order-step.md) | `figures/pid.svg` | `src/control.c#pid_place_poles`, `src/control.c#pid_simulate` | `tests/test_control.c#test_pid_pole_placement`, `tests/test_control.c#test_pid_disturbance` |
| S04 | The number of roots of a polynomial with a positive real part equals the number of sign changes in the first column of Routh's array; $s^3 + as^2 + bs + c$ is stable exactly when $a, b, c > 0$ and $ab > c$ | [2](02-routh-hurwitz.md) | `figures/routh-region.svg`, `figures/routh-gain.svg` | `src/routh.c#routh_rhp_roots` | `tests/test_routh.c#test_routh_count_random`, `tests/test_routh.c#test_routh_count_known_roots`, `tests/test_routh.c#test_routh_special_cases`, `tests/test_routh.c#test_routh_gain_limit` |
| S05 | A point is a closed-loop pole for some gain $K > 0$ exactly when the angles from the zeros minus those from the poles add up to 180°, and then $K = 1 / \lvert G(s) \rvert$; the poles form continuous branches | [3](03-root-locus.md) | `figures/locus-third-order.svg` | `src/tf.c#tf_closed_loop`, `src/locus.c#root_locus` | `tests/test_locus.c#test_locus_conditions`, `tests/test_locus.c#test_locus_branches`, `tests/test_locus.c#test_locus_refusals` |
| S06 | The branches start at the open-loop poles and end at the zeros or along asymptotes at $(2k + 1)\,180° / (n - m)$ through $(\sum p_j - \sum z_i) / (n - m)$, and meet where $\mathrm{d}K / \mathrm{d}s = 0$ | [3](03-root-locus.md) | `figures/locus-circle.svg` | `src/locus.c#locus_asymptotes`, `src/locus.c#locus_breakaway` | `tests/test_locus.c#test_locus_ends`, `tests/test_locus.c#test_locus_closed_forms` |
| S07 | The magnitude in dB and the phase of $L(i\omega)$ are the sums over its zeros minus the sums over its poles; a delay $T$ only takes $\omega T$ off the phase | [4](04-bode-margins.md) | `figures/bode-magnitude.svg`, `figures/bode-phase.svg` | `src/bode.c#loop_response`, `src/bode.c#bode` | `tests/test_bode.c#test_bode_response`, `tests/test_bode.c#test_bode_refusals` |
| S08 | Multiplying the gain by $GM = 1 / \lvert L(i\omega_{180}) \rvert$ or adding the delay $PM / \omega_c$ puts a closed-loop pole on the imaginary axis; margins and crossovers of four standard loops in closed form | [4](04-bode-margins.md) | `figures/bode-damping.svg` | `src/bode.c#loop_margins` | `tests/test_bode.c#test_margins_third_order`, `tests/test_bode.c#test_margins_second_order`, `tests/test_bode.c#test_margins_lag_and_delay`, `tests/test_bode.c#test_margins_reach_the_limit` |
| S09 | With $P$ unstable open-loop poles and $N$ clockwise turns of $L(s)$ around $-1$ along the edge of the right half-plane, the closed loop has $Z = N + P$ unstable poles | [5](05-nyquist.md) | `figures/nyquist-curves.svg` | `src/nyquist.c#nyquist_count` | `tests/test_nyquist.c#test_nyquist_known_loops`, `tests/test_nyquist.c#test_nyquist_random_loops`, `tests/test_nyquist.c#test_nyquist_gain_margin`, `tests/test_nyquist.c#test_nyquist_refusals` |
| S10 | $Ke^{-Ts} / s$ under unity feedback is stable exactly for $KT < \pi / 2$ and has $2\lceil (KT - \pi / 2) / 2\pi \rceil$ unstable poles beyond | [5](05-nyquist.md) | `figures/nyquist-delay.svg` | `src/nyquist.c#nyquist_count` | `tests/test_nyquist.c#test_nyquist_delay` |
| S11 | A plant with one input is controllable exactly when $\mathcal{C} = (b, Ab, \dots, A^{n-1}b)$ is invertible; otherwise some pole stays where it is under every feedback | [6](06-state-feedback.md) | `figures/state-controllability.svg` | `src/state.c#controllability_matrix`, `src/state.c#controllability` | `tests/test_state.c#test_state_uncontrollable`, `tests/test_state.c#test_state_refusals` |
| S12 | $k = (0, \dots, 0, 1)\,\mathcal{C}^{-1}\,p(A)$ is the only feedback that gives $A - bk$ the characteristic polynomial $p$ | [6](06-state-feedback.md) | `figures/state-poles.svg` | `src/state.c#place_poles`, `src/state.c#closed_loop_matrix` | `tests/test_state.c#test_state_closed_forms`, `tests/test_state.c#test_state_placement` |

## Checks and tolerances

Every run uses the fourth-order Runge–Kutta method with $\Delta t = 10^{-3} / \omega_n$. A largest error that is not a number counts as a failure, and every check over a set of cases needs all its cases compared.

| Test | What is compared | Tolerance |
|---|---|---|
| `test_overshoot_and_peak_time` | $\zeta = 0.1, \dots, 0.9$, $\omega_n = 1, 10$ rad/s: the measured overshoot and peak time against $M_p$ and $t_p$, and every sample against the closed form; $\zeta = 1, 1.5$: the largest sample, and at $\zeta = 1$ every sample against $1 - e^{-\omega_n t}(1 + \omega_n t)$; 22 cases compared | 1 %, 1 %, $1 \times 10^{-6}$; $1 + 10^{-9}$, $1 \times 10^{-6}$; exact |
| `test_settling_envelope` | $\zeta = 0.1, \dots, 0.8$, $\omega_n = 1, 10$ rad/s, runs of $4.5\pi / \omega_d$: the number of extrema; $4 / \sigma$ with $\sigma$ fitted through them, against $4 / (\zeta\omega_n)$; every sample against the envelope; the 2 % settling time against the envelope bound; 16 cases compared | at least 3; 1 %; $1 \times 10^{-9}$ above; at most |
| `test_pid_pole_placement` | $m = 2$ kg, $b = 0.5$ N s/m, $(\zeta, \omega_n) = (0.3, 2), (0.5, 4), (0.7, 1)$: the gains against $m\omega_n^2$, $2\zeta\omega_n m - b$ and 0; the measured overshoot, peak time and $4 / \sigma$ against S01 and S02; every sample against the closed form of S01; 3 cases compared | $1 \times 10^{-12}$; 1 %; $1 \times 10^{-6}$; exact |
| `test_pid_disturbance` | the PD loop placed at $\zeta = 0.5$, $\omega_n = 2$ rad/s with $r = 1$ and $d = 4$ N from $t = 10$ s, after 40 s: the offset $y - r$ against $d / K_p$; the same with $K_i = 0.4 (b + K_d) K_p / m$, after 80 s: the offset | 1 %; below $1 \times 10^{-6} d / K_p$ |
| `test_known_roots`, `test_drawn_roots`, `test_eigenvalues` | `src/poly.c`: the roots of $s(s + 2)(s^2 + 2s + 10)$ and $s^6 - 1$; of 2000 polynomials of degree 2 to 8 from roots drawn at least 0.2 apart, and the residuals; the eigenvalues of a full matrix similar to one with $1, 2, 3 \pm 4i$ | $1 \times 10^{-13}$; $1 \times 10^{-8}$, $1 \times 10^{-14}$; $1 \times 10^{-12}$ |
| `test_routh_count_random` | 5000 polynomials of degree 2 to 10 with coefficients from $[-1, 1)$: the count against the eigenvalues of the companion matrix with a positive real part; how many are left out as closer than $10^{-6}$ to the axis | exact; at most 1 % |
| `test_routh_count_known_roots` | 5000 polynomials of degree 1 to 9 multiplied out from drawn roots: the count | exact |
| `test_routh_special_cases` | a zero pivot, vanishing rows, a root at the origin, a negative leading coefficient, bad input: the count and the number of vanished rows | exact |
| `test_routh_gain_limit` | $K / \big(s(s + 1)(s + 2)\big)$ at $K = 6 \pm 10^{-9}$, 6 and $-10^{-9}$; 1000 random cubics against $a, b, c > 0$, $ab > c$ | exact |
| `test_locus_conditions` | five loops of order 2 to 4, 121 gains from $10^{-3}$ to $10^3$: the angle condition and the gain from the distances at every computed pole | $1 \times 10^{-6}$ rad; $1 \times 10^{-6}$ |
| `test_locus_branches` | the same loops, 121 gains from $10^{-2}$ to $10^2$: the largest step along a branch over $1 + \lvert s \rvert$ | 0.25 |
| `test_locus_ends` | the same loops, gains from $10^{-9}$ to $10^9$: the first poles against the open-loop poles; the last ones against the zeros and against the direction and distance of the asymptotes; their common point and angles | $1 \times 10^{-8}$; $1 \times 10^{-7}$, $1 \times 10^{-3}$ rad, 1 %; $1 \times 10^{-12}$ |
| `test_locus_closed_forms` | breakaway points and gains of $1 / \big(s(s + 1)(s + 2)\big)$ and $(s + 2) / \big(s(s + 1)\big)$; the complex poles of the second on the circle of radius $\sqrt 2$ about $-2$; the pole $i\sqrt 2$ of the first at $K = 6$ | $1 \times 10^{-9}$ each |
| `test_locus_refusals` | a valid loop is solved; a negative gain, an improper transfer function and a negative leading ratio return $-1$ | exact |
| `test_bode_response` | two loops, one with a delay, two integrators and a negative gain, 2000 frequencies over six decades: magnitude and phase against the sums | $1 \times 10^{-10}$ dB; $1 \times 10^{-10}$ rad |
| `test_margins_third_order` | $\sqrt{10} / \big(s(s + 1)(s + 2)\big)$: crossovers 1 and $\sqrt 2$ rad/s, margins $45° - \arctan\tfrac12$ and $6 / \sqrt{10}$ | $1 \times 10^{-9}$ |
| `test_margins_second_order` | $\omega_n^2 / \big(s(s + 2\zeta\omega_n)\big)$ for nine damping ratios and two frequencies: crossover and phase margin; no phase crossover | $1 \times 10^{-9}$; exact |
| `test_margins_lag_and_delay` | $K / (s + 1)^3$ for $K = 2, 6, 10$ and $2e^{-0.3s} / s$: both crossovers and margins | $1 \times 10^{-9}$ |
| `test_margins_reach_the_limit` | three loops: rightmost poles of the closed loop at the gain margin against $i\omega_{180}$; $L(i\omega_c) + 1$ with the delay $PM / \omega_c$ | $1 \times 10^{-9}$ |
| `test_bode_refusals` | frequencies that do not ascend or are not positive, a negative delay, an improper transfer function and an empty range return $-1$ | exact |
| `test_nyquist_known_loops` | twelve loops worked out by hand, with unstable plants, integrators, poles at $\pm i$, positive feedback: turns and unstable poles | exact |
| `test_nyquist_random_loops` | 2000 random loops of order 1 to 6, half with an integrator: $Z$ and $N$ against the roots of the characteristic polynomial; how many are left out as closer than $10^{-4}$ to the axis | exact; at most 2 % |
| `test_nyquist_delay` | $Ke^{-s} / s$ for 400 gains up to 40 and at $(\pi / 2)(1 \mp 10^{-6})$: the count | exact |
| `test_nyquist_gain_margin` | three loops with and without a delay at $GM\,(1 \mp 10^{-6})$: 0 and 2 unstable poles | exact |
| `test_nyquist_refusals` | a negative delay, improper loops, a delay with as many zeros as poles, closed-loop poles on the axis return $-1$ | exact |
| `test_state_closed_forms` | the double integrator: controllability matrix, gains $(2, 2)$ for $-1 \pm i$; a diagonal plant with four states against its closed-form gains | exact, $1 \times 10^{-14}$; $1 \times 10^{-12}$ |
| `test_state_placement` | 1000 random plants with 2 to 4 states: eigenvalues of $A - bk$ against the targets, for gains up to 100 and above; how many need larger gains and how many are left out | $1 \times 10^{-9}$, $1 \times 10^{-7}$; at most 25 % each |
| `test_state_uncontrollable` | 300 random plants with a mode the input does not reach: controllability; the pole of the mode under a random feedback; refusal | $1 \times 10^{-13}$; $1 \times 10^{-9}$; exact |
| `test_state_refusals` | a leading coefficient other than 1, entries that are not finite, an input that does nothing, bad sizes | exact |
| `test_worse_keeps_nan` | the helper `worse` that folds the largest error: `worse(NaN, 1)` and `worse(1, NaN)` are NaN, so an error seeded with NaN for a refused call stays NaN; `worse(1, 2)` and `worse(2, 1)` are 2 | exact |

## Public functions that state no law

These are plumbing; they appear here so that the check can tell "not a law" from "forgotten".

| Function | What it is |
|---|---|
| `src/poly.c#poly_eval`, `src/poly.c#eigenvalues`, `src/poly.c#poly_roots` | the value of a polynomial, the eigenvalues of a real matrix and the roots of a polynomial, checked by `tests/test_poly.c` |
| `src/tf.c#tf_valid`, `src/tf.c#tf_at` | whether a transfer function is proper with finite coefficients; its value at a complex $s$ |
| `src/svg.c#svg_plot` | writes the line and point charts of this handbook (`make theory-figs`) |
