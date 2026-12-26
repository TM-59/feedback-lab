# Theory handbook

Why the models are correct, from the repository alone: every law and formula the code relies on, each stated in Markdown **with a figure**, its assumptions, a derivation outline or a reference, the place in the code that implements it, and the test that checks it numerically within a stated tolerance.

- Conventions: SI units; time $t$ in seconds; the unit step starts at $t = 0$ from rest; $\zeta$ is the damping ratio, $\omega_n$ the natural frequency in rad/s, $\sigma = \zeta\omega_n$ and $\omega_d = \omega_n\sqrt{1 - \zeta^2}$; the samples are $y_k = y(k\,\Delta t)$.
- The reference responses are the closed forms, written out in the tests independently of `src/control.c`; every measured quantity (overshoot, peak time, envelope, settling time) is taken from the simulated samples, never from the formulas.
- Figures and the numbers quoted in the text are produced by the code itself: `make theory-figs` rewrites [figures/](figures/) and [figures/values.md](figures/values.md).
- `make theory-check` fails when a statement has no figure, a link or figure is broken, a referenced function or test no longer exists, or a public function is missing from the tables below.

## Pages

1. [Second-order step response and PID tuning](01-second-order-step.md) — overshoot and peak time, the envelope and the settling time, PID gains placed for a chosen damping ratio and natural frequency

## How the pieces depend on each other

```mermaid
flowchart TD
    S01["S01 overshoot exp(-zeta pi / sqrt(1 - zeta^2)), peak time pi / omega_d"] --> S03["S03 PID by pole placement: the tuned loop is the second-order system; integral action removes the offset"]
    S02["S02 envelope exp(-zeta omega_n t), settling time 4 / (zeta omega_n)"] --> S03
```

## Coverage: statement → page → figure → code → test

| ID | Statement | Page | Figure | Code | Test |
|---|---|---|---|---|---|
| S01 | The step response of $\ddot y + 2\zeta\omega_n\dot y + \omega_n^2 y = \omega_n^2$ with $0 < \zeta < 1$ peaks at $t_p = \pi / \omega_d$ with the overshoot $M_p = \exp(-\zeta\pi / \sqrt{1 - \zeta^2})$; for $\zeta \ge 1$ it does not overshoot | [1](01-second-order-step.md) | `figures/step.svg` | `src/control.c#second_order_step`, `src/control.c#extrema` | `tests/test_control.c#test_overshoot_and_peak_time` |
| S02 | $\lvert y - 1 \rvert \le e^{-\zeta\omega_n t} / \sqrt{1 - \zeta^2}$, the extrema decay as $e^{-\zeta\omega_n t}$, and the settling time of four time constants is $4 / (\zeta\omega_n)$; the 2 % settling time is at most $\ln(1 / (0.02\sqrt{1 - \zeta^2})) / (\zeta\omega_n)$ | [1](01-second-order-step.md) | `figures/envelope.svg` | `src/control.c#extrema`, `src/control.c#envelope_rate`, `src/control.c#settling_time` | `tests/test_control.c#test_settling_envelope` |
| S03 | On a mass–damper, $K_p = m\omega_n^2$ and $K_d = 2\zeta\omega_n m - b$ (derivative on the measurement) make the loop the second-order system of S01 and S02; a constant disturbance leaves the offset $d / K_p$, which any stabilising $K_i > 0$ removes | [1](01-second-order-step.md) | `figures/pid.svg` | `src/control.c#pid_place_poles`, `src/control.c#pid_simulate` | `tests/test_control.c#test_pid_pole_placement`, `tests/test_control.c#test_pid_disturbance` |

## Checks and tolerances

Every run uses the fourth-order Runge–Kutta method with $\Delta t = 10^{-3} / \omega_n$. A largest error that is not a number counts as a failure, and every check over a set of cases needs all its cases compared.

| Test | What is compared | Tolerance |
|---|---|---|
| `test_overshoot_and_peak_time` | $\zeta = 0.1, \dots, 0.9$, $\omega_n = 1, 10$ rad/s: the measured overshoot and peak time against $M_p$ and $t_p$, and every sample against the closed form; $\zeta = 1, 1.5$: the largest sample, and at $\zeta = 1$ every sample against $1 - e^{-\omega_n t}(1 + \omega_n t)$; 22 cases compared | 1 %, 1 %, $1 \times 10^{-6}$; $1 + 10^{-9}$, $1 \times 10^{-6}$; exact |
| `test_settling_envelope` | $\zeta = 0.1, \dots, 0.8$, $\omega_n = 1, 10$ rad/s, runs of $4.5\pi / \omega_d$: the number of extrema; $4 / \sigma$ with $\sigma$ fitted through them, against $4 / (\zeta\omega_n)$; every sample against the envelope; the 2 % settling time against the envelope bound; 16 cases compared | at least 3; 1 %; $1 \times 10^{-9}$ above; at most |
| `test_pid_pole_placement` | $m = 2$ kg, $b = 0.5$ N s/m, $(\zeta, \omega_n) = (0.3, 2), (0.5, 4), (0.7, 1)$: the gains against $m\omega_n^2$, $2\zeta\omega_n m - b$ and 0; the measured overshoot, peak time and $4 / \sigma$ against S01 and S02; every sample against the closed form of S01; 3 cases compared | $1 \times 10^{-12}$; 1 %; $1 \times 10^{-6}$; exact |
| `test_pid_disturbance` | the PD loop placed at $\zeta = 0.5$, $\omega_n = 2$ rad/s with $r = 1$ and $d = 4$ N from $t = 10$ s, after 40 s: the offset $y - r$ against $d / K_p$; the same with $K_i = 0.4 (b + K_d) K_p / m$, after 80 s: the offset | 1 %; below $1 \times 10^{-6} d / K_p$ |
| `test_worse_keeps_nan` | the helper `worse` that folds the largest error: `worse(NaN, 1)` and `worse(1, NaN)` are NaN, so an error seeded with NaN for a refused call stays NaN; `worse(1, 2)` and `worse(2, 1)` are 2 | exact |

## Public functions that state no law

These are plumbing; they appear here so that the check can tell "not a law" from "forgotten".

| Function | What it is |
|---|---|
| `src/svg.c#svg_plot` | writes the line and point charts of this handbook (`make theory-figs`) |
