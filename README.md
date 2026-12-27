# feedback-lab

Control engineering in C11: PID loops, root locus, frequency response, state space and Kalman filtering, each checked against theory.

Plain C11 with only `libm`. Every law, formula or theorem the code relies on is stated in the theory handbook ([docs/theory](docs/theory/README.md)) with a figure, the function that implements it and the test that checks it numerically.

## Models

### Second-order step response and PID tuning

The system $\ddot y + 2\zeta\omega_n\dot y + \omega_n^2 y = \omega_n^2 u$ answers a unit step with the overshoot $\exp(-\zeta\pi / \sqrt{1 - \zeta^2})$ at the peak time $\pi / \omega_d$, $\omega_d = \omega_n\sqrt{1 - \zeta^2}$, and its error decays inside the envelope $e^{-\zeta\omega_n t}$, which gives the settling time $4 / (\zeta\omega_n)$. On a mass–damper, the PID gains $K_p = m\omega_n^2$ and $K_d = 2\zeta\omega_n m - b$ (derivative on the measurement) place the closed loop at any chosen $\zeta$ and $\omega_n$; integral action then removes the offset a constant disturbance leaves. The responses are integrated by the fourth-order Runge–Kutta method and every quantity is measured from the samples ([src/control.c](src/control.c), theory in [docs/theory/01-second-order-step.md](docs/theory/01-second-order-step.md)).

![Step responses of the second-order system for several damping ratios](docs/theory/figures/step.svg)

![PD and PID loops answering a set-point step and a disturbance step](docs/theory/figures/pid.svg)

What `make test` compares with theory (measured on the current code; $\Delta t = \omega_n^{-1} \times 10^{-3}$):

| Check | Measured | Theory | Tolerance |
|---|---|---|---|
| Overshoot, $\zeta = 0.1, \dots, 0.9$, $\omega_n = 1, 10$ rad/s (18 cases) | largest relative difference $8.6 \times 10^{-11}$ | $\exp(-\zeta\pi / \sqrt{1 - \zeta^2})$ | 1 % |
| Peak time, same cases | largest relative difference $5.1 \times 10^{-8}$ | $\pi / \omega_d$ | 1 % |
| Settling time from the measured extrema, $\zeta = 0.1, \dots, 0.8$ (16 cases) | largest relative difference $2.1 \times 10^{-8}$ | $4 / (\zeta\omega_n)$ | 1 % |
| Samples against the closed-form response | largest difference $2.7 \times 10^{-14}$ | $1 - e^{-\sigma t}(\cos \omega_d t + (\sigma / \omega_d)\sin \omega_d t)$ | $1 \times 10^{-6}$ |
| PID gains placed on $m = 2$ kg, $b = 0.5$ N s/m, three targets | overshoot within $5.6 \times 10^{-11}$, settling time within $9.2 \times 10^{-9}$ | the second-order formulas | 1 % |
| PD offset under a 4 N disturbance | 0.5 m, relative $2.2 \times 10^{-13}$ | $d / K_p = 0.5$ m | 1 % |
| PID offset under the same disturbance | $2.1 \times 10^{-13}$ of $d / K_p$ | 0 | below $1 \times 10^{-6}$ |

The 2 % settling time is not the rule $4 / (\zeta\omega_n)$: measured, it is 0.75 to 1.05 times it for $\zeta = 0.1, \dots, 0.8$.

### Routh–Hurwitz stability criterion

`routh_rhp_roots` counts the roots of a characteristic polynomial in the right half-plane from the sign changes in the first column of Routh's array, without finding a root, and handles zero pivots and vanishing rows ([src/routh.c](src/routh.c), theory in [docs/theory/02-routh-hurwitz.md](docs/theory/02-routh-hurwitz.md)).

![Number of unstable roots of a cubic over the plane of two coefficients](docs/theory/figures/routh-region.svg)

| Check | Result |
|---|---|
| 5000 random polynomials of degree 2 to 10 against the eigenvalues of the companion matrix | 5000 of 5000 counts equal |
| 5000 polynomials multiplied out from known roots | 5000 of 5000 counts equal |
| The loop $K / \big(s(s + 1)(s + 2)\big)$, stable for $0 < K < 6$ | 0 unstable roots at $K = 6 - 10^{-9}$, 2 at $K = 6 + 10^{-9}$ |

### Root locus

`root_locus` follows the closed-loop poles of $K\,G(s)$ under unity feedback along their branches as the gain grows; `locus_asymptotes` and `locus_breakaway` give the features that are drawn by hand ([src/locus.c](src/locus.c), theory in [docs/theory/03-root-locus.md](docs/theory/03-root-locus.md)).

![Root locus of K / (s (s + 1)(s + 2))](docs/theory/figures/locus-third-order.svg)

| Check | Measured | Tolerance |
|---|---|---|
| Angle condition at every pole, five loops, gains $10^{-3}$ to $10^3$ | within $2.5 \times 10^{-11}$ rad of 180° | $1 \times 10^{-6}$ rad |
| Magnitude condition at every pole | gain within $1.0 \times 10^{-10}$ (relative) | $1 \times 10^{-6}$ |
| $K / \big(s(s + 1)(s + 2)\big)$: breakaway point | $-0.422649731$ at $K = 0.384900179$ | $-1 + 1/\sqrt 3$, $2 / (3\sqrt 3)$ to $1 \times 10^{-9}$ |
| The same loop at $K = 6$ | poles at $\pm 1.414214\,i$ | $\pm i\sqrt 2$ to $1 \times 10^{-9}$ |

### Bode plot and stability margins

`bode` returns the magnitude and the continuous phase of an open loop with or without a delay, and `loop_margins` the gain margin, the phase margin and their crossover frequencies ([src/bode.c](src/bode.c), theory in [docs/theory/04-bode-margins.md](docs/theory/04-bode-margins.md)).

![Phase of the open loop with the phase margin](docs/theory/figures/bode-phase.svg)

| Loop | Quantity | Measured | Closed form |
|---|---|---|---|
| $\sqrt{10} / \big(s(s + 1)(s + 2)\big)$ | gain crossover | 1.000000000 rad/s | 1 |
| | phase margin | 18.434949° | $45° - \arctan\tfrac12$ |
| | phase crossover | 1.414213562 rad/s | $\sqrt 2$ |
| | gain margin | 1.897366596 (5.563 dB) | $6 / \sqrt{10}$ |
| $\omega_n^2 / \big(s(s + 2\zeta\omega_n)\big)$, $\zeta = 0.5$ | phase margin | 51.8273° | $\arctan(2\zeta / \rho)$ |

### Nyquist stability criterion

`nyquist_count` follows the open loop along the edge of the right half-plane, counts its turns around $-1$ and returns the number of unstable closed-loop poles, for unstable plants and loops with a delay as well ([src/nyquist.c](src/nyquist.c), theory in [docs/theory/05-nyquist.md](docs/theory/05-nyquist.md)).

![Nyquist curves of K / (s + 1)^3 for two gains near the point -1](docs/theory/figures/nyquist-curves.svg)

| Check | Result |
|---|---|
| 2000 random loops of order 1 to 6 against the roots of the characteristic polynomial | 2000 of 2000 counts equal, none left out |
| $Ke^{-s} / s$, 400 gains up to 40 against the closed form | 400 of 400 counts equal |
| Three loops just below and above their gain margin, with and without a delay | 0 and 2 unstable poles, 12 of 12 |

### Controllability and pole placement

`controllability` measures how far a state-space model with one input is from being uncontrollable, and `place_poles` computes the state feedback that puts all closed-loop poles on given targets ([src/state.c](src/state.c), theory in [docs/theory/06-state-feedback.md](docs/theory/06-state-feedback.md)).

![Poles of an unstable plant before and after state feedback](docs/theory/figures/state-poles.svg)

| Check | Measured | Tolerance |
|---|---|---|
| 774 random plants with gains up to 100: poles against targets | within $3.2 \times 10^{-12}$ | $1 \times 10^{-9}$ |
| 218 random plants with larger gains | within $2.3 \times 10^{-9}$ | $1 \times 10^{-7}$ |
| 300 plants with a mode the input does not reach | all refused; the mode moves by $5.3 \times 10^{-14}$ under feedback | exact; $1 \times 10^{-9}$ |

## Running

```sh
make               # build the tests and the figure generator
make test          # the models against theory (under a second)
make check         # build, tests and the theory handbook check
make theory-figs   # regenerate docs/theory/figures and values.md
make theory-check  # docs/theory against the code
```

Needs a C11 compiler and `make`; the handbook check needs Python 3 (standard library only).

## Planned models

Control engineering: Linear quadratic regulator, Kalman filter, Inverted pendulum on a cart.

## License

MIT, see [LICENSE](LICENSE).
