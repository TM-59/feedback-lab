# 4. Bode plot and stability margins

A stable loop is not enough: the plant is never exactly the model, so a design also asks how much the gain may grow and how much phase may be lost before the loop starts to oscillate. Both answers can be read off the frequency response of the open loop, which can be measured on a real plant without a model. The model computes the Bode plot and the two margins of a loop, with or without a delay, and compares them with closed forms. Every measured number quoted here is taken from [figures/values.md](figures/values.md), which `make theory-figs` regenerates.

## S07 — The Bode plot adds up the poles and zeros

**Statement.** The open loop $L(s) = c\,\prod_i (s - z_i) / \prod_j (s - p_j)\; e^{-Ts}$ answers a sine of the frequency $\omega$, in the steady state, with the magnitude $\lvert L(i\omega) \rvert$ and the phase $\arg L(i\omega)$, and

$$20\log_{10}\lvert L(i\omega) \rvert = 20\log_{10}\lvert c \rvert + \sum_i 20\log_{10}\lvert i\omega - z_i \rvert - \sum_j 20\log_{10}\lvert i\omega - p_j \rvert,$$

$$\arg L(i\omega) = \arg c + \sum_i \arg(i\omega - z_i) - \sum_j \arg(i\omega - p_j) - \omega T .$$

Every pole at $-a$ turns the slope of the magnitude down by 20 dB per decade above $\omega = a$ and the phase by $-90°$ in all.

![Magnitude of the open loop](figures/bode-magnitude.svg)

![Phase of the open loop](figures/bode-phase.svg)

*Figure: the Bode plot of $L = \sqrt{10} / \big(s(s + 1)(s + 2)\big)$ from `bode`. The dashed line is the gain crossover $\omega_c = 1$ rad/s, where the magnitude is 0 dB; the dots mark the margins of S08.*

**Assumptions and where they break.** The loop is linear and time-invariant, and the steady state exists only if $L$ itself is stable; for an unstable $L$ the response is still defined by the formula but cannot be measured in open loop. The phase is defined up to 360°; the plot starts near $-90°$ for each integrator and follows the curve continuously.

**Derivation outline.** For the input $e^{i\omega t}$ the linear equation of the loop has the solution $L(i\omega)e^{i\omega t}$. The logarithm turns the product into sums; a delay multiplies by $e^{-i\omega T}$, of magnitude 1. See Bode, *Network Analysis and Feedback Amplifier Design* (1945), and Ogata, *Modern Control Engineering*, chapter 7.

**Code.** `loop_response` in `src/bode.c` evaluates $L(i\omega)$, and `bode` returns the magnitude in dB and the continuous phase over a list of frequencies.

**Check.** `test_bode_response`: for $5 / \big(s(s + 1)(s + 2)\big)$ and $-2(s + 1)e^{-0.01s} / \big(s^2(s + 10)\big)$ at 2000 frequencies from $10^{-3}$ to $10^3$ rad/s, magnitude and phase are those of the sums above to $1 \times 10^{-10}$ dB and $1 \times 10^{-10}$ rad. `test_bode_refusals`: frequencies that do not ascend or are not positive, a negative delay and improper transfer functions are refused. Measured: $5.7 \times 10^{-14}$ dB and $3.6 \times 10^{-15}$ rad.

## S08 — Gain margin and phase margin

**Statement.** At the phase crossover $\omega_{180}$, where $L$ is real and negative, and at the gain crossover $\omega_c$, where $\lvert L \rvert = 1$, define

$$GM = \frac{1}{\lvert L(i\omega_{180}) \rvert}, \qquad PM = 180° + \arg L(i\omega_c).$$

Multiplying the gain by $GM$, or adding the delay $PM / \omega_c$, puts a closed-loop pole on the imaginary axis. For standard loops:

| Loop $L(s)$ | $\omega_c$ | $PM$ | $\omega_{180}$ | $GM$ |
|---|---|---|---|---|
| $K / \big(s(s + 1)(s + 2)\big)$ | 1 for $K = \sqrt{10}$ | $45° - \arctan\tfrac12$ for $K = \sqrt{10}$ | $\sqrt 2$ | $6 / K$ |
| $\omega_n^2 / \big(s(s + 2\zeta\omega_n)\big)$ | $\omega_n\rho$, $\rho^2 = \sqrt{1 + 4\zeta^4} - 2\zeta^2$ | $\arctan(2\zeta / \rho)$ | none | $\infty$ |
| $K / (s + 1)^3$ | $\sqrt{K^{2/3} - 1}$ | $180° - 3\arctan\omega_c$ | $\sqrt 3$ | $8 / K$ |
| $K e^{-Ts} / s$ | $K$ | $90° - KT$ | $\pi / (2T)$ | $\pi / (2KT)$ |

The second row links the margin to the step response of S01: for damping ratios up to about 0.6 the phase margin is close to $100\,\zeta$ degrees.

![Phase margin against the damping ratio](figures/bode-damping.svg)

*Figure: the phase margin of $\omega_n^2 / \big(s(s + 2\zeta\omega_n)\big)$ from `loop_margins` (dots), the closed form (line) and the rule $100\,\zeta$ (grey).*

**Assumptions and where they break.** The margins measure robustness only for loops that are stable and have a single crossing of each kind, as here. A loop may have several crossings or need a minimum gain to be stable, and a loop with two good margins can still pass close to $-1$ in between; then the Nyquist plot has to be looked at as a whole. For an unstable closed loop the numbers come out below 1 or negative.

**Derivation outline.** A closed-loop pole at $i\omega$ needs $L(i\omega) = -1$. At $\omega_{180}$ only the magnitude has to be corrected, by $GM$; at $\omega_c$ only the phase, by $-PM$, which a delay $T = PM / \omega_c$ supplies. The entries of the table follow from the magnitudes and angles of S07; for the second row $\lvert L \rvert = 1$ is $x^2 + 4\zeta^2 x = 1$ for $x = (\omega / \omega_n)^2$. See Franklin, Powell and Emami-Naeini, *Feedback Control of Dynamic Systems*, chapter 6.

**Code.** `loop_margins` in `src/bode.c` scans a logarithmic grid of frequencies for sign changes of $\lvert L \rvert - 1$ and of the imaginary part of $L$ where its real part is negative, refines each by bisection and returns the smallest margins.

**Check.** `test_margins_third_order`, `test_margins_second_order` ($\zeta = 0.1, \dots, 0.9$, $\omega_n = 1$ and 10 rad/s) and `test_margins_lag_and_delay` ($K = 2, 6, 10$; $K = 2$, $T = 0.3$ s): crossovers and margins agree with the table to $1 \times 10^{-9}$ (relative). `test_margins_reach_the_limit`: for three loops, the closed loop with the gain multiplied by $GM$ has its rightmost poles on the axis at $i\omega_{180}$, and the delay $PM / \omega_c$ gives $L(i\omega_c) = -1$, both to $1 \times 10^{-9}$. Measured: every entry of the table within $3 \times 10^{-15}$, and the limit within $5 \times 10^{-16}$. For $\zeta$ from 0.05 to 0.60 the phase margin is within 3.32° of the rule $100\,\zeta$.
