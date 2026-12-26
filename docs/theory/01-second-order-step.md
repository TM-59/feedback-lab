# 1. Second-order step response and PID tuning

Many closed loops behave like a mass on a spring with a damper: a position servo, a cruise control, a temperature loop with one dominant lag. Their response to a step in the set point is fixed by two numbers, the damping ratio $\zeta$ and the natural frequency $\omega_n$, and the classical design rules read the overshoot and the settling time straight off them. A PID controller can place those two numbers where the designer wants them. The model simulates the second-order system and a PID loop around a mass–damper by the classical fourth-order Runge–Kutta method and measures the response the way an engineer would, from the samples. Every measured number quoted here is taken from [figures/values.md](figures/values.md), which `make theory-figs` regenerates.

## S01 — Overshoot exp(−ζπ/√(1−ζ²)) and peak time π/ω_d

**Statement.** The system $\ddot y + 2\zeta\omega_n \dot y + \omega_n^2 y = \omega_n^2 u$, started at rest, answers the unit step $u = 1$ with $0 < \zeta < 1$ by

$$y(t) = 1 - e^{-\sigma t}\left(\cos \omega_d t + \frac{\sigma}{\omega_d} \sin \omega_d t\right), \qquad \sigma = \zeta\omega_n, \quad \omega_d = \omega_n\sqrt{1 - \zeta^2}.$$

Its first maximum comes at the peak time $t_p = \pi / \omega_d$ and overshoots the final value 1 by

$$M_p = y(t_p) - 1 = \exp\!\left(-\frac{\zeta\pi}{\sqrt{1 - \zeta^2}}\right).$$

For $\zeta \ge 1$ the response rises monotonically to 1 without overshoot; at $\zeta = 1$ it is $y = 1 - e^{-\omega_n t}(1 + \omega_n t)$.

![Step responses of the second-order system for several damping ratios](figures/step.svg)

*Figure: the simulated step response for $\zeta = 0.1, 0.3, 0.5, 0.7$ and $1$ with $\omega_n = 1$ rad/s; the dots mark the peaks measured from the samples.*

**Assumptions and where they break.** The system is linear and time-invariant with constant coefficients and starts at rest. The formula is the overshoot of the pure second-order transfer function $\omega_n^2 / (s^2 + 2\zeta\omega_n s + \omega_n^2)$: a zero in the numerator, as from a PD controller acting on the error, or a third pole nearby changes the overshoot, which is why the loop of S03 takes the derivative of the measurement. Saturation of the actuator also breaks it.

**Derivation outline.** The characteristic roots are $-\sigma \pm i\omega_d$; the particular solution is 1, and $y(0) = \dot y(0) = 0$ fix the two constants. Then $\dot y(t) = (\omega_n^2 / \omega_d)\, e^{-\sigma t} \sin \omega_d t$, which vanishes first at $t = \pi / \omega_d$, and substituting gives $y(t_p) = 1 + e^{-\sigma\pi / \omega_d}$. See Ogata, *Modern Control Engineering*, 5th edition, section 5-3, or Franklin, Powell and Emami-Naeini, *Feedback Control of Dynamic Systems*, section 3.4.

**Code.** `second_order_step` in `src/control.c` integrates the system by the classical fourth-order Runge–Kutta method and returns the samples $y_k = y(k\,\Delta t)$; `extrema` finds the local extrema of the samples and refines each with the parabola through three samples, giving its time and $\lvert y - 1 \rvert$; the first is the peak.

**Check.** `test_overshoot_and_peak_time`: for $\zeta = 0.1, 0.2, \dots, 0.9$ and $\omega_n = 1$ and 10 rad/s with $\Delta t = 10^{-3} / \omega_n$, the measured overshoot and peak time are within 1 % of $M_p$ and $t_p$, and every sample is within $1 \times 10^{-6}$ of the closed form; for $\zeta = 1$ and $1.5$ no sample exceeds $1 + 10^{-9}$, and at $\zeta = 1$ every sample is within $1 \times 10^{-6}$ of $1 - e^{-\omega_n t}(1 + \omega_n t)$. All 22 cases must be compared. Measured: overshoot within $8.6 \times 10^{-11}$ and peak time within $5.1 \times 10^{-8}$ of the formulas (relative), every sample within $2.7 \times 10^{-14}$ of the closed form; at $\zeta = 0.5$ the overshoot is 0.163033535 against $e^{-\pi / \sqrt 3} = 0.163033535$.

## S02 — The envelope e^(−ζω_n t) and the settling time 4/(ζω_n)

**Statement.** For $0 < \zeta < 1$ the error of the step response is bounded by its envelope,

$$\lvert y(t) - 1 \rvert \le \frac{e^{-\zeta\omega_n t}}{\sqrt{1 - \zeta^2}} \quad \text{for all } t \ge 0,$$

and the extrema of $y$ lie at $t_k = k\pi / \omega_d$ with $\lvert y(t_k) - 1 \rvert = e^{-\zeta\omega_n t_k}$ exactly, so the extrema decay with the time constant $\tau = 1 / (\zeta\omega_n)$. The usual settling time is four of these time constants,

$$T_s = \frac{4}{\zeta\omega_n},$$

after which the extrema are below $e^{-4} \approx 1.8$ %. The time after which the response stays within a band of $\pm 2$ % is at most $\ln\big(1 / (0.02\sqrt{1 - \zeta^2})\big) / (\zeta\omega_n)$, where the envelope reaches the band.

![The error of the step response and its envelope](figures/envelope.svg)

*Figure: $\log_{10} \lvert y - 1 \rvert$ of the simulated step response for $\zeta = 0.2$ and $0.5$ ($\omega_n = 1$ rad/s), with the measured extrema (dots) on the lines $\log_{10} e^{-\zeta\omega_n t}$.*

**Assumptions and where they break.** Those of S01. $4 / (\zeta\omega_n)$ is a rule about the envelope, not the exact time of entering a band: the actual 2 % settling time jumps whenever an extremum crosses the band edge as $\zeta$ changes, and lies below or above $4 / (\zeta\omega_n)$: measured with $\omega_n = 1$ rad/s it is 0.75 to 1.05 times $4 / (\zeta\omega_n)$ for $\zeta = 0.1, \dots, 0.8$ (for $\zeta$ above about 0.78 even the first overshoot, $M_p \le 2$ %, is inside the band). For $\zeta \to 1$ the bound $1 / \sqrt{1 - \zeta^2}$ grows and the envelope argument becomes loose; the critically damped and overdamped responses have no extrema.

**Derivation outline.** Write $y - 1 = -e^{-\sigma t}\big(\cos \omega_d t + (\sigma / \omega_d)\sin \omega_d t\big) = -e^{-\sigma t} \cos(\omega_d t - \varphi) / \sqrt{1 - \zeta^2}$ with $\tan \varphi = \sigma / \omega_d$, since $1 + \sigma^2 / \omega_d^2 = 1 / (1 - \zeta^2)$; the cosine is at most 1, which gives the bound. $\dot y = 0$ at $t_k = k\pi / \omega_d$, where $\sin \omega_d t_k = 0$ and $\lvert \cos \omega_d t_k \rvert = 1$, which gives the extrema. Ogata, section 5-3.

**Code.** `extrema` in `src/control.c` gives the times and sizes of the extrema of the samples; `envelope_rate` fits $\ln \lvert y - 1 \rvert = c - \sigma t$ through them by least squares and returns $\sigma$, so the measured settling time is $4 / \sigma$; `settling_time` returns the last time the samples leave a band around the final value, by linear interpolation.

**Check.** `test_settling_envelope`: for $\zeta = 0.1, 0.2, \dots, 0.8$ and $\omega_n = 1$ and 10 rad/s, at least three extrema are measured in a run of $4.5\pi / \omega_d$, the settling time $4 / \sigma$ from the measured extrema is within 1 % of $4 / (\zeta\omega_n)$, no sample exceeds the envelope by more than $1 \times 10^{-9}$, and the 2 % settling time is at most the envelope bound. All 16 cases must be compared. Measured: at least 4 extrema per case, $4 / \sigma$ within $2.1 \times 10^{-8}$ of $4 / (\zeta\omega_n)$ (relative), no sample above the envelope.

## S03 — PID tuning by pole placement on a mass–damper

**Statement.** Let a mass $m$ with viscous damping $b$ be driven by the force $u + d$, $m\ddot y + b\dot y = u + d$, and controlled by

$$u = K_p (r - y) + K_i \int_0^t (r - y)\, dt' - K_d \dot y,$$

with the derivative acting on the measurement. With $K_i = 0$ the closed loop from $r$ to $y$ is $K_p / (m s^2 + (b + K_d) s + K_p)$, a pure second-order system with

$$\omega_n = \sqrt{K_p / m}, \qquad \zeta = \frac{b + K_d}{2\sqrt{K_p m}};$$

so the gains $K_p = m\omega_n^2$ and $K_d = 2\zeta\omega_n m - b$ give exactly the overshoot, peak time and settling time of S01 and S02 for the chosen $\zeta$ and $\omega_n$. A constant disturbance $d$ then leaves the offset $y_\infty - r = d / K_p$. Any $K_i > 0$ with $(b + K_d) K_p > m K_i$ keeps the loop stable and removes the offset: $y_\infty = r$.

![PD and PID loops answering a set-point step and a disturbance step](figures/pid.svg)

*Figure: the mass–damper ($m = 2$ kg, $b = 0.5$ N s/m) under the PD gains placed for $\zeta = 0.5$, $\omega_n = 2$ rad/s and under the same gains with $K_i = 0.4 K_i^{\max}$, answering $r = 1$ at $t = 0$ and a disturbance $d = 4$ N from $t = 10$ s; the dashed level is $r + d / K_p$.*

**Assumptions and where they break.** The plant is the linear mass–damper and the controller is continuous: the simulation integrates the controller state together with the plant, with no sampling, no measurement noise and no actuator limit. A PD controller acting on the error instead of the measurement adds the zero $-K_p / K_d$ and a larger overshoot. With integral action the loop is third order and its overshoot no longer follows S01; only its final value is stated. $K_d$ comes out negative when $b > 2\zeta\omega_n m$: the plant is already more damped than asked for.

**Derivation outline.** Taking Laplace transforms with $K_i = 0$: $(m s^2 + b s) Y = K_p (R - Y) - K_d s Y + D$, so $Y = (K_p R + D) / (m s^2 + (b + K_d) s + K_p)$; matching the denominator with $m (s^2 + 2\zeta\omega_n s + \omega_n^2)$ gives the gains. The final value theorem with $R = r / s$, $D = d / s$ gives $y_\infty = r + d / K_p$. With $K_i > 0$ the characteristic polynomial is $m s^3 + (b + K_d) s^2 + K_p s + K_i$, stable by the Routh–Hurwitz criterion exactly when all coefficients are positive and $(b + K_d) K_p > m K_i$; then $Y(s) s \to r$ as $s \to 0$ because the integrator puts $s$ in front of $D$. Åström and Murray, *Feedback Systems*, 2nd edition, chapter 11.

**Code.** `pid_place_poles` in `src/control.c` returns $K_p = m\omega_n^2$, $K_d = 2\zeta\omega_n m - b$ and $K_i = 0$; `pid_simulate` integrates the plant and the controller (position, velocity and the integral of the error) by the fourth-order Runge–Kutta method, with the disturbance switched on at a sample time.

**Check.** `test_pid_pole_placement`: for $(\zeta, \omega_n) = (0.3, 2), (0.5, 4), (0.7, 1)$ on $m = 2$ kg, $b = 0.5$ N s/m, the gains are the formulas above, the measured overshoot, peak time and settling time $4 / \sigma$ are within 1 % of S01 and S02, and every sample is within $1 \times 10^{-6}$ of the closed form of S01. `test_pid_disturbance`: the PD loop placed at $\zeta = 0.5$, $\omega_n = 2$ rad/s settles at $r + d / K_p$ within 1 % of $d / K_p$, and with $K_i = 0.4 K_i^{\max}$, $K_i^{\max} = (b + K_d) K_p / m$, the final offset is below $1 \times 10^{-6}$ of $d / K_p$. Measured: $K_p = 8$ N/m and $K_d = 3.5$ N s/m for $\zeta = 0.5$, $\omega_n = 2$ rad/s; overshoot within $5.6 \times 10^{-11}$ of S01; PD offset 0.5 m $= d / K_p$ within $2.2 \times 10^{-13}$; with integral action $2.1 \times 10^{-13}$ of it remains after 80 s.
