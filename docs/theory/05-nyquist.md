# 5. The Nyquist stability criterion

Margins look at two points of the frequency response. The Nyquist criterion looks at the whole curve and turns stability into a question of counting: how often does the open loop run around the point $-1$? It works for unstable plants, which the margins alone do not cover, and for delays, whose closed loop has infinitely many poles. The model draws the curve, counts the turns and compares the result with the poles. Every measured number quoted here is taken from [figures/values.md](figures/values.md), which `make theory-figs` regenerates.

## S09 — Unstable closed-loop poles are open-loop ones plus encirclements

**Statement.** Let $L(s)$ be the open loop under unity negative feedback, with $P$ poles in the open right half-plane. Let $s$ run once around the right half-plane, up the imaginary axis from $-iR$ to $iR$ and back along a half-circle of large radius $R$, passing any pole of $L$ on the axis on its right side. If $L(s)$ runs $N$ times clockwise around $-1$ on this way, the closed loop has

$$Z = N + P$$

poles in the open right half-plane. The loop is stable exactly when the curve runs $P$ times counterclockwise around $-1$.

![Nyquist curves of K / (s + 1)^3 for two gains](figures/nyquist-curves.svg)

*Figure: $L(i\omega) = K / (i\omega + 1)^3$ near the origin, from `loop_response`, for $K = 4$ and $K = 10$. The curve for $K = 4$ leaves $-1$ (red) outside; the one for $K = 10$ runs around it twice and the closed loop has two unstable poles.*

**Assumptions and where they break.** $L$ is a proper rational function, possibly times a delay, and no unstable pole cancels between controller and plant: a cancelled pole is invisible in $L$ but stays in the system. If the curve passes through $-1$, the closed loop has poles on the axis and there is no number of turns. The computed detour around a pole on the axis has the radius $10^{-6}R$; a closed-loop pole inside it would be missed.

**Derivation outline.** $F = 1 + L$ has the open-loop poles as poles and the closed-loop poles as zeros. By the argument principle the angle of $F$ along a closed clockwise curve falls by $2\pi$ for each zero and rises by $2\pi$ for each pole inside, so $N = Z - P$; turns of $L$ about $-1$ are turns of $F$ about 0. See Nyquist, *Bell System Technical Journal* 11 (1932), and Åström and Murray, *Feedback Systems*, chapter 9.

**Code.** `nyquist_count` in `src/nyquist.c` adds up the change of angle of $1 + L$ along the upper half of the path, halving each step until the value changes by less than half of itself, and takes the lower half from symmetry. $R$ is a bound on all poles from the coefficients, and $P$ comes from `routh_rhp_roots`, so no closed-loop pole is computed.

**Check.** `test_nyquist_known_loops`: turns and unstable poles are exact for twelve loops worked out by hand, among them unstable plants, one and two integrators, poles at $\pm i$ and positive feedback. `test_nyquist_random_loops`: for 2000 random loops of order 1 to 6, $Z$ and $N$ equal the counts from the roots of the characteristic polynomial; loops with a closed-loop pole within $10^{-4}$ of the axis are left out, at most 2 %. `test_nyquist_gain_margin`: for three loops, with and without a delay, $Z$ is 0 just below the gain margin of S08 and 2 just above it (a factor $1 \mp 10^{-6}$). `test_nyquist_refusals`: improper loops and closed-loop poles on the axis are refused. Measured: 2000 of 2000 random loops agree and none was left out; 508 closed loops are stable, 157 of them with an unstable open loop.

## S10 — An integrator with a delay is stable up to a gain of π/2

**Statement.** The loop $L(s) = Ke^{-Ts} / s$ with $K, T > 0$ is stable if and only if $KT < \pi / 2$. Beyond that it has

$$Z = 2\left\lceil \frac{KT - \pi / 2}{2\pi} \right\rceil$$

poles in the right half-plane.

![Unstable poles of an integrator with a delay](figures/nyquist-delay.svg)

*Figure: the number of unstable poles from `nyquist_count` for $T = 1$ s (dots); the dashed line is $KT = \pi / 2$.*

**Assumptions and where they break.** The delay is constant and the loop has exactly unit slope; a real plant adds lags and loses stability earlier. The closed loop has infinitely many poles for every $K$, so neither the Routh array nor a root finder applies directly.

**Derivation outline.** The closed-loop poles satisfy $s = -Ke^{-Ts}$. For small $K$ all but one lie far to the left, and that one near $-K$. On the axis $s = i\omega$ requires $K = \omega$ and $\cos\omega T = 0$ with $\sin\omega T = 1$, so pairs cross at $KT = \pi/2 + 2\pi m$, always to the right as $K$ grows. See Åström and Murray, *Feedback Systems*, chapter 9.

**Code.** `nyquist_count` in `src/nyquist.c` with a positive delay.

**Check.** `test_nyquist_delay`: the count is exact for 400 gains from 0.1 to 40, and changes from 0 to 2 between $KT = (\pi / 2)(1 \mp 10^{-6})$. Measured: 400 of 400 gains, with up to 14 unstable poles.
