# 3. The root locus

Turning up the gain of a loop moves its closed-loop poles through the complex plane, usually from slow and safe to fast and oscillating to unstable. The root locus is the picture of these paths. Evans found in 1948 that its main features can be drawn from the open-loop poles and zeros alone. The model computes the poles for a range of gains and compares them with those rules. Every measured number quoted here is taken from [figures/values.md](figures/values.md), which `make theory-figs` regenerates.

## S05 — A point lies on the locus exactly when the angles add up to 180°

**Statement.** Let $G(s) = \prod_i (s - z_i) / \prod_j (s - p_j)$ with $m$ zeros and $n \ge m$ poles, in a loop with the gain $K > 0$ and unity negative feedback. The closed-loop poles are the roots of $\prod_j (s - p_j) + K\prod_i (s - z_i)$. A point $s$ is a closed-loop pole for some $K > 0$ if and only if

$$\sum_i \arg(s - z_i) - \sum_j \arg(s - p_j) = 180° \pmod{360°},$$

and the gain that puts it there is $K = \prod_j \lvert s - p_j \rvert \,/\, \prod_i \lvert s - z_i \rvert$. The $n$ poles depend continuously on $K$ and form $n$ branches.

![Root locus of K / (s (s + 1)(s + 2))](figures/locus-third-order.svg)

*Figure: the root locus of $K / \big(s(s + 1)(s + 2)\big)$ from `root_locus` (dots, one colour per branch), the open-loop poles (black) and the asymptotes at 60°, 180° and 300° through $-1$ (grey); the dashed line is the imaginary axis. Two branches cross into the right half-plane at $\pm i\sqrt 2$ for $K = 6$.*

**Assumptions and where they break.** The loop is linear, rational and proper, the feedback is negative and the gain positive; for a negative gain or positive feedback the angles add up to 0° instead. A delay adds infinitely many branches. Where branches meet the poles are multiple and move as $\sqrt{\lvert K - K_0 \rvert}$, so which branch continues in which is a convention there.

**Derivation outline.** $1 + KG(s) = 0$ means $G(s) = -1 / K$, a negative real number: the angle of $G$ is 180° and its magnitude $1 / K$. The roots of a polynomial are continuous functions of its coefficients. See Evans, *Transactions of the AIEE* 67 (1948), Ogata, *Modern Control Engineering*, chapter 6, and Franklin, Powell and Emami-Naeini, *Feedback Control of Dynamic Systems*, chapter 5.

**Code.** `tf_closed_loop` in `src/tf.c` forms the characteristic polynomial, `root_locus` in `src/locus.c` finds its roots for each gain with `poly_roots` and joins them to the branches of the previous gain, nearest poles first.

**Check.** `test_locus_conditions`: for five loops of order 2 to 4, with real and complex poles and zeros, and 121 gains from $10^{-3}$ to $10^3$, the angle condition holds at every computed pole to $1 \times 10^{-6}$ rad and the magnitude condition gives the gain to $1 \times 10^{-6}$ (relative), both evaluated from the factored form of $G$. `test_locus_branches`: along each branch no step between neighbouring gains (121 from $10^{-2}$ to $10^2$) exceeds $0.25\,(1 + \lvert s \rvert)$. `test_locus_refusals`: negative gains and improper transfer functions are refused. Measured: the angle within $2.5 \times 10^{-11}$ rad and the gain within $1.0 \times 10^{-10}$, both largest for the fourth loop, whose gains pass close to its breakaway points; the largest step along a branch is $0.21\,(1 + \lvert s \rvert)$.

## S06 — Branches run from the poles to the zeros or along asymptotes

**Statement.** For $K \to 0$ the branches start at the open-loop poles. For $K \to \infty$, $m$ of them end at the zeros, and the other $n - m$ go to infinity along straight lines with the angles and the common point

$$\varphi_k = \frac{(2k + 1)\,180°}{n - m}, \qquad s_0 = \frac{\sum_j p_j - \sum_i z_i}{n - m},$$

at the distance $\lvert s - s_0 \rvert \approx K^{1/(n - m)}$. Branches meet or leave the real axis at points where $\mathrm{d}K / \mathrm{d}s = 0$ with $K(s) = -1 / G(s) > 0$. For $K / \big(s(s + 1)(s + 2)\big)$ this happens at $s = -1 + 1/\sqrt 3$ for $K = 2 / (3\sqrt 3)$; for $K(s + 2) / \big(s(s + 1)\big)$ at $s = -2 \pm \sqrt 2$ for $K = 3 \mp 2\sqrt 2$, and between the two points the poles lie on the circle of radius $\sqrt 2$ about the zero.

![Root locus of K (s + 2) / (s (s + 1))](figures/locus-circle.svg)

*Figure: the root locus of $K(s + 2) / \big(s(s + 1)\big)$ from `root_locus` (dots) on the circle $\lvert s + 2 \rvert = \sqrt 2$ (line), with the open-loop poles (black) and the zero (green).*

**Assumptions and where they break.** Those of S05. The asymptotes describe the branches only far from the origin; close in, they may cross them.

**Derivation outline.** In $\prod_j (s - p_j) + K\prod_i (s - z_i) = 0$ the first product dominates for small $K$ and the second for bounded $s$ and large $K$. For large $s$, $-K = \prod_j (s - p_j) / \prod_i (s - z_i) = (s - s_0)^{n - m}\big(1 + O(s^{-2})\big)$, which gives the asymptotes. A multiple root of the characteristic polynomial satisfies $D + KN = 0$ and $D' + KN' = 0$, that is $D'N - DN' = 0$. For the circle, $s = -2 + \sqrt 2\,e^{i\theta}$ makes $s(s + 1) / (s + 2)$ real. The same references as in S05.

**Code.** `locus_asymptotes` in `src/locus.c` returns the angles and $s_0$, from the two leading coefficients of each polynomial; `locus_breakaway` returns the real roots of $D'N - DN'$ with $K > 0$.

**Check.** `test_locus_ends`: for the five loops and gains from $10^{-9}$ to $10^9$, the first poles are within $1 \times 10^{-8}$ of the open-loop poles, the last ones within $1 \times 10^{-7}$ of the zeros or within $1 \times 10^{-3}$ rad of an asymptote and 1 % of the distance $K^{1/(n-m)}$; $s_0$ is exact to $1 \times 10^{-12}$. `test_locus_closed_forms`: the breakaway points and gains above, the circle, and the crossing at $i\sqrt 2$ for $K = 6$, each to $1 \times 10^{-9}$. Measured: ends within $2.7 \times 10^{-9}$ of the poles and $6.0 \times 10^{-9}$ of the zeros, directions within $9.5 \times 10^{-5}$ rad of the asymptotes, and all closed forms within $5 \times 10^{-16}$.
