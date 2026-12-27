# 2. The Routh–Hurwitz stability criterion

A linear loop is stable when every root of its characteristic polynomial lies in the left half-plane. Routh's array decides that from the coefficients with a few multiplications, without finding a root, and so gives the limits of a gain in closed form. The model counts the unstable roots with the array and compares the count with eigenvalues and with polynomials built from known roots. Every measured number quoted here is taken from [figures/values.md](figures/values.md), which `make theory-figs` regenerates.

## S04 — The sign changes in the first column count the roots in the right half-plane

**Statement.** Write the coefficients of $a_0 s^n + a_1 s^{n-1} + \dots + a_n$, $a_0 \ne 0$, alternately into two rows, and continue the array downwards to $n + 1$ rows with

$$r_{i,k} = \frac{r_{i-1,0}\; r_{i-2,k+1} - r_{i-2,0}\; r_{i-1,k+1}}{r_{i-1,0}}.$$

If no entry of the first column vanishes, the polynomial has no root on the imaginary axis, and the number of its roots with a positive real part equals the number of sign changes in the first column. In particular the cubic $s^3 + a s^2 + b s + c$ is stable exactly when $a, b, c > 0$ and $ab > c$, and the loop $K / \big(s(s + 1)(s + 2)\big)$ under unity feedback exactly when $0 < K < 6$.

![Number of unstable roots of a cubic over the plane of two coefficients](figures/routh-region.svg)

*Figure: the count of `routh_rhp_roots` for $s^3 + 2s^2 + bs + c$ on a grid of $b$ and $c$, with the borders $c = 2b$ and $c = 0$ of the stable wedge.*

![Largest real part of the closed-loop poles and Routh's count against the gain](figures/routh-gain.svg)

*Figure: the largest real part of the poles of the loop $K / \big(s(s + 1)(s + 2)\big)$ and the count of `routh_rhp_roots` against $K$: the count jumps from 0 to 2 where the real part passes zero.*

**Assumptions and where they break.** The coefficients are real and the system is linear and time-invariant with finitely many states; a delay in the loop has no finite characteristic polynomial and needs the Nyquist criterion. Two cases stop the recursion. A zero in the first column of a row that is not all zero is removed by multiplying the polynomial by $s + 1$, which adds one stable root and leaves the count alone. A row that vanishes altogether shows roots placed symmetrically about the origin; with $q$ the polynomial formed from the row above, the count goes on with $q + q'$, whose roots lie as many to the right as those of $q$ (adding a small multiple of $q'$ moves a simple root of $q$ on the axis to the left). The count says nothing about the roots on the axis itself, so a vanished row has to be reported. In floating-point arithmetic the count of a polynomial with a root extremely near the axis is decided by rounding.

**Derivation outline.** On the imaginary axis the even and the odd part of the polynomial are its real and imaginary part, up to factors of $i$. The change of its argument along the axis is $\pi$ times the difference of the numbers of roots to the left and to the right, and the Cauchy index of the ratio of the two parts measures the same change. Euclid's algorithm on the two parts, whose remainders are the rows of the array, evaluates the index as a count of sign changes (Sturm's theorem). See Gantmacher, *The Theory of Matrices*, volume 2, chapter 15, and Ogata, *Modern Control Engineering*, chapter 5.

**Code.** `routh_rhp_roots` in `src/routh.c` builds the array with every row scaled by a positive factor, so no division by a small pivot occurs, treats an entry below $10^{-13}$ of its scaled row as zero, handles the two special cases as above and returns the count and the number of vanished rows. The reference eigenvalues are those of `eigenvalues` in `src/poly.c`, which `tests/test_poly.c` checks against known roots.

**Check.** `test_routh_count_random`: for 5000 polynomials of degree 2 to 10 with coefficients drawn from $[-1, 1)$ the count equals the number of eigenvalues of the companion matrix with a positive real part, in every case; polynomials with an eigenvalue within $10^{-6}$ of the axis (relative to the largest one) are left out, and at most 1 % may be. `test_routh_count_known_roots`: the same for 5000 polynomials of degree 1 to 9 multiplied out from drawn roots. `test_routh_special_cases`: a zero pivot, vanishing rows, a root at the origin, a negative leading coefficient and bad input. `test_routh_gain_limit`: the loop above at $K = 6 \pm 10^{-9}$, $K = 6$ and $K = -10^{-9}$, and 1000 random cubics against the condition $ab > c$. Measured: 5000 of 5000 and 5000 of 5000 counts equal, none left out, 198 of the first set stable; on the grid of the figure 170 points are stable, 100 have one and 255 two unstable roots, none against the condition.
