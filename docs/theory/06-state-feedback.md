# 6. Controllability and pole placement

A transfer function sees only the input and the output of a plant. The state-space form keeps all inner quantities, and if they can be measured the controller can use every one of them. Then the closed-loop poles are free to choose, all of them at once, provided the input reaches every part of the plant. The model tests that condition and computes the gains. Every measured number quoted here is taken from [figures/values.md](figures/values.md), which `make theory-figs` regenerates.

## S11 — A plant is controllable when its controllability matrix has full rank

**Statement.** The plant $\dot x = Ax + bu$ with $n$ states and one input can be driven from any state to any other in finite time if and only if

$$\mathcal{C} = \begin{pmatrix} b & Ab & \cdots & A^{n-1}b \end{pmatrix}$$

is invertible. If it is not, some eigenvalue of $A$ is an eigenvalue of $A - bk$ for every feedback $u = -kx$.

![Size of the gains as the plant loses controllability](figures/state-controllability.svg)

*Figure: the largest gain that `place_poles` needs to move the poles of the plant with $A = \mathrm{diag}(-1, -1 - \delta)$, $b = (1, 1)$ to $-2$ and $-3$ (dots), and the closed form $2 / \delta$ (line). For $\delta = 0$ the two modes are equal, the input cannot tell them apart, and the plant is uncontrollable.*

**Assumptions and where they break.** The plant is linear and time-invariant and the input unlimited. The rank is a yes-or-no statement, while a real plant can be nearly uncontrollable: the gains then grow without bound, as in the figure, and an actuator saturates long before. The model therefore returns the distance as a number, the reciprocal condition number of $\mathcal{C}$ with scaled columns, and refuses values below $10^{-12}$.

**Derivation outline.** By the Cayley–Hamilton theorem $e^{At}b$ is a combination of $b, \dots, A^{n-1}b$ at all times, so $x(t) - e^{At}x(0) = \int_0^t e^{A(t - \tau)}b\,u(\tau)\,\mathrm{d}\tau$ stays in the range of $\mathcal{C}$. If $\mathcal{C}$ is singular there is a left eigenvector $w$ of $A$ with $wb = 0$, and $w(A - bk) = wA = \lambda w$ for all $k$. See Kalman, *Journal of the SIAM, Series A: Control* 1 (1963), and Åström and Murray, *Feedback Systems*, chapter 6.

**Code.** `controllability_matrix` and `controllability` in `src/state.c`.

**Check.** `test_state_closed_forms`: the matrix of the double integrator is exact. `test_state_uncontrollable`: for 300 random plants with 2 to 4 states and one mode without input, `controllability` is below $1 \times 10^{-13}$, `place_poles` refuses, and the pole of that mode is still an eigenvalue of $A - bk$ for a random $k$, to $1 \times 10^{-9}$. `test_state_refusals`: bad sizes, an input that does nothing and entries that are not finite are refused. Measured: controllability at most $1.2 \times 10^{-15}$ and the pole within $5.3 \times 10^{-14}$; in the figure the largest gain is within $6.1 \times 10^{-11}$ (relative) of $2 / \delta$.

## S12 — Ackermann's formula places all poles

**Statement.** If the plant is controllable, there is exactly one feedback $u = -kx$ for which $A - bk$ has the characteristic polynomial $p(s) = s^n + p_1s^{n-1} + \dots + p_n$, and it is

$$k = \begin{pmatrix} 0 & \cdots & 0 & 1 \end{pmatrix}\,\mathcal{C}^{-1}\,p(A).$$

For $A = \mathrm{diag}(\lambda_1, \dots, \lambda_n)$ with distinct entries, $b = (1, \dots, 1)$ and the targets $\mu_j$ this is $k_i = \prod_j (\lambda_i - \mu_j) / \prod_{j \ne i} (\lambda_i - \lambda_j)$.

![Poles before and after state feedback](figures/state-poles.svg)

*Figure: the open-loop poles of an unstable plant with four states (orange), the targets (grey) and the eigenvalues of $A - bk$ with the gains from `place_poles` (blue), in the complex plane.*

**Assumptions and where they break.** Those of S11, and the whole state is measured. With several inputs the feedback is no longer unique. The formula loses digits quickly with $n$ because the columns of $\mathcal{C}$ become nearly parallel; for more than about ten states other methods are used. Large gains cost digits as well, whatever the method: $k$ is stored with 53 bits, and its rounding moves the poles by more the larger $k$ is.

**Derivation outline.** In the coordinates of the controllable canonical form $k$ changes the coefficients of the characteristic polynomial one by one, which gives existence and uniqueness. The formula follows from the Cayley–Hamilton theorem for $A - bk$: expanding $p(A - bk) = 0$ leaves $p(A) = \mathcal{C}\,(\cdots, k)^\top$ with $k$ in the last row. See Ackermann, *Regelungstechnik* 20 (1972), and Ogata, *Modern Control Engineering*, chapter 10.

**Code.** `place_poles` in `src/state.c` solves $q\,\mathcal{C} = (0, \dots, 0, 1)$ and builds $q\,p(A)$ by Horner's rule; `closed_loop_matrix` returns $A - bk$.

**Check.** `test_state_closed_forms`: the double integrator with poles $-1 \pm i$ needs $k = (2, 2)$ to $1 \times 10^{-14}$, and the diagonal plant with four states has the gains above to $1 \times 10^{-12}$ (relative). `test_state_placement`: for 1000 random plants with 2 to 4 states and random stable targets at least 0.5 apart, every eigenvalue of $A - bk$ lies within $1 \times 10^{-9}$ of its target if no gain exceeds 100, and within $1 \times 10^{-7}$ if one does (at most 25 % of the plants); plants with a controllability below $10^{-3}$ are left out, at most 25 %. Measured: $3.2 \times 10^{-12}$ for 774 plants and $2.3 \times 10^{-9}$ for the 218 with larger gains, 8 left out; 869 of the 992 were unstable before. In the figure the poles are within $9.6 \times 10^{-15}$ of the targets.
