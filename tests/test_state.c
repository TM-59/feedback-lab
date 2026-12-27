/* Controllability and pole placement against closed forms and the eigenvalues of the closed loop
 * (S11 and S12 of docs/theory/06-state-feedback.md). The eigenvalues come from src/poly.c, which
 * tests/test_poly.c checks on its own. */
#include "../src/poly.h"
#include "../src/state.h"
#include "check.h"
#include "draw.h"

#include <math.h>

enum { M = STATE_MAX };

/* The largest distance from a target to the nearest eigenvalue of a that is still free. */
static double farthest(const double *a, int n, const double complex *target)
{
    double complex w[M];
    double worst = 0;
    int used[M] = {0};
    if (eigenvalues(a, n, w) != 0) {
        return NAN;
    }
    for (int i = 0; i < n; i++) {
        double best = INFINITY;
        int at = 0;
        for (int j = 0; j < n; j++) {
            if (!used[j] && cabs(w[j] - target[i]) < best) {
                best = cabs(w[j] - target[i]);
                at = j;
            }
        }
        used[at] = 1;
        worst = worse(worst, best);
    }
    return worst;
}

/* S11 and S12: the double integrator, and a diagonal model with gains in closed form. */
static void test_state_closed_forms(void)
{
    static const double a[4] = {0, 1, 0, 0}, b[2] = {0, 1}, p[3] = {1, 2, 2};
    double c[M * M] = {0}, k[M] = {NAN, NAN, NAN, NAN};
    CHECK(controllability_matrix(a, b, 2, c) == 0);
    CHECK(c[0] == 0 && c[1] == 1 && c[2] == 1 && c[3] == 0);
    CHECK(controllability(a, b, 2) == 1);
    CHECK(place_poles(a, b, 2, p, k) == 0); /* poles -1 +- i: u = -2 x - 2 v */
    CHECK_LE(fabs(k[0] - 2) + fabs(k[1] - 2), 1e-14);

    static const double pole[4] = {1, 0, -1, -3}, target[4] = {-2, -2.5, -4, -5};
    double d[16] = {0}, ones[4] = {1, 1, 1, 1}, q[5] = {1};
    double off = 0;
    for (int i = 0; i < 4; i++) {
        d[5 * i] = pole[i];
        for (int j = i + 1; j > 0; j--) {
            q[j] -= target[i] * q[j - 1];
        }
    }
    CHECK(place_poles(d, ones, 4, q, k) == 0);
    for (int i = 0; i < 4; i++) { /* k_i = prod (l_i - m_j) / prod (l_i - l_j) */
        double want = 1;
        for (int j = 0; j < 4; j++) {
            want *= (pole[i] - target[j]) / (j == i ? 1 : pole[i] - pole[j]);
        }
        off = worse(off, fabs(k[i] / want - 1));
    }
    CHECK_LE(off, 1e-12);
}

/* S12: 1000 random models with 2 to 4 states and drawn stable targets at least 0.5 apart. Left out:
 * models whose controllability is below 1e-3; at most 25 % may be. The gains are rounded to 53 bits,
 * and the poles of a - b k move by that rounding times their condition, which grows with the gains;
 * models that need a gain above 100 are therefore held to a wider tolerance of their own. */
static void test_state_placement(void)
{
    enum { SYSTEMS = 1000 };
    double worst = 0, worst_large = 0;
    int placed = 0, large = 0, left_out = 0, unstable = 0;
    draw_seed(8);
    for (int t = 0; t < SYSTEMS; t++) {
        int n = 2 + t % 3;
        double a[M * M], b[M], p[M + 1], k[M], closed[M * M] = {0};
        double complex target[M], w[M];
        for (int i = 0; i < n * n; i++) {
            a[i] = draw(-1, 1);
        }
        for (int i = 0; i < n; i++) {
            b[i] = draw(-1, 1);
        }
        do { /* targets in the left half-plane */
            draw_polynomial(n, 0.5, p, target);
            for (int i = 0; i < n; i++) {
                if (creal(target[i]) > 0) {
                    target[0] = NAN;
                }
            }
        } while (isnan(creal(target[0])));
        double far = controllability(a, b, n);
        if (far >= 0 && far < 1e-3) {
            left_out++;
            continue;
        }
        if (eigenvalues(a, n, w) == 0) {
            int bad = 0;
            for (int i = 0; i < n; i++) {
                bad |= creal(w[i]) > 0;
            }
            unstable += bad;
        }
        if (place_poles(a, b, n, p, k) != 0) {
            continue;
        }
        closed_loop_matrix(a, b, n, k, closed);
        double off = farthest(closed, n, target), top = 0;
        for (int i = 0; i < n; i++) {
            top = fmax(top, fabs(k[i]));
        }
        if (top > 100) {
            large++;
            worst_large = worse(worst_large, off);
        } else {
            worst = worse(worst, off);
        }
        placed++;
    }
    printf("  %d models placed, %d of them unstable before, %d with a gain above 100; %d left out\n",
           placed, unstable, large, left_out);
    CHECK(placed == SYSTEMS - left_out);
    CHECK(left_out <= SYSTEMS / 4);
    CHECK(large <= SYSTEMS / 4);
    CHECK_LE(worst, 1e-9);
    CHECK_LE(worst_large, 1e-7);
}

/* S11: a mode that the input does not reach. 300 random models x = T z with a diagonal model in z
 * and b_1 = 0 there: refused, and the pole of the mode stays under any feedback. */
static void test_state_uncontrollable(void)
{
    enum { CASES = 300 };
    double stays = 0, largest = 0;
    int refused = 0;
    draw_seed(7);
    for (int t = 0; t < CASES; t++) {
        int n = 2 + t % 3;
        double l[M], u[M], a[M * M], b[M], k[M], p[M + 1] = {1}, closed[M * M] = {0};
        double complex w[M];
        for (int i = 0; i < n; i++) {
            l[i] = -2 + i + draw(-0.3, 0.3);
            u[i] = i ? draw(0.5, 1) : 0;
            k[i] = draw(-1, 1);
            p[i + 1] = draw(0, 1);
        }
        /* T = I + e v^T with e = (1, ..., 1) and T^-1 = I - e v^T / (1 + sum v) */
        double v[M], sum = 1, vu = 0;
        for (int i = 0; i < n; i++) {
            v[i] = draw(0, 1);
            sum += v[i];
            vu += v[i] * u[i];
        }
        for (int i = 0; i < n; i++) {
            b[i] = u[i] + vu;
            for (int j = 0; j < n; j++) {
                double entry = 0;
                for (int m = 0; m < n; m++) {
                    entry += ((i == m) + v[m]) * l[m] * ((m == j) - v[j] / sum);
                }
                a[i * n + j] = entry;
            }
        }
        double far = controllability(a, b, n), near = INFINITY;
        largest = worse(largest, far < 0 ? NAN : far);
        closed_loop_matrix(a, b, n, k, closed);
        if (eigenvalues(closed, n, w) == 0) {
            for (int i = 0; i < n; i++) {
                near = fmin(near, cabs(w[i] - l[0]));
            }
        }
        stays = worse(stays, near);
        refused += far >= 0 && place_poles(a, b, n, p, k) == -1;
    }
    CHECK_LE(largest, 1e-13);
    CHECK_LE(stays, 1e-9);
    CHECK(refused == CASES);
}

static void test_state_refusals(void)
{
    static const double a[4] = {0, 1, 0, 0}, b[2] = {0, 1}, p[3] = {1, 2, 2}, q[3] = {2, 2, 2},
                        x[4] = {0, NAN, 0, 0}, zero[2] = {0, 0};
    double k[2], c[4];
    CHECK(place_poles(a, b, 2, p, k) == 0);
    CHECK(place_poles(a, b, 2, q, k) == -1 && place_poles(x, b, 2, p, k) == -1);
    CHECK(controllability(a, zero, 2) == 0 && place_poles(a, zero, 2, p, k) == -1);
    CHECK(controllability(a, b, 0) == -1 && controllability_matrix(a, b, M + 1, c) == -1 &&
          controllability(a, b, 2) == 1);
}

int main(void)
{
    RUN(test_state_closed_forms);
    RUN(test_state_placement);
    RUN(test_state_uncontrollable);
    RUN(test_state_refusals);
    CHECK_DONE();
}
