/* The Bode plot and the margins of standard loops against closed forms (S07 and S08 of
 * docs/theory/04-bode-margins.md), which are written out here, independently of src/bode.c. */
#include "../src/bode.h"
#include "../src/poly.h"
#include "check.h"
#include "draw.h"

#include <math.h>

enum { N = 2000 };

static double w[N], db[N], phase[N];

static Margins measure(const TransferFunction *g, double delay)
{
    Margins m = {NAN, NAN, NAN, NAN};
    if (loop_margins(g, delay, 1e-4, 1e4, &m) != 0) {
        m = (Margins){NAN, NAN, NAN, NAN};
    }
    return m;
}

/* S07: magnitude and phase of k / (s (s + 1)(s + 2)) and of a loop with two integrators and a
 * negative gain, over six decades. */
static void test_bode_response(void)
{
    static const TransferFunction g = {0, 3, {5}, {1, 3, 2, 0}}, h = {1, 3, {-2, -2}, {1, 10, 0, 0}};
    double err_db = 0, err_phase = 0;
    int compared = 0;
    for (int i = 0; i < N; i++) {
        w[i] = 1e-3 * pow(1e6, (double)i / (N - 1));
    }
    compared += bode(&g, 0, w, N, db, phase) == 0;
    for (int i = 0; i < N && compared == 1; i++) {
        double size = 5 / (w[i] * hypot(w[i], 1) * hypot(w[i], 2));
        err_db = worse(err_db, fabs(db[i] - 20 * log10(size)));
        err_phase = worse(err_phase, fabs(phase[i] + PI / 2 + atan(w[i]) + atan(w[i] / 2)));
    }
    compared += bode(&h, 0.01, w, N, db, phase) == 0;
    for (int i = 0; i < N && compared == 2; i++) { /* -2 (s + 1) exp(-0.01 s) / (s^2 (s + 10)) */
        double size = 2 * hypot(w[i], 1) / (w[i] * w[i] * hypot(w[i], 10));
        double angle = -2 * PI + atan(w[i]) - atan(w[i] / 10) - 0.01 * w[i];
        err_db = worse(err_db, fabs(db[i] - 20 * log10(size)));
        err_phase = worse(err_phase, fabs(phase[i] - angle));
    }
    CHECK(compared == 2);
    CHECK_LE(err_db, 1e-10);
    CHECK_LE(err_phase, 1e-10);
}

/* S08: sqrt(10) / (s (s + 1)(s + 2)) has its gain crossover at exactly 1 rad/s. */
static void test_margins_third_order(void)
{
    const TransferFunction g = {0, 3, {sqrt(10)}, {1, 3, 2, 0}};
    Margins m = measure(&g, 0);
    CHECK_REL(m.gain_crossover, 1, 1e-9);
    CHECK_REL(m.phase_margin, PI / 4 - atan(0.5), 1e-9); /* 18.435 degrees */
    CHECK_REL(m.phase_crossover, sqrt(2), 1e-9);
    CHECK_REL(m.gain_margin, 6 / sqrt(10), 1e-9);
}

/* S08: wn^2 / (s (s + 2 zeta wn)), the open loop of the second-order system. */
static void test_margins_second_order(void)
{
    double err_w = 0, err_pm = 0;
    int infinite = 0;
    for (int i = 1; i <= 9; i++) {
        for (int j = 0; j < 2; j++) {
            double z = 0.1 * i, wn = j ? 10 : 1;
            TransferFunction g = {0, 2, {wn * wn}, {1, 2 * z * wn, 0}};
            Margins m = measure(&g, 0);
            double root = sqrt(sqrt(1 + 4 * z * z * z * z) - 2 * z * z);
            err_w = worse(err_w, fabs(m.gain_crossover / (wn * root) - 1));
            err_pm = worse(err_pm, fabs(m.phase_margin / atan(2 * z / root) - 1));
            infinite += isinf(m.gain_margin) && isnan(m.phase_crossover);
        }
    }
    CHECK_LE(err_w, 1e-9);
    CHECK_LE(err_pm, 1e-9);
    CHECK(infinite == 18);
}

/* S08: k / (s + 1)^3 and k exp(-T s) / s. */
static void test_margins_lag_and_delay(void)
{
    for (int k = 2; k <= 10; k += 4) {
        TransferFunction g = {0, 3, {k}, {1, 3, 3, 1}};
        Margins m = measure(&g, 0);
        double wc = sqrt(pow(k, 2.0 / 3) - 1);
        printf("  k = %d\n", k);
        CHECK_REL(m.phase_crossover, sqrt(3), 1e-9);
        CHECK_REL(m.gain_margin, 8.0 / k, 1e-9);
        CHECK_REL(m.gain_crossover, wc, 1e-9);
        CHECK_REL(m.phase_margin, PI - 3 * atan(wc), 1e-9);
    }
    const TransferFunction integrator = {0, 1, {2}, {1, 0}};
    Margins m = measure(&integrator, 0.3);
    CHECK_REL(m.gain_crossover, 2, 1e-9);
    CHECK_REL(m.phase_margin, PI / 2 - 0.6, 1e-9);
    CHECK_REL(m.phase_crossover, PI / 0.6, 1e-9);
    CHECK_REL(m.gain_margin, PI / 1.2, 1e-9);
}

/* S08: what the margins mean. The loop with the gain multiplied by the gain margin has poles on
 * the imaginary axis at the phase crossover, and the loop delayed by the phase margin over the gain
 * crossover has L = -1 there. */
static void test_margins_reach_the_limit(void)
{
    static const TransferFunction loops[3] = {{0, 3, {2}, {1, 3, 2, 0}},
                                              {1, 4, {3, 9}, {1, 7, 14, 8, 0}},
                                              {0, 3, {4}, {1, 3, 3, 1}}};
    double axis = 0, touch = 0, last = 0;
    for (int c = 0; c < 3; c++) {
        Margins m = measure(&loops[c], 0);
        double p[TF_MAX + 1], near = INFINITY, right = -INFINITY;
        double complex r[TF_MAX];
        int n = tf_closed_loop(&loops[c], isfinite(m.gain_margin) ? m.gain_margin : 0, p);
        int rc = poly_roots(p, n, r);
        for (int i = 0; i < n && rc == 0; i++) {
            near = fmin(near, cabs(r[i] - I * m.phase_crossover));
            right = fmax(right, creal(r[i]));
        }
        axis = worse(axis, near);
        last = worse(last, fabs(right));
        double delay = m.phase_margin / m.gain_crossover;
        touch = worse(touch, cabs(loop_response(&loops[c], delay, m.gain_crossover) + 1));
    }
    CHECK_LE(axis, 1e-9);
    CHECK_LE(last, 1e-9);
    CHECK_LE(touch, 1e-9);
}

static void test_bode_refusals(void)
{
    static const TransferFunction g = {0, 1, {1}, {1, 1}}, bad = {1, 0, {1, 1}, {1}};
    static const double up[2] = {1, 2}, down[2] = {2, 1}, zero[2] = {0, 1};
    double x[2], y[2];
    Margins m;
    CHECK(bode(&g, 0, up, 2, x, y) == 0);
    CHECK(bode(&g, 0, down, 2, x, y) == -1 && bode(&g, 0, zero, 2, x, y) == -1);
    CHECK(bode(&bad, 0, up, 2, x, y) == -1 && bode(&g, -1, up, 2, x, y) == -1);
    CHECK(loop_margins(&g, 0, 1, 1, &m) == -1 && loop_margins(&g, 0, 1, 2, &m) == 0);
}

int main(void)
{
    RUN(test_bode_response);
    RUN(test_margins_third_order);
    RUN(test_margins_second_order);
    RUN(test_margins_lag_and_delay);
    RUN(test_margins_reach_the_limit);
    RUN(test_bode_refusals);
    CHECK_DONE();
}
