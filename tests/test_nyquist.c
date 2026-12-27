/* Encirclements of -1 against the unstable closed-loop poles (S09 and S10 of
 * docs/theory/05-nyquist.md). The poles are the roots of the characteristic polynomial, which
 * src/nyquist.c never solves; with a delay they are counted in closed form. */
#include "../src/bode.h"
#include "../src/nyquist.h"
#include "../src/poly.h"
#include "check.h"
#include "draw.h"

#include <math.h>
#include <stddef.h>

static int count(const TransferFunction *g, int *turns)
{
    *turns = 99;
    return nyquist_count(g, 0, turns);
}

/* S09: loops whose encirclements and closed-loop poles are known by hand. */
static void test_nyquist_known_loops(void)
{
    static const struct {
        TransferFunction g;
        int turns, unstable;
    } c[] = {{{0, 3, {4}, {1, 3, 3, 1}}, 0, 0},      /* (s + 1)^3 + 4: stable up to 8 */
             {{0, 3, {10}, {1, 3, 3, 1}}, 2, 2},     /* (s + 1)^3 + 10 */
             {{0, 1, {2}, {1, -1}}, -1, 0},          /* unstable plant, s + 1 */
             {{0, 1, {0.5}, {1, -1}}, 0, 1},         /* too little gain, s - 1/2 */
             {{0, 1, {-2}, {1, 1}}, 1, 1},           /* positive feedback, s - 1 */
             {{0, 3, {5.9}, {1, 3, 2, 0}}, 0, 0},    /* an integrator, stable up to 6 */
             {{0, 3, {6.1}, {1, 3, 2, 0}}, 2, 2},
             {{1, 2, {1, 1}, {1, 0, 0}}, 0, 0},      /* two integrators, s^2 + s + 1 */
             {{0, 3, {1}, {1, 1, 0, 0}}, 2, 2},      /* s^3 + s^2 + 1 */
             {{1, 2, {1, 1}, {1, 0, 1}}, 0, 0},      /* poles at +-i, s^2 + s + 2 */
             {{0, 3, {1}, {1, 0, 4, 0}}, 2, 2},      /* poles at 0 and +-2 i, s^3 + 4 s + 1 */
             {{1, 1, {1, 3}, {1, -1}}, -1, 0}};      /* as many zeros as poles, 2 s + 2 */
    for (size_t i = 0; i < sizeof c / sizeof *c; i++) {
        int turns, unstable = count(&c[i].g, &turns);
        printf("  case %zu: %d encirclements, %d unstable poles\n", i, turns, unstable);
        CHECK(turns == c[i].turns && unstable == c[i].unstable);
    }
}

/* S09: 2000 random loops, half of them with an integrator, with stable and unstable poles and
 * zeros. Left out: loops with a closed-loop pole within 1e-4 of the imaginary axis; at most 2 % may
 * be. */
static void test_nyquist_random_loops(void)
{
    enum { LOOPS = 2000 };
    int agree = 0, left_out = 0, stable = 0, rescued = 0;
    draw_seed(5);
    for (int t = 0; t < LOOPS; t++) {
        TransferFunction g = {0};
        double complex p[TF_MAX], z[TF_MAX], r[TF_MAX];
        double c[TF_MAX + 1], edge = INFINITY;
        int n = 1 + (int)(draw(0, 1) * 5), type = t % 2, unstable = 0, open = 0, turns;
        g.nd = n + type;
        g.nn = (int)(draw(0, 1) * g.nd);
        draw_polynomial(n, 0.2, g.den, p);
        if (g.nn > 0) {
            draw_polynomial(g.nn, 0.2, g.num, z);
        } else {
            g.num[0] = 1;
        }
        double k = pow(10, draw(-1, 2));
        for (int i = 0; i <= g.nn; i++) {
            g.num[i] *= k;
        }
        for (int i = 0; i < n; i++) {
            open += creal(p[i]) > 0;
        }
        for (int i = 0; i <= g.nd; i++) {
            int j = i - (g.nd - g.nn);
            c[i] = g.den[i] + (j >= 0 ? g.num[j] : 0);
        }
        if (poly_roots(c, g.nd, r) != 0) {
            continue;
        }
        for (int i = 0; i < g.nd; i++) {
            edge = fmin(edge, fabs(creal(r[i])));
            unstable += creal(r[i]) > 0;
        }
        if (edge < 1e-4) {
            left_out++;
            continue;
        }
        int found = count(&g, &turns);
        agree += found == unstable && turns == unstable - open;
        stable += unstable == 0;
        rescued += unstable == 0 && open > 0;
    }
    printf("  %d of %d agree, %d left out; %d closed loops stable, %d of them with an unstable "
           "open loop\n",
           agree, LOOPS - left_out, left_out, stable, rescued);
    CHECK(agree == LOOPS - left_out);
    CHECK(left_out <= LOOPS / 50);
}

/* S10: k exp(-s) / s has 2 m unstable poles for k between pi / 2 + 2 pi (m - 1) and
 * pi / 2 + 2 pi m. */
static void test_nyquist_delay(void)
{
    enum { GAINS = 400 };
    int agree = 0, most = 0;
    for (int i = 1; i <= GAINS; i++) {
        TransferFunction g = {0, 1, {0.1 * i}, {1, 0}};
        int want = 2 * (int)ceil((0.1 * i - PI / 2) / (2 * PI));
        agree += nyquist_count(&g, 1, NULL) == want;
        most = want > most ? want : most;
    }
    printf("  %d of %d gains agree, up to %d unstable poles\n", agree, GAINS, most);
    CHECK(agree == GAINS);
    for (int side = -1; side <= 1; side += 2) { /* the limit itself, from both sides */
        TransferFunction g = {0, 1, {PI / 2 * (1 + side * 1e-6)}, {1, 0}};
        CHECK(nyquist_count(&g, 1, NULL) == 1 + side);
    }
}

/* S08 and S09: the count changes from 0 to 2 exactly at the gain margin, with and without delay. */
static void test_nyquist_gain_margin(void)
{
    static const TransferFunction loops[3] = {{0, 3, {2}, {1, 3, 2, 0}},
                                              {1, 4, {3, 9}, {1, 7, 14, 8, 0}},
                                              {0, 3, {1}, {1, 3, 3, 1}}};
    int right = 0;
    for (int c = 0; c < 3; c++) {
        for (int d = 0; d < 2; d++) {
            Margins m = {0};
            int rc = loop_margins(&loops[c], 0.2 * d, 1e-4, 1e4, &m);
            for (int side = -1; side <= 1; side += 2) {
                TransferFunction g = loops[c];
                for (int i = 0; i <= g.nn; i++) {
                    g.num[i] *= m.gain_margin * (1 + side * 1e-6);
                }
                right += rc == 0 && nyquist_count(&g, 0.2 * d, NULL) == 1 + side;
            }
        }
    }
    printf("  %d of 12 counts right\n", right);
    CHECK(right == 12);
}

static void test_nyquist_refusals(void)
{
    static const TransferFunction good = {0, 1, {1}, {1, 1}}, improper = {2, 1, {1, 1, 1}, {1, 1}},
                                  equal = {1, 1, {1, 3}, {1, 1}}, limit = {0, 2, {1}, {1, 0, 1}},
                                  touch = {0, 3, {8}, {1, 3, 3, 1}};
    CHECK(nyquist_count(&good, 0, NULL) == 0);
    CHECK(nyquist_count(&good, -1, NULL) == -1 && nyquist_count(&improper, 0, NULL) == -1);
    CHECK(nyquist_count(&equal, 0, NULL) == 0 && nyquist_count(&equal, 1, NULL) == -1);
    /* closed-loop poles at +-i sqrt 2 and +-i sqrt 3 */
    CHECK(nyquist_count(&limit, 0, NULL) == -1 && nyquist_count(&touch, 0, NULL) == -1);
}

int main(void)
{
    RUN(test_nyquist_known_loops);
    RUN(test_nyquist_random_loops);
    RUN(test_nyquist_delay);
    RUN(test_nyquist_gain_margin);
    RUN(test_nyquist_refusals);
    CHECK_DONE();
}
