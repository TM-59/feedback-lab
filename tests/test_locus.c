/* The root locus against the angle and magnitude conditions, the open-loop poles and zeros, the
 * asymptotes and closed forms (S05 and S06 of docs/theory/03-root-locus.md). The conditions are
 * evaluated from the known open-loop poles and zeros, not from the polynomials that src/locus.c
 * solves. */
#include "../src/locus.h"
#include "check.h"
#include "draw.h"

#include <math.h>

enum { LOOPS = 5, GAINS = 121 };

typedef struct {
    const char *name;
    TransferFunction g;
    int zeros, poles;
    double complex z[TF_MAX], p[TF_MAX];
} Loop;

static const Loop loops[LOOPS] = {
    {"1 / (s (s + 1)(s + 2))", {0, 3, {1}, {1, 3, 2, 0}}, 0, 3, {0}, {0, -1, -2}},
    {"(s + 2) / (s (s + 1))", {1, 2, {1, 2}, {1, 1, 0}}, 1, 2, {-2}, {0, -1}},
    {"(s + 3) / (s (s + 1)(s + 2)(s + 4))",
     {1, 4, {1, 3}, {1, 7, 14, 8, 0}},
     1,
     4,
     {-3},
     {0, -1, -2, -4}},
    {"1 / (s (s + 4)(s^2 + 4 s + 20))",
     {0, 4, {1}, {1, 8, 36, 80, 0}},
     0,
     4,
     {0},
     {0, -4, -2 + 4 * I, -2 - 4 * I}},
    {"(s^2 + 2 s + 5) / (s (s + 2)(s + 3))",
     {2, 3, {1, 2, 5}, {1, 5, 6, 0}},
     2,
     3,
     {-1 + 2 * I, -1 - 2 * I},
     {0, -2, -3}}};

static double gains[GAINS];
static double complex poles[GAINS * TF_MAX];

static int trace(const Loop *l, double from, double to)
{
    for (int i = 0; i < GAINS; i++) {
        gains[i] = from * pow(to / from, (double)i / (GAINS - 1));
        for (int b = 0; b < l->poles; b++) {
            poles[i * l->poles + b] = NAN;
        }
    }
    return root_locus(&l->g, gains, GAINS, poles) == l->poles;
}

/* S05: at every computed pole the angles add up to 180 degrees and the distances give the gain. */
static void test_locus_conditions(void)
{
    int compared = 0;
    for (int c = 0; c < LOOPS; c++) {
        const Loop *l = &loops[c];
        double angle = 0, size = 0;
        compared += trace(l, 1e-3, 1e3);
        for (int i = 0; i < GAINS * l->poles; i++) {
            double complex s = poles[i], ratio = 1;
            for (int k = 0; k < l->zeros; k++) {
                ratio *= s - l->z[k];
            }
            for (int k = 0; k < l->poles; k++) {
                ratio /= s - l->p[k];
            }
            angle = worse(angle, fabs(carg(-ratio))); /* 0 when the angle of ratio is 180 degrees */
            size = worse(size, fabs(gains[i / l->poles] * cabs(ratio) - 1));
        }
        printf("  %s\n", l->name);
        CHECK_LE(angle, 1e-6);
        CHECK_LE(size, 1e-6);
    }
    CHECK(compared == LOOPS);
}

/* S05: every branch is continuous: halving the steps of the gain brings the points closer. */
static void test_locus_branches(void)
{
    int compared = 0;
    for (int c = 0; c < LOOPS; c++) {
        const Loop *l = &loops[c];
        double jump = 0;
        compared += trace(l, 1e-2, 1e2);
        for (int i = 1; i < GAINS; i++) {
            for (int b = 0; b < l->poles; b++) {
                double complex s = poles[i * l->poles + b], t = poles[(i - 1) * l->poles + b];
                /* near a breakaway point the branches move as the square root of the gain */
                jump = worse(jump, cabs(s - t) / (1 + cabs(s)));
            }
        }
        printf("  %s\n", l->name);
        CHECK_LE(jump, 0.25);
    }
    CHECK(compared == LOOPS);
}

/* S06: the branches start at the open-loop poles and end at the zeros or along the asymptotes. */
static void test_locus_ends(void)
{
    int compared = 0;
    for (int c = 0; c < LOOPS; c++) {
        const Loop *l = &loops[c];
        double start = 0, end = 0, direction = 0, reach = 0, sum = 0, mean = NAN;
        double angle[TF_MAX];
        int n = locus_asymptotes(&l->g, &mean, angle), free_ends = 0;
        compared += trace(l, 1e-9, 1e9) && n == l->poles - l->zeros;
        for (int k = 0; k < l->poles; k++) {
            double near = INFINITY;
            for (int b = 0; b < l->poles; b++) {
                near = fmin(near, cabs(poles[b] - l->p[k]));
            }
            start = worse(start, near);
            sum += creal(l->p[k]);
        }
        for (int k = 0; k < l->zeros; k++) {
            double near = INFINITY;
            for (int b = 0; b < l->poles; b++) {
                near = fmin(near, cabs(poles[(GAINS - 1) * l->poles + b] - l->z[k]));
            }
            end = worse(end, near);
            sum -= creal(l->z[k]);
        }
        for (int b = 0; b < l->poles; b++) {
            double complex s = poles[(GAINS - 1) * l->poles + b];
            double nearest = INFINITY;
            if (cabs(s) < 100) {
                continue;
            }
            free_ends++;
            for (int k = 0; k < l->poles - l->zeros; k++) { /* (2 k + 1) 180 / n degrees */
                double want = (2 * k + 1) * PI / (l->poles - l->zeros);
                nearest = fmin(nearest, fabs(carg((s - mean) * cexp(-I * want))));
            }
            direction = worse(direction, nearest);
            reach = worse(reach, fabs(cabs(s - mean) / pow(1e9, 1.0 / n) - 1));
        }
        printf("  %s\n", l->name);
        CHECK_LE(start, 1e-8);
        CHECK_LE(end, 1e-7);
        CHECK(free_ends == l->poles - l->zeros);
        CHECK_LE(fabs(mean - sum / (l->poles - l->zeros)), 1e-12);
        CHECK_LE(direction, 1e-3);
        CHECK_LE(reach, 1e-2);
        for (int k = 0; k < n; k++) {
            CHECK_LE(cabs(cpow(cexp(I * angle[k]), n) + 1), 1e-12);
        }
    }
    CHECK(compared == LOOPS);
}

/* S06: breakaway points, the circle and the crossing of the imaginary axis in closed form. */
static void test_locus_closed_forms(void)
{
    double s[2 * TF_MAX], k[2 * TF_MAX], off = 0;
    int n = locus_breakaway(&loops[0].g, s, k), round = 0;
    CHECK(n == 1);
    CHECK_LE(fabs(s[0] - (-1 + 1 / sqrt(3))), 1e-9);
    CHECK_REL(k[0], 2 / (3 * sqrt(3)), 1e-9);

    n = locus_breakaway(&loops[1].g, s, k);
    CHECK(n == 2);
    CHECK_LE(fabs(s[0] - (-2 - sqrt(2))) + fabs(s[1] - (-2 + sqrt(2))), 1e-9);
    CHECK_LE(fabs(k[0] - (3 + 2 * sqrt(2))) + fabs(k[1] - (3 - 2 * sqrt(2))), 1e-9);

    int traced = trace(&loops[1], 1e-2, 1e2);
    for (int i = 0; i < 2 * GAINS; i++) { /* the complex poles lie on |s + 2| = sqrt 2 */
        if (fabs(cimag(poles[i])) > 1e-6) {
            off = worse(off, fabs(cabs(poles[i] + 2) - sqrt(2)));
            round++;
        }
    }
    printf("  %d poles on the circle\n", round);
    CHECK_LE(off, 1e-9);
    CHECK(traced && round > 20);

    double complex p[3] = {NAN, NAN, NAN};
    const double limit = 6;
    double cross = INFINITY;
    CHECK(root_locus(&loops[0].g, &limit, 1, p) == 3);
    for (int b = 0; b < 3; b++) {
        cross = fmin(cross, cabs(p[b] - I * sqrt(2)));
    }
    CHECK_LE(cross, 1e-9);
}

static void test_locus_refusals(void)
{
    TransferFunction bad = {2, 1, {1, 1, 1}, {1, 1}};
    double x[4], y[4], k = -1;
    double complex p[3];
    CHECK(root_locus(&loops[0].g, &gains[0], 1, p) == 3);
    CHECK(root_locus(&loops[0].g, &k, 1, p) == -1 && root_locus(&bad, gains, 1, p) == -1);
    CHECK(locus_asymptotes(&bad, x, y) == -1 && locus_breakaway(&bad, x, y) == -1);
    TransferFunction negative = {0, 1, {-1}, {1, 1}};
    CHECK(locus_asymptotes(&negative, x, y) == -1 && locus_asymptotes(&loops[1].g, x, y) == 1);
}

int main(void)
{
    RUN(test_locus_conditions);
    RUN(test_locus_branches);
    RUN(test_locus_ends);
    RUN(test_locus_closed_forms);
    RUN(test_locus_refusals);
    CHECK_DONE();
}
