/* Routh's count of right-half-plane roots against the eigenvalues of the companion matrix, against
 * polynomials built from known roots and against textbook cases (S04 of
 * docs/theory/02-routh-hurwitz.md). */
#include "../src/poly.h"
#include "../src/routh.h"
#include "check.h"
#include "draw.h"

#include <math.h>

/* 5000 polynomials of degree 2 to 10 with coefficients drawn from [-1, 1). Polynomials with a root
 * within 1e-6 of the imaginary axis, relative to the largest root, are left out: their count is
 * decided by rounding. */
static void test_routh_count_random(void)
{
    enum { CASES = 5000 };
    int compared = 0, equal = 0, close = 0, stable = 0;
    draw_seed(11);
    for (int c = 0; c < CASES; c++) {
        double a[11], comp[100] = {0}, top = 0, near = INFINITY;
        double complex w[10];
        int n = 2 + c % 9, unstable = 0;
        for (int k = 0; k <= n; k++) {
            a[k] = draw(-1, 1);
        }
        for (int j = 0; j < n; j++) {
            comp[j] = -a[j + 1] / a[0];
            if (j + 1 < n) {
                comp[(j + 1) * n + j] = 1;
            }
        }
        if (eigenvalues(comp, n, w) != 0) {
            continue;
        }
        for (int i = 0; i < n; i++) {
            top = fmax(top, cabs(w[i]));
            near = fmin(near, fabs(creal(w[i])));
            unstable += creal(w[i]) > 0;
        }
        if (near < 1e-6 * top) {
            close++;
            continue;
        }
        compared++;
        equal += routh_rhp_roots(a, n, NULL) == unstable;
        stable += unstable == 0;
    }
    printf("  %d compared, %d equal, %d too close to the axis, %d stable\n", compared, equal, close,
           stable);
    CHECK(equal == compared);
    CHECK(compared + close == CASES && close <= CASES / 100);
    CHECK(stable > 0);
}

/* 5000 polynomials of degree 1 to 9 built from drawn roots, so that no root finder is involved. */
static void test_routh_count_known_roots(void)
{
    enum { CASES = 5000 };
    int equal = 0, seen[10] = {0}, kinds = 0;
    draw_seed(12);
    for (int c = 0; c < CASES; c++) {
        double a[10];
        double complex r[9];
        int n = 1 + c % 9, unstable = 0;
        draw_polynomial(n, 0.05, a, r);
        for (int i = 0; i < n; i++) {
            unstable += creal(r[i]) > 0;
        }
        equal += routh_rhp_roots(a, n, NULL) == unstable;
        seen[unstable] = 1;
    }
    for (int k = 0; k < 10; k++) {
        kinds += seen[k];
    }
    printf("  %d of %d equal, %d different counts seen\n", equal, CASES, kinds);
    CHECK(equal == CASES);
    CHECK(kinds >= 8);
}

/* The cases in which the array needs help: a zero in the first column, and a vanishing row. */
static void test_routh_special_cases(void)
{
    int rows = -1;
    /* s^4 + s^3 + 2 s^2 + 2 s + 3: a zero in the first column, two unstable roots */
    CHECK(routh_rhp_roots((const double[]){1, 1, 2, 2, 3}, 4, &rows) == 2 && rows == 0);
    /* s^5 + 2 s^4 + 24 s^3 + 48 s^2 - 25 s - 50 = (s^2 - 1)(s^2 + 25)(s + 2) */
    CHECK(routh_rhp_roots((const double[]){1, 2, 24, 48, -25, -50}, 5, &rows) == 1 && rows == 1);
    /* (s^2 + 1)(s + 2): a pair on the axis, none to the right */
    CHECK(routh_rhp_roots((const double[]){1, 2, 1, 2}, 3, &rows) == 0 && rows == 1);
    /* s^2 + s: a root at the origin */
    CHECK(routh_rhp_roots((const double[]){1, 1, 0}, 2, &rows) == 0 && rows == 1);
    /* s^4 + 4 = (s^2 + 2 s + 2)(s^2 - 2 s + 2): the second row vanishes at once */
    CHECK(routh_rhp_roots((const double[]){1, 0, 0, 0, 4}, 4, &rows) == 2 && rows >= 1);
    /* the sign of the leading coefficient does not matter */
    CHECK(routh_rhp_roots((const double[]){-1, -2, -3, -1}, 3, &rows) == 0 && rows == 0);
    CHECK(routh_rhp_roots((const double[]){0, 1, 1}, 2, &rows) == -1);
    CHECK(routh_rhp_roots((const double[]){1, NAN, 1}, 2, &rows) == -1);
    CHECK(routh_rhp_roots((const double[]){1, 1}, 1, NULL) == 0);
}

/* The loop K / (s (s + 1)(s + 2)) is stable exactly for 0 < K < 6, and the cubic
 * s^3 + a s^2 + b s + c exactly for a, b, c > 0 and a b > c. */
static void test_routh_gain_limit(void)
{
    int rows = 0, agree = 0, cases = 0;
    CHECK(routh_rhp_roots((const double[]){1, 3, 2, 6 - 1e-9}, 3, &rows) == 0 && rows == 0);
    CHECK(routh_rhp_roots((const double[]){1, 3, 2, 6 + 1e-9}, 3, &rows) == 2 && rows == 0);
    CHECK(routh_rhp_roots((const double[]){1, 3, 2, 6}, 3, &rows) == 0 && rows == 1);
    CHECK(routh_rhp_roots((const double[]){1, 3, 2, -1e-9}, 3, &rows) == 1 && rows == 0);
    draw_seed(13);
    for (int i = 0; i < 1000; i++) {
        double a = draw(-1, 3), b = draw(-1, 3), c = draw(-1, 3);
        int stable = a > 0 && b > 0 && c > 0 && a * b > c;
        agree += (routh_rhp_roots((const double[]){1, a, b, c}, 3, NULL) == 0) == stable;
        cases++;
    }
    CHECK(agree == cases);
}

int main(void)
{
    RUN(test_routh_count_random);
    RUN(test_routh_count_known_roots);
    RUN(test_routh_special_cases);
    RUN(test_routh_gain_limit);
    CHECK_DONE();
}
