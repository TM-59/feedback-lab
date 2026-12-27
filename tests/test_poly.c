/* Roots and eigenvalues against polynomials and matrices whose roots are known. They are the
 * reference of the tests of Routh's array and the root locus, so they are checked on their own. */
#include "../src/poly.h"
#include "check.h"
#include "draw.h"

#include <math.h>

/* The largest distance of a wanted root to the nearest computed one. */
static double root_error(const double complex *got, const double complex *want, int n)
{
    double err = 0;
    for (int i = 0; i < n; i++) {
        double near = INFINITY;
        for (int j = 0; j < n; j++) {
            near = fmin(near, cabs(got[j] - want[i]));
        }
        err = worse(err, near);
    }
    return err;
}

static void test_known_roots(void)
{
    static const double quartic[5] = {1, 4, 14, 20, 0}; /* s (s + 2) (s^2 + 2 s + 10) */
    static const double complex q[4] = {0, -2, -1 + 3 * I, -1 - 3 * I};
    static const double unity[7] = {1, 0, 0, 0, 0, 0, -1};
    double complex u[6], got[6];
    CHECK(poly_roots(quartic, 4, got) == 0);
    CHECK_LE(root_error(got, q, 4), 1e-13);
    for (int k = 0; k < 6; k++) {
        u[k] = cexp(I * k * PI / 3);
    }
    CHECK(poly_roots(unity, 6, got) == 0);
    CHECK_LE(root_error(got, u, 6), 1e-13);
}

/* 2000 polynomials of degree 2 to 8 built from drawn roots at least 0.2 apart. */
static void test_drawn_roots(void)
{
    double err = 0, residual = 0;
    int compared = 0;
    draw_seed(3);
    for (int c = 0; c < 2000; c++) {
        double complex want[8], got[8];
        double a[9];
        int n = 2 + c % 7;
        draw_polynomial(n, 0.2, a, want);
        compared += poly_roots(a, n, got) == 0;
        err = worse(err, root_error(got, want, n));
        for (int i = 0; i < n; i++) {
            double size = 0;
            for (int k = 0; k <= n; k++) {
                size = size * cabs(got[i]) + fabs(a[k]);
            }
            residual = worse(residual, cabs(poly_eval(a, n, got[i])) / size);
        }
    }
    printf("  %d of 2000 polynomials compared\n", compared);
    CHECK_LE(err, 1e-8);
    CHECK_LE(residual, 1e-14);
    CHECK(compared == 2000);
}

/* A similarity transformation leaves the eigenvalues 1, 2, 3 + 4 i and 3 - 4 i alone. */
static void test_eigenvalues(void)
{
    static const double block[4][4] = {{1, 0, 0, 0}, {0, 2, 0, 0}, {0, 0, 3, 4}, {0, 0, -4, 3}};
    static const double complex want[4] = {1, 2, 3 + 4 * I, 3 - 4 * I};
    double a[16];
    double complex w[4];
    for (int i = 0; i < 4; i++) { /* (1 + u v^T) block (1 - u v^T / (1 + v.u)), v = (1, 1, 1, 1) */
        for (int j = 0; j < 4; j++) {
            static const double x[4] = {1, -2, 0.5, 1.5}; /* v.x = 1 */
            double left[4];
            for (int k = 0; k < 4; k++) {
                left[k] = block[i][k];
                for (int m = 0; m < 4; m++) {
                    left[k] += x[i] * block[m][k];
                }
            }
            double sum = left[0] * x[0] + left[1] * x[1] + left[2] * x[2] + left[3] * x[3];
            a[i * 4 + j] = left[j] - sum / 2;
        }
    }
    CHECK(eigenvalues(a, 4, w) == 0);
    CHECK_LE(root_error(w, want, 4), 1e-12);
    a[5] = NAN;
    CHECK(eigenvalues(a, 4, w) == -1);
    CHECK(poly_roots((const double[]){0, 1, 2}, 2, w) == -1);
}

int main(void)
{
    RUN(test_known_roots);
    RUN(test_drawn_roots);
    RUN(test_eigenvalues);
    CHECK_DONE();
}
