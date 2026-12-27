/* Seeded random numbers and polynomials for the tests, the same in every run. */
#ifndef DRAW_H
#define DRAW_H

#include <complex.h>
#include <math.h>

static const double PI = 3.14159265358979323846;

static unsigned long long draw_state;

static inline void draw_seed(unsigned long long seed)
{
    draw_state = seed;
}

/* Uniform in [lo, hi), from a linear congruential generator. */
static inline double draw(double lo, double hi)
{
    draw_state = draw_state * 6364136223846793005ULL + 1442695040888963407ULL;
    return lo + (hi - lo) * (double)(draw_state >> 11) / 9007199254740992.0;
}

/* A monic polynomial of the given degree with drawn roots, real ones and conjugate pairs with real
 * and imaginary parts between -3 and 3, all at least apart from each other and with |Re| >= 0.05. */
static inline void draw_polynomial(int degree, double apart, double *a, double complex *roots)
{
    for (int n = 0; n < degree;) {
        int pair = degree - n >= 2 && draw(0, 1) < 0.5, clear;
        double re = draw(-3, 3), im = pair ? draw(0, 3) : 0;
        clear = fabs(re) >= 0.05 && (!pair || 2 * im >= apart);
        for (int i = 0; i < n; i++) {
            clear = clear && cabs(roots[i] - (re + I * im)) >= apart &&
                    cabs(roots[i] - (re - I * im)) >= apart;
        }
        if (clear) {
            roots[n++] = re + I * im;
            if (pair) {
                roots[n++] = re - I * im;
            }
        }
    }
    double complex p[32] = {1};
    for (int i = 0; i < degree; i++) {
        p[i + 1] = 0;
        for (int k = i + 1; k > 0; k--) {
            p[k] -= roots[i] * p[k - 1];
        }
    }
    for (int k = 0; k <= degree; k++) {
        a[k] = creal(p[k]);
    }
}

#endif
