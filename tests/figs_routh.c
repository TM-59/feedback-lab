/* Figures of docs/theory/02-routh-hurwitz.md. */
#include "../src/poly.h"
#include "../src/routh.h"
#include "../src/svg.h"
#include "figs.h"

#include <math.h>

enum { NB = 25, NC = 21, GAINS = 101 };

/* s^3 + 2 s^2 + b s + c over a grid of b and c. */
static int region(void)
{
    static double x[3][NB * NC], y[3][NB * NC];
    int count[3] = {0}, wrong = 0;
    for (int i = 0; i < NB; i++) {
        for (int j = 0; j < NC; j++) {
            double b = -1.05 + 0.25 * i, c = -2.05 + 0.6 * j; /* never on a border */
            int n = routh_rhp_roots((const double[]){1, 2, b, c}, 3, NULL);
            if (n < 0 || n > 2) {
                return -1;
            }
            wrong += (n == 0) != (b > 0 && c > 0 && 2 * b > c);
            x[n][count[n]] = b;
            y[n][count[n]++] = c;
        }
    }
    fprintf(values, "| routh-region.svg | s^3 + 2 s^2 + b s + c, %d points | %d stable, %d with one and "
                    "%d with two unstable roots; %d disagree with 0 < c < 2 b |\n",
            NB * NC, count[0], count[1], count[2], wrong);
    static const double bx[2] = {0, 5}, by[2] = {0, 10}, zx[2] = {-1.2, 5.1}, zy[2] = {0, 0};
    Series s[5] = {{"stable", x[0], y[0], count[0], "#2ca02c", SVG_DOTS},
                   {"one unstable root", x[1], y[1], count[1], "#ff7f0e", SVG_DOTS},
                   {"two unstable roots", x[2], y[2], count[2], "#d62728", SVG_DOTS},
                   {"c = 2 b", bx, by, 2, "#222222", SVG_LINE},
                   {"c = 0", zx, zy, 2, "#888888", SVG_LINE}};
    Chart ch = {"Routh's count for s^3 + 2 s^2 + b s + c", "b", "c", -1.2, 5.1, -2.5, 10.5, NULL, 0, 0};
    return svg_plot(fig_path("routh-region.svg"), &ch, s, 5);
}

/* The loop K / (s (s + 1)(s + 2)): the rightmost pole and the count against K. */
static int gain(void)
{
    static double k[GAINS], re[GAINS], n[GAINS];
    for (int i = 0; i < GAINS; i++) {
        double complex p[3];
        k[i] = 12.0 * i / (GAINS - 1);
        const double a[4] = {1, 3, 2, k[i]};
        if (poly_roots(a, 3, p) != 0) {
            return -1;
        }
        re[i] = fmax(creal(p[0]), fmax(creal(p[1]), creal(p[2])));
        n[i] = routh_rhp_roots(a, 3, NULL);
    }
    static const double at[4] = {1, 5.999, 6.001, 10};
    for (int i = 0; i < 4; i++) {
        double complex p[3];
        const double a[4] = {1, 3, 2, at[i]};
        if (poly_roots(a, 3, p) != 0) {
            return -1;
        }
        fprintf(values, "| routh-gain.svg | K = %.3f | %d unstable roots, largest real part %.6f |\n",
                at[i], routh_rhp_roots(a, 3, NULL),
                fmax(creal(p[0]), fmax(creal(p[1]), creal(p[2]))));
    }
    Series s[2] = {{"Routh's count", k, n, GAINS, "#d62728", SVG_DOTS},
                   {"largest real part of the poles", k, re, GAINS, "#1f77b4", SVG_LINE}};
    Chart ch = {"Stability of the loop K / (s (s + 1)(s + 2))", "K", "unstable poles; real part (1/s)",
                0, 12, -0.5, 2.5, "K = 6", 6, 6};
    return svg_plot(fig_path("routh-gain.svg"), &ch, s, 2);
}

int figs_routh(void)
{
    return region() | gain();
}
