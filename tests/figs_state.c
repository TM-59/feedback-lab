/* Figures of docs/theory/06-state-feedback.md. */
#include "../src/poly.h"
#include "../src/state.h"
#include "../src/svg.h"
#include "figs.h"

#include <math.h>
#include <stddef.h>

enum { NEAR = 21, LINE = 2 };

/* The largest gain against the distance between two modes. */
static int gains(void)
{
    static const double b[2] = {1, 1}, p[3] = {1, 5, 6};
    static double x[NEAR], y[NEAR], far[NEAR], ex[LINE] = {-6, 0}, ey[LINE];
    double off = 0;
    for (int i = 0; i < NEAR; i++) {
        double delta = pow(10, -6 + 0.25 * i), k[2];
        const double a[4] = {-1, 0, 0, -1 - delta};
        if (place_poles(a, b, 2, p, k) != 0) {
            return -1;
        }
        x[i] = log10(delta);
        y[i] = log10(fabs(k[0]));
        far[i] = log10(controllability(a, b, 2));
        off = fmax(off, fabs(k[0] * delta / 2 - 1));
        if (i % 8 == 0) {
            fprintf(values, "| state-controllability.svg | delta = %.0e | gains %.6g and %.6g, "
                            "controllability %.3g |\n",
                    delta, k[0], k[1], pow(10, far[i]));
        }
    }
    fprintf(values, "| state-controllability.svg | delta from 1e-6 to 0.1 | largest gain within %.1e "
                    "(relative) of 2 / delta |\n",
            off);
    for (int i = 0; i < LINE; i++) {
        ey[i] = log10(2) - ex[i];
    }
    Series s[3] = {{"2 / delta", ex, ey, LINE, "#aaaaaa", SVG_LINE},
                   {"largest gain", x, y, NEAR, "#1f77b4", SVG_DOTS},
                   {"controllability", x, far, NEAR, "#d62728", SVG_DOTS}};
    Chart c = {"Two modes that the input can hardly tell apart", "log10 of delta (1/s)", "log10 of the value",
               -6.5, 0, -8, 8, NULL, 0, 0};
    return svg_plot(fig_path("state-controllability.svg"), &c, s, 3);
}

/* Four poles before and after the feedback. */
static int poles(void)
{
    enum { N = 4 };
    static const double a[N * N] = {0, 1, 0, 0, 3, -0.4, 1, 0, 0, 0, 0, 1, 1, 0, -4, 0.3},
                        b[N] = {0, 0.5, 0, 1};
    /* (s^2 + 2 s + 5)(s^2 + 7 s + 12) */
    static const double p[N + 1] = {1, 9, 31, 59, 60};
    static const double tx[N] = {-1, -1, -3, -4}, ty[N] = {2, -2, 0, 0};
    static double x[2][N], y[2][N];
    double k[N], closed[N * N], off = 0;
    double complex w[2][N];
    if (place_poles(a, b, N, p, k) != 0) {
        return -1;
    }
    closed_loop_matrix(a, b, N, k, closed);
    if (eigenvalues(a, N, w[0]) != 0 || eigenvalues(closed, N, w[1]) != 0) {
        return -1;
    }
    fprintf(values, "| state-poles.svg | plant with four states | gains %.4f, %.4f, %.4f, %.4f; "
                    "open-loop poles",
            k[0], k[1], k[2], k[3]);
    for (int i = 0; i < N; i++) {
        double near = INFINITY;
        for (int j = 0; j < N; j++) {
            near = fmin(near, cabs(w[1][j] - (tx[i] + I * ty[i])));
        }
        off = fmax(off, near);
        for (int c = 0; c < 2; c++) {
            x[c][i] = creal(w[c][i]);
            y[c][i] = cimag(w[c][i]);
        }
        fprintf(values, " %.4f%+.4fi", x[0][i], y[0][i]);
    }
    fprintf(values, "; placed poles within %.1e of the targets |\n", off);
    static double ring[N][33], ring_y[N][33];
    Series s[N + 2];
    for (int i = 0; i < N; i++) { /* a ring around each target */
        for (int j = 0; j < 33; j++) {
            ring[i][j] = tx[i] + 0.12 * cos(j * acos(-1) / 16);
            ring_y[i][j] = ty[i] + 0.12 * sin(j * acos(-1) / 16);
        }
        s[i] = (Series){i ? NULL : "targets", ring[i], ring_y[i], 33, "#888888", SVG_LINE};
    }
    s[N] = (Series){"poles of the plant", x[0], y[0], N, "#ff7f0e", SVG_DOTS};
    s[N + 1] = (Series){"poles with feedback", x[1], y[1], N, "#1f77b4", SVG_DOTS};
    Chart c = {"Poles before and after state feedback", "real part (1/s)", "imaginary part (1/s)", -5,
               5, -2.5, 2.5, "", 0, 0};
    return svg_plot(fig_path("state-poles.svg"), &c, s, N + 2);
}

int figs_state(void)
{
    return gains() | poles();
}
