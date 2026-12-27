/* Figures of docs/theory/05-nyquist.md. */
#include "../src/bode.h"
#include "../src/nyquist.h"
#include "../src/svg.h"
#include "figs.h"

#include <math.h>
#include <stddef.h>

enum { N = 801, GAINS = 100 };

static int curves(void)
{
    static const double k[2] = {4, 10}, px[1] = {-1}, py[1] = {0};
    static double x[2][N], y[2][N];
    for (int c = 0; c < 2; c++) {
        const TransferFunction g = {0, 3, {k[c]}, {1, 3, 3, 1}};
        int turns = 0, unstable = nyquist_count(&g, 0, &turns);
        for (int i = 0; i < N; i++) { /* w = tan u covers the whole axis */
            double complex l = loop_response(&g, 0, tan((i - N / 2) * 1.57 / (N / 2)));
            x[c][i] = creal(l);
            y[c][i] = cimag(l);
        }
        fprintf(values, "| nyquist-curves.svg | %g / (s + 1)^3 | %d clockwise encirclements, %d unstable "
                        "closed-loop poles; the curve crosses the negative real axis at %.6f |\n",
                k[c], turns, unstable, creal(loop_response(&g, 0, sqrt(3))));
    }
    Series s[3] = {{"K = 4", x[0], y[0], N, "#1f77b4", SVG_LINE},
                   {"K = 10", x[1], y[1], N, "#ff7f0e", SVG_LINE},
                   {"the point -1", px, py, 1, "#d62728", SVG_DOTS}};
    Chart c = {"Nyquist curves of K / (s + 1)^3 near -1", "real part", "imaginary part", -3, 2, -1.25, 1.25,
               NULL, 0, 0};
    return svg_plot(fig_path("nyquist-curves.svg"), &c, s, 3);
}

static int delay(void)
{
    static double k[GAINS], z[GAINS];
    double limit = acos(-1) / 2;
    int wrong = 0;
    for (int i = 0; i < GAINS; i++) {
        k[i] = 0.2 * (i + 1);
        TransferFunction g = {0, 1, {k[i]}, {1, 0}};
        z[i] = nyquist_count(&g, 1, NULL);
        wrong += z[i] != 2 * ceil((k[i] - limit) / (4 * limit));
    }
    fprintf(values, "| nyquist-delay.svg | K exp(-s) / s, %d gains up to %g | up to %g unstable poles; %d "
                    "counts differ from the closed form |\n",
            GAINS, k[GAINS - 1], z[GAINS - 1], wrong);
    Series s[1] = {{"nyquist_count", k, z, GAINS, "#1f77b4", SVG_DOTS}};
    Chart c = {"Unstable poles of the loop K exp(-s) / s", "K (1/s)", "unstable closed-loop poles", 0,
               20, -1, 7, "K = pi / 2", limit, 8};
    return svg_plot(fig_path("nyquist-delay.svg"), &c, s, 1);
}

int figs_nyquist(void)
{
    return curves() | delay();
}
