/* Figures of docs/theory/03-root-locus.md. */
#include "../src/locus.h"
#include "../src/svg.h"
#include "figs.h"

#include <math.h>
#include <stddef.h>

enum { GAINS = 120, ARC = 200 };

static const char *colors[3] = {"#1f77b4", "#ff7f0e", "#d62728"};
static const char *names[3] = {"branch 1", "branch 2", "branch 3"};

/* The poles of k g for GAINS gains in geometric progression, one series of points per branch. */
static int branches(const TransferFunction *g, double from, double to, double x[3][GAINS],
                    double y[3][GAINS], Series *s)
{
    static double gains[GAINS];
    static double complex poles[3 * GAINS];
    for (int i = 0; i < GAINS; i++) {
        gains[i] = from * pow(to / from, (double)i / (GAINS - 1));
    }
    int n = root_locus(g, gains, GAINS, poles);
    for (int b = 0; b < n; b++) {
        for (int i = 0; i < GAINS; i++) {
            x[b][i] = creal(poles[i * n + b]);
            y[b][i] = cimag(poles[i * n + b]);
        }
        s[b] = (Series){names[b], x[b], y[b], GAINS, colors[b], SVG_DOTS};
    }
    return n;
}

static int third_order(void)
{
    static const TransferFunction g = {0, 3, {1}, {1, 3, 2, 0}};
    static const double px[3] = {0, -1, -2}, py[3] = {0, 0, 0};
    static double x[3][GAINS], y[3][GAINS], ax[3][2], ay[3][2];
    double centroid, angle[TF_MAX], at[2 * TF_MAX], k[2 * TF_MAX];
    double complex p[3];
    const double limit = 6;
    Series s[7];
    if (locus_asymptotes(&g, &centroid, angle) != 3 || branches(&g, 0.02, 200, x, y, s + 3) != 3 ||
        locus_breakaway(&g, at, k) != 1 || root_locus(&g, &limit, 1, p) != 3) {
        return -1;
    }
    for (int a = 0; a < 3; a++) {
        ax[a][0] = centroid;
        ay[a][0] = 0;
        ax[a][1] = centroid + 8 * cos(angle[a]);
        ay[a][1] = 8 * sin(angle[a]);
        s[a] = (Series){a ? NULL : "asymptotes", ax[a], ay[a], 2, "#aaaaaa", SVG_LINE};
    }
    s[6] = (Series){"open-loop poles", px, py, 3, "#222222", SVG_DOTS};
    fprintf(values, "| locus-third-order.svg | K / (s (s + 1)(s + 2)) | asymptotes through %.6f at %.1f, "
                    "%.1f and %.1f degrees; breakaway at %.9f for K = %.9f; poles for K = 6:",
            centroid, angle[0] * 180 / acos(-1), angle[1] * 180 / acos(-1), angle[2] * 180 / acos(-1),
            at[0], k[0]);
    for (int b = 0; b < 3; b++) {
        fprintf(values, "%s %.6f%+.6fi", b ? "," : "", fabs(creal(p[b])) < 1e-9 ? 0 : creal(p[b]), cimag(p[b]));
    }
    fprintf(values, " |\n");
    Chart c = {"Root locus of K / (s (s + 1)(s + 2))", "real part (1/s)", "imaginary part (1/s)", -8,
               3.8, -3, 3, "", 0, 0};
    return svg_plot(fig_path("locus-third-order.svg"), &c, s, 7);
}

static int circle(void)
{
    static const TransferFunction g = {1, 2, {1, 2}, {1, 1, 0}};
    static const double px[2] = {0, -1}, py[2] = {0, 0}, zx[1] = {-2}, zy[1] = {0};
    static double x[3][GAINS], y[3][GAINS], cx[ARC + 1], cy[ARC + 1];
    double at[2 * TF_MAX], k[2 * TF_MAX], off = 0;
    int round = 0;
    Series s[5];
    if (branches(&g, 0.02, 50, x, y, s + 1) != 2 || locus_breakaway(&g, at, k) != 2) {
        return -1;
    }
    for (int i = 0; i <= ARC; i++) {
        cx[i] = -2 + sqrt(2) * cos(2 * acos(-1) * i / ARC);
        cy[i] = sqrt(2) * sin(2 * acos(-1) * i / ARC);
    }
    for (int b = 0; b < 2; b++) {
        for (int i = 0; i < GAINS; i++) {
            if (fabs(y[b][i]) > 1e-6) {
                off = fmax(off, fabs(hypot(x[b][i] + 2, y[b][i]) - sqrt(2)));
                round++;
            }
        }
    }
    fprintf(values, "| locus-circle.svg | K (s + 2) / (s (s + 1)) | branches meet at %.9f (K = %.9f) and "
                    "%.9f (K = %.9f); %d complex poles within %.1e of the circle |\n",
            at[1], k[1], at[0], k[0], round, off);
    s[0] = (Series){"circle about the zero, radius sqrt 2", cx, cy, ARC + 1, "#aaaaaa", SVG_LINE};
    s[3] = (Series){"open-loop poles", px, py, 2, "#222222", SVG_DOTS};
    s[4] = (Series){"zero", zx, zy, 1, "#2ca02c", SVG_DOTS};
    Chart c = {"Root locus of K (s + 2) / (s (s + 1))", "real part (1/s)", "imaginary part (1/s)",
               -6.4, 1.5, -2, 2, NULL, 0, 0};
    return svg_plot(fig_path("locus-circle.svg"), &c, s, 5);
}

int figs_locus(void)
{
    return third_order() | circle();
}
