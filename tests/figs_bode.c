/* Figures of docs/theory/04-bode-margins.md. */
#include "../src/bode.h"
#include "../src/svg.h"
#include "figs.h"

#include <math.h>
#include <stddef.h>

enum { N = 400, ZETAS = 19 };

static const double DEGREES = 57.29577951308232;

static int bode_plot(void)
{
    const TransferFunction g = {0, 3, {sqrt(10)}, {1, 3, 2, 0}};
    static double w[N], x[N], db[N], phase[N];
    Margins m;
    for (int i = 0; i < N; i++) {
        x[i] = -2 + 4.0 * i / (N - 1);
        w[i] = pow(10, x[i]);
    }
    if (bode(&g, 0, w, N, db, phase) != 0 || loop_margins(&g, 0, 1e-3, 1e3, &m) != 0) {
        return -1;
    }
    for (int i = 0; i < N; i++) {
        phase[i] *= DEGREES;
    }
    double at[1] = {log10(m.phase_crossover)}, gm[1] = {-20 * log10(m.gain_margin)};
    double wc[1] = {log10(m.gain_crossover)}, pm[1] = {m.phase_margin * DEGREES - 180};
    static const double ends[2] = {-2, 2}, zero[2] = {0, 0}, half[2] = {-180, -180};
    fprintf(values, "| bode-magnitude.svg, bode-phase.svg | sqrt(10) / (s (s + 1)(s + 2)) | gain crossover "
                    "%.9f rad/s, phase margin %.6f degrees; phase crossover %.9f rad/s, gain margin "
                    "%.9f (%.4f dB) |\n",
            m.gain_crossover, m.phase_margin * DEGREES, m.phase_crossover, m.gain_margin, -gm[0]);
    Series a[3] = {{"0 dB", ends, zero, 2, "#aaaaaa", SVG_LINE},
                   {"magnitude", x, db, N, "#1f77b4", SVG_LINE},
                   {"at the phase crossover: minus the gain margin", at, gm, 1, "#d62728", SVG_DOTS}};
    Chart ca = {"Magnitude of sqrt(10) / (s (s + 1)(s + 2))", "log10 of the frequency (rad/s)",
                "magnitude (dB)", -2, 2, -120, 60, "gain crossover", wc[0], wc[0]};
    Series p[3] = {{"-180 degrees", ends, half, 2, "#aaaaaa", SVG_LINE},
                   {"phase", x, phase, N, "#1f77b4", SVG_LINE},
                   {"at the gain crossover: -180 degrees + phase margin", wc, pm, 1, "#d62728",
                    SVG_DOTS}};
    Chart cp = {"Phase of sqrt(10) / (s (s + 1)(s + 2))", "log10 of the frequency (rad/s)",
                "phase (degrees)", -2, 2, -280, -80, "gain crossover", wc[0], wc[0]};
    return svg_plot(fig_path("bode-magnitude.svg"), &ca, a, 3) |
           svg_plot(fig_path("bode-phase.svg"), &cp, p, 3);
}

static int damping(void)
{
    static double z[ZETAS], pm[ZETAS], zl[N], exact[N];
    static const double rx[2] = {0, 0.8}, ry[2] = {0, 80};
    double off = 0;
    for (int i = 0; i < ZETAS; i++) {
        z[i] = 0.05 * (i + 1);
        TransferFunction g = {0, 2, {1}, {1, 2 * z[i], 0}};
        Margins m;
        if (loop_margins(&g, 0, 1e-3, 1e3, &m) != 0) {
            return -1;
        }
        pm[i] = m.phase_margin * DEGREES;
        if (z[i] < 0.61) {
            off = fmax(off, fabs(pm[i] - 100 * z[i]));
        }
        if (i == 1 || i == 9 || i == 13) {
            fprintf(values, "| bode-damping.svg | damping ratio %.2f | phase margin %.4f degrees |\n",
                    z[i], pm[i]);
        }
    }
    fprintf(values, "| bode-damping.svg | damping ratios 0.05 to 0.60 | phase margin within %.2f degrees "
                    "of 100 times the ratio |\n",
            off);
    for (int i = 0; i < N; i++) {
        zl[i] = 1.0 * i / (N - 1);
        double q = zl[i] * zl[i];
        exact[i] = atan2(2 * zl[i], sqrt(sqrt(1 + 4 * q * q) - 2 * q)) * DEGREES;
    }
    Series s[3] = {{"100 times the damping ratio", rx, ry, 2, "#aaaaaa", SVG_LINE},
                   {"closed form", zl, exact, N, "#222222", SVG_LINE},
                   {"loop_margins", z, pm, ZETAS, "#1f77b4", SVG_DOTS}};
    Chart c = {"Phase margin of the second-order loop", "damping ratio", "phase margin (degrees)", 0, 1,
               0, 85, NULL, 0, 0};
    return svg_plot(fig_path("bode-damping.svg"), &c, s, 3);
}

int figs_bode(void)
{
    return bode_plot() | damping();
}
