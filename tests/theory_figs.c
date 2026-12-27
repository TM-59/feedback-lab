/* Regenerates the figures of docs/theory and the measured values quoted there:
 *   ./theory_figs docs/theory/figures
 * Everything is computed by the models in src/; nothing is drawn by hand. */
#include "../src/control.h"
#include "../src/svg.h"
#include "figs.h"

#include <math.h>
#include <stdio.h>
#include <string.h>

enum { NMAX = 80000, EMAX = 64, EVERY = 40 };

static char dir[512];
FILE *values;
static double y[NMAX + 1];
static double te[EMAX], ee[EMAX];
static const double PI = 3.14159265358979323846;

const char *fig_path(const char *name)
{
    static char buf[600];
    snprintf(buf, sizeof buf, "%s/%s", dir, name);
    return buf;
}

static const char *colors[5] = {"#1f77b4", "#ff7f0e", "#2ca02c", "#d62728", "#9467bd"};

/* S01: step responses for several damping ratios, with the measured peaks. */
static int step_figure(void)
{
    static const double zetas[5] = {0.1, 0.3, 0.5, 0.7, 1.0};
    static double tx[NMAX / EVERY + 1], ty[5][NMAX / EVERY + 1], px[4], py[4];
    static char names[6][64];
    const double dt = 1e-3, span = 20;
    const int steps = (int)lround(span / dt), m = steps / EVERY;
    Series s[6];
    for (int c = 0; c < 5; c++) {
        if (second_order_step(zetas[c], 1, dt, steps, y) != 0) {
            return -1;
        }
        for (int i = 0; i <= m; i++) {
            tx[i] = i * EVERY * dt;
            ty[c][i] = y[i * EVERY];
        }
        snprintf(names[c], sizeof names[0], "zeta = %.1f", zetas[c]);
        s[c] = (Series){names[c], tx, ty[c], m + 1, colors[c], SVG_LINE};
        if (zetas[c] < 1) {
            int n = extrema(y, steps + 1, dt, 1.0, te, ee, EMAX);
            double mp = exp(-zetas[c] * PI / sqrt(1 - zetas[c] * zetas[c]));
            double tp = PI / sqrt(1 - zetas[c] * zetas[c]);
            if (n < 1) {
                return -1;
            }
            px[c] = te[0];
            py[c] = 1 + ee[0];
            fprintf(values, "| step.svg | zeta = %.1f, wn = 1 | overshoot %.9f (formula %.9f), peak time "
                            "%.6f s (formula %.6f s) |\n",
                    zetas[c], ee[0], mp, te[0], tp);
        } else {
            double top = 0;
            for (int k = 0; k <= steps; k++) {
                top = y[k] > top ? y[k] : top;
            }
            fprintf(values, "| step.svg | zeta = 1.0, wn = 1 | largest sample %.9f in 20 s |\n", top);
        }
    }
    snprintf(names[5], sizeof names[0], "measured peaks");
    s[5] = (Series){names[5], px, py, 4, "#222222", SVG_DOTS};
    Chart ch = {"Step response of the second-order system", "t (s), wn = 1 rad/s", "y", 0, span, 0,
                2.4, NULL, 0, 6};
    return svg_plot(fig_path("step.svg"), &ch, s, 6);
}

/* S02: log10 |y - 1| with the measured extrema and the envelope exp(-zeta wn t); the settling
 * times for zeta = 0.1 .. 0.8. */
static int envelope_figure(void)
{
    static const double zetas[2] = {0.2, 0.5};
    static double tx[NMAX / EVERY + 1], ly[2][NMAX / EVERY + 1], ex[2][EMAX], ey[2][EMAX];
    static double vx[2], vy[2][2];
    static char names[6][64];
    const double dt = 1e-3, span = 25;
    const int steps = (int)lround(span / dt), m = steps / EVERY;
    Series s[6];
    for (int c = 0; c < 2; c++) {
        double z = zetas[c];
        if (second_order_step(z, 1, dt, steps, y) != 0) {
            return -1;
        }
        for (int i = 0; i <= m; i++) {
            double e = fabs(y[i * EVERY] - 1);
            tx[i] = i * EVERY * dt;
            ly[c][i] = log10(e > 1e-9 ? e : 1e-9);
        }
        int n = extrema(y, steps + 1, dt, 1.0, te, ee, EMAX);
        if (n < 3) {
            return -1;
        }
        for (int j = 0; j < n; j++) {
            ex[c][j] = te[j];
            ey[c][j] = log10(ee[j]);
        }
        vx[0] = 0;
        vx[1] = span;
        vy[c][0] = 0;
        vy[c][1] = -z * span / log(10);
        snprintf(names[3 * c], sizeof names[0], "|y - 1|, zeta = %.1f", z);
        snprintf(names[3 * c + 1], sizeof names[0], "  extrema");
        snprintf(names[3 * c + 2], sizeof names[0], "  exp(-zeta wn t)");
        s[3 * c] = (Series){names[3 * c], tx, ly[c], m + 1, colors[c], SVG_LINE};
        s[3 * c + 1] = (Series){names[3 * c + 1], ex[c], ey[c], n, colors[c], SVG_DOTS};
        s[3 * c + 2] = (Series){names[3 * c + 2], vx, vy[c], 2, "#888888", SVG_LINE};
    }
    for (int i = 1; i <= 8; i++) {
        double z = 0.1 * i, root = sqrt(1 - z * z), bound = log(1 / (0.02 * root)) / z;
        double run = 4.5 * PI / root > 1.2 * bound ? 4.5 * PI / root : 1.2 * bound;
        int st = (int)(run / dt);
        if (st > NMAX || second_order_step(z, 1, dt, st, y) != 0) {
            return -1;
        }
        int n = extrema(y, st + 1, dt, 1.0, te, ee, EMAX);
        double sigma = envelope_rate(te, ee, n);
        double t2 = settling_time(y, st + 1, dt, 1.0, 0.02);
        fprintf(values, "| envelope.svg | zeta = %.1f, wn = 1 | %d extrema, 4/sigma = %.6f s (4/(zeta wn) "
                        "= %.6f s); 2 %% settling time %.4f s = %.3f of 4/(zeta wn), bound %.4f s |\n",
                z, n, 4 / sigma, 4 / z, t2, t2 / (4 / z), bound);
    }
    Chart ch = {"Error of the step response and its envelope", "t (s), wn = 1 rad/s",
                "log10 |y - 1|", 0, span, -8, 4.5, NULL, 0, 5};
    return svg_plot(fig_path("envelope.svg"), &ch, s, 6);
}

/* S03: PD and PID on the mass-damper, set-point step at 0 and disturbance step at 10 s. */
static int pid_figure(void)
{
    const double mass = 2, damp = 0.5, zeta = 0.5, wn = 2, dt = 5e-4, d = 4, span = 30;
    const int steps = (int)lround(span / dt), m = steps / EVERY, k_dist = (int)lround(10 / dt);
    static double tx[NMAX / EVERY + 1], yp[NMAX / EVERY + 1], yi[NMAX / EVERY + 1], lx[2], ll[2];
    Pid pid;
    if (pid_place_poles(mass, damp, zeta, wn, &pid) != 0 ||
        pid_simulate(&pid, mass, damp, 1, d, k_dist, dt, steps, y) != 0) {
        return -1;
    }
    for (int i = 0; i <= m; i++) {
        tx[i] = i * EVERY * dt;
        yp[i] = y[i * EVERY];
    }
    double pd_end = y[steps];
    double kimax = (damp + pid.kd) * pid.kp / mass;
    fprintf(values, "| pid.svg | m = 2 kg, b = 0.5 N s/m, zeta = 0.5, wn = 2 rad/s | kp = %.6f N/m, "
                    "kd = %.6f N s/m, ki max = %.6f N/(m s) |\n",
            pid.kp, pid.kd, kimax);
    fprintf(values, "| pid.svg | PD, d = 4 N from 10 s | y(30 s) - r = %.9f (d/kp = %.9f) |\n",
            pd_end - 1, d / pid.kp);
    pid.ki = 0.4 * kimax;
    if (pid_simulate(&pid, mass, damp, 1, d, k_dist, dt, steps, y) != 0) {
        return -1;
    }
    double top = 0;
    for (int i = 0; i <= m; i++) {
        yi[i] = y[i * EVERY];
    }
    for (int k = k_dist; k <= steps; k++) {
        top = y[k] > top ? y[k] : top;
    }
    fprintf(values, "| pid.svg | PID, ki = %.3f N/(m s), d = 4 N from 10 s | largest y after 10 s "
                    "%.6f, y(30 s) - r = %.3e |\n",
            pid.ki, top, y[steps] - 1);
    lx[0] = 0;
    lx[1] = span;
    ll[0] = ll[1] = 1 + d / pid.kp;
    Series s[3] = {{"PD (ki = 0)", tx, yp, m + 1, colors[0], SVG_LINE},
                   {"PID (ki = 0.4 ki max)", tx, yi, m + 1, colors[3], SVG_LINE},
                   {"r + d / kp", lx, ll, 2, "#888888", SVG_LINE}};
    Chart ch = {"PD and PID on a mass-damper", "t (s)", "y (m)", 0, span, 0, 2.4, "disturbance on",
                10, 6};
    return svg_plot(fig_path("pid.svg"), &ch, s, 3);
}

int main(int argc, char **argv)
{
    if (argc != 2 || strlen(argv[1]) >= sizeof dir) {
        fprintf(stderr, "usage: %s <output directory>\n", argv[0]);
        return 2;
    }
    strcpy(dir, argv[1]);
    values = fopen(fig_path("values.md"), "w");
    if (!values) {
        perror("values.md");
        return 1;
    }
    fprintf(values, "# Measured values\n\nWritten by `make theory-figs` (tests/theory_figs.c); "
                    "do not edit by hand.\n\nFourth-order Runge-Kutta; every measured quantity is "
                    "taken from the samples.\n\n| Figure | Point | Value |\n|---|---|---|\n");
    int bad = step_figure() | envelope_figure() | pid_figure() | figs_routh() |
              figs_locus() | figs_bode() | figs_nyquist() | figs_state();
    if (fclose(values) != 0 || bad) {
        fprintf(stderr, "theory_figs: could not write every figure\n");
        return 1;
    }
    return 0;
}
