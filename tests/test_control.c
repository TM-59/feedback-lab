/* Second-order step response and PID tuning against the closed forms (S01-S03 of
 * docs/theory/01-second-order-step.md). The closed forms are written out here, independently of
 * src/control.c; every measured quantity comes from the simulated samples. */
#include "../src/control.h"
#include "check.h"

#include <math.h>

enum { NMAX = 200000, EMAX = 64 };

static double y[NMAX + 1];
static double te[EMAX], ee[EMAX];

static const double PI = 3.14159265358979323846;

/* The larger of m and d, and NaN when either is NaN (fmax would drop it and let a NaN pass). */
static double worse(double m, double d)
{
    return (isnan(m) || isnan(d)) ? NAN : (d <= m ? m : d);
}

/* worse keeps a NaN held in either argument, so an error seeded with NaN for a refused call stays
 * NaN after finite values are folded in. */
static void test_worse_keeps_nan(void)
{
    CHECK(isnan(worse(NAN, 1.0)));
    CHECK(isnan(worse(1.0, NAN)));
    CHECK(worse(1.0, 2.0) == 2.0);
    CHECK(worse(2.0, 1.0) == 2.0);
}

static void fill_nan(int count)
{
    for (int k = 0; k < count; k++) {
        y[k] = NAN;
    }
    for (int j = 0; j < EMAX; j++) {
        te[j] = ee[j] = NAN;
    }
}

/* The closed-form unit step response for any zeta > 0. */
static double exact_step(double zeta, double wn, double t)
{
    double s = zeta * wn;
    if (zeta < 1) {
        double wd = wn * sqrt(1 - zeta * zeta);
        return 1 - exp(-s * t) * (cos(wd * t) + s / wd * sin(wd * t));
    }
    if (zeta == 1) {
        return 1 - exp(-wn * t) * (1 + wn * t);
    }
    double r = wn * sqrt(zeta * zeta - 1), p1 = s - r, p2 = s + r;
    return 1 - (p2 * exp(-p1 * t) - p1 * exp(-p2 * t)) / (p2 - p1);
}

static double overshoot(double zeta)
{
    return exp(-zeta * PI / sqrt(1 - zeta * zeta));
}

/* The largest |y_k - exact| over k = 0..steps, and the number of finite samples in *finite. */
static double sample_error(double zeta, double wn, double dt, int steps, int *finite)
{
    double err = 0;
    *finite = 0;
    for (int k = 0; k <= steps; k++) {
        *finite += isfinite(y[k]) != 0;
        err = worse(err, fabs(y[k] - exact_step(zeta, wn, k * dt)));
    }
    return err;
}

/* S01: overshoot and peak time measured from the samples; no overshoot for zeta >= 1. */
static void test_overshoot_and_peak_time(void)
{
    static const double wns[2] = {1, 10};
    double err_mp = 0, err_tp = 0, err_y = 0, top = 0, err_c = 0;
    int compared = 0;
    for (int i = 1; i <= 9; i++) {
        for (int w = 0; w < 2; w++) {
            double zeta = 0.1 * i, wn = wns[w], dt = 1e-3 / wn;
            double wd = wn * sqrt(1 - zeta * zeta);
            int steps = (int)(1.5 * PI / wd / dt), finite;
            fill_nan(steps + 1);
            int rc = second_order_step(zeta, wn, dt, steps, y);
            int n = extrema(y, steps + 1, dt, 1.0, te, ee, EMAX);
            err_mp = worse(err_mp, fabs(ee[0] - overshoot(zeta)) / overshoot(zeta));
            err_tp = worse(err_tp, fabs(te[0] - PI / wd) / (PI / wd));
            err_y = worse(err_y, sample_error(zeta, wn, dt, steps, &finite));
            compared += rc == 0 && n >= 1 && finite == steps + 1;
        }
    }
    static const double zetas[2] = {1.0, 1.5};
    for (int i = 0; i < 2; i++) {
        for (int w = 0; w < 2; w++) {
            double zeta = zetas[i], wn = wns[w], dt = 1e-3 / wn;
            int steps = (int)(10 / wn / dt), finite = 0;
            fill_nan(steps + 1);
            int rc = second_order_step(zeta, wn, dt, steps, y);
            for (int k = 0; k <= steps; k++) {
                top = worse(top, y[k]);
                finite += isfinite(y[k]) != 0;
            }
            if (zeta == 1) {
                int f;
                err_c = worse(err_c, sample_error(zeta, wn, dt, steps, &f));
            }
            compared += rc == 0 && finite == steps + 1;
        }
    }
    printf("  %d of 22 cases compared\n", compared);
    CHECK_LE(err_mp, 1e-2);
    CHECK_LE(err_tp, 1e-2);
    CHECK_LE(err_y, 1e-6);
    CHECK_LE(top, 1 + 1e-9);
    CHECK_LE(err_c, 1e-6);
    CHECK(compared == 22);
}

/* S02: the envelope bounds the error, the extrema decay as exp(-zeta wn t), and the 2 % settling
 * time is below the envelope bound. */
static void test_settling_envelope(void)
{
    static const double wns[2] = {1, 10};
    double err_ts = 0, excess = 0;
    int compared = 0, fewest = EMAX, below = 0;
    for (int i = 1; i <= 8; i++) {
        for (int w = 0; w < 2; w++) {
            double zeta = 0.1 * i, wn = wns[w], dt = 1e-3 / wn, s = zeta * wn;
            double root = sqrt(1 - zeta * zeta), wd = wn * root;
            double bound = log(1 / (0.02 * root)) / s;
            double span = 4.5 * PI / wd > 1.2 * bound ? 4.5 * PI / wd : 1.2 * bound;
            int steps = (int)(span / dt), finite = 0;
            fill_nan(steps + 1);
            int rc = second_order_step(zeta, wn, dt, steps, y);
            int n = extrema(y, steps + 1, dt, 1.0, te, ee, EMAX);
            double sigma = envelope_rate(te, ee, n);
            err_ts = worse(err_ts, fabs(4 / sigma - 4 / s) / (4 / s));
            for (int k = 0; k <= steps; k++) {
                finite += isfinite(y[k]) != 0;
                excess = worse(excess, fabs(y[k] - 1) - exp(-s * k * dt) / root);
            }
            double t2 = settling_time(y, steps + 1, dt, 1.0, 0.02);
            below += t2 > 0 && t2 <= bound;
            fewest = n < fewest ? n : fewest;
            compared += rc == 0 && n >= 3 && finite == steps + 1;
        }
    }
    printf("  %d of 16 cases compared, at least %d extrema each, %d of 16 settle within the bound\n",
           compared, fewest, below);
    CHECK(fewest >= 3);
    CHECK_LE(err_ts, 1e-2);
    CHECK_LE(excess, 1e-9);
    CHECK(below == 16);
    CHECK(compared == 16);
}

static const double M = 2.0, B = 0.5;

/* S03: the placed gains turn the mass-damper loop into the second-order system. */
static void test_pid_pole_placement(void)
{
    static const double targets[3][2] = {{0.3, 2}, {0.5, 4}, {0.7, 1}};
    double err_gain = 0, err_mp = 0, err_tp = 0, err_ts = 0, err_y = 0;
    int compared = 0;
    for (int c = 0; c < 3; c++) {
        double zeta = targets[c][0], wn = targets[c][1], dt = 1e-3 / wn;
        double wd = wn * sqrt(1 - zeta * zeta);
        double kp = M * wn * wn, kd = 2 * zeta * wn * M - B;
        Pid pid = {NAN, NAN, NAN};
        int rp = pid_place_poles(M, B, zeta, wn, &pid);
        err_gain = worse(err_gain, fabs(pid.kp - kp) / kp);
        err_gain = worse(err_gain, fabs(pid.kd - kd) / kd);
        err_gain = worse(err_gain, fabs(pid.ki));
        int steps = (int)(4.5 * PI / wd / dt), finite;
        fill_nan(steps + 1);
        int rc = pid_simulate(&pid, M, B, 1.0, 0.0, steps + 1, dt, steps, y);
        int n = extrema(y, steps + 1, dt, 1.0, te, ee, EMAX);
        err_mp = worse(err_mp, fabs(ee[0] - overshoot(zeta)) / overshoot(zeta));
        err_tp = worse(err_tp, fabs(te[0] - PI / wd) / (PI / wd));
        double sigma = envelope_rate(te, ee, n);
        err_ts = worse(err_ts, fabs(4 / sigma - 4 / (zeta * wn)) / (4 / (zeta * wn)));
        err_y = worse(err_y, sample_error(zeta, wn, dt, steps, &finite));
        compared += rp == 0 && rc == 0 && n >= 3 && finite == steps + 1;
    }
    printf("  %d of 3 cases compared\n", compared);
    CHECK_LE(err_gain, 1e-12);
    CHECK_LE(err_mp, 1e-2);
    CHECK_LE(err_tp, 1e-2);
    CHECK_LE(err_ts, 1e-2);
    CHECK_LE(err_y, 1e-6);
    CHECK(compared == 3);
}

/* S03: a constant disturbance leaves d / kp under PD and nothing under PID. */
static void test_pid_disturbance(void)
{
    const double zeta = 0.5, wn = 2, dt = 1e-3 / wn, d = 4;
    const double kp = M * wn * wn, kd = 2 * zeta * wn * M - B;
    Pid pid = {NAN, NAN, NAN};
    pid_place_poles(M, B, zeta, wn, &pid);
    int k_dist = (int)lround(10 / dt);
    int steps = (int)lround(40 / dt);
    fill_nan(steps + 1);
    pid_simulate(&pid, M, B, 1.0, d, k_dist, dt, steps, y);
    CHECK_REL(y[steps] - 1, d / kp, 1e-2);

    pid.ki = 0.4 * (B + kd) * kp / M;
    steps = (int)lround(80 / dt);
    fill_nan(steps + 1);
    pid_simulate(&pid, M, B, 1.0, d, k_dist, dt, steps, y);
    CHECK_LE(fabs(y[steps] - 1) / (d / kp), 1e-6);
}

int main(void)
{
    RUN(test_overshoot_and_peak_time);
    RUN(test_settling_envelope);
    RUN(test_pid_pole_placement);
    RUN(test_pid_disturbance);
    RUN(test_worse_keeps_nan);
    CHECK_DONE();
}
