/* Second-order step response and PID control of a mass-damper (S01-S03 of
 * docs/theory/01-second-order-step.md). */
#include "control.h"

#include <math.h>

/* A linear system x' = f(x) of at most three states, advanced by the classical fourth-order
 * Runge-Kutta method. */
typedef struct {
    double zeta, wn;      /* second-order system */
    double m, b, r, d;    /* mass-damper loop */
    double kp, ki, kd;
} Params;

typedef void (*Rhs)(const Params *p, const double *x, double *dx);

static void rk4(Rhs f, const Params *p, double *x, int dim, double dt)
{
    double k1[3], k2[3], k3[3], k4[3], t[3];
    f(p, x, k1);
    for (int i = 0; i < dim; i++) {
        t[i] = x[i] + 0.5 * dt * k1[i];
    }
    f(p, t, k2);
    for (int i = 0; i < dim; i++) {
        t[i] = x[i] + 0.5 * dt * k2[i];
    }
    f(p, t, k3);
    for (int i = 0; i < dim; i++) {
        t[i] = x[i] + dt * k3[i];
    }
    f(p, t, k4);
    for (int i = 0; i < dim; i++) {
        x[i] += dt / 6 * (k1[i] + 2 * k2[i] + 2 * k3[i] + k4[i]);
    }
}

/* y'' + 2 zeta wn y' + wn^2 y = wn^2 with x = (y, y'). */
static void second_order(const Params *p, const double *x, double *dx)
{
    dx[0] = x[1];
    dx[1] = p->wn * p->wn * (1 - x[0]) - 2 * p->zeta * p->wn * x[1];
}

int second_order_step(double zeta, double wn, double dt, int steps, double *y)
{
    if (!(zeta >= 0) || !(wn > 0) || !(dt > 0) || steps < 1) {
        return -1;
    }
    Params p = {zeta, wn, 0, 0, 0, 0, 0, 0, 0};
    double x[2] = {0, 0};
    y[0] = 0;
    for (int k = 1; k <= steps; k++) {
        rk4(second_order, &p, x, 2, dt);
        y[k] = x[0];
    }
    return 0;
}

int extrema(const double *y, int count, double dt, double final, double *t, double *e, int max)
{
    if (count < 3 || !(dt > 0) || max < 0) {
        return -1;
    }
    int found = 0;
    for (int k = 1; k + 1 < count && found < max; k++) {
        double dl = y[k] - y[k - 1], dr = y[k + 1] - y[k];
        if (!((dl > 0 && dr <= 0) || (dl < 0 && dr >= 0))) {
            continue;
        }
        /* Vertex of the parabola through (k - 1, k, k + 1). */
        double curv = y[k - 1] - 2 * y[k] + y[k + 1];
        double off = curv != 0 ? (y[k - 1] - y[k + 1]) / (2 * curv) : 0;
        double top = y[k] - 0.25 * (y[k - 1] - y[k + 1]) * off;
        t[found] = (k + off) * dt;
        e[found] = fabs(top - final);
        found++;
    }
    return found;
}

double envelope_rate(const double *t, const double *e, int count)
{
    if (count < 2) {
        return NAN;
    }
    double st = 0, sl = 0, stt = 0, stl = 0;
    for (int j = 0; j < count; j++) {
        if (!(e[j] > 0)) {
            return NAN;
        }
        double l = log(e[j]);
        st += t[j];
        sl += l;
        stt += t[j] * t[j];
        stl += t[j] * l;
    }
    double den = count * stt - st * st;
    return den > 0 ? -(count * stl - st * sl) / den : NAN;
}

double settling_time(const double *y, int count, double dt, double final, double band)
{
    if (count < 1 || !(dt > 0) || !(band > 0)) {
        return NAN;
    }
    double limit = band * fabs(final);
    int last = -1;
    for (int k = 0; k < count; k++) {
        if (!(fabs(y[k] - final) <= limit)) {
            last = k;
        }
    }
    if (last < 0) {
        return 0;
    }
    if (last == count - 1) {
        return last * dt;
    }
    /* The excess |y - final| - limit falls from positive at last to non-positive at last + 1. */
    double a = fabs(y[last] - final) - limit, b = fabs(y[last + 1] - final) - limit;
    return (last + a / (a - b)) * dt;
}

int pid_place_poles(double m, double b, double zeta, double wn, Pid *pid)
{
    if (!(m > 0) || !(zeta > 0) || !(wn > 0)) {
        return -1;
    }
    pid->kp = m * wn * wn;
    pid->kd = 2 * zeta * wn * m - b;
    pid->ki = 0;
    return 0;
}

/* m y'' + b y' = u + d, u = kp (r - y) + ki z - kd y', z' = r - y, with x = (y, y', z). */
static void loop(const Params *p, const double *x, double *dx)
{
    double u = p->kp * (p->r - x[0]) + p->ki * x[2] - p->kd * x[1];
    dx[0] = x[1];
    dx[1] = (u + p->d - p->b * x[1]) / p->m;
    dx[2] = p->r - x[0];
}

int pid_simulate(const Pid *pid, double m, double b, double r, double d, int k_dist, double dt,
                 int steps, double *y)
{
    if (!(m > 0) || !(dt > 0) || steps < 1) {
        return -1;
    }
    Params p = {0, 0, m, b, r, 0, pid->kp, pid->ki, pid->kd};
    double x[3] = {0, 0, 0};
    y[0] = 0;
    for (int k = 1; k <= steps; k++) {
        p.d = k - 1 >= k_dist ? d : 0; /* the disturbance acts from the sample k_dist on */
        rk4(loop, &p, x, 3, dt);
        y[k] = x[0];
    }
    return 0;
}
