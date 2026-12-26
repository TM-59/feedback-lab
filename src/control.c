/* Stubs: the model is not written yet, so every check against theory fails. */
#include "control.h"

#include <math.h>

int second_order_step(double zeta, double wn, double dt, int steps, double *y)
{
    (void)zeta;
    (void)wn;
    (void)dt;
    (void)steps;
    (void)y;
    return -1;
}

int extrema(const double *y, int count, double dt, double final, double *t, double *e, int max)
{
    (void)y;
    (void)count;
    (void)dt;
    (void)final;
    (void)t;
    (void)e;
    (void)max;
    return -1;
}

double envelope_rate(const double *t, const double *e, int count)
{
    (void)t;
    (void)e;
    (void)count;
    return NAN;
}

double settling_time(const double *y, int count, double dt, double final, double band)
{
    (void)y;
    (void)count;
    (void)dt;
    (void)final;
    (void)band;
    return NAN;
}

int pid_place_poles(double m, double b, double zeta, double wn, Pid *pid)
{
    (void)m;
    (void)b;
    (void)zeta;
    (void)wn;
    (void)pid;
    return -1;
}

int pid_simulate(const Pid *pid, double m, double b, double r, double d, int k_dist, double dt,
                 int steps, double *y)
{
    (void)pid;
    (void)m;
    (void)b;
    (void)r;
    (void)d;
    (void)k_dist;
    (void)dt;
    (void)steps;
    (void)y;
    return -1;
}
