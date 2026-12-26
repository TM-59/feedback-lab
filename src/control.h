/* Second-order step response and PID control of a mass-damper, by fourth-order Runge-Kutta. */
#ifndef CONTROL_H
#define CONTROL_H

/* The unit step response of y'' + 2 zeta wn y' + wn^2 y = wn^2 from rest: y[k] = y(k dt) for
 * k = 0..steps. Returns 0, or -1 when zeta < 0, wn <= 0, dt <= 0 or steps < 1. */
int second_order_step(double zeta, double wn, double dt, int steps, double *y);

/* The local extrema of the samples y[0..count-1] (spacing dt), each refined with the parabola
 * through three samples: t[j] is its time and e[j] its distance |y - final| from the final value.
 * Stores at most max extrema and returns how many were stored, or -1 on bad input. */
int extrema(const double *y, int count, double dt, double final, double *t, double *e, int max);

/* The decay rate sigma of the least-squares line ln e = c - sigma t through count >= 2 points;
 * NaN when count < 2 or some e <= 0. */
double envelope_rate(const double *t, const double *e, int count);

/* The last time the samples are outside final +- band |final|, by linear interpolation between
 * the two samples around the crossing; 0 when every sample is inside, NaN on bad input. */
double settling_time(const double *y, int count, double dt, double final, double band);

typedef struct {
    double kp; /* proportional gain on the error, N/m */
    double ki; /* integral gain on the error, N/(m s) */
    double kd; /* derivative gain on the measured velocity, N s/m */
} Pid;

/* The gains that make m y'' + b y' = u with u = kp (r - y) - kd y' the second-order system with
 * damping ratio zeta and natural frequency wn: kp = m wn^2, kd = 2 zeta wn m - b, ki = 0.
 * Returns 0, or -1 when m <= 0, zeta <= 0 or wn <= 0. */
int pid_place_poles(double m, double b, double zeta, double wn, Pid *pid);

/* The response of m y'' + b y' = u + d under u = kp (r - y) + ki int (r - y) - kd y', from rest,
 * to the set point r from t = 0 and the disturbance d from step k_dist on: y[k] = y(k dt) for
 * k = 0..steps. Returns 0, or -1 when m <= 0, dt <= 0 or steps < 1. */
int pid_simulate(const Pid *pid, double m, double b, double r, double d, int k_dist, double dt,
                 int steps, double *y);

#endif
