/* Frequency response and stability margins (S07 and S08 of docs/theory/04-bode-margins.md). */
#include "bode.h"

#include <math.h>

static const double PI = 3.14159265358979323846;

double complex loop_response(const TransferFunction *g, double delay, double w)
{
    return tf_at(g, I * w) * cexp(-I * w * delay);
}

/* The phase of the lowest-order term c s^p of g at s = i w for w -> 0: p pi / 2, pi lower when c is
 * negative. */
static double low_frequency_phase(const TransferFunction *g)
{
    int zeros = 0, poles = 0;
    while (zeros < g->nn && g->num[g->nn - zeros] == 0) {
        zeros++;
    }
    while (poles < g->nd && g->den[g->nd - poles] == 0) {
        poles++;
    }
    double c = g->num[g->nn - zeros] / g->den[g->nd - poles];
    return (zeros - poles) * PI / 2 - (c < 0 ? PI : 0);
}

int bode(const TransferFunction *g, double delay, const double *w, int count, double *db,
         double *phase)
{
    if (!tf_valid(g) || !(delay >= 0) || !isfinite(delay) || count < 1 || !(w[0] > 0)) {
        return -1;
    }
    double near = low_frequency_phase(g) - w[0] * delay;
    for (int i = 0; i < count; i++) {
        if (i > 0 && !(w[i] > w[i - 1])) {
            return -1;
        }
        double complex l = loop_response(g, delay, w[i]);
        double angle = carg(l);
        db[i] = 20 * log10(cabs(l));
        phase[i] = angle + 2 * PI * round((near - angle) / (2 * PI));
        near = phase[i];
    }
    return 0;
}

/* What changes sign at a crossover: log |L| for the gain, the imaginary part for the phase. */
static double crossing(const TransferFunction *g, double delay, double w, int of_phase)
{
    double complex l = loop_response(g, delay, w);
    return of_phase ? cimag(l) / cabs(l) : log(cabs(l));
}

static double bisect(const TransferFunction *g, double delay, double a, double b, int of_phase)
{
    int sign = crossing(g, delay, a, of_phase) > 0;
    for (int i = 0; i < 200 && b > a; i++) {
        double mid = sqrt(a * b);
        if (mid <= a || mid >= b) {
            break;
        }
        if ((crossing(g, delay, mid, of_phase) > 0) == sign) {
            a = mid;
        } else {
            b = mid;
        }
    }
    return sqrt(a * b);
}

int loop_margins(const TransferFunction *g, double delay, double lo, double hi, Margins *m)
{
    enum { STEPS = 20000 };
    if (!tf_valid(g) || !(delay >= 0) || !isfinite(delay) || !(lo > 0) || !(hi > lo) ||
        !isfinite(hi)) {
        return -1;
    }
    *m = (Margins){INFINITY, NAN, INFINITY, NAN};
    double a = lo, size = crossing(g, delay, a, 0), side = crossing(g, delay, a, 1);
    for (int i = 1; i <= STEPS; i++) {
        double b = lo * pow(hi / lo, (double)i / STEPS);
        double next_size = crossing(g, delay, b, 0), next_side = crossing(g, delay, b, 1);
        if ((size > 0) != (next_size > 0)) {
            double w = bisect(g, delay, a, b, 0);
            double margin = carg(-loop_response(g, delay, w)); /* 180 degrees + arg L */
            if (isfinite(margin) && fabs(margin) < fabs(m->phase_margin)) {
                m->phase_margin = margin;
                m->gain_crossover = w;
            }
        }
        if ((side > 0) != (next_side > 0)) {
            double w = bisect(g, delay, a, b, 1);
            double complex l = loop_response(g, delay, w);
            double margin = 1 / cabs(l);
            /* A jump of the sign at a pole on the axis is no crossing: there L is not real. */
            if (creal(l) < 0 && fabs(cimag(l)) < 1e-6 * cabs(l) &&
                fabs(log(margin)) < fabs(log(m->gain_margin))) {
                m->gain_margin = margin;
                m->phase_crossover = w;
            }
        }
        a = b;
        size = next_size;
        side = next_side;
    }
    return 0;
}
