/* The Nyquist stability criterion (S09 and S10 of docs/theory/05-nyquist.md). */
#include "nyquist.h"
#include "poly.h"
#include "routh.h"

#include <math.h>
#include <stddef.h>

static const double PI = 3.14159265358979323846;

/* A piece of the path around the right half-plane: center + radius e^(i angle) for angle from a to
 * b, or, without a radius, the imaginary axis from i a to i b. */
typedef struct {
    double complex center;
    double radius, a, b;
} Piece;

static double complex difference(const TransferFunction *g, double delay, const Piece *p, double t)
{
    double x = p->a + (p->b - p->a) * t;
    double complex s = p->radius > 0 ? p->center + p->radius * cexp(I * x) : I * x;
    return 1 + tf_at(g, s) * cexp(-s * delay);
}

/* The change of the angle of 1 + L along the piece between t0 and t1; NaN when it cannot be
 * followed, which happens when 1 + L vanishes on the way. */
static double turn(const TransferFunction *g, double delay, const Piece *p, double t0, double t1,
                   double complex f0, double complex f1, int depth)
{
    double t = 0.5 * (t0 + t1);
    double complex f = difference(g, delay, p, t);
    if (cabs(f / f0 - 1) < 0.5 && cabs(f1 / f - 1) < 0.5) {
        return carg(f / f0) + carg(f1 / f);
    }
    if (depth == 0) {
        return NAN;
    }
    return turn(g, delay, p, t0, t, f0, f, depth - 1) + turn(g, delay, p, t, t1, f, f1, depth - 1);
}

static double piece_turn(const TransferFunction *g, double delay, const Piece *p)
{
    enum { STEPS = 256, DEPTH = 40 };
    double sum = 0;
    double complex f0 = difference(g, delay, p, 0);
    for (int i = 1; i <= STEPS; i++) {
        double complex f1 = difference(g, delay, p, (double)i / STEPS);
        sum += turn(g, delay, p, (i - 1.0) / STEPS, (double)i / STEPS, f0, f1, DEPTH);
        f0 = f1;
    }
    return sum;
}

/* A radius beyond every open-loop pole and every closed-loop pole of the right half-plane, where
 * the delay factor is at most 1: Fujiwara's bound with the coefficients of den and num added. */
static double outer_radius(const TransferFunction *g)
{
    double lead = fabs(g->den[0]), top = 0;
    if (g->nn == g->nd) {
        lead = fmin(lead, fabs(g->den[0] + g->num[0]));
    }
    for (int k = 1; k <= g->nd; k++) {
        int j = k - (g->nd - g->nn);
        double c = fabs(g->den[k]) + (j >= 0 ? fabs(g->num[j]) : 0);
        top = fmax(top, pow(c / lead, 1.0 / k));
    }
    return 2 * top + 1e-300;
}

int nyquist_count(const TransferFunction *g, double delay, int *encirclements)
{
    double closed[TF_MAX + 1], on_axis[TF_MAX + 1];
    double complex pole[TF_MAX];
    if (tf_closed_loop(g, 1, closed) < 0 || !(delay >= 0) || !isfinite(delay) ||
        (delay > 0 && g->nn == g->nd) || poly_roots(g->den, g->nd, pole) != 0) {
        return -1;
    }
    double outer = outer_radius(g), inner = 1e-6 * outer;
    int axis = 0;
    for (int i = 0; i < g->nd; i++) { /* the poles i w with w >= 0, in ascending order */
        double w = fabs(cimag(pole[i])) < inner ? 0 : cimag(pole[i]);
        if (fabs(creal(pole[i])) > 1e-7 * outer || w < 0) {
            continue;
        }
        int at = axis++;
        for (; at > 0 && on_axis[at - 1] > w; at--) {
            on_axis[at] = on_axis[at - 1];
        }
        on_axis[at] = w;
    }
    double from = 0, angle = 0;
    for (int i = 0; i < axis; i++) {
        if (i > 0 && on_axis[i] - on_axis[i - 1] < 2 * inner) {
            continue; /* the same pole again: the detour is already made */
        }
        Piece detour = {I * on_axis[i], inner, on_axis[i] > 0 ? -PI / 2 : 0, PI / 2};
        if (on_axis[i] > 0) {
            Piece up = {0, 0, from, on_axis[i] - inner};
            angle += piece_turn(g, delay, &up);
        }
        angle += piece_turn(g, delay, &detour);
        from = on_axis[i] + inner;
    }
    Piece up = {0, 0, from, outer}, back = {0, outer, PI / 2, 0};
    angle += piece_turn(g, delay, &up) + piece_turn(g, delay, &back);
    if (!isfinite(angle)) {
        return -1;
    }
    /* The lower half of the path adds the same angle again; clockwise is negative. */
    int turns = (int)lround(-angle / PI);
    if (encirclements != NULL) {
        *encirclements = turns;
    }
    return turns + routh_rhp_roots(g->den, g->nd, NULL);
}
