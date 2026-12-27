/* Controllability and pole placement (S11 and S12 of docs/theory/06-state-feedback.md). */
#include "state.h"

/* None of these is implemented yet. */
int controllability_matrix(const double *a, const double *b, int n, double *c)
{
    (void)a, (void)b, (void)n, (void)c;
    return -1;
}

double controllability(const double *a, const double *b, int n)
{
    (void)a, (void)b, (void)n;
    return -1;
}

int place_poles(const double *a, const double *b, int n, const double *p, double *k)
{
    (void)a, (void)b, (void)n, (void)p, (void)k;
    return -1;
}

void closed_loop_matrix(const double *a, const double *b, int n, const double *k, double *closed)
{
    (void)a, (void)b, (void)n, (void)k, (void)closed;
}
