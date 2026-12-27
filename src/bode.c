/* Frequency response and stability margins (S07 and S08 of docs/theory/04-bode-margins.md). */
#include "bode.h"

/* None of these is implemented yet. */
double complex loop_response(const TransferFunction *g, double delay, double w)
{
    (void)g, (void)delay, (void)w;
    return 0;
}

int bode(const TransferFunction *g, double delay, const double *w, int count, double *db,
         double *phase)
{
    (void)g, (void)delay, (void)w, (void)count, (void)db, (void)phase;
    return -1;
}

int loop_margins(const TransferFunction *g, double delay, double lo, double hi, Margins *m)
{
    (void)g, (void)delay, (void)lo, (void)hi, (void)m;
    return -1;
}
