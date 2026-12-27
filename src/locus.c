/* The root locus (S05 and S06 of docs/theory/03-root-locus.md). */
#include "locus.h"

/* None of these is implemented yet. */
int root_locus(const TransferFunction *g, const double *gains, int count, double complex *poles)
{
    (void)g, (void)gains, (void)count, (void)poles;
    return -1;
}

int locus_asymptotes(const TransferFunction *g, double *centroid, double *angle)
{
    (void)g, (void)centroid, (void)angle;
    return -1;
}

int locus_breakaway(const TransferFunction *g, double *s, double *k)
{
    (void)g, (void)s, (void)k;
    return -1;
}
