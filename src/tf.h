/* Rational transfer functions of single loops. */
#ifndef TF_H
#define TF_H

#include <complex.h>

enum { TF_MAX = 12 }; /* largest degree */

/* num(s) / den(s), coefficients from the highest power down, den of degree nd >= 1 and num of
 * degree nn <= nd, both with a non-zero leading coefficient. */
typedef struct {
    int nn, nd;
    double num[TF_MAX + 1], den[TF_MAX + 1];
} TransferFunction;

/* Whether g meets the conditions above. */
int tf_valid(const TransferFunction *g);

/* The value of g at s. */
double complex tf_at(const TransferFunction *g, double complex s);

/* The characteristic polynomial den + k num of the loop k g under unity feedback, into poly[0..nd].
 * Returns its degree nd, or -1 when g is not valid or the leading coefficient cancels. */
int tf_closed_loop(const TransferFunction *g, double k, double *poly);

#endif
