/* Rational transfer functions of single loops. */
#include "tf.h"
#include "poly.h"

#include <math.h>

int tf_valid(const TransferFunction *g)
{
    if (g->nd < 1 || g->nd > TF_MAX || g->nn < 0 || g->nn > g->nd || g->num[0] == 0 ||
        g->den[0] == 0) {
        return 0;
    }
    for (int k = 0; k <= g->nd; k++) {
        if (!isfinite(g->den[k]) || (k <= g->nn && !isfinite(g->num[k]))) {
            return 0;
        }
    }
    return 1;
}

double complex tf_at(const TransferFunction *g, double complex s)
{
    return poly_eval(g->num, g->nn, s) / poly_eval(g->den, g->nd, s);
}

int tf_closed_loop(const TransferFunction *g, double k, double *poly)
{
    if (!tf_valid(g) || !isfinite(k)) {
        return -1;
    }
    for (int i = 0; i <= g->nd; i++) {
        int j = i - (g->nd - g->nn);
        poly[i] = g->den[i] + (j >= 0 ? k * g->num[j] : 0);
    }
    return poly[0] != 0 ? g->nd : -1;
}
