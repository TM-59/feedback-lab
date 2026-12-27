/* The root locus (S05 and S06 of docs/theory/03-root-locus.md). */
#include "locus.h"
#include "poly.h"

#include <math.h>
#include <string.h>

static const double PI = 3.14159265358979323846;

/* Reorder the poles next[0..n-1] so that next[b] continues the branch last[b]: the closest pair
 * first, then the closest among the rest. */
static void join(const double complex *last, double complex *next, int n)
{
    double complex pole[TF_MAX];
    int used[TF_MAX] = {0}, placed[TF_MAX] = {0};
    memcpy(pole, next, (size_t)n * sizeof *pole);
    for (int round = 0; round < n; round++) {
        int from = -1, to = -1;
        double best = INFINITY;
        for (int b = 0; b < n; b++) {
            for (int j = 0; j < n && !placed[b]; j++) {
                double d = cabs(pole[j] - last[b]);
                if (!used[j] && d < best) {
                    best = d;
                    from = j;
                    to = b;
                }
            }
        }
        if (from < 0) {
            return;
        }
        next[to] = pole[from];
        used[from] = placed[to] = 1;
    }
}

int root_locus(const TransferFunction *g, const double *gains, int count, double complex *poles)
{
    double complex open[TF_MAX];
    if (!tf_valid(g) || count < 1 || poly_roots(g->den, g->nd, open) != 0) {
        return -1;
    }
    const double complex *last = open;
    for (int i = 0; i < count; i++) {
        double p[TF_MAX + 1];
        double complex *now = poles + i * g->nd;
        if (!(gains[i] >= 0) || tf_closed_loop(g, gains[i], p) < 0 ||
            poly_roots(p, g->nd, now) != 0) {
            return -1;
        }
        join(last, now, g->nd);
        last = now;
    }
    return g->nd;
}

int locus_asymptotes(const TransferFunction *g, double *centroid, double *angle)
{
    if (!tf_valid(g) || g->num[0] / g->den[0] < 0) {
        return -1;
    }
    int n = g->nd - g->nn;
    if (n == 0) {
        return 0;
    }
    /* The sum of the roots of a polynomial is minus its second coefficient over its first. */
    double zeros = g->nn > 0 ? -g->num[1] / g->num[0] : 0;
    *centroid = (-g->den[1] / g->den[0] - zeros) / n;
    for (int k = 0; k < n; k++) { /* the odd multiples of pi / n in (-pi, pi] */
        angle[k] = (2 * k + 1 - n + n % 2) * PI / n;
    }
    return n;
}

int locus_breakaway(const TransferFunction *g, double *s, double *k)
{
    if (!tf_valid(g)) {
        return -1;
    }
    double q[2 * TF_MAX] = {0};
    double complex root[2 * TF_MAX];
    int degree = g->nd + g->nn - 1, first = 0, found = 0;
    for (int i = 0; i <= g->nd; i++) { /* q = den' num - den num' */
        for (int j = 0; j <= g->nn; j++) {
            if (i + j <= degree) {
                q[i + j] += ((g->nd - i) - (g->nn - j)) * g->den[i] * g->num[j];
            }
        }
    }
    while (first < degree && q[first] == 0) { /* the leading terms cancel when nn = nd */
        first++;
    }
    if (first == degree) {
        return 0;
    }
    if (poly_roots(q + first, degree - first, root) != 0) {
        return -1;
    }
    for (int i = 0; i < degree - first; i++) {
        double x = creal(root[i]), gain = -creal(1 / tf_at(g, x));
        if (fabs(cimag(root[i])) > 1e-7 * (1 + fabs(x)) || !(gain > 0) || !isfinite(gain)) {
            continue;
        }
        int at = found++;
        for (; at > 0 && s[at - 1] > x; at--) {
            s[at] = s[at - 1];
            k[at] = k[at - 1];
        }
        s[at] = x;
        k[at] = gain;
    }
    return found;
}
