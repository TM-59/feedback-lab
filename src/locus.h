/* The root locus: the closed-loop poles of k g(s) under unity feedback as the gain k grows. */
#ifndef LOCUS_H
#define LOCUS_H

#include "tf.h"

/* The closed-loop poles for the given gains (>= 0, ascending), poles[i * nd + b] at gains[i] on the
 * branch b. Branch b starts, at the gain 0, from the open-loop pole b in the order of poly_roots,
 * and neighbouring gains are joined pole to nearest pole. Returns nd, or -1 on bad input. */
int root_locus(const TransferFunction *g, const double *gains, int count, double complex *poles);

/* The nd - nn asymptotes for k -> infinity: their common point on the real axis in *centroid and
 * their angles in angle[0..], in radians in (-pi, pi], ascending. Returns their number, or -1 when g
 * is not valid or num[0] / den[0] < 0. */
int locus_asymptotes(const TransferFunction *g, double *centroid, double *angle);

/* The real points s at which branches meet or part, for gains k > 0: s[i] and k[i], in ascending
 * order of s. Returns how many there are (at most 2 nd - 1), or -1 on bad input. */
int locus_breakaway(const TransferFunction *g, double *s, double *k);

#endif
