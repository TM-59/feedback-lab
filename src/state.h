/* State-space models dx/dt = A x + b u with one input: controllability and pole placement.
 * Matrices are n x n in row-major order. */
#ifndef STATE_H
#define STATE_H

enum { STATE_MAX = 8 }; /* largest number of states */

/* The controllability matrix [b, A b, ..., A^(n-1) b] into c. Returns 0, or -1 on bad input. */
int controllability_matrix(const double *a, const double *b, int n, double *c);

/* How far the model is from being uncontrollable: 1 / (|C| |C^-1|) in the row-sum norm for the
 * controllability matrix C with its columns scaled to a largest entry of 1. It is between 0 and 1,
 * and 0 when C is singular to rounding. Returns -1 on bad input. */
double controllability(const double *a, const double *b, int n);

/* The gains k[0..n-1] of u = -k x that give A - b k the characteristic polynomial s^n + p[1] s^(n-1)
 * + ... + p[n] (p[0] must be 1), by Ackermann's formula. Returns 0, or -1 on bad input or when
 * controllability is below 1e-12. */
int place_poles(const double *a, const double *b, int n, const double *p, double *k);

/* A - b k into closed. */
void closed_loop_matrix(const double *a, const double *b, int n, const double *k, double *closed);

#endif
