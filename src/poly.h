/* Real polynomials and eigenvalues of real matrices. Coefficients run from the highest power down:
 * a[0] s^n + a[1] s^(n-1) + ... + a[n]. */
#ifndef POLY_H
#define POLY_H

#include <complex.h>

/* The value of the polynomial at s. */
double complex poly_eval(const double *a, int degree, double complex s);

/* The eigenvalues of the real n x n row-major matrix a, by balancing, reduction to Hessenberg form
 * and shifted QR steps. Returns 0, or -1 when n < 1, an entry is not finite, the steps do not
 * converge or memory runs out. */
int eigenvalues(const double *a, int n, double complex *w);

/* The roots of the polynomial, as the eigenvalues of its companion matrix improved by Newton steps;
 * zero roots are exact. Returns 0, or -1 when degree < 1, a[0] = 0 or eigenvalues fails. */
int poly_roots(const double *a, int degree, double complex *roots);

#endif
