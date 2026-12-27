/* The Routh-Hurwitz stability criterion. */
#ifndef ROUTH_H
#define ROUTH_H

/* The number of roots with a positive real part of a[0] s^n + a[1] s^(n-1) + ... + a[n], from the
 * sign changes in the first column of Routh's array, without computing a root. Unless zero_rows is
 * NULL, it gets the number of rows that vanished; when there is one, the polynomial has roots
 * placed symmetrically about the origin, such as a pair on the imaginary axis. Returns -1 when
 * degree < 1, a[0] = 0 or a coefficient is not finite. */
int routh_rhp_roots(const double *a, int degree, int *zero_rows);

#endif
