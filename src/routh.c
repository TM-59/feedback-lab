/* The Routh-Hurwitz stability criterion (S04 of docs/theory/02-routh-hurwitz.md). */
#include "routh.h"

#include <math.h>
#include <stdlib.h>
#include <string.h>

static const double ZERO = 1e-13; /* against the largest entry of a row, which is scaled to 1 */

/* Scale a row by a positive factor to a largest entry of 1; returns 0 when it vanishes. */
static int scale(double *row, int width)
{
    double top = 0;
    for (int k = 0; k < width; k++) {
        top = fabs(row[k]) > top ? fabs(row[k]) : top;
    }
    if (top <= ZERO) {
        return 0;
    }
    for (int k = 0; k < width; k++) {
        row[k] /= top;
    }
    return 1;
}

/* The sign changes of the first column for the given polynomial. When a row vanishes, the array
 * stops there and rest gets the polynomial q + q' of degree *rest_degree, q being the polynomial of
 * the row above, whose roots remain to be counted (*rest_degree = 0 when nothing remains). Returns
 * -1 when the pivot of a row vanishes and the row does not. work has 3 rows of width entries. */
static int sign_changes(const double *a, int degree, double *work, int width, double *rest,
                        int *rest_degree)
{
    double *up = work, *down = work + width, *next = work + 2 * width;
    int changes = 0;
    *rest_degree = 0;
    for (int k = 0; k < width; k++) {
        up[k] = 2 * k <= degree ? a[2 * k] : 0;
        down[k] = 2 * k + 1 <= degree ? a[2 * k + 1] : 0;
    }
    scale(up, width);
    for (int power = degree - 1; power >= 0; power--) { /* down starts with s^power */
        if (!scale(down, width)) {
            *rest_degree = power + 1;
            for (int k = 0; k <= power + 1; k++) {
                rest[k] = k % 2 ? up[k / 2] * (power + 2 - k) : up[k / 2];
            }
            return changes;
        }
        if (fabs(down[0]) <= ZERO) {
            return -1;
        }
        changes += (up[0] > 0) != (down[0] > 0);
        double sign = down[0] > 0 ? 1 : -1; /* the pivot is not divided by, only its sign counts */
        for (int k = 0; k < width; k++) {
            double u = k + 1 < width ? up[k + 1] : 0, d = k + 1 < width ? down[k + 1] : 0;
            next[k] = sign * (down[0] * u - up[0] * d);
        }
        double *old = up;
        up = down;
        down = next;
        next = old;
    }
    return changes;
}

int routh_rhp_roots(const double *a, int degree, int *zero_rows)
{
    if (degree < 1 || a[0] == 0) {
        return -1;
    }
    for (int k = 0; k <= degree; k++) {
        if (!isfinite(a[k])) {
            return -1;
        }
    }
    int most = 2 * degree + 4, width = most / 2 + 1, total = 0, rows = 0, n = degree;
    double *p = calloc((size_t)most + 1, sizeof *p);
    double *rest = calloc((size_t)most + 1, sizeof *rest);
    double *work = malloc(3 * (size_t)width * sizeof *work);
    int rc = p && rest && work ? 0 : -1;
    if (rc == 0) {
        memcpy(p, a, ((size_t)degree + 1) * sizeof *p);
    }
    while (rc == 0 && n > 0) {
        int rest_degree, changes = sign_changes(p, n, work, width, rest, &rest_degree);
        if (changes >= 0) {
            total += changes;
            rows += rest_degree > 0;
            n = rest_degree;
            memcpy(p, rest, ((size_t)n + 1) * sizeof *p);
        } else if (n < most) { /* multiply by s + 1: one more stable root, the same count */
            p[++n] = 0;
            for (int k = n; k > 0; k--) {
                p[k] += p[k - 1];
            }
        } else {
            rc = -1;
        }
    }
    free(p);
    free(rest);
    free(work);
    if (zero_rows) {
        *zero_rows = rows;
    }
    return rc == 0 ? total : -1;
}
