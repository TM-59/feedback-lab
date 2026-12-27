/* Controllability and pole placement (S11 and S12 of docs/theory/06-state-feedback.md). */
#include "state.h"

#include <math.h>
#include <string.h>

enum { N = STATE_MAX };

static int usable(const double *a, const double *b, int n)
{
    if (n < 1 || n > N) {
        return 0;
    }
    for (int i = 0; i < n * n; i++) {
        if (!isfinite(a[i]) || !isfinite(b[i / n])) {
            return 0;
        }
    }
    return 1;
}

int controllability_matrix(const double *a, const double *b, int n, double *c)
{
    if (!usable(a, b, n)) {
        return -1;
    }
    for (int i = 0; i < n; i++) {
        c[i * n] = b[i];
    }
    for (int k = 1; k < n; k++) {
        for (int i = 0; i < n; i++) {
            double sum = 0;
            for (int j = 0; j < n; j++) {
                sum += a[i * n + j] * c[j * n + k - 1];
            }
            c[i * n + k] = sum;
        }
    }
    return 0;
}

/* The inverse of c by Gauss-Jordan elimination with row pivoting. Returns -1 when singular. */
static int invert(const double *c, int n, double *inverse)
{
    double m[N * N];
    memcpy(m, c, (size_t)(n * n) * sizeof *m);
    for (int i = 0; i < n * n; i++) {
        inverse[i] = i / n == i % n;
    }
    for (int k = 0; k < n; k++) {
        int pivot = k;
        for (int i = k + 1; i < n; i++) {
            pivot = fabs(m[i * n + k]) > fabs(m[pivot * n + k]) ? i : pivot;
        }
        if (m[pivot * n + k] == 0) {
            return -1;
        }
        for (int j = 0; j < n; j++) {
            double x = m[k * n + j], y = inverse[k * n + j];
            m[k * n + j] = m[pivot * n + j];
            m[pivot * n + j] = x;
            inverse[k * n + j] = inverse[pivot * n + j];
            inverse[pivot * n + j] = y;
        }
        double d = m[k * n + k];
        for (int j = 0; j < n; j++) {
            m[k * n + j] /= d;
            inverse[k * n + j] /= d;
        }
        for (int i = 0; i < n; i++) {
            double f = m[i * n + k];
            for (int j = 0; j < n && i != k; j++) {
                m[i * n + j] -= f * m[k * n + j];
                inverse[i * n + j] -= f * inverse[k * n + j];
            }
        }
    }
    return 0;
}

static double row_sum_norm(const double *m, int n)
{
    double top = 0;
    for (int i = 0; i < n; i++) {
        double sum = 0;
        for (int j = 0; j < n; j++) {
            sum += fabs(m[i * n + j]);
        }
        top = fmax(top, sum);
    }
    return top;
}

/* The reciprocal condition number of the controllability matrix with scaled columns, whose inverse
 * goes to inverse and scales to scale. */
static double analyse(const double *a, const double *b, int n, double *inverse, double *scale)
{
    double c[N * N];
    if (controllability_matrix(a, b, n, c) != 0) {
        return -1;
    }
    for (int j = 0; j < n; j++) {
        scale[j] = 0;
        for (int i = 0; i < n; i++) {
            scale[j] = fmax(scale[j], fabs(c[i * n + j]));
        }
        if (scale[j] == 0) {
            return 0;
        }
        for (int i = 0; i < n; i++) {
            c[i * n + j] /= scale[j];
        }
    }
    if (invert(c, n, inverse) != 0) {
        return 0;
    }
    return 1 / (row_sum_norm(c, n) * row_sum_norm(inverse, n));
}

double controllability(const double *a, const double *b, int n)
{
    double inverse[N * N], scale[N];
    return analyse(a, b, n, inverse, scale);
}

int place_poles(const double *a, const double *b, int n, const double *p, double *k)
{
    double inverse[N * N], scale[N], q[N];
    if (!(analyse(a, b, n, inverse, scale) >= 1e-12) || p[0] != 1) {
        return -1;
    }
    for (int i = 1; i <= n; i++) {
        if (!isfinite(p[i])) {
            return -1;
        }
    }
    for (int j = 0; j < n; j++) { /* the last row of the inverse of the unscaled matrix */
        k[j] = q[j] = inverse[(n - 1) * n + j] / scale[n - 1];
    }
    for (int i = 1; i <= n; i++) { /* Horner's rule: k <- k A + p_i q */
        double next[N];
        for (int j = 0; j < n; j++) {
            next[j] = p[i] * q[j];
            for (int m = 0; m < n; m++) {
                next[j] += k[m] * a[m * n + j];
            }
        }
        memcpy(k, next, (size_t)n * sizeof *k);
    }
    return 0;
}

void closed_loop_matrix(const double *a, const double *b, int n, const double *k, double *closed)
{
    for (int i = 0; i < n * n; i++) {
        closed[i] = a[i] - b[i / n] * k[i % n];
    }
}
