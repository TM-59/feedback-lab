/* Real polynomials and eigenvalues of real matrices. */
#include "poly.h"

#include <float.h>
#include <math.h>
#include <stdlib.h>

double complex poly_eval(const double *a, int degree, double complex s)
{
    double complex v = a[0];
    for (int k = 1; k <= degree; k++) {
        v = v * s + a[k];
    }
    return v;
}

/* Scale rows and columns by powers of two until their norms agree (the eigenvalues stay). */
static void balance(double *a, int n)
{
    for (int changed = 1; changed;) {
        changed = 0;
        for (int i = 0; i < n; i++) {
            double c = 0, r = 0, f = 1;
            for (int j = 0; j < n; j++) {
                if (j != i) {
                    c += fabs(a[j * n + i]);
                    r += fabs(a[i * n + j]);
                }
            }
            if (c == 0 || r == 0) {
                continue;
            }
            double s = c + r;
            while (c < r / 2) {
                f *= 2;
                c *= 4;
            }
            while (c >= r * 2) {
                f /= 2;
                c /= 4;
            }
            if ((c + r) / f < 0.95 * s) {
                changed = 1;
                for (int j = 0; j < n; j++) {
                    a[i * n + j] /= f;
                }
                for (int j = 0; j < n; j++) {
                    a[j * n + i] *= f;
                }
            }
        }
    }
}

/* Similarity transformation to upper Hessenberg form by stabilised elimination. */
static void hessenberg(double *a, int n)
{
    for (int m = 1; m < n - 1; m++) {
        int p = m;
        for (int i = m + 1; i < n; i++) {
            p = fabs(a[i * n + m - 1]) > fabs(a[p * n + m - 1]) ? i : p;
        }
        double pivot = a[p * n + m - 1];
        if (pivot == 0) {
            continue;
        }
        if (p != m) {
            for (int j = 0; j < n; j++) {
                double t = a[p * n + j];
                a[p * n + j] = a[m * n + j];
                a[m * n + j] = t;
            }
            for (int i = 0; i < n; i++) {
                double t = a[i * n + p];
                a[i * n + p] = a[i * n + m];
                a[i * n + m] = t;
            }
        }
        for (int i = m + 1; i < n; i++) {
            double f = a[i * n + m - 1] / pivot;
            if (f == 0) {
                continue;
            }
            for (int j = 0; j < n; j++) {
                a[i * n + j] -= f * a[m * n + j];
            }
            for (int j = 0; j < n; j++) {
                a[j * n + m] += f * a[j * n + i];
            }
            a[i * n + m - 1] = 0;
        }
    }
}

/* One QR step with the shift mu on the rows and columns lo..hi of the Hessenberg matrix h. */
static void qr_step(double complex *h, int n, int lo, int hi, double complex mu, double complex *g)
{
    for (int i = lo; i <= hi; i++) {
        h[i * n + i] -= mu;
    }
    for (int k = lo; k < hi; k++) { /* h = q r by Givens rotations, kept in g */
        double complex a = h[k * n + k], b = h[(k + 1) * n + k];
        double r = hypot(cabs(a), cabs(b));
        double complex c = r > 0 ? a / r : 1, s = r > 0 ? b / r : 0;
        g[2 * k] = c;
        g[2 * k + 1] = s;
        for (int j = k; j <= hi; j++) {
            double complex u = h[k * n + j], v = h[(k + 1) * n + j];
            h[k * n + j] = conj(c) * u + conj(s) * v;
            h[(k + 1) * n + j] = -s * u + c * v;
        }
    }
    for (int k = lo; k < hi; k++) { /* h = r q */
        double complex c = g[2 * k], s = g[2 * k + 1];
        for (int i = lo; i <= (k + 1 < hi ? k + 1 : hi); i++) {
            double complex u = h[i * n + k], v = h[i * n + k + 1];
            h[i * n + k] = u * c + v * s;
            h[i * n + k + 1] = -u * conj(s) + v * conj(c);
        }
    }
    for (int i = lo; i <= hi; i++) {
        h[i * n + i] += mu;
    }
}

int eigenvalues(const double *a, int n, double complex *w)
{
    if (n < 1) {
        return -1;
    }
    size_t size = (size_t)n * (size_t)n;
    double *b = malloc(size * sizeof *b);
    double complex *h = malloc(size * sizeof *h), *g = malloc(2 * (size_t)n * sizeof *g);
    int rc = b && h && g ? 0 : -1;
    for (size_t i = 0; i < size && rc == 0; i++) {
        b[i] = a[i];
        rc = isfinite(a[i]) ? 0 : -1;
    }
    if (rc == 0) {
        balance(b, n);
        hessenberg(b, n);
        for (size_t i = 0; i < size; i++) {
            h[i] = b[i];
        }
    }
    int hi = n - 1, steps = 0;
    while (rc == 0 && hi >= 0) {
        int lo = hi;
        while (lo > 0) {
            double near = cabs(h[(lo - 1) * n + lo - 1]) + cabs(h[lo * n + lo]);
            if (cabs(h[lo * n + lo - 1]) <= DBL_EPSILON * near) {
                h[lo * n + lo - 1] = 0;
                break;
            }
            lo--;
        }
        if (lo == hi) {
            w[hi] = h[hi * n + hi];
            hi--;
            steps = 0;
            continue;
        }
        if (++steps > 100) {
            rc = -1;
            break;
        }
        /* Wilkinson's shift: the eigenvalue of the last 2 x 2 block nearer to its last entry. */
        double complex p = h[(hi - 1) * n + hi - 1], q = h[(hi - 1) * n + hi];
        double complex r = h[hi * n + hi - 1], t = h[hi * n + hi];
        double complex d = (p - t) / 2, root = csqrt(d * d + q * r);
        double complex far = cabs(d + root) > cabs(d - root) ? d + root : d - root;
        double complex mu = cabs(far) > 0 ? t - q * r / far : t;
        if (steps % 10 == 0) { /* break a cycle */
            mu = t + cabs(r);
        }
        qr_step(h, n, lo, hi, mu, g);
    }
    free(b);
    free(h);
    free(g);
    return rc;
}

int poly_roots(const double *a, int degree, double complex *roots)
{
    if (degree < 1 || !(fabs(a[0]) > 0)) {
        return -1;
    }
    int n = degree;
    while (n > 0 && a[n] == 0) {
        roots[--n] = 0;
    }
    if (n == 0) {
        return 0;
    }
    double *c = calloc((size_t)n * (size_t)n, sizeof *c);
    if (!c) {
        return -1;
    }
    for (int j = 0; j < n; j++) {
        c[j] = -a[j + 1] / a[0];
        if (j + 1 < n) {
            c[(j + 1) * n + j] = 1;
        }
    }
    int rc = eigenvalues(c, n, roots);
    free(c);
    for (int i = 0; i < n && rc == 0; i++) {
        for (int k = 0; k < 3; k++) { /* Newton steps, kept while they reduce the residual */
            double complex s = roots[i], v = a[0], d = 0;
            for (int j = 1; j <= n; j++) {
                d = d * s + v;
                v = v * s + a[j];
            }
            double complex next = cabs(d) > 0 ? s - v / d : s;
            if (!(cabs(poly_eval(a, n, next)) < cabs(v))) {
                break;
            }
            roots[i] = next;
        }
    }
    return rc;
}
