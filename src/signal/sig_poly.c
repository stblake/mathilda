/* sig_poly.c — machine polynomials for filter design (see sig_poly.h).
 *
 * Root finding is the companion-matrix eigenvalue method (LAPACK's balanced
 * dgeev/zgeev, as numpy.roots and MATLAB's roots), followed by Newton polishing
 * on the original coefficients. Without LAPACK an Aberth–Ehrlich iteration
 * takes its place. Either way the roots of a REAL polynomial are made exactly
 * conjugate-closed, because every downstream consumer (zpk -> tf, zpk -> sos)
 * relies on pairing a complex root with its conjugate.
 */
#include "sig_poly.h"

#include <float.h>
#include <math.h>
#include <stdlib.h>
#include <string.h>

#include "linalg/lapack.h"

#ifndef M_PI
#define M_PI 3.14159265358979323846
#endif

/* ---- complex helpers (no <complex.h>, per the C99 portability rules) ---- */
static inline void cmul(double ar, double ai, double br, double bi, double* r, double* i) {
    *r = ar * br - ai * bi; *i = ar * bi + ai * br;
}
static inline void cdiv(double ar, double ai, double br, double bi, double* r, double* i) {
    /* Smith's algorithm: no overflow for large |b|. */
    if (fabs(br) >= fabs(bi)) {
        double t = bi / br, d = br + bi * t;
        *r = (ar + ai * t) / d; *i = (ai - ar * t) / d;
    } else {
        double t = br / bi, d = br * t + bi;
        *r = (ar * t + ai) / d; *i = (ai * t - ar) / d;
    }
}

void sig_poly_eval(const double* c, int64_t deg, double zr, double zi, double* re, double* im) {
    double pr = c[0], pi = 0.0;
    for (int64_t k = 1; k <= deg; k++) {
        double tr, ti;
        cmul(pr, pi, zr, zi, &tr, &ti);
        pr = tr + c[k]; pi = ti;
    }
    *re = pr; *im = pi;
}

void sig_poly_eval_c(const double* c, int64_t deg, double zr, double zi, double* re, double* im) {
    double pr = c[0], pi = c[1];
    for (int64_t k = 1; k <= deg; k++) {
        double tr, ti;
        cmul(pr, pi, zr, zi, &tr, &ti);
        pr = tr + c[2*k]; pi = ti + c[2*k+1];
    }
    *re = pr; *im = pi;
}

/* p(z) and p'(z) of a complex polynomial in one Horner pass. */
static void eval_d_c(const double* c, int64_t deg, double zr, double zi,
                     double* pr, double* pi, double* dr, double* di) {
    double ar = c[0], ai = c[1], br = 0.0, bi = 0.0;
    for (int64_t k = 1; k <= deg; k++) {
        double tr, ti;
        cmul(br, bi, zr, zi, &tr, &ti);
        br = tr + ar; bi = ti + ai;
        cmul(ar, ai, zr, zi, &tr, &ti);
        ar = tr + c[2*k]; ai = ti + c[2*k+1];
    }
    *pr = ar; *pi = ai; *dr = br; *di = bi;
}

/* Two Newton steps per root on the original polynomial, each accepted only
 * when it reduces |p|: eigenvalues of the companion matrix are backward
 * stable, so polishing gains accuracy for well-separated roots and is
 * harmless (rejected) for clustered ones. */
static void polish(const double* c, int64_t deg, double* roots, int64_t n) {
    for (int64_t j = 0; j < n; j++) {
        double zr = roots[2*j], zi = roots[2*j+1];
        double pr, pi, dr, di;
        eval_d_c(c, deg, zr, zi, &pr, &pi, &dr, &di);
        double best = hypot(pr, pi);
        for (int it = 0; it < 2 && best > 0.0; it++) {
            if (dr == 0.0 && di == 0.0) break;
            double sr, si;
            cdiv(pr, pi, dr, di, &sr, &si);
            double nr = zr - sr, ni = zi - si;
            double qr, qi, er, ei;
            eval_d_c(c, deg, nr, ni, &qr, &qi, &er, &ei);
            double m = hypot(qr, qi);
            if (!(m < best)) break;
            zr = nr; zi = ni; best = m; pr = qr; pi = qi; dr = er; di = ei;
        }
        roots[2*j] = zr; roots[2*j+1] = zi;
    }
}

/* Aberth–Ehrlich simultaneous iteration (the no-LAPACK fallback). */
static bool aberth(const double* c, int64_t deg, double* z) {
    /* Initial points on a circle of the Cauchy-bound radius, rotated off the
     * real axis so a real polynomial's iteration is not stuck on symmetry. */
    double lead = hypot(c[0], c[1]), rad = 0.0;
    for (int64_t k = 1; k <= deg; k++) {
        double r = pow(hypot(c[2*k], c[2*k+1]) / lead, 1.0 / (double)k);
        if (r > rad) rad = r;
    }
    if (rad == 0.0) rad = 1.0;
    for (int64_t j = 0; j < deg; j++) {
        double ang = 2.0 * M_PI * (double)j / (double)deg + 0.4;
        z[2*j] = rad * cos(ang); z[2*j+1] = rad * sin(ang);
    }
    for (int it = 0; it < 500; it++) {
        double maxstep = 0.0;
        for (int64_t j = 0; j < deg; j++) {
            double pr, pi, dr, di;
            eval_d_c(c, deg, z[2*j], z[2*j+1], &pr, &pi, &dr, &di);
            if (pr == 0.0 && pi == 0.0) continue;
            double nr, ni;                         /* p/p' */
            cdiv(pr, pi, dr, di, &nr, &ni);
            double sr = 0.0, si = 0.0;             /* sum 1/(z_j - z_k) */
            for (int64_t k = 0; k < deg; k++) {
                if (k == j) continue;
                double ir, ii;
                cdiv(1.0, 0.0, z[2*j] - z[2*k], z[2*j+1] - z[2*k+1], &ir, &ii);
                sr += ir; si += ii;
            }
            double tr, ti, wr, wi;
            cmul(nr, ni, sr, si, &tr, &ti);
            cdiv(nr, ni, 1.0 - tr, -ti, &wr, &wi);
            z[2*j] -= wr; z[2*j+1] -= wi;
            double s = hypot(wr, wi) / (1.0 + hypot(z[2*j], z[2*j+1]));
            if (s > maxstep) maxstep = s;
        }
        if (maxstep < 4.0 * DBL_EPSILON) return true;
    }
    return true;   /* best effort: polishing and the caller's checks follow */
}

/* Roots of the complex polynomial c[0..deg] with c[0] != 0 and c[deg] != 0. */
static bool core_roots(const double* c, int64_t deg, bool real_coef, double* roots) {
    if (deg == 1) {
        cdiv(-c[2], -c[3], c[0], c[1], &roots[0], &roots[1]);
        return true;
    }
    if (deg == 2 && real_coef) {
        /* Real quadratic, cancellation-free. */
        double a = c[0], b = c[2], cc = c[4];
        double disc = b * b - 4.0 * a * cc;
        if (disc >= 0.0) {
            double q = -0.5 * (b + copysign(sqrt(disc), b));
            roots[0] = q / a; roots[1] = 0.0;
            roots[2] = (q != 0.0) ? cc / q : 0.0; roots[3] = 0.0;
        } else {
            double re = -b / (2.0 * a), im = sqrt(-disc) / (2.0 * fabs(a));
            roots[0] = re; roots[1] = im; roots[2] = re; roots[3] = -im;
        }
        return true;
    }
    int n = (int)deg;
    int rc = -1;
    if (real_coef) {
        double* A = calloc((size_t)n * (size_t)n, sizeof(double));
        double* wr = malloc((size_t)n * sizeof(double));
        double* wi = malloc((size_t)n * sizeof(double));
        if (A && wr && wi) {
            /* Companion matrix, column-major: first row -c[1..n]/c[0], ones on
             * the subdiagonal. */
            for (int j = 0; j < n; j++) A[0 + (size_t)j * n] = -c[2*(j+1)] / c[0];
            for (int i = 1; i < n; i++) A[i + (size_t)(i-1) * n] = 1.0;
            rc = mat_lapack_dgeev_values(n, A, n, wr, wi);
            if (rc == 0)
                for (int j = 0; j < n; j++) { roots[2*j] = wr[j]; roots[2*j+1] = wi[j]; }
        }
        free(A); free(wr); free(wi);
    } else {
        double* A = calloc((size_t)n * (size_t)n * 2, sizeof(double));
        double* w = malloc((size_t)n * 2 * sizeof(double));
        if (A && w) {
            for (int j = 0; j < n; j++) {
                double qr, qi;
                cdiv(-c[2*(j+1)], -c[2*(j+1)+1], c[0], c[1], &qr, &qi);
                A[2*((size_t)j * n)] = qr; A[2*((size_t)j * n) + 1] = qi;
            }
            for (int i = 1; i < n; i++) A[2*(i + (size_t)(i-1) * n)] = 1.0;
            rc = mat_lapack_zgeev_values(n, A, n, w);
            if (rc == 0) memcpy(roots, w, (size_t)n * 2 * sizeof(double));
        }
        free(A); free(w);
    }
    if (rc != 0 && !aberth(c, deg, roots)) return false;
    polish(c, deg, roots, deg);
    for (int64_t j = 0; j < deg; j++)
        if (!isfinite(roots[2*j]) || !isfinite(roots[2*j+1])) return false;
    return true;
}

/* Make the roots of a real polynomial exactly conjugate-closed: near-real
 * roots become real, and each complex root is matched with the nearest
 * unmatched conjugate candidate and the pair symmetrised (z, conj z), placed
 * adjacently with the positive imaginary part first. */
static void conjugate_close(double* r, int64_t n) {
    double* out = malloc((size_t)(n ? n : 1) * 2 * sizeof(double));
    char* used = calloc((size_t)(n ? n : 1), 1);
    if (!out || !used) { free(out); free(used); return; }
    int64_t m = 0;
    for (int64_t j = 0; j < n; j++) {
        double mag = hypot(r[2*j], r[2*j+1]);
        if (fabs(r[2*j+1]) <= 64.0 * DBL_EPSILON * (mag > 1.0 ? mag : 1.0)) r[2*j+1] = 0.0;
    }
    for (int64_t j = 0; j < n; j++) {
        if (used[j]) continue;
        used[j] = 1;
        if (r[2*j+1] == 0.0) { out[2*m] = r[2*j]; out[2*m+1] = 0.0; m++; continue; }
        int64_t best = -1; double bd = INFINITY;
        for (int64_t k = 0; k < n; k++) {
            if (used[k] || r[2*k+1] == 0.0) continue;
            double d = hypot(r[2*k] - r[2*j], r[2*k+1] + r[2*j+1]);
            if (d < bd) { bd = d; best = k; }
        }
        if (best < 0) { out[2*m] = r[2*j]; out[2*m+1] = r[2*j+1]; m++; continue; }
        used[best] = 1;
        double re = 0.5 * (r[2*j] + r[2*best]);
        double im = 0.5 * (fabs(r[2*j+1]) + fabs(r[2*best+1]));
        out[2*m] = re; out[2*m+1] = im; m++;
        out[2*m] = re; out[2*m+1] = -im; m++;
    }
    memcpy(r, out, (size_t)n * 2 * sizeof(double));
    free(out); free(used);
}

static int64_t roots_impl(const double* cin, int64_t deg, bool real_coef, double* roots) {
    /* Work on an interleaved copy. */
    int64_t lead = 0;
    while (lead <= deg && cin[real_coef ? lead : 2*lead] == 0.0
           && (real_coef || cin[2*lead+1] == 0.0)) lead++;
    if (lead > deg) return -1;                  /* the zero polynomial */
    int64_t d = deg - lead;
    int64_t trail = 0;
    while (trail < d) {
        int64_t k = deg - trail;
        bool z = real_coef ? cin[k] == 0.0 : (cin[2*k] == 0.0 && cin[2*k+1] == 0.0);
        if (!z) break;
        trail++;
    }
    int64_t core = d - trail;
    if (core < 0) return -1;
    double* c = malloc((size_t)(core + 1) * 2 * sizeof(double));
    if (!c) return -1;
    for (int64_t k = 0; k <= core; k++) {
        int64_t s = lead + k;
        c[2*k] = real_coef ? cin[s] : cin[2*s];
        c[2*k+1] = real_coef ? 0.0 : cin[2*s+1];
    }
    bool ok = (core == 0) || core_roots(c, core, real_coef, roots);
    free(c);
    if (!ok) return -1;
    if (real_coef) conjugate_close(roots, core);
    for (int64_t k = 0; k < trail; k++) { roots[2*(core+k)] = 0.0; roots[2*(core+k)+1] = 0.0; }
    return d;
}

int64_t sig_poly_roots(const double* c, int64_t deg, double* roots) {
    return roots_impl(c, deg, true, roots);
}

int64_t sig_poly_roots_c(const double* c, int64_t deg, double* roots) {
    return roots_impl(c, deg, false, roots);
}

void sig_poly_from_roots_c(const double* roots, int64_t n, double* coef) {
    coef[0] = 1.0; coef[1] = 0.0;
    for (int64_t k = 1; k <= n; k++) { coef[2*k] = 0.0; coef[2*k+1] = 0.0; }
    for (int64_t j = 0; j < n; j++) {
        double rr = roots[2*j], ri = roots[2*j+1];
        /* multiply by (z - r): new[k] = old[k] - r * old[k-1] */
        for (int64_t k = j + 1; k >= 1; k--) {
            double tr, ti;
            cmul(rr, ri, coef[2*(k-1)], coef[2*(k-1)+1], &tr, &ti);
            coef[2*k] -= tr; coef[2*k+1] -= ti;
        }
    }
}

bool sig_poly_from_roots(const double* roots, int64_t n, double* coef) {
    /* Conjugate-closure check (scipy's `poly` rule, to a relative tolerance). */
    char* used = calloc((size_t)(n ? n : 1), 1);
    if (!used) return false;
    bool closed = true;
    for (int64_t j = 0; j < n && closed; j++) {
        if (used[j]) continue;
        double re = roots[2*j], im = roots[2*j+1];
        double scale = hypot(re, im); if (scale < 1.0) scale = 1.0;
        double tol = 1e3 * DBL_EPSILON * scale;
        used[j] = 1;
        if (fabs(im) <= tol) continue;
        int64_t found = -1;
        for (int64_t k = 0; k < n; k++)
            if (!used[k] && fabs(roots[2*k] - re) <= tol && fabs(roots[2*k+1] + im) <= tol) { found = k; break; }
        if (found < 0) closed = false; else used[found] = 1;
    }
    free(used);
    if (!closed) return false;
    double* cc = malloc((size_t)(n + 1) * 2 * sizeof(double));
    if (!cc) return false;
    sig_poly_from_roots_c(roots, n, cc);
    for (int64_t k = 0; k <= n; k++) coef[k] = cc[2*k];
    free(cc);
    return true;
}

void sig_poly_mul(const double* a, int64_t na, const double* b, int64_t nb, double* out) {
    if (na <= 0 || nb <= 0) return;
    for (int64_t k = 0; k < na + nb - 1; k++) out[k] = 0.0;
    for (int64_t i = 0; i < na; i++)
        for (int64_t j = 0; j < nb; j++) out[i + j] += a[i] * b[j];
}

void sig_poly_mul_c(const double* a, int64_t na, const double* b, int64_t nb, double* out) {
    if (na <= 0 || nb <= 0) return;
    for (int64_t k = 0; k < 2 * (na + nb - 1); k++) out[k] = 0.0;
    for (int64_t i = 0; i < na; i++)
        for (int64_t j = 0; j < nb; j++) {
            double tr, ti;
            cmul(a[2*i], a[2*i+1], b[2*j], b[2*j+1], &tr, &ti);
            out[2*(i+j)] += tr; out[2*(i+j)+1] += ti;
        }
}
