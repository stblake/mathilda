/* sig_iirdesign.c — IIR filter design on machine numbers (see sig_iirdesign.h).
 *
 * Ports of scipy.signal's prototypes and transforms, in its order of
 * operations, with complex arithmetic written out on (re, im) pairs.
 */
#include "sig_iirdesign.h"
#include "sig_iir.h"
#include "sig_poly.h"

#include <math.h>
#include <stdlib.h>
#include <string.h>

#ifndef M_PI
#define M_PI 3.14159265358979323846
#endif
#ifndef M_SQRT1_2
#define M_SQRT1_2 0.707106781186547524401
#endif

#define SIG_EPS 2.220446049250313e-16

/* ---- complex helpers ----------------------------------------------------- */

typedef struct { double r, i; } Cx;

static Cx cx(double r, double i) { Cx z; z.r = r; z.i = i; return z; }
static Cx cmul(Cx a, Cx b) { return cx(a.r * b.r - a.i * b.i, a.r * b.i + a.i * b.r); }
static Cx cdivx(Cx a, Cx b) {
    /* Smith's algorithm, as numpy */
    if (fabs(b.r) >= fabs(b.i)) {
        double t = b.i / b.r, d = b.r + b.i * t;
        return cx((a.r + a.i * t) / d, (a.i - a.r * t) / d);
    } else {
        double t = b.r / b.i, d = b.r * t + b.i;
        return cx((a.r * t + a.i) / d, (a.i * t - a.r) / d);
    }
}
static Cx csqrtx(Cx z) {
    /* principal square root, as numpy */
    if (z.r == 0.0 && z.i == 0.0) return cx(0.0, z.i);
    double t = sqrt((fabs(z.r) + hypot(z.r, z.i)) / 2.0);
    if (z.r >= 0.0) return cx(t, z.i / (2.0 * t));
    return cx(fabs(z.i) / (2.0 * t), copysign(t, z.i));
}
static Cx cexpx(Cx z) { double e = exp(z.r); return cx(e * cos(z.i), e * sin(z.i)); }

static Cx getc(const double* v, int64_t k) { return cx(v[2*k], v[2*k+1]); }
static void putc_(double* v, int64_t k, Cx z) { v[2*k] = z.r; v[2*k+1] = z.i; }

void sig_zpk_free(SigZPK* f) {
    free(f->z); free(f->p);
    f->z = f->p = NULL;
    f->nz = f->np = 0;
}

static bool zpk_alloc(SigZPK* f, int64_t nz, int64_t np) {
    f->nz = nz; f->np = np; f->k = 1.0;
    f->z = calloc((size_t)(nz > 0 ? nz : 1) * 2, sizeof(double));
    f->p = calloc((size_t)(np > 0 ? np : 1) * 2, sizeof(double));
    if (!f->z || !f->p) { sig_zpk_free(f); return false; }
    return true;
}

static Cx prod_neg(const double* v, int64_t n) {
    Cx acc = cx(1.0, 0.0);
    for (int64_t k = 0; k < n; k++) acc = cmul(acc, cx(-v[2*k], -v[2*k+1]));
    return acc;
}

static double pow10m1(double x) { return expm1(x * log(10.0)); }

/* ---- prototypes ----------------------------------------------------------- */

bool sig_buttap(int n, SigZPK* f) {
    if (n < 1 || !zpk_alloc(f, 0, n)) return false;
    for (int j = 0; j < n; j++) {
        double m = (double)(-n + 1 + 2 * j);
        Cx e = cexpx(cx(0.0, M_PI * m / (2.0 * n)));
        putc_(f->p, j, cx(-e.r, -e.i));
    }
    f->k = 1.0;
    return true;
}

bool sig_cheb1ap(int n, double rp, SigZPK* f) {
    if (n < 1 || !(rp > 0.0) || !zpk_alloc(f, 0, n)) return false;
    double eps = sqrt(pow10m1(0.1 * rp));
    double mu = 1.0 / n * asinh(1.0 / eps);
    for (int j = 0; j < n; j++) {
        double theta = M_PI * (double)(-n + 1 + 2 * j) / (2.0 * n);
        /* -sinh(mu + I theta) = -(sinh mu cos theta + I cosh mu sin theta) */
        putc_(f->p, j, cx(-sinh(mu) * cos(theta), -cosh(mu) * sin(theta)));
    }
    double k = prod_neg(f->p, n).r;
    if (n % 2 == 0) k = k / sqrt(1.0 + eps * eps);
    f->k = k;
    return true;
}

bool sig_cheb2ap(int n, double rs, SigZPK* f) {
    if (n < 1 || !(rs > 0.0)) return false;
    double de = 1.0 / sqrt(pow10m1(0.1 * rs));
    double mu = asinh(1.0 / de) / n;
    int nz = (n % 2) ? n - 1 : n;
    if (!zpk_alloc(f, nz, n)) return false;
    int c = 0;
    for (int m = -n + 1; m < n; m += 2) {
        if (n % 2 && m == 0) continue;
        /* -conj(I / sin(m pi / 2n)) = I / sin(...) */
        double sm = sin((double)m * M_PI / (2.0 * n));
        putc_(f->z, c++, cx(0.0, 1.0 / sm));
    }
    for (int j = 0; j < n; j++) {
        double m = (double)(-n + 1 + 2 * j);
        Cx e = cexpx(cx(0.0, M_PI * m / (2.0 * n)));
        Cx p = cx(-e.r, -e.i);
        p = cx(sinh(mu) * p.r, cosh(mu) * p.i);
        putc_(f->p, j, cdivx(cx(1.0, 0.0), p));
    }
    f->k = cdivx(prod_neg(f->p, n), prod_neg(f->z, nz)).r;
    return true;
}

/* ---- elliptic functions --------------------------------------------------- */

static double agm(double a, double b) {
    for (int it = 0; it < 64; it++) {
        double an = 0.5 * (a + b), bn = sqrt(a * b);
        if (fabs(an - bn) <= 1e-16 * an) return an;
        a = an; b = bn;
    }
    return 0.5 * (a + b);
}

double sig_ellipk(double m) {
    if (m >= 1.0) return INFINITY;
    return M_PI / (2.0 * agm(1.0, sqrt(1.0 - m)));
}

/* K(1 - p), accurate for small p */
static double ellipkm1(double p) {
    if (p <= 0.0) return INFINITY;
    return M_PI / (2.0 * agm(1.0, sqrt(p)));
}

void sig_ellipj(double u, double m, double* sn, double* cn, double* dn) {
    if (m < 1e-9) {
        double t = sin(u), b = cos(u), ai = 0.25 * m * (u - t * b);
        *sn = t - ai * b; *cn = b + ai * t; *dn = 1.0 - 0.5 * m * t * t;
        return;
    }
    if (m >= 0.9999999999) {
        double ai = 0.25 * (1.0 - m), b = cosh(u), t = tanh(u), phi = 1.0 / b;
        double twon = b * sinh(u);
        *sn = t + ai * (twon - u) / (b * b);
        ai *= t * phi;
        *cn = phi - ai * (twon - u);
        *dn = phi + ai * (twon + u);
        return;
    }
    double a[16], c[16];
    a[0] = 1.0;
    double b = sqrt(1.0 - m);
    c[0] = sqrt(m);
    double twon = 1.0;
    int i = 0;
    while (fabs(c[i] / a[i]) > SIG_EPS && i < 15) {
        double ai = a[i];
        ++i;
        c[i] = (ai - b) / 2.0;
        double t = sqrt(ai * b);
        a[i] = (ai + b) / 2.0;
        b = t;
        twon *= 2.0;
    }
    double phi = twon * a[i] * u, bb = phi;
    do {
        double t = c[i] * sin(phi) / a[i];
        bb = phi;
        phi = (asin(t) + phi) / 2.0;
    } while (--i);
    *sn = sin(phi);
    double t = cos(phi);
    *cn = t;
    *dn = t / cos(phi - bb);
}

static double ellipdeg(int n, double m1) {
    double K1 = sig_ellipk(m1), K1p = ellipkm1(m1);
    double q1 = exp(-M_PI * K1p / K1);
    double q = pow(q1, 1.0 / n);
    double num = 0.0, den = 0.0;
    for (int k = 0; k <= 7; k++) num += pow(q, (double)(k * (k + 1)));
    for (int k = 1; k <= 8; k++) den += pow(q, (double)(k * k));
    den = 1.0 + 2.0 * den;
    double r = num / den;
    return 16.0 * q * r * r * r * r;
}

/* Im of the inverse Jacobi sn at I w (scipy _arc_jac_sc1): the Landen
 * recursion stays on the imaginary axis, where arcsin(I y) = I asinh(y). */
static double arc_jac_sc1(double w, double m) {
    double k = sqrt(m);
    if (k >= 1.0) return NAN;
    double ks[64];
    int nk = 0;
    ks[nk++] = k;
    while (ks[nk - 1] != 0.0 && nk < 63) {
        double kk = ks[nk - 1];
        double kp = sqrt((1.0 - kk) * (1.0 + kk));
        ks[nk++] = (1.0 - kp) / (1.0 + kp);
    }
    double K = M_PI / 2.0;
    for (int j = 1; j < nk; j++) K *= 1.0 + ks[j];
    double y = w;                       /* wn = I y */
    for (int j = 0; j + 1 < nk; j++) {
        double kn = ks[j], knext = ks[j + 1];
        /* complement(kn I y) = sqrt(1 + kn^2 y^2) */
        double comp = sqrt(1.0 + kn * kn * y * y);
        y = 2.0 * y / ((1.0 + knext) * (1.0 + comp));
    }
    return K * 2.0 / M_PI * asinh(y);
}

bool sig_ellipap(int n, double rp, double rs, SigZPK* f) {
    if (n < 1 || !(rp > 0.0) || !(rs > 0.0)) return false;
    if (n == 1) {
        if (!zpk_alloc(f, 0, 1)) return false;
        double p = -sqrt(1.0 / pow10m1(0.1 * rp));
        putc_(f->p, 0, cx(p, 0.0));
        f->k = -p;
        return true;
    }
    double eps_sq = pow10m1(0.1 * rp), eps = sqrt(eps_sq);
    double ck1_sq = eps_sq / pow10m1(0.1 * rs);
    if (ck1_sq == 0.0) return false;
    double val0 = sig_ellipk(ck1_sq);
    double m = ellipdeg(n, ck1_sq);
    double capk = sig_ellipk(m);
    int jj = 0;
    double s[64], c[64], d[64];
    if (n > 120) return false;
    int nj = 0;
    for (int j = 1 - n % 2; j < n; j += 2) {
        sig_ellipj((double)j * capk / n, m, &s[nj], &c[nj], &d[nj]);
        nj++;
        if (nj >= 64) return false;
    }
    jj = nj;
    /* zeros: I / (sqrt(m) s) for |s| > eps, and their conjugates */
    int nzh = 0;
    for (int j = 0; j < jj; j++) if (fabs(s[j]) > SIG_EPS) nzh++;
    double r = arc_jac_sc1(1.0 / eps, ck1_sq);
    double v0 = capk * r / (n * val0);
    double sv, cv, dv;
    sig_ellipj(v0, 1.0 - m, &sv, &cv, &dv);
    Cx pj[64];
    for (int j = 0; j < jj; j++) {
        double den = 1.0 - (d[j] * sv) * (d[j] * sv);
        pj[j] = cx(-(c[j] * d[j] * sv * cv) / den, -(s[j] * dv) / den);
    }
    int npc = jj;
    if (n % 2) {
        double nrm = 0.0;
        for (int j = 0; j < jj; j++) nrm += pj[j].r * pj[j].r + pj[j].i * pj[j].i;
        nrm = sqrt(nrm);
        npc = 0;
        for (int j = 0; j < jj; j++) if (fabs(pj[j].i) > SIG_EPS * nrm) npc++;
    }
    if (!zpk_alloc(f, 2 * nzh, jj + npc)) return false;
    int zc = 0;
    for (int j = 0; j < jj; j++)
        if (fabs(s[j]) > SIG_EPS) putc_(f->z, zc++, cx(0.0, 1.0 / (sqrt(m) * s[j])));
    for (int j = 0; j < nzh; j++) putc_(f->z, zc++, cx(0.0, -f->z[2*j+1]));
    int pc = 0;
    for (int j = 0; j < jj; j++) putc_(f->p, pc++, pj[j]);
    if (n % 2) {
        double nrm = 0.0;
        for (int j = 0; j < jj; j++) nrm += pj[j].r * pj[j].r + pj[j].i * pj[j].i;
        nrm = sqrt(nrm);
        for (int j = 0; j < jj; j++)
            if (fabs(pj[j].i) > SIG_EPS * nrm) putc_(f->p, pc++, cx(pj[j].r, -pj[j].i));
    } else {
        for (int j = 0; j < jj; j++) putc_(f->p, pc++, cx(pj[j].r, -pj[j].i));
    }
    double k = cdivx(prod_neg(f->p, f->np), prod_neg(f->z, f->nz)).r;
    if (n % 2 == 0) k = k / sqrt(1.0 + eps_sq);
    f->k = k;
    return true;
}

/* ---- Bessel ---------------------------------------------------------------- */

/* |H(I w)|^2 for H = k / prod(s - p) */
static double bessel_mag(const double* p, int n, double k, double w) {
    Cx acc = cx(1.0, 0.0);
    for (int j = 0; j < n; j++) acc = cmul(acc, cx(-p[2*j], w - p[2*j+1]));
    return fabs(k) / hypot(acc.r, acc.i);
}

bool sig_bessel_poly(int n, double* c, double* w) {
    if (n < 1 || n > 25) return false;
    /* c[k] = (2n - k)! / (2^(n-k) k! (n-k)!), by the ratio
     * c[k+1]/c[k] = 2 (n - k) / ((2n - k)(k + 1)) from c[n] = 1 */
    c[n] = 1.0;
    for (int k = n - 1; k >= 0; k--)
        c[k] = c[k + 1] * (double)(2 * n - k) * (double)(k + 1) / (2.0 * (double)(n - k));
    for (int k = 0; k <= n; k++) c[k] = nearbyint(c[k]);
    /* roots of theta_n, then the -3 dB frequency of c[0]/theta_n(s) by the
     * secant method from 1.5 (scipy _norm_factor) */
    double* desc = malloc((size_t)(n + 1) * sizeof(double));
    double* r = malloc((size_t)(2 * n) * sizeof(double));
    if (!desc || !r) { free(desc); free(r); return false; }
    for (int k = 0; k <= n; k++) desc[k] = c[n - k];
    bool ok = sig_poly_roots(desc, n, r) == n;
    if (ok) {
        double x0 = 1.5, x1 = 1.5 * (1.0 + 1e-4) + 1e-4;
        double f0 = bessel_mag(r, n, c[0], x0) - M_SQRT1_2;
        double f1 = bessel_mag(r, n, c[0], x1) - M_SQRT1_2;
        for (int it = 0; it < 100 && f1 != 0.0 && f1 != f0; it++) {
            double x2 = x1 - f1 * (x1 - x0) / (f1 - f0);
            x0 = x1; f0 = f1;
            x1 = x2; f1 = bessel_mag(r, n, c[0], x1) - M_SQRT1_2;
            if (fabs(x1 - x0) <= 1e-15 * fabs(x1)) break;
        }
        *w = x1;
        ok = isfinite(x1) && x1 > 0.0;
    }
    free(desc); free(r);
    return ok;
}

bool sig_besselap(int n, SigZPK* f) {
    double c[26], w;
    if (!sig_bessel_poly(n, c, &w)) return false;
    double desc[26];
    for (int k = 0; k <= n; k++) desc[k] = c[n - k];
    if (!zpk_alloc(f, 0, n)) return false;
    if (sig_poly_roots(desc, n, f->p) != n) { sig_zpk_free(f); return false; }
    for (int j = 0; j < 2 * n; j++) f->p[j] /= w;
    f->k = prod_neg(f->p, n).r;
    return true;
}

/* ---- frequency transformations ------------------------------------------- */

static bool grow(double** v, int64_t n) {
    double* t = realloc(*v, (size_t)(n > 0 ? n : 1) * 2 * sizeof(double));
    if (!t) return false;
    *v = t;
    return true;
}

bool sig_lp2lp(SigZPK* f, double wo) {
    int64_t degree = f->np - f->nz;
    for (int64_t j = 0; j < 2 * f->nz; j++) f->z[j] *= wo;
    for (int64_t j = 0; j < 2 * f->np; j++) f->p[j] *= wo;
    f->k *= pow(wo, (double)degree);
    return true;
}

bool sig_lp2hp(SigZPK* f, double wo) {
    int64_t degree = f->np - f->nz;
    Cx pz = prod_neg(f->z, f->nz), pp = prod_neg(f->p, f->np);
    for (int64_t j = 0; j < f->nz; j++) putc_(f->z, j, cdivx(cx(wo, 0.0), getc(f->z, j)));
    for (int64_t j = 0; j < f->np; j++) putc_(f->p, j, cdivx(cx(wo, 0.0), getc(f->p, j)));
    if (!grow(&f->z, f->nz + degree)) return false;
    for (int64_t j = 0; j < degree; j++) putc_(f->z, f->nz + j, cx(0.0, 0.0));
    f->nz += degree;
    f->k *= cdivx(pz, pp).r;
    return true;
}

/* v -> v_lp +- sqrt(v_lp^2 - wo^2) for every v (count n), doubling the list */
static bool split(double** v, int64_t n, double scale, bool invert, double wo) {
    double* out = malloc((size_t)(2 * n > 0 ? 2 * n : 1) * 2 * sizeof(double));
    if (!out) return false;
    for (int64_t j = 0; j < n; j++) {
        Cx a = getc(*v, j);
        Cx l = invert ? cdivx(cx(scale, 0.0), a) : cx(a.r * scale, a.i * scale);
        Cx sq = csqrtx(cx(l.r * l.r - l.i * l.i - wo * wo, 2.0 * l.r * l.i));
        putc_(out, j, cx(l.r + sq.r, l.i + sq.i));
        putc_(out, n + j, cx(l.r - sq.r, l.i - sq.i));
    }
    free(*v);
    *v = out;
    return true;
}

bool sig_lp2bp(SigZPK* f, double wo, double bw) {
    int64_t degree = f->np - f->nz;
    if (!split(&f->z, f->nz, bw / 2.0, false, wo) || !split(&f->p, f->np, bw / 2.0, false, wo)) return false;
    f->nz *= 2; f->np *= 2;
    if (!grow(&f->z, f->nz + degree)) return false;
    for (int64_t j = 0; j < degree; j++) putc_(f->z, f->nz + j, cx(0.0, 0.0));
    f->nz += degree;
    f->k *= pow(bw, (double)degree);
    return true;
}

bool sig_lp2bs(SigZPK* f, double wo, double bw) {
    int64_t degree = f->np - f->nz;
    Cx pz = prod_neg(f->z, f->nz), pp = prod_neg(f->p, f->np);
    if (!split(&f->z, f->nz, bw / 2.0, true, wo) || !split(&f->p, f->np, bw / 2.0, true, wo)) return false;
    f->nz *= 2; f->np *= 2;
    if (!grow(&f->z, f->nz + 2 * degree)) return false;
    for (int64_t j = 0; j < degree; j++) putc_(f->z, f->nz + j, cx(0.0, wo));
    for (int64_t j = 0; j < degree; j++) putc_(f->z, f->nz + degree + j, cx(0.0, -wo));
    f->nz += 2 * degree;
    f->k *= cdivx(pz, pp).r;
    return true;
}

bool sig_bilinear_zpk(SigZPK* f, double fs) {
    int64_t degree = f->np - f->nz;
    double fs2 = 2.0 * fs;
    Cx nz = cx(1.0, 0.0), np = cx(1.0, 0.0);
    for (int64_t j = 0; j < f->nz; j++) {
        Cx z = getc(f->z, j);
        nz = cmul(nz, cx(fs2 - z.r, -z.i));
        putc_(f->z, j, cdivx(cx(fs2 + z.r, z.i), cx(fs2 - z.r, -z.i)));
    }
    for (int64_t j = 0; j < f->np; j++) {
        Cx p = getc(f->p, j);
        np = cmul(np, cx(fs2 - p.r, -p.i));
        putc_(f->p, j, cdivx(cx(fs2 + p.r, p.i), cx(fs2 - p.r, -p.i)));
    }
    if (degree > 0) {
        if (!grow(&f->z, f->nz + degree)) return false;
        for (int64_t j = 0; j < degree; j++) putc_(f->z, f->nz + j, cx(-1.0, 0.0));
        f->nz += degree;
    }
    f->k *= cdivx(nz, np).r;
    return true;
}

/* ---- second-order sections (scipy zpk2sos, pairing 'nearest') --------------- */

typedef struct { Cx* v; int64_t n; } CxList;

static void cl_del(CxList* l, int64_t i) {
    memmove(l->v + i, l->v + i + 1, (size_t)(l->n - i - 1) * sizeof(Cx));
    l->n--;
}
static bool isreal_(Cx z) { return z.i == 0.0; }

/* scipy _cplxreal: the complex values with positive imaginary part (one of
 * each conjugate pair, averaged) sorted by real part, then the real values
 * sorted; returned as one list zc ++ zr. */
static int cmp_lex(const void* a, const void* b) {
    const Cx* x = a; const Cx* y = b;
    if (x->r != y->r) return x->r < y->r ? -1 : 1;
    double ax = fabs(x->i), ay = fabs(y->i);
    return ax < ay ? -1 : ax > ay;
}
static bool cplxreal(const double* v, int64_t n, CxList* out) {
    Cx* z = malloc((size_t)(n > 0 ? n : 1) * sizeof(Cx));
    out->v = malloc((size_t)(n > 0 ? n : 1) * sizeof(Cx));
    if (!z || !out->v) { free(z); return false; }
    for (int64_t j = 0; j < n; j++) z[j] = getc(v, j);
    qsort(z, (size_t)n, sizeof(Cx), cmp_lex);
    double tol = 100.0 * SIG_EPS;
    int64_t nr = 0, nc = 0;
    Cx* zr = malloc((size_t)(n > 0 ? n : 1) * sizeof(Cx));
    Cx* zp = malloc((size_t)(n > 0 ? n : 1) * sizeof(Cx));
    Cx* zn = malloc((size_t)(n > 0 ? n : 1) * sizeof(Cx));
    int64_t np_ = 0, nn = 0;
    for (int64_t j = 0; j < n; j++) {
        if (fabs(z[j].i) <= tol * hypot(z[j].r, z[j].i)) zr[nr++] = cx(z[j].r, 0.0);
        else if (z[j].i > 0) zp[np_++] = z[j];
        else zn[nn++] = z[j];
    }
    bool ok = np_ == nn;
    for (int64_t j = 0; ok && j < np_; j++) {
        /* runs of equal real part are ordered by |imag| (already, by the sort) */
        if (hypot(zp[j].r - zn[j].r, zp[j].i + zn[j].i) > tol * hypot(zn[j].r, zn[j].i)) ok = false;
        out->v[nc++] = cx((zp[j].r + zn[j].r) / 2.0, (zp[j].i - zn[j].i) / 2.0);
    }
    for (int64_t j = 0; j < nr; j++) out->v[nc + j] = zr[j];
    out->n = nc + nr;
    free(z); free(zr); free(zp); free(zn);
    if (!ok) { free(out->v); out->v = NULL; }
    return ok;
}

static int64_t idx_worst(const CxList* p, const int64_t* subset, int64_t ns) {
    int64_t best = -1;
    double bv = INFINITY;
    for (int64_t q = 0; q < ns; q++) {
        int64_t j = subset ? subset[q] : q;
        double v = fabs(1.0 - hypot(p->v[j].r, p->v[j].i));
        if (v < bv) { bv = v; best = j; }
    }
    return best;
}

/* index into fro of the value nearest `to` that is real / complex / any;
 * ties keep the first in list order, as a stable argsort */
static int64_t nearest(const CxList* fro, Cx to, int which) {
    int64_t best = -1;
    double bv = INFINITY;
    for (int64_t j = 0; j < fro->n; j++) {
        bool r = isreal_(fro->v[j]);
        if ((which == 1 && !r) || (which == 2 && r)) continue;
        double d = hypot(fro->v[j].r - to.r, fro->v[j].i - to.i);
        if (d < bv) { bv = d; best = j; }
    }
    return best;
}

/* one section from up to two zeros / poles (a single real value, or a value
 * and its partner); b and a are the monic polynomials, right-aligned */
static void single_sos(const Cx* z, int nzr, const Cx* p, int npr, double* row) {
    double b[3] = { 0, 0, 0 }, a[3] = { 0, 0, 0 };
    /* expand prod (x - r) */
    double cb[3] = { 1, 0, 0 }, ca[3] = { 1, 0, 0 };
    if (nzr == 1) { cb[1] = -z[0].r; }
    if (nzr == 2) { cb[1] = -(z[0].r + z[1].r);
                    cb[2] = z[0].r * z[1].r - z[0].i * z[1].i; }
    if (npr == 1) { ca[1] = -p[0].r; }
    if (npr == 2) { ca[1] = -(p[0].r + p[1].r);
                    ca[2] = p[0].r * p[1].r - p[0].i * p[1].i; }
    for (int j = 0; j <= nzr; j++) b[3 - (nzr + 1) + j] = cb[j];
    for (int j = 0; j <= npr; j++) a[3 - (npr + 1) + j] = ca[j];
    memcpy(row, b, sizeof b);
    memcpy(row + 3, a, sizeof a);
}

bool sig_zpk2sos(const SigZPK* f, double** sosp, int64_t* nsecp) {
    if (f->nz == 0 && f->np == 0) {
        double* s = calloc(6, sizeof(double));
        if (!s) return false;
        s[0] = f->k; s[3] = 1.0;
        *sosp = s; *nsecp = 1;
        return true;
    }
    int64_t np = f->np, nz = f->nz;
    int64_t L = np > nz ? np : nz;
    bool pad = L % 2 == 1;
    int64_t tot = L + (pad ? 1 : 0);
    double* pz = calloc((size_t)tot * 2, sizeof(double));
    double* zz = calloc((size_t)tot * 2, sizeof(double));
    if (!pz || !zz) { free(pz); free(zz); return false; }
    memcpy(pz, f->p, (size_t)np * 2 * sizeof(double));
    memcpy(zz, f->z, (size_t)nz * 2 * sizeof(double));
    int64_t nsec = (L + 1) / 2;
    CxList P, Z;
    bool ok = cplxreal(pz, tot, &P);
    if (ok && !cplxreal(zz, tot, &Z)) { free(P.v); ok = false; }
    free(pz); free(zz);
    if (!ok) return false;
    double* sos = calloc((size_t)nsec * 6, sizeof(double));
    int64_t* sub = malloc((size_t)(P.n > 0 ? P.n : 1) * sizeof(int64_t));
    for (int64_t si = nsec - 1; ok && si >= 0; si--) {
        int64_t i1 = idx_worst(&P, NULL, P.n);
        Cx p1 = P.v[i1];
        cl_del(&P, i1);
        int64_t nreal = 0;
        for (int64_t j = 0; j < P.n; j++) if (isreal_(P.v[j])) nreal++;
        int64_t zreal = 0;
        for (int64_t j = 0; j < Z.n; j++) if (isreal_(Z.v[j])) zreal++;
        double* row = sos + 6 * si;
        if (isreal_(p1) && nreal == 0) {
            int64_t zi = nearest(&Z, p1, 1);
            Cx z1 = Z.v[zi];
            cl_del(&Z, zi);
            Cx zz2[2] = { z1, cx(0, 0) }, pp2[2] = { p1, cx(0, 0) };
            single_sos(zz2, 2, pp2, 2, row);
        } else if (P.n + 1 == Z.n && !isreal_(p1) && nreal == 1 && zreal == 1) {
            int64_t zi = nearest(&Z, p1, 2);
            Cx z1 = Z.v[zi];
            cl_del(&Z, zi);
            Cx zz2[2] = { z1, cx(z1.r, -z1.i) }, pp2[2] = { p1, cx(p1.r, -p1.i) };
            single_sos(zz2, 2, pp2, 2, row);
        } else {
            Cx p2;
            if (isreal_(p1)) {
                int64_t ns = 0;
                for (int64_t j = 0; j < P.n; j++) if (isreal_(P.v[j])) sub[ns++] = j;
                int64_t i2 = idx_worst(&P, sub, ns);
                p2 = P.v[i2];
                cl_del(&P, i2);
            } else {
                p2 = cx(p1.r, -p1.i);
            }
            Cx pp2[2] = { p1, p2 };
            if (Z.n > 0) {
                int64_t zi = nearest(&Z, p1, 0);
                Cx z1 = Z.v[zi];
                cl_del(&Z, zi);
                if (!isreal_(z1)) {
                    Cx zz2[2] = { z1, cx(z1.r, -z1.i) };
                    single_sos(zz2, 2, pp2, 2, row);
                } else if (Z.n > 0) {
                    int64_t z2i = nearest(&Z, p1, 1);
                    if (z2i < 0) { ok = false; break; }
                    Cx z2 = Z.v[z2i];
                    cl_del(&Z, z2i);
                    Cx zz2[2] = { z1, z2 };
                    single_sos(zz2, 2, pp2, 2, row);
                } else {
                    single_sos(&z1, 1, pp2, 2, row);
                }
            } else {
                single_sos(NULL, 0, pp2, 2, row);
            }
        }
    }
    free(sub); free(P.v); free(Z.v);
    if (!ok) { free(sos); return false; }
    for (int j = 0; j < 3; j++) sos[j] *= f->k;
    *sosp = sos; *nsecp = nsec;
    return true;
}

/* sosfilt over groups of sections, sample-major within a group so the
 * groups' recurrences overlap in the pipeline, with every state and
 * coefficient in a local (the states would otherwise live in memory: they may
 * alias x). Each section sees the same input sequence and does the same
 * arithmetic in the same order as the one-sample-through-all-sections loop,
 * so the result is bit-identical; only the interleaving changes. */
#define SOS_SEC_LOAD(j) \
    const double b0_##j = r[6*(j)], b1_##j = r[6*(j)+1], b2_##j = r[6*(j)+2], \
                 a1_##j = r[6*(j)+4], a2_##j = r[6*(j)+5]; \
    double z0_##j = z[2*(j)], z1_##j = z[2*(j)+1];
#define SOS_SEC_STEP(j) do { \
    double xn_ = b0_##j * xc + z0_##j; \
    z0_##j = b1_##j * xc - a1_##j * xn_ + z1_##j; \
    z1_##j = b2_##j * xc - a2_##j * xn_; \
    xc = xn_; } while (0)
#define SOS_SEC_STORE(j) z[2*(j)] = z0_##j; z[2*(j)+1] = z1_##j;

static void sosfilt4(const double* r, double* x, int64_t n, ptrdiff_t stride, double* z) {
    SOS_SEC_LOAD(0) SOS_SEC_LOAD(1) SOS_SEC_LOAD(2) SOS_SEC_LOAD(3)
    for (int64_t t = 0; t < n; t++) {
        double xc = x[t * stride];
        SOS_SEC_STEP(0); SOS_SEC_STEP(1); SOS_SEC_STEP(2); SOS_SEC_STEP(3);
        x[t * stride] = xc;
    }
    SOS_SEC_STORE(0) SOS_SEC_STORE(1) SOS_SEC_STORE(2) SOS_SEC_STORE(3)
}

static void sosfilt2(const double* r, double* x, int64_t n, ptrdiff_t stride, double* z) {
    SOS_SEC_LOAD(0) SOS_SEC_LOAD(1)
    for (int64_t t = 0; t < n; t++) {
        double xc = x[t * stride];
        SOS_SEC_STEP(0); SOS_SEC_STEP(1);
        x[t * stride] = xc;
    }
    SOS_SEC_STORE(0) SOS_SEC_STORE(1)
}

static void sosfilt1(const double* r, double* x, int64_t n, ptrdiff_t stride, double* z) {
    SOS_SEC_LOAD(0)
    for (int64_t t = 0; t < n; t++) {
        double xc = x[t * stride];
        SOS_SEC_STEP(0);
        x[t * stride] = xc;
    }
    SOS_SEC_STORE(0)
}

void sig_sosfilt(const double* sos, int64_t nsec, double* x, int64_t n, ptrdiff_t stride, double* zi) {
    int64_t s = 0;
    for (; s + 4 <= nsec; s += 4) sosfilt4(sos + 6 * s, x, n, stride, zi + 2 * s);
    for (; s + 2 <= nsec; s += 2) sosfilt2(sos + 6 * s, x, n, stride, zi + 2 * s);
    for (; s < nsec; s++)         sosfilt1(sos + 6 * s, x, n, stride, zi + 2 * s);
}
#undef SOS_SEC_LOAD
#undef SOS_SEC_STEP
#undef SOS_SEC_STORE

bool sig_sosfilt_zi(const double* sos, int64_t nsec, double* zi) {
    double scale = 1.0;
    for (int64_t s = 0; s < nsec; s++) {
        const double* r = sos + 6 * s;
        SigLFilter f;
        if (!sig_lfilter_init(&f, r, 3, r + 3, 3, false)) return false;
        double z[2] = { 0.0, 0.0 };
        bool ok = sig_lfilter_zi(&f, z);
        int64_t m = f.m;
        sig_lfilter_free(&f);
        if (!ok) return false;
        zi[2*s] = m > 0 ? scale * z[0] : 0.0;
        zi[2*s + 1] = m > 1 ? scale * z[1] : 0.0;
        scale *= (r[0] + r[1] + r[2]) / (r[3] + r[4] + r[5]);
    }
    return true;
}
