/* sf_extra.c -- elementary-composite and modular special functions:
 *
 *   Haversine[z]            Sin[z/2]^2
 *   InverseHaversine[z]     2 ArcSin[Sqrt[z]]
 *   Gudermannian[z]         2 ArcTan[Tanh[z/2]]
 *   InverseGudermannian[z]  2 ArcTanh[Tan[z/2]]
 *   DawsonF[z]              Sqrt[Pi]/2 Exp[-z^2] Erfi[z]
 *   GammaRegularized[a, z]  Gamma[a, z]/Gamma[a]   (and [a, z0, z1])
 *   Hypergeometric2F1Regularized[a, b, c, z]   2F1(a, b; c; z)/Gamma[c]
 *   EllipticNomeQ[m]        Exp[-Pi EllipticK[1 - m]/EllipticK[m]]
 *   InverseEllipticNomeQ[q] (EllipticTheta[2, 0, q]/EllipticTheta[3, 0, q])^4
 *   KleinInvariantJ[tau]    4/27 (1 - l + l^2)^3/(l^2 (1 - l)^2), l = lambda(tau)
 *   DedekindEta[tau]        q^(1/24) Prod (1 - q^n),  q = Exp[2 Pi I tau]
 *
 * Every head has three paths that agree by construction:
 *   1. a raw-double helper (real and, where the function is complex, a
 *      spelled-out complex arm -- no <complex.h>), which is ALSO the head's
 *      NDArray / packed element kernel and its Compile[] lowering, and which
 *      the scalar builtin calls first for machine-precision arguments;
 *   2. an expression template in terms of existing heads, evaluated for every
 *      other inexact argument (MPFR working precision, or where a helper
 *      declines: overflow, a branch it does not cover);
 *   3. exact special values (Haversine[Pi/3] = 1/4, GammaRegularized[2, 1] =
 *      2/E, DedekindEta[I] = Gamma[1/4]/(2 Pi^(3/4)), ...): the template is
 *      evaluated on the exact arguments and kept only when it closes, i.e.
 *      no longer contains the transcendental head it was written with;
 *      otherwise the call stays unevaluated. */

#include "sf_extra.h"
#include "expr.h"
#include "eval.h"
#include "symtab.h"
#include "attr.h"
#include "sym_names.h"
#include "parse.h"
#include "ndarray.h"
#include "arithmetic.h"
#include "gamma.h"
#include "elliptic.h"
#include "sf_machine.h"
#include "sf_machine_hyper.h"
#include "sf_machine_ellk.h"
#include "sf_machine_error.h"
#include <stdlib.h>
#include <string.h>
#include <math.h>
#ifndef M_PI
#define M_PI 3.14159265358979323846
#endif

/* ---- small complex arithmetic on (re, im) pairs ---------------------------- */

static void cx_mul(double a, double b, double c, double d, double* r, double* i) {
    *r = a * c - b * d; *i = a * d + b * c;
}
static bool cx_div(double a, double b, double c, double d, double* r, double* i) {
    double den;
    if (fabs(c) >= fabs(d)) {
        if (c == 0.0) return false;
        double t = d / c; den = c + d * t;
        *r = (a + b * t) / den; *i = (b - a * t) / den;
    } else {
        double t = c / d; den = c * t + d;
        *r = (a * t + b) / den; *i = (b * t - a) / den;
    }
    return isfinite(*r) && isfinite(*i);
}
static void cx_exp(double a, double b, double* r, double* i) {
    double e = exp(a); *r = e * cos(b); *i = e * sin(b);
}

/* ---- machine helpers (also the element kernels) ---------------------------- */

/* Haversine: sin(x/2)^2 (not (1 - cos x)/2, which cancels near 0). */
bool sfx_haversine_r(double x, double* o) {
    double s = sin(0.5 * x); *o = s * s; return isfinite(*o);
}
bool sfx_haversine_c(double x, double y, double* re, double* im) {
    /* sin(z/2) = sin(x/2) cosh(y/2) + i cos(x/2) sinh(y/2) */
    double sr = sin(0.5 * x) * cosh(0.5 * y), si = cos(0.5 * x) * sinh(0.5 * y);
    cx_mul(sr, si, sr, si, re, im);
    return isfinite(*re) && isfinite(*im);
}
/* InverseHaversine: real on [0, 1] only (elsewhere the value is complex and
 * the template answers). */
bool sfx_inverse_haversine_r(double x, double* o) {
    if (!(x >= 0.0 && x <= 1.0)) return false;
    *o = 2.0 * asin(sqrt(x)); return true;
}
bool sfx_gudermannian_r(double x, double* o) {
    *o = 2.0 * atan(tanh(0.5 * x)); return isfinite(*o);
}
/* InverseGudermannian: real for |x| < Pi/2. */
bool sfx_inverse_gudermannian_r(double x, double* o) {
    if (!(fabs(x) < 0.5 * M_PI)) return false;
    *o = 2.0 * atanh(tan(0.5 * x)); return isfinite(*o);
}

/* DawsonF(x) = Sqrt[Pi]/2 e^(-x^2) erfi(x).  For |x| >= 26 erfi overflows and
 * the asymptotic series 1/(2x) Sum (2k-1)!!/(2x^2)^k is used (at |x| = 26 its
 * smallest term is far below 1 ulp).  Below that, x^2 is split exactly
 * (Dekker) so e^(-x^2) carries no argument rounding. */
bool sfx_dawson_r(double x, double* o) {
    double ax = fabs(x);
    if (ax >= 26.0) {
        double t = 1.0 / (2.0 * x * x), term = 1.0, sum = 1.0;
        for (int k = 1; k < 60; k++) {
            term *= (2.0 * k - 1.0) * t;
            sum += term;
            if (term < 1e-17 * sum) break;
        }
        *o = sum / (2.0 * x);
        return true;
    }
    double e;
    if (!sf_erfi_r(x, &e)) return false;
    const double split = 134217729.0;               /* 2^27 + 1 */
    double c = split * ax, hi = c - (c - ax), lo = ax - hi;
    double x2 = ax * ax;
    double err = ((hi * hi - x2) + 2.0 * hi * lo) + lo * lo;   /* ax^2 = x2 + err */
    *o = 0.886226925452758014 * exp(-x2) * exp(-err) * e;     /* Sqrt[Pi]/2 */
    return isfinite(*o);
}
bool sfx_dawson_c(double x, double y, double* re, double* im) {
    if (y == 0.0) { *im = 0.0; return sfx_dawson_r(x, re); }
    double er, ei, zr, zi, wr, wi;
    if (!sf_erfi_c(x, y, &er, &ei)) return false;
    cx_mul(x, y, x, y, &zr, &zi);                   /* z^2 */
    cx_exp(-zr, -zi, &wr, &wi);
    cx_mul(wr, wi, er, ei, re, im);
    *re *= 0.886226925452758014; *im *= 0.886226925452758014;
    return isfinite(*re) && isfinite(*im);
}

/* GammaRegularized Q(a, z) = Gamma(a, z)/Gamma(a). */
bool sfx_gamma_regularized_c(double ar, double ai, double zr, double zi,
                             double* rr, double* ri) {
    double ur, ui, gr, gi;
    if (!gamma_upper_machine(ar, ai, zr, zi, &ur, &ui)) return false;
    if (!gamma_machine_complex(ar, ai, &gr, &gi)) return false;
    if (!cx_div(ur, ui, gr, gi, rr, ri)) return false;
    if (ai == 0.0 && zi == 0.0) {                   /* real in, real out (else decline) */
        if (fabs(*ri) > 1e-14 * (fabs(*rr) + 1e-300)) return false;
        *ri = 0.0;
    }
    return true;
}

/* 2F1 regularized: 2F1/Gamma(c); declines at c a nonpositive integer (the
 * template's limit form answers there). */
bool sfx_hyper2f1reg_n(const double* re, const double* im, size_t n, double* rr, double* ri) {
    if (n != 4) return false;
    if (im[2] == 0.0 && re[2] <= 0.0 && re[2] == floor(re[2])) return false;
    double fr, fi, gr, gi;
    bool cplx = im[0] != 0.0 || im[1] != 0.0 || im[2] != 0.0 || im[3] != 0.0;
    if (cplx) {
        if (!sf_machine_hyper2f1_c(re[0], im[0], re[1], im[1], re[2], im[2], re[3], im[3], &fr, &fi))
            return false;
    } else {
        if (!sf_machine_hyper2f1(re[0], re[1], re[2], re[3], &fr)) return false;
        fi = 0.0;
    }
    if (!gamma_machine_complex(re[2], im[2], &gr, &gi)) return false;
    return cx_div(fr, fi, gr, gi, rr, ri);
}

/* EllipticNomeQ q(m) = exp(-Pi K(1-m)/K(m)): real for 0 <= m < 1. */
bool sfx_nome_r(double m, double* o) {
    if (m == 0.0) { *o = 0.0; return true; }
    if (!(m > 0.0 && m < 1.0)) return false;
    double k, kp;
    if (!elliptic_machine_k(m, &k) || !elliptic_machine_k(1.0 - m, &kp)) return false;
    *o = exp(-M_PI * kp / k);
    return isfinite(*o);
}
bool sfx_nome_c(double mr, double mi, double* re, double* im) {
    if (mi == 0.0 && mr >= 0.0 && mr < 1.0) { *im = 0.0; return sfx_nome_r(mr, re); }
    double kr, ki, pr, pi_, tr, ti;
    if (!sf_machine_ellk_k_c(mr, mi, &kr, &ki)) return false;
    if (!sf_machine_ellk_k_c(1.0 - mr, -mi, &pr, &pi_)) return false;
    if (!cx_div(pr, pi_, kr, ki, &tr, &ti)) return false;
    cx_exp(-M_PI * tr, -M_PI * ti, re, im);
    return isfinite(*re) && isfinite(*im);
}

/* lambda(q) = 16 q (Sum_{n>=0} q^(n(n+1)))^4 / (1 + 2 Sum_{n>=1} q^(n^2))^4
 * for |q| < 1 (the inverse nome); declines where the series would need more
 * than 20000 terms (|q| within ~1e-9 of 1). */
bool sfx_inverse_nome_c(double qr, double qi, double* re, double* im) {
    double aq = hypot(qr, qi);
    if (!(aq < 1.0)) return false;
    if (aq == 0.0) { *re = 0.0; *im = 0.0; return true; }
    double s2r = 0, s2i = 0, s3r = 1, s3i = 0;
    /* q^(n(n+1)) and q^(n^2) by the recurrences q^((n+1)(n+2)) = q^(n(n+1)) q^(2n+2) */
    double t2r = 1, t2i = 0;                  /* q^(n(n+1)), n = 0 */
    double t3r = qr, t3i = qi;                /* q^(n^2),     n = 1 */
    double q2r, q2i; cx_mul(qr, qi, qr, qi, &q2r, &q2i);
    double m2r = q2r, m2i = q2i;              /* q^(2n+2) at n = 0 */
    double m3r, m3i; cx_mul(q2r, q2i, qr, qi, &m3r, &m3i);   /* q^(2n+1) at n = 1: q^3 */
    for (int n = 0; n < 20000; n++) {
        s2r += t2r; s2i += t2i;
        s3r += 2 * t3r; s3i += 2 * t3i;
        double a = hypot(t2r, t2i), b = hypot(t3r, t3i);
        if (a < 1e-18 * hypot(s2r, s2i) && b < 1e-18) break;
        if (n == 19999) return false;
        double nr, ni;
        cx_mul(t2r, t2i, m2r, m2i, &nr, &ni); t2r = nr; t2i = ni;
        cx_mul(m2r, m2i, q2r, q2i, &nr, &ni); m2r = nr; m2i = ni;
        cx_mul(t3r, t3i, m3r, m3i, &nr, &ni); t3r = nr; t3i = ni;
        cx_mul(m3r, m3i, q2r, q2i, &nr, &ni); m3r = nr; m3i = ni;
    }
    double ar, ai, br, bi, ur, ui;
    cx_mul(s2r, s2i, s2r, s2i, &ar, &ai); cx_mul(ar, ai, ar, ai, &ar, &ai);   /* ^4 */
    cx_mul(s3r, s3i, s3r, s3i, &br, &bi); cx_mul(br, bi, br, bi, &br, &bi);
    if (!cx_div(ar, ai, br, bi, &ur, &ui)) return false;
    cx_mul(16.0 * qr, 16.0 * qi, ur, ui, re, im);
    return isfinite(*re) && isfinite(*im);
}
bool sfx_inverse_nome_r(double q, double* o) {
    double i;
    return sfx_inverse_nome_c(q, 0.0, o, &i);
}

/* Klein's J(tau) for Im tau > 0 through lambda(e^(i pi tau)). */
bool sfx_klein_j_c(double tr, double ti, double* re, double* im) {
    if (!(ti > 0.0)) return false;
    double qr, qi, lr, li;
    cx_exp(-M_PI * ti, M_PI * tr, &qr, &qi);
    if (!sfx_inverse_nome_c(qr, qi, &lr, &li)) return false;
    double l2r, l2i; cx_mul(lr, li, lr, li, &l2r, &l2i);
    double ar = 1.0 - lr + l2r, ai = -li + l2i;               /* 1 - l + l^2 */
    double a3r, a3i; cx_mul(ar, ai, ar, ai, &a3r, &a3i); cx_mul(a3r, a3i, ar, ai, &a3r, &a3i);
    double omr = 1.0 - lr, omi = -li, d1r, d1i, dr, di;
    cx_mul(omr, omi, omr, omi, &d1r, &d1i);
    cx_mul(l2r, l2i, d1r, d1i, &dr, &di);                      /* l^2 (1-l)^2 */
    if (!cx_div(a3r, a3i, dr, di, re, im)) return false;
    *re *= 4.0 / 27.0; *im *= 4.0 / 27.0;
    return true;
}

/* Dedekind eta(tau) = e^(i pi tau/12) Prod_{n>=1} (1 - q^n), q = e^(2 pi i tau),
 * Im tau > 0; declines where the product would need more than 20000 factors. */
bool sfx_dedekind_eta_c(double tr, double ti, double* re, double* im) {
    if (!(ti > 0.0)) return false;
    double qr, qi;
    cx_exp(-2.0 * M_PI * ti, 2.0 * M_PI * tr, &qr, &qi);
    double pr = 1, pi_ = 0, qnr = qr, qni = qi;
    int n;
    for (n = 1; n < 20000; n++) {
        double nr, ni;
        cx_mul(pr, pi_, 1.0 - qnr, -qni, &nr, &ni); pr = nr; pi_ = ni;
        if (hypot(qnr, qni) < 1e-18) break;
        cx_mul(qnr, qni, qr, qi, &nr, &ni); qnr = nr; qni = ni;
    }
    if (n >= 20000) return false;
    double er, ei;
    cx_exp(-M_PI * ti / 12.0, M_PI * tr / 12.0, &er, &ei);
    cx_mul(er, ei, pr, pi_, re, im);
    return isfinite(*re) && isfinite(*im);
}

/* ---- element kernels ---------------------------------------------------------- */

static bool k_dawson_r(double x, double* o)            { return sfx_dawson_r(x, o); }
static bool k_nome_r(double x, double* o)              { return sfx_nome_r(x, o); }
static bool k_inverse_nome_r(double x, double* o)      { return sfx_inverse_nome_r(x, o); }

static const NDUnaryKernel NDKU_Haversine =
    { sfx_haversine_c, sfx_haversine_r, true, false, NULL, NULL, false, NULL };
static const NDUnaryKernel NDKU_InverseHaversine =
    { NULL, sfx_inverse_haversine_r, true, false, NULL, NULL, false, NULL };
static const NDUnaryKernel NDKU_Gudermannian =
    { NULL, sfx_gudermannian_r, true, false, NULL, NULL, false, NULL };
static const NDUnaryKernel NDKU_InverseGudermannian =
    { NULL, sfx_inverse_gudermannian_r, true, false, NULL, NULL, false, NULL };
static const NDUnaryKernel NDKU_DawsonF =
    { sfx_dawson_c, k_dawson_r, true, false, NULL, NULL, false, NULL };
static const NDUnaryKernel NDKU_EllipticNomeQ =
    { sfx_nome_c, k_nome_r, true, false, NULL, NULL, false, NULL };
static const NDUnaryKernel NDKU_InverseEllipticNomeQ =
    { sfx_inverse_nome_c, k_inverse_nome_r, true, false, NULL, NULL, false, NULL };
static const NDUnaryKernel NDKU_KleinInvariantJ =
    { sfx_klein_j_c, NULL, false, false, NULL, NULL, false, NULL };
static const NDUnaryKernel NDKU_DedekindEta =
    { sfx_dedekind_eta_c, NULL, false, false, NULL, NULL, false, NULL };
static const NDBinaryKernel NDKB_GammaRegularized =
    { sfx_gamma_regularized_c, true, NULL, NULL, false, NULL, NULL };
static const NDNaryKernel NDKN_Hypergeometric2F1Regularized =
    { sfx_hyper2f1reg_n, 4, true, 0 };

/* ---- builtin plumbing ------------------------------------------------------------ */

/* A machine number (machine real, or a Complex with a machine-real part and
 * machine / integer parts) as (re, im). */
static bool sx_machine(const Expr* e, double* re, double* im, bool* cplx) {
    if (e->type == EXPR_REAL) { *re = e->data.real; *im = 0.0; *cplx = false; return true; }
    Expr *a, *b;
    if (is_complex((Expr*)e, &a, &b)) {
        if (!(a->type == EXPR_REAL || b->type == EXPR_REAL)) return false;
        if ((a->type != EXPR_REAL && a->type != EXPR_INTEGER) ||
            (b->type != EXPR_REAL && b->type != EXPR_INTEGER)) return false;
        *re = a->type == EXPR_REAL ? a->data.real : (double)a->data.integer;
        *im = b->type == EXPR_REAL ? b->data.real : (double)b->data.integer;
        *cplx = true;
        return true;
    }
    return false;
}

static bool sx_inexact(const Expr* e) {
    if (e->type == EXPR_REAL) return true;
#ifdef USE_MPFR
    if (e->type == EXPR_MPFR) return true;
#endif
    if (e->type != EXPR_FUNCTION) return false;
    for (size_t i = 0; i < e->data.function.arg_count; i++)
        if (sx_inexact(e->data.function.args[i])) return true;
    return false;
}

/* A number (exact or inexact, real or complex): the arguments a template is
 * evaluated on.  Symbolic arguments keep the call unevaluated. */
static bool sx_numeric(Expr* e) {
    if (e->type == EXPR_INTEGER || e->type == EXPR_BIGINT || e->type == EXPR_REAL) return true;
#ifdef USE_MPFR
    if (e->type == EXPR_MPFR) return true;
#endif
    Expr *a, *b;
    if (is_rational_like(e)) return true;
    if (is_complex(e, &a, &b)) return sx_numeric(a) && sx_numeric(b);
    Expr* nq = expr_new_function(expr_new_symbol(SYM_NumericQ), (Expr*[]){ expr_copy(e) }, 1);
    Expr* r = evaluate(nq);
    expr_free(nq);
    bool ok = r->type == EXPR_SYMBOL && r->data.symbol.name == SYM_True;
    expr_free(r);
    return ok;
}

static Expr* sx_complex(double re, double im) {
    Expr* c = expr_new_function(expr_new_symbol(SYM_Complex),
                                (Expr*[]){ expr_new_real(re), expr_new_real(im) }, 2);
    Expr* r = evaluate(c);
    expr_free(c);
    return r;
}

/* Does e contain a call to the head named h? */
static bool sx_has_head(const Expr* e, const char* h) {
    if (e->type != EXPR_FUNCTION) return false;
    if (e->data.function.head->type == EXPR_SYMBOL &&
        strcmp(e->data.function.head->data.symbol.name, h) == 0) return true;
    if (sx_has_head(e->data.function.head, h)) return true;
    for (size_t i = 0; i < e->data.function.arg_count; i++)
        if (sx_has_head(e->data.function.args[i], h)) return true;
    return false;
}

/* Evaluate the pure function `tmpl` on copies of args[0..n). */
static Expr* sx_template(const char* tmpl, Expr** args, size_t n) {
    Expr* f = parse_expression(tmpl);
    if (!f) return NULL;
    Expr** a = malloc(sizeof(Expr*) * n);
    for (size_t i = 0; i < n; i++) a[i] = expr_copy(args[i]);
    Expr* call = expr_new_function(f, a, n);
    free(a);
    Expr* r = evaluate(call);
    expr_free(call);
    return r;
}

/* The shared evaluation scheme of a one-argument head: machine helper, then
 * the template on inexact input, then the template on exact input kept only
 * when it is free of every head in `closed_unless` (NULL-terminated). */
typedef struct {
    bool (*real)(double, double*);
    bool (*cplx)(double, double, double*, double*);
    const char* tmpl;
    const char* const* closed_unless;
} SxUnary;

static Expr* sx_unary(Expr* res, const SxUnary* d) {
    if (res->type != EXPR_FUNCTION || res->data.function.arg_count != 1) return NULL;
    Expr* x = res->data.function.args[0];
    double re, im, o, oi; bool cplx;
    if (sx_machine(x, &re, &im, &cplx)) {
        if (!cplx && d->real && d->real(re, &o)) return expr_new_real(o);
        if (cplx && d->cplx && d->cplx(re, im, &o, &oi)) return sx_complex(o, oi);
        if (!cplx && !d->real && d->cplx && d->cplx(re, 0.0, &o, &oi)) return sx_complex(o, oi);
    }
    if (!sx_numeric(x)) return NULL;
    Expr* r = sx_template(d->tmpl, &x, 1);
    if (!r) return NULL;
    if (sx_inexact(x)) return r;
    for (const char* const* h = d->closed_unless; *h; h++)
        if (sx_has_head(r, *h)) { expr_free(r); return NULL; }
    return r;
}

/* ---- the builtins ------------------------------------------------------------------ */

static const char* const NO_SIN[] = { "Sin", "Cos", NULL };
static const char* const NO_ARCSIN[] = { "ArcSin", NULL };
static const char* const NO_ARCTAN[] = { "ArcTan", "Tanh", NULL };
static const char* const NO_ARCTANH[] = { "ArcTanh", "Tan", NULL };
static const char* const NO_ERFI[] = { "Erfi", NULL };
static const char* const NO_ELLK[] = { "EllipticK", NULL };
static const char* const NO_THETA[] = { "EllipticTheta", NULL };

Expr* builtin_haversine(Expr* res) {
    static const SxUnary d = { sfx_haversine_r, sfx_haversine_c, "Function[{x}, Sin[x/2]^2]", NO_SIN };
    return sx_unary(res, &d);
}
Expr* builtin_inversehaversine(Expr* res) {
    static const SxUnary d = { sfx_inverse_haversine_r, NULL, "Function[{x}, 2 ArcSin[Sqrt[x]]]", NO_ARCSIN };
    return sx_unary(res, &d);
}
Expr* builtin_gudermannian(Expr* res) {
    static const SxUnary d = { sfx_gudermannian_r, NULL, "Function[{x}, 2 ArcTan[Tanh[x/2]]]", NO_ARCTAN };
    if (res->type == EXPR_FUNCTION && res->data.function.arg_count == 1) {
        Expr* x = res->data.function.args[0];
        if (x->type == EXPR_SYMBOL && x->data.symbol.name == SYM_Infinity) {
            Expr* h = parse_expression("Pi/2");
            Expr* r = evaluate(h);
            expr_free(h);
            return r;
        }
    }
    return sx_unary(res, &d);
}
Expr* builtin_inversegudermannian(Expr* res) {
    static const SxUnary d = { sfx_inverse_gudermannian_r, NULL, "Function[{x}, 2 ArcTanh[Tan[x/2]]]", NO_ARCTANH };
    return sx_unary(res, &d);
}
Expr* builtin_dawsonf(Expr* res) {
    static const SxUnary d = { sfx_dawson_r, sfx_dawson_c, "Function[{x}, Sqrt[Pi]/2 Exp[-x^2] Erfi[x]]", NO_ERFI };
    if (res->type == EXPR_FUNCTION && res->data.function.arg_count == 1) {
        Expr* x = res->data.function.args[0];
        if (x->type == EXPR_SYMBOL && x->data.symbol.name == SYM_Infinity) return expr_new_integer(0);
    }
    return sx_unary(res, &d);
}
Expr* builtin_ellipticnomeq(Expr* res) {
    static const SxUnary d = { sfx_nome_r, sfx_nome_c,
        "Function[{m}, Exp[-Pi EllipticK[1 - m]/EllipticK[m]]]", NO_ELLK };
    if (res->type == EXPR_FUNCTION && res->data.function.arg_count == 1) {
        Expr* m = res->data.function.args[0];
        if (m->type == EXPR_INTEGER && (m->data.integer == 0 || m->data.integer == 1))
            return expr_new_integer(m->data.integer);
    }
    return sx_unary(res, &d);
}
Expr* builtin_inverseellipticnomeq(Expr* res) {
    static const SxUnary d = { sfx_inverse_nome_r, sfx_inverse_nome_c,
        "Function[{q}, (EllipticTheta[2, 0, q]/EllipticTheta[3, 0, q])^4]", NO_THETA };
    if (res->type == EXPR_FUNCTION && res->data.function.arg_count == 1) {
        Expr* q = res->data.function.args[0];
        if (q->type == EXPR_INTEGER && q->data.integer == 0) return expr_new_integer(0);
    }
    return sx_unary(res, &d);
}

/* tau == I exactly. */
static bool sx_is_I(Expr* t) {
    Expr *a, *b;
    return is_complex(t, &a, &b) && a->type == EXPR_INTEGER && a->data.integer == 0 &&
           b->type == EXPR_INTEGER && b->data.integer == 1;
}

Expr* builtin_kleininvariantj(Expr* res) {
    static const char* const NONE[] = { "InverseEllipticNomeQ", NULL };
    static const SxUnary d = { NULL, sfx_klein_j_c,
        "Function[{t}, With[{l = InverseEllipticNomeQ[Exp[I Pi t]]}, 4/27 (1 - l + l^2)^3/(l^2 (1 - l)^2)]]",
        NONE };
    if (res->type == EXPR_FUNCTION && res->data.function.arg_count == 1) {
        Expr* t = res->data.function.args[0];
        if (sx_is_I(t)) return expr_new_integer(1);
        if (!sx_inexact(t)) return NULL;       /* other exact points stay symbolic */
    }
    return sx_unary(res, &d);
}
Expr* builtin_dedekindeta(Expr* res) {
    static const char* const NONE[] = { "QPochhammer", NULL };
    static const SxUnary d = { NULL, sfx_dedekind_eta_c,
        "Function[{t}, Exp[Pi I t/12] QPochhammer[Exp[2 Pi I t], Exp[2 Pi I t]]]", NONE };
    if (res->type == EXPR_FUNCTION && res->data.function.arg_count == 1) {
        Expr* t = res->data.function.args[0];
        if (sx_is_I(t))
            return sx_template("Function[{t}, Gamma[1/4]/(2 Pi^(3/4))]", &t, 1);
        if (!sx_inexact(t)) return NULL;
    }
    return sx_unary(res, &d);
}

/* GammaRegularized[a, z] = Gamma[a, z]/Gamma[a]; [a, z0, z1] = Gamma[a, z0, z1]/Gamma[a]. */
Expr* builtin_gammaregularized(Expr* res) {
    if (res->type != EXPR_FUNCTION) return NULL;
    size_t n = res->data.function.arg_count;
    Expr** A = res->data.function.args;
    if (n < 2 || n > 3) return NULL;
    if (n == 2) {
        double ar, ai, zr, zi, o, oi; bool ca, cz;
        bool ma = sx_machine(A[0], &ar, &ai, &ca);
        if (!ma && A[0]->type == EXPR_INTEGER) { ar = (double)A[0]->data.integer; ai = 0.0; ma = true; }
        bool mz = sx_machine(A[1], &zr, &zi, &cz);
        if (!mz && A[1]->type == EXPR_INTEGER && sx_inexact(A[0])) {
            zr = (double)A[1]->data.integer; zi = 0.0; mz = true;
        }
        if (ma && mz && (sx_inexact(A[0]) || sx_inexact(A[1])) &&
            sfx_gamma_regularized_c(ar, ai, zr, zi, &o, &oi))
            return (ai == 0.0 && zi == 0.0) ? expr_new_real(o) : sx_complex(o, oi);
        if (expr_is_numeric_zero(A[1]) && !sx_inexact(A[1])) return expr_new_integer(1);
        if (A[1]->type == EXPR_SYMBOL && A[1]->data.symbol.name == SYM_Infinity) return expr_new_integer(0);
    }
    if (n == 3 && (sx_inexact(A[0]) || sx_inexact(A[1]) || sx_inexact(A[2]))) {
        /* machine real a > 0, 0 <= z0, z1 <= Infinity: the regularized difference
         * directly (no Gamma(a, z0) - Gamma(a, z1) cancellation). */
        double v[3] = { 0.0, 0.0, 0.0 }, im, o;
        bool ok = true, c;
        for (int i = 0; i < 3 && ok; i++) {
            if (i == 2 && A[2]->type == EXPR_SYMBOL && A[2]->data.symbol.name == SYM_Infinity) {
                v[2] = INFINITY;
            } else if (sx_machine(A[i], &v[i], &im, &c)) {
                ok = !c && im == 0.0;
            } else if (A[i]->type == EXPR_INTEGER) {
                v[i] = (double)A[i]->data.integer;
            } else ok = false;
        }
        if (ok && gamma_reg_diff_machine(v[0], v[1], v[2], &o)) return expr_new_real(o);
    }
    for (size_t i = 0; i < n; i++) if (!sx_numeric(A[i])) return NULL;
    Expr* r = sx_template(n == 2 ? "Function[{a, z}, Gamma[a, z]/Gamma[a]]"
                                 : "Function[{a, z0, z1}, Gamma[a, z0, z1]/Gamma[a]]", A, n);
    if (!r) return NULL;
    bool inexact = false;
    for (size_t i = 0; i < n; i++) inexact |= sx_inexact(A[i]);
    if (inexact) return r;
    /* exact: keep only a closed form (no incomplete Gamma left) */
    if (sx_has_head(r, "Gamma")) {
        Expr* probe = sx_template("Function[{e}, FreeQ[e, Gamma[_, __]]]", &r, 1);
        bool closed = probe && probe->type == EXPR_SYMBOL && probe->data.symbol.name == SYM_True;
        expr_free(probe);
        if (!closed) { expr_free(r); return NULL; }
    }
    return r;
}

/* Hypergeometric2F1Regularized[a, b, c, z] = 2F1(a, b; c; z)/Gamma[c], with
 * the limit at c = -m, m a nonnegative integer:
 * (a)_(m+1) (b)_(m+1)/(m+1)! z^(m+1) 2F1(a+m+1, b+m+1; m+2; z). */
Expr* builtin_hypergeometric2f1regularized(Expr* res) {
    if (res->type != EXPR_FUNCTION || res->data.function.arg_count != 4) return NULL;
    Expr** A = res->data.function.args;
    double re[4], im[4]; bool cp, all = true;
    for (int i = 0; i < 4 && all; i++) {
        if (A[i]->type == EXPR_INTEGER) { re[i] = (double)A[i]->data.integer; im[i] = 0.0; }
        else all = sx_machine(A[i], &re[i], &im[i], &cp);
    }
    bool any_real = false;
    for (int i = 0; i < 4; i++) any_real |= sx_inexact(A[i]);
    double rr, ri;
    if (all && any_real && sfx_hyper2f1reg_n(re, im, 4, &rr, &ri))
        return (im[0] == 0 && im[1] == 0 && im[2] == 0 && im[3] == 0) ? expr_new_real(rr)
                                                                       : sx_complex(rr, ri);
    for (int i = 0; i < 4; i++) if (!sx_numeric(A[i])) return NULL;
    Expr* r = sx_template(
        "Function[{a, b, c, z}, If[TrueQ[IntegerQ[Rationalize[c]] && c <= 0], "
        "With[{m = -Rationalize[c]}, Pochhammer[a, m + 1] Pochhammer[b, m + 1]/(m + 1)! z^(m + 1) "
        "Hypergeometric2F1[a + m + 1, b + m + 1, m + 2, z]], Hypergeometric2F1[a, b, c, z]/Gamma[c]]]",
        A, 4);
    if (!r) return NULL;
    if (!any_real && sx_has_head(r, "Hypergeometric2F1")) { expr_free(r); return NULL; }
    return r;
}

/* ---- ClebschGordan and SphericalHarmonicY -------------------------------------------- */

/* ClebschGordan[{j1, m1}, {j2, m2}, {j, m}]: <j1 m1 j2 m2 | j m> by Racah's
 * formula, exact (half-integer arguments allowed).  0 when m != m1 + m2 or
 * the triangle condition fails; unevaluated for non-numeric input. */
Expr* builtin_clebschgordan(Expr* res) {
    if (res->type != EXPR_FUNCTION || res->data.function.arg_count != 3) return NULL;
    for (int i = 0; i < 3; i++) {
        Expr* p = res->data.function.args[i];
        if (p->type != EXPR_FUNCTION || p->data.function.head->type != EXPR_SYMBOL ||
            p->data.function.head->data.symbol.name != SYM_List || p->data.function.arg_count != 2)
            return NULL;
        for (int k = 0; k < 2; k++) {
            Expr* v = p->data.function.args[k];
            if (!(v->type == EXPR_INTEGER || is_rational_like(v))) return NULL;
        }
    }
    Expr* args[6];
    for (int i = 0; i < 3; i++)
        for (int k = 0; k < 2; k++) args[2 * i + k] = res->data.function.args[i]->data.function.args[k];
    return sx_template(
        "Function[{j1, m1, j2, m2, j, m}, Module[{ok, t},"
        " ok = m == m1 + m2 && IntegerQ[2 j1] && IntegerQ[2 j2] && IntegerQ[2 j] && j1 >= 0 && j2 >= 0 &&"
        "  IntegerQ[j1 - m1] && IntegerQ[j2 - m2] && IntegerQ[j - m] && IntegerQ[j1 + j2 - j] &&"
        "  Abs[m1] <= j1 && Abs[m2] <= j2 && Abs[m] <= j && Abs[j1 - j2] <= j <= j1 + j2;"
        " If[!TrueQ[ok], 0,"
        "  Sqrt[(2 j + 1) (j1 + j2 - j)! (j1 - j2 + j)! (-j1 + j2 + j)!/(j1 + j2 + j + 1)!] *"
        "  Sqrt[(j1 + m1)! (j1 - m1)! (j2 + m2)! (j2 - m2)! (j + m)! (j - m)!] *"
        "  Sum[(-1)^t/(t! (j1 + j2 - j - t)! (j1 - m1 - t)! (j2 + m2 - t)! (j - j2 + m1 + t)! (j - j1 - m2 + t)!),"
        "   {t, Max[0, j2 - j - m1, j1 - j + m2], Min[j1 + j2 - j, j1 - m1, j2 + m2]}]]]]",
        args, 6);
}

/* SphericalHarmonicY[l, m, theta, phi] for integer l >= 0, |m| <= l:
 * Sqrt[(2l+1)/(4 Pi) (l-|m|)!/(l+|m|)!] (s Sin[theta])^|m| P_l^(|m|)'(Cos[theta])
 * E^(I m phi), where P_l^(k)' is the k-th derivative of LegendreP[l, x] and
 * s = -1 for m > 0 (the Condon-Shortley phase), 1 for m <= 0.  The result is
 * an explicit trigonometric expression, so array angles thread through the
 * elementary heads' own buffer kernels. */
Expr* builtin_sphericalharmonicy(Expr* res) {
    if (res->type != EXPR_FUNCTION || res->data.function.arg_count != 4) return NULL;
    Expr** A = res->data.function.args;
    if (A[0]->type != EXPR_INTEGER || A[1]->type != EXPR_INTEGER) return NULL;
    int64_t l = A[0]->data.integer, m = A[1]->data.integer;
    if (l < 0 || m > l || m < -l || l > 200) {
        if (l >= 0 && (m > l || m < -l)) return expr_new_integer(0);
        return NULL;
    }
    return sx_template(
        "Function[{l, m, t, p}, Module[{k = Abs[m], x},"
        " Sqrt[(2 l + 1)/(4 Pi) (l - k)!/(l + k)!] If[m > 0, (-1)^k, 1] Sin[t]^k *"
        " (D[LegendreP[l, x], {x, k}] /. x -> Cos[t]) E^(I m p)]]", A, 4);
}

/* ---- registration ------------------------------------------------------------------- */

void sf_extra_init(void) {
    struct { const char* name; Expr* (*fn)(Expr*); const char* doc; } T[] = {
        { "Haversine", builtin_haversine,
          "Haversine[z]\n\tgives the haversine function Sin[z/2]^2 = (1 - Cos[z])/2." },
        { "InverseHaversine", builtin_inversehaversine,
          "InverseHaversine[z]\n\tgives the inverse haversine 2 ArcSin[Sqrt[z]]." },
        { "Gudermannian", builtin_gudermannian,
          "Gudermannian[z]\n\tgives the Gudermannian function 2 ArcTan[Tanh[z/2]] (ArcTan[Sinh[z]] for real z)." },
        { "InverseGudermannian", builtin_inversegudermannian,
          "InverseGudermannian[z]\n\tgives the inverse Gudermannian 2 ArcTanh[Tan[z/2]] (ArcSinh[Tan[z]] for |z| < Pi/2)." },
        { "DawsonF", builtin_dawsonf,
          "DawsonF[z]\n\tgives the Dawson integral F(z) = Exp[-z^2] Integrate[Exp[t^2], {t, 0, z}]\n"
          "\t= Sqrt[Pi]/2 Exp[-z^2] Erfi[z]." },
        { "GammaRegularized", builtin_gammaregularized,
          "GammaRegularized[a, z]\n\tgives the regularized incomplete gamma function Q(a, z) = Gamma[a, z]/Gamma[a].\n"
          "GammaRegularized[a, z0, z1]\n\tgives Q(a, z0) - Q(a, z1)." },
        { "Hypergeometric2F1Regularized", builtin_hypergeometric2f1regularized,
          "Hypergeometric2F1Regularized[a, b, c, z]\n\tgives the regularized hypergeometric function\n"
          "\tHypergeometric2F1[a, b, c, z]/Gamma[c], finite at c = 0, -1, -2, ...." },
        { "EllipticNomeQ", builtin_ellipticnomeq,
          "EllipticNomeQ[m]\n\tgives the nome q = Exp[-Pi EllipticK[1 - m]/EllipticK[m]] of parameter m." },
        { "InverseEllipticNomeQ", builtin_inverseellipticnomeq,
          "InverseEllipticNomeQ[q]\n\tgives the parameter m of the nome q, |q| < 1:\n"
          "\t(EllipticTheta[2, 0, q]/EllipticTheta[3, 0, q])^4." },
        { "KleinInvariantJ", builtin_kleininvariantj,
          "KleinInvariantJ[tau]\n\tgives Klein's absolute invariant J(tau), Im tau > 0, normalised so\n"
          "\tKleinInvariantJ[I] = 1 and J vanishes at Exp[2 Pi I/3]." },
        { "DedekindEta", builtin_dedekindeta,
          "DedekindEta[tau]\n\tgives the Dedekind eta function q^(1/24) Product[1 - q^n, {n, 1, Infinity}],\n"
          "\tq = Exp[2 Pi I tau], Im tau > 0." },
        { "ClebschGordan", builtin_clebschgordan,
          "ClebschGordan[{j1, m1}, {j2, m2}, {j, m}]\n\tgives the Clebsch-Gordan coefficient <j1 m1 j2 m2 | j m>\n"
          "\t(exact; integer or half-integer arguments; 0 when the selection rules fail)." },
        { "SphericalHarmonicY", builtin_sphericalharmonicy,
          "SphericalHarmonicY[l, m, theta, phi]\n\tgives the spherical harmonic Y_l^m(theta, phi) (Condon-Shortley phase)\n"
          "\tas an explicit trigonometric expression, for integer l >= 0 and |m| <= l." },
    };
    for (size_t i = 0; i < sizeof T / sizeof T[0]; i++) {
        symtab_add_builtin(T[i].name, T[i].fn);
        symtab_set_docstring(T[i].name, T[i].doc);
        symtab_get_def(T[i].name)->attributes |= ATTR_PROTECTED |
            (strcmp(T[i].name, "ClebschGordan") == 0 ? 0 : (ATTR_LISTABLE | ATTR_NUMERICFUNCTION));
    }
    symtab_set_ndarray_unary_kernel("Haversine", &NDKU_Haversine);
    symtab_set_ndarray_unary_kernel("InverseHaversine", &NDKU_InverseHaversine);
    symtab_set_ndarray_unary_kernel("Gudermannian", &NDKU_Gudermannian);
    symtab_set_ndarray_unary_kernel("InverseGudermannian", &NDKU_InverseGudermannian);
    symtab_set_ndarray_unary_kernel("DawsonF", &NDKU_DawsonF);
    symtab_set_ndarray_unary_kernel("EllipticNomeQ", &NDKU_EllipticNomeQ);
    symtab_set_ndarray_unary_kernel("InverseEllipticNomeQ", &NDKU_InverseEllipticNomeQ);
    symtab_set_ndarray_unary_kernel("KleinInvariantJ", &NDKU_KleinInvariantJ);
    symtab_set_ndarray_unary_kernel("DedekindEta", &NDKU_DedekindEta);
    symtab_set_ndarray_binary_kernel("GammaRegularized", &NDKB_GammaRegularized);
    symtab_set_ndarray_nary_kernel("Hypergeometric2F1Regularized", &NDKN_Hypergeometric2F1Regularized);
}
