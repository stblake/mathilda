/* lti.c — linear time-invariant system models.
 *
 *   TransferFunctionModel[expr | {num, den} | matrix, s, opts]
 *   TransferFunctionModel[{z, p, k}, s, "ZeroPoleGain", opts]
 *   TransferFunctionModel[ssm]
 *   StateSpaceModel[{a, b, c(, d)}, opts] , StateSpaceModel[tfm]
 *   TransferFunctionPoles[sys], TransferFunctionZeros[sys]
 *   ZeroPoleGain[sys]                            {zeros, poles, gain} (new; tf2zpk)
 *   ToDiscreteTimeModel[sys, tau(, z), Method -> m]
 *   ToContinuousTimeModel[sys(, s), Method -> m]
 *   FrequencyResponse[sys, omega | n]            H(I omega) / H(E^(I omega tau)) (new; freqs/freqz)
 *   GroupDelay[sys, omega | n]                   -d arg H / d omega (new; group_delay)
 *   OutputResponse[sys, u]                       a discrete model driven by a sequence
 *   sys[x]                                       the transfer-function matrix at x
 *
 * Models are containers (symbolic coefficients are allowed); their algebra --
 * normal forms, realisations, poles, discretisation -- lives in the package
 * src/internal/SignalLTI.m, read on the first call of a model head. The
 * numerical heads take a SISO model's machine coefficients from that package
 * once per call and run in C (Horner in complex arithmetic; the IIR engine for
 * OutputResponse and for RecurrenceFilter / ZeroPhaseFilter given a model).
 */
#include "signal_internal.h"
#include "sig_buf.h"
#include "sig_iir.h"
#include "sig_iirdesign.h"
#include "sig_poly.h"

#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

#include "eval.h"
#include "loadmodule.h"
#include "message.h"
#include "numeric.h"
#include "options.h"
#include "parse.h"
#include "sym_names.h"

#ifndef M_PI
#define M_PI 3.14159265358979323846
#endif

/* ---- the package ---------------------------------------------------------- */

static MthLazyLoad lti_load;
static bool lti_ok = false;

static bool lti_ensure(void) {
    if (mathilda_lazy_due(&lti_load)) {
        mth_msg_suppress_push();
        lti_ok = mathilda_lazy_load_module(&lti_load, "SignalLTI.m") != 0;
        mth_msg_suppress_pop();
        if (!lti_ok)
            mth_message("TransferFunctionModel", "nofile", "cannot locate src/internal/SignalLTI.m on disk.");
    }
    return lti_ok;
}

static bool head_is(const Expr* e, const char* h) {
    return e && e->type == EXPR_FUNCTION && e->data.function.head->type == EXPR_SYMBOL
        && strcmp(e->data.function.head->data.symbol.name, h) == 0;
}

static bool is_model(const Expr* e) {
    return head_is(e, "TransferFunctionModel") || head_is(e, "StateSpaceModel");
}

/* ---- machine models, in C ------------------------------------------------------
 *
 * The numeric heads used to take a model's coefficients from the package
 * (SignalLTI`Coefficients: Together, Expand, CoefficientList), a millisecond a
 * call, and every root came from the EXPANDED polynomial -- so the 8-fold zero
 * at -1 of a discretised Butterworth design came back as a cluster 1e-2 wide
 * and its sections as (1, 1.99963, 0.99987) where scipy has (1, 2, 1). For a
 * SISO model with machine coefficients the work is done here instead:
 *   - the numerator and denominator are read as PRODUCTS of factors, as the
 *     design heads write them, and each factor is rooted on its own (degrees 1
 *     and 2 in closed form), so a repeated or a clustered root keeps its
 *     accuracy -- scipy's designs never expand either;
 *   - the coefficients, where a kernel needs them, are the product of those
 *     factors.
 * Exact and symbolic models -- anything a factor cannot be read from -- take
 * the package's path as before. */

typedef struct { double* c; int64_t deg; } CPoly;      /* ascending, interleaved re/im */

static void cpoly_free(CPoly* p) { free(p->c); p->c = NULL; p->deg = -1; }

static bool cpoly_const(CPoly* p, double re, double im) {
    p->c = malloc(2 * sizeof(double));
    if (!p->c) return false;
    p->c[0] = re; p->c[1] = im; p->deg = 0;
    return true;
}

/* A machine number: Integer, Real, Rational, Complex of those. */
static bool num_value(const Expr* e, double* re, double* im) {
    *im = 0.0;
    if (e->type == EXPR_INTEGER) { *re = (double)e->data.integer; return true; }
    if (e->type == EXPR_REAL)    { *re = e->data.real; return isfinite(*re); }
    if (head_is(e, "Complex") && e->data.function.arg_count == 2) {
        double a, b, t;
        if (!num_value(e->data.function.args[0], &a, &t) ||
            !num_value(e->data.function.args[1], &b, &t)) return false;
        *re = a; *im = b;
        return true;
    }
    if (head_is(e, "Rational") && e->data.function.arg_count == 2)
        return numeric_machine_value(e, re) && isfinite(*re);
    return false;
}

static bool cpoly_mul(const CPoly* a, const CPoly* b, CPoly* out) {
    out->deg = a->deg + b->deg;
    out->c = malloc((size_t)(out->deg + 1) * 2 * sizeof(double));
    if (!out->c) return false;
    sig_poly_mul_c(a->c, a->deg + 1, b->c, b->deg + 1, out->c);
    return true;
}

/* The polynomial in v an expression stands for: numbers, v, Plus, Times and
 * Power to a nonnegative integer. False for anything else. */
static bool cpoly_from(const Expr* e, const char* v, CPoly* out, int depth) {
    out->c = NULL; out->deg = -1;
    if (depth > 200) return false;
    double re, im;
    if (num_value(e, &re, &im)) return cpoly_const(out, re, im);
    if (e->type == EXPR_SYMBOL) {
        if (e->data.symbol.name != v) return false;
        out->c = calloc(4, sizeof(double));
        if (!out->c) return false;
        out->c[2] = 1.0; out->deg = 1;
        return true;
    }
    if (e->type != EXPR_FUNCTION || e->data.function.head->type != EXPR_SYMBOL) return false;
    const char* h = e->data.function.head->data.symbol.name;
    size_t n = e->data.function.arg_count;
    if (h == SYM_Plus || h == SYM_Times) {
        bool plus = h == SYM_Plus;
        if (!cpoly_const(out, plus ? 0.0 : 1.0, 0.0)) return false;
        for (size_t i = 0; i < n; i++) {
            CPoly t, r;
            if (!cpoly_from(e->data.function.args[i], v, &t, depth + 1)) { cpoly_free(out); return false; }
            if (plus) {
                int64_t d = t.deg > out->deg ? t.deg : out->deg;
                r.deg = d;
                r.c = calloc((size_t)(d + 1) * 2, sizeof(double));
                if (!r.c) { cpoly_free(&t); cpoly_free(out); return false; }
                for (int64_t k = 0; k <= out->deg; k++) { r.c[2*k] += out->c[2*k]; r.c[2*k+1] += out->c[2*k+1]; }
                for (int64_t k = 0; k <= t.deg; k++)    { r.c[2*k] += t.c[2*k];    r.c[2*k+1] += t.c[2*k+1]; }
            } else if (!cpoly_mul(out, &t, &r)) {
                cpoly_free(&t); cpoly_free(out); return false;
            }
            cpoly_free(&t); cpoly_free(out);
            *out = r;
        }
        return true;
    }
    if (h == SYM_Power && n == 2 && e->data.function.args[1]->type == EXPR_INTEGER) {
        int64_t k = e->data.function.args[1]->data.integer;
        if (k < 0 || k > 256) return false;
        CPoly b;
        if (!cpoly_from(e->data.function.args[0], v, &b, depth + 1)) return false;
        if (!cpoly_const(out, 1.0, 0.0)) { cpoly_free(&b); return false; }
        for (int64_t i = 0; i < k; i++) {
            CPoly r;
            if (!cpoly_mul(out, &b, &r)) { cpoly_free(&b); cpoly_free(out); return false; }
            cpoly_free(out);
            *out = r;
        }
        cpoly_free(&b);
        return true;
    }
    return false;
}

/* Drop leading zero coefficients (an exact zero only). */
static void cpoly_trim(CPoly* p) {
    while (p->deg > 0 && p->c[2*p->deg] == 0.0 && p->c[2*p->deg+1] == 0.0) p->deg--;
}

/* A product of factors: constant * prod f_i^m_i. */
typedef struct { CPoly* f; int64_t* m; int64_t n; double cr, ci; } Factors;

static void factors_free(Factors* F) {
    for (int64_t i = 0; i < F->n; i++) cpoly_free(&F->f[i]);
    free(F->f); free(F->m);
    memset(F, 0, sizeof *F);
}

static bool factors_push(Factors* F, CPoly p, int64_t m) {
    CPoly* nf = realloc(F->f, (size_t)(F->n + 1) * sizeof(CPoly));
    if (!nf) return false;
    F->f = nf;
    int64_t* nm = realloc(F->m, (size_t)(F->n + 1) * sizeof(int64_t));
    if (!nm) return false;
    F->m = nm;
    F->f[F->n] = p; F->m[F->n] = m; F->n++;
    return true;
}

/* Fold a factor into F: a constant multiplies, a polynomial of degree >= 1 is
 * kept (with its multiplicity). */
static bool factors_add(Factors* F, const Expr* e, const char* v) {
    const Expr* base = e;
    int64_t m = 1;
    if (head_is(e, "Power") && e->data.function.arg_count == 2 &&
        e->data.function.args[1]->type == EXPR_INTEGER && e->data.function.args[1]->data.integer >= 1) {
        base = e->data.function.args[0];
        m = e->data.function.args[1]->data.integer;
    }
    CPoly p;
    if (!cpoly_from(base, v, &p, 0)) return false;
    cpoly_trim(&p);
    if (p.deg == 0) {
        double r = p.c[0], i = p.c[1];
        for (int64_t k = 0; k < m; k++) {
            double t = F->cr * r - F->ci * i;
            F->ci = F->cr * i + F->ci * r;
            F->cr = t;
        }
        cpoly_free(&p);
        return true;
    }
    if (!factors_push(F, p, m)) { cpoly_free(&p); return false; }
    return true;
}

static bool factors_of(const Expr* e, const char* v, Factors* F) {
    memset(F, 0, sizeof *F);
    F->cr = 1.0; F->ci = 0.0;
    bool ok = true;
    if (head_is(e, "Times")) {
        for (size_t i = 0; ok && i < e->data.function.arg_count; i++)
            ok = factors_add(F, e->data.function.args[i], v);
    } else {
        ok = factors_add(F, e, v);
    }
    if (!ok) factors_free(F);
    return ok;
}

/* The roots of one factor, appended to (r, nr): closed form at degrees 1 and
 * 2, the companion matrix above. False for a complex factor of degree > 2. */
static bool factor_roots(const CPoly* p, double* r, int64_t* nr) {
    const double* c = p->c;
    if (p->deg == 1) {
        /* -c0 / c1, complex */
        double ar = c[0], ai = c[1], br = c[2], bi = c[3], d = br * br + bi * bi;
        r[2 * *nr] = -(ar * br + ai * bi) / d;
        r[2 * *nr + 1] = -(ai * br - ar * bi) / d;
        (*nr)++;
        return true;
    }
    bool real = true;
    for (int64_t k = 0; k <= p->deg; k++) if (c[2*k+1] != 0.0) real = false;
    if (p->deg == 2 && real) {
        /* a z^2 + b z + c0, without cancellation: q = -(b + sgn(b) sqrt(D))/2 */
        double a = c[4], b = c[2], c0 = c[0];
        double D = b * b - 4.0 * a * c0;
        if (D >= 0.0) {
            double q = -0.5 * (b + (b >= 0.0 ? 1.0 : -1.0) * sqrt(D));
            double x1 = q / a, x2 = (q != 0.0) ? c0 / q : -b / a - x1;
            r[2 * *nr] = x1; r[2 * *nr + 1] = 0.0; (*nr)++;
            r[2 * *nr] = x2; r[2 * *nr + 1] = 0.0; (*nr)++;
        } else {
            double re = -b / (2.0 * a), im = sqrt(-D) / (2.0 * fabs(a));
            r[2 * *nr] = re; r[2 * *nr + 1] = -im; (*nr)++;
            r[2 * *nr] = re; r[2 * *nr + 1] = im;  (*nr)++;
        }
        return true;
    }
    if (!real) return false;
    double* desc = malloc((size_t)(p->deg + 1) * sizeof(double));
    if (!desc) return false;
    for (int64_t k = 0; k <= p->deg; k++) desc[k] = c[2 * (p->deg - k)];
    int64_t got = sig_poly_roots(desc, p->deg, r + 2 * *nr);
    free(desc);
    if (got != p->deg) return false;
    *nr += got;
    return true;
}

/* Roots and leading-coefficient product of a factor list. */
static bool factors_roots(const Factors* F, double** roots, int64_t* nroots, double* lr, double* li) {
    int64_t tot = 0;
    for (int64_t i = 0; i < F->n; i++) tot += F->f[i].deg * F->m[i];
    double* r = malloc((size_t)(tot > 0 ? tot : 1) * 2 * sizeof(double));
    if (!r) return false;
    int64_t nr = 0;
    double gr = F->cr, gi = F->ci;
    for (int64_t i = 0; i < F->n; i++) {
        int64_t start = nr;
        if (!factor_roots(&F->f[i], r, &nr)) { free(r); return false; }
        int64_t cnt = nr - start;
        for (int64_t rep = 1; rep < F->m[i]; rep++) {
            memcpy(r + 2 * nr, r + 2 * start, (size_t)cnt * 2 * sizeof(double));
            nr += cnt;
        }
        double ar = F->f[i].c[2 * F->f[i].deg], ai = F->f[i].c[2 * F->f[i].deg + 1];
        for (int64_t rep = 0; rep < F->m[i]; rep++) {
            double t = gr * ar - gi * ai;
            gi = gr * ai + gi * ar;
            gr = t;
        }
    }
    *roots = r; *nroots = nr; *lr = gr; *li = gi;
    return true;
}

/* The expanded coefficients of a factor list, descending and REAL (false when
 * an imaginary part survives). */
static bool factors_coeffs(const Factors* F, double** out, int64_t* n) {
    CPoly acc;
    if (!cpoly_const(&acc, F->cr, F->ci)) return false;
    for (int64_t i = 0; i < F->n; i++)
        for (int64_t rep = 0; rep < F->m[i]; rep++) {
            CPoly t;
            if (!cpoly_mul(&acc, &F->f[i], &t)) { cpoly_free(&acc); return false; }
            cpoly_free(&acc);
            acc = t;
        }
    for (int64_t k = 0; k <= acc.deg; k++)
        if (acc.c[2*k+1] != 0.0) { cpoly_free(&acc); return false; }
    double* d = malloc((size_t)(acc.deg + 1) * sizeof(double));
    if (!d) { cpoly_free(&acc); return false; }
    for (int64_t k = 0; k <= acc.deg; k++) d[k] = acc.c[2 * (acc.deg - k)];
    *out = d; *n = acc.deg + 1;
    cpoly_free(&acc);
    return true;
}

/* The sampling period from a model's options: 0 for continuous time; false
 * when it is not a positive machine number. */
static bool model_tau(const Expr* sys, size_t from, double* tau) {
    *tau = 0.0;
    for (size_t i = from; i < sys->data.function.arg_count; i++) {
        const Expr* o = sys->data.function.args[i];
        if (!head_is(o, "Rule") || o->data.function.arg_count != 2) continue;
        const Expr* k = o->data.function.args[0];
        if (k->type != EXPR_SYMBOL || strcmp(k->data.symbol.name, "SamplingPeriod") != 0) continue;
        const Expr* v = o->data.function.args[1];
        if (v->type == EXPR_SYMBOL && v->data.symbol.name == SYM_None) { *tau = 0.0; return true; }
        double im;
        return num_value(v, tau, &im) && im == 0.0 && *tau > 0.0;
    }
    return true;
}

/* A SISO transfer-function model with machine coefficients, as factor lists
 * of its numerator and denominator (normal form), or as zeros, poles and gain
 * (the "ZeroPoleGain" form: then *zpk_form and F holds nothing). */
typedef struct {
    bool zpk_form;
    Factors num, den;
    double *z, *p; int64_t nz, np; double kr, ki;   /* the zpk form */
    double tau;
    const char* var;
} NumModel;

static void nummodel_free(NumModel* m) {
    factors_free(&m->num); factors_free(&m->den);
    free(m->z); free(m->p);
    memset(m, 0, sizeof *m);
}

/* A list of machine numbers, interleaved complex. */
static bool num_list(const Expr* l, double** out, int64_t* n) {
    if (!head_is(l, "List")) return false;
    size_t k = l->data.function.arg_count;
    double* d = malloc((k ? k : 1) * 2 * sizeof(double));
    if (!d) return false;
    for (size_t i = 0; i < k; i++)
        if (!num_value(l->data.function.args[i], &d[2*i], &d[2*i+1])) { free(d); return false; }
    *out = d; *n = (int64_t)k;
    return true;
}

/* The 1 x 1 entry of a matrix {{e}}. */
static const Expr* entry11(const Expr* m) {
    if (!head_is(m, "List") || m->data.function.arg_count != 1) return NULL;
    const Expr* r = m->data.function.args[0];
    if (!head_is(r, "List") || r->data.function.arg_count != 1) return NULL;
    return r->data.function.args[0];
}

static bool num_model(const Expr* sys, NumModel* m) {
    memset(m, 0, sizeof *m);
    if (!head_is(sys, "TransferFunctionModel") || sys->data.function.arg_count < 2) return false;
    const Expr* f = sys->data.function.args[0];
    const Expr* v = sys->data.function.args[1];
    if (v->type != EXPR_SYMBOL || !head_is(f, "List")) return false;
    m->var = v->data.symbol.name;
    size_t optfrom = 2;
    if (sys->data.function.arg_count >= 3 && sys->data.function.args[2]->type == EXPR_STRING) {
        if (strcmp(sys->data.function.args[2]->data.string, "ZeroPoleGain") != 0) return false;
        optfrom = 3;
        if (f->data.function.arg_count != 3) return false;
        const Expr* zl = entry11(f->data.function.args[0]);
        const Expr* pl = entry11(f->data.function.args[1]);
        const Expr* kl = entry11(f->data.function.args[2]);
        if (!zl || !pl || !kl) return false;
        m->zpk_form = true;
        if (!num_list(zl, &m->z, &m->nz) || !num_list(pl, &m->p, &m->np) ||
            !num_value(kl, &m->kr, &m->ki)) { nummodel_free(m); return false; }
    } else {
        if (f->data.function.arg_count != 2) return false;
        const Expr* ne = entry11(f->data.function.args[0]);
        const Expr* de = f->data.function.args[1];
        if (head_is(de, "List")) de = entry11(de);
        if (!ne || !de) return false;
        if (!factors_of(ne, m->var, &m->num)) return false;
        if (!factors_of(de, m->var, &m->den)) { factors_free(&m->num); return false; }
    }
    if (!model_tau(sys, optfrom, &m->tau)) { nummodel_free(m); return false; }
    return true;
}

/* Zeros, poles and the gain of a machine model; the gain is real (false
 * otherwise). Roots per factor, so a repeated root stays exact. */
static bool num_zpk(const NumModel* m, SigZPK* out, double* gain_im) {
    memset(out, 0, sizeof *out);
    if (m->zpk_form) {
        out->nz = m->nz; out->np = m->np;
        out->z = malloc((size_t)(m->nz ? m->nz : 1) * 2 * sizeof(double));
        out->p = malloc((size_t)(m->np ? m->np : 1) * 2 * sizeof(double));
        if (!out->z || !out->p) { sig_zpk_free(out); return false; }
        memcpy(out->z, m->z, (size_t)m->nz * 2 * sizeof(double));
        memcpy(out->p, m->p, (size_t)m->np * 2 * sizeof(double));
        out->k = m->kr; *gain_im = m->ki;
        return true;
    }
    double nr, ni, dr, di;
    if (!factors_roots(&m->num, &out->z, &out->nz, &nr, &ni)) return false;
    if (!factors_roots(&m->den, &out->p, &out->np, &dr, &di)) { sig_zpk_free(out); return false; }
    double d = dr * dr + di * di;
    if (d == 0.0) { sig_zpk_free(out); return false; }
    out->k = (nr * dr + ni * di) / d;
    *gain_im = (ni * dr - nr * di) / d;
    return true;
}

/* The machine coefficients of a SISO transfer-function model, without the
 * package; false sends the caller to the package's path. */
static bool num_coeffs(const Expr* sys, double** b, int64_t* nb, double** a, int64_t* na, double* tau) {
    NumModel m;
    if (!num_model(sys, &m)) return false;
    bool ok;
    if (m.zpk_form) {
        if (m.ki != 0.0) { nummodel_free(&m); return false; }
        *b = malloc((size_t)(m.nz + 1) * sizeof(double));
        *a = malloc((size_t)(m.np + 1) * sizeof(double));
        ok = *b && *a && sig_poly_from_roots(m.z, m.nz, *b) && sig_poly_from_roots(m.p, m.np, *a);
        if (ok) {
            for (int64_t k = 0; k <= m.nz; k++) (*b)[k] *= m.kr;
            *nb = m.nz + 1; *na = m.np + 1;
        }
    } else {
        *b = *a = NULL;
        ok = factors_coeffs(&m.num, b, nb) && factors_coeffs(&m.den, a, na);
    }
    ok = ok && *na > 0 && (*a)[0] != 0.0;
    if (!ok) { free(*b); free(*a); *b = *a = NULL; }
    *tau = m.tau;
    nummodel_free(&m);
    return ok;
}

/* Whether an expression holds an inexact number (the C path is for machine
 * models: an exact model keeps the package's exact answers). */
static bool has_real(const Expr* e) {
    if (e->type == EXPR_REAL) return true;
    if (e->type != EXPR_FUNCTION) return false;
    for (size_t i = 0; i < e->data.function.arg_count; i++)
        if (has_real(e->data.function.args[i])) return true;
    return false;
}

/* Whether a model carries options other than SamplingPeriod. */
static bool other_options(const Expr* sys, size_t from) {
    for (size_t i = from; i < sys->data.function.arg_count; i++) {
        const Expr* o = sys->data.function.args[i];
        if (!head_is(o, "Rule") || o->data.function.arg_count != 2) return true;
        const Expr* k = o->data.function.args[0];
        if (k->type != EXPR_SYMBOL || strcmp(k->data.symbol.name, "SamplingPeriod") != 0) return true;
    }
    return false;
}

static Expr* real_poly_expr(const double* c, int deg, const char* v) {
    /* c ascending, monic in the top coefficient */
    Expr* var = expr_new_symbol(v);
    if (deg == 1) {
        if (c[0] == 0.0) return var;
        return expr_new_function(expr_new_symbol(SYM_Plus), (Expr*[]){ expr_new_real(c[0]), var }, 2);
    }
    Expr* sq = expr_new_function(expr_new_symbol(SYM_Power), (Expr*[]){ var, expr_new_integer(2) }, 2);
    Expr* lin = expr_new_function(expr_new_symbol(SYM_Times),
                    (Expr*[]){ expr_new_real(c[1]), expr_new_symbol(v) }, 2);
    return expr_new_function(expr_new_symbol(SYM_Plus), (Expr*[]){ expr_new_real(c[0]), lin, sq }, 3);
}

/* The product of the real factors of a conjugate-closed root list: (v - r)
 * for a real root, v^2 - 2 Re(p) v + |p|^2 for a pair, equal factors as a
 * power. NULL when a complex root has no conjugate partner. */
static Expr* roots_product_expr(const double* r, int64_t n, const char* v) {
    double (*fc)[3] = malloc((size_t)(n ? n : 1) * sizeof *fc);
    int* fd = malloc((size_t)(n ? n : 1) * sizeof(int));
    char* used = calloc((size_t)(n ? n : 1), 1);
    if (!fc || !fd || !used) { free(fc); free(fd); free(used); return NULL; }
    int64_t nf = 0;
    bool ok = true;
    for (int64_t i = 0; i < n && ok; i++) {
        if (used[i]) continue;
        used[i] = 1;
        double re = r[2*i], im = r[2*i+1];
        if (im == 0.0) { fc[nf][0] = -re; fc[nf][1] = 1.0; fd[nf] = 1; nf++; continue; }
        int64_t best = -1;
        double bd = INFINITY, tol = 1e-9 * fmax(1.0, hypot(re, im));
        for (int64_t j = i + 1; j < n; j++) {
            if (used[j]) continue;
            double d = hypot(r[2*j] - re, r[2*j+1] + im);
            if (d < bd) { bd = d; best = j; }
        }
        if (best < 0 || bd > tol) { ok = false; break; }
        used[best] = 1;
        double pr = 0.5 * (re + r[2*best]), pi = 0.5 * (fabs(im) + fabs(r[2*best+1]));
        fc[nf][0] = pr * pr + pi * pi; fc[nf][1] = -2.0 * pr; fc[nf][2] = 1.0; fd[nf] = 2; nf++;
    }
    Expr* prod = NULL;
    if (ok) {
        Expr** items = malloc((size_t)(nf ? nf : 1) * sizeof(Expr*));
        int64_t ni = 0;
        char* done = calloc((size_t)(nf ? nf : 1), 1);
        for (int64_t i = 0; i < nf; i++) {
            if (done[i]) continue;
            int64_t mult = 1;
            for (int64_t j = i + 1; j < nf; j++)
                if (!done[j] && fd[j] == fd[i] && fc[j][0] == fc[i][0] && fc[j][1] == fc[i][1]) {
                    done[j] = 1; mult++;
                }
            Expr* f = real_poly_expr(fc[i], fd[i], v);
            if (mult > 1)
                f = expr_new_function(expr_new_symbol(SYM_Power), (Expr*[]){ f, expr_new_integer(mult) }, 2);
            items[ni++] = f;
        }
        free(done);
        prod = ni == 0 ? expr_new_integer(1)
             : ni == 1 ? items[0]
             : expr_new_function(expr_new_symbol(SYM_Times), items, (size_t)ni);
        free(items);
    }
    free(fc); free(fd); free(used);
    return prod;
}

/* TransferFunctionModel[{{{k prod(v - z)}}, prod(v - p)}, v, SamplingPeriod -> tau]
 * in factored form, as the design heads write their models. */
static Expr* zpk_model_expr(const SigZPK* f, const char* v, const Expr* tau) {
    Expr* nf = roots_product_expr(f->z, f->nz, v);
    Expr* df = roots_product_expr(f->p, f->np, v);
    if (!nf || !df) { expr_free(nf); expr_free(df); return NULL; }
    Expr* num = expr_new_function(expr_new_symbol(SYM_Times), (Expr*[]){ expr_new_real(f->k), nf }, 2);
    Expr* nm = expr_new_function(expr_new_symbol(SYM_List), (Expr*[]){
        expr_new_function(expr_new_symbol(SYM_List), (Expr*[]){ num }, 1) }, 1);
    Expr* pair = expr_new_function(expr_new_symbol(SYM_List), (Expr*[]){ nm, df }, 2);
    Expr* rule = expr_new_function(expr_new_symbol(SYM_Rule), (Expr*[]){
        expr_new_symbol("SamplingPeriod"), expr_copy((Expr*)tau) }, 2);
    return expr_new_function(expr_new_symbol("TransferFunctionModel"),
                             (Expr*[]){ pair, expr_new_symbol(v), rule }, 3);
}

/* ToDiscreteTimeModel by the bilinear transform on a machine model, in
 * zero-pole-gain arithmetic (scipy bilinear_zpk), answered in factored form.
 * NULL: not this case (the package answers). */
static Expr* num_to_discrete(const Expr* sys, const Expr* tau_e, const Expr* zvar, const Expr* method) {
    /* "BilinearTransform" (or Automatic), or {"BilinearTransform",
     * "CriticalFrequency" -> w}: s = (w / Tan[w tau/2]) (z - 1)/(z + 1), the
     * prewarped rule, is the bilinear transform at 2 fs = w / tan(w tau/2) */
    double wc = 0.0;
    bool plain = (method->type == EXPR_SYMBOL && method->data.symbol.name == SYM_Automatic) ||
                 (method->type == EXPR_STRING && strcmp(method->data.string, "BilinearTransform") == 0);
    if (!plain) {
        if (!head_is(method, "List") || method->data.function.arg_count != 2) return NULL;
        const Expr* nm = method->data.function.args[0];
        const Expr* ru = method->data.function.args[1];
        double im0;
        if (nm->type != EXPR_STRING || strcmp(nm->data.string, "BilinearTransform") != 0 ||
            !head_is(ru, "Rule") || ru->data.function.arg_count != 2 ||
            ru->data.function.args[0]->type != EXPR_STRING ||
            strcmp(ru->data.function.args[0]->data.string, "CriticalFrequency") != 0 ||
            !num_value(ru->data.function.args[1], &wc, &im0) || im0 != 0.0 || !(wc > 0.0))
            return NULL;
    }
    if (zvar->type != EXPR_SYMBOL || !has_real(sys)) return NULL;
    double tau, im;
    if (!num_value(tau_e, &tau, &im) || im != 0.0 || !(tau > 0.0)) return NULL;
    double fs = plain ? 1.0 / tau : wc / (2.0 * tan(wc * tau / 2.0));
    if (!(fs > 0.0) || !isfinite(fs)) return NULL;
    NumModel m;
    if (!num_model(sys, &m)) return NULL;
    size_t optfrom = m.zpk_form ? 3 : 2;
    Expr* r = NULL;
    SigZPK f;
    double gi;
    if (m.tau == 0.0 && !other_options(sys, optfrom) && num_zpk(&m, &f, &gi)) {
        if (gi == 0.0 && sig_bilinear_zpk(&f, fs))
            r = zpk_model_expr(&f, zvar->data.symbol.name, tau_e);
        sig_zpk_free(&f);
    }
    nummodel_free(&m);
    return r;
}



/* SignalLTI`prog[args (copied)]; NULL for $Failed or a call left unevaluated. */
static Expr* lti_call(const char* prog, Expr* const* args, size_t n) {
    if (!lti_ensure()) return NULL;
    char head[64];
    snprintf(head, sizeof head, "SignalLTI`%s", prog);
    Expr** a = malloc(sizeof(Expr*) * (n ? n : 1));
    for (size_t i = 0; i < n; i++) a[i] = expr_copy(args[i]);
    Expr* call = expr_new_function(expr_new_symbol(head), a, n);
    free(a);
    mth_msg_suppress_push();
    Expr* r = evaluate(call);
    mth_msg_suppress_pop();
    expr_free(call);
    if ((r->type == EXPR_SYMBOL && r->data.symbol.name == SYM_DollarFailed) || head_is(r, head)) {
        expr_free(r);
        return NULL;
    }
    return r;
}

/* ---- the model heads -------------------------------------------------------- */

static bool is_list_n(const Expr* e, size_t n) {
    return head_is(e, SYM_List) && e->data.function.arg_count == n;
}

/* {num matrix, den}: the normal form a rational input is put in. */
static bool tf_is_normal(Expr* res) {
    size_t argc = res->data.function.arg_count;
    if (argc < 2) return false;
    const Expr* f = res->data.function.args[0];
    if (argc >= 3 && res->data.function.args[2]->type == EXPR_STRING) return true;   /* "ZeroPoleGain" */
    if (!is_list_n(f, 2)) return false;
    const Expr* num = f->data.function.args[0];
    if (!head_is(num, SYM_List) || num->data.function.arg_count == 0) return false;
    for (size_t i = 0; i < num->data.function.arg_count; i++)
        if (!head_is(num->data.function.args[i], SYM_List)) return false;
    return true;
}

static Expr* normalise(Expr* res, const char* prog) {
    Expr* r = lti_call(prog, res->data.function.args, res->data.function.arg_count);
    if (r && expr_eq(r, res)) { expr_free(r); return NULL; }
    return r;
}

Expr* builtin_transfer_function_model(Expr* res) {
    size_t argc = res->data.function.arg_count;
    if (argc < 1 || !lti_ensure()) return NULL;
    if (argc == 1) {
        if (sig_is_sos(res->data.function.args[0])) return sig_sos_to_tf(res->data.function.args[0]);
        return head_is(res->data.function.args[0], "StateSpaceModel") ? normalise(res, "TFNormal") : NULL;
    }
    if (tf_is_normal(res)) return NULL;
    if (res->data.function.args[1]->type != EXPR_SYMBOL) return NULL;
    return normalise(res, "TFNormal");
}

Expr* builtin_state_space_model(Expr* res) {
    size_t argc = res->data.function.arg_count;
    if (argc < 1 || !lti_ensure()) return NULL;
    const Expr* f = res->data.function.args[0];
    if (is_list_n(f, 4)) return NULL;
    if (!is_list_n(f, 3) && !head_is(f, "TransferFunctionModel")) return NULL;
    return normalise(res, "SSNormal");
}

static Expr* roots_list(const double* r, int64_t n) {
    Expr* l = expr_new_function(expr_new_symbol(SYM_List), NULL, (size_t)n);
    for (int64_t i = 0; i < n; i++) l->data.function.args[i] = sig_box(r[2*i], r[2*i+1], r[2*i+1] != 0.0);
    return l;
}

static Expr* model_query(Expr* res, const char* prog) {
    if (res->data.function.arg_count != 1 || !is_model(res->data.function.args[0])) return NULL;
    const Expr* sys = res->data.function.args[0];
    /* a machine SISO transfer function: zeros and poles factor by factor, in C
     * (an exact model keeps the package's exact roots) */
    if (has_real(sys)) {
        NumModel m;
        if (num_model(sys, &m)) {
            SigZPK f;
            double gi;
            Expr* r = NULL;
            if (num_zpk(&m, &f, &gi)) {
                if (strcmp(prog, "ZeroPoleGain") == 0) {
                    r = expr_new_function(expr_new_symbol(SYM_List), (Expr*[]){
                        roots_list(f.z, f.nz), roots_list(f.p, f.np), sig_box(f.k, gi, gi != 0.0) }, 3);
                } else {
                    bool poles = strcmp(prog, "Poles") == 0;
                    Expr* l = poles ? roots_list(f.p, f.np) : roots_list(f.z, f.nz);
                    r = expr_new_function(expr_new_symbol(SYM_List), (Expr*[]){
                        expr_new_function(expr_new_symbol(SYM_List), (Expr*[]){ l }, 1) }, 1);
                }
                sig_zpk_free(&f);
            }
            nummodel_free(&m);
            if (r) return r;
        }
    }
    return lti_call(prog, res->data.function.args, 1);
}

Expr* builtin_transfer_function_poles(Expr* res) { return model_query(res, "Poles"); }
Expr* builtin_transfer_function_zeros(Expr* res) { return model_query(res, "Zeros"); }
Expr* builtin_zero_pole_gain(Expr* res)          { return model_query(res, "ZeroPoleGain"); }

/* The Method option's value (Automatic when absent); false on a bad option. */
static bool method_of(Expr* res, const char* head, size_t* argc, Expr** out) {
    const Expr* m = NULL;
    const OptEntry ents[1] = { { "Method", &m, NULL } };
    if (!options_extract(res, head, ents, 1, argc)) return false;
    *out = m ? expr_copy((Expr*)m) : expr_new_symbol(SYM_Automatic);
    return true;
}

static Expr* formal(const char* spelling) {
    return parse_expression(spelling);
}

Expr* builtin_to_discrete_time_model(Expr* res) {
    size_t argc = res->data.function.arg_count;
    Expr* method = NULL;
    if (!method_of(res, "ToDiscreteTimeModel", &argc, &method)) return NULL;
    if ((argc != 2 && argc != 3) || !is_model(res->data.function.args[0])
        || (argc == 3 && res->data.function.args[2]->type != EXPR_SYMBOL)) {
        expr_free(method);
        return NULL;
    }
    Expr* z = argc == 3 ? expr_copy(res->data.function.args[2]) : formal("\\[FormalZ]");
    Expr* fast = num_to_discrete(res->data.function.args[0], res->data.function.args[1], z, method);
    if (fast) { expr_free(z); expr_free(method); return fast; }
    Expr* a[4] = { res->data.function.args[0], res->data.function.args[1], z, method };
    Expr* r = lti_call("ToDiscrete", a, 4);
    expr_free(z);
    expr_free(method);
    return r;
}

Expr* builtin_to_continuous_time_model(Expr* res) {
    size_t argc = res->data.function.arg_count;
    Expr* method = NULL;
    if (!method_of(res, "ToContinuousTimeModel", &argc, &method)) return NULL;
    if ((argc != 1 && argc != 2) || !is_model(res->data.function.args[0])
        || (argc == 2 && res->data.function.args[1]->type != EXPR_SYMBOL)) {
        expr_free(method);
        return NULL;
    }
    Expr* s = argc == 2 ? expr_copy(res->data.function.args[1]) : formal("\\[FormalS]");
    Expr* a[3] = { res->data.function.args[0], s, method };
    Expr* r = lti_call("ToContinuous", a, 3);
    expr_free(s);
    expr_free(method);
    return r;
}

/* ---- machine coefficients ------------------------------------------------------ */

/* A SISO model's numerator and denominator coefficients (descending powers,
 * real) and its sampling period (0 for continuous time). False when the model
 * is MIMO, symbolic or complex. */
typedef struct { double* b; int64_t nb; double* a; int64_t na; double tau; } LtiCoef;

static void lti_coef_free(LtiCoef* c) { free(c->b); free(c->a); c->b = c->a = NULL; }

static bool lti_coef(const Expr* sys, LtiCoef* c) {
    memset(c, 0, sizeof *c);
    if (!is_model(sys)) return false;
    /* a SISO transfer function with machine coefficients: read in C */
    if (num_coeffs(sys, &c->b, &c->nb, &c->a, &c->na, &c->tau)) return true;
    Expr* arg = (Expr*)sys;
    Expr* r = lti_call("Coefficients", &arg, 1);
    if (!r) return false;
    /* two equal-length lists arrive packed as one 2 x n array */
    Expr* owned = NULL;
    const Expr* v = sig_list_view(r, &owned);
    bool ok = is_list_n(v, 2)
        && sig_vector_real(v->data.function.args[0], &c->b, &c->nb)
        && sig_vector_real(v->data.function.args[1], &c->a, &c->na)
        && c->na > 0 && c->nb > 0 && c->a[0] != 0.0;
    expr_free(owned);
    expr_free(r);
    if (!ok) { lti_coef_free(c); return false; }
    Expr* t = lti_call("IsDiscrete", &arg, 1);
    if (!t) { lti_coef_free(c); return false; }
    if (t->type == EXPR_SYMBOL && t->data.symbol.name == SYM_None) c->tau = 0.0;
    else if (!sig_scalar_real(t, &c->tau) || !(c->tau > 0.0)) ok = false;
    expr_free(t);
    if (!ok) lti_coef_free(c);
    return ok;
}

/* Second-order sections of a machine discrete-time transfer function, from its
 * factor-wise zeros and poles (scipy zpk2sos); false: not this case. */
bool sig_lti_num_sos(const Expr* sys, double** sos, int64_t* ns, double* tau) {
    NumModel m;
    if (!num_model(sys, &m)) return false;
    bool ok = false;
    *tau = m.tau;
    if (m.tau > 0.0) {
        SigZPK f;
        double gi;
        if (num_zpk(&m, &f, &gi)) {
            ok = gi == 0.0 && sig_zpk2sos(&f, sos, ns);
            sig_zpk_free(&f);
        }
    }
    nummodel_free(&m);
    return ok;
}

bool sig_lti_coefficients(const Expr* sys, double** b, int64_t* nb, double** a, int64_t* na, double* tau) {
    LtiCoef c;
    if (!lti_coef(sys, &c)) return false;
    *b = c.b; *nb = c.nb; *a = c.a; *na = c.na; *tau = c.tau;
    return true;
}

/* The coefficient pair {a, b} that RecurrenceFilter takes, in powers of
 * z^-1: both descending lists left-padded to one length. NULL (no message)
 * for a model that is not a SISO discrete-time model with machine
 * coefficients. */
Expr* sig_lti_filter_pair(const Expr* model) {
    LtiCoef c;
    if (!lti_coef(model, &c)) return NULL;
    if (c.tau == 0.0) { lti_coef_free(&c); return NULL; }
    int64_t L = c.na > c.nb ? c.na : c.nb;
    double* a = calloc((size_t)L, sizeof(double));
    double* b = calloc((size_t)L, sizeof(double));
    memcpy(a + (L - c.na), c.a, (size_t)c.na * sizeof(double));
    memcpy(b + (L - c.nb), c.b, (size_t)c.nb * sizeof(double));
    lti_coef_free(&c);
    /* a leading run of zeros in a (an improper model) has no causal filter */
    if (a[0] == 0.0) { free(a); free(b); return NULL; }
    Expr* ea = sig_emit_vec(NULL, L, a, false);
    Expr* eb = sig_emit_vec(NULL, L, b, false);
    return expr_new_function(expr_new_symbol(SYM_List), (Expr*[]){ ea, eb }, 2);
}

/* ---- FrequencyResponse, GroupDelay ------------------------------------------------- */

/* The frequencies: a list, or n points on [0, pi/tau) for a discrete model. */
static bool lti_freqs(const Expr* w, const LtiCoef* c, double** om, int64_t* n) {
    int64_t k;
    if (sig_scalar_int(w, &k)) {
        if (k < 1 || c->tau == 0.0) return false;
        *om = malloc((size_t)k * sizeof(double));
        for (int64_t i = 0; i < k; i++) (*om)[i] = M_PI * (double)i / ((double)k * c->tau);
        *n = k;
        return true;
    }
    SigBuf wb;
    if (!sig_buf_ingest(w, SIG_RANK1, &wb)) return false;
    *n = wb.n;
    *om = malloc((size_t)(wb.n ? wb.n : 1) * sizeof(double));
    memcpy(*om, wb.data, (size_t)wb.n * sizeof(double));
    sig_buf_free(&wb);
    return true;
}

/* The evaluation point for frequency w: I w, or E^(I w tau). */
static void lti_point(const LtiCoef* c, double w, double* zr, double* zi) {
    if (c->tau == 0.0) { *zr = 0.0; *zi = w; }
    else { *zr = cos(w * c->tau); *zi = sin(w * c->tau); }
}

static void cdiv(double ar, double ai, double br, double bi, double* r, double* i) {
    double d = br * br + bi * bi;
    *r = (ar * br + ai * bi) / d;
    *i = (ai * br - ar * bi) / d;
}

/* P'(z)/P(z) for descending coefficients, with P' given (dp, n - 1 terms:
 * the derivative is formed once per call, not once per frequency). */
static void log_deriv(const double* p, const double* dp, int64_t n, double zr, double zi,
                      double* r, double* i) {
    double vr, vi, dr = 0.0, di = 0.0;
    sig_poly_eval(p, n - 1, zr, zi, &vr, &vi);
    if (n > 1) sig_poly_eval(dp, n - 2, zr, zi, &dr, &di);
    cdiv(dr, di, vr, vi, r, i);
}

/* The derivative of a descending polynomial of n coefficients (n - 1 out). */
static double* poly_deriv(const double* p, int64_t n) {
    double* d = malloc((size_t)(n > 1 ? n - 1 : 1) * sizeof(double));
    if (d) for (int64_t k = 0; k < n - 1; k++) d[k] = p[k] * (double)(n - 1 - k);
    return d;
}

static Expr* freq_head(Expr* res, bool delay) {
    if (res->data.function.arg_count != 2) return NULL;
    const Expr* sys = res->data.function.args[0];
    /* the response as a product of sections: one for a transfer function, one
     * per biquad for SecondOrderSections (scipy sosfreqz: no expansion) */
    LtiCoef c;
    double* sos = NULL;
    int64_t nsec = 0;
    if (sig_is_sos(sys)) {
        if (!sig_sos_parse(sys, &sos, &nsec, &c.tau)) return NULL;
        if (c.tau <= 0.0) c.tau = 1.0;
        c.b = c.a = NULL;
    } else {
        if (!is_model(sys) || !lti_coef(sys, &c)) return NULL;
        nsec = 1;
    }
    double* om = NULL;
    int64_t n = 0;
    const Expr* w = res->data.function.args[1];
    if (!lti_freqs(w, &c, &om, &n)) { lti_coef_free(&c); free(sos); return NULL; }
    double* out = malloc((size_t)(n ? n : 1) * (delay ? 1 : 2) * sizeof(double));
    /* the sections' derivative polynomials, once (group delay only) */
    double** dbs = NULL;
    double** das = NULL;
    if (delay) {
        dbs = calloc((size_t)(nsec ? nsec : 1), sizeof(double*));
        das = calloc((size_t)(nsec ? nsec : 1), sizeof(double*));
        for (int64_t s = 0; s < nsec; s++) {
            dbs[s] = poly_deriv(sos ? sos + 6 * s : c.b, sos ? 3 : c.nb);
            das[s] = poly_deriv(sos ? sos + 6 * s + 3 : c.a, sos ? 3 : c.na);
        }
    }
    for (int64_t k = 0; k < n; k++) {
        double zr, zi;
        lti_point(&c, om[k], &zr, &zi);
        double hr = 1.0, hi = 0.0, gr = 0.0, gi = 0.0;
        for (int64_t s = 0; s < nsec; s++) {
            const double* b = sos ? sos + 6 * s : c.b;
            const double* a = sos ? sos + 6 * s + 3 : c.a;
            int64_t nb = sos ? 3 : c.nb, na = sos ? 3 : c.na;
            if (!delay) {
                double br, bi, ar, ai, qr, qi;
                sig_poly_eval(b, nb - 1, zr, zi, &br, &bi);
                sig_poly_eval(a, na - 1, zr, zi, &ar, &ai);
                cdiv(br, bi, ar, ai, &qr, &qi);
                double t = hr * qr - hi * qi;
                hi = hr * qi + hi * qr;
                hr = t;
            } else {
                /* d/dw log H = (B'/B - A'/A) dz/dw */
                double lbr, lbi, lar, lai;
                log_deriv(b, dbs[s], nb, zr, zi, &lbr, &lbi);
                log_deriv(a, das[s], na, zr, zi, &lar, &lai);
                gr += lbr - lar;
                gi += lbi - lai;
            }
        }
        if (!delay) {
            out[2*k] = hr;
            out[2*k+1] = hi;
        } else {
            /* dz/dw = I (continuous) or I tau z (discrete); the group delay is
             * -Im(I g dz/dw / I) = -Re(g dz/dw / I) */
            if (c.tau != 0.0) {
                double tr = gr * zr - gi * zi, ti = gr * zi + gi * zr;
                gr = c.tau * tr; gi = c.tau * ti;
            }
            out[k] = -gr;
        }
    }
    if (delay) {
        for (int64_t s = 0; s < nsec; s++) { free(dbs[s]); free(das[s]); }
        free(dbs); free(das);
    }
    free(om);
    free(sos);
    lti_coef_free(&c);
    const Expr* like = (w->type == EXPR_INTEGER) ? NULL : w;
    return sig_emit_vec(like, n, out, !delay);
}

Expr* builtin_frequency_response(Expr* res) { return freq_head(res, false); }
Expr* builtin_group_delay(Expr* res)        { return freq_head(res, true); }

/* ---- OutputResponse ------------------------------------------------------------------- */

Expr* builtin_output_response(Expr* res) {
    if (res->data.function.arg_count != 2 || !is_model(res->data.function.args[0])) return NULL;
    Expr* pair = sig_lti_filter_pair(res->data.function.args[0]);
    if (!pair) return NULL;
    SigBuf u;
    if (!sig_buf_ingest(res->data.function.args[1], SIG_RANK1 | SIG_COMPLEX, &u)) {
        expr_free(pair);
        return NULL;
    }
    double *a = NULL, *b = NULL;
    int64_t na = 0, nb = 0;
    SigLFilter f;
    bool ok = sig_vector_real(pair->data.function.args[0], &a, &na)
           && sig_vector_real(pair->data.function.args[1], &b, &nb)
           && sig_lfilter_init(&f, b, nb, a, na, false);
    free(a); free(b);
    expr_free(pair);
    if (!ok) { sig_buf_free(&u); return NULL; }
    bool cx = u.cplx;
    int64_t n = u.n;
    double* y = malloc((size_t)(n ? n : 1) * (cx ? 2 : 1) * sizeof(double));
    double* z = calloc((size_t)(f.m + 1) * 2, sizeof(double));
    sig_lfilter_run(&f, u.data, y, n, 1, cx, z);
    free(z);
    sig_lfilter_free(&f);
    sig_buf_free(&u);
    int64_t dims[2] = { 1, n };
    /* an NDArray input answers with an NDArray, as FrequencyResponse does */
    return sig_emit(res->data.function.args[1], 2, dims, y, cx);
}

/* ---- application ------------------------------------------------------------------------ */

void sig_lti_init(void) {
    /* sys[x]: the transfer-function matrix at x (computed by the package, which
     * every model head has loaded before a model can exist in normal form). */
    const char* defs =
        "Unprotect[TransferFunctionModel, StateSpaceModel];"
        "TransferFunctionModel[a__][x_] := With[{r = SignalLTI`ApplyModel[TransferFunctionModel[a], x]}, "
        "  r /; r =!= $Failed && Head[r] =!= SignalLTI`ApplyModel];"
        "StateSpaceModel[a__][x_] := With[{r = SignalLTI`ApplyModel[StateSpaceModel[a], x]}, "
        "  r /; r =!= $Failed && Head[r] =!= SignalLTI`ApplyModel];"
        "Protect[TransferFunctionModel, StateSpaceModel]";
    Expr* e = parse_expression(defs);
    if (e) expr_free(eval_and_free(e));
}
