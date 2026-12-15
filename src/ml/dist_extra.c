/* dist_extra.c -- BinomialDistribution, PoissonDistribution, ChiSquareDistribution.
 *
 * Same architecture as dist_formula.c (the Normal / Uniform / Exponential closed
 * forms): the distribution is specified by its parameters, so PDF / CDF / Quantile
 * are formulas in them, exact for exact input, and a machine (or higher) precision
 * number for approximate input -- the formula is built as an expression and handed
 * to the evaluator, which already knows Binomial, GammaRegularized, BetaRegularized.
 *
 *                 BinomialDistribution[n, p]        PoissonDistribution[mu]
 *   PDF[d, k]     Binomial[n,k] p^k (1-p)^(n-k)     E^-mu mu^k / k!          (k integer >= 0, else 0)
 *   CDF[d, x]     sum_{j<=Floor[x]} PDF[j]          E^-mu sum_{j<=Floor[x]} mu^j/j!
 *                 (BetaRegularized[1-p, n-k, k+1] / GammaRegularized[k+1, mu] past 200 terms)
 *   Quantile[d,q] least integer k with CDF[k] >= q  (same)
 *   Mean          n p                               mu
 *   Variance      n p (1-p)                         mu
 *
 *                 ChiSquareDistribution[nu]
 *   PDF[d, x]     x^(nu/2-1) E^(-x/2) / (2^(nu/2) Gamma[nu/2])     x > 0, else 0
 *   CDF[d, x]     GammaRegularized[nu/2, 0, x/2]                   x > 0, else 0
 *   Quantile[d,q] machine root of CDF = q (Newton / bisection on a local regularized
 *                 incomplete gamma, so it does not depend on InverseGammaRegularized);
 *                 -2 Log[1-q] for nu == 2; unevaluated for fully exact q, nu otherwise
 *   Mean nu, Variance 2 nu.
 *
 * Discrete CDFs are step functions: a numeric x uses Floor[x]; a symbolic x gives a
 * Piecewise. Invalid numeric parameters (n not a nonnegative integer, p outside
 * [0,1], mu <= 0, nu <= 0) issue a message and leave the call unevaluated.
 *
 * Memory (SPEC section 4): arguments are borrowed; results are fresh.
 */
#include <stdlib.h>
#include <stdbool.h>
#include <stdint.h>
#include <math.h>

#include "expr.h"
#include "eval.h"
#include "numeric.h"
#include "numarray.h"
#include "sym_names.h"
#include "common.h"
#include "dist.h"
#include "message.h"
#include "print.h"

#define X_SUM_LIMIT   200        /* terms summed directly before switching to the Regularized form */
#define X_EXACT_LOOP  5000       /* exact quantile search bound */
#define X_FLOAT_LOOP  20000000   /* machine quantile search bound */

typedef enum { X_BIN, X_POIS, X_CHI } XKind;

static Expr* mk1(const char* h, Expr* a) { return expr_new_function(expr_new_symbol(h), &a, 1); }
static Expr* mk2(const char* h, Expr* a, Expr* b) {
    Expr* v[2] = { a, b };
    return expr_new_function(expr_new_symbol(h), v, 2);
}
static Expr* mk3(const char* h, Expr* a, Expr* b, Expr* c) {
    Expr* v[3] = { a, b, c };
    return expr_new_function(expr_new_symbol(h), v, 3);
}
static Expr* I(int64_t v) { return expr_new_integer(v); }
static Expr* C(const Expr* e) { return expr_copy((Expr*)e); }
static Expr* rat(int64_t p, int64_t q) { return mk2(SYM_Rational, I(p), I(q)); }
static Expr* neg(Expr* a) { return mk2(SYM_Times, I(-1), a); }
static Expr* sub(Expr* a, Expr* b) { return mk2(SYM_Plus, a, neg(b)); }
static Expr* pw(Expr* a, Expr* b) { return mk2(SYM_Power, a, b); }
static Expr* ev(Expr* e) { return eval_and_free(e); }

static bool holds(Expr* test) {
    Expr* r = ev(test);
    bool t = r->type == EXPR_SYMBOL && r->data.symbol.name == SYM_True;
    expr_free(r);
    return t;
}

static bool is_num(const Expr* e) { return expr_is_numeric_quantity(e); }

static bool has_inexact(const Expr* e) {
    if (!e) return false;
    if (e->type == EXPR_REAL) return true;
#ifdef USE_MPFR
    if (e->type == EXPR_MPFR) return true;
#endif
    if (e->type != EXPR_FUNCTION) return false;
    for (size_t i = 0; i < e->data.function.arg_count; i++)
        if (has_inexact(e->data.function.args[i])) return true;
    return false;
}

/* A real number (possibly an exact constant such as Pi/4) at machine precision. */
static bool rd(const Expr* e, double* v) {
    double im = 0.0;
    if (na_read_scalar(e, v, &im)) return im == 0.0;
    if (!is_num(e)) return false;
    Expr* nv = numericalize_machine_unplanned(e);
    bool ok = nv && nv->type == EXPR_REAL;
    if (ok) *v = nv->data.real;
    if (nv) expr_free(nv);
    return ok;
}

static void bad_param(const char* head, const char* tag, const char* fmt,
                      const Expr* param, const Expr* d) {
    char* ps = expr_to_string((Expr*)param);
    char* ds = expr_to_string((Expr*)d);
    mth_message(head, tag, fmt, ps ? ps : "?", ds ? ds : "?");
    free(ps); free(ds);
}

/* Read the distribution: kind, and parameter copies a (n, mu or nu) and b (p; NULL
 * otherwise). False when d is invalid (message issued) or has symbolic n. */
static bool xread(const Expr* d, XKind* k, Expr** a, Expr** b) {
    const char* h = d->data.function.head->data.symbol.name;
    size_t argc = d->data.function.arg_count;
    *a = *b = NULL;
    if (h == SYM_BinomialDistribution) {
        if (argc != 2) return false;
        const Expr* n = d->data.function.args[0];
        const Expr* p = d->data.function.args[1];
        if (is_num(n) && !(n->type == EXPR_INTEGER && n->data.integer >= 0)) {
            if (n->type != EXPR_BIGINT)
                bad_param("BinomialDistribution", "intnm",
                          "Parameter %s at position 1 in %s is expected to be a nonnegative integer.", n, d);
            return false;
        }
        if (n->type != EXPR_INTEGER) return false;   /* symbolic n: left alone */
        if (is_num(p) && !holds(mk2(SYM_And, mk2(SYM_LessEqual, I(0), C(p)),
                                    mk2(SYM_LessEqual, C(p), I(1))))) {
            bad_param("BinomialDistribution", "prbrng",
                      "Parameter %s at position 2 in %s is expected to be a number between 0 and 1.", p, d);
            return false;
        }
        *k = X_BIN; *a = C(n); *b = C(p);
        return true;
    }
    if (argc != 1) return false;
    const Expr* m = d->data.function.args[0];
    if (is_num(m) && !holds(mk1(SYM_Positive, C(m)))) {
        bad_param(h == SYM_PoissonDistribution ? "PoissonDistribution" : "ChiSquareDistribution",
                  "posprm", "Parameter %s at position 1 in %s is expected to be positive.", m, d);
        return false;
    }
    *k = (h == SYM_PoissonDistribution) ? X_POIS : X_CHI;
    *a = C(m);
    return true;
}

/* Floor classification of a numeric x: -1 not a (reasonable) real, 1 integer-valued,
 * 2 real non-integer. *k receives Floor[x]. */
static int classify(const Expr* x, int64_t* k) {
    Expr* fl = ev(mk1(SYM_Floor, C(x)));
    if (fl->type != EXPR_INTEGER) { expr_free(fl); return -1; }
    *k = fl->data.integer;
    bool same = holds(mk2(SYM_Equal, fl, C(x)));
    return same ? 1 : 2;
}

/* ---- Binomial ---------------------------------------------------------- */

/* Binomial[n,k] p^k (1-p)^(n-k), with the 0^0 corners of p = 0, 1 handled. */
static Expr* bin_term(int64_t n, const Expr* p, int64_t k) {
    if (is_num(p)) {
        if (holds(mk2(SYM_Equal, C(p), I(0)))) return I(k == 0 ? 1 : 0);
        if (holds(mk2(SYM_Equal, C(p), I(1)))) return I(k == n ? 1 : 0);
    }
    return ev(mk3(SYM_Times, mk2(SYM_Binomial, I(n), I(k)),
                  pw(C(p), I(k)), pw(sub(I(1), C(p)), I(n - k))));
}

static Expr* bin_cdf_at(int64_t n, const Expr* p, int64_t k) {
    if (k < 0) return I(0);
    if (k >= n) return I(1);
    if (k <= X_SUM_LIMIT) {
        Expr** t = malloc(sizeof(Expr*) * (size_t)(k + 1));
        if (!t) return NULL;
        for (int64_t j = 0; j <= k; j++) t[j] = bin_term(n, p, j);
        Expr* s = expr_new_function(expr_new_symbol(SYM_Plus), t, (size_t)(k + 1));
        free(t);
        return ev(s);
    }
    return ev(mk3("BetaRegularized", sub(I(1), C(p)), I(n - k), I(k + 1)));
}

static Expr* bin_point(MlDistProp prop, int64_t n, const Expr* p, const Expr* x) {
    if (prop == ML_PROP_QUANTILE) {
        double q;
        if (!rd(x, &q) || !(q >= 0.0 && q <= 1.0)) return NULL;
        if (holds(mk2(SYM_Equal, C(x), I(0)))) return I(0);
        if (holds(mk2(SYM_Equal, C(x), I(1)))) return I(n);
        if (!is_num(p)) return NULL;
        if (holds(mk2(SYM_Equal, C(p), I(0)))) return I(0);
        if (holds(mk2(SYM_Equal, C(p), I(1)))) return I(n);
        if (has_inexact(p) || has_inexact(x)) {
            double pd, cum = 0.0;
            if (!rd(p, &pd) || n > X_FLOAT_LOOP) return NULL;
            double lp = log(pd), lq = log1p(-pd), ln1 = lgamma((double)n + 1.0);
            for (int64_t k = 0; k <= n; k++) {
                cum += exp(ln1 - lgamma((double)k + 1.0) - lgamma((double)(n - k) + 1.0)
                           + (double)k * lp + (double)(n - k) * lq);
                if (cum >= q) return I(k);
            }
            return I(n);
        }
        if (n > X_EXACT_LOOP) return NULL;
        Expr* term = bin_term(n, p, 0);
        Expr* cum = C(term);
        for (int64_t k = 0; k < n; k++) {
            if (holds(mk2(SYM_GreaterEqual, C(cum), C(x)))) { expr_free(term); expr_free(cum); return I(k); }
            term = ev(mk3(SYM_Times, term, rat(n - k, k + 1),
                          mk2(SYM_Times, C(p), pw(sub(I(1), C(p)), I(-1)))));
            cum = ev(mk2(SYM_Plus, cum, C(term)));
        }
        expr_free(term); expr_free(cum);
        return I(n);
    }
    int64_t k;
    int cls = is_num(x) ? classify(x, &k) : 0;
    if (cls < 0) return NULL;
    if (cls == 0) {                       /* symbolic x */
        Expr* inrange = mk3(SYM_LessEqual, I(0), C(x), I(n));
        if (prop == ML_PROP_PDF) {
            Expr* f = mk3(SYM_Times, mk2(SYM_Binomial, I(n), C(x)), pw(C(p), C(x)),
                          pw(sub(I(1), C(p)), sub(I(n), C(x))));
            Expr* cond = mk2(SYM_And, mk2(SYM_Element, C(x), expr_new_symbol(SYM_Integers)), inrange);
            return ev(mk2(SYM_Piecewise, mk1(SYM_List, mk2(SYM_List, f, cond)), I(0)));
        }
        Expr* fl = mk1(SYM_Floor, C(x));
        Expr* mid = mk2(SYM_List,
            mk3("BetaRegularized", sub(I(1), C(p)), sub(I(n), C(fl)), mk2(SYM_Plus, I(1), C(fl))),
            mk2(SYM_And, mk2(SYM_GreaterEqual, C(x), I(0)), mk2(SYM_Less, C(x), I(n))));
        Expr* up = mk2(SYM_List, I(1), mk2(SYM_GreaterEqual, C(x), I(n)));
        expr_free(fl);
        expr_free(inrange);
        return ev(mk2(SYM_Piecewise, mk2(SYM_List, mid, up), I(0)));
    }
    if (prop == ML_PROP_PDF)
        return (cls == 1 && k >= 0 && k <= n) ? bin_term(n, p, k) : I(0);
    return bin_cdf_at(n, p, k);
}

/* ---- Poisson ----------------------------------------------------------- */

static Expr* pois_cdf_at(const Expr* mu, int64_t k) {
    if (k < 0) return I(0);
    if (k <= X_SUM_LIMIT) {
        Expr** t = malloc(sizeof(Expr*) * (size_t)(k + 1));
        if (!t) return NULL;
        for (int64_t j = 0; j <= k; j++)       /* mu^j / j! */
            t[j] = mk2(SYM_Times, pw(C(mu), I(j)), pw(mk1(SYM_Factorial, I(j)), I(-1)));
        Expr* s = expr_new_function(expr_new_symbol(SYM_Plus), t, (size_t)(k + 1));
        free(t);
        return ev(mk2(SYM_Times, pw(expr_new_symbol(SYM_E), neg(C(mu))), s));
    }
    return ev(mk2("GammaRegularized", I(k + 1), C(mu)));
}

static Expr* pois_point(MlDistProp prop, const Expr* mu, const Expr* x) {
    if (prop == ML_PROP_QUANTILE) {
        double q;
        if (!rd(x, &q) || !(q >= 0.0 && q <= 1.0)) return NULL;
        if (holds(mk2(SYM_Equal, C(x), I(0)))) return I(0);
        if (holds(mk2(SYM_Equal, C(x), I(1)))) return expr_new_symbol(SYM_Infinity);
        if (!is_num(mu)) return NULL;
        if (has_inexact(mu) || has_inexact(x)) {
            double m, cum = 0.0;
            if (!rd(mu, &m)) return NULL;
            double lm = log(m);
            for (int64_t k = 0; k < X_FLOAT_LOOP; k++) {
                cum += exp((double)k * lm - m - lgamma((double)k + 1.0));
                if (cum >= q) return I(k);
            }
            return NULL;
        }
        /* exact: smallest k with sum_{j<=k} mu^j/j! >= q E^mu */
        Expr* target = ev(mk2(SYM_Times, C(x), pw(expr_new_symbol(SYM_E), C(mu))));
        Expr* term = I(1);
        Expr* s = I(1);
        for (int64_t k = 0; k < X_EXACT_LOOP; k++) {
            if (holds(mk2(SYM_GreaterEqual, C(s), C(target)))) {
                expr_free(term); expr_free(s); expr_free(target);
                return I(k);
            }
            term = ev(mk3(SYM_Times, term, C(mu), rat(1, k + 1)));
            s = ev(mk2(SYM_Plus, s, C(term)));
        }
        expr_free(term); expr_free(s); expr_free(target);
        return NULL;
    }
    int64_t k;
    int cls = is_num(x) ? classify(x, &k) : 0;
    if (cls < 0) return NULL;
    if (cls == 0) {
        if (prop == ML_PROP_PDF) {
            Expr* f = mk3(SYM_Times, pw(expr_new_symbol(SYM_E), neg(C(mu))), pw(C(mu), C(x)),
                          pw(mk1(SYM_Factorial, C(x)), I(-1)));
            Expr* cond = mk2(SYM_And, mk2(SYM_Element, C(x), expr_new_symbol(SYM_Integers)),
                             mk2(SYM_GreaterEqual, C(x), I(0)));
            return ev(mk2(SYM_Piecewise, mk1(SYM_List, mk2(SYM_List, f, cond)), I(0)));
        }
        Expr* f = mk2("GammaRegularized", mk2(SYM_Plus, I(1), mk1(SYM_Floor, C(x))), C(mu));
        return ev(mk2(SYM_Piecewise, mk1(SYM_List, mk2(SYM_List, f, mk2(SYM_GreaterEqual, C(x), I(0)))), I(0)));
    }
    if (prop == ML_PROP_PDF) {
        if (cls != 1 || k < 0) return I(0);
        return ev(mk3(SYM_Times, pw(expr_new_symbol(SYM_E), neg(C(mu))), pw(C(mu), I(k)),
                      pw(mk1(SYM_Factorial, I(k)), I(-1))));
    }
    return pois_cdf_at(mu, k);
}

/* ---- ChiSquare --------------------------------------------------------- */

/* Regularized lower incomplete gamma P(a, x) in doubles (series for x < a + 1,
 * modified Lentz continued fraction for the upper tail otherwise). */
static double gamma_p(double a, double x) {
    if (x <= 0.0) return 0.0;
    double lg = -x + a * log(x) - lgamma(a);
    if (x < a + 1.0) {
        double term = 1.0 / a, sum = term;
        for (int n = 1; n < 100000; n++) {
            term *= x / (a + n);
            sum += term;
            if (fabs(term) < fabs(sum) * 1e-17) break;
        }
        return sum * exp(lg);
    }
    const double tiny = 1e-300;
    double b = x + 1.0 - a, c = 1.0 / tiny, d = 1.0 / b, h = d;
    for (int i = 1; i < 100000; i++) {
        double an = -i * (i - a);
        b += 2.0;
        d = an * d + b; if (fabs(d) < tiny) d = tiny;
        c = b + an / c; if (fabs(c) < tiny) c = tiny;
        d = 1.0 / d;
        double del = d * c;
        h *= del;
        if (fabs(del - 1.0) < 1e-16) break;
    }
    return 1.0 - exp(lg) * h;
}

/* The x with P(nu/2, x/2) = q, 0 < q < 1: safeguarded Newton on a maintained bracket. */
static double chi_quantile_machine(double nu, double q) {
    double a = nu / 2.0;
    double lo = 0.0, hi = a > 1.0 ? 2.0 * a : 2.0;     /* in units of x/2 */
    while (gamma_p(a, hi) < q && hi < 1e300) hi *= 2.0;
    /* Wilson-Hilferty start, kept inside the bracket */
    double z = 0.0;
    {   /* z = Phi^-1(q) by bisection on erfc, adequate as a starting guess */
        double zl = -40.0, zh = 40.0;
        for (int i = 0; i < 200; i++) {
            double zm = 0.5 * (zl + zh);
            if (0.5 * erfc(-zm / sqrt(2.0)) < q) zl = zm; else zh = zm;
        }
        z = 0.5 * (zl + zh);
    }
    double t = 1.0 - 1.0 / (9.0 * a) + z / (3.0 * sqrt(a));
    double x = a * t * t * t;
    if (!(x > lo && x < hi)) x = 0.5 * (lo + hi);
    for (int it = 0; it < 200; it++) {
        double f = gamma_p(a, x) - q;
        if (f > 0.0) hi = x; else lo = x;
        double dens = exp(-x + (a - 1.0) * log(x) - lgamma(a));
        double xn = (dens > 0.0 && isfinite(dens)) ? x - f / dens : -1.0;
        if (!(xn > lo && xn < hi)) xn = 0.5 * (lo + hi);
        if (fabs(xn - x) <= 4e-16 * fabs(xn) || xn == x) { x = xn; break; }
        x = xn;
    }
    return 2.0 * x;
}

static Expr* chi_point(MlDistProp prop, const Expr* nu, const Expr* x) {
    if (prop == ML_PROP_QUANTILE) {
        double q;
        if (!rd(x, &q) || !(q >= 0.0 && q <= 1.0)) return NULL;
        if (holds(mk2(SYM_Equal, C(x), I(0)))) return I(0);
        if (holds(mk2(SYM_Equal, C(x), I(1)))) return expr_new_symbol(SYM_Infinity);
        if (nu->type == EXPR_INTEGER && nu->data.integer == 2)
            return ev(mk2(SYM_Times, I(-2), mk1(SYM_Log, sub(I(1), C(x)))));
        if (!(has_inexact(nu) || has_inexact(x))) return NULL;
        double n;
        if (!rd(nu, &n)) return NULL;
        return expr_new_real(chi_quantile_machine(n, q));
    }
    Expr* half = mk2(SYM_Times, rat(1, 2), C(nu));
    Expr* body;
    if (prop == ML_PROP_PDF) {
        body = mk3(SYM_Times,
                   pw(C(x), sub(C(half), I(1))),
                   pw(expr_new_symbol(SYM_E), mk2(SYM_Times, rat(-1, 2), C(x))),
                   pw(mk2(SYM_Times, pw(I(2), C(half)), mk1(SYM_Gamma, C(half))), I(-1)));
    } else {
        body = mk3("GammaRegularized", C(half), I(0), mk2(SYM_Times, rat(1, 2), C(x)));
    }
    expr_free(half);
    if (is_num(x))
        return holds(mk2(SYM_LessEqual, C(x), I(0))) ? (expr_free(body), I(0)) : ev(body);
    Expr* cond = mk2(SYM_Greater, C(x), I(0));
    return ev(mk2(SYM_Piecewise, mk1(SYM_List, mk2(SYM_List, body, cond)), I(0)));
}

/* ---- entry ------------------------------------------------------------- */

static Expr* one_point(MlDistProp prop, XKind k, const Expr* a, const Expr* b, const Expr* x) {
    switch (k) {
        case X_BIN:  return bin_point(prop, a->data.integer, b, x);
        case X_POIS: return pois_point(prop, a, x);
        default:     return chi_point(prop, a, x);
    }
}

Expr* ml_dist_extra(MlDistProp prop, const Expr* dist, const Expr* x) {
    XKind k;
    Expr *a = NULL, *b = NULL;
    if (!xread(dist, &k, &a, &b)) return NULL;
    Expr* out = NULL;
    switch (prop) {
        case ML_PROP_MEAN:
            out = k == X_BIN ? ev(mk2(SYM_Times, C(a), C(b))) : C(a);
            break;
        case ML_PROP_VARIANCE:
            out = k == X_BIN ? ev(mk3(SYM_Times, C(a), C(b), sub(I(1), C(b))))
                : k == X_POIS ? C(a) : ev(mk2(SYM_Times, I(2), C(a)));
            break;
        case ML_PROP_MEDIAN:
            break;                         /* left to Quantile[d, 1/2] by the caller */
        default:
            if (!x) break;
            if (x->type == EXPR_FUNCTION && x->data.function.head->type == EXPR_SYMBOL &&
                x->data.function.head->data.symbol.name == SYM_List) {
                size_t n = x->data.function.arg_count;
                Expr** el = malloc(sizeof(Expr*) * (n ? n : 1));
                if (!el) break;
                size_t i;
                for (i = 0; i < n; i++) {
                    el[i] = one_point(prop, k, a, b, x->data.function.args[i]);
                    if (!el[i]) break;
                }
                if (i < n) { for (size_t j = 0; j < i; j++) expr_free(el[j]); }
                else out = expr_new_function(expr_new_symbol(SYM_List), el, n);
                free(el);
            } else {
                out = one_point(prop, k, a, b, x);
            }
    }
    expr_free(a);
    if (b) expr_free(b);
    return out;
}
