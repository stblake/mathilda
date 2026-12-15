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
#include <float.h>

#include "expr.h"
#include "eval.h"
#include "numeric.h"
#include "numarray.h"
#include "sym_names.h"
#include "common.h"
#include "dist.h"
#include "message.h"
#include "print.h"
#include "gamma.h"
#include "parse.h"

#define X_SUM_LIMIT   200        /* terms summed directly before switching to the Regularized form */
#define X_EXACT_LOOP  5000       /* exact quantile search bound */
#define X_FLOAT_LOOP  20000000   /* machine quantile search bound */
#define X_TIE_TOL     1e-12      /* relative slack on CDF(k) >= q, so exact CDF ties are not lost to rounding */

#ifndef M_PI
#define M_PI 3.14159265358979323846
#endif
#ifndef M_LN2
#define M_LN2 0.693147180559945309417232121458
#endif
#define X_LN_2PI 1.837877066409345483560659472811       /* Log[2 Pi] */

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


static bool has_mpfr(const Expr* e) {
    if (!e) return false;
#ifdef USE_MPFR
    if (e->type == EXPR_MPFR) return true;
#endif
    if (e->type != EXPR_FUNCTION) return false;
    for (size_t i = 0; i < e->data.function.arg_count; i++)
        if (has_mpfr(e->data.function.args[i])) return true;
    return false;
}

/* +1 / -1 for Infinity / -Infinity (also DirectedInfinity[+-1]), else 0. */
static int inf_sign(const Expr* e) {
    if (e->type == EXPR_SYMBOL) return e->data.symbol.name == SYM_Infinity ? 1 : 0;
    if (e->type != EXPR_FUNCTION || e->data.function.head->type != EXPR_SYMBOL) return 0;
    const char* h = e->data.function.head->data.symbol.name;
    if (h == SYM_DirectedInfinity && e->data.function.arg_count == 1) {
        const Expr* a = e->data.function.args[0];
        if (a->type == EXPR_INTEGER && (a->data.integer == 1 || a->data.integer == -1))
            return (int)a->data.integer;
    }
    if (h == SYM_Times && e->data.function.arg_count == 2 &&
        e->data.function.args[0]->type == EXPR_INTEGER && e->data.function.args[0]->data.integer == -1 &&
        inf_sign(e->data.function.args[1]) == 1) return -1;
    return 0;
}

/* ---- machine pmfs: Loader's saddle-point forms (as in R's dbinom_raw / dpois_raw),
 * accurate to a few ulps and O(1) for any n, k -- no cancelling lgamma differences. */

/* stirlerr(n) = Log[n!] - Log[Sqrt[2 Pi n] (n/e)^n], n a nonnegative integer. */
static double stirlerr(double n) {
    const double S0 = 1.0 / 12.0, S1 = 1.0 / 360.0, S2 = 1.0 / 1260.0, S3 = 1.0 / 1680.0, S4 = 1.0 / 1188.0;
    if (n <= 15.0) {
        if (n == 0.0) return 0.0;
        return lgamma(n + 1.0) - (n + 0.5) * log(n) + n - 0.5 * X_LN_2PI;
    }
    double nn = n * n;
    if (n > 500.0) return (S0 - S1 / nn) / n;
    if (n > 80.0)  return (S0 - (S1 - S2 / nn) / nn) / n;
    if (n > 35.0)  return (S0 - (S1 - (S2 - S3 / nn) / nn) / nn) / n;
    return (S0 - (S1 - (S2 - (S3 - S4 / nn) / nn) / nn) / nn) / n;
}

/* bd0(x, np) = x Log[x/np] + np - x, without the cancellation when x ~ np. */
static double bd0(double x, double np) {
    if (x == 0.0) return np;
    if (fabs(x - np) < 0.1 * (x + np)) {
        double v = (x - np) / (x + np), s = (x - np) * v;
        if (fabs(s) < DBL_MIN) return s;
        double ej = 2.0 * x * v;
        v *= v;
        for (int j = 1; j < 1000; j++) {
            ej *= v;
            double s1 = s + ej / (double)((j << 1) + 1);
            if (s1 == s) return s1;
            s = s1;
        }
    }
    return x * log(x / np) + np - x;
}

/* Binomial[n,k] p^k (1-p)^(n-k) as a double. */
static double bin_pmf_d(int64_t n, int64_t k, double p) {
    if (k < 0 || k > n) return 0.0;
    if (p == 0.0) return k == 0 ? 1.0 : 0.0;
    if (p == 1.0) return k == n ? 1.0 : 0.0;
    double q = 1.0 - p;
    if (n <= 40) {                         /* exact coefficient, no log/exp rounding at ties */
        double c = 1.0;
        for (int64_t i = 1; i <= k; i++) c = c * (double)(n - k + i) / (double)i;
        return c * pow(p, (double)k) * pow(q, (double)(n - k));
    }
    if (k == 0) return exp((double)n * log1p(-p));
    if (k == n) return exp((double)n * log(p));
    double x = (double)k, nn = (double)n;
    double lc = stirlerr(nn) - stirlerr(x) - stirlerr(nn - x) - bd0(x, nn * p) - bd0(nn - x, nn * q);
    double lf = X_LN_2PI + log(x) + log1p(-x / nn);
    return exp(lc - 0.5 * lf);
}

/* E^-m m^k / k! as a double (m >= 0). */
static double pois_pmf_d(double m, int64_t k) {
    if (k < 0) return 0.0;
    if (m == 0.0) return k == 0 ? 1.0 : 0.0;
    if (k == 0) return exp(-m);
    double x = (double)k;
    if (m < x * DBL_MIN) return exp(-m + x * log(m) - lgamma(x + 1.0));
    return exp(-stirlerr(x) - bd0(x, m)) / sqrt(2.0 * M_PI * x);
}

/* An exact PDF / CDF value for an approximate call: contagion to the inputs' precision
 * (a machine real, or MPFR at the least input precision). Integers (the 0 / 1 of the
 * support's edges) and non-numbers pass through. Consumes r. */
static Expr* inexact_contagion(Expr* r, const Expr* a, const Expr* b, const Expr* x) {
    if (!r || r->type == EXPR_INTEGER || !is_num(r) || has_inexact(r)) return r;
    long bits = 0;
    bool any = false;
    const Expr* in[3] = { a, b, x };
    for (int i = 0; i < 3; i++) {
        if (!in[i] || !has_inexact(in[i])) continue;
        CommonInexactInfo ci = common_scan_inexact(in[i]);
        if (!ci.has_inexact) continue;
        if (!any || ci.min_bits < bits) bits = ci.min_bits;
        any = true;
    }
    if (!any) return r;
    Expr* n = common_numericalize_result(r, bits);
    if (!n) return r;
    expr_free(r);
    return n;
}

/* A mean-centred window of the integers carrying all but ~e^-L of a discrete law
 * with this mean / variance: [mean - 8 Sqrt[var L] - 8 L, mean + 8 Sqrt[var L] + 8 L]. */
static void disc_window(double mean, double var, double L, double* lo, double* hi) {
    double w = 8.0 * sqrt(var * L) + 8.0 * L;
    *lo = mean - w;
    *hi = mean + w;
}

/* Smallest k with P(X <= k) >= q for the binomial (n, p) or Poisson (mu = p, n < 0)
 * law, machine arithmetic. q is the probability and s = 1 - q computed in the input's
 * own precision: the upper tail is scanned for q > 1/2 (so q = 1 - 1e-14 resolves to
 * the 1e-14 survival level instead of the rounding noise of the CDF), the lower tail
 * otherwise. X_TIE_TOL keeps exact CDF ties (CDF[k] == q) from rounding to k + 1. */
static bool disc_quantile(int64_t n, double p, double q, double s, int64_t* out) {
    bool pois = n < 0;
    double mean = pois ? p : (double)n * p;
    double var = pois ? p : (double)n * p * (1.0 - p);
    int64_t kmax = pois ? INT64_MAX : n;
    double lo, hi, steps = 0.0;
    if (q <= 0.5) {
        disc_window(mean, var, fabs(log(q)) + 10.0, &lo, &hi);
        int64_t k = lo > 0.0 ? (int64_t)floor(lo) : 0;
        double cum = 0.0, tgt = q * (1.0 - X_TIE_TOL);
        for (; k <= kmax && steps < X_FLOAT_LOOP; k++, steps += 1.0) {
            cum += pois ? pois_pmf_d(p, k) : bin_pmf_d(n, k, p);
            if (cum >= tgt) { *out = k; return true; }
        }
        if (k > kmax) { *out = kmax; return true; }
        return false;
    }
    if (!(s > 0.0)) return false;
    disc_window(mean, var, fabs(log(s)) + 10.0, &lo, &hi);
    int64_t k = (int64_t)ceil(hi);
    if (k > kmax) k = kmax;
    double tail = 0.0, lim = s * (1.0 + X_TIE_TOL);
    while (k > 0 && steps < X_FLOAT_LOOP) {
        double t = tail + (pois ? pois_pmf_d(p, k) : bin_pmf_d(n, k, p));
        if (t > lim) break;
        tail = t;
        k--;
        steps += 1.0;
    }
    if (steps >= X_FLOAT_LOOP) return false;
    *out = k;
    return true;
}

/* 1 - x evaluated in x's own precision, then read as a double: exact for machine x,
 * and the true complement (not a rounded 1.0) for a high-precision or rational x. */
static bool complement_d(const Expr* x, double* s) {
    Expr* c = ev(sub(I(1), C(x)));
    bool ok = rd(c, s);
    expr_free(c);
    return ok;
}

/* q == 0 / q == 1 judged exactly: Equal compares approximate numbers with a tolerance
 * that would round 1 - 1e-14 to 1. */
static bool q_is_zero(const Expr* x, double q) { (void)x; return q == 0.0; }
static bool q_is_one(const Expr* x) {
    double s;
    return complement_d(x, &s) && s == 0.0;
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
    /* Poisson accepts mu == 0 (the point mass at 0); the others need a positive parameter */
    if (is_num(m) && !holds(h == SYM_PoissonDistribution ? mk2(SYM_GreaterEqual, C(m), I(0))
                                                         : mk1(SYM_Positive, C(m)))) {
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
        if (q_is_zero(x, q)) return I(0);
        if (q_is_one(x)) return I(n);
        if (!is_num(p)) return NULL;
        if (holds(mk2(SYM_Equal, C(p), I(0)))) return I(0);
        if (holds(mk2(SYM_Equal, C(p), I(1)))) return I(n);
        if (has_inexact(p) || has_inexact(x)) {
            double pd, s1;
            int64_t k;
            if (!rd(p, &pd) || !complement_d(x, &s1)) return NULL;
            if (!disc_quantile(n, pd, q, s1, &k)) return NULL;
            return I(k);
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
    double pd;
    if (prop == ML_PROP_PDF) {
        if (!(cls == 1 && k >= 0 && k <= n)) return I(0);
        if ((has_inexact(p) || has_inexact(x)) && !has_mpfr(p) && !has_mpfr(x) && rd(p, &pd))
            return expr_new_real(bin_pmf_d(n, k, pd));      /* O(1) for any n */
        return bin_term(n, p, k);
    }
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
        if (q_is_zero(x, q)) return I(0);
        if (q_is_one(x)) return expr_new_symbol(SYM_Infinity);
        if (!is_num(mu)) return NULL;
        if (holds(mk2(SYM_Equal, C(mu), I(0)))) return I(0);
        if (has_inexact(mu) || has_inexact(x)) {
            double m, s1;
            int64_t k;
            if (!rd(mu, &m) || !complement_d(x, &s1)) return NULL;
            if (!disc_quantile(-1, m, q, s1, &k)) return NULL;
            return I(k);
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
    bool mu0 = is_num(mu) && holds(mk2(SYM_Equal, C(mu), I(0)));
    if (prop == ML_PROP_PDF) {
        if (cls != 1 || k < 0) return I(0);
        if (mu0) return I(k == 0 ? 1 : 0);
        double m;
        if ((has_inexact(mu) || has_inexact(x)) && !has_mpfr(mu) && !has_mpfr(x) && rd(mu, &m))
            return expr_new_real(pois_pmf_d(m, k));          /* log-space, no overflow of mu^k / k! */
        return ev(mk3(SYM_Times, pw(expr_new_symbol(SYM_E), neg(C(mu))), pw(C(mu), I(k)),
                      pw(mk1(SYM_Factorial, I(k)), I(-1))));
    }
    if (mu0) return I(k >= 0 ? 1 : 0);
    return pois_cdf_at(mu, k);
}

/* ---- ChiSquare --------------------------------------------------------- */

/* log P(a, y) and log Q(a, y) for the regularized incomplete gamma, y > 0, in doubles and
 * without ever forming a probability that underflows: the lower power series (all terms
 * positive) below a + 1 and Legendre's continued fraction above it, each multiplied onto
 * the log of the prefactor y^a e^-y / Gamma(a); the complementary tail is log1p of the
 * other. False when neither converges. *lpref receives the log prefactor. */
static bool gamma_logpq(double a, double y, double* lP, double* lQ, double* lpref) {
    double lp = a * log(y) - y - lgamma(a);
    *lpref = lp;
    if (y < a + 1.0) {
        double term = 1.0 / a, sum = term;
        int n;
        for (n = 1; n < 2000000; n++) {
            term *= y / (a + n);
            sum += term;
            if (term < sum * 1e-17) break;
        }
        if (n >= 2000000) return false;
        *lP = lp + log(sum);
        *lQ = (*lP > -0.6931471805599453) ? log(-expm1(*lP)) : log1p(-exp(*lP));
        return true;
    }
    const double tiny = 1e-300;
    double b = y + 1.0 - a, c = 1.0 / tiny, d = 1.0 / b, h = d;
    if (!isfinite(d)) return false;
    int i;
    for (i = 1; i < 2000000; i++) {
        double an = -(double)i * ((double)i - a);
        b += 2.0;
        d = an * d + b; if (fabs(d) < tiny) d = tiny;
        c = b + an / c; if (fabs(c) < tiny) c = tiny;
        d = 1.0 / d;
        double del = d * c;
        h *= del;
        if (fabs(del - 1.0) < 1e-16) break;
    }
    if (i >= 2000000 || !(h > 0.0)) return false;
    *lQ = lp + log(h);
    *lP = (*lQ > -0.6931471805599453) ? log(-expm1(*lQ)) : log1p(-exp(*lQ));
    return true;
}

/* The y with P(a, y) = q (lower: target = log q) or Q(a, y) = s (upper: target = log s):
 * safeguarded Newton in log y on h = +-(log P or log Q - target), which is increasing,
 * so it converges from any bracket whatever the size of the tail (1e-300 included). */
static double gamma_inv_log(double a, double target, bool upper) {
    double y = upper ? a + 2.0 + fabs(target) : exp((target + lgamma(a + 1.0)) / a);
    if (!(y >= DBL_MIN) || !isfinite(y)) {
        if (!upper) return NAN;               /* the root underflows a double: decline */
        y = a;
    }
    double lP, lQ, lp;
    double ylo = 0.0, yhi = INFINITY;
    double sg = upper ? -1.0 : 1.0;
    for (int it = 0; it < 400; it++) {
        if (!gamma_logpq(a, y, &lP, &lQ, &lp)) return NAN;
        double lx = upper ? lQ : lP;
        double hv = sg * (lx - target);
        if (hv < 0.0) ylo = y; else yhi = y;
        double hd = exp(lp - lx);                          /* d h / d log y > 0 */
        double dt = -hv / hd;
        double yn;
        if (!isfinite(dt) || dt > 50.0) dt = 50.0;
        if (dt < -50.0) dt = -50.0;
        yn = y + y * expm1(dt);
        if (fabs(dt) < 4e-16) return yn;                   /* converged (before the bracket test: hv == 0 puts y on a bracket end) */
        if (!(yn > ylo && yn < yhi)) {                     /* leave the bracket: bisect it */
            if (ylo > 0.0 && isfinite(yhi)) yn = sqrt(ylo) * sqrt(yhi);
            else if (ylo > 0.0) yn = ylo * 2.0;
            else yn = yhi * 0.5;
        }
        if (yn == y) return yn;
        y = yn;
    }
    return y;
}

/* ChiSquareDistribution[nu] quantile at machine precision: the lower tail (q <= 1/2)
 * solves P = q, the upper tail solves Q = 1 - q = s with s formed in the input's own
 * precision, so q = 1 - 1e-12 keeps its twelve digits and q = 1e-300 is exact. */
static double chi_quantile_machine(double nu, double q, double s) {
    double a = nu / 2.0;
    double y = q <= 0.5 ? gamma_inv_log(a, log(q), false) : gamma_inv_log(a, log(s), true);
    return (y >= DBL_MIN * 0.5 && isfinite(y)) ? 2.0 * y : NAN;
}

/* Quantile of ChiSquareDistribution[nu] at `bits` > 53 bits: Newton's method on
 * P(nu/2, y) = q (lower tail, GammaRegularized[a, 0, y]) or Q(nu/2, y) = 1 - q (upper,
 * GammaRegularized[a, y], accurate where Q is tiny), started from the machine root r and
 * run at working precision bits + guard, guard covering the digits a tail of size
 * min(q, 1 - q) cancels. Quadratic convergence: each step doubles the correct digits. */
static Expr* chi_quantile_big(const Expr* nu, const Expr* x, long bits, double q, double s,
                              double r) {
    static const char* code =
        "Function[{a, q, y0, dg, od, up}, Module[{aa = SetPrecision[a/2, dg], y = SetPrecision[y0/2, dg], "
        "t = If[up, 1 - SetPrecision[q, dg], SetPrecision[q, dg]], pdf, k}, "
        "Do[pdf = y^(aa - 1) E^(-y)/Gamma[aa]; "
        "y = If[up, y + (GammaRegularized[aa, y] - t)/pdf, y - (GammaRegularized[aa, 0, y] - t)/pdf], {k, 8}]; "
        "SetPrecision[2 y, od]]]";
    bool up = q > 0.5;
    double tail = up ? s : q;
    double od = floor((double)bits * 0.30102999566398120) ;
    double guard = tail > 0.0 ? ceil(-log10(tail)) : 0.0;
    Expr* f = parse_expression(code);
    if (!f) return NULL;
    Expr* args[6] = { C(nu), C(x), expr_new_real(r), expr_new_real(od + guard + 15.0),
                      expr_new_real(od), expr_new_symbol(up ? SYM_True : SYM_False) };
    /* dg / od are digit counts: integers keep SetPrecision from reading them as approximate */
    expr_free(args[3]); expr_free(args[4]);
    args[3] = I((int64_t)(od + guard + 15.0));
    args[4] = I((int64_t)od);
    Expr* out = ev(expr_new_function(f, args, 6));
#ifdef USE_MPFR
    if (out && out->type == EXPR_MPFR) return out;
#endif
    if (out) expr_free(out);
    return NULL;
}

static Expr* chi_point(MlDistProp prop, const Expr* nu, const Expr* x) {
    if (prop == ML_PROP_QUANTILE) {
        double q;
        if (!rd(x, &q) || !(q >= 0.0 && q <= 1.0)) return NULL;
        if (q_is_zero(x, q)) return I(0);
        if (q_is_one(x)) return expr_new_symbol(SYM_Infinity);
        bool inexact = has_inexact(nu) || has_inexact(x);
        if (nu->type == EXPR_INTEGER && nu->data.integer == 2) {
            if (!inexact || !is_num(x))
                return ev(mk2(SYM_Times, I(-2), mk1(SYM_Log, sub(I(1), C(x)))));
            /* -2 Log[1 - q] without the cancellation of 1 - q for small q */
            if (!has_mpfr(x)) return expr_new_real(-2.0 * log1p(-q));
            return ev(mk2(SYM_Times, I(-2), mk1(SYM_Log, sub(I(1), C(x)))));
        }
        if (!inexact) return NULL;
        double n, s1;
        if (!rd(nu, &n) || !complement_d(x, &s1)) return NULL;
        double r = chi_quantile_machine(n, q, s1);
        if (!isfinite(r)) return NULL;
        long bits = 53;
        { CommonInexactInfo a = common_scan_inexact(nu), b = common_scan_inexact(x);
          if (a.has_inexact) bits = a.min_bits;
          if (b.has_inexact && (!a.has_inexact || b.min_bits < bits)) bits = b.min_bits; }
        if (bits > 53) return chi_quantile_big(nu, x, bits, q, s1, r);
        return expr_new_real(r);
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
    if (prop != ML_PROP_QUANTILE) {
        int sg = inf_sign(x);                 /* PDF[d, +-Infinity] = 0; CDF[d, Infinity] = 1, CDF[d, -Infinity] = 0 */
        if (sg) return I(prop == ML_PROP_CDF && sg > 0 ? 1 : 0);
    }
    Expr* r;
    switch (k) {
        case X_BIN:  r = bin_point(prop, a->data.integer, b, x); break;
        case X_POIS: r = pois_point(prop, a, x); break;
        default:     r = chi_point(prop, a, x); break;
    }
    /* an approximate input gives an approximate PDF / CDF, never an exact rational */
    if (prop != ML_PROP_QUANTILE && is_num(x)) r = inexact_contagion(r, a, b, x);
    return r;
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
