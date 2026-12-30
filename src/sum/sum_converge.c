/*
 * sum_converge.c -- convergence of an infinite series / product, shared by the
 * Sum and Product dispatchers (and, later, NSum / NProduct).
 *
 *   sum_series_convergence(f, k)  -> SUM_CONV_YES / _NO / _UNKNOWN
 *   product_convergence(f, k)     -> PROD_CONV_YES / _DIV / _ZERO / _UNKNOWN
 *
 * f is the EVALUATED term at a symbolic index k (the caller shadows k); the
 * question is about the tail k -> Infinity, so the lower bound never matters.
 *
 * The closed-form stages each sum an analytic continuation; none of them can
 * tell a divergent series from a convergent one by itself, and an answer like
 * Sum[2^k, {k, 0, Infinity}] = -1 is exactly what a continuation gives.  This
 * module is the one place that decides, so every infinite stage is gated by
 * the same tests and the reference's Sum::div / Product::div come from one
 * emitter.  UNKNOWN never blocks a stage: a symbolic parameter (x^k, k^-s)
 * closes unconditionally, as in the reference (1/(1 - x), Zeta[s]).
 *
 * Series tests, in order:
 *   1. A constant term: 0 converges, a numeric nonzero one diverges.
 *   2. A sum of terms: all convergent -> converges; one divergent among
 *      convergent ones -> diverges; otherwise unknown.
 *   3. Hypergeometric terms (rational in k, c^k, Factorial / Gamma / Binomial /
 *      Pochhammer of linear arguments, integer powers of these): the term
 *      ratio r(k) is built EXACTLY factor by factor (no Simplify -- the cost
 *      trap documented in sum_gosper.c), then the ratio test with Raabe's test
 *      on the unit circle: r ~ L (1 - a/k): |L| < 1 converges, |L| > 1
 *      diverges; L = 1 converges iff a > 1; another unimodular L iff a > 0
 *      (|t_k| ~ k^-a decays monotonically, Dirichlet / Leibniz).
 *   4. Algebraic-log terms (k^alpha, Log[P(k)]^m, (-1)^k, c^k, bounded
 *      Sin / Cos of a linear argument, Log of any power-log factor
 *      (Log[k Log[k]]), H(u) ~ u for a one-signed u -> 0 (Log[1 + u],
 *      Sin / Tan / ArcTan / ArcTanh / ... of u), a sum with one
 *      strictly dominant term): the p-test / Bertrand's test on the
 *      growth k^ad Log[k]^lg; with an alternating or oscillating factor only
 *      the term test (terms not tending to 0 diverge) and absolute
 *      convergence are decisive, plus Leibniz for a monotone (-1)^k term.
 *      sum_comparison_convergence exports the absolute form of the verdict
 *      for NSum's comparison of arithmetic summands with this model.
 *
 * Product tests: Prod f converges to a nonzero limit iff f -> 1 and Sum (f-1)
 * converges (with Sum (f-1)^2 when f - 1 alternates).  The verdicts follow
 * the reference: a product that tends to 0 IS evaluated (to 0, no message);
 * one that tends to Infinity or has no limit is Product::div.
 */

#include "sum_internal.h"
#include "sum.h"
#include "sum_conv.h"
#include "sym_names.h"
#include "eval.h"
#include "expr.h"
#include "core.h"   /* tc_register_unwind_counter */
#include <math.h>
#include <stdlib.h>
#include <string.h>

#define SC_MAX_FACTORIAL_SLOPE 16     /* Factorial[a k + b] ratio: a factors */
#define SC_LIMIT_SECONDS 2            /* budget of one internal Limit call  */

static bool sc_head(const Expr* e, const char* h) {
    return e && e->type == EXPR_FUNCTION && e->data.function.head
        && e->data.function.head->type == EXPR_SYMBOL
        && e->data.function.head->data.symbol.name == h;
}

static bool sc_is_int(const Expr* e, int64_t v) {
    return e && e->type == EXPR_INTEGER && e->data.integer == v;
}

/* Numeric value of a var-free expression as re + i im; false when not numeric. */
static bool sc_num(Expr* e, double* re, double* im) {
    Expr* n = sum_eval("N", (Expr*[]){ expr_copy(e) }, 1);
    bool ok = false;
    *re = 0; *im = 0;
    if (n && n->type == EXPR_REAL) { *re = n->data.real; ok = true; }
    else if (n && n->type == EXPR_INTEGER) { *re = (double)n->data.integer; ok = true; }
    else if (sc_head(n, SYM_Complex) && n->data.function.arg_count == 2) {
        Expr* a = n->data.function.args[0];
        Expr* b = n->data.function.args[1];
        if ((a->type == EXPR_REAL || a->type == EXPR_INTEGER)
            && (b->type == EXPR_REAL || b->type == EXPR_INTEGER)) {
            *re = a->type == EXPR_REAL ? a->data.real : (double)a->data.integer;
            *im = b->type == EXPR_REAL ? b->data.real : (double)b->data.integer;
            ok = true;
        }
    }
    if (n) expr_free(n);
    return ok && isfinite(*re) && isfinite(*im);
}

static bool sc_polyq(Expr* e, Expr* k) {
    Expr* r = sum_eval("PolynomialQ", (Expr*[]){ expr_copy(e), expr_copy(k) }, 2);
    bool yes = r && r->type == EXPR_SYMBOL && r->data.symbol.name == SYM_True;
    if (r) expr_free(r);
    return yes;
}

/* Degree of a polynomial in k (-1 when not a machine integer). */
static int64_t sc_degree(Expr* p, Expr* k) {
    Expr* d = sum_eval("Exponent", (Expr*[]){ expr_copy(p), expr_copy(k) }, 2);
    int64_t v = (d && d->type == EXPR_INTEGER) ? d->data.integer : -1;
    if (d) expr_free(d);
    return v;
}

static Expr* sc_coeff(Expr* p, Expr* k, int64_t j) {
    Expr* ex = sum_eval("Expand", (Expr*[]){ expr_copy(p) }, 1);
    return sum_eval("Coefficient", (Expr*[]){ ex, expr_copy(k), sum_int(j) }, 3);
}

/* a k + b with a, b free of k: sets owned *a, *b. */
static bool sc_linear(Expr* e, Expr* k, Expr** a, Expr** b) {
    if (!sc_polyq(e, k) || sc_degree(e, k) != 1) return false;
    *a = sc_coeff(e, k, 1);
    *b = sc_coeff(e, k, 0);
    return true;
}

/* ------------------------------------------------------------------ */
/*  Exact term ratio of a hypergeometric term                          */
/* ------------------------------------------------------------------ */

static Expr* sc_shift(Expr* e, Expr* k) {
    Expr* kp1 = expr_new_function(expr_new_symbol(SYM_Plus),
                    (Expr*[]){ expr_copy(k), sum_int(1) }, 2);
    Expr* r = sum_subst(e, k, kp1);
    expr_free(kp1);
    return r;
}

static Expr* sc_div(Expr* a, Expr* b) {   /* consumes a, b */
    return sum_eval("Times", (Expr*[]){ a,
        expr_new_function(expr_new_symbol(SYM_Power), (Expr*[]){ b, sum_int(-1) }, 2) }, 2);
}

/* Prod_{j=j0}^{j1} (x + j) for owned x (consumed); j0 <= j1. */
static Expr* sc_rising(Expr* x, int64_t j0, int64_t j1) {
    size_t n = (size_t)(j1 - j0 + 1), w = 0;
    Expr** f = malloc(sizeof(Expr*) * n);
    for (int64_t j = j0; j <= j1; j++)
        f[w++] = expr_new_function(expr_new_symbol(SYM_Plus),
                     (Expr*[]){ expr_copy(x), sum_int(j) }, 2);
    expr_free(x);
    Expr* t = expr_new_function(expr_new_symbol(SYM_Times), f, w);
    free(f);
    return t;
}

static Expr* sc_ratio(Expr* f, Expr* k);

/* Gamma[x] with x = a k + b (a a positive machine integer): the ratio
 * Gamma[x + a]/Gamma[x] = Prod_{j=0}^{a-1} (x + j); `shift0` = 1 for a
 * Factorial (x! = Gamma[x + 1]). */
static Expr* sc_gamma_ratio(Expr* x, Expr* k, int64_t shift0) {
    Expr *a = NULL, *b = NULL;
    if (!sc_linear(x, k, &a, &b)) return NULL;
    bool ok = a->type == EXPR_INTEGER && a->data.integer != 0 &&
              a->data.integer >= -SC_MAX_FACTORIAL_SLOPE &&
              a->data.integer <= SC_MAX_FACTORIAL_SLOPE;
    int64_t av = ok ? a->data.integer : 0;
    expr_free(a); expr_free(b);
    if (!ok) return NULL;
    if (av > 0) return sc_rising(expr_copy(x), shift0, shift0 + av - 1);
    /* a decreasing argument x = -m k + b (Binomial[c, k] has (c - k)!):
     * Gamma[y - m]/Gamma[y] = 1/Prod_{j=1}^{m} (y - j), y = x + shift0 */
    return sc_div(sum_int(1), sc_rising(expr_copy(x), shift0 + av, shift0 - 1));
}

static Expr* sc_ratio_factor(Expr* e, Expr* k) {
    if (sum_free_of(e, k)) return sum_int(1);
    if (sc_polyq(e, k)) return sc_div(sc_shift(e, k), expr_copy(e));
    if (sc_head(e, SYM_Power) && e->data.function.arg_count == 2) {
        Expr* base = e->data.function.args[0];
        Expr* ex = e->data.function.args[1];
        if (ex->type == EXPR_INTEGER) {
            Expr* rb = sc_ratio(base, k);
            if (!rb) return NULL;
            return sum_eval("Power", (Expr*[]){ rb, expr_copy(ex) }, 2);
        }
        if (sum_free_of(base, k)) {             /* c^(a k + b): ratio c^a */
            Expr *a = NULL, *b = NULL;
            if (!sc_linear(ex, k, &a, &b)) return NULL;
            expr_free(b);
            return sum_eval("Power", (Expr*[]){ expr_copy(base), a }, 2);
        }
        return NULL;
    }
    if (e->type != EXPR_FUNCTION || e->data.function.arg_count < 1) return NULL;
    Expr* x = e->data.function.args[0];
    if (sc_head(e, SYM_Factorial) && e->data.function.arg_count == 1)
        return sc_gamma_ratio(x, k, 1);
    if (sc_head(e, SYM_Gamma) && e->data.function.arg_count == 1)
        return sc_gamma_ratio(x, k, 0);
    if (sc_head(e, SYM_Pochhammer) && e->data.function.arg_count == 2
        && sum_free_of(x, k)) {                 /* (c)_m = Gamma[c + m]/Gamma[c] */
        Expr* cm = sum_eval("Plus", (Expr*[]){ expr_copy(x), expr_copy(e->data.function.args[1]) }, 2);
        Expr* r = sc_gamma_ratio(cm, k, 0);
        expr_free(cm);
        return r;
    }
    if (sc_head(e, SYM_Binomial) && e->data.function.arg_count == 2) {
        Expr* y = e->data.function.args[1];
        Expr* xmy = sum_eval("Plus", (Expr*[]){ expr_copy(x),
                        expr_new_function(expr_new_symbol(SYM_Times),
                            (Expr*[]){ sum_int(-1), expr_copy(y) }, 2) }, 2);
        /* x!/(y! (x - y)!), each factorial with a k-free or rising argument */
        Expr* parts[3] = { x, y, xmy };
        Expr* acc = sum_int(1);
        for (int i = 0; i < 3 && acc; i++) {
            Expr* r = sum_free_of(parts[i], k) ? sum_int(1) : sc_gamma_ratio(parts[i], k, 1);
            if (!r) { expr_free(acc); acc = NULL; break; }
            acc = i == 0 ? sum_eval("Times", (Expr*[]){ acc, r }, 2) : sc_div(acc, r);
        }
        expr_free(xmy);
        return acc;
    }
    return NULL;
}

/* Exact rational term ratio f(k+1)/f(k), or NULL when f is not recognised as
 * a hypergeometric term. */
static Expr* sc_ratio(Expr* f, Expr* k) {
    if (sc_head(f, SYM_Times)) {
        Expr* acc = sum_int(1);
        for (size_t i = 0; i < f->data.function.arg_count; i++) {
            Expr* r = sc_ratio_factor(f->data.function.args[i], k);
            if (!r) { expr_free(acc); return NULL; }
            acc = sum_eval("Times", (Expr*[]){ acc, r }, 2);
        }
        return acc;
    }
    if (sc_head(f, SYM_Plus)) {
        /* a rational function written as a sum of fractions */
        Expr* tg = sum_eval("Together", (Expr*[]){ expr_copy(f) }, 1);
        Expr* num = sum_eval("Numerator", (Expr*[]){ expr_copy(tg) }, 1);
        Expr* den = sum_eval("Denominator", (Expr*[]){ tg }, 1);
        Expr* r = NULL;
        if (sc_polyq(num, k) && sc_polyq(den, k))
            r = sc_div(sc_div(sc_shift(num, k), expr_copy(num)),
                       sc_div(sc_shift(den, k), expr_copy(den)));
        expr_free(num); expr_free(den);
        return r;
    }
    return sc_ratio_factor(f, k);
}

Expr* sum_term_ratio(Expr* f, Expr* k) {
    if (!f || !k || k->type != EXPR_SYMBOL) return NULL;
    return sc_ratio(f, k);
}

/* Ratio test + Raabe on r = N/D. */
static SumConvergence sc_ratio_test(Expr* ratio, Expr* k) {
    Expr* tg = sum_eval("Together", (Expr*[]){ expr_copy(ratio) }, 1);
    Expr* num = sum_eval("Numerator", (Expr*[]){ expr_copy(tg) }, 1);
    Expr* den = sum_eval("Denominator", (Expr*[]){ tg }, 1);
    SumConvergence v = SUM_CONV_UNKNOWN;
    if (!sc_polyq(num, k) || !sc_polyq(den, k)) goto done;
    int64_t p = sc_degree(num, k), q = sc_degree(den, k);
    if (p < 0 || q < 0) goto done;
    if (p > q) { v = SUM_CONV_NO; goto done; }        /* |r| -> Infinity */
    if (p < q) { v = SUM_CONV_YES; goto done; }       /* r -> 0          */
    {
        Expr* lcN = sc_coeff(num, k, p);
        Expr* lcD = sc_coeff(den, k, q);
        Expr* L = sum_eval("Times", (Expr*[]){ expr_copy(lcN),
            expr_new_function(expr_new_symbol(SYM_Power), (Expr*[]){ expr_copy(lcD), sum_int(-1) }, 2) }, 2);
        double lr, li;
        bool numeric = sc_num(L, &lr, &li);
        expr_free(L);
        if (numeric) {
            double m = hypot(lr, li);
            if (m < 1.0 - 1e-12) v = SUM_CONV_YES;
            else if (m > 1.0 + 1e-12) v = SUM_CONV_NO;
            else if (p >= 1) {
                /* r = L (1 - a/k + ...), a = sub_D/lc_D - sub_N/lc_N */
                Expr* sN = sc_coeff(num, k, p - 1);
                Expr* sD = sc_coeff(den, k, q - 1);
                Expr* a = sum_eval("Plus", (Expr*[]){
                    sc_div(sD, expr_copy(lcD)),
                    expr_new_function(expr_new_symbol(SYM_Times),
                        (Expr*[]){ sum_int(-1), sc_div(sN, expr_copy(lcN)) }, 2) }, 2);
                double ar, ai;
                if (sc_num(a, &ar, &ai) && fabs(ai) < 1e-12) {
                    bool l_is_one = fabs(lr - 1.0) < 1e-12 && fabs(li) < 1e-12;
                    double crit = l_is_one ? 1.0 : 0.0;
                    v = ar > crit + 1e-12 ? SUM_CONV_YES : SUM_CONV_NO;
                    /* a exactly at the threshold with L = 1 (Sum 1/(k log k)-
                     * like terms do not reach here: they are not
                     * hypergeometric), a = 1 is the harmonic series. */
                }
                expr_free(a);
            } else {
                /* constant ratio on the unit circle: |t_k| constant, no decay */
                v = SUM_CONV_NO;
            }
        }
        expr_free(lcN); expr_free(lcD);
    }
done:
    expr_free(num); expr_free(den);
    return v;
}

/* ------------------------------------------------------------------ */
/*  Algebraic-log growth: |t_k| ~ C g^k k^ad Log[k]^lg                 */
/* ------------------------------------------------------------------ */

typedef SumGrowth ScGrowth;      /* declared in sum.h */

static bool sc_growth(Expr* e, Expr* k, ScGrowth* g);

/* The double `er` read off an EXACT rational exponent `ex` can round onto a
 * threshold of the p-test: (10^20 + 1)/10^20 is exactly 1.0 as a double, so
 * k^-((10^20 + 1)/10^20) read as k^-1, the harmonic series, and Sum held it
 * with Sum::div although it converges (it is Zeta[1 + 10^-20]).  When the
 * double differs from the exact value, move it a relative 1e-14 to the side
 * the exact value lies on: far from a threshold that changes nothing, and next
 * to one it lands inside the verdict's undecided band, which is the truth --
 * a double test cannot decide it, so the exact closed-form stages run. */
static double sc_exact_order(const Expr* ex, double er) {
    if (!sc_head(ex, SYM_Rational) || ex->data.function.arg_count != 2) return er;
    const Expr* n = ex->data.function.args[0];
    const Expr* d = ex->data.function.args[1];
    if (!expr_is_integer_like(n) || !expr_is_integer_like(d) || !isfinite(er)) return er;
    mpq_t qe, qd;
    mpq_init(qe); mpq_init(qd);
    mpz_t zn, zd;
    expr_to_mpz(n, zn);
    expr_to_mpz(d, zd);
    mpz_set(mpq_numref(qe), zn);
    mpz_set(mpq_denref(qe), zd);
    mpq_canonicalize(qe);
    mpz_clear(zn); mpz_clear(zd);
    mpq_set_d(qd, er);                      /* the double, exactly */
    int side = mpq_cmp(qe, qd);
    mpq_clear(qe); mpq_clear(qd);
    if (side == 0) return er;
    double step = 1e-14 * (fabs(er) > 1.0 ? fabs(er) : 1.0);
    return side > 0 ? er + step : er - step;
}

static bool sc_growth_power(Expr* base, Expr* ex, Expr* k, ScGrowth* g) {
    if (sum_free_of(base, k)) {                 /* c^(a k + b) */
        Expr *a = NULL, *b = NULL;
        if (!sc_linear(ex, k, &a, &b)) return false;
        expr_free(b);
        Expr* ca = sum_eval("Power", (Expr*[]){ expr_copy(base), a }, 2);
        double re, im;
        bool ok = sc_num(ca, &re, &im);
        expr_free(ca);
        if (!ok) return false;
        double m = hypot(re, im);
        if (fabs(m - 1.0) > 1e-12) { g->geo *= m; return true; }
        if (fabs(re + 1.0) < 1e-12 && fabs(im) < 1e-12) g->alt = true;
        else if (!(fabs(re - 1.0) < 1e-12 && fabs(im) < 1e-12)) g->osc = true;
        return true;
    }
    double er, ei;
    if (!sum_free_of(ex, k) || !sc_num(ex, &er, &ei) || fabs(ei) > 1e-12) return false;
    er = sc_exact_order(ex, er);
    ScGrowth gb = { 0, 0, 1, false, false };
    if (!sc_growth(base, k, &gb) || gb.alt || gb.osc || gb.geo != 1.0) return false;
    g->ad += er * gb.ad;
    g->lg += er * gb.lg;
    return true;
}

/* u -> 0, eventually of one sign (no (-1)^k, no oscillation): a function
 * H(u) ~ c u (Log[1 + u], ArcTanh[u], Sin[u], ...) grows like u. */
static bool sc_growth_small(Expr* u, Expr* k, ScGrowth* g) {
    ScGrowth gu = { 0, 0, 1, false, false };
    bool ok = sc_growth(u, k, &gu) && !gu.alt && !gu.osc &&
              (gu.geo < 1.0 - 1e-12 ||
               (fabs(gu.geo - 1.0) <= 1e-12 &&
                (gu.ad < -1e-12 || (fabs(gu.ad) <= 1e-12 && gu.lg < -1e-12))));
    if (!ok) return false;
    g->ad += gu.ad;
    g->lg += gu.lg;
    g->geo *= gu.geo;
    return true;
}

static bool sc_growth(Expr* e, Expr* k, ScGrowth* g) {
    if (sum_free_of(e, k)) return true;
    if (sc_polyq(e, k)) {
        int64_t d = sc_degree(e, k);
        if (d < 0) return false;
        g->ad += (double)d;
        return true;
    }
    if (sc_head(e, SYM_Times)) {
        for (size_t i = 0; i < e->data.function.arg_count; i++)
            if (!sc_growth(e->data.function.args[i], k, g)) return false;
        return true;
    }
    if (sc_head(e, SYM_Power) && e->data.function.arg_count == 2)
        return sc_growth_power(e->data.function.args[0], e->data.function.args[1], k, g);
    if (sc_head(e, SYM_Log) && e->data.function.arg_count == 1) {
        Expr* x = e->data.function.args[0];
        if (sc_polyq(x, k)) {
            if (sc_degree(x, k) < 1) return false;
            g->lg += 1.0;
            return true;
        }
        /* Log[x] with x ~ C k^a Log[k]^b, a != 0: |Log x| ~ |a| Log[k]
         * (Log[k Log[k]], the logarithm of the comparison model of a prime). */
        ScGrowth gx = { 0, 0, 1, false, false };
        if (sc_head(x, SYM_Plus) && x->data.function.arg_count >= 2 &&
            sc_is_int(x->data.function.args[0], 1)) {
            /* Log[1 + u] with u -> 0 of one sign: ~ u (an Euler-product
             * factor Log[1 - 1/Prime[k]^2], NProduct's logarithm).  The
             * canonical order puts the integer 1 first. */
            size_t m = x->data.function.arg_count - 1;
            Expr* u;
            if (m == 1) {
                u = expr_copy(x->data.function.args[1]);
            } else {
                Expr** a = malloc(sizeof(Expr*) * m);
                for (size_t i = 0; i < m; i++) a[i] = expr_copy(x->data.function.args[i + 1]);
                u = expr_new_function(expr_new_symbol(SYM_Plus), a, m);
                free(a);
            }
            bool ok = sc_growth_small(u, k, g);
            expr_free(u);
            return ok;
        }
        if (!sc_growth(x, k, &gx) || gx.alt || gx.osc || fabs(gx.geo - 1.0) > 1e-12 ||
            fabs(gx.ad) <= 1e-12)
            return false;
        g->lg += 1.0;
        return true;
    }
    if (sc_head(e, SYM_Plus)) {
        /* A sum with one strictly dominant term grows like that term (the
         * rest are o(it), so nothing can cancel it).  Every term must be
         * free of oscillation: a dominant k^-2 beside Sin[k] k^-3 is still
         * dominant, but the growth test reads no sign through a sum. */
        ScGrowth best = { 0, 0, 1, false, false };
        bool have = false, tie = false;
        for (size_t i = 0; i < e->data.function.arg_count; i++) {
            ScGrowth gt = { 0, 0, 1, false, false };
            if (!sc_growth(e->data.function.args[i], k, &gt) || gt.alt || gt.osc) return false;
            if (!have) { best = gt; have = true; continue; }
            int c = fabs(gt.geo - best.geo) > 1e-12 ? (gt.geo > best.geo ? 1 : -1)
                  : fabs(gt.ad - best.ad) > 1e-12 ? (gt.ad > best.ad ? 1 : -1)
                  : fabs(gt.lg - best.lg) > 1e-12 ? (gt.lg > best.lg ? 1 : -1) : 0;
            if (c > 0) { best = gt; tie = false; }
            else if (c == 0) tie = true;
        }
        if (!have || tie) return false;
        g->ad += best.ad;
        g->lg += best.lg;
        g->geo *= best.geo;
        return true;
    }
    if ((sc_head(e, SYM_Sin) || sc_head(e, SYM_Tan) || sc_head(e, SYM_Sinh) ||
         sc_head(e, SYM_Tanh) || sc_head(e, SYM_ArcSin) || sc_head(e, SYM_ArcTan) ||
         sc_head(e, SYM_ArcSinh) || sc_head(e, SYM_ArcTanh)) &&
        e->data.function.arg_count == 1 && !sc_polyq(e->data.function.args[0], k) &&
        sc_growth_small(e->data.function.args[0], k, g))
        return true;              /* H(u) ~ u at u = 0 (NProduct's 2 ArcTanh[g/(2 + g)]) */
    if ((sc_head(e, SYM_Sin) || sc_head(e, SYM_Cos)) && e->data.function.arg_count == 1) {
        Expr *a = NULL, *b = NULL;
        if (!sc_linear(e->data.function.args[0], k, &a, &b)) return false;
        double ar, ai;
        bool ok = sc_num(a, &ar, &ai) && fabs(ai) < 1e-12 && ar != 0.0;
        expr_free(a); expr_free(b);
        if (!ok) return false;
        /* a frequency a = n Pi is no oscillation at the integers: Sin[n Pi k + b]
         * = (-1)^(n k) Sin[b] there, identically 0 for Sin[Pi k] (whose
         * symbolic form the evaluator keeps), so the term test would call
         * Sum[Sin[Pi k]] divergent.  Not read. */
        double turns = ar / (4.0 * atan(1.0));
        if (fabs(turns - nearbyint(turns)) < 1e-9) return false;
        g->osc = true;
        return true;
    }
    return false;
}

/* The verdict of the growth.  `absolute`: accept only absolute convergence
 * (no Leibniz / Dirichlet step, whose monotonicity a comparison argument
 * cannot carry over). */
static SumConvergence sc_growth_verdict(const ScGrowth* g, bool absolute) {
    if (g->geo < 1.0 - 1e-12) return SUM_CONV_YES;     /* geometric decay dominates */
    if (g->geo > 1.0 + 1e-12) return SUM_CONV_NO;
    /* An order within rounding of a threshold but not on it (a machine
     * exponent k^-1.0000000000001, an exact 1 + 10^-13 read as a double) is
     * on neither side as far as this test can tell: the p-test and the term
     * test treat it as the boundary itself, which would call a convergent
     * series divergent.  Undecided. */
    {
        double d1 = fabs(g->ad + 1.0), d0 = fabs(g->ad), l1 = fabs(g->lg + 1.0), l0 = fabs(g->lg);
        if ((d1 > 0.0 && d1 <= 1e-12) || (d0 > 0.0 && d0 <= 1e-12) ||
            ((d1 <= 1e-12 || d0 <= 1e-12) && ((l1 > 0.0 && l1 <= 1e-12) || (l0 > 0.0 && l0 <= 1e-12))))
            return SUM_CONV_UNKNOWN;
    }
    bool no_decay = g->ad > 1e-12 || (fabs(g->ad) <= 1e-12 && g->lg >= -1e-12);
    if (no_decay) return SUM_CONV_NO;                  /* term test */
    /* p-test / Bertrand on |t_k| */
    bool abs_conv = g->ad < -1.0 - 1e-12 ||
                    (fabs(g->ad + 1.0) <= 1e-12 && g->lg < -1.0 - 1e-12);
    if (abs_conv) return SUM_CONV_YES;
    if (g->osc) return SUM_CONV_UNKNOWN;
    if (g->alt) return absolute ? SUM_CONV_UNKNOWN : SUM_CONV_YES;
    return SUM_CONV_NO;                                /* one sign, diverges */
}

static SumConvergence sc_growth_test(Expr* f, Expr* k) {
    ScGrowth g = { 0, 0, 1, false, false };
    if (!sc_growth(f, k, &g)) return SUM_CONV_UNKNOWN;
    return sc_growth_verdict(&g, false);
}

bool sum_term_growth(Expr* f, Expr* k, SumGrowth* g) {
    g->ad = 0; g->lg = 0; g->geo = 1; g->alt = false; g->osc = false;
    return f && k && k->type == EXPR_SYMBOL && sc_growth(f, k, g);
}

SumConvergence sum_comparison_convergence(Expr* f, Expr* k) {
    if (!f || !k || k->type != EXPR_SYMBOL) return SUM_CONV_UNKNOWN;
    ScGrowth g = { 0, 0, 1, false, false };
    if (sc_growth(f, k, &g)) return sc_growth_verdict(&g, true);
    if (!sc_head(f, SYM_Plus)) return SUM_CONV_UNKNOWN;
    size_t ndiv = 0;
    for (size_t i = 0; i < f->data.function.arg_count; i++) {
        ScGrowth gt = { 0, 0, 1, false, false };
        if (!sc_growth(f->data.function.args[i], k, &gt)) return SUM_CONV_UNKNOWN;
        SumConvergence v = sc_growth_verdict(&gt, true);
        if (v == SUM_CONV_UNKNOWN) return SUM_CONV_UNKNOWN;
        if (v == SUM_CONV_NO) ndiv++;
    }
    return ndiv == 0 ? SUM_CONV_YES : ndiv == 1 ? SUM_CONV_NO : SUM_CONV_UNKNOWN;
}

/* ------------------------------------------------------------------ */
/*  Series                                                              */
/* ------------------------------------------------------------------ */

/* A term the symbolic engine may settle for the gate: no parameter besides
 * the index (its answer is then True or False) and no machine real (whose
 * order the numeric tests deliberately leave undecided near a threshold). */
static bool sc_engine_term(const Expr* e, const Expr* k) {
    if (!e) return false;
    if (e->type == EXPR_REAL) return false;
    if (e->type == EXPR_SYMBOL) {
        if (e->data.symbol.name == k->data.symbol.name) return true;
        Expr* q = sum_eval("NumericQ", (Expr*[]){ expr_copy((Expr*)e) }, 1);
        bool num = q && q->type == EXPR_SYMBOL && q->data.symbol.name == SYM_True;
        if (q) expr_free(q);
        return num;
    }
    if (e->type != EXPR_FUNCTION) return true;
    for (size_t i = 0; i < e->data.function.arg_count; i++)
        if (!sc_engine_term(e->data.function.args[i], k)) return false;
    return true;
}

static SumConvergence sc_series_convergence_tests(Expr* f, Expr* k);

/* The numeric tests first (cheap, and their verdicts are the gate's
 * contract); when they are undecided on a parameter-free term, the symbolic
 * engine of SumConvergence (sum_conv_cond.c) -- its True / False is a proof. */
/* >0 while the symbolic engine runs: it is not re-entered from inside itself.
 * Registered with TimeConstrained (sum_converge_init), whose timeout jump
 * would otherwise skip the decrement and switch the engine off for the rest
 * of the session. */
static int g_sc_engine_depth = 0;

void sum_converge_init(void) {
    tc_register_unwind_counter(&g_sc_engine_depth);
}

SumConvergence sum_series_convergence(Expr* f, Expr* k) {
    SumConvergence v = sc_series_convergence_tests(f, k);
    if (v != SUM_CONV_UNKNOWN || !f || !k || k->type != EXPR_SYMBOL || g_sc_engine_depth > 0 ||
        !sc_engine_term(f, k))
        return v;
    g_sc_engine_depth++;
    Expr* c = sum_conv_condition(f, k, NULL);
    g_sc_engine_depth--;
    if (c) {
        if (c->type == EXPR_SYMBOL && c->data.symbol.name == SYM_True) v = SUM_CONV_YES;
        else if (c->type == EXPR_SYMBOL && c->data.symbol.name == SYM_False) v = SUM_CONV_NO;
        expr_free(c);
    }
    return v;
}

static SumConvergence sc_series_convergence_tests(Expr* f, Expr* k) {
    if (!f || k->type != EXPR_SYMBOL) return SUM_CONV_UNKNOWN;
    if (sum_free_of(f, k)) {
        if (sc_is_int(f, 0)) return SUM_CONV_YES;
        double re, im;
        if (sc_num(f, &re, &im) && (re != 0.0 || im != 0.0)) return SUM_CONV_NO;
        return SUM_CONV_UNKNOWN;
    }
    /* A periodic coefficient the tests below cannot read (Mod[k, 3]/k): by
     * residue class (sum_periodic.c). */
    {
        SumConvergence pv = sum_periodic_convergence(f, k);
        if (pv != SUM_CONV_UNKNOWN) return pv;
    }
    Expr* ratio = sc_ratio(f, k);
    if (ratio) {
        SumConvergence v = sc_ratio_test(ratio, k);
        expr_free(ratio);
        if (v != SUM_CONV_UNKNOWN) return v;
    }
    SumConvergence v = sc_growth_test(f, k);
    if (v != SUM_CONV_UNKNOWN || !sc_head(f, SYM_Plus)) return v;
    /* A sum of terms: all convergent -> converges; exactly one divergent
     * among convergent ones -> diverges (it cannot cancel). */
    size_t ndiv = 0;
    for (size_t i = 0; i < f->data.function.arg_count; i++) {
        Expr* t = f->data.function.args[i];
        SumConvergence vt = SUM_CONV_UNKNOWN;
        Expr* rt = sc_ratio(t, k);
        if (rt) { vt = sc_ratio_test(rt, k); expr_free(rt); }
        if (vt == SUM_CONV_UNKNOWN) vt = sc_growth_test(t, k);
        if (vt == SUM_CONV_UNKNOWN) return SUM_CONV_UNKNOWN;
        if (vt == SUM_CONV_NO) ndiv++;
    }
    return ndiv == 0 ? SUM_CONV_YES : ndiv == 1 ? SUM_CONV_NO : SUM_CONV_UNKNOWN;
}

/* ------------------------------------------------------------------ */
/*  Products                                                            */
/* ------------------------------------------------------------------ */

/* Heads under which Limit is a sound and bounded question. */
static bool sc_limit_safe(const Expr* e) {
    if (e->type != EXPR_FUNCTION) return true;
    const Expr* h = e->data.function.head;
    if (h->type != EXPR_SYMBOL) return false;
    const char* n = h->data.symbol.name;
    if (!(n == SYM_Plus || n == SYM_Times || n == SYM_Power || n == SYM_Log
          || n == SYM_Sin || n == SYM_Cos || n == SYM_Tan || n == SYM_Sinh
          || n == SYM_Cosh || n == SYM_Tanh || n == SYM_ArcTan
          || n == SYM_Rational || n == SYM_Complex)) return false;
    for (size_t i = 0; i < e->data.function.arg_count; i++)
        if (!sc_limit_safe(e->data.function.args[i])) return false;
    return true;
}

/* Internal`CPUTimeConstrained[Limit[e, k -> Infinity], budget]; owned result
 * or NULL.  CPU time, not elapsed: whether the Limit closes decides the
 * convergence verdict, which must not depend on machine load. */
static Expr* sc_limit(Expr* e, Expr* k) {
    Expr* rule = expr_new_function(expr_new_symbol(SYM_Rule),
                     (Expr*[]){ expr_copy(k), expr_new_symbol(SYM_Infinity) }, 2);
    Expr* lim = expr_new_function(expr_new_symbol(SYM_Limit),
                    (Expr*[]){ expr_copy(e), rule }, 2);
    Expr* r = sum_eval(SYM_CPUTimeConstrained, (Expr*[]){ lim, sum_int(SC_LIMIT_SECONDS),
                                                           expr_new_symbol(SYM_Indeterminate) }, 3);
    return r;
}

static bool sc_is_sym(const Expr* e, const char* s) {
    return e && e->type == EXPR_SYMBOL && e->data.symbol.name == s;
}

/* Classify a numeric limit L of the factor: 1 -> needs the next order. */
static ProductConvergence sc_classify_limit(Expr* L, bool* is_one) {
    *is_one = false;
    if (sc_is_sym(L, SYM_Infinity) || sc_is_sym(L, SYM_ComplexInfinity)
        || sc_head(L, SYM_DirectedInfinity)) return PROD_CONV_DIV;
    if (sc_head(L, SYM_Times) && L->data.function.arg_count == 2
        && sc_is_int(L->data.function.args[0], -1)
        && sc_is_sym(L->data.function.args[1], SYM_Infinity)) return PROD_CONV_DIV;
    double re, im;
    if (!sc_num(L, &re, &im)) return PROD_CONV_UNKNOWN;
    double m = hypot(re, im);
    if (m < 1.0 - 1e-12) return PROD_CONV_ZERO;
    if (fabs(re - 1.0) < 1e-12 && fabs(im) < 1e-12) { *is_one = true; return PROD_CONV_UNKNOWN; }
    return PROD_CONV_DIV;   /* |L| > 1, or unimodular L != 1: no limit */
}

/* Prod (1 + g) with g -> 0: decided by the series of g. */
int sum_divergence_direction(Expr* f, Expr* k);
static ProductConvergence sc_product_tail(Expr* f, Expr* k) {
    Expr* g = sum_eval("Plus", (Expr*[]){ expr_copy(f), sum_int(-1) }, 2);
    ProductConvergence v = PROD_CONV_UNKNOWN;
    SumConvergence sg = sum_series_convergence(g, k);
    if (sg == SUM_CONV_YES) {
        /* An alternating g also needs Sum g^2 (Prod (1 + (-1)^k/Sqrt[k]) -> 0).
         * Log[1 + g] = g - g^2/2 + O(|g|^3): with Sum g convergent and
         * Sum |g|^3 too (|g| ~ k^ad, ad < -1/3), Sum Log[1 + g] tends to
         * -Infinity exactly when Re Sum g^2 tends to +Infinity -- a real g, or
         * any g whose square has a leading coefficient with Re > 0 -- and to
         * +Infinity when it tends to -Infinity (g = I/Sqrt[k]). */
        Expr* g2 = sum_eval("Expand", (Expr*[]){ sum_eval("Power", (Expr*[]){ expr_copy(g), sum_int(2) }, 2) }, 1);
        SumConvergence s2 = sum_series_convergence(g2, k);
        if (s2 == SUM_CONV_YES) v = PROD_CONV_YES;
        else if (s2 == SUM_CONV_NO) {
            ScGrowth gg = { 0, 0, 1, false, false };
            int d = sc_growth(g, k, &gg) && gg.ad < -1.0 / 3.0 - 1e-12
                        ? sum_divergence_direction(g2, k) : 0;
            v = d > 0 ? PROD_CONV_ZERO : d < 0 ? PROD_CONV_DIV : PROD_CONV_UNKNOWN;
        }
        expr_free(g2);
    }
    if (v == PROD_CONV_UNKNOWN && sc_limit_safe(g)) {
        /* g ~ lambda/k: |prod| ~ n^Re[lambda].  Re[lambda] > 0 -> Infinity,
         * Re[lambda] < 0 -> 0 whatever Im[lambda] does to the argument
         * (Prod (1 - 1/k + I/k): |f|^2 = 1 - 2/k + 2/k^2, modulus ~ 1/n),
         * Re[lambda] = 0 with Im[lambda] != 0 -> unit-modulus partial
         * products whose argument ~ Im[lambda] Log[n] has no limit. */
        Expr* kg = sum_eval("Times", (Expr*[]){ expr_copy(k), expr_copy(g) }, 2);
        Expr* lam = sc_limit(kg, k);
        expr_free(kg);
        double re, im;
        const double eps = 1e-12;
        if (lam && sc_num(lam, &re, &im)) {
            if (re > eps) v = PROD_CONV_DIV;
            else if (re < -eps) v = PROD_CONV_ZERO;
            else if (fabs(im) > eps) v = PROD_CONV_DIV;
        } else if (lam && sum_free_of(lam, k) && !sc_head(lam, SYM_Limit)
                   && !sc_head(lam, SYM_DirectedInfinity) && !sc_head(lam, SYM_Interval)) {
            /* A symbolic lambda: its sign under $Assumptions (Product's
             * Assumptions option): Prod (k + a)/(k + b) with a < b is 0. */
            Expr* rl = sum_eval("Refine", (Expr*[]){ sum_eval("Less", (Expr*[]){
                           sum_eval("Re", (Expr*[]){ expr_copy(lam) }, 1), sum_int(0) }, 2) }, 1);
            Expr* rg = sum_eval("Refine", (Expr*[]){ sum_eval("Greater", (Expr*[]){
                           sum_eval("Re", (Expr*[]){ expr_copy(lam) }, 1), sum_int(0) }, 2) }, 1);
            if (rl->type == EXPR_SYMBOL && rl->data.symbol.name == SYM_True) v = PROD_CONV_ZERO;
            else if (rg->type == EXPR_SYMBOL && rg->data.symbol.name == SYM_True) v = PROD_CONV_DIV;
            expr_free(rl); expr_free(rg);
        }
        if (lam) expr_free(lam);
    }
    expr_free(g);
    return v;
}

/* The term test (a factor tending to 1 is necessary), read off the growth
 * |f| ~ C geo^k k^ad Log[k]^lg: any order away from 0 decides |f| -> 0 or
 * Infinity; a bounded alternating f = (-1)^k g needs |C|, the limit of
 * f^2 with the unit sign dropped -- |C| > 1 grows, |C| < 1 tends to 0, and
 * |C| = 1 has the factors -> +-1 alternately, so the partial products keep
 * flipping sign: no limit (NProduct[(-1)^k 2] used to return a number).
 * A non-alternating bounded f is left to the Limit test of
 * product_convergence, which reads its value. */
static Expr* sc_drop_unit_geometric(Expr* e, Expr* k);
ProductConvergence product_term_test(Expr* f, Expr* k, bool* grows) {
    *grows = false;
    if (!f || !k || k->type != EXPR_SYMBOL || sum_free_of(f, k)) return PROD_CONV_UNKNOWN;
    ScGrowth g = { 0, 0, 1, false, false };
    if (!sc_growth(f, k, &g) || g.osc) return PROD_CONV_UNKNOWN;
    const double eps = 1e-12;
    int ord = g.geo > 1.0 + eps ? 1 : g.geo < 1.0 - eps ? -1
            : g.ad > eps ? 1 : g.ad < -eps ? -1
            : g.lg > eps ? 1 : g.lg < -eps ? -1 : 0;
    if (ord > 0) { *grows = true; return PROD_CONV_DIV; }
    if (ord < 0) return PROD_CONV_ZERO;
    if (!g.alt) return PROD_CONV_UNKNOWN;
    Expr* f2 = sum_eval("Expand", (Expr*[]){
        sum_eval("Power", (Expr*[]){ expr_copy(f), sum_int(2) }, 2) }, 1);
    Expr* f2u = sc_drop_unit_geometric(f2, k);
    expr_free(f2);
    ProductConvergence v = PROD_CONV_UNKNOWN;
    Expr* L = sc_limit_safe(f2u) ? sc_limit(f2u, k) : NULL;
    expr_free(f2u);
    double re, im;
    if (L && sc_num(L, &re, &im) && fabs(im) < eps) {
        if (re > 1.0 + eps) { *grows = true; v = PROD_CONV_DIV; }
        else if (re < 1.0 - eps) v = PROD_CONV_ZERO;
        else if (fabs(re - 1.0) <= eps) v = PROD_CONV_DIV;      /* +-1 alternately */
    }
    if (L) expr_free(L);
    return v;
}

ProductConvergence product_convergence(Expr* f, Expr* k) {
    if (!f || k->type != EXPR_SYMBOL) return PROD_CONV_UNKNOWN;
    if (sum_free_of(f, k)) {
        if (sc_is_int(f, 1)) return PROD_CONV_YES;
        double re, im;
        if (!sc_num(f, &re, &im)) return PROD_CONV_UNKNOWN;
        return hypot(re, im) < 1.0 - 1e-12 ? PROD_CONV_ZERO : PROD_CONV_DIV;
    }
    /* Rational in k with numeric leading behaviour: decided exactly. */
    Expr* tg = sum_eval("Together", (Expr*[]){ expr_copy(f) }, 1);
    Expr* num = sum_eval("Numerator", (Expr*[]){ expr_copy(tg) }, 1);
    Expr* den = sum_eval("Denominator", (Expr*[]){ tg }, 1);
    ProductConvergence v = PROD_CONV_UNKNOWN;
    if (sc_polyq(num, k) && sc_polyq(den, k)) {
        int64_t p = sc_degree(num, k), q = sc_degree(den, k);
        if (p >= 0 && q >= 0) {
            if (p > q) v = PROD_CONV_DIV;
            else if (p < q) v = PROD_CONV_ZERO;
            else {
                Expr* L = sc_div(sc_coeff(num, k, p), sc_coeff(den, k, q));
                bool one = false;
                v = sc_classify_limit(L, &one);
                expr_free(L);
                if (one) v = sc_product_tail(f, k);
            }
        }
        expr_free(num); expr_free(den);
        return v;
    }
    expr_free(num); expr_free(den);
    /* f = 1 + g with g's growth readable and decaying -- a (-1)^k or a
     * bounded oscillation allowed, which Limit cannot read -- tends to 1. */
    {
        Expr* g = sum_eval("Plus", (Expr*[]){ expr_copy(f), sum_int(-1) }, 2);
        ScGrowth gg = { 0, 0, 1, false, false };
        const double eps = 1e-12;
        bool to1 = sc_growth(g, k, &gg) &&
                   (gg.geo < 1.0 - eps ||
                    (fabs(gg.geo - 1.0) <= eps &&
                     (gg.ad < -eps || (fabs(gg.ad) <= eps && gg.lg < -eps))));
        expr_free(g);
        if (to1) return sc_product_tail(f, k);
    }
    {
        bool grows;
        ProductConvergence tt = product_term_test(f, k, &grows);
        if (tt != PROD_CONV_UNKNOWN) return tt;
    }
    if (!sc_limit_safe(f)) return PROD_CONV_UNKNOWN;
    Expr* L = sc_limit(f, k);
    bool one = false;
    if (L) { v = sc_classify_limit(L, &one); expr_free(L); }
    if (one) v = sc_product_tail(f, k);
    return v;
}

/* ------------------------------------------------------------------ */
/*  The direction of a divergent series                                 */
/* ------------------------------------------------------------------ */

/* Heads under which the leading-coefficient Limit below is a bounded
 * question: sc_limit_safe's, plus the H(u) ~ u heads the growth test reads
 * (NProduct's 2 ArcTanh[g/(2 + g)] logarithm). */
static bool sc_dir_limit_safe(const Expr* e) {
    if (e->type != EXPR_FUNCTION) return true;
    const Expr* h = e->data.function.head;
    if (h->type != EXPR_SYMBOL) return false;
    const char* n = h->data.symbol.name;
    if (!(n == SYM_Plus || n == SYM_Times || n == SYM_Power || n == SYM_Log
          || n == SYM_Sin || n == SYM_Tan || n == SYM_Sinh || n == SYM_Tanh
          || n == SYM_ArcSin || n == SYM_ArcTan || n == SYM_ArcSinh || n == SYM_ArcTanh
          || n == SYM_Rational || n == SYM_Complex)) return false;
    for (size_t i = 0; i < e->data.function.arg_count; i++)
        if (!sc_dir_limit_safe(e->data.function.args[i])) return false;
    return true;
}

/* e with every factor c^(a k + b) whose c^a is exactly 1 ((-1)^(2 k), the
 * square of an alternating term) replaced by its value c^b at the integers,
 * which Limit cannot see through. */
static Expr* sc_drop_unit_geometric(Expr* e, Expr* k) {
    if (e->type != EXPR_FUNCTION) return expr_copy(e);
    if (sc_head(e, SYM_Power) && e->data.function.arg_count == 2 &&
        sum_free_of(e->data.function.args[0], k) && !sum_free_of(e->data.function.args[1], k)) {
        Expr *a = NULL, *b = NULL;
        if (sc_linear(e->data.function.args[1], k, &a, &b)) {
            Expr* ca = sum_eval("Power", (Expr*[]){ expr_copy(e->data.function.args[0]), a }, 2);
            bool unit = sc_is_int(ca, 1);
            expr_free(ca);
            if (unit)
                return sum_eval("Power", (Expr*[]){ expr_copy(e->data.function.args[0]), b }, 2);
            expr_free(b);
        }
        return expr_copy(e);
    }
    size_t n = e->data.function.arg_count;
    Expr** a = malloc(sizeof(Expr*) * (n ? n : 1));
    for (size_t i = 0; i < n; i++) a[i] = sc_drop_unit_geometric(e->data.function.args[i], k);
    Expr* r = expr_new_function(expr_copy(e->data.function.head), a, n);
    free(a);
    return eval_and_free(r);
}

Expr* sum_drop_unit_geometric(Expr* e, Expr* k) {
    if (!e || !k || k->type != EXPR_SYMBOL) return e ? expr_copy(e) : NULL;
    return sc_drop_unit_geometric(e, k);
}

/* Is c^(a k + b) a sign of period 2 (c^a == -1)? */
static bool sc_is_period2_sign(Expr* e, Expr* k) {
    if (!sc_head(e, SYM_Power) || e->data.function.arg_count != 2 ||
        !sum_free_of(e->data.function.args[0], k) || sum_free_of(e->data.function.args[1], k))
        return false;
    Expr *a = NULL, *b = NULL;
    if (!sc_linear(e->data.function.args[1], k, &a, &b)) return false;
    expr_free(b);
    Expr* ca = sum_eval("Power", (Expr*[]){ expr_copy(e->data.function.args[0]), a }, 2);
    bool neg = sc_is_int(ca, -1);
    expr_free(ca);
    return neg;
}

static bool sc_has_sign(Expr* e, Expr* k, bool nonfactor_only, bool inside) {
    if (e->type != EXPR_FUNCTION) return false;
    if (sc_is_period2_sign(e, k)) return !nonfactor_only || inside;
    bool arith = sc_head(e, SYM_Times) || sc_head(e, SYM_Plus);
    for (size_t i = 0; i < e->data.function.arg_count; i++)
        if (sc_has_sign(e->data.function.args[i], k, nonfactor_only, inside || !arith))
            return true;
    return false;
}

bool sum_has_period2_sign(Expr* f, Expr* k, bool nonfactor_only) {
    if (!f || !k || k->type != EXPR_SYMBOL) return false;
    return sc_has_sign(f, k, nonfactor_only, false);
}

/* k^ad Log[k]^lg with the orders made exact (Rationalize). */
static Expr* sc_growth_model(Expr* k, double ad, double lg) {
    Expr* ea = sum_eval("Rationalize", (Expr*[]){ expr_new_real(ad) }, 1);
    Expr* el = sum_eval("Rationalize", (Expr*[]){ expr_new_real(lg) }, 1);
    Expr* lk = expr_new_function(expr_new_symbol(SYM_Log), (Expr*[]){ expr_copy(k) }, 1);
    return sum_eval("Times", (Expr*[]){
        expr_new_function(expr_new_symbol(SYM_Power), (Expr*[]){ expr_copy(k), ea }, 2),
        expr_new_function(expr_new_symbol(SYM_Power), (Expr*[]){ lk, el }, 2) }, 2);
}

int sum_divergence_direction(Expr* f, Expr* k) {
    if (!f || !k || k->type != EXPR_SYMBOL) return 0;
    double re, im;
    if (sum_free_of(f, k))
        return sc_num(f, &re, &im) && fabs(re) > 1e-12 * fabs(im)
                   ? (re > 0 ? 1 : -1) : 0;
    ScGrowth g = { 0, 0, 1, false, false };
    if (sc_growth(f, k, &g)) {
        /* Eventually t ~ C k^ad Log[k]^lg with C a nonzero constant (no
         * (-1)^k, oscillation or geometric factor, whose phase the growth
         * does not keep).  Only a divergent growth is asked about; Re t has
         * the same order when Re C != 0, so Re of the partial sums goes to
         * sign(Re C) Infinity.  C is the Limit of t over the model. */
        const double eps = 1e-12;
        if (g.alt || g.osc || fabs(g.geo - 1.0) > eps) return 0;
        bool div = g.ad > -1.0 + eps || (fabs(g.ad + 1.0) <= eps && g.lg >= -1.0 - eps);
        if (!div || !sc_dir_limit_safe(f)) return 0;
        Expr* model = sc_growth_model(k, g.ad, g.lg);
        Expr* q = sc_div(sc_drop_unit_geometric(f, k), model);
        Expr* C = sc_limit(q, k);
        expr_free(q);
        int dir = 0;
        if (C && sc_num(C, &re, &im) && isfinite(re) && isfinite(im) &&
            fabs(re) > 1e-12 * (fabs(re) + fabs(im)))
            dir = re > 0 ? 1 : -1;
        if (C) expr_free(C);
        return dir;
    }
    if (!sc_head(f, SYM_Plus)) return 0;
    /* one divergent term among convergent ones sets the direction */
    Expr* divt = NULL;
    for (size_t i = 0; i < f->data.function.arg_count; i++) {
        Expr* t = f->data.function.args[i];
        SumConvergence v = sum_series_convergence(t, k);
        if (v == SUM_CONV_UNKNOWN) return 0;
        if (v == SUM_CONV_NO) {
            if (divt) return 0;
            divt = t;
        }
    }
    return divt ? sum_divergence_direction(divt, k) : 0;
}
