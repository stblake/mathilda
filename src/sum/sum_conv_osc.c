/*
 * sum_conv_osc.c -- two oscillatory tiers of the convergence engine:
 * van der Corput (smooth non-linear phases) and Diophantine bounds (small
 * divisors |sin(q n)|).
 *
 * ---------------------------------------------------------------------------
 * Van der Corput.  Terms f(n) = A(n) Osc(phi(n)) with Osc in {E^(I .), Sin,
 * Cos}, phi(n) = c n^e + d (c real, nonzero; e > 0 not an integer) or
 * phi(n) = c n Log[n] + d, and a smooth positive amplitude
 * A(n) ~ C n^-alpha Log[n]^beta (alpha, beta real).  Sin / Cos are the two
 * exponentials E^(+-I phi), whose criteria coincide (c -> -c), so the
 * exponential case suffices.
 *
 *  0 < e < 1.  phi'(x) = c e x^(e-1) is monotone and tends to 0.  Van der
 *    Corput's lemma (Titchmarsh, Theory of the Riemann zeta-function, Lemma
 *    4.8, with a monotone weight by partial summation): when |phi'|/(2 Pi)
 *    <= theta < 1 on [N, M] and g is monotone,
 *        Sum_{N<n<=M} g(n) E^(I phi(n)) = Int_N^M g E^(I phi) + O(|g(N)| + |g(M)|).
 *    For g = A -> 0 the error tends to 0, so the series and the integral are
 *    Cauchy together: the series converges iff Int^oo A E^(I phi) does.
 *    With u = x^e the integral is (1/e) Int u^gamma (Log u / e)^beta E^(I c u) du,
 *    gamma = (1 - alpha)/e - 1, a Dirichlet integral: convergent iff its
 *    amplitude tends to 0, i.e. gamma < 0 or (gamma = 0 and beta < 0).  So
 *        converges  iff  alpha > 1 - e  or  (alpha = 1 - e and beta < 0)
 *    (alpha <= 0 is inside "diverges": there 1 - e > 0 >= alpha).  Exact.
 *
 *  1 < e < 2.  The second-derivative test (Titchmarsh, Thm 5.9): for
 *    lambda <= |f''| <= h lambda on an interval of length L,
 *    Sum e(f(n)) << h L lambda^(1/2) + lambda^(-1/2).  On [N, 2N],
 *    f = phi/(2 Pi), lambda ~ N^(e-2): the block sums are << N^(e/2) (the
 *    larger term for e > 1), and partial summation against A ~ N^-alpha
 *    gives blocks << N^(e/2 - alpha), summable over N = 2^j iff
 *    alpha > e/2.  Sufficient only.  The term test gives divergence for
 *    alpha < 0, or alpha = 0 with beta >= 0 (the amplitude does not tend to
 *    0); the rest is not decided.
 *  2 < e < 3.  The third-derivative test (Thm 5.11): block sums
 *    << N lambda^(1/6) + N^(1/2) lambda^(-1/6), lambda ~ N^(e-3), i.e.
 *    << N^((e+3)/6); converges for alpha > (e + 3)/6.  Sufficient only.
 *  phi = c n Log n.  phi'' = c/x: lambda ~ 1/N, block sums << N^(1/2);
 *    converges for alpha > 1/2.  Sufficient only.
 *  Integer e >= 2 (polynomial phases) depend on the Diophantine nature of c
 *    and are not treated (alpha > 1, absolute convergence, is the engine's).
 *
 * ---------------------------------------------------------------------------
 * Diophantine.  Terms n^-p Log[n]^beta |T(q n)|^-k, T in {Sin, Cos, Tan,
 * Cot}, q a nonzero rational, k > 0 (an even integer power, Abs, or the
 * reciprocal forms Csc / Sec).  The irrationality measure of Pi is bounded:
 * mu(Pi) <= 7.103205334137... (Zeilberger and Zudilin, "The irrationality
 * measure of Pi is at most 7.103205334137...", Moscow J. Comb. Number Theory
 * 9 (2020) 407-419); a rational multiple pi/q has the same measure.  Then
 * |q n - m Pi| >> n^-(mu - 1 + eps) for the nearest m, hence
 * |sin(q n)|, |cos(q n)| >> n^-(mu - 1 + eps), and |tan|, |cot| are
 * bounded below by the same through 1/|cos|, 1/|sin| (|tan|^-1 = |cot| <=
 * 1/|sin|).  So |f| << n^(-p + k (mu - 1 + eps)) Log^beta, and
 *        converges (absolutely)  if  p > 1 + k (mu - 1)    (k = 2: p > 13.2064)
 *    using the checked-in bound MU = 7103205334138/10^12 >= mu(Pi).  For Sin
 *    and Cos, |T| <= 1 gives |f| >= n^-p Log^beta: divergent when that
 *    series diverges (p < 1, or p = 1 and beta >= -1).  For every T,
 *    Dirichlet's approximation theorem (Minkowski's inhomogeneous form for
 *    Cos) gives |T(q n)| < C/n infinitely often, so the term is
 *    >= c n^(k - p) Log^beta infinitely often: divergent when p < k, or
 *    p = k and beta >= 0 (1/(n^2 Sin[n]^2) diverges).  The range between --
 *    the Flint Hills series 1/(n^3 Sin[n]^2) is in it -- is open and stays
 *    undecided.  Answers are given only where they hold for every value of
 *    the parameters (the engine needs an iff).
 */

#include "sum_conv.h"
#include "sum_internal.h"
#include "sym_names.h"
#include "eval.h"
#include "expr.h"
#include "message.h"
#include <stdint.h>
#include <stdlib.h>
#include <string.h>

static Expr* cp(const Expr* e) { return expr_copy((Expr*)e); }
static Expr* mi(int64_t v) { return expr_new_integer(v); }
static Expr* ms(const char* s) { return expr_new_symbol(s); }
static Expr* fn(const char* h, Expr** a, size_t n) { return expr_new_function(ms(h), a, n); }
static Expr* fn1(const char* h, Expr* a) { return fn(h, (Expr*[]){ a }, 1); }
static Expr* fn2(const char* h, Expr* a, Expr* b) { return fn(h, (Expr*[]){ a, b }, 2); }
static Expr* ev(Expr* call) { Expr* r = evaluate(call); expr_free(call); return r; }
static bool hd(const Expr* e, const char* h) {
    return e && e->type == EXPR_FUNCTION && e->data.function.head &&
           e->data.function.head->type == EXPR_SYMBOL &&
           strcmp(e->data.function.head->data.symbol.name, h) == 0;
}
static size_t argc(const Expr* e) { return e->data.function.arg_count; }
static Expr* arg(const Expr* e, size_t i) { return e->data.function.args[i]; }
static bool is_sym(const Expr* e, const char* s) {
    return e && e->type == EXPR_SYMBOL && strcmp(e->data.symbol.name, s) == 0;
}
static bool is_int(const Expr* e, int64_t v) {
    return e && e->type == EXPR_INTEGER && e->data.integer == v;
}
static bool truthy(Expr* r) { bool t = is_sym(r, "True"); if (r) expr_free(r); return t; }

static bool decide(Expr* pred, Expr* as) {            /* consumes; provably true */
    Expr* r = ev(pred);
    if (is_sym(r, "True")) { expr_free(r); return true; }
    if (is_sym(r, "False") || !as) { expr_free(r); return false; }
    return truthy(ev(fn2("Refine", r, cp(as))));
}

static bool real_under(Expr* x, Expr* as) { return decide(fn2("Element", cp(x), ms("Reals")), as); }

/* The amplitude's record must be a pure k^-alpha Log^beta (alpha, beta real):
 * sets owned *alpha = -A, *beta = B. */
static bool amplitude(Expr* A, Expr* k, Expr* as, Expr** alpha, Expr** beta) {
    *alpha = NULL; *beta = NULL;
    SumScale s; sum_scale_init(&s);
    Expr* split = NULL;
    bool ok = sum_scale_read(A, k, as, &s, &split) && !s.zero && !s.rough && s.npw == 0 &&
              is_int(s.F, 0) && is_int(s.G, 1) && is_int(s.E, 0);
    if (split) expr_free(split);
    if (ok) ok = real_under(s.A, as) && real_under(s.B, as);
    if (ok) { *alpha = ev(fn2("Times", mi(-1), cp(s.A))); *beta = cp(s.B); }
    sum_scale_clear(&s);
    return ok;
}

/* The rest of a product after removing factor i (owned). */
static Expr* product_without(Expr* f, size_t at) {
    if (!hd(f, "Times")) return mi(1);
    size_t m = argc(f) - 1;
    Expr** a = malloc((m ? m : 1) * sizeof(Expr*));
    size_t w = 0;
    for (size_t j = 0; j < argc(f); j++) if (j != at) a[w++] = cp(arg(f, j));
    Expr* r = m == 0 ? mi(1) : ev(fn("Times", a, m));
    free(a);
    return r;
}

/* ------------------------------------------------------------------ */
/*  Van der Corput                                                      */
/* ------------------------------------------------------------------ */

typedef enum { PH_NONE, PH_POWER, PH_NLOGN } PhaseKind;

/* phi = c k^e + d (e > 0 non-integer, c real nonzero) or c k Log[k] + d. */
static PhaseKind phase_of(Expr* phi, Expr* k, Expr* as, Expr** e_out) {
    *e_out = NULL;
    Expr* ex = ev(fn1("Expand", cp(phi)));
    size_t nt = hd(ex, "Plus") ? argc(ex) : 1;
    PhaseKind kind = PH_NONE;
    int nk = 0;
    for (size_t i = 0; i < nt; i++) {
        Expr* t = hd(ex, "Plus") ? arg(ex, i) : ex;
        if (sum_free_of(t, k)) continue;
        if (++nk > 1) { kind = PH_NONE; break; }
        Expr* c = mi(1); Expr* mono = NULL;
        size_t nf = hd(t, "Times") ? argc(t) : 1;
        for (size_t j = 0; j < nf; j++) {
            Expr* g = hd(t, "Times") ? arg(t, j) : t;
            if (sum_free_of(g, k)) { c = ev(fn2("Times", c, cp(g))); continue; }
            mono = mono ? ev(fn2("Times", mono, cp(g))) : cp(g);
        }
        bool creal = real_under(c, as) && !truthy(ev(fn1("PossibleZeroQ", cp(c))));
        if (creal && mono) {
            if (hd(mono, "Power") && argc(mono) == 2 && expr_eq(arg(mono, 0), k) &&
                truthy(ev(fn1("NumericQ", cp(arg(mono, 1))))) &&
                truthy(ev(fn2("Greater", cp(arg(mono, 1)), mi(0)))) &&
                !truthy(ev(fn2("Element", cp(arg(mono, 1)), ms("Integers"))))) {
                kind = PH_POWER; *e_out = cp(arg(mono, 1));
            } else if (hd(mono, "Times") && argc(mono) == 2 && expr_eq(arg(mono, 0), k) &&
                       hd(arg(mono, 1), "Log") && expr_eq(arg(arg(mono, 1), 0), k)) {
                kind = PH_NLOGN;
            }
        }
        expr_free(c);
        if (mono) expr_free(mono);
    }
    expr_free(ex);
    if (kind == PH_NONE && *e_out) { expr_free(*e_out); *e_out = NULL; }
    return kind;
}

/* The single oscillating factor of f: E^(I phi), Sin[phi], Cos[phi] with phi
 * real.  Returns its index, sets owned *phi; -1 when none or several. */
static int osc_factor(Expr* f, Expr* k, Expr* as, Expr** phi, Expr** amp_extra) {
    *phi = NULL;
    *amp_extra = NULL;
    size_t nf = hd(f, "Times") ? argc(f) : 1;
    int at = -1;
    for (size_t i = 0; i < nf; i++) {
        Expr* g = hd(f, "Times") ? arg(f, i) : f;
        if (sum_free_of(g, k)) continue;
        Expr* p = NULL;
        Expr* extra = NULL;
        if ((hd(g, "Sin") || hd(g, "Cos")) && argc(g) == 1) p = cp(arg(g, 0));
        else if (hd(g, "Power") && argc(g) == 2 && expr_eq(arg(g, 0), k) && !sum_free_of(arg(g, 1), k)) {
            /* k^(w0 + I c k) is k^w0 E^(I c k Log[k]) -- the evaluator's form
             * of an n Log[n] phase */
            Expr* w = ev(fn1("Expand", cp(arg(g, 1))));
            Expr* wk = ev(fn(("Coefficient"), (Expr*[]){ cp(w), cp(k), mi(1) }, 3));
            Expr* w0 = ev(fn2("Plus", cp(w), fn2("Times", mi(-1), fn2("Times", cp(wk), cp(k)))));
            Expr* c = ev(fn2("Times", fn2("Times", mi(-1), ms("I")), cp(wk)));     /* -I wk */
            if (sum_free_of(w0, k) && sum_free_of(wk, k) && !is_int(wk, 0) &&
                real_under(c, as)) {
                p = ev(fn2("Times", c, fn2("Times", cp(k), fn1("Log", cp(k)))));
                extra = ev(fn2("Power", cp(k), cp(w0)));
                c = NULL;
            }
            if (c) expr_free(c);
            expr_free(w); expr_free(wk); expr_free(w0);
        }
        else if (hd(g, "Power") && argc(g) == 2 && is_sym(arg(g, 0), "E")) {
            Expr* r = ev(fn2("Times", fn2("Times", mi(-1), ms("I")), cp(arg(g, 1))));   /* -I w */
            if (!sum_free_of(r, k)) p = r; else expr_free(r);
        }
        if (!p) continue;
        Expr* ctx = fn2("Greater", cp(k), mi(0));
        Expr* full = as ? ev(fn2("And", cp(as), ctx)) : ev(ctx);
        bool real = truthy(ev(fn2("Refine", fn2("Element", cp(p), ms("Reals")), full)));
        if (!real) { expr_free(p); if (extra) expr_free(extra); continue; }
        if (at >= 0) {
            expr_free(p); if (extra) expr_free(extra);
            expr_free(*phi); *phi = NULL;
            if (*amp_extra) { expr_free(*amp_extra); *amp_extra = NULL; }
            return -1;
        }
        at = (int)i; *phi = p; *amp_extra = extra;
    }
    return at;
}

/* conv / div regions of the van der Corput theorems (owned; NULL when the
 * term is not of the shape).  *exact: conv is an iff. */
static bool vdc_regions(Expr* f, Expr* k, Expr* as, Expr** conv, Expr** div, bool* exact) {
    *conv = NULL; *div = NULL; *exact = false;
    Expr* phi = NULL;
    Expr* extra = NULL;
    int at = osc_factor(f, k, as, &phi, &extra);
    if (at < 0) return false;
    Expr* e = NULL;
    PhaseKind kind = phase_of(phi, k, as, &e);
    expr_free(phi);
    if (kind == PH_NONE) { if (extra) expr_free(extra); return false; }
    Expr* A = product_without(f, (size_t)at);
    if (extra) A = ev(fn2("Times", A, extra));
    Expr *alpha = NULL, *beta = NULL;
    bool ok = amplitude(A, k, as, &alpha, &beta);
    expr_free(A);
    if (!ok) { if (e) expr_free(e); return false; }
    if (kind == PH_POWER && truthy(ev(fn2("Less", cp(e), mi(1))))) {
        Expr* thr = ev(fn2("Plus", mi(1), fn2("Times", mi(-1), cp(e))));    /* 1 - e */
        *conv = ev(fn2("Or", fn2("Greater", cp(alpha), cp(thr)),
                       fn2("And", fn2("Equal", cp(alpha), cp(thr)), fn2("Less", cp(beta), mi(0)))));
        *div = ev(fn1("Not", cp(*conv)));
        *exact = true;
        expr_free(thr);
    } else {
        Expr* thr = NULL;
        if (kind == PH_NLOGN) thr = ev(fn2("Rational", mi(1), mi(2)));
        else if (truthy(ev(fn2("Less", cp(e), mi(2))))) thr = ev(fn2("Times", cp(e), ev(fn2("Rational", mi(1), mi(2)))));
        else if (truthy(ev(fn2("Less", cp(e), mi(3)))))
            thr = ev(fn2("Times", fn2("Plus", cp(e), mi(3)), ev(fn2("Rational", mi(1), mi(6)))));
        if (thr) {
            *conv = ev(fn2("Greater", cp(alpha), thr));
            /* the term test: the amplitude k^-alpha Log^beta does not tend to
             * 0 -- alpha < 0, or alpha = 0 with beta >= 0 (at alpha = 0,
             * beta < 0 it does tend to 0 and nothing is proved) */
            *div = ev(fn2("Or", fn2("Less", cp(alpha), mi(0)),
                          fn2("And", fn2("Equal", cp(alpha), mi(0)), fn2("GreaterEqual", cp(beta), mi(0)))));
        }
    }
    if (e) expr_free(e);
    expr_free(alpha); expr_free(beta);
    return *conv != NULL;
}

Expr* sum_conv_vdc(Expr* f, Expr* k, Expr* as, bool for_method) {
    if (!f || !k || k->type != EXPR_SYMBOL) return NULL;
    unsigned long fired = mth_msg_fired_count();
    mth_msg_suppress_push();
    Expr *conv = NULL, *div = NULL;
    bool exact = false;
    Expr* res = NULL;
    if (vdc_regions(f, k, as, &conv, &div, &exact)) {
        if (exact) {
            res = sum_conv_canonical(conv, as); conv = NULL;
        } else if (for_method) {
            /* conv, inconc = !conv && !div; the caller completes */
            res = ev(fn("List", (Expr*[]){ conv, div }, 2)); conv = div = NULL;
        } else {
            /* the engine needs an iff: only where every parameter value is
             * on a decided side */
            if (decide(cp(conv), as)) res = ms("True");
            else if (decide(cp(div), as)) res = ms("False");
        }
    }
    if (conv) expr_free(conv);
    if (div) expr_free(div);
    mth_msg_suppress_pop();
    mth_msg_fired_restore(fired);
    return res;
}

/* ------------------------------------------------------------------ */
/*  Diophantine                                                         */
/* ------------------------------------------------------------------ */

/* |T(q k)|^-m as a factor: returns m > 0 (owned) and the trig kind,
 * or NULL.  kind: 0 Sin/Cos (bounded by 1), 1 Tan/Cot. */
static Expr* small_divisor(Expr* g, Expr* k, int* kind) {
    Expr* base = g; Expr* ex = mi(1);
    if (hd(g, "Power") && argc(g) == 2) { base = arg(g, 0); expr_free(ex); ex = cp(arg(g, 1)); }
    bool absf = false;
    if (hd(base, "Abs") && argc(base) == 1) { base = arg(base, 0); absf = true; }
    const char* h = base->type == EXPR_FUNCTION && base->data.function.head->type == EXPR_SYMBOL ?
                    base->data.function.head->data.symbol.name : NULL;
    if (!h || argc(base) != 1) { expr_free(ex); return NULL; }
    /* reciprocal heads carry the sign of the exponent */
    Expr* m = NULL;
    if (!strcmp(h, "Sin") || !strcmp(h, "Cos")) { *kind = 0; m = ev(fn2("Times", mi(-1), cp(ex))); }
    else if (!strcmp(h, "Csc") || !strcmp(h, "Sec")) { *kind = 0; m = cp(ex); }
    else if (!strcmp(h, "Tan") || !strcmp(h, "Cot")) {
        *kind = 1;
        m = ev(fn2("Times", mi(-1), cp(ex)));
        if (truthy(ev(fn2("Less", cp(m), mi(0))))) { expr_free(m); m = cp(ex); }   /* Tan^k = Cot^-k */
    } else { expr_free(ex); return NULL; }
    expr_free(ex);
    /* argument q k with q a nonzero rational */
    Expr* u = arg(base, 0);
    Expr* q = ev(fn2("Times", cp(u), fn2("Power", cp(k), mi(-1))));
    bool rat = sum_free_of(q, k) && (q->type == EXPR_INTEGER || hd(q, "Rational")) && !is_int(q, 0);
    expr_free(q);
    bool pos = truthy(ev(fn2("Greater", cp(m), mi(0))));
    bool even = m->type == EXPR_INTEGER && m->data.integer % 2 == 0;
    if (!rat || !pos || !(absf || even)) { expr_free(m); return NULL; }
    return m;
}

Expr* sum_conv_diophantine(Expr* f, Expr* k, Expr* as) {
    if (!f || !k || k->type != EXPR_SYMBOL || !hd(f, "Times")) return NULL;
    unsigned long fired = mth_msg_fired_count();
    mth_msg_suppress_push();
    Expr* res = NULL;
    for (size_t i = 0; i < argc(f) && !res; i++) {
        int kind = 0;
        Expr* m = small_divisor(arg(f, i), k, &kind);
        if (!m) continue;
        Expr* A = product_without(f, i);
        Expr *alpha = NULL, *beta = NULL;
        if (amplitude(A, k, as, &alpha, &beta)) {
            /* MU >= mu(Pi) (Zeilberger-Zudilin 2020) */
            Expr* MU = ev(fn2("Rational", mi(INT64_C(7103205334138)), mi(INT64_C(1000000000000))));
            Expr* thr = ev(fn2("Plus", mi(1), fn2("Times", cp(m), fn2("Plus", MU, mi(-1)))));
            Expr* conv = ev(fn2("Greater", cp(alpha), thr));
            /* Dirichlet's approximation theorem (Minkowski's inhomogeneous
             * form for Cos): |T(q k)| < C/k infinitely often, so the term
             * exceeds c k^(m - p) Log^beta infinitely often -- it does not
             * tend to 0 when p < m, or p == m and beta >= 0 */
            Expr* div2 = ev(fn2("Or", fn2("Less", cp(alpha), cp(m)),
                                fn2("And", fn2("Equal", cp(alpha), cp(m)),
                                    fn2("GreaterEqual", cp(beta), mi(0)))));
            if (decide(cp(conv), as)) res = ms("True");
            else if (decide(cp(div2), as)) res = ms("False");
            else if (kind == 0) {
                Expr* div = ev(fn2("Or", fn2("Less", cp(alpha), mi(1)),
                                   fn2("And", fn2("Equal", cp(alpha), mi(1)),
                                       fn2("GreaterEqual", cp(beta), mi(-1)))));
                if (decide(div, as)) res = ms("False");
            }
            expr_free(div2);
            expr_free(conv);
            expr_free(alpha); expr_free(beta);
        }
        expr_free(A); expr_free(m);
    }
    mth_msg_suppress_pop();
    mth_msg_fired_restore(fired);
    return res;
}
