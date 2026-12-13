/*
 * dsolve_frobenius.c — DSolve`PowerSeries / DSolve`FrobeniusSeries.
 *
 * The series method for a homogeneous second-order linear ODE
 * y'' + P(x) y' + Q(x) y == 0, expanded about x0, returning a truncated
 * SeriesData solution.  It is OPT-IN: reached only through
 * DSolve[..., Method -> "PowerSeries" | "FrobeniusSeries"] or the direct
 * DSolve`PowerSeries / DSolve`FrobeniusSeries builtins, never from the automatic
 * cascade (a truncated series is not a solution; the reference DSolve never
 * returns one).
 *
 * Expansion point: the point the initial conditions are given at, when there are
 * any (a series about 0 fitted to y(1) == 1 is a wrong answer: see
 * series_ic_point), else x0 = 0.  An IC point x0 != 0 must be ordinary; conditions
 * at several points decline with DSolve::serpt.
 *
 * The point x0 = 0 is classified by the pole orders of P and Q there:
 *   - ordinary        (P, Q analytic)          -> two power series, y = C1 s1 + C2 s2
 *   - regular singular (xP, x^2 Q analytic)     -> Frobenius y = x^s Sum a_n x^n:
 *        * indicial quadratic  s(s-1) + P0 s + Q0 == 0  (P0 = lim xP, Q0 = lim x^2 Q)
 *        * root difference not a non-negative integer -> two independent series
 *        * equal roots -> second solution carries a Log (via d/ds of the series)
 *        * positive-integer difference -> two independent series when unobstructed;
 *          when obstructed (a genuine Log is required) the second solution is built
 *          by the (s-r2)-modified Frobenius derivative method (frobenius_log_second).
 *          The truncation window widens to ceil(r1-r2)+FROB_ORDER so both series'
 *          leading terms survive the merged SeriesData.
 *   - irregular singular                          -> decline
 *
 * The recurrence coefficients are exact (each a_n is solved to annihilate the
 * corresponding residual coefficient), so the truncated residual is O[x]^k and
 * back-substitution verification (dsolve_run) keeps the solution.
 */
#include "dsolve_common.h"
#include "../sym_names.h"
#include "../eval.h"
#include "../sym_intern.h"
#include "../symtab.h"
#include "../attr.h"
#include "../arithmetic.h"      /* arith_warnings_mute_push/pop for the ordinary-point probe */
#include "../message.h"         /* mth_message: DSolve::serpt */
#include "../print.h"           /* expr_to_string, for the message */
#include <stdlib.h>
#include "checked_alloc.h"   /* mth_x*alloc: internal buffers never NULL */

#define FROB_ORDER 6   /* number of series terms past the leading one (a_0..a_N) */

/* ---- small evaluated builders (args consumed, result owned) ---- */
static Expr* T2(Expr* a, Expr* b) { return eval_and_free(ds_call2(SYM_Times, a, b)); }
static Expr* A2(Expr* a, Expr* b) { return eval_and_free(ds_call2(SYM_Plus,  a, b)); }
static Expr* Neg(Expr* a)         { return eval_and_free(ds_call2(SYM_Times, expr_new_integer(-1), a)); }
static Expr* Inv(Expr* a) {
    return eval_and_free(expr_new_function(expr_new_symbol(SYM_Power),
                             (Expr*[]){ a, expr_new_integer(-1) }, 2));
}
static Expr* PowE(Expr* base, Expr* e) {
    return eval_and_free(expr_new_function(expr_new_symbol(SYM_Power),
                             (Expr*[]){ base, e }, 2));
}

/* Taylor coefficient [x^k] e about x=0 = (1/k!) (D[e,{x,k}] /. x->0).  e borrowed. */
static Expr* taylor_coeff(const Expr* e, const char* x, int k) {
    Expr* d = expr_copy((Expr*)e);
    for (int i = 0; i < k; i++) d = ds_d(d, expr_new_symbol(x));
    Expr* at0 = ds_subst(d, expr_new_symbol(x), expr_new_integer(0));
    Expr* kfac = eval_and_free(ds_call1("Factorial", expr_new_integer(k)));
    return ds_simplify(T2(at0, Inv(kfac)));
}

/* Is `v` a finite value (no infinity / indeterminate / undecided Limit)? */
static bool is_finite_value(const Expr* v) {
    static const char* bad[] = { "ComplexInfinity", "DirectedInfinity",
                                 "Infinity", "Indeterminate", "Limit" };
    for (size_t i = 0; i < 5; i++)
        if (ds_contains(v, intern_symbol(bad[i]))) return false;
    return true;
}

/* Pole order of `e` at x=0 (0 = analytic); -1 if worse than order `maxm`. */
static int pole_order(const Expr* e, const char* x, int maxm) {
    for (int m = 0; m <= maxm; m++) {
        Expr* t = (m == 0) ? expr_copy((Expr*)e)
                           : T2(PowE(expr_new_symbol(x), expr_new_integer(m)), expr_copy((Expr*)e));
        Expr* lim = eval_and_free(ds_call2("Limit", t,
                        expr_new_function(expr_new_symbol(SYM_Rule),
                            (Expr*[]){ expr_new_symbol(x), expr_new_integer(0) }, 2)));
        bool fin = is_finite_value(lim);
        expr_free(lim);
        if (fin) return m;
    }
    return -1;
}

/* SeriesData[x, 0, {coeffs}, nmin, nmax, den]; coeffs array elements adopted. */
static Expr* mk_seriesdata(const char* x, Expr** coeffs, size_t ncoef,
                           int nmin, int nmax, int den) {
    Expr* clist = expr_new_function(expr_new_symbol(SYM_List), coeffs, ncoef);
    Expr* args[6] = { expr_new_symbol(x), expr_new_integer(0), clist,
                      expr_new_integer(nmin), expr_new_integer(nmax), expr_new_integer(den) };
    return expr_new_function(expr_new_symbol(SYM_SeriesData), args, 6);
}

/* SeriesData centered at an arbitrary expansion point x0 (x0 borrowed). */
static Expr* mk_seriesdata_at(const char* x, const Expr* x0, Expr** coeffs, size_t ncoef,
                              int nmin, int nmax, int den) {
    Expr* clist = expr_new_function(expr_new_symbol(SYM_List), coeffs, ncoef);
    Expr* args[6] = { expr_new_symbol(x), expr_copy((Expr*)x0), clist,
                      expr_new_integer(nmin), expr_new_integer(nmax), expr_new_integer(den) };
    return expr_new_function(expr_new_symbol(SYM_SeriesData), args, 6);
}

/* Taylor coefficient [ (x-x0)^k ] e about x=x0 = (1/k!) (D[e,{x,k}] /. x->x0). */
static Expr* taylor_coeff_at(const Expr* e, const char* x, const Expr* x0, int k) {
    Expr* d = expr_copy((Expr*)e);
    for (int i = 0; i < k; i++) d = ds_d(d, expr_new_symbol(x));
    Expr* at = ds_subst(d, expr_new_symbol(x), expr_copy((Expr*)x0));
    Expr* kfac = eval_and_free(ds_call1("Factorial", expr_new_integer(k)));
    return ds_simplify(T2(at, Inv(kfac)));
}

/* x^r * Sum_{i=0}^N a[i] x^i, as Power[x,r] * SeriesData (a borrowed). */
static Expr* xr_series(const char* x, const Expr* r, Expr** a, int N) {
    Expr** cc = mth_xmalloc((size_t)(N + 1) * sizeof(Expr*));
    for (int i = 0; i <= N; i++) cc[i] = expr_copy(a[i]);
    Expr* sd = mk_seriesdata(x, cc, (size_t)(N + 1), 0, N + 1, 1);
    free(cc);
    return T2(PowE(expr_new_symbol(x), expr_copy((Expr*)r)), sd);
}

/* Indicial polynomial value m(m-1) + P0 m + Q0; m consumed, P0/Q0 borrowed. */
static Expr* indicial_poly(const Expr* P0, const Expr* Q0, Expr* m) {
    Expr* mm1 = T2(expr_copy(m), A2(expr_copy(m), expr_new_integer(-1)));
    Expr* pm  = T2(expr_copy((Expr*)P0), expr_copy(m));
    expr_free(m);
    return A2(A2(mm1, pm), expr_copy((Expr*)Q0));
}

/* ------------------------------------------------------------------ *
 *  Ordinary point: two power series folded into one SeriesData        *
 * ------------------------------------------------------------------ */
static Expr* frobenius_ordinary_at(const Expr* Pc, const Expr* Qc, const char* x,
                                   const Expr* x0, int N) {
    Expr** p = mth_xmalloc((size_t)(N + 1) * sizeof(Expr*));
    Expr** q = mth_xmalloc((size_t)(N + 1) * sizeof(Expr*));
    for (int k = 0; k <= N; k++) { p[k] = taylor_coeff_at(Pc, x, x0, k); q[k] = taylor_coeff_at(Qc, x, x0, k); }

    Expr** a = mth_xmalloc((size_t)(N + 1) * sizeof(Expr*));
    a[0] = ds_const(1);   /* a_0 = C[1] */
    a[1] = ds_const(2);   /* a_1 = C[2] */
    for (int n = 0; n <= N - 2; n++) {
        /* (n+2)(n+1) a_{n+2} + Sum_{k=0}^n [p_k (n-k+1) a_{n-k+1} + q_k a_{n-k}] = 0 */
        Expr* S = expr_new_integer(0);
        for (int k = 0; k <= n; k++) {
            Expr* t1 = T2(T2(expr_copy(p[k]), expr_new_integer(n - k + 1)), expr_copy(a[n - k + 1]));
            Expr* t2 = T2(expr_copy(q[k]), expr_copy(a[n - k]));
            S = A2(S, A2(t1, t2));
        }
        a[n + 2] = ds_simplify(T2(Neg(S), Inv(expr_new_integer((n + 2) * (n + 1)))));
    }

    Expr** cc = mth_xmalloc((size_t)(N + 1) * sizeof(Expr*));
    for (int i = 0; i <= N; i++) cc[i] = expr_copy(a[i]);
    Expr* body = mk_seriesdata_at(x, x0, cc, (size_t)(N + 1), 0, N + 1, 1);
    free(cc);

    for (int k = 0; k <= N; k++) { expr_free(p[k]); expr_free(q[k]); expr_free(a[k]); }
    free(p); free(q); free(a);
    return body;
}

static Expr* frobenius_ordinary(const Expr* Pc, const Expr* Qc, const char* x, int N) {
    Expr* zero = expr_new_integer(0);
    Expr* body = frobenius_ordinary_at(Pc, Qc, x, zero, N);
    expr_free(zero);
    return body;
}

/* ------------------------------------------------------------------ *
 *  Frobenius recurrence for one root r                                *
 * ------------------------------------------------------------------ */
/* Fill a[0..N] (a[0]=1) for the exponent `r`.  Returns 0 on success, 1 when a
 * genuine Log is required (the recurrence is obstructed with nonzero numerator),
 * in which case a[] is filled with placeholders for the caller to free. */
static int build_coeffs(Expr** Pk, Expr** Qk, const Expr* P0, const Expr* Q0,
                        int N, const Expr* r, Expr** a) {
    a[0] = expr_new_integer(1);
    for (int n = 1; n <= N; n++) {
        Expr* num = expr_new_integer(0);
        for (int k = 1; k <= n; k++) {
            Expr* rnk  = A2(expr_copy((Expr*)r), expr_new_integer(n - k));   /* r+n-k */
            Expr* coef = A2(T2(expr_copy(Pk[k]), rnk), expr_copy(Qk[k]));    /* P_k(r+n-k)+Q_k */
            num = A2(num, T2(coef, expr_copy(a[n - k])));
        }
        num = ds_simplify(num);
        Expr* Frn = ds_simplify(indicial_poly(P0, Q0, A2(expr_copy((Expr*)r), expr_new_integer(n))));
        if (ds_is_zero(Frn)) {
            expr_free(Frn);
            if (ds_is_zero(num)) { expr_free(num); a[n] = expr_new_integer(0); continue; }
            expr_free(num);
            for (int j = n; j <= N; j++) a[j] = expr_new_integer(0);
            return 1;   /* Log required */
        }
        a[n] = ds_simplify(T2(Neg(num), Inv(Frn)));
    }
    return 0;
}

/* Normal[Series[e, {x,0,N}]] — the Taylor polynomial of e about 0.  Consumes e.
 * This resolves a REMOVABLE singularity (e.g. 6 Sin[x]/x -> 6 - x^2 + ...) that
 * a direct x->0 substitution reports as Indeterminate; a genuine polynomial is
 * returned unchanged (Series of a polynomial is that polynomial).  Falls back to
 * e untouched if Series does not resolve to a plain expansion. */
static Expr* normal_series(Expr* e, const char* x, int N) {
    Expr* spec = expr_new_function(expr_new_symbol(SYM_List),
                     (Expr*[]){ expr_new_symbol(x), expr_new_integer(0), expr_new_integer(N) }, 3);
    Expr* ser = eval_and_free(ds_call2("Series", expr_copy(e), spec));
    Expr* nrm = eval_and_free(ds_call1("Normal", expr_copy(ser)));
    bool bad = ds_contains(ser, intern_symbol("Series")) ||
               ds_contains(nrm, intern_symbol("SeriesData")) ||
               ds_contains(nrm, intern_symbol("Indeterminate"));
    expr_free(ser);
    if (bad) { expr_free(nrm); return e; }
    expr_free(e);
    return nrm;
}

/* ------------------------------------------------------------------ *
 *  Regular singular point                                             *
 * ------------------------------------------------------------------ */
/* Second (logarithmic) Frobenius solution for a positive-integer indicial-root
 * difference d = r1 - r2 whose smaller-root recurrence is obstructed (a genuine
 * Log is required -- build_coeffs(r2) returned 1).  This generalises the
 * equal-root d/ds construction: build the coefficients a_n(s) for a SYMBOLIC
 * exponent s (a_0 = 1); they carry a simple pole at s = r2 for n >= d, so form the
 * regularised abar_n(s) = (s - r2) a_n(s) and
 *     y2 = Log[x] * x^{r2} Sum abar_n(r2) x^n  +  x^{r2} Sum abar_n'(r2) x^n,
 * i.e. d/ds [ x^s Sum abar_n(s) x^n ] at s = r2.  The first sum starts at x^{r1}
 * (a multiple of the larger-root solution y1) -- the y1 Log[x] term; the second is
 * the algebraic correction.  Each abar_n(r2), abar_n'(r2) is a removable-
 * singularity limit.  Returns NULL (caller declines) if any limit is non-finite,
 * so a construction the machinery cannot close never ships as a wrong answer. */
static Expr* frobenius_log_second(Expr** Pk, Expr** Qk, const Expr* P0, const Expr* Q0,
                                  int N, const Expr* r2, const char* x) {
    const char* RR = intern_symbol("DSolve`fr");
    Expr* rsym = expr_new_symbol(RR);
    Expr** aR = mth_xmalloc((size_t)(N + 1) * sizeof(Expr*));
    (void)build_coeffs(Pk, Qk, P0, Q0, N, rsym, aR);   /* symbolic: never obstructed */
    expr_free(rsym);

    Expr** blog  = mth_xmalloc((size_t)(N + 1) * sizeof(Expr*));
    Expr** bcorr = mth_xmalloc((size_t)(N + 1) * sizeof(Expr*));
    bool ok = true;
    for (int i = 0; i <= N; i++) {
        /* abar = Cancel[(RR - r2) a_i(RR)] -- Cancel clears the removable (RR-r2)
         * pole a_i(RR) carries at RR=r2 for i>=d, so the resulting rational is
         * finite there and RR->r2 substitutes directly.  This is the exact value
         * Limit[(RR-r2)a_i, RR->r2] gives but WITHOUT the per-call Limit-engine
         * leak (frobenius_log_second calls this 2(N+1) times).  A non-finite result
         * (Cancel failed to remove the pole) makes ok=false below, so a case the
         * cancellation cannot close declines rather than shipping a wrong answer. */
        Expr* smr2 = A2(expr_new_symbol(RR), Neg(expr_copy((Expr*)r2)));
        Expr* abar = eval_and_free(ds_call1("Cancel", T2(smr2, expr_copy(aR[i]))));
        /* blog_i = abar(r2);  bcorr_i = (d/ds abar)(r2) */
        blog[i] = ds_simplify(ds_subst(expr_copy(abar), expr_new_symbol(RR), expr_copy((Expr*)r2)));
        Expr* dab = eval_and_free(ds_call1("Cancel", ds_d(abar, expr_new_symbol(RR))));  /* consumes abar */
        bcorr[i] = ds_simplify(ds_subst(dab, expr_new_symbol(RR), expr_copy((Expr*)r2)));
        if (!is_finite_value(blog[i]) || !is_finite_value(bcorr[i])) ok = false;
    }

    Expr* y2 = NULL;
    if (ok) {
        Expr* ylog  = xr_series(x, r2, blog,  N);   /* x^{r2} Sum blog_i x^i (proportional to y1) */
        Expr* ycorr = xr_series(x, r2, bcorr, N);
        y2 = A2(T2(ylog, ds_call1("Log", expr_new_symbol(x))), ycorr);
    }
    for (int i = 0; i <= N; i++) { expr_free(aR[i]); expr_free(blog[i]); expr_free(bcorr[i]); }
    free(aR); free(blog); free(bcorr);
    return y2;
}

static Expr* frobenius_regsing(const Expr* Pc, const Expr* Qc, const char* x, int N0) {
    /* xP and x^2 Q are analytic at 0.  Forming them by multiplication leaves a
     * removable singularity when P,Q carry transcendental analytic coefficients
     * (P = 6 Sin[x]/x^2 -> xP = 6 Sin[x]/x, which is 6 at x=0 but substitutes to
     * 6 Sin[0]/0 = Indeterminate).  taylor_coeff substitutes x=0, so replace them
     * by their Taylor polynomials first (a no-op for genuine polynomials). */
    Expr* xP  = ds_simplify(T2(PowE(expr_new_symbol(x), expr_new_integer(1)), expr_copy((Expr*)Pc)));
    Expr* x2Q = ds_simplify(T2(PowE(expr_new_symbol(x), expr_new_integer(2)), expr_copy((Expr*)Qc)));

    /* Leading coefficients P0 = lim xP, Q0 = lim x^2 Q drive the indicial quadratic;
     * Limit resolves a removable singularity that an x->0 substitution cannot, and
     * only order-0 coefficients are needed so this is independent of the window N. */
    Expr* zrp = expr_new_function(expr_new_symbol(SYM_Rule),
                    (Expr*[]){ expr_new_symbol(x), expr_new_integer(0) }, 2);
    Expr* P0 = ds_simplify(eval_and_free(ds_call2("Limit", expr_copy(xP), zrp)));
    Expr* zrq = expr_new_function(expr_new_symbol(SYM_Rule),
                    (Expr*[]){ expr_new_symbol(x), expr_new_integer(0) }, 2);
    Expr* Q0 = ds_simplify(eval_and_free(ds_call2("Limit", expr_copy(x2Q), zrq)));

    /* indicial roots */
    const char* M = intern_symbol("DSolve`fs");
    Expr* Fpoly = indicial_poly(P0, Q0, expr_new_symbol(M));
    DSolveRoots R;
    bool haveroots = dsolve_analyze_roots(Fpoly, M, 2, &R);
    expr_free(Fpoly);

    /* Order the roots (r1 the larger real part) and size the truncation window.  The
     * two Frobenius series live on exponent ranges x^{r2}..x^{r1} that differ by
     * d = r1 - r2, so the merged SeriesData needs ceil(d) + FROB_ORDER terms to
     * carry BOTH leading coefficients -- otherwise the larger-root series (and its
     * C[1]) is truncated away (a fixed 6-term window collapsed §2.2.22-2101/2103). */
    int N = N0;
    Expr* r1 = NULL; Expr* r2 = NULL; bool equal = false; bool have_pair = false;
    if (haveroots && R.total == 2) {
        have_pair = true;
        if (R.ndist == 1) { r1 = expr_copy(R.roots[0]); r2 = expr_copy(R.roots[0]); equal = true; }
        else {
            /* order by real part so r1 is the larger root */
            Expr* d = eval_and_free(ds_call1("Re",
                          eval_and_free(ds_call2(SYM_Subtract, expr_copy(R.roots[0]), expr_copy(R.roots[1])))));
            Expr* sgn = eval_and_free(ds_call1("Sign", d));
            bool first_bigger = !(sgn->type == EXPR_INTEGER && sgn->data.integer < 0);
            expr_free(sgn);
            r1 = expr_copy(R.roots[first_bigger ? 0 : 1]);
            r2 = expr_copy(R.roots[first_bigger ? 1 : 0]);
            Expr* dce = eval_and_free(ds_call1("Ceiling", eval_and_free(ds_call1("Re",
                            eval_and_free(ds_call2(SYM_Subtract, expr_copy(r1), expr_copy(r2)))))));
            if (dce->type == EXPR_INTEGER && dce->data.integer > 0) {
                long d2 = dce->data.integer; if (d2 > 50) d2 = 50;   /* guard runaway */
                N = N0 + (int)d2;
            }
            expr_free(dce);
        }
    }

    /* Build the coefficient arrays to the (possibly widened) window N. */
    xP  = normal_series(xP,  x, N);
    x2Q = normal_series(x2Q, x, N);
    Expr** Pk = mth_xmalloc((size_t)(N + 1) * sizeof(Expr*));
    Expr** Qk = mth_xmalloc((size_t)(N + 1) * sizeof(Expr*));
    for (int k = 0; k <= N; k++) { Pk[k] = taylor_coeff(xP, x, k); Qk[k] = taylor_coeff(x2Q, x, k); }
    expr_free(xP); expr_free(x2Q);

    Expr* body = NULL;
    if (have_pair) {
        Expr** a1 = mth_xmalloc((size_t)(N + 1) * sizeof(Expr*));
        if (equal) {
            /* symbolic recurrence in RR so we can differentiate w.r.t. the exponent */
            const char* RR = intern_symbol("DSolve`fr");
            Expr* rsym = expr_new_symbol(RR);
            Expr** aR = mth_xmalloc((size_t)(N + 1) * sizeof(Expr*));
            (void)build_coeffs(Pk, Qk, P0, Q0, N, rsym, aR);   /* never obstructed for RR symbolic */
            Expr** a2 = mth_xmalloc((size_t)(N + 1) * sizeof(Expr*));
            for (int i = 0; i <= N; i++) {
                a1[i] = ds_simplify(ds_subst(expr_copy(aR[i]), expr_new_symbol(RR), expr_copy(r1)));
                Expr* dai = ds_d(expr_copy(aR[i]), expr_new_symbol(RR));
                a2[i] = ds_simplify(ds_subst(dai, expr_new_symbol(RR), expr_copy(r1)));
            }
            Expr* y1 = xr_series(x, r1, a1, N);
            Expr* y2corr = xr_series(x, r1, a2, N);
            /* y2 = y1 Log[x] + x^s Sum a_n'(s) x^n */
            Expr* y2 = A2(T2(expr_copy(y1), ds_call1("Log", expr_new_symbol(x))), y2corr);
            body = A2(T2(ds_const(1), y1), T2(ds_const(2), y2));
            for (int i = 0; i <= N; i++) { expr_free(aR[i]); expr_free(a2[i]); }
            free(aR); free(a2);
            expr_free(rsym);
        } else {
            int obstr1 = build_coeffs(Pk, Qk, P0, Q0, N, r1, a1);
            Expr** a2 = mth_xmalloc((size_t)(N + 1) * sizeof(Expr*));
            int obstr2 = build_coeffs(Pk, Qk, P0, Q0, N, r2, a2);
            if (!obstr1 && !obstr2) {
                /* non-integer or unobstructed integer difference: two independent
                 * series (the wider window now carries both leading terms). */
                Expr* s1 = xr_series(x, r1, a1, N);
                Expr* s2 = xr_series(x, r2, a2, N);
                body = A2(T2(ds_const(1), s1), T2(ds_const(2), s2));
            } else if (!obstr1) {
                /* positive-integer difference, obstructed smaller root: y2 carries a
                 * genuine Log (Frobenius derivative method, frobenius_log_second). */
                Expr* y1 = xr_series(x, r1, a1, N);
                Expr* y2 = frobenius_log_second(Pk, Qk, P0, Q0, N, r2, x);
                if (y2) body = A2(T2(ds_const(1), y1), T2(ds_const(2), y2));
                else expr_free(y1);
            }
            for (int i = 0; i <= N; i++) expr_free(a2[i]);
            free(a2);
        }
        for (int i = 0; i <= N; i++) expr_free(a1[i]);
        free(a1);
    }
    if (r1) expr_free(r1);
    if (r2) expr_free(r2);
    if (haveroots) dsolve_roots_free(&R);
    expr_free(P0); expr_free(Q0);
    for (int k = 0; k <= N; k++) { expr_free(Pk[k]); expr_free(Qk[k]); }
    free(Pk); free(Qk);
    return body;
}

/* Find a small ordinary expansion point x0 (P and Q both analytic there) for when
 * x=0 is not usable.  Returns an owned Expr* or NULL.  A rational P,Q is analytic
 * wherever it is finite, so we substitute each candidate and reject poles. */
static Expr* find_ordinary_point(const Expr* Pc, const Expr* Qc, const char* x) {
    static const int cand[][2] = { {1,1},{-1,1},{2,1},{-2,1},{3,1},{-3,1},
                                   {5,1},{-5,1},{1,2},{-1,2},{3,2},{7,1} };
    for (size_t i = 0; i < sizeof(cand)/sizeof(cand[0]); i++) {
        Expr* x0 = (cand[i][1] == 1)
            ? expr_new_integer(cand[i][0])
            : eval_and_free(ds_call2(SYM_Times, expr_new_integer(cand[i][0]),
                  PowE(expr_new_integer(cand[i][1]), expr_new_integer(-1))));
        /* probing a singular candidate legitimately forms 1/0; mute Power::infy */
        arith_warnings_mute_push();
        Expr* pv = ds_simplify(ds_subst(expr_copy((Expr*)Pc), expr_new_symbol(x), expr_copy(x0)));
        Expr* qv = ds_simplify(ds_subst(expr_copy((Expr*)Qc), expr_new_symbol(x), expr_copy(x0)));
        arith_warnings_mute_pop();
        bool ok = is_finite_value(pv) && is_finite_value(qv);
        expr_free(pv); expr_free(qv);
        if (ok) return x0;
        expr_free(x0);
    }
    return NULL;
}

/* ------------------------------------------------------------------ *
 *  Expansion point chosen by the initial conditions                    *
 * ------------------------------------------------------------------ */
/* A truncated series fitted to conditions imposed AWAY from its centre is a wrong
 * answer, not an approximation: y' == 2y, y(1) == 1 expanded about 0 and fitted at
 * x == 1 gives the constant 45/331 (1 over the degree-6 Taylor polynomial of
 * E^(2x) at x == 1) instead of E^-2.  So the series is expanded about the point
 * the conditions are given at, and a series in (x - x0) + O[x - x0]^n is returned:
 * each condition then fixes a leading coefficient exactly.
 *
 * Returns SIC_NONE (no condition on y: expand about 0, as before), SIC_ONE (every
 * condition at the one point *pt, owned), or SIC_MANY (conditions at different
 * points: no single truncated series can meet them, so the method declines). */
enum { SIC_NONE = 0, SIC_ONE = 1, SIC_MANY = 2 };

static int series_ic_point(const DSolveProblem* P, Expr** pt) {
    *pt = NULL;
    for (size_t c = 0; c < P->ncond; c++) {
        if (P->conds[c].fi != 0) continue;
        const Expr* q = P->conds[c].point;
        if (!*pt) { *pt = expr_copy((Expr*)q); continue; }
        if (expr_eq(*pt, q)) continue;
        /* structurally distinct: the same point only if the difference is 0 */
        Expr* d = ds_simplify(A2(expr_copy(*pt), Neg(expr_copy((Expr*)q))));
        bool same = (d->type == EXPR_INTEGER && d->data.integer == 0);
        expr_free(d);
        if (!same) { expr_free(*pt); *pt = NULL; return SIC_MANY; }
    }
    return *pt ? SIC_ONE : SIC_NONE;
}

/* Is the expansion point the origin (the historical, unchanged path)? */
static bool is_origin(const Expr* pt) {
    return pt == NULL || (pt->type == EXPR_INTEGER && pt->data.integer == 0);
}

/* DSolve::serpt -- a pinned series method declining because the conditions sit at
 * several points.  Emitted by the primary entry of each method only (the shifted
 * fallback declines silently), so it fires once per call. */
static void serpt_message(const DSolveProblem* P) {
    Expr** ps = mth_xmalloc((P->ncond ? P->ncond : 1) * sizeof(Expr*));
    size_t n = 0;
    for (size_t c = 0; c < P->ncond; c++)
        if (P->conds[c].fi == 0) ps[n++] = expr_copy(P->conds[c].point);
    Expr* lst = expr_new_function(expr_new_symbol(SYM_List), ps, n);
    free(ps);
    char* pts = expr_to_string(lst);
    mth_message("DSolve", "serpt",
        "The conditions are given at the points %s; a truncated series about one "
        "point cannot meet conditions at different points.", pts ? pts : "");
    free(pts);
    expr_free(lst);
}

/* Are P and Q both finite at x == pt (an ordinary point)?  Args borrowed. */
static bool ordinary_at(const Expr* Pc, const Expr* Qc, const char* x, const Expr* pt) {
    arith_warnings_mute_push();   /* probing a pole legitimately forms 1/0 */
    Expr* pv = ds_simplify(ds_subst(expr_copy((Expr*)Pc), expr_new_symbol(x), expr_copy((Expr*)pt)));
    Expr* qv = ds_simplify(ds_subst(expr_copy((Expr*)Qc), expr_new_symbol(x), expr_copy((Expr*)pt)));
    arith_warnings_mute_pop();
    bool ok = is_finite_value(pv) && is_finite_value(qv);
    expr_free(pv); expr_free(qv);
    return ok;
}

/* ------------------------------------------------------------------ *
 *  Cascade entry                                                      *
 * ------------------------------------------------------------------ */
/* The expansion point is the initial-condition point when there is one.  An IC
 * point x0 != 0 must be ORDINARY (a Frobenius series about a singular x0 != 0 is
 * not built, and a series about any other point cannot be fitted at x0), else the
 * method declines.  With no conditions, or conditions at 0, x == 0 is classified
 * ordinary / regular singular / irregular exactly as before.  Conditions at
 * several points decline with DSolve::serpt. */
Expr** dsolve_frobenius_try(DSolveProblem* P, size_t* nbranch) {
    Expr* Pc; Expr* Qc;
    if (!dsolve_second_order_PQ(P, &Pc, &Qc)) return NULL;
    const char* x = P->ind_names[0];
    int N = FROB_ORDER;

    Expr* x0 = NULL;
    if (series_ic_point(P, &x0) == SIC_MANY) {
        serpt_message(P);
        expr_free(Pc); expr_free(Qc);
        return NULL;
    }

    Expr* body = NULL;
    if (!is_origin(x0)) {
        if (ordinary_at(Pc, Qc, x, x0)) body = frobenius_ordinary_at(Pc, Qc, x, x0, N);
    } else {
        int pord = pole_order(Pc, x, 2);
        int qord = pole_order(Qc, x, 2);
        if (pord == 0 && qord == 0)
            body = frobenius_ordinary(Pc, Qc, x, N);
        else if (pord >= 0 && pord <= 1 && qord >= 0 && qord <= 2)
            body = frobenius_regsing(Pc, Qc, x, N);   /* else irregular -> decline */
    }

    if (x0) expr_free(x0);
    expr_free(Pc); expr_free(Qc);
    if (!body) return NULL;
    Expr** out = mth_xmalloc(sizeof(Expr*));
    out[0] = body;
    *nbranch = 1;
    return out;
}

/* True iff e is a rational function of x (Numerator and Denominator of Together[e]
 * are both polynomials in x). */
static bool is_rational_in(const Expr* e, const char* x) {
    Expr* tg  = eval_and_free(ds_call1("Together", expr_copy((Expr*)e)));
    Expr* num = eval_and_free(ds_call1("Numerator", expr_copy(tg)));
    Expr* den = eval_and_free(ds_call1("Denominator", tg));      /* consumes tg */
    Expr* q1  = eval_and_free(ds_call2("PolynomialQ", num, expr_new_symbol(x)));
    Expr* q2  = eval_and_free(ds_call2("PolynomialQ", den, expr_new_symbol(x)));
    const char* T = intern_symbol("True");
    bool ok = (q1->type == EXPR_SYMBOL && q1->data.symbol.name == T)
           && (q2->type == EXPR_SYMBOL && q2->data.symbol.name == T);
    expr_free(q1); expr_free(q2);
    return ok;
}

/* Method -> "PowerSeries" fallback: expand about a small ordinary point when x=0
 * is not usable, so a requested series of a linear ODE is still produced.  Kept
 * separate from dsolve_frobenius_try (and unregistered as a direct builtin) so
 * DSolve`PowerSeries / `FrobeniusSeries keep their "series about the origin,
 * else decline" contract.  Reached only after dsolve_frobenius_try has declined
 * (x=0 irregular, or regular-singular but obstructed), i.e. x=0 is not ordinary.
 * Restricted to RATIONAL P,Q: for a rational-coefficient linear ODE the series
 * about any ordinary point converges and is the natural answer (In[7], the
 * x^4 y''+... example).  A transcendental coefficient (e.g. Exp[1/x]) is left
 * unevaluated, matching Mathematica, rather than expanded about an arbitrary point. */
Expr** dsolve_frobenius_shifted_try(DSolveProblem* P, size_t* nbranch) {
    Expr* Pc; Expr* Qc;
    if (!dsolve_second_order_PQ(P, &Pc, &Qc)) return NULL;
    const char* x = P->ind_names[0];

    Expr* x0 = NULL;
    /* Conditions present: the only correct centre is their point.  An ordinary IC
     * point x0 != 0 is normally taken by dsolve_frobenius_try already (including a
     * TRANSCENDENTAL coefficient: x^2 y'' + (x+1) y' + 3 Log[x] y == 0, y[1]==2,
     * y'[1]==0, §2.2.14-1385 -- taylor_coeff_at differentiates the Log
     * symbolically); this branch keeps the same Taylor expansion about the IC point
     * as a backstop.  A SINGULAR IC point, or conditions at several points, DECLINE:
     * a series about some other point fitted at x0 is a wrong answer, not an
     * approximation (the multi-point message was already emitted by
     * dsolve_frobenius_try). */
    Expr* icpt = NULL;
    if (series_ic_point(P, &icpt) != SIC_NONE) {
        if (icpt && ordinary_at(Pc, Qc, x, icpt)) x0 = icpt;
        else if (icpt) expr_free(icpt);
        if (!x0) { expr_free(Pc); expr_free(Qc); return NULL; }
    }
    /* No conditions: the rational-coefficient fallback about a small ordinary
     * point (unchanged behaviour -- transcendental coefficients decline here). */
    if (!x0) {
        if (!is_rational_in(Pc, x) || !is_rational_in(Qc, x)) {
            expr_free(Pc); expr_free(Qc); return NULL;
        }
        x0 = find_ordinary_point(Pc, Qc, x);
    }
    Expr* body = NULL;
    if (x0) { body = frobenius_ordinary_at(Pc, Qc, x, x0, FROB_ORDER); expr_free(x0); }
    expr_free(Pc); expr_free(Qc);
    if (!body) return NULL;
    Expr** out = mth_xmalloc(sizeof(Expr*));
    out[0] = body;
    *nbranch = 1;
    return out;
}

/* ------------------------------------------------------------------ *
 *  First-order power series about an ordinary point x0                 *
 * ------------------------------------------------------------------ */
/* For y' == F(x, y), expand y = Sum a_n t^n, t = x - x0, with a_0 = C[1]: since
 * y' == F, [t^n] F(x, y(x)) == (n+1) a_{n+1}, and [t^n] F depends only on
 * a_0..a_n, so the coefficients follow by one Taylor read per order (substituting
 * the partial sum back into F).  x0 is the initial-condition point (0 without
 * conditions; decline with DSolve::serpt for conditions at several points).
 * Declines when x0 is not ordinary (F(x0, C[1]) not finite).
 * SymPy's `1st_power_series`. */
Expr** dsolve_first_order_series_try(DSolveProblem* P, size_t* nbranch) {
    if (P->nfun != 1 || P->neq != 1 || P->max_order[0] != 1) return NULL;
    const char* yname = P->fun_names[0];
    const char* x = P->ind_names[0];
    /* Expansion point: the IC point x0 when there is one (see series_ic_point);
     * a series in t = x - x0, so the condition y(x0) == v fixes a_0 exactly. */
    Expr* x0 = NULL;
    if (series_ic_point(P, &x0) == SIC_MANY) { serpt_message(P); return NULL; }
    if (!x0) x0 = expr_new_integer(0);
    bool origin = is_origin(x0);

    Expr* F = dsolve_solve_top_derivative(P, 1);          /* y' == F(x, y[x]) */
    if (!F) { expr_free(x0); return NULL; }
    int N = FROB_ORDER;

    /* calloc: a loop that stops early (a pole at x0) leaves the later slots
     * unwritten, and the decline path frees every a[k] (glibc segfault). */
    Expr** a = mth_xcalloc((size_t)(N + 1), sizeof(Expr*));
    a[0] = ds_const(1);                                    /* a_0 = C[1] */
    bool ok = true;
    /* a pole at x0=0 (F not analytic there) legitimately forms 1/0 while probing;
     * mute Power::infy so the pinned decline is silent (auto already mutes) */
    arith_warnings_mute_push();
    for (int n = 0; n <= N - 1 && ok; n++) {
        /* Ypart = Sum_{k=0}^{n} a_k t^k, t = x - x0 (t = x at the origin) */
        Expr** cc = mth_xmalloc((size_t)(n + 1) * sizeof(Expr*));
        for (int k = 0; k <= n; k++) {
            Expr* t = origin ? expr_new_symbol(x)
                             : A2(expr_new_symbol(x), Neg(expr_copy(x0)));
            cc[k] = (k == 0) ? expr_copy(a[0])
                             : T2(expr_copy(a[k]), PowE(t, expr_new_integer(k)));
            if (k == 0) expr_free(t);
        }
        Expr* Ypart = eval_and_free(expr_new_function(expr_new_symbol(SYM_Plus), cc, (size_t)(n + 1)));
        free(cc);
        /* [t^n] of F with y[x] -> Ypart, divided by (n+1) */
        Expr* Fsub = ds_subst(expr_copy(F), ds_make_funcapp(yname, 0, x), Ypart);
        Expr* cn = origin ? taylor_coeff(Fsub, x, n) : taylor_coeff_at(Fsub, x, x0, n);
        expr_free(Fsub);
        a[n + 1] = ds_simplify(T2(cn, Inv(expr_new_integer(n + 1))));
        if (!is_finite_value(a[n + 1])) ok = false;
    }
    arith_warnings_mute_pop();
    expr_free(F);
    if (!ok) {
        for (int k = 0; k <= N; k++) if (a[k]) expr_free(a[k]);
        free(a); expr_free(x0);
        return NULL;
    }

    Expr** cc = mth_xmalloc((size_t)(N + 1) * sizeof(Expr*));
    for (int i = 0; i <= N; i++) cc[i] = expr_copy(a[i]);
    Expr* body = mk_seriesdata_at(x, x0, cc, (size_t)(N + 1), 0, N + 1, 1);
    free(cc);
    expr_free(x0);
    for (int k = 0; k <= N; k++) expr_free(a[k]);
    free(a);

    Expr** out = mth_xmalloc(sizeof(Expr*));
    out[0] = body;
    *nbranch = 1;
    return out;
}

static Expr* builtin_dsolve_frobenius(Expr* res) {
    return dsolve_method_builtin(res, dsolve_frobenius_try);
}

static Expr* builtin_dsolve_first_order_series(Expr* res) {
    return dsolve_method_builtin(res, dsolve_first_order_series_try);
}

void dsolve_frobenius_init(void) {
    symtab_add_builtin("DSolve`PowerSeries", builtin_dsolve_frobenius);
    symtab_get_def("DSolve`PowerSeries")->attributes |= ATTR_PROTECTED;
    symtab_set_docstring("DSolve`PowerSeries",
        "DSolve`PowerSeries[eqn, y, x] gives a truncated power-series solution of a "
        "second-order linear ODE about an ordinary point (the initial-condition point "
        "when conditions are given, else x == 0), as a SeriesData.");

    symtab_add_builtin("DSolve`FrobeniusSeries", builtin_dsolve_frobenius);
    symtab_get_def("DSolve`FrobeniusSeries")->attributes |= ATTR_PROTECTED;
    symtab_set_docstring("DSolve`FrobeniusSeries",
        "DSolve`FrobeniusSeries[eqn, y, x] gives a truncated Frobenius series solution "
        "y == x^s Sum a_n x^n of a second-order linear ODE about a regular singular "
        "point x == 0 (indicial quadratic s(s-1)+P0 s+Q0 == 0; equal, non-integer- "
        "and positive-integer-difference roots handled, with a Log term for equal "
        "roots and for an obstructed integer difference).");

    symtab_add_builtin("DSolve`FirstOrderPowerSeries", builtin_dsolve_first_order_series);
    symtab_get_def("DSolve`FirstOrderPowerSeries")->attributes |= ATTR_PROTECTED;
    symtab_set_docstring("DSolve`FirstOrderPowerSeries",
        "DSolve`FirstOrderPowerSeries[eqn, y, x] gives a truncated power-series solution "
        "of a first-order ODE y' == F(x, y) about an ordinary point (the initial-condition "
        "point when a condition is given, else x == 0; a_0 == C[1]), "
        "as a SeriesData.");
}
