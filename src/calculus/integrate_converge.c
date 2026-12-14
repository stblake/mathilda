/* integrate_converge.c
 *
 * The shared convergence certificate of the closed-form definite-integration
 * methods (see integrate_converge.h for the contract).
 *
 * Structure.
 *   1. ord_at        leading order p (and log power k) of the integrand at a
 *                    finite point c: f ~ C (x - c)^p Log^k.
 *   2. asy_inf       the integrand at +Infinity as an amplitude x^P Log^K times
 *                    an exponential part W (trig/hyperbolic/exp factors and the
 *                    Hankel surrogates of Bessel functions).
 *   3. inf_verdict   W -> TrigToExp -> sum of C_j E^(H_j); each phase class is
 *                    decided by the real parts of H_j's leading coefficients.
 *   4. sing_points   the interior singular points of the integrand (zeros of
 *                    the bases of non-integer / negative powers, Log arguments,
 *                    poles of Tan/Sec/Csc/Cot, Bessel Y/K arguments).
 *   5. integrate_conv_certify   combines the endpoint, interior and Infinity
 *                    verdicts.
 *
 * Soundness.  Each local order carries an `exact` flag.  A lower bound on the
 * order of a zero (an undecided leading coefficient), or an upper bound on the
 * growth at Infinity (a Plus whose leading terms might cancel), still proves
 * convergence but never divergence: ICONV_DIVERGES is returned only from exact
 * data, so a method may act on it (decline and stop the cascade).
 *
 * Every probe evaluation runs inside a quiet region whose diagnostics are
 * rolled back, so the certificate is invisible to Quiet[] and Check[].
 */

#include "integrate_converge.h"
#include "integrate_newton_leibniz.h"   /* integrate_emit_idiv */
#include "expr.h"
#include "eval.h"
#include "symtab.h"
#include "attr.h"
#include "arithmetic.h"
#include "sym_names.h"
#include "message.h"

#include <stdbool.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

/* ---- construction / evaluation helpers ---------------------------------- */

static Expr* cp(const Expr* e) { return expr_copy((Expr*)e); }
static Expr* mk_int(long v) { return expr_new_integer((int64_t)v); }
static Expr* mk_sym(const char* s) { return expr_new_symbol(s); }
static Expr* mk_fn(const char* h, Expr** a, size_t n) {
    return expr_new_function(expr_new_symbol(h), a, n);
}
static Expr* mk_fn1(const char* h, Expr* a) { Expr* v[1] = {a}; return mk_fn(h, v, 1); }
static Expr* mk_fn2(const char* h, Expr* a, Expr* b) { Expr* v[2] = {a, b}; return mk_fn(h, v, 2); }
static Expr* Tms(Expr* a, Expr* b) { return mk_fn2("Times", a, b); }
static Expr* Pls(Expr* a, Expr* b) { return mk_fn2("Plus", a, b); }
static Expr* Neg(Expr* a) { return Tms(mk_int(-1), a); }

static Expr* eval_take(Expr* call) {
    Expr* r = evaluate(call);       /* evaluate does not free its input */
    expr_free(call);
    return r;
}
static Expr* ev1(const char* h, Expr* a) { return eval_take(mk_fn1(h, a)); }
static Expr* simp(Expr* e) { return ev1("Simplify", e); }
static Expr* simp_as(Expr* e, Expr* as) {
    return as ? eval_take(mk_fn2("Simplify", e, cp(as))) : simp(e);
}

static bool head_is(const Expr* e, const char* name) {
    return e && e->type == EXPR_FUNCTION &&
           e->data.function.head->type == EXPR_SYMBOL &&
           strcmp(e->data.function.head->data.symbol.name, name) == 0;
}
static bool sym_is(const Expr* e, const char* name) {
    return e && e->type == EXPR_SYMBOL && strcmp(e->data.symbol.name, name) == 0;
}
static size_t argc_of(const Expr* e) {
    return (e && e->type == EXPR_FUNCTION) ? e->data.function.arg_count : 0;
}
static Expr* arg_of(const Expr* e, size_t i) { return e->data.function.args[i]; }

static bool is_x(const Expr* e, const Expr* x) {
    return e && e->type == EXPR_SYMBOL && e->data.symbol.name == x->data.symbol.name;
}
static bool has_x(const Expr* e, const Expr* x) {
    if (!e) return false;
    if (e->type == EXPR_SYMBOL) return is_x(e, x);
    if (e->type != EXPR_FUNCTION) return false;
    if (has_x(e->data.function.head, x)) return true;
    for (size_t i = 0; i < e->data.function.arg_count; i++)
        if (has_x(e->data.function.args[i], x)) return true;
    return false;
}
static bool is_int(const Expr* e, int64_t v) {
    return e && e->type == EXPR_INTEGER && e->data.integer == v;
}
static bool is_pos_inf(const Expr* b) {
    if (sym_is(b, "Infinity")) return true;
    return head_is(b, "DirectedInfinity") && argc_of(b) == 1 && is_int(arg_of(b, 0), 1);
}
static bool is_neg_inf(const Expr* a) {
    if (head_is(a, "DirectedInfinity") && argc_of(a) == 1 && is_int(arg_of(a, 0), -1))
        return true;
    return head_is(a, "Times") && argc_of(a) == 2 && is_int(arg_of(a, 0), -1) &&
           is_pos_inf(arg_of(a, 1));
}

/* A value that a substitution produced but that is not a finite number: an
 * infinity, Indeterminate, or an unevaluated 0^p. */
static bool nonfinite(const Expr* e) {
    if (!e) return true;
    if (e->type == EXPR_SYMBOL)
        return sym_is(e, "Infinity") || sym_is(e, "ComplexInfinity") ||
               sym_is(e, "Indeterminate") || sym_is(e, "$Failed");
    if (e->type != EXPR_FUNCTION) return false;
    if (head_is(e, "DirectedInfinity")) return true;
    if (head_is(e, "Power") && argc_of(e) == 2 && is_int(arg_of(e, 0), 0)) return true;
    for (size_t i = 0; i < e->data.function.arg_count; i++)
        if (nonfinite(e->data.function.args[i])) return true;
    return false;
}

/* Decide a predicate (consumed) under `as`: +1 True, -1 False, 0 undecided.
 * Simplify first, then the Refine sign prover (Simplify leaves some plain
 * implications such as 1/2 + n > 0 under n > 0 unreduced).  On 0, *resid (when
 * non-NULL) receives the Simplify residual for display. */
static int tri(Expr* pred, Expr* as, Expr** resid) {
    if (resid) *resid = NULL;
    Expr* keep = cp(pred);
    Expr* s = simp_as(pred, as);
    int r = 0;
    if (sym_is(s, "True")) r = 1;
    else if (sym_is(s, "False")) r = -1;
    if (r == 0) {
        Expr* t = as ? eval_take(mk_fn2("Refine", cp(keep), cp(as))) : ev1("Refine", cp(keep));
        if (sym_is(t, "True")) r = 1;
        else if (sym_is(t, "False")) r = -1;
        expr_free(t);
    }
    expr_free(keep);
    if (r == 0 && resid) *resid = s; else expr_free(s);
    return r;
}

/* e evaluated at x -> c, quietly (owned, may be non-finite). */
static Expr* value_at(const Expr* e, const Expr* x, const Expr* c) {
    Expr* sub = mk_fn2("ReplaceAll", cp(e), mk_fn2("Rule", cp(x), cp(c)));
    Expr* v = eval_take(mk_fn1("Quiet", sub));
    if (v && !nonfinite(v) && !has_x(v, x)) v = ev1("Quiet", mk_fn1("Simplify", v));
    return v;
}

/* Is `e` a numeric quantity (no free symbols other than constants)? */
static bool numeric_q(const Expr* e) {
    Expr* r = ev1("NumericQ", cp(e));
    bool t = sym_is(r, "True");
    expr_free(r);
    return t;
}

/* ======================================================================
 * 1. Leading order at a finite point
 * ====================================================================== */

typedef struct {
    Expr* p;      /* order (owned); f ~ C (x-c)^p Log^k */
    long  k;      /* power of the logarithm             */
    bool  exact;  /* p is the order, not a lower bound  */
} Ord;

static void ord_set(Ord* o, Expr* p, long k, bool exact) { o->p = p; o->k = k; o->exact = exact; }

/* Regime conditions an order was read under.  The order of Log[1 + x^a] at
 * x = 0 is a when Re[a] > 0 (the argument tends to 1 and Log[1 + u] ~ u) and a
 * logarithm otherwise, a piecewise order that Ord cannot hold.  When the
 * regime is undecided, ord_at reads the order under the regime's condition and
 * records it here; point_verdict then makes the verdict conditional on it (a
 * sufficient condition: PROVED becomes CONDITIONAL, DIVERGES becomes UNKNOWN,
 * since it was shown only inside the regime).  Owned And-chain or NULL; saved
 * and restored around each point verdict. */
static Expr* g_ord_req = NULL;
static void ord_require(Expr* c) {
    g_ord_req = g_ord_req ? mk_fn2("And", g_ord_req, c) : c;
}

#define ORD_MAX_DERIV 10

/* Order of an ANALYTIC factor g at c: the first non-vanishing derivative.  An
 * undecided zero test stops with a lower bound.  False when a value or a
 * derivative is not finite at c (g is not analytic there). */
static bool ord_analytic(const Expr* g, const Expr* x, const Expr* c, Expr* as, Ord* o) {
    Expr* d = cp(g);
    for (long j = 0; j <= ORD_MAX_DERIV; j++) {
        if (j > 0) d = eval_take(mk_fn2("D", d, cp(x)));
        Expr* v = value_at(d, x, c);
        if (!v || nonfinite(v) || has_x(v, x)) { if (v) expr_free(v); expr_free(d); return false; }
        int z = tri(mk_fn2("Equal", v, mk_int(0)), as, NULL);   /* consumes v */
        if (z == -1) { expr_free(d); ord_set(o, mk_int(j), 0, true); return true; }
        if (z == 0)  { expr_free(d); ord_set(o, mk_int(j), 0, false); return true; }
    }
    expr_free(d);
    ord_set(o, mk_int(ORD_MAX_DERIV + 1), 0, false);
    return true;
}

/* Is the order a known numeric constant?  *out receives its value. */
static bool ord_numeric(const Ord* o, double* out) {
    if (!numeric_q(o->p)) return false;
    Expr* n = ev1("N", mk_fn1("Re", cp(o->p)));
    bool ok = false;
    if (n && n->type == EXPR_REAL) { *out = n->data.real; ok = true; }
    else if (n && n->type == EXPR_INTEGER) { *out = (double)n->data.integer; ok = true; }
    if (n) expr_free(n);
    return ok;
}

static bool ord_at(const Expr* e, const Expr* x, const Expr* c, Expr* as, Ord* o);

/* Bessel family at the point where its argument vanishes. */
static bool ord_bessel(const Expr* e, const Expr* x, const Expr* c, Expr* as, Ord* o) {
    const Expr* nu = arg_of(e, 0);
    const Expr* z  = arg_of(e, 1);
    if (has_x(nu, x)) return false;
    Ord oz;
    if (!ord_at(z, x, c, as, &oz)) return false;
    double zn;
    bool znum = ord_numeric(&oz, &zn);
    if (!znum || !oz.exact || oz.k != 0 || zn == 0.0) {
        expr_free(oz.p);
        return ord_analytic(e, x, c, as, o);         /* argument does not vanish */
    }
    if (zn < 0) { expr_free(oz.p); return false; }  /* argument has a pole */
    bool jlike = head_is(e, "BesselJ") || head_is(e, "BesselI");
    if (jlike) {
        /* J_nu(z) ~ z^nu, except J_{-n} = (-1)^n J_n ~ z^n. */
        bool negint = nu->type == EXPR_INTEGER && nu->data.integer < 0;
        Expr* nn = negint ? mk_int(-nu->data.integer) : cp(nu);
        bool exact = negint || numeric_q(nu);
        ord_set(o, simp(Tms(nn, oz.p)), 0, exact);
        return true;
    }
    /* Y_nu, K_nu: z^(-|Re nu|), Log z at nu = 0. */
    if (is_int(nu, 0)) { expr_free(oz.p); ord_set(o, mk_int(0), 1, true); return true; }
    Expr* rn = numeric_q(nu) ? ev1("Abs", mk_fn1("Re", cp(nu)))
                             : mk_fn1("Abs", mk_fn1("Re", cp(nu)));
    ord_set(o, simp(Neg(Tms(rn, oz.p))), 0, numeric_q(nu));
    return true;
}

static bool ord_at(const Expr* e, const Expr* x, const Expr* c, Expr* as, Ord* o) {
    if (!has_x(e, x)) { ord_set(o, mk_int(0), 0, true); return true; }
    if (head_is(e, "Times")) {
        Expr* p = mk_int(0); long k = 0; bool exact = true;
        for (size_t i = 0; i < argc_of(e); i++) {
            Ord oi;
            if (!ord_at(arg_of(e, i), x, c, as, &oi)) { expr_free(p); return false; }
            p = Pls(p, oi.p); k += oi.k; exact = exact && oi.exact;
        }
        ord_set(o, simp(p), k, exact);
        return true;
    }
    if (head_is(e, "Power") && argc_of(e) == 2 && !has_x(arg_of(e, 1), x)) {
        const Expr* ex = arg_of(e, 1);
        Ord ob;
        if (!ord_at(arg_of(e, 0), x, c, as, &ob)) return false;
        if (is_int(ob.p, 0) && ob.k == 0 && ob.exact) {      /* base -> nonzero constant */
            ord_set(o, ob.p, 0, true);
            return true;
        }
        /* A lower bound scales to a lower bound only under a positive exponent. */
        if (!ob.exact && tri(mk_fn2("Greater", cp(ex), mk_int(0)), as, NULL) != 1) {
            expr_free(ob.p); return false;
        }
        long k = 0;
        if (ob.k != 0) {
            if (ex->type != EXPR_INTEGER) { expr_free(ob.p); return false; }
            k = ob.k * (long)ex->data.integer;
        }
        ord_set(o, simp(Tms(cp(ex), ob.p)), k, ob.exact);
        return true;
    }
    if (head_is(e, "Log") && argc_of(e) == 1) {
        Ord og;
        if (ord_at(arg_of(e, 0), x, c, as, &og)) {
            double v;
            bool num = ord_numeric(&og, &v);
            expr_free(og.p);
            if (num && og.exact && og.k == 0 && v != 0.0) {    /* Log of a zero or a pole */
                ord_set(o, mk_int(0), 1, true);
                return true;
            }
            if (ord_analytic(e, x, c, as, o)) return true;    /* Log of a nonzero value */
        }
        /* Log[h] with h - 1 ~ C (x - c)^q, q symbolic (h = 1 + x^a): when
         * Re q > 0, h -> 1 and Log[h] ~ h - 1 has the exact order q. */
        Expr* hm1 = simp(Pls(cp(arg_of(e, 0)), mk_int(-1)));
        Ord oq;
        bool got = hm1 && has_x(hm1, x) && ord_at(hm1, x, c, as, &oq);
        if (hm1) expr_free(hm1);
        if (!got) return false;
        if (!oq.exact || oq.k != 0) { expr_free(oq.p); return false; }
        Expr* resid = NULL;
        int t = tri(mk_fn2("Greater", mk_fn1("Re", cp(oq.p)), mk_int(0)), as, &resid);
        if (t == -1) { expr_free(oq.p); return false; }
        if (t == 0) {
            if (!resid) { expr_free(oq.p); return false; }
            ord_require(resid);
        } else if (resid) expr_free(resid);
        ord_set(o, oq.p, 0, true);
        return true;
    }
    if ((head_is(e, "BesselJ") || head_is(e, "BesselI") || head_is(e, "BesselY") ||
         head_is(e, "BesselK")) && argc_of(e) == 2)
        return ord_bessel(e, x, c, as, o);
    if (head_is(e, "Abs") && argc_of(e) == 1)                /* |g| vanishes with g */
        return ord_at(arg_of(e, 0), x, c, as, o);
    if ((head_is(e, "Tan") || head_is(e, "Cot") || head_is(e, "Sec") || head_is(e, "Csc")) &&
        argc_of(e) == 1) {
        /* Rewritten over Sin and Cos, whose zeros are analytic orders. */
        const Expr* g = arg_of(e, 0);
        Expr* r = head_is(e, "Tan") ? Tms(mk_fn1("Sin", cp(g)), mk_fn2("Power", mk_fn1("Cos", cp(g)), mk_int(-1)))
                : head_is(e, "Cot") ? Tms(mk_fn1("Cos", cp(g)), mk_fn2("Power", mk_fn1("Sin", cp(g)), mk_int(-1)))
                : head_is(e, "Sec") ? mk_fn2("Power", mk_fn1("Cos", cp(g)), mk_int(-1))
                                    : mk_fn2("Power", mk_fn1("Sin", cp(g)), mk_int(-1));
        /* held: the rewrite must not evaluate back to Tan */
        bool ok = false;
        if (head_is(r, "Times")) {
            Ord o1, o2;
            if (ord_at(arg_of(r, 0), x, c, as, &o1)) {
                if (ord_at(arg_of(r, 1), x, c, as, &o2)) {
                    ord_set(o, simp(Pls(o1.p, o2.p)), o1.k + o2.k, o1.exact && o2.exact);
                    ok = true;
                } else expr_free(o1.p);
            }
        } else ok = ord_at(r, x, c, as, o);
        expr_free(r);
        return ok;
    }
    if (ord_analytic(e, x, c, as, o)) return true;
    if (head_is(e, "Plus")) {
        /* Not analytic: the smallest term order; exact only when unique (equal
         * leading orders may cancel). */
        double best = 0; Expr* bp = NULL; long bk = 0; bool bex = false; int ties = 0;
        for (size_t i = 0; i < argc_of(e); i++) {
            Ord oi; double v;
            if (!ord_at(arg_of(e, i), x, c, as, &oi)) { if (bp) expr_free(bp); return false; }
            if (!ord_numeric(&oi, &v)) { expr_free(oi.p); if (bp) expr_free(bp); return false; }
            if (!bp || v < best - 1e-12) {
                if (bp) expr_free(bp);
                bp = oi.p; best = v; bk = oi.k; bex = oi.exact; ties = 1;
            } else {
                if (v < best + 1e-12) { ties++; if (oi.k > bk) bk = oi.k; }
                expr_free(oi.p);
            }
        }
        if (!bp) return false;
        ord_set(o, bp, bk, bex && ties == 1);
        return true;
    }
    return false;
}

/* ======================================================================
 * Verdict accumulation
 * ====================================================================== */

typedef struct {
    int   state;   /* ICONV_* (PROVED until something else is seen) */
    Expr* cond;    /* And of conditions (owned)                      */
} Acc;

static void acc_add(Acc* acc, int v, Expr* cond) {
    if (v == ICONV_DIVERGES) acc->state = ICONV_DIVERGES;
    else if (v == ICONV_UNKNOWN) { if (acc->state != ICONV_DIVERGES) acc->state = ICONV_UNKNOWN; }
    else if (v == ICONV_CONDITIONAL) {
        if (acc->state == ICONV_PROVED) acc->state = ICONV_CONDITIONAL;
        if (cond) { acc->cond = acc->cond ? mk_fn2("And", acc->cond, cond) : cond; cond = NULL; }
    }
    if (cond) expr_free(cond);
}

/* Decide "Re p  OP thr" with the logarithmic boundary rule: the integral of
 * t^p Log^k converges iff Re p > -1, or Re p == -1 and k < -1 (at a finite
 * point); the Infinity analogue is passed as (sign = -1): Re P < thr, or
 * Re P == thr and K < kthr. */
static int exponent_verdict(Expr* p, long k, bool exact, int sign, Expr* thr, long kthr,
                            Expr* as, Expr** cond) {
    *cond = NULL;
    Expr* rep = mk_fn1("Re", cp(p));
    Expr* strict = (sign > 0) ? mk_fn2("Greater", cp(rep), cp(thr))
                              : mk_fn2("Less", cp(rep), cp(thr));
    Expr* resid = NULL;
    int t = tri(strict, as, &resid);
    if (t == 1) { expr_free(rep); return ICONV_PROVED; }
    if (t == -1) {
        int eq = tri(mk_fn2("Equal", cp(rep), cp(thr)), as, NULL);
        expr_free(rep);
        if (eq == 1 && k < kthr) return ICONV_PROVED;
        if (!exact) return ICONV_UNKNOWN;
        if (eq == 0 && k < kthr) return ICONV_UNKNOWN;
        return ICONV_DIVERGES;
    }
    expr_free(rep);
    if (!resid) return ICONV_UNKNOWN;
    *cond = resid;
    return ICONV_CONDITIONAL;
}

/* ---- the limit fallback (a point the order analysis cannot read) --------
 *
 * ord_at reads the order of a power, a logarithm, a Bessel function, an
 * analytic factor.  An essential singularity (the 0 of E^(1/x)), an
 * oscillating factor of an unbounded argument (Sin[1/x]) or a head it does
 * not know has no order; for those the certificate falls back to two
 * one-sided limits, each a proof:
 *   - |x - c|^(9/10) f bounded as x -> c from the side: |f| <= C |x - c|^(-9/10)
 *     is absolutely integrable there (PROVED);
 *   - (x - c) f -> L, L a nonzero number or a directed infinity: then
 *     Re(conj(L) (x - c) f) is eventually >= |L|^2/2 (or -> +Infinity), so
 *     conj(L) f >= |L|^2/(2|x - c|) on one side, a non-integrable bound of one
 *     sign (DIVERGES).  E^(1/x) x at 0 from above: x^2 E^(1/x) -> Infinity.
 * At Infinity the same pair reads x^(11/10) f bounded (PROVED) and x f -> L
 * (DIVERGES).  An undecided or oscillating limit proves nothing. */

typedef enum { SIDE_BOTH = 0, SIDE_ABOVE = 1, SIDE_BELOW = -1 } Side;

/* Limit[g, x -> c] from `side` under `as`, quietly (owned, may be NULL). */
static Expr* lim_side(Expr* g, const Expr* x, const Expr* c, Side side, Expr* as) {
    Expr* opts[4]; size_t no = 0;
    opts[no++] = g;
    opts[no++] = mk_fn2("Rule", cp(x), cp(c));
    if (side != SIDE_BOTH)
        opts[no++] = mk_fn2("Rule", mk_sym("Direction"),
                            expr_new_string(side == SIDE_ABOVE ? "FromAbove" : "FromBelow"));
    if (as) opts[no++] = mk_fn2("Rule", mk_sym("Assumptions"), cp(as));
    return eval_take(mk_fn1("Quiet", mk_fn("Limit", opts, no)));
}

/* A limit value that bounds a function: a finite number or a finite Interval
 * (the range of a bounded oscillating factor). */
static bool lim_bounded(const Expr* v, const Expr* x) {
    if (!v || has_x(v, x) || nonfinite(v) || head_is(v, "Limit")) return false;
    if (numeric_q(v)) return true;
    if (!head_is(v, "Interval")) return false;
    for (size_t i = 0; i < argc_of(v); i++) {
        const Expr* iv = arg_of(v, i);
        if (!head_is(iv, "List")) return false;
        for (size_t j = 0; j < argc_of(iv); j++)
            if (!numeric_q(arg_of(iv, j)) || nonfinite(arg_of(iv, j))) return false;
    }
    return true;
}

/* A limit value L that proves divergence of f ~ L/dist: a nonzero number, or
 * a directed infinity (never ComplexInfinity, whose direction is unknown). */
static bool lim_nonzero_or_directed(const Expr* v, const Expr* x) {
    if (!v || has_x(v, x)) return false;
    if (sym_is(v, "Infinity")) return true;
    if (head_is(v, "DirectedInfinity") && argc_of(v) == 1) return numeric_q(arg_of(v, 0));
    if (head_is(v, "Times") && argc_of(v) == 2 && is_int(arg_of(v, 0), -1) &&
        sym_is(arg_of(v, 1), "Infinity")) return true;
    if (nonfinite(v) || !numeric_q(v)) return false;
    Expr* z = ev1("PossibleZeroQ", cp(v));
    bool zero = sym_is(z, "True");
    expr_free(z);
    return !zero;
}

/* dist = the distance to c on `side` (x - c above, c - x below). */
static Expr* side_dist(const Expr* x, const Expr* c, Side side) {
    return side == SIDE_ABOVE ? Pls(cp(x), Neg(cp(c))) : Pls(cp(c), Neg(cp(x)));
}

static int point_limit_verdict(const Expr* f, const Expr* x, const Expr* c, Side side,
                               Expr* as) {
    Expr* g = Tms(mk_fn2("Power", side_dist(x, c, side),
                         mk_fn2("Rational", mk_int(9), mk_int(10))), cp(f));
    Expr* L = lim_side(g, x, c, side, as);
    bool bounded = lim_bounded(L, x);
    if (L) expr_free(L);
    if (bounded) return ICONV_PROVED;
    Expr* h = Tms(side_dist(x, c, side), cp(f));
    Expr* M = lim_side(h, x, c, side, as);
    bool div = lim_nonzero_or_directed(M, x);
    if (M) expr_free(M);
    return div ? ICONV_DIVERGES : ICONV_UNKNOWN;
}

static int inf_limit_verdict(const Expr* f, const Expr* x, Expr* as) {
    Expr* inf = mk_sym("Infinity");
    Expr* g = Tms(mk_fn2("Power", cp(x), mk_fn2("Rational", mk_int(11), mk_int(10))), cp(f));
    Expr* L = lim_side(g, x, inf, SIDE_BOTH, as);
    bool bounded = lim_bounded(L, x);
    if (L) expr_free(L);
    int v = ICONV_UNKNOWN;
    if (bounded) v = ICONV_PROVED;
    else {
        Expr* M = lim_side(Tms(cp(x), cp(f)), x, inf, SIDE_BOTH, as);
        if (lim_nonzero_or_directed(M, x)) v = ICONV_DIVERGES;
        if (M) expr_free(M);
    }
    expr_free(inf);
    return v;
}

/* Verdict at a finite point c (an endpoint or an interior singularity),
 * approached from `side` (SIDE_BOTH: both sides of an interior point). */
static int point_verdict(const Expr* f, const Expr* x, const Expr* c, Side side,
                         Expr* as, Expr** cond) {
    *cond = NULL;
    Ord o;
    Expr* saved_req = g_ord_req;
    g_ord_req = NULL;
    bool have = ord_at(f, x, c, as, &o);
    Expr* req = g_ord_req;
    g_ord_req = saved_req;
    if (have) {
        Expr* thr = mk_int(-1);
        int v = exponent_verdict(o.p, o.k, o.exact, +1, thr, -1, as, cond);
        expr_free(thr);
        expr_free(o.p);
        if (req) {
            /* the order holds only in the regime `req`: a sufficient condition */
            if (v == ICONV_PROVED) { v = ICONV_CONDITIONAL; *cond = req; req = NULL; }
            else if (v == ICONV_CONDITIONAL) { *cond = mk_fn2("And", req, *cond); req = NULL; }
            else { if (*cond) { expr_free(*cond); *cond = NULL; } v = ICONV_UNKNOWN; }
        }
        if (req) expr_free(req);
        if (v != ICONV_UNKNOWN) return v;
    } else if (req) expr_free(req);
    /* No order, or only a bound that decides nothing: the limit fallback. */
    if (side != SIDE_BOTH) return point_limit_verdict(f, x, c, side, as);
    int lo = point_limit_verdict(f, x, c, SIDE_BELOW, as);
    if (lo == ICONV_DIVERGES) return lo;
    int hi = point_limit_verdict(f, x, c, SIDE_ABOVE, as);
    if (hi == ICONV_DIVERGES) return hi;
    return (lo == ICONV_PROVED && hi == ICONV_PROVED) ? ICONV_PROVED : ICONV_UNKNOWN;
}

/* ======================================================================
 * 2. Behaviour at +Infinity
 * ====================================================================== */

typedef struct {
    Expr* P;      /* amplitude exponent: f ~ x^P Log^K W (owned)  */
    long  K;
    bool  exact;  /* P is the exponent, not an upper bound        */
    Expr* W;      /* exponential / oscillatory part (owned; 1 = none) */
} Asy;

static void asy_free(Asy* a) { if (a->P) expr_free(a->P); if (a->W) expr_free(a->W); }
static bool w_trivial(const Expr* W) { return is_int(W, 1); }

/* A generalized polynomial in x: Sum c_j x^(q_j) with numeric real q_j, plus a
 * c Log[x] term (an amplitude x^c).  Fills the positive-degree monomials in
 * descending degree; *logc (owned) is the Log[x] coefficient. */
#define GP_MAX 16
typedef struct { Expr* c[GP_MAX]; double q[GP_MAX]; Expr* qe[GP_MAX]; size_t n; Expr* logc; } GenPoly;

static void gp_free(GenPoly* g) {
    for (size_t i = 0; i < g->n; i++) { expr_free(g->c[i]); expr_free(g->qe[i]); }
    if (g->logc) expr_free(g->logc);
    g->n = 0; g->logc = NULL;
}

static bool num_real(const Expr* e, double* out) {
    if (e->type == EXPR_INTEGER) { *out = (double)e->data.integer; return true; }
    if (e->type == EXPR_REAL) { *out = e->data.real; return true; }
    if (head_is(e, "Rational") && argc_of(e) == 2 && arg_of(e, 0)->type == EXPR_INTEGER &&
        arg_of(e, 1)->type == EXPR_INTEGER) {
        *out = (double)arg_of(e, 0)->data.integer / (double)arg_of(e, 1)->data.integer;
        return true;
    }
    return false;
}

/* Split one term c * x^q (* Log[x]) of an expanded exponent. */
static bool gp_term(const Expr* t, const Expr* x, Expr** c, Expr** qe, bool* is_log) {
    *is_log = false;
    Expr* coef = mk_int(1); Expr* q = mk_int(0);
    size_t n = head_is(t, "Times") ? argc_of(t) : 1;
    for (size_t i = 0; i < n; i++) {
        const Expr* g = head_is(t, "Times") ? arg_of(t, i) : t;
        if (!has_x(g, x)) { coef = Tms(coef, cp(g)); continue; }
        if (is_x(g, x)) { q = Pls(q, mk_int(1)); continue; }
        if (head_is(g, "Power") && argc_of(g) == 2 && is_x(arg_of(g, 0), x) &&
            !has_x(arg_of(g, 1), x)) { q = Pls(q, cp(arg_of(g, 1))); continue; }
        if (head_is(g, "Log") && argc_of(g) == 1 && is_x(arg_of(g, 0), x) && !*is_log) {
            *is_log = true; continue;
        }
        expr_free(coef); expr_free(q); return false;
    }
    *c = coef; *qe = simp(q);
    return true;
}

static bool genpoly(const Expr* H, const Expr* x, GenPoly* g) {
    g->n = 0; g->logc = NULL;
    Expr* Hx = ev1("Expand", cp(H));
    size_t n = head_is(Hx, "Plus") ? argc_of(Hx) : 1;
    for (size_t i = 0; i < n; i++) {
        const Expr* t = head_is(Hx, "Plus") ? arg_of(Hx, i) : Hx;
        if (!has_x(t, x)) continue;                             /* constant phase */
        Expr* c; Expr* qe; bool lg;
        if (!gp_term(t, x, &c, &qe, &lg)) { expr_free(Hx); gp_free(g); return false; }
        double q;
        if (lg) {
            if (!is_int(qe, 0)) { expr_free(c); expr_free(qe); expr_free(Hx); gp_free(g); return false; }
            g->logc = g->logc ? Pls(g->logc, c) : c;
            expr_free(qe); continue;
        }
        if (!num_real(qe, &q)) { expr_free(c); expr_free(qe); expr_free(Hx); gp_free(g); return false; }
        if (q <= 0) { expr_free(c); expr_free(qe); continue; }  /* bounded: tends to a constant */
        size_t j = 0;
        while (j < g->n && g->q[j] > q + 1e-12) j++;
        if (j < g->n && g->q[j] > q - 1e-12) {                  /* same degree: add */
            g->c[j] = Pls(g->c[j], c); expr_free(qe); continue;
        }
        if (g->n >= GP_MAX) { expr_free(c); expr_free(qe); expr_free(Hx); gp_free(g); return false; }
        for (size_t k = g->n; k > j; k--) { g->c[k] = g->c[k-1]; g->q[k] = g->q[k-1]; g->qe[k] = g->qe[k-1]; }
        g->c[j] = c; g->q[j] = q; g->qe[j] = qe; g->n++;
    }
    expr_free(Hx);
    return true;
}

/* The top degree of a generalized polynomial argument (0 if bounded). */
static bool gp_top_degree(const Expr* G, const Expr* x, Expr** qtop) {
    GenPoly g;
    if (!genpoly(G, x, &g)) return false;
    if (g.logc || g.n == 0) { gp_free(&g); return false; }
    *qtop = cp(g.qe[0]);
    gp_free(&g);
    return true;
}

static bool asy_inf(const Expr* e, const Expr* x, Expr* as, Asy* o);

static void asy_set(Asy* o, Expr* P, long K, bool exact, Expr* W) {
    o->P = P; o->K = K; o->exact = exact; o->W = W;
}

/* Limit fallback: a factor tending to a finite nonzero constant. */
static bool asy_limit(const Expr* e, const Expr* x, Expr* as, Asy* o) {
    Expr* lim = eval_take(mk_fn1("Quiet", mk_fn2("Limit", cp(e),
                    mk_fn2("Rule", cp(x), mk_sym("Infinity")))));
    bool ok = lim && !nonfinite(lim) && !has_x(lim, x) && !head_is(lim, "Limit");
    if (ok) ok = tri(mk_fn2("Unequal", cp(lim), mk_int(0)), as, NULL) == 1;
    if (lim) expr_free(lim);
    if (!ok) return false;
    asy_set(o, mk_int(0), 0, true, mk_int(1));
    return true;
}

static bool asy_inf(const Expr* e, const Expr* x, Expr* as, Asy* o) {
    if (!has_x(e, x)) { asy_set(o, mk_int(0), 0, true, mk_int(1)); return true; }
    if (is_x(e, x))   { asy_set(o, mk_int(1), 0, true, mk_int(1)); return true; }
    if (head_is(e, "Times")) {
        Expr* P = mk_int(0); long K = 0; bool exact = true; Expr* W = mk_int(1);
        for (size_t i = 0; i < argc_of(e); i++) {
            Asy ai;
            if (!asy_inf(arg_of(e, i), x, as, &ai)) { expr_free(P); expr_free(W); return false; }
            P = Pls(P, ai.P); K += ai.K; exact = exact && ai.exact;
            W = w_trivial(ai.W) ? (expr_free(ai.W), W) : (w_trivial(W) ? (expr_free(W), ai.W) : Tms(W, ai.W));
        }
        asy_set(o, simp(P), K, exact, W);
        return true;
    }
    if (head_is(e, "Power") && argc_of(e) == 2) {
        const Expr* b = arg_of(e, 0);
        const Expr* ex = arg_of(e, 1);
        if (has_x(ex, x)) {
            /* b^g with b free of x: an exponential factor E^(g Log b). */
            if (has_x(b, x)) return false;
            GenPoly g;
            Expr* G = sym_is(b, "E") ? cp(ex) : Tms(cp(ex), mk_fn1("Log", cp(b)));
            if (!genpoly(G, x, &g)) { expr_free(G); return false; }
            Expr* P = g.logc ? cp(g.logc) : mk_int(0);
            gp_free(&g);
            asy_set(o, P, 0, true, mk_fn2("Power", mk_sym("E"), G));
            return true;
        }
        Asy ab;
        if (!asy_inf(b, x, as, &ab)) return false;
        if (w_trivial(ab.W)) {
            if (!ab.exact && tri(mk_fn2("Greater", cp(ex), mk_int(0)), as, NULL) != 1) {
                asy_free(&ab); return false;
            }
            long K = 0;
            if (ab.K != 0) {
                if (ex->type != EXPR_INTEGER) { asy_free(&ab); return false; }
                K = ab.K * (long)ex->data.integer;
            }
            Expr* P = simp(Tms(cp(ex), ab.P)); ab.P = NULL;
            asy_set(o, P, K, ab.exact, ab.W);
            return true;
        }
        /* An oscillatory base under a positive integer power (Sin[x]^3). */
        if (ex->type == EXPR_INTEGER && ex->data.integer >= 1) {
            Expr* P = simp(Tms(cp(ex), ab.P)); ab.P = NULL;
            Expr* W = mk_fn2("Power", ab.W, cp(ex)); ab.W = NULL;
            asy_set(o, P, ab.K * (long)ex->data.integer, ab.exact, W);
            return true;
        }
        asy_free(&ab);
        return false;
    }
    if (head_is(e, "Exp") && argc_of(e) == 1) {
        Expr* pe = mk_fn2("Power", mk_sym("E"), cp(arg_of(e, 0)));
        bool ok = asy_inf(pe, x, as, o);
        expr_free(pe);
        return ok;
    }
    if ((head_is(e, "Sin") || head_is(e, "Cos") || head_is(e, "Sinh") || head_is(e, "Cosh")) &&
        argc_of(e) == 1) {
        Expr* q;
        if (!gp_top_degree(arg_of(e, 0), x, &q)) return asy_limit(e, x, as, o);
        expr_free(q);
        asy_set(o, mk_int(0), 0, true, cp(e));
        return true;
    }
    if ((head_is(e, "BesselJ") || head_is(e, "BesselY") || head_is(e, "BesselK") ||
         head_is(e, "BesselI")) && argc_of(e) == 2 && !has_x(arg_of(e, 0), x)) {
        const Expr* nu = arg_of(e, 0);
        const Expr* z  = arg_of(e, 1);
        Expr* q;
        if (!gp_top_degree(z, x, &q)) return false;
        Expr* P = simp(Tms(mk_fn2("Rational", mk_int(-1), mk_int(2)), q));   /* z^(-1/2) */
        Expr* W;
        bool exact = true;
        if (head_is(e, "BesselJ") || head_is(e, "BesselY")) {
            /* Hankel: J ~ Cos[z - nu Pi/2 - Pi/4], Y ~ Sin[...], times (2/(Pi z))^(1/2). */
            Expr* ph = Pls(cp(z), Neg(Pls(Tms(cp(nu), Tms(mk_fn2("Rational", mk_int(1), mk_int(2)), mk_sym("Pi"))),
                                          Tms(mk_fn2("Rational", mk_int(1), mk_int(4)), mk_sym("Pi")))));
            W = mk_fn1(head_is(e, "BesselJ") ? "Cos" : "Sin", ph);
        } else if (head_is(e, "BesselK")) {
            W = mk_fn2("Power", mk_sym("E"), Neg(cp(z)));
        } else {
            /* I ~ E^z, plus the E^(-z) branch that dominates for Re z < 0: a
             * bound, not the exact asymptotics. */
            W = Pls(mk_fn2("Power", mk_sym("E"), cp(z)), mk_fn2("Power", mk_sym("E"), Neg(cp(z))));
            exact = false;
        }
        asy_set(o, P, 0, exact, W);
        return true;
    }
    if (head_is(e, "Log") && argc_of(e) == 1) {
        Asy ag;
        if (!asy_inf(arg_of(e, 0), x, as, &ag)) return false;
        double v;
        bool ok = w_trivial(ag.W) && ag.K == 0 && ag.exact && num_real(ag.P, &v);
        asy_free(&ag);
        if (ok && v != 0.0) { asy_set(o, mk_int(0), 1, true, mk_int(1)); return true; }
        return asy_limit(e, x, as, o);
    }
    if (head_is(e, "Plus")) {
        /* Algebraic sum: the largest term exponent (exact when unique). */
        double best = 0; Expr* bp = NULL; long bk = 0; bool bex = false; int ties = 0;
        bool all_alg = true;
        for (size_t i = 0; i < argc_of(e) && all_alg; i++) {
            Asy ai; double v;
            if (!asy_inf(arg_of(e, i), x, as, &ai)) { all_alg = false; break; }
            if (!w_trivial(ai.W) || !num_real(ai.P, &v)) {
                /* a term with an exponential part: allowed only at amplitude 0 */
                bool zero_amp = is_int(ai.P, 0) && ai.K == 0;
                asy_free(&ai);
                if (!zero_amp) { all_alg = false; break; }
                all_alg = false;                    /* handled below as a W sum */
                break;
            }
            if (!bp || v > best + 1e-12) {
                if (bp) expr_free(bp);
                bp = ai.P; ai.P = NULL; best = v; bk = ai.K; bex = ai.exact; ties = 1;
            } else if (v > best - 1e-12) {
                ties++; if (ai.K > bk) bk = ai.K;
            }
            asy_free(&ai);
        }
        if (all_alg && bp) { asy_set(o, bp, bk, bex && ties == 1, mk_int(1)); return true; }
        if (bp) expr_free(bp);
        /* A sum of bounded oscillatory/exponential terms and constants (1 + Cos[x]):
         * the whole sum is the exponential part, amplitude 0. */
        for (size_t i = 0; i < argc_of(e); i++) {
            Asy ai;
            if (!asy_inf(arg_of(e, i), x, as, &ai)) return asy_limit(e, x, as, o);
            bool ok = is_int(ai.P, 0) && ai.K == 0;
            asy_free(&ai);
            if (!ok) return asy_limit(e, x, as, o);
        }
        asy_set(o, mk_int(0), 0, true, cp(e));
        return true;
    }
    return asy_limit(e, x, as, o);
}

/* ======================================================================
 * 3. Verdict at +Infinity
 * ====================================================================== */

/* Split a TrigToExp'd term into (coefficient, x-phase H, x-power q). */
static bool term_split(const Expr* t, const Expr* x, Expr** coef, Expr** H, Expr** q) {
    Expr* c = mk_int(1); Expr* h = mk_int(0); Expr* p = mk_int(0);
    size_t n = head_is(t, "Times") ? argc_of(t) : 1;
    for (size_t i = 0; i < n; i++) {
        const Expr* g = head_is(t, "Times") ? arg_of(t, i) : t;
        if (!has_x(g, x)) { c = Tms(c, cp(g)); continue; }
        if (head_is(g, "Power") && argc_of(g) == 2 && sym_is(arg_of(g, 0), "E")) {
            h = Pls(h, cp(arg_of(g, 1))); continue;
        }
        if (is_x(g, x)) { p = Pls(p, mk_int(1)); continue; }
        if (head_is(g, "Power") && argc_of(g) == 2 && is_x(arg_of(g, 0), x) &&
            !has_x(arg_of(g, 1), x)) { p = Pls(p, cp(arg_of(g, 1))); continue; }
        expr_free(c); expr_free(h); expr_free(p); return false;
    }
    /* Move the x-free part of the exponent into the coefficient. */
    Expr* hx = ev1("Expand", h);
    Expr* hvar = mk_int(0);
    size_t m = head_is(hx, "Plus") ? argc_of(hx) : 1;
    for (size_t i = 0; i < m; i++) {
        const Expr* u = head_is(hx, "Plus") ? arg_of(hx, i) : hx;
        if (has_x(u, x)) hvar = Pls(hvar, cp(u));
        else c = Tms(c, mk_fn2("Power", mk_sym("E"), cp(u)));
    }
    expr_free(hx);
    *coef = ev1("Expand", c); *H = ev1("Expand", hvar); *q = simp(p);
    return true;
}

/* Verdict for one phase class C E^(H) x^Q with amplitude x^P Log^K. */
static int phase_verdict(const Expr* H, Expr* P, long K, bool exact, bool coef_nonzero,
                         const Expr* x, Expr* as, Expr** cond) {
    *cond = NULL;
    GenPoly g;
    if (!genpoly(H, x, &g)) return ICONV_UNKNOWN;
    Expr* Ptot = g.logc ? simp(Pls(cp(P), cp(g.logc))) : cp(P);
    Expr* d = NULL;                      /* phase degree (owned), NULL = none */
    bool d_exact = true;
    for (size_t j = 0; j < g.n; j++) {
        Expr* R = simp_as(mk_fn1("Re", cp(g.c[j])), as);
        int neg = tri(mk_fn2("Less", cp(R), mk_int(0)), as, NULL);
        if (neg == 1) { expr_free(R); expr_free(Ptot); if (d) expr_free(d); gp_free(&g); return ICONV_PROVED; }
        int pos = tri(mk_fn2("Greater", cp(R), mk_int(0)), as, NULL);
        if (pos == 1) {
            expr_free(R); expr_free(Ptot); if (d) expr_free(d); gp_free(&g);
            return (exact && coef_nonzero) ? ICONV_DIVERGES : ICONV_UNKNOWN;
        }
        int zero = tri(mk_fn2("Equal", cp(R), mk_int(0)), as, NULL);
        if (zero != 1) {
            /* Undecided growth.  Decay (Re c < 0) is sufficient, but so may be
             * pure oscillation (Re c == 0), decided by the same verdict under
             * that assumption: the class converges iff Re c < 0 || (Re c == 0
             * && its oscillation condition).  Taking the decay condition alone
             * made E^(I a x) need Im a > 0 and E^(-I a x) need Im a < 0, so
             * Cos[a x]/(1 + x^2) carried Im[a] < 0 && Im[a] > 0 -- a condition
             * that is never true -- where it converges for every real a. */
            Expr* resid = NULL;
            int t = tri(mk_fn2("Less", cp(R), mk_int(0)), as, &resid);
            expr_free(Ptot); if (d) expr_free(d); gp_free(&g);
            if (t != 0 || !resid) { if (resid) expr_free(resid); expr_free(R); return ICONV_UNKNOWN; }
            Expr* req0 = mk_fn2("Equal", cp(R), mk_int(0));
            Expr* as0 = as ? mk_fn2("And", cp(as), cp(req0)) : cp(req0);
            Expr* c0 = NULL;
            int v0 = phase_verdict(H, P, K, exact, coef_nonzero, x, as0, &c0);
            expr_free(as0);
            expr_free(R);
            if (v0 == ICONV_PROVED)
                *cond = mk_fn2("Or", resid, req0);
            else if (v0 == ICONV_CONDITIONAL && c0)
                *cond = mk_fn2("Or", resid, mk_fn2("And", req0, c0)), c0 = NULL;
            else { *cond = resid; expr_free(req0); }
            if (c0) expr_free(c0);
            return ICONV_CONDITIONAL;
        }
        expr_free(R);
        if (!d) {
            int nz = tri(mk_fn2("Unequal", cp(g.c[j]), mk_int(0)), as, NULL);
            if (nz == 1) d = cp(g.qe[j]);
            else d_exact = false;              /* a possibly-absent phase term */
        }
    }
    gp_free(&g);
    /* Pure oscillation of phase degree d converges iff Re P < d - 1 (Log
     * boundary: K < 0); no oscillation (the mean term) iff Re P < -1 (K < -1). */
    Expr* thr = d ? simp(Pls(d, mk_int(-1))) : mk_int(-1);
    long kthr = d ? 0 : -1;
    int v = exponent_verdict(Ptot, K, exact && d_exact && coef_nonzero, -1, thr, kthr, as, cond);
    expr_free(thr);
    expr_free(Ptot);
    return v;
}

#define INF_MAX_CLASSES 64

static int inf_verdict(const Expr* f, const Expr* x, Expr* as, Expr** cond) {
    *cond = NULL;
    Asy A;
    if (!asy_inf(f, x, as, &A)) return ICONV_UNKNOWN;
    Expr* Wx = ev1("Expand", ev1("TrigToExp", cp(A.W)));
    size_t n = head_is(Wx, "Plus") ? argc_of(Wx) : 1;
    Expr* Hs[INF_MAX_CLASSES]; Expr* Qs[INF_MAX_CLASSES]; Expr* Cs[INF_MAX_CLASSES];
    size_t nc = 0;
    bool ok = true;
    for (size_t i = 0; i < n && ok; i++) {
        const Expr* t = head_is(Wx, "Plus") ? arg_of(Wx, i) : Wx;
        Expr *c, *h, *q;
        if (!term_split(t, x, &c, &h, &q)) { ok = false; break; }
        size_t j = 0;
        while (j < nc && !(expr_eq(Hs[j], h) && expr_eq(Qs[j], q))) j++;
        if (j < nc) { Cs[j] = Pls(Cs[j], c); expr_free(h); expr_free(q); continue; }
        if (nc >= INF_MAX_CLASSES) { expr_free(c); expr_free(h); expr_free(q); ok = false; break; }
        Hs[nc] = h; Qs[nc] = q; Cs[nc] = c; nc++;
    }
    expr_free(Wx);
    Acc acc = { ICONV_PROVED, NULL };
    if (!ok) acc.state = ICONV_UNKNOWN;
    for (size_t j = 0; j < nc; j++) {
        if (ok) {
            /* A class whose coefficients cancel is absent (J0 J1: no mean term). */
            Expr* S = ev1("Simplify", ev1("ExpToTrig", cp(Cs[j])));
            int z = tri(mk_fn2("Equal", cp(S), mk_int(0)), as, NULL);
            expr_free(S);
            if (z != 1) {
                Expr* c = NULL;
                Expr* Pq = simp(Pls(cp(A.P), cp(Qs[j])));
                int v = phase_verdict(Hs[j], Pq, A.K, A.exact, z == -1, x, as, &c);
                expr_free(Pq);
                acc_add(&acc, v, c);
            }
        }
        expr_free(Hs[j]); expr_free(Qs[j]); expr_free(Cs[j]);
    }
    asy_free(&A);
    if (acc.state == ICONV_CONDITIONAL) { *cond = acc.cond; acc.cond = NULL; }
    if (acc.cond) expr_free(acc.cond);
    return acc.state;
}

/* inf_verdict, with the limit fallback when the asymptotic split cannot read
 * the integrand at Infinity. */
static int inf_verdict_full(const Expr* f, const Expr* x, Expr* as, Expr** cond) {
    int v = inf_verdict(f, x, as, cond);
    if (v == ICONV_UNKNOWN) v = inf_limit_verdict(f, x, as);
    return v;
}

/* ======================================================================
 * 4. Interior singular points
 * ====================================================================== */

#define SP_MAX 64
typedef struct { Expr* pt[SP_MAX]; size_t n; } PtSet;

static void pts_free(PtSet* s) { for (size_t i = 0; i < s->n; i++) expr_free(s->pt[i]); s->n = 0; }
static bool pts_add(PtSet* s, Expr* p) {
    for (size_t i = 0; i < s->n; i++) if (expr_eq(s->pt[i], p)) { expr_free(p); return true; }
    if (s->n >= SP_MAX) { expr_free(p); return false; }
    s->pt[s->n++] = p;
    return true;
}

/* Is the real root r strictly inside (lo, hi)?  +1 inside, -1 outside (or not
 * real), 0 undecided. */
static int root_inside(Expr* r, const Expr* lo, const Expr* hi, Expr* as) {
    if (tri(mk_fn2("Unequal", mk_fn1("Im", cp(r)), mk_int(0)), as, NULL) == 1) return -1;
    if (!is_neg_inf(lo) && tri(mk_fn2("LessEqual", cp(r), cp(lo)), as, NULL) == 1) return -1;
    if (!is_pos_inf(hi) && tri(mk_fn2("GreaterEqual", cp(r), cp(hi)), as, NULL) == 1) return -1;
    Expr* in = mk_fn2("Equal", mk_fn1("Im", cp(r)), mk_int(0));
    if (!is_neg_inf(lo)) in = mk_fn2("And", in, mk_fn2("Greater", cp(r), cp(lo)));
    if (!is_pos_inf(hi)) in = mk_fn2("And", in, mk_fn2("Less", cp(r), cp(hi)));
    return tri(in, as, NULL) == 1 ? 1 : 0;
}

static bool num_value(const Expr* e, double* out) {
    if (!numeric_q(e)) return false;
    Expr* n = ev1("N", cp(e));
    bool ok = false;
    if (n && n->type == EXPR_REAL) { *out = n->data.real; ok = true; }
    else if (n && n->type == EXPR_INTEGER) { *out = (double)n->data.integer; ok = true; }
    if (n) expr_free(n);
    return ok;
}

/* Zeros of B in (lo, hi), added to s.  False when they cannot be determined. */
static bool zeros_in(const Expr* B, const Expr* x, const Expr* lo, const Expr* hi,
                     Expr* as, PtSet* s, int depth) {
    if (depth > 8) return false;
    if (!has_x(B, x)) return true;
    if (head_is(B, "Times")) {
        for (size_t i = 0; i < argc_of(B); i++)
            if (!zeros_in(arg_of(B, i), x, lo, hi, as, s, depth + 1)) return false;
        return true;
    }
    if (head_is(B, "Power") && argc_of(B) == 2) {
        if (!has_x(arg_of(B, 0), x)) return true;            /* b^g, b != 0: no zero */
        if (has_x(arg_of(B, 1), x)) return false;
        return zeros_in(arg_of(B, 0), x, lo, hi, as, s, depth + 1);
    }
    if ((head_is(B, "Sin") || head_is(B, "Cos")) && argc_of(B) == 1) {
        /* Zeros of a trig function of a linear argument c x + d on a finite
         * numeric interval: an arithmetic progression. */
        const Expr* g = arg_of(B, 0);
        Expr* c = simp(mk_fn2("D", cp(g), cp(x)));
        Expr* d = simp(Pls(cp(g), Neg(Tms(cp(c), cp(x)))));
        double cv, dv, lv, hv;
        bool ok = !has_x(c, x) && !has_x(d, x) && num_value(c, &cv) && num_value(d, &dv) &&
                  cv != 0.0 && num_value(lo, &lv) && num_value(hi, &hv);
        if (!ok) { expr_free(c); expr_free(d); return false; }
        double off = head_is(B, "Cos") ? 0.5 : 0.0;
        /* x_k = ((k + off) Pi - d)/c; k range from the interval. */
        double k1 = (cv * lv + dv) / 3.141592653589793 - off;
        double k2 = (cv * hv + dv) / 3.141592653589793 - off;
        if (k1 > k2) { double t = k1; k1 = k2; k2 = t; }
        if (k2 - k1 > SP_MAX) { expr_free(c); expr_free(d); return false; }
        bool good = true;
        for (long k = (long)k1 - 1; k <= (long)k2 + 1 && good; k++) {
            Expr* r = simp(Tms(Pls(Tms(Pls(mk_int(k), off != 0.0 ? mk_fn2("Rational", mk_int(1), mk_int(2)) : mk_int(0)),
                                       mk_sym("Pi")), Neg(cp(d))),
                               mk_fn2("Power", cp(c), mk_int(-1))));
            double rv;
            if (num_value(r, &rv) && rv > lv + 1e-12 && rv < hv - 1e-12) good = pts_add(s, r);
            else expr_free(r);
        }
        expr_free(c); expr_free(d);
        return good;
    }
    if (head_is(B, "Sinh") && argc_of(B) == 1) return zeros_in(arg_of(B, 0), x, lo, hi, as, s, depth + 1);
    if (head_is(B, "Abs") && argc_of(B) == 1) return zeros_in(arg_of(B, 0), x, lo, hi, as, s, depth + 1);
    if (head_is(B, "Log") && argc_of(B) == 1) {            /* Log g = 0 iff g = 1 */
        Expr* g1 = Pls(cp(arg_of(B, 0)), mk_int(-1));
        bool ok = zeros_in(g1, x, lo, hi, as, s, depth + 1);
        expr_free(g1);
        return ok;
    }
    if (head_is(B, "Cosh") && argc_of(B) == 1) return true;  /* no real zero (real argument) */
    if (head_is(B, "Power") || (head_is(B, "Exp"))) return true;
    /* Polynomial (or rational: its numerator) in x. */
    Expr* num = ev1("Numerator", ev1("Together", cp(B)));
    Expr* pq = eval_take(mk_fn2("PolynomialQ", cp(num), cp(x)));
    bool poly = sym_is(pq, "True");
    expr_free(pq);
    if (!poly) { expr_free(num); return false; }
    Expr* sol = eval_take(mk_fn1("Quiet", mk_fn2("Solve", mk_fn2("Equal", num, mk_int(0)), cp(x))));
    bool ok = head_is(sol, "List");
    for (size_t i = 0; ok && i < argc_of(sol); i++) {
        Expr* rl = arg_of(sol, i);
        if (!head_is(rl, "List") || argc_of(rl) != 1 || !head_is(arg_of(rl, 0), "Rule")) { ok = false; break; }
        Expr* r = arg_of(arg_of(rl, 0), 1);
        int in = root_inside(r, lo, hi, as);
        if (in == 0) { ok = false; break; }
        if (in == 1) ok = pts_add(s, cp(r));
    }
    expr_free(sol);
    return ok;
}

/* Heads that are continuous wherever their arguments are finite (on the real
 * line), apart from the bases collected explicitly. */
static bool continuous_head(const Expr* e) {
    static const char* H[] = { "Plus", "Times", "Sin", "Cos", "Sinh", "Cosh", "Tanh",
        "Sech", "Exp", "ArcTan", "Erf", "Erfc", "AiryAi", "AiryBi", "Abs", "Sign",
        "BesselJ", "BesselI", "BesselY", "BesselK", "Log", "Power", "Tan", "Sec",
        "Cot", "Csc", "Coth", "Csch", NULL };
    if (!e || e->type != EXPR_FUNCTION || e->data.function.head->type != EXPR_SYMBOL) return false;
    for (int i = 0; H[i]; i++) if (head_is(e, H[i])) return true;
    return false;
}

static bool sing_points(const Expr* f, const Expr* x, const Expr* lo, const Expr* hi,
                        Expr* as, PtSet* s, int depth) {
    if (depth > 64) return false;
    if (!has_x(f, x)) return true;
    if (f->type != EXPR_FUNCTION) return true;
    if (!continuous_head(f)) return false;
    if (head_is(f, "Power") && argc_of(f) == 2) {
        const Expr* b = arg_of(f, 0);
        const Expr* ex = arg_of(f, 1);
        bool nonneg_int = ex->type == EXPR_INTEGER && ex->data.integer >= 0;
        if (has_x(b, x) && !nonneg_int && !zeros_in(b, x, lo, hi, as, s, 0)) return false;
    } else if (head_is(f, "Log") && argc_of(f) == 1) {
        if (!zeros_in(arg_of(f, 0), x, lo, hi, as, s, 0)) return false;
    } else if ((head_is(f, "Tan") || head_is(f, "Sec")) && argc_of(f) == 1) {
        Expr* c = mk_fn1("Cos", cp(arg_of(f, 0)));
        bool ok = zeros_in(c, x, lo, hi, as, s, 0);
        expr_free(c);
        if (!ok) return false;
    } else if ((head_is(f, "Cot") || head_is(f, "Csc")) && argc_of(f) == 1) {
        Expr* c = mk_fn1("Sin", cp(arg_of(f, 0)));
        bool ok = zeros_in(c, x, lo, hi, as, s, 0);
        expr_free(c);
        if (!ok) return false;
    } else if ((head_is(f, "Coth") || head_is(f, "Csch")) && argc_of(f) == 1) {
        if (!zeros_in(arg_of(f, 0), x, lo, hi, as, s, 0)) return false;
    } else if ((head_is(f, "BesselY") || head_is(f, "BesselK")) && argc_of(f) == 2) {
        if (!zeros_in(arg_of(f, 1), x, lo, hi, as, s, 0)) return false;
    } else if ((head_is(f, "BesselJ") || head_is(f, "BesselI")) && argc_of(f) == 2) {
        const Expr* nu = arg_of(f, 0);
        if (nu->type != EXPR_INTEGER && !zeros_in(arg_of(f, 1), x, lo, hi, as, s, 0)) return false;
    }
    for (size_t i = 0; i < argc_of(f); i++)
        if (!sing_points(arg_of(f, i), x, lo, hi, as, s, depth + 1)) return false;
    return true;
}

/* The second detector, for an integrand sing_points cannot walk (a
 * denominator that is no polynomial, 1/(2 - Cos[x]); a head outside its
 * list): the real poles of the integrand and of every inner argument
 * (integrate_nl_interior_poles, the Newton-Leibniz breakpoint detector, which
 * solves Denominator[Together[.]] and sees the poles of Tan/Cot/Sec/Csc and
 * of a head's argument -- the 0 of E^(1/x)).  It is complete only when every
 * head is one whose real singularities are such poles: the field operations,
 * the trig ratios, functions continuous wherever their argument is finite, and
 * Log / fractional powers, whose zero-of-argument singularity is integrable
 * unless a pole meets it -- and a pole is a candidate point, checked locally.
 * The points found join s; false when the set cannot be decided. */
static bool pole_complete_heads(const Expr* e, const Expr* x) {
    static const char* const ok[] = {
        "Plus", "Times", "Power", "Sin", "Cos", "Tan", "Cot", "Sec", "Csc",
        "Sinh", "Cosh", "Tanh", "Sech", "ArcTan", "ArcSinh", "Log", "Abs",
        "Sign", "Erf", "Erfc", "Sqrt", "Exp", NULL };
    if (!e || e->type != EXPR_FUNCTION || !has_x(e, x)) return true;
    const Expr* h = e->data.function.head;
    if (h->type != EXPR_SYMBOL) return false;
    bool known = false;
    for (int i = 0; ok[i] && !known; i++) known = strcmp(h->data.symbol.name, ok[i]) == 0;
    if (!known) return false;
    for (size_t i = 0; i < argc_of(e); i++)
        if (!pole_complete_heads(arg_of(e, i), x)) return false;
    return true;
}

static bool pole_points(const Expr* f, const Expr* x, const Expr* lo, const Expr* hi,
                        Expr* as, PtSet* s) {
    if (!pole_complete_heads(f, x)) return false;
    Expr* pl = NULL;
    if (!integrate_nl_interior_poles((Expr*)f, (Expr*)x, (Expr*)lo, (Expr*)hi, as, &pl))
        return false;
    bool ok = true;
    for (size_t i = 0; ok && i < argc_of(pl); i++) ok = pts_add(s, cp(arg_of(pl, i)));
    expr_free(pl);
    return ok;
}

/* ======================================================================
 * 5. The certificate
 * ====================================================================== */

static bool has_head_named(const Expr* e, const char* h) {
    if (!e || e->type != EXPR_FUNCTION) return false;
    if (head_is(e, h)) return true;
    for (size_t i = 0; i < argc_of(e); i++) if (has_head_named(arg_of(e, i), h)) return true;
    return false;
}

/* Collect the distinct Re[u] / Im[u] subterms (u not a number) of e. */
static void reim_collect(const Expr* e, Expr*** v, size_t* n, size_t* cap) {
    if (!e || e->type != EXPR_FUNCTION) return;
    if ((head_is(e, "Re") || head_is(e, "Im")) && argc_of(e) == 1 &&
        arg_of(e, 0)->type != EXPR_INTEGER) {
        for (size_t i = 0; i < *n; i++) if (expr_eq((*v)[i], (Expr*)e)) return;
        if (*n == *cap) {
            *cap = *cap ? 2 * *cap : 4;
            *v = realloc(*v, *cap * sizeof(Expr*));
        }
        (*v)[(*n)++] = (Expr*)e;
        return;
    }
    for (size_t i = 0; i < argc_of(e); i++) reim_collect(arg_of(e, i), v, n, cap);
}

/* A condition in Re[u] / Im[u] decided with each such part read as an
 * independent REAL variable.  Simplify does not know Im[a] is real or that
 * Im[a] < 0 && Im[a] > 0 is False, so the conjunction of two phase classes'
 * conditions, (Im[a] < 0 || Im[a] == 0) && (Im[a] > 0 || Im[a] == 0), stayed
 * as written instead of Im[a] == 0; with the parts as real variables t it is
 * t == 0.  The rewrite is an equivalence for every real value of each part,
 * so substituting the parts back is too.  Consumes c. */
static Expr* cond_simplify_reim(Expr* c) {
    if (!c || c->type != EXPR_FUNCTION) return c;
    Expr** v = NULL; size_t n = 0, cap = 0;
    reim_collect(c, &v, &n, &cap);
    if (n == 0) { free(v); return c; }
    Expr** fw = malloc(n * sizeof(Expr*));
    Expr** bw = malloc(n * sizeof(Expr*));
    Expr** el = malloc(n * sizeof(Expr*));
    for (size_t i = 0; i < n; i++) {
        char nb[48];
        snprintf(nb, sizeof nb, "Integrate`Private`reim$%u", (unsigned)i);
        fw[i] = mk_fn2("Rule", cp(v[i]), mk_sym(nb));
        bw[i] = mk_fn2("Rule", mk_sym(nb), cp(v[i]));
        el[i] = mk_fn2("Element", mk_sym(nb), mk_sym("Reals"));
    }
    free(v);
    Expr* ct = eval_take(mk_fn2("ReplaceAll", cp(c), mk_fn("List", fw, n)));
    /* Reduce over the reals decides a Boolean combination of relations in
     * the parts; Simplify is the fallback when Reduce does not answer. */
    for (size_t i = 0; i < n; i++) { expr_free(el[i]); el[i] = cp(arg_of(bw[i], 0)); }
    Expr* st = eval_take(mk_fn1("Quiet", mk_fn("Reduce", (Expr*[]){ cp(ct),
                   mk_fn("List", el, n), mk_sym("Reals") }, 3)));
    if (!st || has_head_named(st, "Reduce")) {
        if (st) expr_free(st);
        st = eval_take(mk_fn1("Simplify", cp(ct)));
    }
    expr_free(ct);
    Expr* back = eval_take(mk_fn2("ReplaceAll", st, mk_fn("List", bw, n)));
    free(fw); free(bw); free(el);
    if (!back) return c;
    expr_free(c);
    return back;
}

static IConvVerdict certify_core(Expr* f, Expr* x, Expr* a, Expr* b, Expr* as,
                                 Expr* sing_as, Expr** cond) {
    Acc acc = { ICONV_PROVED, NULL };
    Expr* c = NULL;
    /* Finite endpoints. */
    if (!is_neg_inf(a) && !is_pos_inf(a)) {
        int v = point_verdict(f, x, a, SIDE_ABOVE, as, &c); acc_add(&acc, v, c);
    }
    if (acc.state != ICONV_DIVERGES && !is_pos_inf(b) && !is_neg_inf(b)) {
        int v = point_verdict(f, x, b, SIDE_BELOW, as, &c); acc_add(&acc, v, c);
    }
    /* Infinite ends. */
    if (acc.state != ICONV_DIVERGES && is_pos_inf(b)) {
        int v = inf_verdict_full(f, x, as, &c); acc_add(&acc, v, c);
    }
    if (acc.state != ICONV_DIVERGES && is_neg_inf(a)) {
        Expr* fr = eval_take(mk_fn2("ReplaceAll", cp(f), mk_fn2("Rule", cp(x), Neg(cp(x)))));
        int v = inf_verdict_full(fr, x, as, &c); acc_add(&acc, v, c);
        expr_free(fr);
    }
    /* Interior singularities. */
    if (acc.state != ICONV_DIVERGES) {
        PtSet s = { {0}, 0 };
        if (!sing_points(f, x, a, b, sing_as, &s, 0) &&
            !pole_points(f, x, a, b, sing_as, &s))
            acc_add(&acc, ICONV_UNKNOWN, NULL);
        for (size_t i = 0; i < s.n && acc.state != ICONV_DIVERGES; i++) {
            int v = point_verdict(f, x, s.pt[i], SIDE_BOTH, as, &c); acc_add(&acc, v, c);
        }
        pts_free(&s);
    }
    if (acc.state == ICONV_CONDITIONAL && acc.cond) {
        Expr* cs = cond_simplify_reim(simp_as(acc.cond, as));
        acc.cond = NULL;
        if (sym_is(cs, "True")) { expr_free(cs); return ICONV_PROVED; }
        if (sym_is(cs, "False")) { expr_free(cs); return ICONV_UNKNOWN; }  /* refuted sufficient cond */
        if (cond) *cond = cs; else expr_free(cs);
        return ICONV_CONDITIONAL;
    }
    if (acc.cond) expr_free(acc.cond);
    return (IConvVerdict)acc.state;
}

IConvVerdict integrate_conv_certify_side(Expr* f, Expr* x, Expr* a, Expr* b,
                                         Expr* assumptions, Expr* side, Expr** cond) {
    if (cond) *cond = NULL;
    if (!f || !x || !a || !b || x->type != EXPR_SYMBOL) return ICONV_UNKNOWN;
    Expr* as = (assumptions && !sym_is(assumptions, "True")) ? assumptions : NULL;
    Expr* sd = (side && !sym_is(side, "True")) ? side : NULL;
    /* The side conditions locate the singular points only (see the header). */
    Expr* sing_as = sd ? (as ? mk_fn2("And", cp(as), cp(sd)) : cp(sd)) : NULL;
    /* An internal probe: silent, and invisible to Check[]. */
    unsigned long fired = mth_msg_fired_count();
    mth_msg_suppress_push();
    arith_warnings_mute_push();
    IConvVerdict v = certify_core(f, x, a, b, as, sing_as ? sing_as : as, cond);
    arith_warnings_mute_pop();
    mth_msg_suppress_pop();
    mth_msg_fired_restore(fired);
    if (sing_as) expr_free(sing_as);
    return v;
}

IConvVerdict integrate_conv_certify(Expr* f, Expr* x, Expr* a, Expr* b,
                                    Expr* assumptions, Expr** cond) {
    return integrate_conv_certify_side(f, x, a, b, assumptions, NULL, cond);
}

IConvVerdict integrate_conv_point(Expr* f, Expr* x, Expr* c, int side,
                                  Expr* assumptions, Expr** cond) {
    if (cond) *cond = NULL;
    if (!f || !x || !c || x->type != EXPR_SYMBOL) return ICONV_UNKNOWN;
    Expr* as = (assumptions && !sym_is(assumptions, "True")) ? assumptions : NULL;
    Side sd = side > 0 ? SIDE_ABOVE : side < 0 ? SIDE_BELOW : SIDE_BOTH;
    /* An internal probe: silent, and invisible to Check[]. */
    unsigned long fired = mth_msg_fired_count();
    mth_msg_suppress_push();
    arith_warnings_mute_push();
    Expr* cc = NULL;
    int v = point_verdict(f, x, c, sd, as, &cc);
    arith_warnings_mute_pop();
    mth_msg_suppress_pop();
    mth_msg_fired_restore(fired);
    if (v == ICONV_CONDITIONAL && cond) *cond = cc; else if (cc) expr_free(cc);
    return (IConvVerdict)v;
}

IConvVerdict integrate_conv_require(Expr* f, Expr* x, Expr* a, Expr* b,
                                    Expr* assumptions, Expr** cond) {
    IConvVerdict v = integrate_conv_certify(f, x, a, b, assumptions, cond);
    if (v == ICONV_DIVERGES) integrate_conv_report_divergence(f, x, a, b, assumptions);
    return v;
}

/* cond with every Im[u] == 0 written Element[u, Reals] (a new expression):
 * the form Simplify reads as a reality assumption. */
static Expr* cond_reals_form(const Expr* c) {
    if (!c || c->type != EXPR_FUNCTION) return cp(c);
    if (head_is(c, "Equal") && argc_of(c) == 2 && head_is(arg_of(c, 0), "Im") &&
        argc_of(arg_of(c, 0)) == 1 && is_int(arg_of(c, 1), 0))
        return mk_fn2("Element", cp(arg_of(arg_of(c, 0), 0)), mk_sym("Reals"));
    size_t n = argc_of(c);
    Expr** a = malloc((n ? n : 1) * sizeof(Expr*));
    for (size_t i = 0; i < n; i++) a[i] = cond_reals_form(arg_of(c, i));
    Expr* r = expr_new_function(cp(c->data.function.head), a, n);
    free(a);
    return r;
}

/* ConditionalExpression[value, cond], the value simplified under cond when
 * that makes it smaller: Pi/E^Sqrt[a^2] under Im[a] == 0 is Pi/E^Abs[a]. */
static Expr* conv_conditional(Expr* value, Expr* cond) {
    if (cond && has_head_named(cond, "Im")) {
        Expr* asm_ = cond_reals_form(cond);
        Expr* sv = eval_take(mk_fn2("Simplify", cp(value), asm_));
        Expr* lv = eval_take(mk_fn1("LeafCount", cp(value)));
        Expr* ls = sv ? eval_take(mk_fn1("LeafCount", cp(sv))) : NULL;
        if (sv && lv && ls && lv->type == EXPR_INTEGER && ls->type == EXPR_INTEGER &&
            ls->data.integer <= lv->data.integer) {
            expr_free(value); value = sv; sv = NULL;
        }
        if (sv) expr_free(sv);
        if (lv) expr_free(lv);
        if (ls) expr_free(ls);
    }
    return eval_take(mk_fn2("ConditionalExpression", value, cond));
}

Expr* integrate_conv_wrap(Expr* value, Expr* cond) {
    if (!value) { if (cond) expr_free(cond); return NULL; }
    if (!cond) return value;
    return conv_conditional(value, cond);
}

Expr* integrate_conv_gate(Expr* value, Expr* f, Expr* x, Expr* a, Expr* b,
                          Expr* assumptions) {
    if (!value) return NULL;
    Expr* cond = NULL;
    IConvVerdict v = integrate_conv_certify(f, x, a, b, assumptions, &cond);
    switch (v) {
        case ICONV_PROVED: return value;
        case ICONV_CONDITIONAL:
            return conv_conditional(value, cond);
        case ICONV_DIVERGES:
            integrate_conv_report_divergence(f, x, a, b, assumptions);
            expr_free(value);
            return NULL;
        default:
            expr_free(value);
            return NULL;
    }
}

/* ---- divergence protocol ------------------------------------------------- */

static Expr* g_div_key = NULL;   /* {f, x, a, b} of the last proved divergence */

static Expr* div_key(Expr* f, Expr* x, Expr* a, Expr* b, Expr* as) {
    Expr* v[5] = { cp(f), cp(x), cp(a), cp(b), as ? cp(as) : mk_sym("True") };
    return mk_fn("List", v, 5);
}

void integrate_conv_report_divergence(Expr* f, Expr* x, Expr* a, Expr* b, Expr* as) {
    if (g_div_key) expr_free(g_div_key);
    g_div_key = div_key(f, x, a, b, as);
}

bool integrate_conv_take_divergence(Expr* f, Expr* x, Expr* a, Expr* b, Expr* as) {
    if (!g_div_key) return false;
    Expr* k = div_key(f, x, a, b, as);
    bool hit = expr_eq(k, g_div_key);
    expr_free(k);
    if (hit) { expr_free(g_div_key); g_div_key = NULL; }
    return hit;
}

bool integrate_conv_divergence_recorded(Expr* f, Expr* x, Expr* a, Expr* b, Expr* as) {
    if (!g_div_key) return false;
    Expr* k = div_key(f, x, a, b, as);
    bool hit = expr_eq(k, g_div_key);
    expr_free(k);
    return hit;
}

/* ---- builtin ------------------------------------------------------------- */

/* Integrate`ConvergenceCertificate[f, {x, a, b}, Assumptions -> as]:
 * True (proved), False (proved divergent), a condition, or Undecided. */
static Expr* builtin_conv_certificate(Expr* res) {
    if (res->type != EXPR_FUNCTION || res->data.function.arg_count < 2) return NULL;
    Expr* f = arg_of(res, 0);
    Expr* spec = arg_of(res, 1);
    if (!head_is(spec, "List") || argc_of(spec) != 3 || arg_of(spec, 0)->type != EXPR_SYMBOL)
        return NULL;
    Expr* as = NULL;
    Expr* side = NULL;
    for (size_t t = 2; t < argc_of(res); t++) {
        Expr* opt = arg_of(res, t);
        if ((head_is(opt, "Rule") || head_is(opt, "RuleDelayed")) && argc_of(opt) == 2) {
            const Expr* lhs = arg_of(opt, 0);
            if (sym_is(lhs, "Assumptions")) { as = arg_of(opt, 1); continue; }
            if (lhs->type == EXPR_STRING && strcmp(lhs->data.string, "SideConditions") == 0) {
                side = arg_of(opt, 1); continue;
            }
        }
        return NULL;
    }
    Expr* cond = NULL;
    IConvVerdict v = integrate_conv_certify_side(f, arg_of(spec, 0), arg_of(spec, 1),
                                                 arg_of(spec, 2), as, side, &cond);
    switch (v) {
        case ICONV_PROVED:      return mk_sym("True");
        case ICONV_DIVERGES:    return mk_sym("False");
        case ICONV_CONDITIONAL: return cond;
        default:                return mk_sym("Undecided");
    }
}

void integrate_converge_init(void) {
    symtab_add_builtin("Integrate`ConvergenceCertificate", builtin_conv_certificate);
    symtab_get_def("Integrate`ConvergenceCertificate")->attributes |= ATTR_PROTECTED;
    symtab_set_docstring("Integrate`ConvergenceCertificate",
        "Integrate`ConvergenceCertificate[f, {x, a, b}] proves or refutes the "
        "convergence of Integrate[f, {x, a, b}] from the local behaviour of f at "
        "each finite endpoint and interior singularity (the order of a zero, the "
        "exponent of a power, Bessel leading powers, logarithms) and at Infinity "
        "(algebraic decay, exponential decay or growth, and the conditional "
        "convergence of an oscillating factor of a given phase degree).  Returns "
        "True, False, the convergence condition, or Undecided.  Assumptions -> "
        "cond is honoured; \"SideConditions\" -> c are conditions known to hold "
        "that are used only to locate the integrand's singular points (e.g. "
        "Re[a] > 0 keeps the zeros of a + x^2 off the real axis).  It is the certificate the closed-form definite "
        "methods consult before returning a value.");
}
