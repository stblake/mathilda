/*
 * sum_conv_cond.c -- the convergence condition of a series term, as a Boolean
 * combination of relations in its parameters (see sum_conv.h).
 *
 * Derivation.  Write the term on the scale of sum_conv.h with the levels
 * phi_0 > phi_1 > ... (k^e for e > 1, k Log k, k, k^e for e < 1, Log k,
 * Log Log k, Log Log Log k) and coefficients c_s, so that
 * |t| = exp(sum Re c_s phi_s) (1 + o(1)).  Let the threshold be t_s = 0 above
 * Log k and t_s = -1 at Log k and below (Sum k^A Log^B ... converges
 * absolutely iff the first (Re A + 1, Re B + 1, ...) that is nonzero is
 * negative: the p-test, Bertrand's test).
 *
 *   conv(s)  = Re c_s < t_s || (Re c_s == t_s && phase(s))
 *   decay(s) = Re c_s < 0  || (Re c_s == 0 && decay(s + 1))     (|t| -> 0)
 *   abs(s)   = Re c_s < t_s || (Re c_s == t_s && abs(s + 1))   (Sum |t| < oo)
 *   conv(end) = decay(end) = abs(end) = False  (1/(k Log k Log Log k): divergent)
 *
 * The phase rules:
 *
 *   k level, coefficient Log G:
 *     Abs[G] < 1 || (Abs[G] == 1 && ((G != 1 && decay(next)) ||
 *                                    (G == 1 && conv(next))))
 *     For a unimodular G != 1 the partial sums of G^k are bounded, and the
 *     remaining amplitude is of bounded variation when it tends to 0 (its
 *     modulus is eventually monotone, and slowly varying phases k^(i tau),
 *     E^(i c k^e), e < 1, keep the phase derivative away from 2 Pi Z -- the
 *     Kusmin-Landau bound), so Dirichlet's test gives convergence iff the
 *     amplitude tends to 0; otherwise the term test refutes it.
 *
 *   Log-type levels (threshold -1), when Re c_s == -1:
 *     (Im c_s == 0 && conv(s + 1)) || (Im c_s != 0 && decay(s + 1))
 *     With u = Log k, Euler-Maclaurin (|f'| is summable) makes the series
 *     converge iff Int f dx does, and Int k^(-1 + i tau) h(Log k) dk =
 *     Int E^(i tau u) h(u) du is a Dirichlet integral: for tau != 0 it
 *     converges iff the slowly varying h tends to 0 (Sum k^(-1-i) Log[k]^(-1/2)
 *     converges).
 *
 *   The other exponential levels (k^e for e != 1, k Log k) with Re c_s == 0
 *   and Im c_s != 0: Weyl sums and slow oscillations.  Decided only where
 *   absolute convergence (abs(s + 1)) or the term test (not decay(s + 1))
 *   decides; undecided in between (NULL), never guessed.
 *
 * A "rough" record (Prime[k]: asymptotic, not smooth) supports comparison
 * only: its Dirichlet steps are replaced by the same abs / term-test leaf.
 *
 * NULL is "undecided" and propagates through And / Or unless the other side
 * settles it (True || NULL is True, False && NULL is False).
 */

#include "sum_conv.h"
#include "sum.h"
#include "sum_internal.h"
#include "sym_names.h"
#include "eval.h"
#include "expr.h"
#include "message.h"
#include "iter.h"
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
static size_t argc_safe(const Expr* e) { return e && e->type == EXPR_FUNCTION ? e->data.function.arg_count : 0; }
static Expr* arg(const Expr* e, size_t i) { return e->data.function.args[i]; }
static bool is_sym(const Expr* e, const char* s) {
    return e && e->type == EXPR_SYMBOL && strcmp(e->data.symbol.name, s) == 0;
}
static bool is_true(const Expr* e) { return is_sym(e, "True"); }
static bool is_false(const Expr* e) { return is_sym(e, "False"); }
static bool is_int(const Expr* e, int64_t v) {
    return e && e->type == EXPR_INTEGER && e->data.integer == v;
}
static bool truthy(Expr* r) { bool t = is_true(r); if (r) expr_free(r); return t; }

/* ------------------------------------------------------------------ */
/*  Three-valued connectives (NULL = undecided), all consuming          */
/* ------------------------------------------------------------------ */

static Expr* b_or(Expr* a, Expr* b) {
    if (!a || !b) {
        Expr* o = a ? a : b;
        if (o && is_true(o)) return o;
        if (o) expr_free(o);
        return NULL;
    }
    return ev(fn2("Or", a, b));
}
static Expr* b_and(Expr* a, Expr* b) {
    if (!a || !b) {
        Expr* o = a ? a : b;
        if (o && is_false(o)) return o;
        if (o) expr_free(o);
        return NULL;
    }
    return ev(fn2("And", a, b));
}
static Expr* b_not(Expr* a) { return a ? ev(fn1("Not", a)) : NULL; }
/* The assumptions of the condition being generated (set by
 * sum_scale_condition / scale_decay_abs for their duration): each new literal
 * is refined under them, so a guard the assumptions make False removes the
 * undecided leaf beneath it (Exp[-c k^2]/k under Re[c] > 0). */
static Expr* g_gen_as = NULL;
Expr* sum_conv_refine_literal(Expr* lit, Expr* as);
static Expr* rel(const char* h, Expr* a, Expr* b) {
    Expr* r = ev(fn2(h, a, b));
    if (g_gen_as && r && !is_true(r) && !is_false(r)) {
        Expr* t = sum_conv_refine_literal(r, g_gen_as);
        expr_free(r);
        r = t;
    }
    return r;
}
static Expr* re(Expr* c) { return ev(fn1("Re", cp(c))); }
static Expr* im(Expr* c) { return ev(fn1("Im", cp(c))); }
static Expr* nullable_cp(Expr* e) { return e ? cp(e) : NULL; }

/* ------------------------------------------------------------------ */
/*  The generator                                                       */
/* ------------------------------------------------------------------ */

static Expr* sum_scale_condition_core(const SumScale* s);

typedef enum { LV_EXP, LV_G, LV_LOG } LvKind;
typedef struct { LvKind kind; Expr* c; } Lvl;

/* "absolutely convergent where abs, divergent where not decay, undecided in
 * between" (consumes both) */
static Expr* leaf_abs_or_term(Expr* absn, Expr* decn) {
    Expr* mid = b_and(nullable_cp(decn), b_not(nullable_cp(absn)));
    Expr* r = b_or(absn, b_and(mid, NULL));
    if (decn) expr_free(decn);
    return r;
}

Expr* sum_scale_condition(const SumScale* s, Expr* as) {
    Expr* saved_as = g_gen_as;
    g_gen_as = as;
    Expr* res = sum_scale_condition_core(s);
    g_gen_as = saved_as;
    return res;
}

static Expr* sum_scale_condition_core(const SumScale* s) {
    if (s->zero) return ms("True");
    /* the levels, in decreasing growth */
    Lvl lv[SUM_SCALE_MAXPW + 6];
    int n = 0;
    Expr* one = mi(1);
    int order[SUM_SCALE_MAXPW];
    for (int i = 0; i < s->npw; i++) order[i] = i;
    for (int i = 1; i < s->npw; i++)               /* sort exponents descending */
        for (int j = i; j > 0 && truthy(ev(fn2("Greater", cp(s->pe[order[j]]),
                                                cp(s->pe[order[j - 1]])))); j--) {
            int t = order[j]; order[j] = order[j - 1]; order[j - 1] = t;
        }
    int ip = 0;
    for (; ip < s->npw && truthy(ev(fn2("Greater", cp(s->pe[order[ip]]), cp(one)))); ip++)
        lv[n++] = (Lvl){ LV_EXP, s->pc[order[ip]] };
    lv[n++] = (Lvl){ LV_EXP, s->F };
    lv[n++] = (Lvl){ LV_G, s->G };
    for (; ip < s->npw; ip++) lv[n++] = (Lvl){ LV_EXP, s->pc[order[ip]] };
    lv[n++] = (Lvl){ LV_LOG, s->A };
    lv[n++] = (Lvl){ LV_LOG, s->B };
    lv[n++] = (Lvl){ LV_LOG, s->E };
    expr_free(one);

    /* bottom-up: conv / decay / abs of the levels below */
    Expr* conv = ms("False");
    Expr* dec = ms("False");
    Expr* absn = ms("False");
    for (int i = n - 1; i >= 0; i--) {
        Expr* c = lv[i].c;
        Expr *nc, *nd, *na;
        if (lv[i].kind == LV_G) {
            Expr* ag = ev(fn1("Abs", cp(c)));
            Expr* lt = rel("Less", cp(ag), mi(1));
            Expr* eq = rel("Equal", cp(ag), mi(1));
            Expr* osc = s->rough ? leaf_abs_or_term(nullable_cp(absn), nullable_cp(dec))
                                 : nullable_cp(dec);
            Expr* inner = b_or(b_and(rel("Unequal", cp(c), mi(1)), osc),
                               b_and(rel("Equal", cp(c), mi(1)), nullable_cp(conv)));
            nc = b_or(cp(lt), b_and(cp(eq), inner));
            nd = b_or(cp(lt), b_and(cp(eq), nullable_cp(dec)));
            na = b_or(lt, b_and(eq, nullable_cp(absn)));
            expr_free(ag);
        } else {
            int64_t t = lv[i].kind == LV_LOG ? -1 : 0;
            Expr* r = re(c);
            Expr* ic = im(c);
            Expr* lt = rel("Less", cp(r), mi(t));
            Expr* eq = rel("Equal", cp(r), mi(t));
            Expr* imz = rel("Equal", cp(ic), mi(0));
            Expr* imnz = rel("Unequal", ic, mi(0));
            Expr* osc;
            if (lv[i].kind == LV_LOG && !s->rough) osc = nullable_cp(dec);
            else osc = leaf_abs_or_term(nullable_cp(absn), nullable_cp(dec));
            Expr* phase = b_or(b_and(imz, nullable_cp(conv)), b_and(imnz, osc));
            nc = b_or(cp(lt), b_and(cp(eq), phase));
            na = b_or(lt, b_and(eq, nullable_cp(absn)));
            nd = b_or(rel("Less", cp(r), mi(0)),
                      b_and(rel("Equal", cp(r), mi(0)), nullable_cp(dec)));
            expr_free(r);
        }
        if (conv) expr_free(conv);
        if (dec) expr_free(dec);
        if (absn) expr_free(absn);
        conv = nc; dec = nd; absn = na;
    }
    if (dec) expr_free(dec);
    if (absn) expr_free(absn);
    return conv;
}

/* decay(0) and abs(0) of a record, for the sinusoid rule (owned or NULL). */
static void scale_decay_abs_core(const SumScale* s, Expr** decay, Expr** absn);

/* decay(0) and abs(0) with each literal refined under as */
static void scale_decay_abs(const SumScale* s, Expr** decay, Expr** absn, Expr* as) {
    Expr* saved_as = g_gen_as;
    g_gen_as = as;
    scale_decay_abs_core(s, decay, absn);
    g_gen_as = saved_as;
}

static void scale_decay_abs_core(const SumScale* s, Expr** decay, Expr** absn) {
    /* reuse the generator on modified records: decay(0) is the condition of
     * the record with every phase removed and the Log-level thresholds moved
     * to 0 -- simpler to evaluate the levels directly */
    Expr* parts_c[SUM_SCALE_MAXPW + 6];
    int kinds[SUM_SCALE_MAXPW + 6];
    int n = 0;
    Expr* one = mi(1);
    int order[SUM_SCALE_MAXPW];
    for (int i = 0; i < s->npw; i++) order[i] = i;
    for (int i = 1; i < s->npw; i++)
        for (int j = i; j > 0 && truthy(ev(fn2("Greater", cp(s->pe[order[j]]),
                                                cp(s->pe[order[j - 1]])))); j--) {
            int t = order[j]; order[j] = order[j - 1]; order[j - 1] = t;
        }
    int ip = 0;
    for (; ip < s->npw && truthy(ev(fn2("Greater", cp(s->pe[order[ip]]), cp(one)))); ip++) {
        parts_c[n] = s->pc[order[ip]]; kinds[n++] = LV_EXP;
    }
    parts_c[n] = s->F; kinds[n++] = LV_EXP;
    parts_c[n] = s->G; kinds[n++] = LV_G;
    for (; ip < s->npw; ip++) { parts_c[n] = s->pc[order[ip]]; kinds[n++] = LV_EXP; }
    parts_c[n] = s->A; kinds[n++] = LV_LOG;
    parts_c[n] = s->B; kinds[n++] = LV_LOG;
    parts_c[n] = s->E; kinds[n++] = LV_LOG;
    expr_free(one);
    Expr* d = ms("False");
    Expr* a = ms("False");
    for (int i = n - 1; i >= 0; i--) {
        Expr* c = parts_c[i];
        Expr *lt, *eq, *lt0, *eq0;
        if (kinds[i] == LV_G) {
            Expr* ag = ev(fn1("Abs", cp(c)));
            lt = rel("Less", cp(ag), mi(1)); eq = rel("Equal", ag, mi(1));
            lt0 = cp(lt); eq0 = cp(eq);
        } else {
            int64_t t = kinds[i] == LV_LOG ? -1 : 0;
            Expr* r = re(c);
            lt = rel("Less", cp(r), mi(t)); eq = rel("Equal", cp(r), mi(t));
            lt0 = rel("Less", cp(r), mi(0)); eq0 = rel("Equal", r, mi(0));
        }
        Expr* nd = b_or(lt0, b_and(eq0, d));
        Expr* na = b_or(lt, b_and(eq, a));
        d = nd; a = na;
    }
    *decay = d; *absn = a;
}

/* ------------------------------------------------------------------ */
/*  Canonical form                                                      */
/* ------------------------------------------------------------------ */

static void collect_vars(Expr* e, Expr*** v, size_t* n, size_t* cap) {
    if (!e) return;
    if (e->type == EXPR_SYMBOL) {
        Expr* q = ev(fn1("NumericQ", cp(e)));
        bool num = truthy(q);
        if (num || is_true(e) || is_false(e)) return;
        for (size_t i = 0; i < *n; i++) if (expr_eq((*v)[i], e)) return;
        if (*n == *cap) { *cap = *cap ? 2 * *cap : 4; *v = realloc(*v, *cap * sizeof(Expr*)); }
        (*v)[(*n)++] = e;
        return;
    }
    if (e->type != EXPR_FUNCTION) return;
    for (size_t i = 0; i < argc(e); i++) collect_vars(arg(e, i), v, n, cap);
}

/* Abs[g] rel c with g = coefficient x parameter powers: isolate the first
 * parameter of positive degree, Abs[x] rel (c / Abs[rest])^(1/m). */
static Expr* canon_abs_rel(Expr* e) {
    const char* h = hd(e, "Less") ? "Less" : hd(e, "LessEqual") ? "LessEqual" :
                    hd(e, "Greater") ? "Greater" : hd(e, "GreaterEqual") ? "GreaterEqual" :
                    hd(e, "Equal") ? "Equal" : NULL;
    if (!h || argc(e) != 2) return NULL;
    Expr* lhs = arg(e, 0);
    Expr* rhs = arg(e, 1);
    Expr* q = ev(fn1("NumericQ", cp(rhs)));
    if (!truthy(q)) return NULL;
    /* lhs must be a product of Abs[...]^m, E^u and a numeric coefficient */
    size_t nf = hd(lhs, "Times") ? argc(lhs) : 1;
    int pick = -1;
    Expr* m = NULL;
    for (size_t i = 0; i < nf; i++) {
        Expr* f = hd(lhs, "Times") ? arg(lhs, i) : lhs;
        Expr* base = f; Expr* ex = NULL;
        if (hd(f, "Power") && argc(f) == 2) { base = arg(f, 0); ex = arg(f, 1); }
        if (hd(base, "Abs") && argc(base) == 1 && arg(base, 0)->type == EXPR_SYMBOL) {
            bool posdeg = !ex || truthy(ev(fn2("Greater", cp(ex), mi(0))));
            if (posdeg && pick < 0) { pick = (int)i; m = ex ? cp(ex) : mi(1); }
        }
    }
    if (pick < 0) {
        /* only negative degrees: Abs[x]^-m rel c */
        for (size_t i = 0; i < nf && pick < 0; i++) {
            Expr* f = hd(lhs, "Times") ? arg(lhs, i) : lhs;
            if (hd(f, "Power") && argc(f) == 2 && hd(arg(f, 0), "Abs") && argc(arg(f, 0)) == 1 &&
                arg(arg(f, 0), 0)->type == EXPR_SYMBOL) { pick = (int)i; m = cp(arg(f, 1)); }
        }
        if (pick < 0) return NULL;
    }
    if (nf == 1 && is_int(m, 1)) { expr_free(m); return NULL; }   /* already Abs[x] rel c */
    Expr* f = hd(lhs, "Times") ? arg(lhs, pick) : lhs;
    Expr* base = hd(f, "Power") ? arg(f, 0) : f;
    /* rest = lhs / f */
    Expr* rest = ev(fn2("Times", cp(lhs), fn2("Power", cp(f), mi(-1))));
    Expr* bound = ev(fn2("Power", fn2("Times", cp(rhs), fn2("Power", rest, mi(-1))),
                         fn2("Power", cp(m), mi(-1))));
    /* x^m rel B with m < 0 reverses the inequality */
    bool negm = truthy(ev(fn2("Less", cp(m), mi(0))));
    expr_free(m);
    if (negm) {
        if (!strcmp(h, "Less")) h = "Greater";
        else if (!strcmp(h, "LessEqual")) h = "GreaterEqual";
        else if (!strcmp(h, "Greater")) h = "Less";
        else if (!strcmp(h, "GreaterEqual")) h = "LessEqual";
    }
    Expr* r = ev(fn2(h, cp(base), bound));
    return r;
}

/* G != 1 / G == 1 for G a polynomial in one parameter: explicit points. */
static Expr* canon_unit_points(Expr* e) {
    bool ne = hd(e, "Unequal");
    if (!(ne || hd(e, "Equal")) || argc(e) != 2 || !is_int(arg(e, 1), 1)) return NULL;
    Expr* g = arg(e, 0);
    Expr** v = NULL; size_t n = 0, cap = 0;
    collect_vars(g, &v, &n, &cap);
    if (n != 1) { free(v); return NULL; }
    Expr* x = cp(v[0]);
    free(v);
    Expr* pq = ev(fn2("PolynomialQ", cp(g), cp(x)));
    Expr* rq = NULL;
    bool poly = truthy(pq);
    if (!poly) {
        Expr* tg = ev(fn1("Together", cp(g)));
        Expr* nu = ev(fn1("Numerator", cp(tg)));
        Expr* de = ev(fn1("Denominator", tg));
        poly = truthy(ev(fn2("PolynomialQ", cp(nu), cp(x)))) &&
               truthy(ev(fn2("PolynomialQ", cp(de), cp(x))));
        expr_free(nu); expr_free(de);
    }
    if (!poly || hd(g, "Abs")) { expr_free(x); return NULL; }
    Expr* sol = ev(fn1("Quiet", fn2("Solve", fn2("Equal", cp(g), mi(1)), cp(x))));
    if (!hd(sol, "List") || argc(sol) == 0 || argc(sol) > 8) { expr_free(sol); expr_free(x); return NULL; }
    Expr** cs = malloc(argc(sol) * sizeof(Expr*));
    bool ok = true;
    for (size_t i = 0; i < argc(sol) && ok; i++) {
        Expr* rl = arg(sol, i);
        if (!hd(rl, "List") || argc(rl) != 1 || !hd(arg(rl, 0), "Rule")) { ok = false; cs[i] = NULL; continue; }
        cs[i] = fn2(ne ? "Unequal" : "Equal", cp(x), cp(arg(arg(rl, 0), 1)));
    }
    if (!ok) {
        for (size_t i = 0; i < argc(sol); i++) if (cs[i]) expr_free(cs[i]);
        free(cs); expr_free(sol); expr_free(x); return NULL;
    }
    rq = ev(fn(ne ? "And" : "Or", cs, argc(sol)));
    free(cs);
    expr_free(sol); expr_free(x);
    return rq;
}

/* E^u rel c (c > 0 numeric) with u real-valued -> u rel Log[c]. */
static bool real_valued(Expr* u) {
    if (u->type == EXPR_INTEGER || u->type == EXPR_REAL) return true;
    if (u->type == EXPR_SYMBOL) return truthy(ev(fn1("NumericQ", cp(u)))) &&
                                      truthy(ev(fn2("Element", cp(u), ms("Reals"))));
    if (hd(u, "Re") || hd(u, "Im") || hd(u, "Abs") || hd(u, "Arg")) return true;
    if (hd(u, "Rational")) return true;
    if (hd(u, "Times") || hd(u, "Plus")) {
        for (size_t i = 0; i < argc(u); i++) if (!real_valued(arg(u, i))) return false;
        return true;
    }
    return truthy(ev(fn1("NumericQ", cp(u)))) && truthy(ev(fn2("Element", cp(u), ms("Reals"))));
}

static Expr* canon_exp_rel(Expr* e) {
    if (!(hd(e, "Less") || hd(e, "LessEqual") || hd(e, "Greater") || hd(e, "GreaterEqual") ||
          hd(e, "Equal")) || argc(e) != 2)
        return NULL;
    Expr* l = arg(e, 0);
    if (!(hd(l, "Power") && argc(l) == 2 && is_sym(arg(l, 0), "E"))) return NULL;
    Expr* rhs = arg(e, 1);
    if (!truthy(ev(fn2("Greater", cp(rhs), mi(0))))) return NULL;
    if (!real_valued(arg(l, 1))) return NULL;
    const char* h = e->data.function.head->data.symbol.name;
    return ev(fn2(h, cp(arg(l, 1)), fn1("Log", cp(rhs))));
}

/* -Re[p] < -1 -> Re[p] > 1 and friends: a relation whose lhs is c * atom
 * with a numeric negative c is flipped. */
static Expr* canon_orient(Expr* e) {
    static const char* hs[] = { "Less", "LessEqual", "Greater", "GreaterEqual", "Equal", "Unequal" };
    static const char* fl[] = { "Greater", "GreaterEqual", "Less", "LessEqual", "Equal", "Unequal" };
    int which = -1;
    for (int i = 0; i < 6; i++) if (hd(e, hs[i])) which = i;
    if (which < 0 || argc(e) != 2) return NULL;
    Expr* l = arg(e, 0);
    Expr* r = arg(e, 1);
    if (!truthy(ev(fn1("NumericQ", cp(r))))) {
        /* 0 < a -> a > 0 */
        if (truthy(ev(fn1("NumericQ", cp(l))))) return ev(fn2(fl[which], cp(r), cp(l)));
        return NULL;
    }
    /* l = c0 + c1 atom (linear in one non-numeric part) */
    if (truthy(ev(fn1("NumericQ", cp(l))))) return NULL;
    Expr* c0 = NULL; Expr* rest = cp(l);
    if (hd(l, "Plus") && argc(l) == 2 && truthy(ev(fn1("NumericQ", cp(arg(l, 0)))))) {
        c0 = cp(arg(l, 0)); expr_free(rest); rest = cp(arg(l, 1));
    }
    Expr* c1 = NULL; Expr* atom = rest;
    if (hd(rest, "Times") && argc(rest) == 2 && truthy(ev(fn1("NumericQ", cp(arg(rest, 0)))))) {
        c1 = cp(arg(rest, 0)); atom = cp(arg(rest, 1)); expr_free(rest);
    }
    if (!c1 && !c0) { expr_free(atom); return NULL; }
    if (!c1) c1 = mi(1);
    if (!c0) c0 = mi(0);
    bool negc = truthy(ev(fn2("Less", cp(c1), mi(0))));
    /* atom rel' (r - c0)/c1 */
    Expr* bound = ev(fn2("Times", fn2("Plus", cp(r), fn2("Times", mi(-1), c0)),
                         fn2("Power", c1, mi(-1))));
    const char* h = negc ? fl[which] : hs[which];
    Expr* out = ev(fn2(h, atom, bound));
    if (expr_eq(out, e)) { expr_free(out); return NULL; }
    return out;
}

/* Re[u] rel 0 with u = P - N (N the terms of negative coefficient):
 * Re[a + b - c] < 0 -> Re[c] > Re[a + b]. */
static Expr* canon_re_split(Expr* e) {
    static const char* hs[] = { "Less", "LessEqual", "Greater", "GreaterEqual" };
    static const char* fl[] = { "Greater", "GreaterEqual", "Less", "LessEqual" };
    int which = -1;
    for (int i = 0; i < 4; i++) if (hd(e, hs[i])) which = i;
    if (which < 0 || argc(e) != 2 || !is_int(arg(e, 1), 0)) return NULL;
    Expr* l = arg(e, 0);
    if (!hd(l, "Re") || argc(l) != 1 || !hd(arg(l, 0), "Plus")) return NULL;
    Expr* u = arg(l, 0);
    Expr* P = mi(0); Expr* N = mi(0);
    size_t npos = 0, nneg = 0;
    for (size_t i = 0; i < argc(u); i++) {
        Expr* t = arg(u, i);
        bool neg = hd(t, "Times") && argc(t) >= 2 && truthy(ev(fn1("NumericQ", cp(arg(t, 0))))) &&
                   truthy(ev(fn2("Less", cp(arg(t, 0)), mi(0))));
        if (neg) { N = ev(fn2("Plus", N, fn2("Times", mi(-1), cp(t)))); nneg++; }
        else { P = ev(fn2("Plus", P, cp(t))); npos++; }
    }
    if (!npos || !nneg) { expr_free(P); expr_free(N); return NULL; }
    /* Re[P] < Re[N]  is  Re[N] > Re[P] */
    return ev(fn2(fl[which], fn1("Re", N), fn1("Re", P)));
}

/* E^w == 1 iff w/(2 Pi I) is an integer; Log[u] rel c -> u rel E^c for a
 * nonnegative u (Abs). */
static Expr* canon_unit_exp(Expr* e) {
    bool ne = hd(e, "Unequal");
    if ((ne || hd(e, "Equal")) && argc(e) == 2 && is_int(arg(e, 1), 1)) {
        Expr* l = arg(e, 0);
        if (hd(l, "Power") && argc(l) == 2 && is_sym(arg(l, 0), "E")) {
            Expr* q = ev(fn2("Times", cp(arg(l, 1)),
                             fn2("Power", fn2("Times", mi(2), fn2("Times", ms("Pi"), ms("I"))), mi(-1))));
            return ev(fn2(ne ? "NotElement" : "Element", q, ms("Integers")));
        }
    }
    if ((hd(e, "Less") || hd(e, "LessEqual") || hd(e, "Greater") || hd(e, "GreaterEqual")) &&
        argc(e) == 2) {
        Expr* l = arg(e, 0);
        if (hd(l, "Log") && argc(l) == 1 && hd(arg(l, 0), "Abs") &&
            truthy(ev(fn1("NumericQ", cp(arg(e, 1)))))) {
            const char* h = e->data.function.head->data.symbol.name;
            return ev(fn2(h, cp(arg(l, 0)), fn2("Power", ms("E"), cp(arg(e, 1)))));
        }
    }
    return NULL;
}

static bool real_valued(Expr* u);

/* Value-preserving rewrites inside an atom: Abs[a b] -> Abs[a] Abs[b],
 * Abs[E^u] -> E^Re[u], Re[Log[u]] -> Log[Abs[u]]. */
static Expr* canon_inner(Expr* e) {
    if (!e || e->type != EXPR_FUNCTION) return e ? cp(e) : NULL;
    size_t n = argc(e);
    Expr** a = malloc((n ? n : 1) * sizeof(Expr*));
    for (size_t i = 0; i < n; i++) a[i] = canon_inner(arg(e, i));
    Expr* cur = expr_new_function(cp(e->data.function.head), a, n);
    free(a);
    if (hd(cur, "Abs") && argc(cur) == 1 && hd(arg(cur, 0), "Times")) {
        Expr* t = arg(cur, 0);
        Expr** b = malloc(argc(t) * sizeof(Expr*));
        for (size_t i = 0; i < argc(t); i++) {
            Expr* ab = fn1("Abs", cp(arg(t, i)));     /* canon_inner borrows */
            b[i] = canon_inner(ab);
            expr_free(ab);
        }
        Expr* r = fn("Times", b, argc(t));
        free(b);
        expr_free(cur);
        return ev(r);
    }
    if (hd(cur, "Abs") && argc(cur) == 1 && hd(arg(cur, 0), "Power") &&
        is_sym(arg(arg(cur, 0), 0), "E")) {
        Expr* r = fn2("Power", ms("E"), fn1("Re", cp(arg(arg(cur, 0), 1))));
        expr_free(cur);
        return ev(r);
    }
    if ((hd(cur, "Re") && argc(cur) == 1 && real_valued(arg(cur, 0)))) {
        Expr* r = cp(arg(cur, 0));
        expr_free(cur);
        return r;
    }
    if ((hd(cur, "Element") || hd(cur, "NotElement")) && argc(cur) == 2 &&
        is_sym(arg(cur, 1), "Integers")) {
        Expr* u = arg(cur, 0);
        if (hd(u, "Plus") && argc(u) >= 2 && arg(u, 0)->type == EXPR_INTEGER) {
            Expr* nu = ev(fn2("Plus", cp(u), mi(-arg(u, 0)->data.integer)));
            Expr* r = fn2(hd(cur, "Element") ? "Element" : "NotElement", nu, ms("Integers"));
            expr_free(cur);
            Expr* rv = ev(r);
            Expr* out = canon_inner(rv);
            expr_free(rv);
            return out;
        }
        if (hd(u, "Times") && argc(u) >= 2 && truthy(ev(fn1("NumericQ", cp(arg(u, 0))))) &&
            truthy(ev(fn2("Less", cp(arg(u, 0)), mi(0))))) {
            Expr* nu = ev(fn2("Times", mi(-1), cp(u)));
            Expr* r = fn2(hd(cur, "Element") ? "Element" : "NotElement", nu, ms("Integers"));
            expr_free(cur);
            return ev(r);
        }
    }
    if (hd(cur, "Re") && argc(cur) == 1 && hd(arg(cur, 0), "Log") && argc(arg(cur, 0)) == 1) {
        Expr* r = fn1("Log", fn1("Abs", cp(arg(arg(cur, 0), 0))));
        expr_free(cur);
        return ev(r);
    }
    Expr* r = ev(cur);
    return r;
}

static Expr* canon_atoms(Expr* e) {
    if (!e || e->type != EXPR_FUNCTION) return e ? cp(e) : NULL;
    if (hd(e, "And") || hd(e, "Or") || hd(e, "Not")) {
        size_t n = argc(e);
        Expr** a = malloc((n ? n : 1) * sizeof(Expr*));
        for (size_t i = 0; i < n; i++) a[i] = canon_atoms(arg(e, i));
        Expr* r = ev(expr_new_function(cp(e->data.function.head), a, n));
        free(a);
        return r;
    }
    Expr* cur = canon_inner(e);
    for (int pass = 0; pass < 4; pass++) {
        Expr* r = canon_exp_rel(cur);
        if (!r) r = canon_unit_exp(cur);
        if (!r) r = canon_re_split(cur);
        if (!r) r = canon_abs_rel(cur);
        if (!r) r = canon_unit_points(cur);
        if (!r) r = canon_orient(cur);
        if (!r) break;
        expr_free(cur);
        cur = r;
        if (hd(cur, "And") || hd(cur, "Or")) {
            Expr* t = canon_atoms(cur); expr_free(cur); cur = t; break;
        }
    }
    return cur;
}

/* Or[Abs[X] < c, And[Abs[X] == c, Y...]] -> Abs[X] <= c && Y when every Y
 * also holds strictly inside (point exclusions x != r with Abs[r] == c), or
 * Abs[X] <= c when Y is True. */
static Expr* canon_disk(Expr* e) {
    if (!e || e->type != EXPR_FUNCTION) return e ? cp(e) : NULL;
    size_t n = argc(e);
    Expr** a = malloc((n ? n : 1) * sizeof(Expr*));
    for (size_t i = 0; i < n; i++) a[i] = canon_disk(arg(e, i));
    Expr* cur = ev(expr_new_function(cp(e->data.function.head), a, n));
    free(a);
    if (!hd(cur, "Or") || argc(cur) != 2) return cur;
    for (int sw = 0; sw < 2; sw++) {
        Expr* p = arg(cur, sw);
        Expr* q = arg(cur, 1 - sw);
        if (!(hd(p, "Less") && argc(p) == 2)) continue;
        Expr* eqv = fn2("Equal", cp(arg(p, 0)), cp(arg(p, 1)));
        Expr* eq = ev(cp(eqv)); expr_free(eqv);
        Expr* rest = NULL;
        if (expr_eq(q, eq)) rest = ms("True");
        else if (hd(q, "And")) {
            int at = -1;
            for (size_t i = 0; i < argc(q); i++) if (expr_eq(arg(q, i), eq)) at = (int)i;
            if (at >= 0) {
                size_t m = argc(q) - 1;
                Expr** b = malloc((m ? m : 1) * sizeof(Expr*));
                size_t w = 0;
                for (size_t i = 0; i < argc(q); i++) if ((int)i != at) b[w++] = cp(arg(q, i));
                rest = ev(fn("And", b, m));
                free(b);
            }
        }
        expr_free(eq);
        if (!rest) continue;
        /* rest must hold everywhere inside the open disk: true for point
         * exclusions x != r on the circle */
        bool inside = is_true(rest);
        if (!inside) {
            inside = true;
            size_t m = hd(rest, "And") ? argc(rest) : 1;
            for (size_t i = 0; i < m && inside; i++) {
                Expr* t = hd(rest, "And") ? arg(rest, i) : rest;
                if (!(hd(t, "Unequal") && argc(t) == 2)) { inside = false; break; }
                /* the excluded point satisfies the boundary equation */
                Expr* sub = ev(fn2("ReplaceAll", cp(arg(p, 0)), fn2("Rule", cp(arg(t, 0)), cp(arg(t, 1)))));
                inside = truthy(ev(fn1("Simplify", fn2("Equal", sub, cp(arg(p, 1))))));
            }
        }
        if (!inside) { expr_free(rest); continue; }
        Expr* le = fn2("LessEqual", cp(arg(p, 0)), cp(arg(p, 1)));
        Expr* r = ev(fn2("And", le, rest));
        expr_free(cur);
        return r;
    }
    return cur;
}

/* The negation of a literal, when it is one (owned) or NULL. */
static Expr* lit_neg(Expr* e) {
    static const char* a[] = { "Equal", "Unequal", "Less", "GreaterEqual", "Greater", "LessEqual",
                               "Element", "NotElement" };
    static const char* b[] = { "Unequal", "Equal", "GreaterEqual", "Less", "LessEqual", "Greater",
                               "NotElement", "Element" };
    for (int i = 0; i < 8; i++)
        if (hd(e, a[i]) && argc(e) == 2) return fn2(b[i], cp(arg(e, 0)), cp(arg(e, 1)));
    return NULL;
}

/* The conjuncts of e as a borrowed array view. */
static size_t conjuncts_of(Expr* e, Expr*** out) {
    if (hd(e, "And")) { *out = e->data.function.args; return argc(e); }
    *out = NULL;
    return 1;
}

/* p implies q for literals: equal, or p is a == b and q is a <= b / a >= b,
 * or p is a < b (a > b) and q is a <= b (a >= b) or a != b. */
static bool lit_implies(Expr* p, Expr* q) {
    if (expr_eq(p, q)) return true;
    if (argc_safe(p) != 2 || argc_safe(q) != 2) return false;
    bool same = expr_eq(arg(p, 0), arg(q, 0)) && expr_eq(arg(p, 1), arg(q, 1));
    if (!same) return false;
    if (hd(p, "Equal")) return hd(q, "LessEqual") || hd(q, "GreaterEqual");
    if (hd(p, "Less")) return hd(q, "LessEqual") || hd(q, "Unequal");
    if (hd(p, "Greater")) return hd(q, "GreaterEqual") || hd(q, "Unequal");
    return false;
}

/* Or[(P && X), (!P && X)] -> X, and Or[..., p, ..., !p, ...] -> True,
 * And[..., p, ..., !p, ...] -> False, repeated to a fixed point. */
static Expr* canon_resolve(Expr* e) {
    if (!e || e->type != EXPR_FUNCTION) return e ? cp(e) : NULL;
    size_t n = argc(e);
    Expr** a = malloc((n ? n : 1) * sizeof(Expr*));
    for (size_t i = 0; i < n; i++) a[i] = canon_resolve(arg(e, i));
    Expr* cur = ev(expr_new_function(cp(e->data.function.head), a, n));
    free(a);
    bool isor = hd(cur, "Or"), isand = hd(cur, "And");
    if (!isor && !isand) return cur;
    /* exact duplicates (And does not remove them: a double sum's inner and
     * outer conditions repeat Abs[y] < 1) */
    {
        size_t n0 = argc(cur), w = 0;
        Expr** u = malloc(n0 * sizeof(Expr*));
        for (size_t i = 0; i < n0; i++) {
            bool dup = false;
            for (size_t j = 0; j < w && !dup; j++) dup = expr_eq(u[j], arg(cur, i));
            if (!dup) u[w++] = cp(arg(cur, i));
        }
        if (w < n0) {
            Expr* nx = w == 1 ? u[0] : ev(fn(isor ? "Or" : "And", u, w));
            free(u);
            expr_free(cur);
            Expr* again = canon_resolve(nx);
            expr_free(nx);
            return again;
        }
        for (size_t j = 0; j < w; j++) expr_free(u[j]);
        free(u);
    }
    /* complementary literals */
    for (size_t i = 0; i < argc(cur); i++) {
        Expr* ng = lit_neg(arg(cur, i));
        if (!ng) continue;
        Expr* ngv = ev(ng);
        for (size_t j = 0; j < argc(cur); j++)
            if (j != i && expr_eq(arg(cur, j), ngv)) {
                expr_free(ngv); expr_free(cur);
                return ms(isor ? "True" : "False");
            }
        expr_free(ngv);
    }
    if (isand) {
        for (size_t i = 0; i < argc(cur); i++) {
            Expr* q = arg(cur, i);
            if (!(hd(q, "Equal") && argc(q) == 2)) continue;
            for (size_t j = 0; j < argc(cur); j++) {
                Expr* t = arg(cur, j);
                if (j != i && (hd(t, "LessEqual") || hd(t, "GreaterEqual")) && argc(t) == 2 &&
                    expr_eq(arg(t, 0), arg(q, 0)) && expr_eq(arg(t, 1), arg(q, 1))) {
                    Expr** rest = malloc(argc(cur) * sizeof(Expr*));
                    size_t r = 0;
                    for (size_t p2 = 0; p2 < argc(cur); p2++) if (p2 != j) rest[r++] = cp(arg(cur, p2));
                    Expr* nx = ev(fn("And", rest, r));
                    free(rest);
                    expr_free(cur);
                    Expr* again = canon_resolve(nx);
                    expr_free(nx);
                    return again;
                }
            }
        }
        return cur;
    }
    /* absorption: a disjunct that implies another disjunct is redundant
     * (A && B || A is A; Abs[x] == 1 && Y || Abs[x] <= 1 && Y is the second,
     * as a == b implies a <= b) */
    for (size_t i = 0; i < argc(cur); i++) {
        for (size_t j = 0; j < argc(cur); j++) {
            if (i == j) continue;
            Expr **ci, **cj;
            Expr* ei = arg(cur, i); Expr* ej = arg(cur, j);
            size_t ni = conjuncts_of(ei, &ci), nj = conjuncts_of(ej, &cj);
            Expr* si[1] = { ei }; Expr* sj[1] = { ej };
            if (!ci) ci = si;
            if (!cj) cj = sj;
            bool implied = true;
            for (size_t q = 0; q < nj && implied; q++) {
                bool hit = false;
                for (size_t p2 = 0; p2 < ni && !hit; p2++) hit = lit_implies(ci[p2], cj[q]);
                implied = hit;
            }
            if (!implied) continue;
            Expr** rest = malloc(argc(cur) * sizeof(Expr*));
            size_t r = 0;
            for (size_t p2 = 0; p2 < argc(cur); p2++) if (p2 != i) rest[r++] = cp(arg(cur, p2));
            Expr* nx = r == 1 ? rest[0] : ev(fn("Or", rest, r));
            free(rest);
            expr_free(cur);
            Expr* again = canon_resolve(nx);
            expr_free(nx);
            return again;
        }
    }
    /* resolution of two conjunctions differing in one complementary literal */
    for (size_t i = 0; i < argc(cur); i++) {
        for (size_t j = i + 1; j < argc(cur); j++) {
            Expr **ci, **cj;
            Expr* ei = arg(cur, i); Expr* ej = arg(cur, j);
            size_t ni = conjuncts_of(ei, &ci), nj = conjuncts_of(ej, &cj);
            if (ni != nj) continue;
            Expr* single_i[1] = { ei }; Expr* single_j[1] = { ej };
            if (!ci) ci = single_i;
            if (!cj) cj = single_j;
            /* find the unmatched literal of each side */
            int ui = -1, uj = -1; bool bad = false;
            for (size_t p = 0; p < ni && !bad; p++) {
                bool found = false;
                for (size_t q = 0; q < nj; q++) if (expr_eq(ci[p], cj[q])) { found = true; break; }
                if (!found) { if (ui >= 0) bad = true; else ui = (int)p; }
            }
            for (size_t q = 0; q < nj && !bad; q++) {
                bool found = false;
                for (size_t p = 0; p < ni; p++) if (expr_eq(ci[p], cj[q])) { found = true; break; }
                if (!found) { if (uj >= 0) bad = true; else uj = (int)q; }
            }
            if (bad || ui < 0 || uj < 0) continue;
            Expr* ng = lit_neg(ci[ui]);
            if (!ng) continue;
            Expr* ngv = ev(ng);
            bool comp = expr_eq(ngv, cj[uj]);
            expr_free(ngv);
            if (!comp) continue;
            /* merged: the common literals */
            Expr** keep = malloc((ni ? ni : 1) * sizeof(Expr*));
            size_t w = 0;
            for (size_t p = 0; p < ni; p++) if ((int)p != ui) keep[w++] = cp(ci[p]);
            Expr* merged = w == 0 ? ms("True") : ev(fn("And", keep, w));
            if (w == 0) free(keep); else free(keep);
            Expr** rest = malloc(argc(cur) * sizeof(Expr*));
            size_t r = 0;
            for (size_t p = 0; p < argc(cur); p++) if (p != i && p != j) rest[r++] = cp(arg(cur, p));
            rest[r++] = merged;
            Expr* nx = ev(fn("Or", rest, r));
            free(rest);
            expr_free(cur);
            Expr* again = canon_resolve(nx);
            expr_free(nx);
            return again;
        }
    }
    return cur;
}

/* And[..., x != c, ...] drops x != c when the rest already fails at x = c. */
static Expr* canon_drop_redundant(Expr* e) {
    if (!e || e->type != EXPR_FUNCTION) return e ? cp(e) : NULL;
    size_t n = argc(e);
    Expr** a = malloc((n ? n : 1) * sizeof(Expr*));
    for (size_t i = 0; i < n; i++) a[i] = canon_drop_redundant(arg(e, i));
    Expr* cur = ev(expr_new_function(cp(e->data.function.head), a, n));
    free(a);
    if (!hd(cur, "And")) return cur;
    for (size_t i = 0; i < argc(cur); i++) {
        Expr* t = arg(cur, i);
        if (!(hd(t, "Unequal") && argc(t) == 2 && arg(t, 0)->type == EXPR_SYMBOL)) continue;
        Expr** rest = malloc(argc(cur) * sizeof(Expr*));
        size_t r = 0;
        for (size_t p = 0; p < argc(cur); p++) if (p != i) rest[r++] = cp(arg(cur, p));
        Expr* rs = ev(fn("And", rest, r));
        free(rest);
        Expr* at = ev(fn2("ReplaceAll", cp(rs), fn2("Rule", cp(arg(t, 0)), cp(arg(t, 1)))));
        if (is_false(at)) {
            expr_free(at); expr_free(cur);
            Expr* out = canon_drop_redundant(rs);
            expr_free(rs);
            return out;
        }
        expr_free(at); expr_free(rs);
    }
    return cur;
}

static bool has_head(const Expr* e, const char* h) {
    if (!e || e->type != EXPR_FUNCTION) return false;
    if (hd(e, h)) return true;
    for (size_t i = 0; i < argc(e); i++) if (has_head(arg(e, i), h)) return true;
    if (has_head(e->data.function.head, h)) return true;
    return false;
}

/* Are all parameters of c real under the assumptions? */
static bool params_real(Expr* c, Expr* as) {
    if (!as) return false;
    Expr** v = NULL; size_t n = 0, cap = 0;
    collect_vars(c, &v, &n, &cap);
    bool ok = n > 0;
    for (size_t i = 0; i < n && ok; i++)
        ok = truthy(ev(fn2("Refine", fn2("Element", cp(v[i]), ms("Reals")), cp(as))));
    free(v);
    return ok;
}

/* Re / Im parts of real parameters disappear; then a condition in Re[..] /
 * Im[..] parts is decided with each part read as a real variable (Reduce). */
static Expr* canon_reim(Expr* c) {
    if (!has_head(c, "Re") && !has_head(c, "Im")) return c;
    if (has_head(c, "Abs") || has_head(c, "Element") || has_head(c, "NotElement")) return c;
    /* collect the Re/Im atoms */
    Expr** at = NULL; size_t n = 0, cap = 0;
    struct { Expr* e; } stack[256]; size_t sp = 0;
    stack[sp++].e = c;
    while (sp) {
        Expr* e = stack[--sp].e;
        if (!e || e->type != EXPR_FUNCTION) continue;
        if ((hd(e, "Re") || hd(e, "Im")) && argc(e) == 1) {
            bool dup = false;
            for (size_t i = 0; i < n; i++) if (expr_eq(at[i], e)) dup = true;
            if (!dup) {
                if (n == cap) { cap = cap ? 2 * cap : 4; at = realloc(at, cap * sizeof(Expr*)); }
                at[n++] = e;
            }
            continue;
        }
        for (size_t i = 0; i < argc(e) && sp < 256; i++) stack[sp++].e = arg(e, i);
    }
    if (n == 0 || n > 6) { free(at); return c; }
    /* every other symbol must be absent (the condition is in the parts only) */
    Expr** fw = malloc(n * sizeof(Expr*));
    Expr** bw = malloc(n * sizeof(Expr*));
    Expr** vs = malloc(n * sizeof(Expr*));
    for (size_t i = 0; i < n; i++) {
        char nb[48];
        snprintf(nb, sizeof nb, "SumConvergence`Private`t$%u", (unsigned)i);
        fw[i] = fn2("Rule", cp(at[i]), ms(nb));
        bw[i] = fn2("Rule", ms(nb), cp(at[i]));
        vs[i] = ms(nb);
    }
    free(at);
    Expr* ct = ev(fn2("ReplaceAll", cp(c), fn("List", fw, n)));
    free(fw);                       /* the List adopted the elements, not the array */
    Expr** v = NULL; size_t nv = 0, capv = 0;
    collect_vars(ct, &v, &nv, &capv);
    bool only = nv <= n;
    free(v);
    Expr* out = NULL;
    if (only) {
        Expr* st = ev(fn1("Quiet", fn("Reduce", (Expr*[]){ cp(ct), fn("List", vs, n),
                                                           ms("Reals") }, 3)));
        free(vs);
        vs = NULL;
        if (st && !hd(st, "Reduce") && !has_head(st, "Root"))
            out = ev(fn2("ReplaceAll", st, fn("List", bw, n)));
        else {
            if (st) expr_free(st);
            for (size_t i = 0; i < n; i++) expr_free(bw[i]);
        }
        free(bw);
    } else {
        for (size_t i = 0; i < n; i++) { expr_free(bw[i]); expr_free(vs[i]); }
        free(bw); free(vs); vs = NULL;
    }
    if (vs) free(vs);
    expr_free(ct);
    if (!out) return c;
    expr_free(c);
    return out;
}

/* The bounds of an Inequality chain (or the conjuncts of an And) that the
 * assumptions imply, dropped one by one (atomic Refine questions only):
 * 0 < x < 1 under x > 0 is x < 1.  A new expression. */
static Expr* drop_implied(Expr* e, Expr* as) {
    if (hd(e, "Or")) {
        size_t n = argc(e);
        Expr** a = malloc(n * sizeof(Expr*));
        for (size_t i = 0; i < n; i++) a[i] = drop_implied(arg(e, i), as);
        Expr* r = ev(fn("Or", a, n));
        free(a);
        return r;
    }
    Expr** parts = NULL; size_t np = 0;
    bool chain = hd(e, "Inequality") && argc(e) == 5;
    if (chain) {
        parts = malloc(2 * sizeof(Expr*));
        parts[0] = fn2(arg(e, 1)->data.symbol.name, cp(arg(e, 0)), cp(arg(e, 2)));
        parts[1] = fn2(arg(e, 3)->data.symbol.name, cp(arg(e, 2)), cp(arg(e, 4)));
        np = 2;
    } else if (hd(e, "And")) {
        np = argc(e);
        parts = malloc(np * sizeof(Expr*));
        for (size_t i = 0; i < np; i++) parts[i] = cp(arg(e, i));
    } else {
        Expr* t = ev(fn2("Refine", cp(e), cp(as)));
        return t;
    }
    Expr** keep = malloc(np * sizeof(Expr*));
    size_t nk = 0;
    for (size_t i = 0; i < np; i++) {
        Expr* t = ev(fn2("Refine", cp(parts[i]), cp(as)));
        if (is_true(t)) { expr_free(t); expr_free(parts[i]); continue; }
        expr_free(t);
        keep[nk++] = parts[i];
    }
    free(parts);
    Expr* r;
    if (chain && nk == 2) { for (size_t i = 0; i < nk; i++) expr_free(keep[i]); r = cp(e); }
    else if (nk == 0) r = ms("True");
    else if (nk == 1) r = keep[0];
    else r = ev(fn("And", keep, nk));
    free(keep);
    return r;
}

/* ------------------------------------------------------------------ */
/*  Literal-level refinement under the assumptions                      */
/* ------------------------------------------------------------------ */

/* Does e mention a symbol that occurs in the assumptions? */
static bool mentions_any(const Expr* e, Expr** syms, size_t ns) {
    if (!e) return false;
    if (e->type == EXPR_SYMBOL) {
        for (size_t i = 0; i < ns; i++) if (expr_eq((Expr*)e, syms[i])) return true;
        return false;
    }
    if (e->type != EXPR_FUNCTION) return false;
    for (size_t i = 0; i < argc(e); i++) if (mentions_any(arg(e, i), syms, ns)) return true;
    return false;
}

static bool assumed_integer(Expr* v, Expr* as) {
    if (!as || v->type != EXPR_SYMBOL) return false;
    return truthy(ev(fn2("Refine", fn2("Element", cp(v), ms("Integers")), cp(as))));
}

/* One literal under the assumptions: atomic Refine (Refine decides atomic
 * relations well and compound conditions poorly), with two rewrites Refine
 * lacks:
 *   - integer strengthening: v < c with v an assumed integer is
 *     v <= Ceiling[c] - 1 (a < 1 under a > 0, a integer, is False);
 *   - parity: (-1)^u == 1 iff u/2 is an integer, and for an assumed integer k
 *     NotElement[k/2, Integers] is Element[(k - 1)/2, Integers] ("k odd").
 * Returns a new expression. */
static Expr* refine_literal(Expr* lit, Expr* as) {
    Expr* cur = cp(lit);
    /* parity of (-1)^u */
    if ((hd(cur, "Equal") || hd(cur, "Unequal")) && argc(cur) == 2 && is_int(arg(cur, 1), 1) &&
        hd(arg(cur, 0), "Power") && argc(arg(cur, 0)) == 2 && is_int(arg(arg(cur, 0), 0), -1)) {
        Expr* half = ev(fn2("Times", cp(arg(arg(cur, 0), 1)), ev(fn2("Rational", mi(1), mi(2)))));
        Expr* t = ev(fn2(hd(cur, "Equal") ? "Element" : "NotElement", half, ms("Integers")));
        expr_free(cur); cur = t;
    }
    Expr* r = ev(fn2("Refine", cp(cur), cp(as)));
    if (is_true(r) || is_false(r)) { expr_free(cur); return r; }
    expr_free(r);
    /* integer strengthening of a one-variable bound */
    static const char* rels[] = { "Less", "LessEqual", "Greater", "GreaterEqual" };
    for (int i = 0; i < 4; i++) {
        if (!(hd(cur, rels[i]) && argc(cur) == 2)) continue;
        Expr* v = arg(cur, 0); Expr* c = arg(cur, 1);
        if (!(v->type == EXPR_SYMBOL && truthy(ev(fn1("NumericQ", cp(c)))) && assumed_integer(v, as))) break;
        Expr* t = NULL;
        if (i == 0) t = fn2("LessEqual", cp(v), fn2("Plus", fn1("Ceiling", cp(c)), mi(-1)));
        else if (i == 1) t = fn2("LessEqual", cp(v), fn1("Floor", cp(c)));
        else if (i == 2) t = fn2("GreaterEqual", cp(v), fn2("Plus", fn1("Floor", cp(c)), mi(1)));
        else t = fn2("GreaterEqual", cp(v), fn1("Ceiling", cp(c)));
        Expr* te = ev(t);
        Expr* r2 = ev(fn2("Refine", cp(te), cp(as)));
        expr_free(te);
        if (is_true(r2) || is_false(r2)) { expr_free(cur); return r2; }
        expr_free(r2);
        break;
    }
    /* "k odd" for an assumed integer k */
    if (hd(cur, "NotElement") && argc(cur) == 2 && is_sym(arg(cur, 1), "Integers")) {
        Expr* u2 = ev(fn2("Times", cp(arg(cur, 0)), mi(2)));
        if (u2->type == EXPR_SYMBOL && assumed_integer(u2, as)) {
            Expr* t = ev(fn2("Element", fn2("Times", fn2("Plus", cp(u2), mi(-1)),
                                                ev(fn2("Rational", mi(1), mi(2)))), ms("Integers")));
            expr_free(u2); expr_free(cur);
            return t;
        }
        expr_free(u2);
    }
    return cur;
}

static Expr* refine_literals_rec(Expr* e, Expr* as, Expr** syms, size_t ns) {
    if (!e || e->type != EXPR_FUNCTION) return e ? cp(e) : NULL;
    if (hd(e, "And") || hd(e, "Or") || hd(e, "Not")) {
        size_t n = argc(e);
        Expr** a = malloc((n ? n : 1) * sizeof(Expr*));
        for (size_t i = 0; i < n; i++) a[i] = refine_literals_rec(arg(e, i), as, syms, ns);
        Expr* r = ev(expr_new_function(cp(e->data.function.head), a, n));
        free(a);
        return r;
    }
    if (!mentions_any(e, syms, ns)) return cp(e);
    return refine_literal(e, as);
}

/* Every literal of c refined under as (consumes c). */
static Expr* refine_literals(Expr* c, Expr* as) {
    if (!c || !as || is_true(c) || is_false(c)) return c;
    Expr** v = NULL; size_t n = 0, cap = 0;
    collect_vars(as, &v, &n, &cap);
    if (n == 0) { free(v); return c; }
    Expr* r = refine_literals_rec(c, as, v, n);
    free(v);
    expr_free(c);
    return r;
}

Expr* sum_conv_refine_literal(Expr* lit, Expr* as) {
    if (!as || !lit) return lit ? cp(lit) : NULL;
    if (is_true(lit) || is_false(lit)) return cp(lit);
    Expr** v = NULL; size_t n = 0, cap = 0;
    collect_vars(as, &v, &n, &cap);
    Expr* r = n && mentions_any(lit, v, n) ? refine_literal(lit, as) : cp(lit);
    free(v);
    return r;
}

Expr* sum_conv_canonical(Expr* c, Expr* as) {
    if (!c) return NULL;
    if (is_true(c) || is_false(c)) return c;
    c = refine_literals(c, as);
    if (is_true(c) || is_false(c)) return c;
    Expr* t = canon_atoms(c); expr_free(c); c = t;
    c = refine_literals(c, as);
    t = canon_resolve(c); expr_free(c); c = t;
    t = canon_disk(c); expr_free(c); c = t;
    if (as) {
        Expr* r = ev(fn2("Refine", cp(c), cp(as)));
        if (r) { expr_free(c); c = r; }
        if (params_real(c, as)) {
            Expr** v = NULL; size_t n = 0, cap = 0;
            collect_vars(c, &v, &n, &cap);
            Expr** vv = malloc((n ? n : 1) * sizeof(Expr*));
            for (size_t i = 0; i < n; i++) vv[i] = cp(v[i]);
            free(v);
            Expr* red = ev(fn1("Quiet", fn("Reduce", (Expr*[]){ fn2("And", cp(c), cp(as)),
                                                                fn("List", vv, n), ms("Reals") }, 3)));
            free(vv);
            if (red && !hd(red, "Reduce")) {
                Expr* rr = drop_implied(red, as);
                expr_free(red);
                expr_free(c); c = rr;
            } else if (red) expr_free(red);
        }
    }
    {
        Expr* before = cp(c);
        Expr* after = canon_reim(c);
        Expr* l0 = ev(fn1("LeafCount", cp(before)));
        Expr* l1 = ev(fn1("LeafCount", cp(after)));
        bool keep_new = l0->type == EXPR_INTEGER && l1->type == EXPR_INTEGER &&
                        l1->data.integer <= l0->data.integer;
        expr_free(l0); expr_free(l1);
        if (keep_new) { expr_free(before); c = after; }
        else { expr_free(after); c = before; }
    }
    t = canon_atoms(c); expr_free(c); c = t;
    c = refine_literals(c, as);
    t = canon_resolve(c); expr_free(c); c = t;
    t = canon_disk(c); expr_free(c); c = t;
    t = canon_drop_redundant(c); expr_free(c); c = t;
    return c;
}

/* ------------------------------------------------------------------ */
/*  Eventual normaliser                                                 */
/* ------------------------------------------------------------------ */

/* The eventual sign of a real g at k -> Infinity: +1, -1, or 0 (undecided or
 * tending to 0).  Limit under a time budget. */
static int eventual_sign_once(Expr* g, Expr* k, bool* zero);

/* g -> 0: the sign of k^m g for the first m (1..8) at which the limit is
 * not 0 (algebraic decay; the sign of g is that of k^m g). */
static int eventual_sign(Expr* g, Expr* k) {
    bool zero = false;
    int s = eventual_sign_once(g, k, &zero);
    for (int m = 1; s == 0 && zero && m <= 8; m++) {
        Expr* gm = ev(fn2("Times", cp(g), fn2("Power", cp(k), mi(m))));
        zero = false;
        s = eventual_sign_once(gm, k, &zero);
        expr_free(gm);
    }
    return s;
}

static int eventual_sign_once(Expr* g, Expr* k, bool* zero) {
    Expr* rule = fn2("Rule", cp(k), ms("Infinity"));
    Expr* call = fn("Internal`CPUTimeConstrained",
                    (Expr*[]){ fn2("Limit", cp(g), rule), mi(2), ms("Indeterminate") }, 3);
    Expr* L = ev(fn1("Quiet", call));
    int s = 0;
    if (is_sym(L, "Infinity")) s = 1;
    else if (hd(L, "DirectedInfinity") && argc(L) == 1 && is_int(arg(L, 0), -1)) s = -1;
    else if (hd(L, "Times") && argc(L) == 2 && is_int(arg(L, 0), -1) && is_sym(arg(L, 1), "Infinity")) s = -1;
    else if (L && truthy(ev(fn1("NumericQ", cp(L))))) {
        if (truthy(ev(fn2("Greater", cp(L), mi(0))))) s = 1;
        else if (truthy(ev(fn2("Less", cp(L), mi(0))))) s = -1;
        else if (is_int(L, 0)) *zero = true;
    }
    if (L) expr_free(L);
    return s;
}

Expr* sum_conv_add_zero_set(Expr* cond, Expr* f, Expr* k) {
    if (!cond || is_true(cond)) return cond;
    Expr* zs = sum_scale_zero_set(f, k);
    if (!zs) return cond;
    size_t nz = hd(zs, "Or") ? argc(zs) : 1;
    Expr* keep = NULL;
    for (size_t i = 0; i < nz; i++) {
        Expr* z = hd(zs, "Or") ? arg(zs, i) : zs;
        /* after a case split has substituted the parameter the disjunct may
         * already be True / False */
        if (is_false(z)) continue;
        if (!(hd(z, "Equal") && argc(z) == 2)) {
            keep = keep ? ev(fn2("Or", keep, cp(z))) : cp(z);
            continue;
        }
        /* x == 0 only when the condition does not already hold there */
        Expr* at = ev(fn2("ReplaceAll", cp(cond), fn2("Rule", cp(arg(z, 0)), cp(arg(z, 1)))));
        bool implied = is_true(at);
        expr_free(at);
        if (!implied) keep = keep ? ev(fn2("Or", keep, cp(z))) : cp(z);
    }
    expr_free(zs);
    return keep ? b_or(cond, keep) : cond;
}

bool sum_conv_smooth_decreasing(Expr* f, Expr* k, Expr* as) {
    if (!f || !k || k->type != EXPR_SYMBOL) return false;
    SumScale s; sum_scale_init(&s);
    Expr* split = NULL;
    bool ok = sum_scale_read(f, k, as, &s, &split) && !s.zero && !s.rough;
    if (split) expr_free(split);
    if (ok) {
        Expr *dec = NULL, *absn = NULL;
        scale_decay_abs(&s, &dec, &absn, as);
        if (absn) expr_free(absn);
        if (dec && as && !is_true(dec)) { Expr* t = ev(fn2("Refine", dec, cp(as))); dec = t; }
        ok = dec && is_true(dec);
        if (dec) expr_free(dec);
    }
    sum_scale_clear(&s);
    return ok;
}

bool sum_conv_record_conditions(Expr* f, Expr* k, Expr* as, Expr** decay, Expr** absn,
                                bool* rough) {
    *decay = NULL; *absn = NULL;
    if (rough) *rough = false;
    if (!f || !k || k->type != EXPR_SYMBOL) return false;
    SumScale s; sum_scale_init(&s);
    Expr* split = NULL;
    bool ok = sum_scale_read(f, k, as, &s, &split) && !s.zero;
    if (split) expr_free(split);
    if (ok) {
        scale_decay_abs(&s, decay, absn, as);
        if (as) {
            if (*decay && !is_true(*decay)) { Expr* t = ev(fn2("Refine", *decay, cp(as))); *decay = t; }
            if (*absn && !is_true(*absn)) { Expr* t = ev(fn2("Refine", *absn, cp(as))); *absn = t; }
        }
        if (rough) *rough = s.rough;
    }
    sum_scale_clear(&s);
    return ok;
}

/* A factor of f with bounded partial sums, for Dirichlet's test: returns the
 * remaining amplitude (owned) and the condition under which the factor's
 * partial sums are bounded (*osc_ok, owned), or NULL.  Recognised: a
 * Sin / Cos[a k + b] factor (bounded partial sums iff a is real and a / (2 Pi)
 * is not an integer -- at a in Pi Z odd it is (-1)^k Sin|Cos[b], still
 * bounded, so the condition is a/Pi odd or a/(2 Pi) not integer, i.e. a/(2 Pi)
 * not an integer), and a zero-mean periodic factor in Mod[linear, q] / (-1)^k
 * atoms (mean taken over one period). */
static Expr* dirichlet_split(Expr* f, Expr* k, Expr* as, Expr** osc_ok) {
    *osc_ok = NULL;
    size_t nf = hd(f, "Times") ? argc(f) : 1;
    for (size_t i = 0; i < nf; i++) {
        Expr* g = hd(f, "Times") ? arg(f, i) : f;
        if (!((hd(g, "Sin") || hd(g, "Cos")) && argc(g) == 1)) continue;
        Expr* u = arg(g, 0);
        Expr* pq = ev(fn2("PolynomialQ", cp(u), cp(k)));
        Expr* dg = ev(fn2("Exponent", cp(u), cp(k)));
        bool lin = truthy(pq) && is_int(dg, 1);
        expr_free(dg);
        if (!lin) continue;
        Expr* a = ev(fn(("Coefficient"), (Expr*[]){ ev(fn1("Expand", cp(u))), cp(k), mi(1) }, 3));
        Expr* imA = ev(fn1("Im", cp(a)));
        if (as) { Expr* t = ev(fn2("Refine", imA, cp(as))); imA = t; }
        Expr* q = ev(fn2("Times", cp(a), fn2("Power", fn2("Times", mi(2), ms("Pi")), mi(-1))));
        *osc_ok = ev(fn2("And", fn2("Equal", imA, mi(0)), fn2("NotElement", q, ms("Integers"))));
        expr_free(a);
        size_t m = nf - 1;
        Expr** rest = malloc((m ? m : 1) * sizeof(Expr*));
        size_t w = 0;
        for (size_t j = 0; j < nf; j++) if (j != i) rest[w++] = cp(arg(f, j));
        Expr* R = m == 0 ? mi(1) : ev(fn("Times", rest, m));
        free(rest);
        return R;
    }
    /* zero-mean periodic factors: the product P of the factors in Mod / (-1)^k */
    Expr* P = mi(1); Expr* A = mi(1);
    int64_t period = 1;
    bool any = false, bad = false;
    for (size_t i = 0; i < nf && !bad; i++) {
        Expr* g = hd(f, "Times") ? arg(f, i) : f;
        bool per = false;
        if (has_head(g, "Mod") || (hd(g, "Power") && argc(g) == 2 && is_int(arg(g, 0), -1))) {
            /* period: q of Mod[., q] (numeric integer), 2 for (-1)^(..) */
            per = true;
            Expr* st[64]; size_t sp = 0; st[sp++] = g;
            while (sp && !bad) {
                Expr* e = st[--sp];
                if (!e || e->type != EXPR_FUNCTION) continue;
                if (hd(e, "Mod") && argc(e) == 2) {
                    if (arg(e, 1)->type != EXPR_INTEGER || arg(e, 1)->data.integer <= 0 ||
                        arg(e, 1)->data.integer > 64) { bad = true; break; }
                    int64_t q = arg(e, 1)->data.integer, a = period, b = q;
                    while (b) { int64_t t = a % b; a = b; b = t; }
                    period = period / a * q;
                }
                if (hd(e, "Power") && argc(e) == 2 && is_int(arg(e, 0), -1)) {
                    int64_t a = period, b = 2;
                    while (b) { int64_t t = a % b; a = b; b = t; }
                    period = period / a * 2;
                }
                for (size_t j = 0; j < argc(e) && sp < 64; j++) st[sp++] = arg(e, j);
            }
        }
        if (per) { any = true; P = ev(fn2("Times", P, cp(g))); }
        else A = ev(fn2("Times", A, cp(g)));
    }
    /* P depends on k only through the periodic atoms: the exact periodicity
     * check below; its mean over one period must be 0 */
    if (!any || bad || period > 256) { expr_free(P); expr_free(A); return NULL; }
    Expr* tot = mi(0);
    for (int64_t r = 1; r <= period; r++) {
        Expr* v = ev(fn2("ReplaceAll", cp(P), fn2("Rule", cp(k), mi(r))));
        if (!truthy(ev(fn1("NumericQ", cp(v))))) { expr_free(v); bad = true; break; }
        tot = ev(fn2("Plus", tot, v));
    }
    /* periodicity: P(k + period) == P(k) at the sampled residues */
    for (int64_t r = 1; r <= period && !bad; r++) {
        Expr* a1 = ev(fn2("ReplaceAll", cp(P), fn2("Rule", cp(k), mi(r))));
        Expr* a2 = ev(fn2("ReplaceAll", cp(P), fn2("Rule", cp(k), mi(r + period))));
        bad = !expr_eq(a1, a2);
        expr_free(a1); expr_free(a2);
    }
    bool zero = !bad && is_int(tot, 0);
    expr_free(tot); expr_free(P);
    if (!zero) { expr_free(A); return NULL; }
    *osc_ok = ms("True");
    return A;
}

Expr* sum_conv_dirichlet_region(Expr* f, Expr* k, Expr* as) {
    if (!f || !k || k->type != EXPR_SYMBOL) return NULL;
    unsigned long fired = mth_msg_fired_count();
    mth_msg_suppress_push();
    Expr* region = NULL;
    /* (a) the record's own unimodular base: F = 0, no level above k,
     *     |G| = 1, G != 1, amplitude -> 0 */
    {
        SumScale s; sum_scale_init(&s);
        Expr* split = NULL;
        bool ok = sum_scale_read(f, k, as, &s, &split) && !s.zero && !s.rough && is_int(s.F, 0);
        if (split) expr_free(split);
        for (int i = 0; ok && i < s.npw; i++)
            if (truthy(ev(fn2("Greater", cp(s.pe[i]), mi(1))))) ok = false;
        if (ok && !(s.G->type == EXPR_INTEGER && s.G->data.integer > 0)) {
            Expr* G = cp(s.G);
            expr_free(s.G); s.G = mi(1);
            Expr *dec = NULL, *absn = NULL;
            scale_decay_abs(&s, &dec, &absn, as);
            if (absn) expr_free(absn);
            region = b_and(b_and(rel("Equal", ev(fn1("Abs", cp(G))), mi(1)),
                                 rel("Unequal", cp(G), mi(1))), dec);
            expr_free(G);
            if (region && is_false(region)) { expr_free(region); region = NULL; }
        }
        sum_scale_clear(&s);
    }
    /* (b) a sinusoid or zero-mean periodic factor times a smooth amplitude */
    if (!region) {
        Expr* osc = NULL;
        Expr* A = dirichlet_split(f, k, as, &osc);
        if (A) {
            Expr *dec = NULL, *absn = NULL;
            bool rough = false;
            bool ok = sum_conv_record_conditions(A, k, as, &dec, &absn, &rough) && !rough;
            /* the amplitude must not oscillate itself: positive real base */
            if (absn) expr_free(absn);
            if (ok) region = b_and(osc, dec);
            else { if (osc) expr_free(osc); if (dec) expr_free(dec); }
            osc = NULL;
            expr_free(A);
        }
        if (osc) expr_free(osc);
    }
    if (region) region = sum_conv_canonical(region, as);
    mth_msg_suppress_pop();
    mth_msg_fired_restore(fired);
    return region;
}

int sum_conv_eventual_sign(Expr* g, Expr* k) {
    if (!g || !k || k->type != EXPR_SYMBOL) return 0;
    unsigned long fired = mth_msg_fired_count();
    mth_msg_suppress_push();
    int s = eventual_sign(g, k);
    mth_msg_suppress_pop();
    mth_msg_fired_restore(fired);
    return s;
}

/* The eventual truth of a relation in k: +1 True, -1 False, 0 undecided. */
static int eventual_truth(Expr* c, Expr* k) {
    if (is_true(c)) return 1;
    if (is_false(c)) return -1;
    if ((hd(c, "Less") || hd(c, "LessEqual") || hd(c, "Greater") || hd(c, "GreaterEqual")) &&
        argc(c) == 2) {
        Expr* g = ev(fn2("Plus", cp(arg(c, 0)), fn2("Times", mi(-1), cp(arg(c, 1)))));
        int s = eventual_sign(g, k);
        expr_free(g);
        if (s == 0) return 0;
        bool gt = hd(c, "Greater") || hd(c, "GreaterEqual");
        return (s > 0) == gt ? 1 : -1;
    }
    if (hd(c, "And") || hd(c, "Or")) {
        bool isand = hd(c, "And");
        int acc = isand ? 1 : -1;
        for (size_t i = 0; i < argc(c); i++) {
            int t = eventual_truth(arg(c, i), k);
            if (t == 0) return 0;
            if (isand && t < 0) return -1;
            if (!isand && t > 0) return 1;
        }
        return acc;
    }
    if (hd(c, "Not") && argc(c) == 1) return -eventual_truth(arg(c, 0), k);
    return 0;
}

/* Replace UnitStep / Boole / Piecewise / Max / Min of expressions in k by
 * their eventual branch.  Returns a new expression, or NULL when some such
 * head could not be resolved.  *changed is set when anything was replaced. */
static Expr* eventual(Expr* e, Expr* k, bool* changed) {
    if (!e || e->type != EXPR_FUNCTION || sum_free_of(e, k)) return e ? cp(e) : NULL;
    if (hd(e, "UnitStep") || hd(e, "HeavisideTheta")) {
        int all = 1;
        for (size_t i = 0; i < argc(e) && all; i++) {
            int s = eventual_sign(arg(e, i), k);
            if (s == 0) return NULL;
            if (s < 0) all = 0;
        }
        *changed = true;
        return mi(all);
    }
    if (hd(e, "Boole") && argc(e) == 1) {
        int t = eventual_truth(arg(e, 0), k);
        if (t == 0) return NULL;
        *changed = true;
        return mi(t > 0 ? 1 : 0);
    }
    if (hd(e, "Piecewise") && argc(e) >= 1 && hd(arg(e, 0), "List")) {
        Expr* cases = arg(e, 0);
        for (size_t i = 0; i < argc(cases); i++) {
            Expr* pc = arg(cases, i);
            if (!hd(pc, "List") || argc(pc) != 2) return NULL;
            int t = eventual_truth(arg(pc, 1), k);
            if (t == 0) return NULL;
            if (t > 0) { *changed = true; return eventual(arg(pc, 0), k, changed); }
        }
        *changed = true;
        return argc(e) >= 2 ? eventual(arg(e, 1), k, changed) : mi(0);
    }
    if ((hd(e, "Max") || hd(e, "Min")) && argc(e) >= 1) {
        bool mx = hd(e, "Max");
        size_t best = 0;
        for (size_t i = 1; i < argc(e); i++) {
            Expr* g = ev(fn2("Plus", cp(arg(e, i)), fn2("Times", mi(-1), cp(arg(e, best)))));
            int s = eventual_sign(g, k);
            expr_free(g);
            if (s == 0) return NULL;
            if ((s > 0) == mx) best = i;
        }
        *changed = true;
        return eventual(arg(e, best), k, changed);
    }
    size_t n = argc(e);
    Expr** a = malloc((n ? n : 1) * sizeof(Expr*));
    for (size_t i = 0; i < n; i++) {
        a[i] = eventual(arg(e, i), k, changed);
        if (!a[i]) { for (size_t j = 0; j < i; j++) expr_free(a[j]); free(a); return NULL; }
    }
    Expr* r = expr_new_function(cp(e->data.function.head), a, n);
    free(a);
    return r;
}

/* ------------------------------------------------------------------ */
/*  The engine                                                          */
/* ------------------------------------------------------------------ */

#define SC_MAX_DEPTH 4

static Expr* engine(Expr* f, Expr* k, Expr* as, int depth);

/* The parameters of an expression (owned List). */
static Expr* variables_of(Expr* e) { return ev(fn1("Variables", cp(e))); }

/* Case split on a leading coefficient L: (L != 0 && generic) || per
 * solution of L == 0 (sol && the specialised term's condition). */
static Expr* do_split(Expr* f, Expr* k, Expr* as, Expr* L, int depth) {
    Expr* vars = variables_of(L);
    if (!hd(vars, "List") || argc(vars) == 0) { expr_free(vars); return NULL; }
    Expr* sol = ev(fn1("Quiet", fn2("Solve", fn2("Equal", cp(L), mi(0)), vars)));
    if (!hd(sol, "List") || argc(sol) == 0 || argc(sol) > 6) { expr_free(sol); return NULL; }
    Expr* nz = fn2("Unequal", cp(L), mi(0));
    Expr* as2 = as ? ev(fn2("And", cp(as), cp(nz))) : ev(cp(nz));
    Expr* cg = engine(f, k, as2, depth + 1);
    expr_free(as2);
    if (!cg) { expr_free(sol); expr_free(nz); return NULL; }
    Expr* res = b_and(ev(nz), cp(cg));
    bool same = true;
    for (size_t i = 0; i < argc(sol) && res; i++) {
        Expr* rl = arg(sol, i);
        if (!hd(rl, "List")) { expr_free(res); res = NULL; break; }
        Expr* fd = ev(fn2("ReplaceAll", cp(f), cp(rl)));
        Expr* cd = engine(fd, k, as, depth + 1);
        expr_free(fd);
        if (!cd) { expr_free(res); res = NULL; break; }
        Expr* cgs = ev(fn2("ReplaceAll", cp(cg), cp(rl)));
        if (!((is_true(cd) && is_true(cgs)) || (is_false(cd) && is_false(cgs)) ||
              expr_eq(cd, cg)))
            same = false;
        expr_free(cgs);
        /* the solution as equations */
        size_t m = argc(rl);
        Expr** eqs = malloc((m ? m : 1) * sizeof(Expr*));
        for (size_t j = 0; j < m; j++)
            eqs[j] = fn2("Equal", cp(arg(arg(rl, j), 0)), cp(arg(arg(rl, j), 1)));
        Expr* pin = ev(fn("And", eqs, m));
        free(eqs);
        res = b_or(res, b_and(pin, cd));
    }
    expr_free(sol);
    if (res && same) { expr_free(res); return cg; }
    expr_free(cg);
    return res;
}

/* Try a reader; returns 1 with *out set (maybe NULL = undecided record), 0
 * when the reader does not apply, or the split result through *out with 1. */
static int try_record(Expr* f, Expr* k, Expr* as, int depth, bool hyper, Expr** out) {
    SumScale s;
    sum_scale_init(&s);
    Expr* split = NULL;
    bool ok = hyper ? sum_scale_hypergeometric(f, k, as, &s, &split)
                    : sum_scale_read(f, k, as, &s, &split);
    if (ok) {
        *out = sum_scale_condition(&s, as);
        sum_scale_clear(&s);
        if (split) expr_free(split);
        /* a terminating hypergeometric series converges: the parameter values
         * that make the ratio's numerator vanish at an integer */
        if (*out && hyper && !is_true(*out)) {
            Expr* term = sum_scale_termination(f, k);
            if (term) *out = b_or(*out, term);
            *out = sum_conv_add_zero_set(*out, f, k);
        }
        return *out ? 1 : 0;
    }
    sum_scale_clear(&s);
    if (split) {
        *out = depth < SC_MAX_DEPTH ? do_split(f, k, as, split, depth) : NULL;
        expr_free(split);
        return *out ? 1 : 0;
    }
    return 0;
}

/* The sinusoid rule: f = Sin|Cos[a k + b] R(k), R readable with a positive
 * real base.  For a/Pi not an integer the two exponentials E^(+-i a k) have
 * distinct bases and the series converges iff both halves do; for a real
 * that is |R| -> 0 (Dirichlet), for Im a != 0 the larger modulus
 * |G_R| E^|Im a| must give absolute convergence.  At a in Pi Z the factor is
 * (+-1)^k times Sin|Cos[b]. */
static Expr* sinusoid(Expr* f, Expr* k, Expr* as, int depth, bool* applies) {
    *applies = false;
    Expr* trig = NULL;
    size_t nf = hd(f, "Times") ? argc(f) : 1;
    size_t at = 0;
    for (size_t i = 0; i < nf; i++) {
        Expr* g = hd(f, "Times") ? arg(f, i) : f;
        if ((hd(g, "Sin") || hd(g, "Cos")) && argc(g) == 1 && !sum_free_of(g, k)) {
            if (trig) return NULL;                    /* two sinusoids */
            trig = g; at = i;
        }
    }
    if (!trig) return NULL;
    Expr* u = arg(trig, 0);
    Expr* pq = ev(fn2("PolynomialQ", cp(u), cp(k)));
    Expr* dg = ev(fn2("Exponent", cp(u), cp(k)));
    bool lin = truthy(pq) && is_int(dg, 1);
    expr_free(dg);
    if (!lin) return NULL;
    Expr* ex = ev(fn1("Expand", cp(u)));
    Expr* a = ev(fn(("Coefficient"), (Expr*[]){ cp(ex), cp(k), mi(1) }, 3));
    Expr* b = ev(fn(("Coefficient"), (Expr*[]){ ex, cp(k), mi(0) }, 3));
    /* R = f / trig */
    Expr* R;
    if (hd(f, "Times")) {
        size_t m = nf - 1;
        Expr** fs = malloc((m ? m : 1) * sizeof(Expr*));
        size_t w = 0;
        for (size_t i = 0; i < nf; i++) if (i != at) fs[w++] = cp(arg(f, i));
        R = ev(fn("Times", fs, m));
        free(fs);
    } else R = mi(1);
    Expr* hname = ms(hd(trig, "Sin") ? "Sin" : "Cos");
    *applies = true;
    Expr* result = NULL;
    Expr* api = ev(fn2("Times", cp(a), fn2("Power", ms("Pi"), mi(-1))));
    if (api->type == EXPR_INTEGER) {
        /* (-1)^(api k) trig(b) */
        Expr* tb = ev(expr_new_function(cp(hname), (Expr*[]){ cp(b) }, 1));
        if (is_int(tb, 0)) result = ms("True");
        else {
            Expr* sgn = ev(fn2("Power", mi(-1), fn2("Times", cp(api), cp(k))));
            Expr* g = ev(fn2("Times", cp(R), sgn));
            result = engine(g, k, as, depth + 1);
            expr_free(g);
        }
        expr_free(tb);
    } else {
        SumScale s; sum_scale_init(&s);
        Expr* split = NULL;
        bool okR = sum_scale_read(R, k, as, &s, &split);
        if (split) expr_free(split);
        bool posG = okR && truthy(ev(fn2("Greater", cp(s.G), mi(0))));
        if (okR && posG) {
            Expr *dec = NULL, *absn = NULL;
            scale_decay_abs(&s, &dec, &absn, as);
            if (s.rough) { /* comparison only */
                Expr* t = leaf_abs_or_term(cp(absn), cp(dec)); expr_free(dec); dec = t;
            }
            Expr* imA = ev(fn1("Im", cp(a)));
            if (as) { Expr* t = ev(fn2("Refine", imA, cp(as))); imA = t; }
            bool real = is_int(imA, 0);
            bool numeric = truthy(ev(fn1("NumericQ", cp(a))));
            /* complex frequency: the larger modulus |G_R| E^|Im a| */
            Expr* cx = NULL;
            if (!real) {
                SumScale s2; sum_scale_init(&s2);
                Expr* sp2 = NULL;
                sum_scale_read(R, k, as, &s2, &sp2);
                if (sp2) expr_free(sp2);
                /* the larger modulus M = |G_R| E^|Im a| > |G_R|: when
                 * |G_R| >= 1 is numeric, M > 1 strictly and only that
                 * matters at the k level -- any base above 1 stands for it */
                Expr* agr = ev(fn1("Abs", cp(s2.G)));
                bool big = truthy(ev(fn1("NumericQ", cp(agr)))) &&
                           truthy(ev(fn2("GreaterEqual", cp(agr), mi(1))));
                expr_free(agr);
                if (big) { expr_free(s2.G); s2.G = mi(2); }
                else s2.G = ev(fn2("Times", s2.G, fn2("Power", ms("E"), fn1("Abs", cp(imA)))));
                Expr *d2 = NULL, *a2 = NULL;
                scale_decay_abs(&s2, &d2, &a2, as);
                /* canonicalised under the caller's assumptions only: the
                 * guard Im[a] != 0 is applied by the conjunction below (an
                 * assumption on an Im part is not a safe Refine context --
                 * tasks/refine_reim_parts_soundness.patch) */
                d2 = sum_conv_canonical(d2, as);
                a2 = sum_conv_canonical(a2, as);
                cx = leaf_abs_or_term(a2, d2);
                sum_scale_clear(&s2);
            }
            if (numeric) {
                result = real ? (dec ? cp(dec) : NULL) : (cx ? cp(cx) : NULL);
            } else {
                /* symbolic frequency: real non-multiple of Pi, the two
                 * multiples-of-Pi classes, and the complex case */
                Expr* t0 = ev(expr_new_function(cp(hname), (Expr*[]){ cp(b) }, 1));
                Expr* z0 = rel("Equal", t0, mi(0));
                Expr* y0 = b_or(cp(z0), engine(R, k, as, depth + 1));
                Expr* alt = ev(fn2("Times", cp(R), fn2("Power", mi(-1), cp(k))));
                Expr* t1 = ev(expr_new_function(cp(hname), (Expr*[]){ cp(b) }, 1));
                Expr* z1 = rel("Equal", t1, mi(0));
                Expr* y1 = b_or(z1, engine(alt, k, as, depth + 1));
                expr_free(alt); expr_free(z0);
                Expr* imz = rel("Equal", cp(imA), mi(0));
                Expr* imnz = rel("Unequal", cp(imA), mi(0));
                Expr* cplx = b_and(imnz, cx ? cp(cx) : NULL);
                bool cx_false = !cx || is_false(cx);
                if (y0 && y1 && dec && is_true(dec) && cx && is_false(cx) &&
                    (is_true(y0) != is_true(y1)) && (is_false(y0) || is_false(y1))) {
                    /* |R| -> 0, exactly one class of Pi Z fails: a real a
                     * outside that class (Cos[a k]/k: a not in 2 Pi Z) */
                    Expr* q = is_false(y0)
                        ? ev(fn2("Times", cp(api), ev(fn2("Rational", mi(1), mi(2)))))
                        : ev(fn2("Times", fn2("Plus", cp(api), mi(-1)), ev(fn2("Rational", mi(1), mi(2)))));
                    result = b_and(cp(imz), ev(fn2("NotElement", q, ms("Integers"))));
                    if (cplx) expr_free(cplx);
                    cplx = NULL;
                } else if (y0 && y1 && dec && is_true(y0) && is_true(y1)) {
                    /* every real a works where |R| -> 0 or a in Pi Z */
                    Expr* inz = fn2("Element", cp(api), ms("Integers"));
                    Expr* realpart = is_true(dec) ? cp(imz)
                                     : b_and(cp(imz), b_or(cp(dec), ev(inz)));
                    if (!is_true(dec)) {} else expr_free(inz);
                    result = b_or(realpart, cplx);
                    cplx = NULL;
                    (void)cx_false;
                } else {
                    Expr* notpi = fn2("NotElement", cp(api), ms("Integers"));
                    Expr* r1 = b_and(b_and(cp(imz), ev(notpi)), dec ? cp(dec) : NULL);
                    Expr* half = ev(fn2("Times", cp(api), ev(fn2("Rational", mi(1), mi(2)))));
                    Expr* odd = ev(fn2("Times", fn2("Plus", cp(api), mi(-1)), ev(fn2("Rational", mi(1), mi(2)))));
                    Expr* r2 = b_and(ev(fn2("Element", half, ms("Integers"))), y0);
                    Expr* r3 = b_and(ev(fn2("Element", odd, ms("Integers"))), y1);
                    y0 = y1 = NULL;
                    result = b_or(b_or(r1, r2), b_or(r3, cplx));
                    cplx = NULL;
                }
                if (y0) expr_free(y0);
                if (y1) expr_free(y1);
                expr_free(imz);
                if (cplx) { /* consumed above in the first branch */ }
            }
            expr_free(imA);
            if (dec) expr_free(dec);
            if (absn) expr_free(absn);
            if (cx) expr_free(cx);
        }
        sum_scale_clear(&s);
    }
    expr_free(api); expr_free(hname);
    expr_free(a); expr_free(b); expr_free(R);
    return result;
}

static bool is_alg_sum(Expr* f) { return hd(f, "Plus"); }

static size_t count_sinusoids(Expr* e) {
    if (!e || e->type != EXPR_FUNCTION) return 0;
    if ((hd(e, "Sin") || hd(e, "Cos")) && argc(e) == 1) return 1;
    size_t c = 0;
    for (size_t i = 0; i < argc(e); i++) c += count_sinusoids(arg(e, i));
    return c;
}

/* A power or a product of sinusoids (Sin[k]^2, Sin[k] Sin[k + 1]): the
 * multiple-angle form separates a surviving mean value from the oscillation. */
static bool has_trig_power(Expr* e) {
    if (!e || e->type != EXPR_FUNCTION) return false;
    if (hd(e, "Power") && argc(e) == 2 && arg(e, 1)->type == EXPR_INTEGER &&
        (hd(arg(e, 0), "Sin") || hd(arg(e, 0), "Cos")))
        return true;
    if (hd(e, "Times") && count_sinusoids(e) >= 2) {
        size_t direct = 0;
        for (size_t i = 0; i < argc(e); i++)
            if ((hd(arg(e, i), "Sin") || hd(arg(e, i), "Cos")) && argc(arg(e, i)) == 1) direct++;
        if (direct >= 2) return true;
    }
    for (size_t i = 0; i < argc(e); i++) if (has_trig_power(arg(e, i))) return true;
    return false;
}

static Expr* engine(Expr* f, Expr* k, Expr* as, int depth) {
    if (depth > SC_MAX_DEPTH + 4) return NULL;
    if (sum_free_of(f, k)) {
        if (is_int(f, 0)) return ms("True");
        if (truthy(ev(fn1("NumericQ", cp(f))))) {
            bool z = truthy(ev(fn1("PossibleZeroQ", cp(f))));
            return ms(z ? "True" : "False");
        }
        return rel("Equal", cp(f), mi(0));
    }
    /* eventual branches of step functions */
    {
        bool changed = false;
        Expr* g = eventual(f, k, &changed);
        if (!g) return NULL;
        if (changed) {
            Expr* ge = ev(g);
            Expr* r = engine(ge, k, as, depth + 1);
            expr_free(ge);
            return r;
        }
        expr_free(g);
    }
    /* periodic coefficients (Mod, JacobiSymbol, rational-frequency trig) */
    {
        SumConvergence pv = sum_periodic_convergence(f, k);
        if (pv == SUM_CONV_YES) return ms("True");
        if (pv == SUM_CONV_NO) return ms("False");
    }
    /* a periodic coefficient the periodic test leaves open: the series of
     * the residue-class totals H(j) (Sum_{i>=1} f(i) = Sum_{j>=0} H(j) when
     * every class tends to 0), e.g. (Mod[k, 3] - 1)/Log[k] */
    if (depth < SC_MAX_DEPTH) {
        Expr* j = ms("SumConvergence`Private`j");
        Expr* one = mi(1);
        int64_t m = 0;
        Expr* H = sum_periodic_group(f, k, one, one, j, &m);
        Expr* r = NULL;
        bool tried = H != NULL;
        if (H) {
            Expr* He = ev(fn1("Together", H));
            r = engine(He, j, as, depth + 1);
            expr_free(He);
        }
        expr_free(one); expr_free(j);
        if (tried && r) return r;
    }
    Expr* out = NULL;
    {
        bool applies = false;
        out = sinusoid(f, k, as, depth, &applies);
        if (applies) return out;
    }
    /* powers of sinusoids: the multiple-angle form (Sin[k]^2/k is
     * 1/(2k) - Cos[2k]/(2k)) */
    if (depth < SC_MAX_DEPTH && has_trig_power(f)) {
        Expr* g = ev(fn1("Expand", fn1("TrigReduce", cp(f))));
        Expr* r = NULL;
        if (!expr_eq(g, f) && !has_trig_power(g)) r = engine(g, k, as, depth + 1);
        expr_free(g);
        if (r) return r;
    }
    if (try_record(f, k, as, depth, true, &out)) return out;
    if (try_record(f, k, as, depth, false, &out)) return out;
    /* van der Corput (non-linear phases) and Diophantine (small divisors)
     * tiers, sum_conv_osc.c: answers only where every parameter value is
     * decided */
    if (depth < SC_MAX_DEPTH) {
        Expr* v = sum_conv_vdc(f, k, as, false);
        if (v) return v;
        v = sum_conv_diophantine(f, k, as);
        if (v) return v;
    }
    /* Euler-Maclaurin: a smooth term with Integral |f'| < oo converges with
     * its integral (sum_conv_methods.c) -- decides Sin[Sqrt[k]]/k, which no
     * reader can.  Used only where that holds for every parameter value. */
    if (depth < SC_MAX_DEPTH) {
        Expr* where = NULL;
        Expr* ic = sum_conv_euler_maclaurin(f, k, as, &where);
        bool everywhere = where && is_true(where);
        if (where) expr_free(where);
        if (ic && everywhere) return ic;
        if (ic) expr_free(ic);
    }
    if (!is_alg_sum(f) && hd(f, "Times") && depth < SC_MAX_DEPTH) {
        bool has_plus = false;
        for (size_t i = 0; i < argc(f); i++)
            if (hd(arg(f, i), "Plus") && !sum_free_of(arg(f, i), k)) has_plus = true;
        if (has_plus) {
            /* (x^k + y^k)/k: the sum of its terms */
            Expr* g = ev(fn1("Expand", cp(f)));
            Expr* r = NULL;
            if (is_alg_sum(g)) r = engine(g, k, as, depth + 1);
            expr_free(g);
            if (r) return r;
        }
    }
    if (is_alg_sum(f)) {
        /* terms of distinct growth: all converge -> converges, exactly one
         * diverges -> diverges; with parameters, the conjunction */
        Expr* acc = ms("True");
        for (size_t i = 0; i < argc(f) && acc; i++) {
            Expr* c = engine(arg(f, i), k, as, depth + 1);
            acc = b_and(acc, c);
        }
        if (acc && is_false(acc)) {
            /* False from the conjunction is a proof only when exactly one term
             * diverges */
            size_t ndiv = 0; bool known = true;
            for (size_t i = 0; i < argc(f) && known; i++) {
                Expr* c = engine(arg(f, i), k, as, depth + 1);
                if (!c || !(is_true(c) || is_false(c))) known = false;
                else if (is_false(c)) ndiv++;
                if (c) expr_free(c);
            }
            if (!known || ndiv != 1) { expr_free(acc); acc = NULL; }
        }
        return acc;
    }
    return NULL;
}

Expr* sum_conv_condition(Expr* f, Expr* k, Expr* as) {
    if (!f || !k || k->type != EXPR_SYMBOL) return NULL;
    unsigned long fired = mth_msg_fired_count();
    mth_msg_suppress_push();
    Expr* c = engine(f, k, as, 0);
    if (c) c = sum_conv_canonical(c, as);
    mth_msg_suppress_pop();
    mth_msg_fired_restore(fired);
    return c;
}
