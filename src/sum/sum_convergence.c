/*
 * sum_convergence.c -- SumConvergence[f, n] and its forms.
 *
 *   SumConvergence[f, n]                     the tail, generic parameters
 *   SumConvergence[f, {n}]                   the same
 *   SumConvergence[f, {n, a, Infinity}]      the tail, and every term defined
 *   SumConvergence[f, {n, -Infinity, Infinity}]  both tails, every term defined
 *   SumConvergence[f, {n1, n2, ...}]         a multiple sum (absolute convergence)
 *   SumConvergence[f, {n, a, oo}, ..., {m, b, oo}]
 *
 * Options: Assumptions :> $Assumptions, Direction -> 1 (-1: the sum to
 * -Infinity), Method -> Automatic | "RatioTest" | "RootTest" | "RaabeTest" |
 * "IntegralTest".
 *
 * The answer is True, False, a condition on the parameters, or the input
 * unevaluated when convergence is not decided (never False for "unknown").
 * The engine is sum_conv_condition (sum_conv_cond.c).  A named Method decides
 * with that test where it is conclusive; the parameter values where it is
 * inconclusive (its statistic equal to 1) are completed by the full engine,
 * so the answer stays exact, and the input stays unevaluated when the test
 * is conclusive nowhere (1/n with the ratio test).
 *
 * Multiple sums are read as absolutely (unconditionally) convergent sums:
 * a separable term (a product of one-variable factors) gives the conjunction
 * of the one-variable conditions; a coupled term c Q^-s with Q a polynomial
 * of positive coefficients that is homogeneous, or a sum of pure powers
 * c_i n_i^(a_i), is decided by the integral criterion
 * (Sum over N^d of Q^-s converges iff Re[s] > Sum_i 1/a_i; homogeneous of
 * degree q: Re[s] q > d).  Other coupled terms stay unevaluated.
 */

#include "sum_conv.h"
#include "sum.h"
#include "sum_internal.h"
#include "sym_names.h"
#include "symtab.h"
#include "attr.h"
#include "eval.h"
#include "expr.h"
#include "iter.h"
#include "message.h"
#include "options.h"
#include "common.h"
#include "calculus/integrate_converge.h"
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
static bool falsy(const Expr* r) { return is_sym(r, "False"); }

static bool is_pos_inf(const Expr* e) {
    return is_sym(e, "Infinity") ||
           (hd(e, "DirectedInfinity") && argc(e) == 1 && is_int(arg(e, 0), 1));
}
static bool is_neg_inf(const Expr* e) {
    if (hd(e, "DirectedInfinity") && argc(e) == 1 && is_int(arg(e, 0), -1)) return true;
    return hd(e, "Times") && argc(e) == 2 && is_int(arg(e, 0), -1) && is_pos_inf(arg(e, 1));
}

/* three-valued And (NULL = undecided), consuming */
static Expr* b_and(Expr* a, Expr* b) {
    if (!a || !b) {
        Expr* o = a ? a : b;
        if (o && falsy(o)) return o;
        if (o) expr_free(o);
        return NULL;
    }
    return ev(fn2("And", a, b));
}

/* ------------------------------------------------------------------ */
/*  Definedness of the terms on a range                                 */
/* ------------------------------------------------------------------ */

/* The condition that no term f(n), n = a, a + 1, ... (or every integer when
 * a is NULL) is singular: a root r of the denominator, of a Log argument, or
 * a pole of Gamma / Factorial / Pochhammer, at an n of the range.  NULL when
 * the singular set cannot be found. */
static bool collect_singular(Expr* e, Expr* n, Expr** eqs, size_t* ne, size_t cap) {
    if (!e || e->type != EXPR_FUNCTION) return true;
    if ((hd(e, "Log") || hd(e, "PolyLog")) && argc(e) >= 1) {
        Expr* x = arg(e, argc(e) - 1);
        if (hd(e, "Log") && !sum_free_of(x, n) && *ne < cap) eqs[(*ne)++] = cp(x);
    }
    for (size_t i = 0; i < argc(e); i++)
        if (!collect_singular(arg(e, i), n, eqs, ne, cap)) return false;
    return true;
}

static Expr* definedness(Expr* f, Expr* n, Expr* a) {
    Expr* conds = ms("True");
    Expr* zs[32];
    size_t nz = 0;
    {
        Expr* tg = ev(fn1("Together", cp(f)));
        Expr* den = ev(fn1("Denominator", tg));
        if (!sum_free_of(den, n)) zs[nz++] = den; else expr_free(den);
    }
    if (!collect_singular(f, n, zs, &nz, 32)) {
        for (size_t i = 0; i < nz; i++) expr_free(zs[i]);
        expr_free(conds);
        return NULL;
    }
    for (size_t i = 0; i < nz && conds; i++) {
        Expr* sol = ev(fn1("Quiet", fn2("Solve", fn2("Equal", zs[i], mi(0)), cp(n))));
        zs[i] = NULL;
        if (!hd(sol, "List")) { expr_free(sol); expr_free(conds); conds = NULL; break; }
        Expr* dsol = ev(fn1("DeleteDuplicates", sol));
        sol = dsol;
        for (size_t j = 0; j < argc(sol) && conds; j++) {
            Expr* rl = arg(sol, j);
            if (!hd(rl, "List") || argc(rl) != 1 || !hd(arg(rl, 0), "Rule")) {
                expr_free(conds); conds = NULL; break;
            }
            Expr* r = arg(arg(rl, 0), 1);
            Expr* c;
            if (a) {
                Expr* d = ev(fn2("Plus", cp(r), fn2("Times", mi(-1), cp(a))));
                c = ev(fn2("Or", fn2("NotElement", d, ms("Integers")),
                           fn2("Less", cp(r), cp(a))));
            } else {
                c = ev(fn2("NotElement", cp(r), ms("Integers")));
            }
            conds = ev(fn2("And", conds, c));
        }
        expr_free(sol);
    }
    for (size_t i = 0; i < nz; i++) if (zs[i]) expr_free(zs[i]);
    return conds;
}

/* ------------------------------------------------------------------ */
/*  Named tests                                                         */
/* ------------------------------------------------------------------ */

typedef enum { M_AUTO, M_RATIO, M_ROOT, M_RAABE, M_INTEGRAL, M_BAD } MethodKind;

static Expr* limit_inf(Expr* e, Expr* n) {
    Expr* call = fn("Internal`CPUTimeConstrained",
                    (Expr*[]){ fn2("Limit", e, fn2("Rule", cp(n), ms("Infinity"))), mi(3),
                               ms("$Failed") }, 3);
    Expr* r = ev(fn1("Quiet", call));
    if (!r || is_sym(r, "$Failed") || hd(r, "Limit") || is_sym(r, "Indeterminate") ||
        hd(r, "Interval")) {
        if (r) expr_free(r);
        return NULL;
    }
    return r;
}

/* "statistic L: converges where L < 1, diverges where L > 1" (dir = +1), or
 * the reverse (dir = -1, Raabe).  L == 1 is completed by the full engine; the
 * test must be conclusive somewhere. */
static Expr* stat_decide(Expr* L, int dir, Expr* f, Expr* n, Expr* as) {
    if (is_sym(L, "Infinity")) return ms(dir > 0 ? "False" : "True");
    Expr* conv = ev(fn2(dir > 0 ? "Less" : "Greater", cp(L), mi(1)));
    Expr* bnd = ev(fn2("Equal", cp(L), mi(1)));
    if (as) {
        Expr* t = ev(fn2("Refine", bnd, cp(as))); bnd = t;
    }
    if (is_sym(bnd, "True")) { expr_free(conv); expr_free(bnd); return NULL; }
    if (falsy(bnd)) { expr_free(bnd); return conv; }
    Expr* full = sum_conv_condition(f, n, as);
    if (!full) { expr_free(conv); expr_free(bnd); return NULL; }
    return sum_conv_canonical(ev(fn2("Or", conv, fn2("And", bnd, full))), as);
}

static Expr* method_test(MethodKind m, Expr* f, Expr* n, Expr* as) {
    Expr* res = NULL;
    if (m == M_RATIO || m == M_ROOT) {
        /* both statistics are Abs[G] on the hypergeometric record (0 / oo
         * when F != 0); otherwise the limit itself */
        SumScale s; sum_scale_init(&s);
        Expr* split = NULL;
        Expr* L = NULL;
        if (sum_scale_hypergeometric(f, n, as, &s, &split) && !s.zero) {
            Expr* sF = ev(fn1("Sign", fn1("Re", cp(s.F))));
            if (is_int(sF, 1)) L = ms("Infinity");
            else if (is_int(sF, -1)) L = mi(0);
            else if (is_int(sF, 0)) L = ev(fn1("Abs", cp(s.G)));
            expr_free(sF);
        }
        if (split) expr_free(split);
        sum_scale_clear(&s);
        if (!L) {
            Expr* st;
            if (m == M_RATIO) {
                Expr* f1 = ev(fn2("ReplaceAll", cp(f), fn2("Rule", cp(n), fn2("Plus", cp(n), mi(1)))));
                st = fn2("Times", f1, fn2("Power", cp(f), mi(-1)));
            } else {
                st = fn2("Power", cp(f), fn2("Power", cp(n), mi(-1)));
            }
            /* Abs outside the limit (exact when the inner limit exists):
             * Limit[Abs[g^n]^(1/n), n -> Infinity] came back 1 for symbolic g */
            Expr* L0 = limit_inf(st, n);
            if (L0) { L = ev(fn1("Abs", L0)); }
        }
        if (L) { res = stat_decide(L, 1, f, n, as); expr_free(L); }
        return res;
    }
    if (m == M_RAABE) {
        /* terms eventually positive: Raabe's statistic n (f(n)/f(n+1) - 1);
         * on a hypergeometric record with F = 0, G = 1 it is -A */
        SumScale s; sum_scale_init(&s);
        Expr* split = NULL;
        Expr* R = NULL;
        bool hyp = sum_scale_hypergeometric(f, n, as, &s, &split) && !s.zero;
        if (split) expr_free(split);
        if (hyp) {
            bool posG = truthy(ev(fn2("Greater", cp(s.G), mi(0))));
            bool realA = truthy(ev(fn2("Element", cp(s.A), ms("Reals"))));
            if (posG && is_int(s.F, 0) && is_int(s.G, 1) && realA)
                R = ev(fn2("Times", mi(-1), cp(s.A)));
            else if (posG && is_int(s.F, 0))
                R = truthy(ev(fn2("Less", cp(s.G), mi(1)))) ? ms("Infinity") : mi(-1);
        }
        sum_scale_clear(&s);
        if (!R && !hyp) {
            Expr* f1 = ev(fn2("ReplaceAll", cp(f), fn2("Rule", cp(n), fn2("Plus", cp(n), mi(1)))));
            Expr* st = fn2("Times", cp(n), fn2("Plus", fn2("Times", cp(f), fn2("Power", f1, mi(-1))), mi(-1)));
            R = limit_inf(st, n);
        }
        if (R) {
            if (is_sym(R, "Infinity")) res = ms("True");
            else if (truthy(ev(fn1("NumericQ", cp(R)))) &&
                     !truthy(ev(fn2("Element", cp(R), ms("Reals"))))) res = NULL;
            else res = stat_decide(R, -1, f, n, as);
            expr_free(R);
        }
        return res;
    }
    if (m == M_INTEGRAL) {
        /* f eventually positive and decreasing (Hardy-field reading), then
         * Integrate's convergence certificate; for a smooth readable term
         * the integral test agrees with the growth comparison. */
        SumScale s; sum_scale_init(&s);
        Expr* split = NULL;
        bool ok = sum_scale_read(f, n, as, &s, &split) && !s.zero && !s.rough;
        if (split) expr_free(split);
        bool posreal = ok && truthy(ev(fn2("Greater", cp(s.G), mi(0))));
        if (posreal) {
            Expr* lst = fn("List", (Expr*[]){ cp(s.F), cp(s.A), cp(s.B), cp(s.E) }, 4);
            posreal = truthy(ev(fn2("Element", lst, ms("Reals"))));
        }
        sum_scale_clear(&s);
        if (!posreal) return NULL;
        Expr* cond = NULL;
        Expr* lo = mi(1000);
        IConvVerdict v = integrate_conv_certify(f, n, lo, ms("Infinity"), as, &cond);
        expr_free(lo);
        if (v == ICONV_PROVED) { if (cond) expr_free(cond); return ms("True"); }
        if (v == ICONV_DIVERGES) { if (cond) expr_free(cond); return ms("False"); }
        if (v == ICONV_CONDITIONAL && cond) return cond;
        if (cond) expr_free(cond);
        /* the integral test is equivalent to the growth test here */
        return sum_conv_condition(f, n, as);
    }
    return NULL;
}

/* ------------------------------------------------------------------ */
/*  One variable                                                        */
/* ------------------------------------------------------------------ */

typedef struct {
    Expr* var;
    Expr* lo;       /* NULL: tail only; else the lower bound */
    bool  both;     /* -Infinity .. Infinity */
} VarSpec;

static Expr* one_var(Expr* f, const VarSpec* v, int dir, MethodKind m, Expr* as) {
    Expr* n = v->var;
    Expr* fe = cp(f);
    if (dir < 0) {
        Expr* t = ev(fn2("ReplaceAll", fe, fn2("Rule", cp(n), fn2("Times", mi(-1), cp(n)))));
        fe = t;
    }
    Expr* c = m == M_AUTO ? sum_conv_condition(fe, n, as) : method_test(m, fe, n, as);
    if (c && v->both) {
        Expr* fr = ev(fn2("ReplaceAll", cp(fe), fn2("Rule", cp(n), fn2("Times", mi(-1), cp(n)))));
        Expr* c2 = m == M_AUTO ? sum_conv_condition(fr, n, as) : method_test(m, fr, n, as);
        expr_free(fr);
        c = b_and(c, c2);
    }
    if (c && (v->lo || v->both) && !falsy(c)) {
        Expr* dc = definedness(fe, n, v->both ? NULL : v->lo);
        c = b_and(c, dc);
        if (c) c = sum_conv_canonical(c, as);
    }
    expr_free(fe);
    return c;
}

/* ------------------------------------------------------------------ */
/*  Several variables                                                   */
/* ------------------------------------------------------------------ */

/* Q a polynomial in the vars with every coefficient a positive number. */
static bool positive_poly(Expr* Q, Expr* vars) {
    if (!truthy(ev(fn2("PolynomialQ", cp(Q), cp(vars))))) return false;
    Expr* cr = ev(fn2("CoefficientRules", cp(Q), cp(vars)));
    bool ok = hd(cr, "List") && argc(cr) > 0;
    for (size_t i = 0; ok && i < argc(cr); i++) {
        Expr* r = arg(cr, i);
        ok = hd(r, "Rule") && truthy(ev(fn1("NumericQ", cp(arg(r, 1))))) &&
             truthy(ev(fn2("Greater", cp(arg(r, 1)), mi(0))));
    }
    expr_free(cr);
    return ok;
}

/* The coupled criterion: f = c Q^-s.  Returns the condition or NULL. */
static Expr* coupled(Expr* f, Expr* vars, Expr* as) {
    size_t d = argc(vars);
    Expr* Q = NULL; Expr* s = NULL;
    Expr* cst = mi(1);
    size_t nf = hd(f, "Times") ? argc(f) : 1;
    bool ok = true;
    for (size_t i = 0; i < nf && ok; i++) {
        Expr* g = hd(f, "Times") ? arg(f, i) : f;
        bool free_all = true;
        for (size_t j = 0; j < argc(vars); j++) if (!sum_free_of(g, arg(vars, j))) free_all = false;
        if (free_all) {
            Expr* t = ev(fn2("Times", cst, cp(g))); cst = t; continue;
        }
        if (Q) { ok = false; break; }
        if (hd(g, "Power") && argc(g) == 2) {
            Q = cp(arg(g, 0)); s = ev(fn2("Times", mi(-1), cp(arg(g, 1))));
        } else { Q = cp(g); s = mi(-1); }
    }
    Expr* res = NULL;
    if (ok && Q && !positive_poly(Q, vars) && hd(Q, "Plus") && argc(Q) == d) {
        /* Sum_i c_i v_i^(a_i), a_i > 0 under the assumptions: Re[s] > Sum 1/a_i */
        Expr** apow = calloc(d, sizeof(Expr*));
        bool good = true;
        for (size_t i = 0; i < argc(Q) && good; i++) {
            Expr* t = arg(Q, i);
            Expr* c = mi(1); Expr* pv = t;
            if (hd(t, "Times") && argc(t) == 2 && truthy(ev(fn1("NumericQ", cp(arg(t, 0)))))) {
                expr_free(c); c = cp(arg(t, 0)); pv = arg(t, 1);
            }
            good = truthy(ev(fn2("Greater", cp(c), mi(0))));
            expr_free(c);
            Expr* v = pv; Expr* a = NULL;
            if (good && hd(pv, "Power") && argc(pv) == 2) { v = arg(pv, 0); a = arg(pv, 1); }
            int which = -1;
            for (size_t j = 0; good && j < d; j++) if (expr_eq(arg(vars, j), v)) which = (int)j;
            if (!good || which < 0 || apow[which]) { good = false; break; }
            apow[which] = a ? cp(a) : mi(1);
            Expr* pos = ev(fn2("Greater", cp(apow[which]), mi(0)));
            if (as && !truthy(cp(pos))) { Expr* t2 = ev(fn2("Refine", pos, cp(as))); pos = t2; }
            good = truthy(pos);
        }
        if (good) {
            Expr* sum = mi(0);
            for (size_t j = 0; j < d; j++) { Expr* t = ev(fn2("Plus", sum, fn2("Power", cp(apow[j]), mi(-1)))); sum = t; }
            res = ev(fn2("Greater", fn1("Re", cp(s)), sum));
        }
        for (size_t j = 0; j < d; j++) if (apow[j]) expr_free(apow[j]);
        free(apow);
    } else if (ok && Q && positive_poly(Q, vars)) {
        /* every monomial must involve... homogeneous, or pure powers */
        Expr* cr = ev(fn2("CoefficientRules", cp(Q), cp(vars)));
        bool homog = true, pure = true;
        int64_t deg = -1;
        Expr** apow = calloc(d, sizeof(Expr*));
        for (size_t i = 0; i < argc(cr); i++) {
            Expr* ex = arg(arg(cr, i), 0);
            int64_t tot = 0; size_t nzc = 0, which = 0;
            for (size_t j = 0; j < argc(ex); j++) {
                int64_t e = arg(ex, j)->type == EXPR_INTEGER ? arg(ex, j)->data.integer : 0;
                tot += e;
                if (e) { nzc++; which = j; }
            }
            if (deg < 0) deg = tot; else if (tot != deg) homog = false;
            if (nzc > 1) pure = false;
            else if (nzc == 1) {
                Expr* e = arg(ex, which);
                if (!apow[which] || truthy(ev(fn2("Greater", cp(e), cp(apow[which]))))) {
                    if (apow[which]) expr_free(apow[which]);
                    apow[which] = cp(e);
                }
            }
        }
        expr_free(cr);
        Expr* sre = ev(fn1("Re", cp(s)));
        if (homog && deg > 0) {
            res = ev(fn2("Greater", fn2("Times", cp(sre), mi(deg)), mi((int64_t)d)));
        } else if (pure) {
            bool all = true;
            Expr* sum = mi(0);
            for (size_t j = 0; j < d; j++) {
                if (!apow[j]) { all = false; break; }
                Expr* t = ev(fn2("Plus", sum, fn2("Power", cp(apow[j]), mi(-1)))); sum = t;
            }
            if (all) res = ev(fn2("Greater", cp(sre), sum));
            else expr_free(sum);
        }
        for (size_t j = 0; j < d; j++) if (apow[j]) expr_free(apow[j]);
        free(apow);
        expr_free(sre);
        if (res && truthy(ev(fn1("PossibleZeroQ", cp(cst))))) { expr_free(res); res = ms("True"); }
    }
    if (Q) expr_free(Q);
    if (s) expr_free(s);
    expr_free(cst);
    if (res) res = sum_conv_canonical(res, as);
    return res;
}

static Expr* multi_var(Expr* f, VarSpec* vs, size_t nv, int dir, MethodKind m, Expr* as) {
    /* separable: group the factors by the one variable they contain */
    Expr** groups = calloc(nv, sizeof(Expr*));
    Expr* fx = ev(fn1("Factor", cp(f)));
    size_t nf = hd(fx, "Times") ? argc(fx) : 1;
    bool sep = true;
    for (size_t i = 0; i < nf && sep; i++) {
        Expr* g = hd(fx, "Times") ? arg(fx, i) : fx;
        int which = -1;
        for (size_t j = 0; j < nv; j++) {
            if (!sum_free_of(g, vs[j].var)) {
                if (which >= 0) { sep = false; break; }
                which = (int)j;
            }
        }
        if (!sep || which < 0) continue;
        groups[which] = groups[which] ? ev(fn2("Times", groups[which], cp(g))) : cp(g);
    }
    Expr* res = NULL;
    if (sep) {
        res = ms("True");
        if (truthy(ev(fn1("PossibleZeroQ", cp(fx))))) {
            /* zero term */
        } else {
            for (size_t j = 0; j < nv && res; j++) {
                Expr* g = groups[j] ? cp(groups[j]) : mi(1);
                Expr* c = one_var(g, &vs[j], dir, m, as);
                expr_free(g);
                res = b_and(res, c);
            }
        }
    } else if (m == M_AUTO && dir > 0) {
        Expr** vv = malloc(nv * sizeof(Expr*));
        for (size_t j = 0; j < nv; j++) vv[j] = cp(vs[j].var);
        Expr* vars = fn("List", vv, nv);
        free(vv);
        Expr* t = ev(fn1("Together", cp(f)));
        res = coupled(t, vars, as);
        expr_free(t);
        expr_free(vars);
    }
    for (size_t j = 0; j < nv; j++) if (groups[j]) expr_free(groups[j]);
    free(groups);
    expr_free(fx);
    return res;
}

/* ------------------------------------------------------------------ */
/*  The builtin                                                         */
/* ------------------------------------------------------------------ */

static bool parse_spec(Expr* sp, VarSpec* out, size_t* n, size_t cap) {
    if (sp->type == EXPR_SYMBOL) {
        if (*n >= cap) return false;
        out[(*n)++] = (VarSpec){ sp, NULL, false };
        return true;
    }
    if (!hd(sp, "List") || argc(sp) == 0) return false;
    if (argc(sp) == 3 && arg(sp, 0)->type == EXPR_SYMBOL && is_pos_inf(arg(sp, 2))) {
        if (*n >= cap) return false;
        bool both = is_neg_inf(arg(sp, 1));
        out[(*n)++] = (VarSpec){ arg(sp, 0), both ? NULL : arg(sp, 1), both };
        return true;
    }
    for (size_t i = 0; i < argc(sp); i++) {
        if (arg(sp, i)->type != EXPR_SYMBOL || *n >= cap) return false;
        out[(*n)++] = (VarSpec){ arg(sp, i), NULL, false };
    }
    return true;
}

Expr* builtin_sum_convergence(Expr* res) {
    { Expr* cc = comparison_chains_assumptions_call(res); if (cc) return cc; }
    if (res->type != EXPR_FUNCTION || argc(res) < 2) return NULL;
    const Expr* o_as = NULL; const Expr* o_dir = NULL; const Expr* o_m = NULL;
    OptEntry ents[3] = {
        { "Assumptions", &o_as, NULL },
        { "Direction", &o_dir, NULL },
        { "Method", &o_m, NULL },
    };
    size_t npos = argc(res);
    if (!options_extract(res, "SumConvergence", ents, 3, &npos) || npos < 2) return NULL;
    /* Direction */
    int dir = 1;
    if (o_dir) {
        if (is_int(o_dir, -1)) dir = -1;
        else if (!is_int(o_dir, 1)) return NULL;
    }
    /* Method */
    MethodKind m = M_AUTO;
    if (o_m && !is_sym(o_m, "Automatic")) {
        if (o_m->type != EXPR_STRING) return NULL;
        const char* s = o_m->data.string;
        m = !strcmp(s, "RatioTest") ? M_RATIO : !strcmp(s, "RootTest") ? M_ROOT :
            !strcmp(s, "RaabeTest") ? M_RAABE : !strcmp(s, "IntegralTest") ? M_INTEGRAL : M_BAD;
        if (m == M_BAD) return NULL;
    }
    /* specs */
    VarSpec vs[16];
    size_t nv = 0;
    for (size_t i = 1; i < npos; i++)
        if (!parse_spec(arg(res, i), vs, &nv, 16)) return NULL;
    if (nv == 0) return NULL;
    for (size_t i = 0; i < nv; i++)
        for (size_t j = i + 1; j < nv; j++)
            if (expr_eq(vs[i].var, vs[j].var)) return NULL;
    /* assumptions */
    Expr* as = NULL;
    {
        Expr* t = o_as ? cp(o_as) : ms("$Assumptions");
        as = ev(t);
    }
    if (as && (is_sym(as, "True") || is_sym(as, "$Assumptions"))) { expr_free(as); as = NULL; }

    /* the term at shadowed indices */
    IterShadow tok[16];
    for (size_t i = 0; i < nv; i++) tok[i] = iter_spec_shadow(vs[i].var);
    Expr* f = evaluate(arg(res, 0));
    Expr* c = nv == 1 ? one_var(f, &vs[0], dir, m, as) : multi_var(f, vs, nv, dir, m, as);
    expr_free(f);
    for (size_t i = nv; i > 0; i--) iter_spec_restore(vs[i - 1].var, tok[i - 1]);
    if (as) expr_free(as);
    return c;     /* NULL: unevaluated */
}

void sum_convergence_init(void) {
    symtab_add_builtin("SumConvergence", builtin_sum_convergence);
    symtab_get_def("SumConvergence")->attributes |= ATTR_PROTECTED;
    symtab_set_options("SumConvergence",
        fn("List", (Expr*[]){
            fn2("RuleDelayed", ms("Assumptions"), ms("$Assumptions")),
            fn2("Rule", ms("Direction"), mi(1)),
            fn2("Rule", ms("Method"), ms("Automatic")) }, 3));
    symtab_set_docstring("SumConvergence",
        "SumConvergence[f, n] gives the condition on the parameters of f for "
        "Sum[f, {n, n0, Infinity}] to converge: True, False, or a condition such "
        "as Re[p] > 1 or Abs[x] <= 1 && x != 1; the input is returned unevaluated "
        "when convergence cannot be decided. SumConvergence[f, {n, a, Infinity}] "
        "also requires every term from a on to be defined; {n, -Infinity, Infinity} "
        "covers both tails; SumConvergence[f, {n1, n2, ...}] treats the multiple "
        "sum (absolute convergence). Options: Assumptions, Direction -> -1 (the sum "
        "to -Infinity), Method -> Automatic | \"RatioTest\" | \"RootTest\" | "
        "\"RaabeTest\" | \"IntegralTest\".");
}
