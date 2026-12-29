/*
 * sum_conv_methods.c -- the named tests of SumConvergence's Method option.
 *
 *   Method -> "RatioTest" | "RootTest" | "RaabeTest" | "IntegralTest" |
 *             "GaussTest" | {"BertrandTest", "Depth" -> k} |
 *             {"KummerTest", "Sequence" -> b} |
 *             {"CondensationTest", "Sequence" -> u} | "ErmakoffTest" |
 *             "DirichletTest" (= "DedekindTest") | "AbelTest" |
 *             "EulerMaclaurinTest"
 *
 * One semantics for every test (sum_conv.h): the test decides where it is
 * conclusive; the parameter region where its statistic is inconclusive is
 * completed by the full engine (sum_conv_condition), so the answer is always
 * an exact condition; the result is NULL -- the input stays unevaluated --
 * where the test does not apply (its preconditions fail) or is conclusive
 * nowhere.  regions_decide() is that rule.
 *
 * "Positive" below means provably eventually positive real
 * (sum_conv_eventual_sign).  q denotes the inverse term ratio a_n / a_(n+1).
 *
 *   Ratio, root     L = lim |a_(n+1)/a_n|, lim |a_n|^(1/n): L < 1 converges,
 *                   L > 1 diverges (read off the hypergeometric record when
 *                   there is one: L = |G|, 0 or oo by the sign of F).
 *   Raabe           positive; R = lim n (q - 1): R > 1 converges, R < 1
 *                   diverges.
 *   Gauss           positive; q = 1 + h/n + O(n^(-1-d)), d > 0: converges iff
 *                   h > 1 -- conclusive at h = 1 too (divergent), unlike
 *                   Raabe.  A hypergeometric term with F = 0, G = 1 has
 *                   h = -A exactly (its ratio is a rational function, so the
 *                   remainder is O(1/n^2)); otherwise h = lim n (q - 1) and the
 *                   remainder is checked: lim n^(3/2) (q - 1 - h/n) = 0.
 *   Bertrand        positive; R_0 = n (q - 1), B_j = L_j (B_(j-1) - 1) with
 *                   L_1 = Log n, L_2 = Log Log n, ...; lim B_k > 1 converges,
 *                   < 1 diverges (De Morgan's hierarchy at depth k).  On a
 *                   hypergeometric term B_k -> sign(h - 1) oo or (h = 1) 0, so
 *                   the test answers h > 1 there with no boundary.
 *   Kummer          positive; b > 0 eventually; rho = lim (b_n q - b_(n+1)):
 *                   rho > 0 converges; rho < 0 diverges when Sum 1/b_n does
 *                   (decided by the engine).  Ratio = (b = 1), Raabe = (b = n),
 *                   Bertrand = (b = n Log n).  Default b = n.
 *   Condensation    positive and eventually non-increasing; u integer-valued,
 *                   increasing, Delta u(n+1)/Delta u(n) bounded (Schlomilch;
 *                   default u = 2^n, Cauchy): Sum a_n converges iff
 *                   Sum (u(n+1) - u(n)) a_(u(n)) does -- decided by the engine.
 *   Ermakoff        positive, f decreasing as a function of real n;
 *                   L = lim E^x f(E^x)/f(x): L < 1 converges, L > 1 diverges.
 *   Record route    when a statistic's limit is not computable (symbolic
 *                   exponents) it is read off the term's scale record:
 *                   Raabe and Bertrand are inconclusive exactly where the
 *                   levels down to theirs sit at their thresholds, Ermakoff
 *                   never on an exp-log term (record_inconclusive).
 *   Integral        positive and monotone (Hardy-field reading of a smooth
 *                   readable term): Integrate's convergence certificate.
 *   Dirichlet       f = (oscillation with bounded partial sums) x (amplitude
 *   (= Dedekind)    of bounded variation tending to 0) converges.  The
 *                   oscillation: a unimodular base G^n, G != 1, of the term's
 *                   record; Sin / Cos[a n + b] with a real, a/(2 Pi) not an
 *                   integer; a zero-mean periodic factor in Mod / (-1)^n.  The
 *                   amplitude: a smooth record whose modulus tends to 0 (a
 *                   Hardy-field modulus is eventually monotone, so of bounded
 *                   variation -- Dedekind's form).  Proves convergence only.
 *   Abel            f = a b with Sum a convergent and b monotone and bounded
 *                   (a smooth factor tending to a finite limit) converges.
 *                   Proves convergence only.
 *   Euler-Maclaurin f a smooth function of real n with Integral |f'| < oo:
 *                   Sum f(n) - Integral f converges (f(n) - Int_n^(n+1) f is
 *                   bounded by Int_n^(n+1) |f'|), so the sum converges iff
 *                   the integral does -- decided by Integrate's certificate,
 *                   which reads oscillatory integrands (E^(I x^e), Sin[x^e]).
 *                   |f'| is bounded by a majorant: bounded oscillating
 *                   factors (Sin, Cos, E^(I real)) replaced by 1.
 */

#include "sum_conv.h"
#include "sum_internal.h"
#include "sym_names.h"
#include "eval.h"
#include "expr.h"
#include "message.h"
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

/* ------------------------------------------------------------------ */
/*  Parsing                                                             */
/* ------------------------------------------------------------------ */

static const struct { const char* name; SumConvMethodKind kind; bool seq; bool depth; } k_methods[] = {
    { "RatioTest",        SCM_RATIO,        false, false },
    { "RootTest",         SCM_ROOT,         false, false },
    { "RaabeTest",        SCM_RAABE,        false, false },
    { "IntegralTest",     SCM_INTEGRAL,     false, false },
    { "GaussTest",        SCM_GAUSS,        false, false },
    { "BertrandTest",     SCM_BERTRAND,     false, true  },
    { "KummerTest",       SCM_KUMMER,       true,  false },
    { "CondensationTest", SCM_CONDENSATION, true,  false },
    { "ErmakoffTest",     SCM_ERMAKOFF,     false, false },
    { "DirichletTest",    SCM_DIRICHLET,    false, false },
    { "DedekindTest",     SCM_DIRICHLET,    false, false },
    { "AbelTest",         SCM_ABEL,         false, false },
    { "EulerMaclaurinTest", SCM_EULERMACLAURIN, false, false },
    { "VanDerCorputTest", SCM_VANDERCORPUT, false, false },
};

bool sum_conv_method_parse(const Expr* opt, SumConvMethod* m) {
    m->kind = SCM_AUTO; m->seq = NULL; m->depth = 1;
    if (!opt || is_sym(opt, "Automatic")) return true;
    const Expr* name = opt;
    size_t nsub = 0;
    if (hd(opt, "List") && argc(opt) >= 1) { name = arg(opt, 0); nsub = argc(opt) - 1; }
    if (name->type != EXPR_STRING) return false;
    int w = -1;
    for (size_t i = 0; i < sizeof k_methods / sizeof k_methods[0]; i++)
        if (strcmp(name->data.string, k_methods[i].name) == 0) w = (int)i;
    if (w < 0) return false;
    m->kind = k_methods[w].kind;
    for (size_t i = 0; i < nsub; i++) {
        const Expr* r = arg(opt, i + 1);
        if (!(hd(r, "Rule") || hd(r, "RuleDelayed")) || argc(r) != 2) return false;
        const Expr* key = arg(r, 0);
        const char* kn = key->type == EXPR_STRING ? key->data.string :
                         key->type == EXPR_SYMBOL ? key->data.symbol.name : NULL;
        if (!kn) return false;
        if (strcmp(kn, "Sequence") == 0 && k_methods[w].seq) m->seq = arg(r, 1);
        else if (strcmp(kn, "Depth") == 0 && k_methods[w].depth) {
            const Expr* d = arg(r, 1);
            if (d->type != EXPR_INTEGER || d->data.integer < 1 || d->data.integer > 4) return false;
            m->depth = (int)d->data.integer;
        } else return false;
    }
    return true;
}

/* ------------------------------------------------------------------ */
/*  Shared pieces                                                       */
/* ------------------------------------------------------------------ */

static bool real_term(const Expr* e, Expr* n, Expr* as);

static Expr* limit_inf(Expr* e, Expr* n) {            /* consumes e */
    Expr* call = fn("Internal`CPUTimeConstrained",
                    (Expr*[]){ fn2("Limit", e, fn2("Rule", cp(n), ms("Infinity"))), mi(3),
                               ms("$Failed") }, 3);
    Expr* r = ev(fn1("Quiet", call));
    if (!r || is_sym(r, "$Failed") || hd(r, "Limit") || is_sym(r, "Indeterminate") ||
        hd(r, "Interval") || is_sym(r, "ComplexInfinity") ||
        (hd(r, "DirectedInfinity") && !(argc(r) == 1 && (is_int(arg(r, 0), 1) || is_int(arg(r, 0), -1))))) {
        /* a symbolic direction (DirectedInfinity[(1 - x)/x]) is no value */
        if (r) expr_free(r);
        return NULL;
    }
    return r;
}

static bool is_neg_inf(const Expr* e) {
    if (hd(e, "DirectedInfinity") && argc(e) == 1 && is_int(arg(e, 0), -1)) return true;
    return hd(e, "Times") && argc(e) == 2 && is_int(arg(e, 0), -1) && is_sym(arg(e, 1), "Infinity");
}

/* The shared rule: the test proves `conv` (convergent where it holds,
 * divergent where conv and inconc both fail); `inconc` is where it decides
 * nothing.  Both consumed. */
static Expr* regions_decide(Expr* conv, Expr* inconc, Expr* f, Expr* n, Expr* as) {
    if (as) { Expr* t = ev(fn2("Refine", inconc, cp(as))); inconc = t; }
    if (is_sym(inconc, "True")) { expr_free(conv); expr_free(inconc); return NULL; }
    if (falsy(inconc)) { expr_free(inconc); return sum_conv_canonical(conv, as); }
    Expr* full = sum_conv_condition(f, n, as);
    if (!full) { expr_free(conv); expr_free(inconc); return NULL; }
    /* conv and inconc are disjoint by construction in every test */
    Expr* r = ev(fn2("Or", conv, fn2("And", inconc, full)));
    return sum_conv_canonical(r, as);
}

/* A sufficient-only test (Dirichlet, Abel) proving convergence on R:
 * R || (!R && Automatic), which is R || Automatic.  R consumed. */
static Expr* regions_sufficient(Expr* R, Expr* f, Expr* n, Expr* as) {
    if (is_sym(R, "True")) return R;
    Expr* full = sum_conv_condition(f, n, as);
    if (!full) { expr_free(R); return NULL; }
    return sum_conv_canonical(ev(fn2("Or", R, full)), as);
}

/* ------------------------------------------------------------------ */
/*  Statistics read off the scale record                                */
/* ------------------------------------------------------------------ */

/* For a term with a scale record, the refined statistics are functions of
 * its levels (t ~ exp(sum c_e k^e + F k Log k) G^k k^A Log^B LogLog^E):
 * every level above k^A (F, G, the exp(c k^e) levels) sends a_k / a_(k+1)
 * away from 1 + O(1/k) unless it vanishes, and then
 *   Raabe     R = -A                        inconclusive iff A = -1
 *   Bertrand  depth j reads the j-th level below k^A (-B, -E, then 0):
 *             inconclusive iff A = B = ... = -1 down to that level
 * (B_j -> -(coefficient of the next level) with the lower ones at -1; a
 * higher level off its threshold sends B_j to +-oo).  Where the test is
 * conclusive its verdict is the truth, so the answer is the engine's
 * condition, unless the inconclusive set covers every parameter value.
 * Returns the inconclusive set (owned) or NULL when f has no record. */
static Expr* record_inconclusive(Expr* f, Expr* n, Expr* as, int levels_at_threshold) {
    SumScale s; sum_scale_init(&s);
    Expr* split = NULL;
    bool ok = sum_scale_read(f, n, as, &s, &split) && !s.zero && !s.rough;
    if (split) expr_free(split);
    if (!ok) {
        sum_scale_clear(&s); sum_scale_init(&s);
        split = NULL;
        ok = sum_scale_hypergeometric(f, n, as, &s, &split) && !s.zero;
        if (split) expr_free(split);
    }
    Expr* inc = NULL;
    if (ok) {
        inc = ev(fn2("And", fn2("Equal", cp(s.F), mi(0)), fn2("Equal", cp(s.G), mi(1))));
        for (int i = 0; i < s.npw; i++)
            inc = ev(fn2("And", inc, fn2("Equal", cp(s.pc[i]), mi(0))));
        Expr* lv[3] = { s.A, s.B, s.E };
        for (int j = 0; j < levels_at_threshold; j++) {
            if (j < 3) inc = ev(fn2("And", inc, fn2("Equal", cp(lv[j]), mi(-1))));
            else { expr_free(inc); inc = ms("False"); break; }   /* a zero level */
        }
    }
    sum_scale_clear(&s);
    return inc;
}

/* The answer of a test whose inconclusive set is `inc` (consumed). */
static Expr* by_inconclusive(Expr* inc, Expr* f, Expr* n, Expr* as) {
    if (as && !is_sym(inc, "True") && !falsy(inc)) { Expr* t = ev(fn2("Refine", inc, cp(as))); inc = t; }
    if (is_sym(inc, "True")) { expr_free(inc); return NULL; }
    expr_free(inc);
    return sum_conv_condition(f, n, as);
}

/* "statistic L: converges where L < 1, diverges where L > 1" (dir = +1), or
 * the reverse (dir = -1: Raabe, Bertrand); L == 1 inconclusive. */
static Expr* stat_decide(Expr* L, int dir, Expr* f, Expr* n, Expr* as) {
    if (is_sym(L, "Infinity")) return ms(dir > 0 ? "False" : "True");
    if (is_neg_inf(L)) return ms(dir > 0 ? "True" : "False");
    Expr* conv = ev(fn2(dir > 0 ? "Less" : "Greater", cp(L), mi(1)));
    Expr* bnd = ev(fn2("Equal", cp(L), mi(1)));
    return regions_decide(conv, bnd, f, n, as);
}

static Expr* shift1(Expr* f, Expr* n) {
    return ev(fn2("ReplaceAll", cp(f), fn2("Rule", cp(n), fn2("Plus", cp(n), mi(1)))));
}

/* q = a_n / a_(n+1): exact from the term ratio when hypergeometric. */
static Expr* inverse_ratio(Expr* f, Expr* n) {
    Expr* r = sum_term_ratio(f, n);
    if (r) return ev(fn1("Together", fn2("Power", r, mi(-1))));
    Expr* f1 = shift1(f, n);
    Expr* q = fn2("Times", cp(f), fn2("Power", f1, mi(-1)));
    Expr* call = fn("Internal`CPUTimeConstrained",
                    (Expr*[]){ fn1("Simplify", q), mi(2), ms("$Failed") }, 3);
    Expr* s = ev(fn1("Quiet", call));
    if (!s || is_sym(s, "$Failed")) {
        if (s) expr_free(s);
        Expr* f1b = shift1(f, n);
        return ev(fn2("Times", cp(f), fn2("Power", f1b, mi(-1))));
    }
    return s;
}

/* Are the terms eventually of one sign (real)?  Every test below is stated for
 * positive terms and applies verbatim to -f.  Either the limit route signs f,
 * or f is real-valued at the integers (parameters real under the assumptions,
 * no I) and its scale record has a positive real base and real exponents --
 * then f ~ C exp(real growth) with C a real constant. */
/* Provably real at the large positive integers, structurally: numbers and
 * symbols real under the assumptions (n itself), sums and products of real
 * parts, Power with an integer exponent or an eventually positive base,
 * Gamma / Factorial / Pochhammer / Binomial / HarmonicNumber of real arguments
 * (real where defined), Log / Sqrt of eventually positive real arguments,
 * Exp of real arguments.  Refine cannot see Gamma[n + a] / Gamma[n + b] as real. */
static bool real_param(const Expr* e, Expr* as) {
    Expr* q = ev(fn2("Element", cp(e), ms("Reals")));
    if (!is_sym(q, "True") && as) { Expr* t = ev(fn2("Refine", q, cp(as))); q = t; }
    return truthy(q);
}

static bool eventually_positive(const Expr* e, Expr* n, Expr* as);

static bool real_term(const Expr* e, Expr* n, Expr* as) {
    if (!e) return false;
    if (e->type == EXPR_INTEGER || e->type == EXPR_BIGINT || e->type == EXPR_REAL) return true;
    if (e->type == EXPR_SYMBOL) return expr_eq((Expr*)e, n) || real_param(e, as);
    if (e->type != EXPR_FUNCTION) return false;
    if (hd(e, "Rational")) return true;
    if (sum_free_of((Expr*)e, n)) return real_param(e, as);
    if (hd(e, "Plus") || hd(e, "Times")) {
        for (size_t i = 0; i < argc(e); i++) if (!real_term(arg(e, i), n, as)) return false;
        return true;
    }
    if (hd(e, "Power") && argc(e) == 2) {
        if (!real_term(arg(e, 1), n, as) || !real_term(arg(e, 0), n, as)) return false;
        return arg(e, 1)->type == EXPR_INTEGER || eventually_positive(arg(e, 0), n, as);
    }
    if (hd(e, "Gamma") || hd(e, "Factorial") || hd(e, "Pochhammer") || hd(e, "Binomial") ||
        hd(e, "HarmonicNumber") || hd(e, "Exp") || hd(e, "ArcTan") || hd(e, "Sin") || hd(e, "Cos") ||
        hd(e, "Tanh") || hd(e, "Prime") || hd(e, "Fibonacci")) {
        for (size_t i = 0; i < argc(e); i++) if (!real_term(arg(e, i), n, as)) return false;
        return true;
    }
    if ((hd(e, "Log") || hd(e, "Sqrt")) && argc(e) == 1)
        return real_term(arg(e, 0), n, as) && eventually_positive(arg(e, 0), n, as);
    return false;
}

/* Eventually positive, structurally (for bases of real powers and Log
 * arguments): positive numbers / symbols, n, a polynomial in n with a positive
 * leading coefficient, products and positive-base powers of such, Gamma /
 * Factorial of an argument growing like n, Exp, Log of a growing argument. */
static bool eventually_positive(const Expr* e, Expr* n, Expr* as) {
    if (!e) return false;
    if (sum_free_of((Expr*)e, n)) {
        Expr* q = ev(fn2("Greater", cp(e), mi(0)));
        if (!is_sym(q, "True") && as) { Expr* t = ev(fn2("Refine", q, cp(as))); q = t; }
        return truthy(q);
    }
    if (e->type == EXPR_SYMBOL) return true;
    if (truthy(ev(fn2("PolynomialQ", cp(e), cp(n))))) {
        Expr* d = ev(fn2("Exponent", cp(e), cp(n)));
        bool ok = d->type == EXPR_INTEGER && d->data.integer >= 1;
        if (ok) {
            Expr* lc = ev(fn(("Coefficient"), (Expr*[]){ ev(fn1("Expand", cp(e))), cp(n), cp(d) }, 3));
            ok = eventually_positive(lc, n, as);
            expr_free(lc);
        }
        expr_free(d);
        return ok;
    }
    if (hd(e, "Times")) {
        for (size_t i = 0; i < argc(e); i++) if (!eventually_positive(arg(e, i), n, as)) return false;
        return true;
    }
    if (hd(e, "Power") && argc(e) == 2)
        return eventually_positive(arg(e, 0), n, as) && real_term(arg(e, 1), n, as);
    if ((hd(e, "Gamma") || hd(e, "Factorial") || hd(e, "Prime") || hd(e, "HarmonicNumber")) && argc(e) == 1)
        return real_term(arg(e, 0), n, as) && sum_conv_eventual_sign(arg(e, 0), n) > 0;
    if (hd(e, "Binomial") && argc(e) == 2)
        return real_term(arg(e, 0), n, as) && real_term(arg(e, 1), n, as) &&
               sum_conv_eventual_sign(arg(e, 0), n) > 0;
    if (hd(e, "Exp")) return real_term(arg(e, 0), n, as);
    if (hd(e, "Log") && argc(e) == 1) return sum_conv_eventual_sign(arg(e, 0), n) > 0 &&
                                              real_term(arg(e, 0), n, as);
    return false;
}

static bool one_signed(Expr* f, Expr* n, Expr* as) {
    if (sum_conv_eventual_sign(f, n) != 0) return true;
    bool real = real_term(f, n, as);
    if (!real) {
        Expr* rq = fn2("Element", cp(f), ms("Reals"));
        Expr* ctx = fn2("And", fn2("Element", cp(n), ms("Integers")), fn2("Greater", cp(n), mi(0)));
        Expr* full = as ? ev(fn2("And", cp(as), ctx)) : ev(ctx);
        real = truthy(ev(fn2("Refine", rq, full)));
    }
    if (!real) return false;
    SumScale s; sum_scale_init(&s);
    Expr* split = NULL;
    bool ok = (sum_scale_hypergeometric(f, n, as, &s, &split) || (split ? false :
              (sum_scale_clear(&s), sum_scale_init(&s), sum_scale_read(f, n, as, &s, &split)))) &&
              !s.zero;
    if (split) expr_free(split);
    if (ok) {
        Expr* g = ev(fn2("Greater", cp(s.G), mi(0)));
        if (as && !is_sym(g, "True")) { Expr* t = ev(fn2("Refine", g, cp(as))); g = t; }
        ok = truthy(g);
        Expr* parts[4] = { s.F, s.A, s.B, s.E };
        for (int i = 0; i < 4 && ok; i++) {
            Expr* re = ev(fn2("Element", cp(parts[i]), ms("Reals")));
            if (as && !is_sym(re, "True")) { Expr* t = ev(fn2("Refine", re, cp(as))); re = t; }
            ok = truthy(re);
        }
        for (int i = 0; i < s.npw && ok; i++)
            ok = truthy(ev(fn2("Element", cp(s.pc[i]), ms("Reals"))));
    }
    sum_scale_clear(&s);
    return ok;
}

#define positive_terms(f, n) one_signed((f), (n), as)

/* The hypergeometric record of a positive term with ratio -> 1 (F = 0,
 * G = 1, A real): h = -A.  NULL otherwise; *applies = false when the ratio
 * does not tend to 1 (the refined tests do not apply). */
static Expr* hyp_h(Expr* f, Expr* n, Expr* as, bool* hyp, bool* ratio_one) {
    SumScale s; sum_scale_init(&s);
    Expr* split = NULL;
    *hyp = sum_scale_hypergeometric(f, n, as, &s, &split) && !s.zero;
    if (split) expr_free(split);
    Expr* h = NULL;
    *ratio_one = false;
    if (*hyp) {
        *ratio_one = is_int(s.F, 0) && is_int(s.G, 1);
        if (*ratio_one && truthy(ev(fn2("Element", cp(s.A), ms("Reals"))))) h = ev(fn2("Times", mi(-1), cp(s.A)));
        else if (*ratio_one && as) {
            Expr* re = ev(fn2("Refine", fn2("Element", cp(s.A), ms("Reals")), cp(as)));
            if (truthy(re)) h = ev(fn2("Times", mi(-1), cp(s.A)));
        }
    }
    sum_scale_clear(&s);
    return h;
}

/* ------------------------------------------------------------------ */
/*  The tests                                                           */
/* ------------------------------------------------------------------ */

static Expr* t_ratio_root(SumConvMethodKind kind, Expr* f, Expr* n, Expr* as) {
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
        Expr* st = kind == SCM_RATIO ? fn2("Times", shift1(f, n), fn2("Power", cp(f), mi(-1)))
                                     : fn2("Power", cp(f), fn2("Power", cp(n), mi(-1)));
        /* Abs outside the limit (exact when the inner limit exists):
         * Limit[Abs[g^n]^(1/n), n -> Infinity] came back 1 for symbolic g */
        Expr* L0 = limit_inf(st, n);
        if (L0) L = ev(fn1("Abs", L0));
    }
    if (!L) {
        /* from the record: lim |a_(n+1)/a_n| = lim |a_n|^(1/n) = |G| when
         * F = 0 and no exp(c n^e) level with e > 1 (lower levels, and a Prime
         * factor -- p_(n+1)/p_n -> 1 -- tend to 1); otherwise 0 or oo, and
         * inconclusive exactly where |G| = 1 with those levels at 0 */
        SumScale r; sum_scale_init(&r);
        Expr* sp = NULL;
        bool ok = sum_scale_read(f, n, as, &r, &sp) && !r.zero;
        if (sp) expr_free(sp);
        Expr* inc = NULL;
        if (ok) {
            inc = ev(fn2("And", fn2("Equal", cp(r.F), mi(0)), fn2("Equal", fn1("Abs", cp(r.G)), mi(1))));
            for (int i = 0; i < r.npw; i++)
                if (truthy(ev(fn2("Greater", cp(r.pe[i]), mi(1)))))
                    inc = ev(fn2("And", inc, fn2("Equal", fn1("Re", cp(r.pc[i])), mi(0))));
        }
        sum_scale_clear(&r);
        return inc ? by_inconclusive(inc, f, n, as) : NULL;
    }
    Expr* r = stat_decide(L, 1, f, n, as);
    expr_free(L);
    return r;
}

static Expr* t_raabe(Expr* f, Expr* n, Expr* as) {
    SumScale s; sum_scale_init(&s);
    Expr* split = NULL;
    Expr* R = NULL;
    bool hyp = sum_scale_hypergeometric(f, n, as, &s, &split) && !s.zero;
    if (split) expr_free(split);
    if (hyp) {
        bool posG = truthy(ev(fn2("Greater", cp(s.G), mi(0))));
        Expr* rq = ev(fn2("Element", cp(s.A), ms("Reals")));
        if (as && !is_sym(rq, "True")) { Expr* t = ev(fn2("Refine", rq, cp(as))); rq = t; }
        bool realA = truthy(rq);
        if (posG && is_int(s.F, 0) && is_int(s.G, 1)) {
            /* R = -A: only for a real A (one-signed terms); else the test
             * does not apply */
            if (realA) R = ev(fn2("Times", mi(-1), cp(s.A)));
        } else if (!posG || !truthy(ev(fn1("NumericQ", cp(s.G))))) {
            /* a symbolic base (x^n/n, x > 0): the record's inconclusive set */
            sum_scale_clear(&s);
            if (!one_signed(f, n, as)) return NULL;
            Expr* inc = record_inconclusive(f, n, as, 1);
            return inc ? by_inconclusive(inc, f, n, as) : NULL;
        } else if (posG && is_int(s.F, 0)) {
            /* a ratio tending to 1/G != 1: R -> +oo (G < 1) or -oo (G > 1) */
            R = truthy(ev(fn2("Less", cp(s.G), mi(1)))) ? ms("Infinity")
                                                       : ev(fn2("Times", mi(-1), ms("Infinity")));
        }
    }
    sum_scale_clear(&s);
    if (!R && !hyp) {
        if (!positive_terms(f, n)) return NULL;
        Expr* q = inverse_ratio(f, n);
        R = limit_inf(fn2("Times", cp(n), fn2("Plus", q, mi(-1))), n);
        if (!R) {
            Expr* inc = record_inconclusive(f, n, as, 1);
            return inc ? by_inconclusive(inc, f, n, as) : NULL;
        }
    }
    if (!R) return NULL;
    Expr* res = NULL;
    if (is_sym(R, "Infinity")) res = ms("True");
    else if (truthy(ev(fn1("NumericQ", cp(R)))) && !truthy(ev(fn2("Element", cp(R), ms("Reals")))))
        res = NULL;
    else res = stat_decide(R, -1, f, n, as);
    expr_free(R);
    return res;
}

static Expr* t_integral(Expr* f, Expr* n, Expr* as) {
    SumScale s; sum_scale_init(&s);
    Expr* split = NULL;
    bool ok = sum_scale_read(f, n, as, &s, &split) && !s.zero && !s.rough;
    if (split) expr_free(split);
    bool posreal = ok && eventually_positive(s.G, n, as) && one_signed(f, n, as);
    Expr* parts[4] = { s.F, s.A, s.B, s.E };
    for (int i = 0; i < 4 && posreal; i++) posreal = real_param(parts[i], as) || is_int(parts[i], 0);
    sum_scale_clear(&s);
    if (!posreal) return NULL;
    /* for a smooth positive monotone term the integral test and the series
     * decide together: the engine's verdict first (milliseconds), the
     * integral certificate (seconds) only when the engine is undecided */
    {
        Expr* full = sum_conv_condition(f, n, as);
        if (full) return full;
    }
    Expr* cond = NULL;
    Expr* lo = mi(1000);
    Expr* inf = ms("Infinity");
    IConvVerdict v = integrate_conv_certify(f, n, lo, inf, as, &cond);
    expr_free(lo); expr_free(inf);
    if (v == ICONV_PROVED) { if (cond) expr_free(cond); return ms("True"); }
    if (v == ICONV_DIVERGES) { if (cond) expr_free(cond); return ms("False"); }
    if (v == ICONV_CONDITIONAL && cond) return cond;
    if (cond) expr_free(cond);
    /* for a smooth positive readable term the integral test is equivalent
     * to the growth comparison the engine makes */
    return sum_conv_condition(f, n, as);
}

static Expr* t_gauss(Expr* f, Expr* n, Expr* as) {
    bool hyp = false, one = false;
    Expr* h = hyp_h(f, n, as, &hyp, &one);
    if (hyp) {
        if (!h) return NULL;              /* ratio not -> 1, or h not real */
        if (!positive_terms(f, n)) { expr_free(h); return NULL; }
        return sum_conv_canonical(ev(fn2("Greater", h, mi(1))), as);
    }
    if (!positive_terms(f, n)) return NULL;
    /* a record k^A with nothing else (F = 0, G = 1, no Log levels, no
     * exp(c k^e) level): q = (1 + 1/k)^(-A) = 1 - A/k + O(1/k^2), h = -A */
    {
        SumScale s; sum_scale_init(&s);
        Expr* split = NULL;
        bool rec = sum_scale_read(f, n, as, &s, &split) && !s.zero && !s.rough &&
                   s.npw == 0 && is_int(s.F, 0) && is_int(s.G, 1) && is_int(s.B, 0) && is_int(s.E, 0);
        if (split) expr_free(split);
        Expr* hr = rec ? ev(fn2("Times", mi(-1), cp(s.A))) : NULL;
        sum_scale_clear(&s);
        if (hr) return sum_conv_canonical(ev(fn2("Greater", hr, mi(1))), as);
    }
    Expr* q = inverse_ratio(f, n);
    Expr* c0 = limit_inf(cp(q), n);
    bool ok = c0 && is_int(c0, 1);
    if (c0) expr_free(c0);
    if (!ok) { expr_free(q); return NULL; }
    h = limit_inf(fn2("Times", cp(n), fn2("Plus", cp(q), mi(-1))), n);
    if (!h || !truthy(ev(fn2("Element", cp(h), ms("Reals"))))) { if (h) expr_free(h); expr_free(q); return NULL; }
    /* the remainder: n^(3/2) (q - 1 - h/n) -> 0 */
    Expr* rem = fn2("Times", fn2("Power", cp(n), ev(fn2("Rational", mi(3), mi(2)))),
                    fn2("Plus", fn2("Plus", q, mi(-1)),
                        fn2("Times", mi(-1), fn2("Times", cp(h), fn2("Power", cp(n), mi(-1))))));
    Expr* rl = limit_inf(rem, n);
    bool small = rl && is_int(rl, 0);
    if (rl) expr_free(rl);
    if (!small) { expr_free(h); return NULL; }
    return sum_conv_canonical(ev(fn2("Greater", h, mi(1))), as);
}

static Expr* nested_log(Expr* n, int j) {             /* L_j(n) */
    Expr* l = cp(n);
    for (int i = 0; i < j; i++) l = fn1("Log", l);
    return l;
}

static Expr* t_bertrand(Expr* f, Expr* n, Expr* as, int depth) {
    bool hyp = false, one = false;
    Expr* h = hyp_h(f, n, as, &hyp, &one);
    if (hyp) {
        /* B_k -> +oo (h > 1), -oo (h < 1), 0 (h = 1: divergent); a ratio
         * tending elsewhere than 1 sends B_k to +-oo as well */
        if (!positive_terms(f, n)) { if (h) expr_free(h); return NULL; }
        if (!one) { if (h) expr_free(h); return sum_conv_condition(f, n, as); }
        if (!h) return NULL;
        return sum_conv_canonical(ev(fn2("Greater", h, mi(1))), as);
    }
    if (!positive_terms(f, n)) return NULL;
    Expr* q = inverse_ratio(f, n);
    Expr* B = fn2("Times", cp(n), fn2("Plus", q, mi(-1)));             /* R_0 */
    for (int j = 1; j <= depth; j++)
        B = fn2("Times", nested_log(n, j), fn2("Plus", B, mi(-1)));
    Expr* L = limit_inf(B, n);
    if (!L) {
        Expr* inc = record_inconclusive(f, n, as, depth + 1);
        return inc ? by_inconclusive(inc, f, n, as) : NULL;
    }
    Expr* r = stat_decide(L, -1, f, n, as);
    expr_free(L);
    return r;
}

/* b as a function of n: an expression in n, or a pure function applied to n */
static Expr* seq_at(const Expr* seq, Expr* n, Expr* shift) {
    Expr* at = shift ? ev(fn2("Plus", cp(n), cp(shift))) : cp(n);
    Expr* r;
    if (hd(seq, "Function")) r = ev(expr_new_function(cp(seq), (Expr*[]){ at }, 1));
    else { r = ev(fn2("ReplaceAll", cp(seq), fn2("Rule", cp(n), at))); }
    return r;
}

static Expr* t_kummer(const Expr* seq, Expr* f, Expr* n, Expr* as) {
    if (!positive_terms(f, n)) return NULL;
    Expr* b = seq ? seq_at(seq, n, NULL) : cp(n);
    if (sum_conv_eventual_sign(b, n) <= 0) { expr_free(b); return NULL; }
    Expr* one = mi(1);
    Expr* b1 = seq ? seq_at(seq, n, one) : ev(fn2("Plus", cp(n), mi(1)));
    expr_free(one);
    Expr* q = inverse_ratio(f, n);
    Expr* rho = limit_inf(fn2("Plus", fn2("Times", cp(b), q), fn2("Times", mi(-1), b1)), n);
    if (!rho) {
        /* b = n, n Log n, n Log n Log Log n are Raabe and Bertrand at depth 1
         * and 2 (rho = R - 1, B_j - 1 up to positive factors): their
         * inconclusive sets from the record */
        int lv = 0;
        Expr* l1 = fn1("Log", cp(n));
        Expr* f1 = cp(n);
        Expr* f2 = ev(fn2("Times", cp(n), cp(l1)));
        Expr* f3 = ev(fn("Times", (Expr*[]){ cp(n), cp(l1), fn1("Log", cp(l1)) }, 3));
        if (expr_eq(b, f1)) lv = 1; else if (expr_eq(b, f2)) lv = 2; else if (expr_eq(b, f3)) lv = 3;
        expr_free(l1); expr_free(f1); expr_free(f2); expr_free(f3);
        expr_free(b);
        if (!lv) return NULL;
        Expr* inc = record_inconclusive(f, n, as, lv);
        return inc ? by_inconclusive(inc, f, n, as) : NULL;
    }
    if (is_sym(rho, "Infinity")) { expr_free(rho); expr_free(b); return ms("True"); }
    /* the divergence side needs Sum 1/b = oo */
    Expr* binv = ev(fn2("Power", b, mi(-1)));
    Expr* sb = sum_conv_condition(binv, n, as);              /* convergence of Sum 1/b */
    expr_free(binv);
    if (!sb) { expr_free(rho); return NULL; }
    Expr* conv;
    Expr* inconc;
    if (is_neg_inf(rho)) {
        conv = ms("False");
        inconc = cp(sb);                       /* rho < 0 decides only if Sum 1/b = oo */
    } else {
        conv = ev(fn2("Greater", cp(rho), mi(0)));
        inconc = ev(fn2("Or", fn2("Equal", cp(rho), mi(0)),
                        fn2("And", fn2("Less", cp(rho), mi(0)), cp(sb))));
    }
    expr_free(sb); expr_free(rho);
    return regions_decide(conv, inconc, f, n, as);
}

/* u integer-valued at the positive integers, structurally: integers, n,
 * sums and products of such, nonnegative integer powers, c^(linear in n with
 * integer coefficients) for an integer c >= 1. */
static bool int_valued(const Expr* u, Expr* n) {
    if (u->type == EXPR_INTEGER || u->type == EXPR_BIGINT) return true;
    if (u->type == EXPR_SYMBOL) return expr_eq((Expr*)u, n);
    if (hd(u, "Plus") || hd(u, "Times")) {
        for (size_t i = 0; i < argc(u); i++) if (!int_valued(arg(u, i), n)) return false;
        return true;
    }
    if (hd(u, "Power") && argc(u) == 2) {
        const Expr* b = arg(u, 0); const Expr* e = arg(u, 1);
        if (e->type == EXPR_INTEGER && e->data.integer >= 0) return int_valued(b, n);
        if (b->type == EXPR_INTEGER && b->data.integer >= 1) {
            /* e = a n + c, a, c integers, a >= 0 */
            Expr* ex = ev(fn1("Expand", cp(e)));
            Expr* a = ev(fn(("Coefficient"), (Expr*[]){ cp(ex), cp(n), mi(1) }, 3));
            Expr* c = ev(fn(("Coefficient"), (Expr*[]){ cp(ex), cp(n), mi(0) }, 3));
            Expr* chk = ev(fn2("Plus", cp(ex), fn2("Times", mi(-1),
                              fn2("Plus", fn2("Times", cp(a), cp(n)), cp(c)))));
            bool okk = is_int(chk, 0) && a->type == EXPR_INTEGER && a->data.integer >= 0 &&
                       c->type == EXPR_INTEGER && a->data.integer + c->data.integer >= 0;
            expr_free(ex); expr_free(a); expr_free(c); expr_free(chk);
            return okk;
        }
    }
    return false;
}

static Expr* t_condensation(const Expr* seq, Expr* f, Expr* n, Expr* as) {
    if (!positive_terms(f, n)) return NULL;
    Expr* df = ev(fn2("Plus", shift1(f, n), fn2("Times", mi(-1), cp(f))));
    int mono = sum_conv_eventual_sign(df, n);
    expr_free(df);
    if (mono >= 0 && !sum_conv_smooth_decreasing(f, n, as))
        return NULL;                                    /* not provably decreasing */
    Expr* u = seq ? seq_at(seq, n, NULL) : ev(fn2("Power", mi(2), cp(n)));
    Expr* one = mi(1);
    Expr* u1 = seq ? seq_at(seq, n, one) : ev(fn2("Power", mi(2), fn2("Plus", cp(n), mi(1))));
    expr_free(one);
    Expr* du = ev(fn2("Plus", cp(u1), fn2("Times", mi(-1), cp(u))));
    bool ok = sum_conv_eventual_sign(du, n) > 0;
    /* integer-valued at the positive integers */
    if (ok && !int_valued(u, n)) {
        Expr* q = ev(fn2("Refine", fn2("Element", cp(u), ms("Integers")),
                         fn2("And", fn2("Element", cp(n), ms("Integers")), fn2("Greater", cp(n), mi(0)))));
        ok = truthy(q);
    }
    /* Delta u(n+1) / Delta u(n) bounded */
    if (ok) {
        Expr* du1 = shift1(du, n);
        Expr* L = limit_inf(fn2("Times", du1, fn2("Power", cp(du), mi(-1))), n);
        ok = L && truthy(ev(fn1("NumericQ", cp(L))));
        if (L) expr_free(L);
    }
    Expr* res = NULL;
    if (ok) {
        Expr* fu = ev(fn2("ReplaceAll", cp(f), fn2("Rule", cp(n), cp(u))));
        Expr* g0 = fn2("Times", cp(du), fu);
        /* the condensed term in its simplest form for real n > 0: 2^(n+1) - 2^n
         * is 2^n, Log[2^n] is n Log[2] (values unchanged) */
        Expr* call = fn("Internal`CPUTimeConstrained",
                        (Expr*[]){ fn2("Simplify", g0, fn2("Greater", cp(n), mi(0))), mi(3),
                                   ms("$Failed") }, 3);
        Expr* g = ev(fn1("Quiet", call));
        if (!g || is_sym(g, "$Failed")) {
            if (g) expr_free(g);
            Expr* fu2 = ev(fn2("ReplaceAll", cp(f), fn2("Rule", cp(n), cp(u))));
            g = ev(fn2("Times", cp(du), fu2));
        }
        res = sum_conv_condition(g, n, as);
        expr_free(g);
    }
    expr_free(u); expr_free(u1); expr_free(du);
    return res;
}

static Expr* t_ermakoff(Expr* f, Expr* n, Expr* as) {
    if (!positive_terms(f, n)) return NULL;
    Expr* d = ev(fn2("D", cp(f), cp(n)));
    int s = sum_conv_eventual_sign(d, n);
    expr_free(d);
    if (s >= 0 && !sum_conv_smooth_decreasing(f, n, as)) return NULL;
    Expr* fe = ev(fn2("ReplaceAll", cp(f), fn2("Rule", cp(n), fn2("Power", ms("E"), cp(n)))));
    Expr* st = fn2("Times", fn2("Times", fn2("Power", ms("E"), cp(n)), fe), fn2("Power", cp(f), mi(-1)));
    Expr* L = limit_inf(st, n);
    if (!L) {
        /* on a record f ~ k^A Log^B LogLog^E (with any higher level), the
         * ratio E^x f(E^x)/f(x) is dominated by the first level off its
         * threshold and tends to 0 or oo -- at A = B = E = -1 it is
         * Log Log x -> oo -- so the test is conclusive everywhere */
        Expr* inc = record_inconclusive(f, n, as, 0);
        if (!inc) return NULL;
        expr_free(inc);
        return sum_conv_condition(f, n, as);
    }
    Expr* r = stat_decide(L, 1, f, n, as);
    expr_free(L);
    return r;
}

static Expr* t_dirichlet(Expr* f, Expr* n, Expr* as) {
    Expr* R = sum_conv_dirichlet_region(f, n, as);
    if (!R) return NULL;
    if (falsy(R)) { expr_free(R); return NULL; }
    return regions_sufficient(R, f, n, as);
}

/* b smooth, real, tending to a finite nonzero limit (eventually monotone
 * then, as a nonconstant Hardy-field function or a constant) */
static bool abel_factor(Expr* b, Expr* n, Expr* as) {
    if (sum_free_of(b, n)) return false;
    Expr *dec = NULL, *absn = NULL;
    bool rough = false;
    bool ok = sum_conv_record_conditions(b, n, as, &dec, &absn, &rough) && !rough;
    bool decays = dec && is_sym(dec, "True");
    if (dec) expr_free(dec);
    if (absn) expr_free(absn);
    if (!ok || decays) return false;          /* a factor tending to 0 is no Abel factor here */
    Expr* L = limit_inf(cp(b), n);
    bool fin = L && truthy(ev(fn1("NumericQ", cp(L)))) &&
               truthy(ev(fn2("Element", cp(L), ms("Reals")))) && !is_int(L, 0);
    if (L) expr_free(L);
    if (!fin) return false;
    if (real_term(b, n, as)) return true;
    Expr* rq = fn2("Element", cp(b), ms("Reals"));
    Expr* ctx = fn2("And", fn2("Element", cp(n), ms("Integers")), fn2("Greater", cp(n), mi(0)));
    Expr* full = as ? ev(fn2("And", cp(as), ctx)) : ev(ctx);
    return truthy(ev(fn2("Refine", rq, full)));
}

static Expr* t_abel(Expr* f, Expr* n, Expr* as) {
    if (!hd(f, "Times")) return NULL;
    /* the rational part as one candidate (n/(n + 1) is two factors) */
    {
        Expr* rat = mi(1); Expr* rest = mi(1);
        for (size_t i = 0; i < argc(f); i++) {
            Expr* g = arg(f, i);
            bool r = truthy(ev(fn2("PolynomialQ", cp(g), cp(n)))) ||
                     (hd(g, "Power") && argc(g) == 2 && arg(g, 1)->type == EXPR_INTEGER &&
                      truthy(ev(fn2("PolynomialQ", cp(arg(g, 0)), cp(n)))));
            if (r) rat = ev(fn2("Times", rat, cp(g))); else rest = ev(fn2("Times", rest, cp(g)));
        }
        if (!sum_free_of(rat, n) && abel_factor(rat, n, as)) {
            Expr* R = sum_conv_condition(rest, n, as);
            expr_free(rat); expr_free(rest);
            if (R && !falsy(R)) return regions_sufficient(R, f, n, as);
            if (R) expr_free(R);
        } else { expr_free(rat); expr_free(rest); }
    }
    for (size_t i = 0; i < argc(f); i++) {
        Expr* b = arg(f, i);
        if (!abel_factor(b, n, as)) continue;
        size_t m = argc(f) - 1;
        Expr** rest = malloc((m ? m : 1) * sizeof(Expr*));
        size_t w = 0;
        for (size_t j = 0; j < argc(f); j++) if (j != i) rest[w++] = cp(arg(f, j));
        Expr* a = ev(fn("Times", rest, m));
        free(rest);
        Expr* R = sum_conv_condition(a, n, as);
        expr_free(a);
        if (!R || falsy(R)) { if (R) expr_free(R); continue; }
        return regions_sufficient(R, f, n, as);
    }
    return NULL;
}

/* Heads whose values at the integers are not those of a smooth function of
 * real n (or not defined off the integers). */
static bool non_smooth(const Expr* e, Expr* n) {
    if (!e || e->type != EXPR_FUNCTION) return false;
    static const char* bad[] = { "Mod", "Floor", "Ceiling", "Round", "FractionalPart",
        "IntegerPart", "Prime", "PrimePi", "JacobiSymbol", "KroneckerSymbol",
        "DirichletCharacter", "MoebiusMu", "EulerPhi", "DivisorSigma", "Boole", "UnitStep",
        "Piecewise", "Fibonacci", "LucasL", "Max", "Min", "Abs", "Sign", "KroneckerDelta" };
    for (size_t i = 0; i < sizeof bad / sizeof bad[0]; i++)
        if (hd(e, bad[i]) && !sum_free_of((Expr*)e, n)) return true;
    /* c^g(n) with c not a positive real: (-1)^n, (-2)^n, I^n */
    if (hd(e, "Power") && argc(e) == 2 && !sum_free_of(arg(e, 1), n) && sum_free_of(arg(e, 0), n) &&
        !is_sym(arg(e, 0), "E") && !truthy(ev(fn2("Greater", cp(arg(e, 0)), mi(0)))))
        return true;
    for (size_t i = 0; i < argc(e); i++) if (non_smooth(arg(e, i), n)) return true;
    return false;
}

/* A majorant of |e| up to a constant: Sin / Cos[u] with u real -> 1,
 * E^(I r) with r real -> 1.  New expression. */
static Expr* majorant(const Expr* e, Expr* n, Expr* as) {
    if (!e || e->type != EXPR_FUNCTION) return e ? cp(e) : NULL;
    if ((hd(e, "Sin") || hd(e, "Cos")) && argc(e) == 1) {
        Expr* rq = fn2("Element", cp(arg(e, 0)), ms("Reals"));
        Expr* ctx = fn2("Greater", cp(n), mi(0));
        Expr* full = as ? ev(fn2("And", cp(as), ctx)) : ev(ctx);
        if (truthy(ev(fn2("Refine", rq, full)))) return mi(1);
    }
    if (hd(e, "Power") && argc(e) == 2 && is_sym(arg(e, 0), "E")) {
        Expr* w = arg(e, 1);
        Expr* r = ev(fn2("Times", ms("I"), cp(w)));      /* w = I r  <=>  -I w ... */
        Expr* rr = ev(fn2("Times", mi(-1), r));          /* r = -I w */
        Expr* rq = fn2("Element", cp(rr), ms("Reals"));
        Expr* ctx = fn2("Greater", cp(n), mi(0));
        Expr* full = as ? ev(fn2("And", cp(as), ctx)) : ev(ctx);
        bool imag = truthy(ev(fn2("Refine", rq, full)));
        expr_free(rr);
        if (imag) return mi(1);
    }
    size_t k = argc(e);
    Expr** a = malloc((k ? k : 1) * sizeof(Expr*));
    for (size_t i = 0; i < k; i++) a[i] = majorant(arg(e, i), n, as);
    Expr* r = ev(expr_new_function(cp(e->data.function.head), a, k));
    free(a);
    return r;
}

Expr* sum_conv_euler_maclaurin(Expr* f, Expr* n, Expr* as, Expr** where) {
    *where = NULL;
    if (!f || !n || n->type != EXPR_SYMBOL || sum_free_of(f, n) || non_smooth(f, n)) return NULL;
    unsigned long fired = mth_msg_fired_count();
    mth_msg_suppress_push();
    Expr* res = NULL;
    /* Integral |f'| < oo: every term of the expanded derivative's majorant
     * has an absolutely convergent record */
    Expr* d = ev(fn1("Expand", fn2("D", cp(f), cp(n))));
    Expr* M = ms("True");
    size_t nt = hd(d, "Plus") ? argc(d) : 1;
    for (size_t i = 0; i < nt && M; i++) {
        Expr* t = hd(d, "Plus") ? arg(d, i) : d;
        Expr* mj = majorant(t, n, as);
        Expr *dec = NULL, *absn = NULL;
        bool rough = false;
        bool ok = sum_conv_record_conditions(mj, n, as, &dec, &absn, &rough) && !rough;
        expr_free(mj);
        if (dec) expr_free(dec);
        if (!ok || !absn) { if (absn) expr_free(absn); expr_free(M); M = NULL; break; }
        M = ev(fn2("And", M, absn));
    }
    expr_free(d);
    if (M && !falsy(M)) {
        Expr* cond = NULL;
        Expr* lo = mi(1000);
        Expr* inf = ms("Infinity");
        IConvVerdict v = integrate_conv_certify(f, n, lo, inf, as, &cond);
        expr_free(lo); expr_free(inf);
        if (v == ICONV_PROVED) res = ms("True");
        else if (v == ICONV_DIVERGES) res = ms("False");
        else if (v == ICONV_CONDITIONAL && cond) { res = cond; cond = NULL; }
        if (cond) expr_free(cond);
        /* the region is handed back even when the integral is undecided:
         * the equivalence holds there regardless (EulerMaclaurinTest then
         * takes the sum's verdict from the engine) */
        *where = M; M = NULL;
    }
    if (M) expr_free(M);
    mth_msg_suppress_pop();
    mth_msg_fired_restore(fired);
    return res;
}

static Expr* t_euler_maclaurin(Expr* f, Expr* n, Expr* as) {
    Expr* where = NULL;
    Expr* ic = sum_conv_euler_maclaurin(f, n, as, &where);
    if (!ic && where) {
        /* Integral |f'| < oo holds on `where` but Integrate could not decide
         * the integral: the sum and the integral still converge together
         * there, so the sum's own verdict (the engine's) is the test's */
        Expr* full = sum_conv_condition(f, n, as);
        if (!full) { expr_free(where); return NULL; }
        Expr* inc = ev(fn1("Not", where));
        if (as) { Expr* t = ev(fn2("Refine", inc, cp(as))); inc = t; }
        if (is_sym(inc, "True")) { expr_free(inc); expr_free(full); return NULL; }
        expr_free(inc);
        return full;
    }
    if (!ic) { if (where) expr_free(where); return NULL; }
    /* proven: convergent on where && ic, divergent on where && !ic */
    Expr* conv = ev(fn2("And", cp(where), ic));
    Expr* inconc = ev(fn1("Not", where));
    return regions_decide(conv, inconc, f, n, as);
}

static Expr* t_vdc(Expr* f, Expr* n, Expr* as) {
    Expr* r = sum_conv_vdc(f, n, as, true);
    if (!r) return NULL;
    if (!hd(r, "List")) return r;                           /* the exact form */
    Expr* conv = cp(arg(r, 0));
    Expr* inconc = ev(fn2("And", fn1("Not", cp(arg(r, 0))), fn1("Not", cp(arg(r, 1)))));
    expr_free(r);
    return regions_decide(conv, inconc, f, n, as);
}

Expr* sum_conv_method_test(const SumConvMethod* m, Expr* f, Expr* n, Expr* as) {
    if (!m || !f || !n || n->type != EXPR_SYMBOL) return NULL;
    unsigned long fired = mth_msg_fired_count();
    mth_msg_suppress_push();
    Expr* r = NULL;
    switch (m->kind) {
    case SCM_RATIO: case SCM_ROOT: r = t_ratio_root(m->kind, f, n, as); break;
    case SCM_RAABE:        r = t_raabe(f, n, as); break;
    case SCM_INTEGRAL:     r = t_integral(f, n, as); break;
    case SCM_GAUSS:        r = t_gauss(f, n, as); break;
    case SCM_BERTRAND:     r = t_bertrand(f, n, as, m->depth); break;
    case SCM_KUMMER:       r = t_kummer(m->seq, f, n, as); break;
    case SCM_CONDENSATION: r = t_condensation(m->seq, f, n, as); break;
    case SCM_ERMAKOFF:     r = t_ermakoff(f, n, as); break;
    case SCM_DIRICHLET:    r = t_dirichlet(f, n, as); break;
    case SCM_ABEL:         r = t_abel(f, n, as); break;
    case SCM_EULERMACLAURIN: r = t_euler_maclaurin(f, n, as); break;
    case SCM_VANDERCORPUT: r = t_vdc(f, n, as); break;
    default:               r = NULL; break;
    }
    /* parameter values at which the term is identically 0 converge under
     * every test (n! x^n at x = 0, where the ratio statistic is 0/0) */
    if (r && !is_sym(r, "True")) {
        Expr* before = cp(r);
        r = sum_conv_add_zero_set(r, f, n);
        if (!expr_eq(before, r)) r = sum_conv_canonical(r, as);
        expr_free(before);
    }
    mth_msg_suppress_pop();
    mth_msg_fired_restore(fired);
    return r;
}
