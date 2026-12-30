/* integrate_ramanujan.c
 *
 * Half-line definite integration Integrate[f, {x, 0, Infinity}] by the
 * Mellin-transform / Ramanujan Master Theorem method.  See
 * integrate_ramanujan.h for the overview.
 *
 * Strategy (Layer 1 -- table + operational rules):
 *   Expand the integrand into additive terms.  Each term is decomposed into
 *       C * x^rho * kernel(x)
 *   where C is x-free, x^rho is a pure power (rho a number or a symbol), and
 *   kernel is a single transcendental/algebraic factor matched against a table
 *   of proven base Mellin transforms M_f(s) = Integrate[x^(s-1) f, {x,0,Inf}]:
 *
 *       Exp[c x]              -> Gamma(s) (-c)^(-s)            0 < Re s
 *       Exp[c x^2]            -> (1/2) (-c)^(-s/2) Gamma(s/2)  0 < Re s
 *       (p + q x^m)^(-a)      -> (1/m) p^(s/m-a) q^(-s/m)
 *                                 Beta(s/m, a - s/m)          0 < Re s < m Re a
 *       Cos[lam x]           -> Gamma(s) Cos(pi s/2) lam^(-s) 0 < Re s < 1
 *       Sin[lam x]           -> Gamma(s) Sin(pi s/2) lam^(-s) -1 < Re s < 1
 *       BesselJ[nu, lam x]   -> 2^(s-1) lam^(-s)
 *                                 Gamma((nu+s)/2)/Gamma((nu-s)/2+1)
 *
 *   The power prefactor sets s = rho + 1; a linear internal scaling folds into
 *   the transform (the lam^(-s) / (-c)^(-s) factors).  Each application is
 *   gated on its convergence strip (checked by Simplify: numerically for a
 *   numeric s, or against the supplied Assumptions for a symbolic s), so the
 *   result is unconditionally correct.  A removable 0*Infinity coincidence at a
 *   numeric s (e.g. Sin[x]/x at s=0) is resolved by a Limit fallback.
 *
 * Terms are summed independently: each must converge on (0, Infinity) on its
 * own (absolute convergence of each term => the sum of integrals equals the
 * integral of the sum).  A product of two transcendental kernels is a Mellin
 * convolution: the J.J case reduces to a single 2F3 (reduce_to_hypergeometric),
 * and rec_convolution closes the Bessel-product families (K.K, J.K at equal
 * scale -> Gamma ratio via Barnes/Kummer) and the exp/Gaussian x BesselJ
 * families (distinct scales -> 2F1 / 1F1).  A product of three or more
 * transcendental kernels remains out of scope -> NULL.
 *
 * Verification is symbolic and correct-by-construction: every table identity is
 * a theorem and the strip gate guarantees convergence.  No NIntegrate anywhere
 * (project rule).
 */

#include "hypergeopfq.h"   /* hyper_named_to_pfq */
#include "core.h"           /* tc_register_unwind_counter */
#include "integrate_ramanujan.h"
#include "integrate_converge.h"
#include "expr.h"
#include "eval.h"
#include "symtab.h"
#include "attr.h"
#include "sym_names.h"
#include "parse.h"
#include "arithmetic.h"

#include <stdbool.h>
#include <stdlib.h>
#include <string.h>
#include <stdio.h>
#include <math.h>

/* -------------------------------------------------------------------------
 * Small expression-construction / evaluation helpers (mirrors the idiom in
 * integrate_diffunderint.c / integrate_newton_leibniz.c).
 * ---------------------------------------------------------------------- */

static Expr* mk_sym(const char* s) { return expr_new_symbol(s); }
static Expr* mk_int(long v)        { return expr_new_integer((int64_t)v); }

static Expr* mk_fn1(const char* head, Expr* a) {
    return expr_new_function(mk_sym(head), (Expr*[]){ a }, 1);
}
static Expr* mk_fn2(const char* head, Expr* a, Expr* b) {
    return expr_new_function(mk_sym(head), (Expr*[]){ a, b }, 2);
}
static Expr* mk_fn3(const char* head, Expr* a, Expr* b, Expr* c) {
    return expr_new_function(mk_sym(head), (Expr*[]){ a, b, c }, 3);
}
static Expr* mk_fn4(const char* head, Expr* a, Expr* b, Expr* c, Expr* d) {
    return expr_new_function(mk_sym(head), (Expr*[]){ a, b, c, d }, 4);
}

/* Evaluate `call`, free the call expression, return the (owned) result. */
static Expr* eval_take(Expr* call) {
    Expr* r = evaluate(call);
    expr_free(call);
    return r;
}
static Expr* ev1(const char* name, Expr* a)          { return eval_take(mk_fn1(name, a)); }
static Expr* ev2(const char* name, Expr* a, Expr* b) { return eval_take(mk_fn2(name, a, b)); }

/* Const-friendly deep copy: recognizers hold borrowed const subexpressions. */
static Expr* cp(const Expr* e) { return expr_copy((Expr*)e); }

/* Compact algebra builders (each consumes its Expr* arguments). */
static Expr* Gamma_(Expr* z)          { return mk_fn1("Gamma", z); }
static Expr* Beta_(Expr* a, Expr* b)  { return mk_fn2("Beta", a, b); }
static Expr* Pw(Expr* b, Expr* e)     { return mk_fn2("Power", b, e); }
static Expr* Tms(Expr* a, Expr* b)    { return mk_fn2("Times", a, b); }
static Expr* Tms3(Expr* a, Expr* b, Expr* c) { return Tms(a, Tms(b, c)); }
static Expr* Pls(Expr* a, Expr* b)    { return mk_fn2("Plus", a, b); }
static Expr* Neg(Expr* e)             { return Tms(mk_int(-1), e); }
static Expr* Rat(long p, long q)      { return mk_fn2("Rational", mk_int(p), mk_int(q)); }
static Expr* Half(Expr* e)            { return Tms(Rat(1, 2), e); }   /* e/2 */
static Expr* ExpE(Expr* z)            { return Pw(mk_sym("E"), z); }
static Expr* Gt(Expr* a, Expr* b)     { return mk_fn2("Greater", a, b); }
static Expr* Lt(Expr* a, Expr* b)     { return mk_fn2("Less", a, b); }
static Expr* And2(Expr* a, Expr* b)   { return mk_fn2("And", a, b); }

static Expr* simp(Expr* e) { return ev1("Simplify", e); }
static Expr* simp2(Expr* e, Expr* as) {
    return as ? ev2("Simplify", e, cp(as)) : ev1("Simplify", e);
}
/* Structural size, for choosing the tidier of two equivalent forms. */
static long leaf_count(const Expr* e) {
    if (!e) return 0;
    if (e->type != EXPR_FUNCTION) return 1;
    long n = 1 + leaf_count(e->data.function.head);
    for (size_t i = 0; i < e->data.function.arg_count; i++)
        n += leaf_count(e->data.function.args[i]);
    return n;
}

/* Collect the distinct arguments of every Gamma[z] in `e` into args[] (borrowed
 * pointers, at most `cap`); returns the count. */
static size_t collect_gamma_args(const Expr* e, const Expr** args, size_t n, size_t cap) {
    if (!e || e->type != EXPR_FUNCTION) return n;
    const Expr* h = e->data.function.head;
    if (h->type == EXPR_SYMBOL && h->data.symbol.name == SYM_Gamma &&
        e->data.function.arg_count == 1) {
        const Expr* z = e->data.function.args[0];
        bool seen = false;
        for (size_t i = 0; i < n && !seen; i++) seen = expr_eq(args[i], z);
        if (!seen && n < cap) args[n++] = z;
    }
    n = collect_gamma_args(h, args, n, cap);
    for (size_t i = 0; i < e->data.function.arg_count; i++)
        n = collect_gamma_args(e->data.function.args[i], args, n, cap);
    return n;
}

/* Final cleanup.  The pFq reductions can leave Gamma-ratio artifacts such as
 * Gamma[1+a]/Gamma[a]; the bounded, terminating rewrite
 * Gamma[z+n] -> Pochhammer[z,n] Gamma[z] exposes them for Simplify to cancel.
 * The rewrite is applied ONLY to a Gamma whose argument differs by a nonzero
 * integer from another Gamma argument in the expression -- the only ones that
 * can cancel.  An isolated Gamma[1 - s/2] is never shifted: rewriting it to
 * (-s/2) Gamma[-s/2] cancels nothing and plants a removable singularity (the
 * value at s = 0 becomes 0 * ComplexInfinity), yet the shifted form can be the
 * smaller by leaf count -- e.g. once a loose 1/2 coefficient absorbs the -1/2 --
 * so a size tie-break alone cannot be trusted to reject it.  Among the
 * candidates (plain Simplify, and Simplify after the partnered rewrite) keep the
 * structurally smaller.  (FullSimplify would subsume this but can hang on
 * symbolic-exponent forms like (1-s)^(-nu).) */
static Expr* fullsimp2(Expr* e, Expr* as) {
    Expr* plain = as ? ev2("Simplify", cp(e), cp(as)) : ev1("Simplify", cp(e));
    enum { GCAP = 32 };
    const Expr* gargs[GCAP];
    size_t ng = collect_gamma_args(e, gargs, 0, GCAP);
    bool partnered[GCAP] = { false };
    size_t npart = 0;
    for (size_t i = 0; i < ng; i++)
        for (size_t j = i + 1; j < ng; j++) {
            if (partnered[i] && partnered[j]) continue;
            Expr* d = ev1("Expand", Pls(cp(gargs[i]), Neg(cp(gargs[j]))));
            bool shift = d && expr_is_integer_like(d) &&
                         !(d->type == EXPR_INTEGER && d->data.integer == 0);
            if (d) expr_free(d);
            if (shift) {
                if (!partnered[i]) { partnered[i] = true; npart++; }
                if (!partnered[j]) { partnered[j] = true; npart++; }
            }
        }
    Expr* norm = NULL;
    static const char* GRULE =
        "Gamma[z_ + n_Integer] :> Pochhammer[z, n] Gamma[z]";
    Expr* grule = npart ? parse_expression(GRULE) : NULL;
    if (grule) {
        /* {Gamma[g] -> (Gamma[g] //. GRULE), ...} over the partnered g only. */
        Expr** rules = malloc(npart * sizeof(Expr*));
        size_t k = 0;
        for (size_t i = 0; i < ng && rules; i++) {
            if (!partnered[i]) continue;
            Expr* rhs = ev2("ReplaceRepeated", Gamma_(cp(gargs[i])), cp(grule));
            rules[k++] = mk_fn2("Rule", Gamma_(cp(gargs[i])), rhs);
        }
        if (rules) {
            Expr* lst = expr_new_function(mk_sym("List"), rules, k);
            free(rules);
            Expr* repl = ev2("ReplaceAll", cp(e), lst);
            norm = as ? ev2("Simplify", repl, cp(as)) : ev1("Simplify", repl);
        }
        expr_free(grule);
    }
    expr_free(e);
    if (norm && (!plain || leaf_count(norm) < leaf_count(plain))) {
        if (plain) expr_free(plain);
        return norm;
    }
    if (norm) expr_free(norm);
    return plain;
}

/* True iff `e` is the compound `name[...]` (by head name). */
static bool head_name_is(const Expr* e, const char* name) {
    return e && e->type == EXPR_FUNCTION &&
           e->data.function.head->type == EXPR_SYMBOL &&
           strcmp(e->data.function.head->data.symbol.name, name) == 0;
}

/* True iff the bare symbol `name` occurs anywhere in `e`. */
static bool contains_symbol_name(const Expr* e, const char* name) {
    if (!e) return false;
    if (e->type == EXPR_SYMBOL) return strcmp(e->data.symbol.name, name) == 0;
    if (e->type != EXPR_FUNCTION) return false;
    if (contains_symbol_name(e->data.function.head, name)) return true;
    for (size_t i = 0; i < e->data.function.arg_count; i++)
        if (contains_symbol_name(e->data.function.args[i], name)) return true;
    return false;
}
static bool contains_symbol(const Expr* e, const Expr* x) {
    return x && x->type == EXPR_SYMBOL && contains_symbol_name(e, x->data.symbol.name);
}

/* Non-consuming: Simplify[e] is x-free. */
static bool free_of_x_now(const Expr* e, const Expr* x) {
    Expr* v = simp(cp((Expr*)e));
    bool f = v && !contains_symbol(v, x);
    if (v) expr_free(v);
    return f;
}
/* Non-consuming: Simplify[e] is the literal 0. */
static bool is_zero_now(const Expr* e) {
    Expr* v = simp(cp((Expr*)e));
    bool z = v && ((v->type == EXPR_INTEGER && v->data.integer == 0) ||
                   (v->type == EXPR_REAL && v->data.real == 0.0));
    if (v) expr_free(v);
    return z;
}
/* Consuming: Simplify[pred] (optionally with assumptions) is the symbol True. */
static bool prove_true(Expr* pred, Expr* as) {
    Expr* v = as ? ev2("Simplify", pred, cp(as)) : ev1("Simplify", pred);
    bool t = v && v->type == EXPR_SYMBOL && v->data.symbol.name == SYM_True;
    if (v) expr_free(v);
    return t;
}
/* Refine-based prover: discharges a nonlinear sign (b^2 > 0 from b > 0) that
 * Simplify leaves as the bare predicate.  Consumes pred. */
static bool prove_ref(Expr* pred, Expr* as) {
    Expr* v = as ? ev2("Refine", pred, cp(as)) : ev1("Refine", pred);
    bool t = v && v->type == EXPR_SYMBOL && v->data.symbol.name == SYM_True;
    if (v) expr_free(v);
    return t;
}

/* D[e, x] (non-consuming inputs; owned result). */
static Expr* dx(const Expr* e, const Expr* x) {
    return ev2("D", cp((Expr*)e), cp((Expr*)x));
}

/* A finite closed form: non-NULL and free of the infinite/indeterminate
 * sentinels the evaluator produces for divergent Gamma/Power evaluations. */
static bool is_finite_value(const Expr* e) {
    if (!e) return false;
    if (contains_symbol_name(e, "Indeterminate")) return false;
    if (contains_symbol_name(e, "ComplexInfinity")) return false;
    if (contains_symbol_name(e, "Infinity")) return false;   /* covers +/-Infinity */
    if (head_name_is(e, "DirectedInfinity")) return false;
    /* An unevaluated transform (a leftover Limit / SeriesCoefficient) is not a
     * closed value -- never return it as if finite. */
    if (contains_symbol_name(e, "Limit")) return false;
    if (contains_symbol_name(e, "SeriesCoefficient")) return false;
    return true;
}

/* a == literal 0 */
static bool is_zero_expr(const Expr* a) {
    return a && a->type == EXPR_INTEGER && a->data.integer == 0;
}
/* b == +Infinity (symbol Infinity or DirectedInfinity[1]) */
static bool is_pos_inf(const Expr* b) {
    if (!b) return false;
    if (b->type == EXPR_SYMBOL && b->data.symbol.name == SYM_Infinity) return true;
    if (head_name_is(b, "DirectedInfinity") && b->data.function.arg_count == 1) {
        Expr* d = b->data.function.args[0];
        return d->type == EXPR_INTEGER && d->data.integer == 1;
    }
    return false;
}

/* Collect multiplicative leaf factors of `T`, flattening nested Times.  Returns
 * the count written into out[] (up to cap); factors are borrowed. */
static size_t collect_factors(Expr* T, Expr** out, size_t cap, size_t n) {
    if (head_name_is(T, "Times")) {
        for (size_t i = 0; i < T->data.function.arg_count && n < cap; i++)
            n = collect_factors(T->data.function.args[i], out, cap, n);
        return n;
    }
    if (n < cap) out[n++] = T;
    return n;
}

/* If F is x or Power[x, e] with e x-free, return an owned copy of the exponent;
 * otherwise NULL. */
static Expr* x_power_exponent(const Expr* F, const Expr* x) {
    if (F->type == EXPR_SYMBOL && x->type == EXPR_SYMBOL &&
        strcmp(F->data.symbol.name, x->data.symbol.name) == 0)
        return mk_int(1);
    if (head_name_is(F, "Power") && F->data.function.arg_count == 2) {
        Expr* base = F->data.function.args[0];
        Expr* ex   = F->data.function.args[1];
        if (base->type == EXPR_SYMBOL && x->type == EXPR_SYMBOL &&
            strcmp(base->data.symbol.name, x->data.symbol.name) == 0 &&
            free_of_x_now(ex, x))
            return cp(ex);
    }
    return NULL;
}

/* The exponent argument of an exponential factor: Exp[arg] or Power[E, arg].
 * Returns a borrowed pointer, or NULL. */
static Expr* exp_exponent(const Expr* K) {
    if (head_name_is(K, "Exp") && K->data.function.arg_count == 1)
        return K->data.function.args[0];
    if (head_name_is(K, "Power") && K->data.function.arg_count == 2) {
        Expr* base = K->data.function.args[0];
        if (base->type == EXPR_SYMBOL && base->data.symbol.name == SYM_E)
            return K->data.function.args[1];
    }
    return NULL;
}

/* -------------------------------------------------------------------------
 * Base Mellin-transform recognizers.
 *
 * Each takes the kernel factor K, the variable x, and a "spectral variable"
 * sv (the transform argument s).  On a match it sets *M to M_f(sv) and *P to
 * the convergence predicate in terms of sv, both owned, and returns true.
 * sv is passed in (rather than fixed to s) so the caller can rebuild the
 * transform in a fresh symbol for the removable-point Limit fallback.
 * ---------------------------------------------------------------------- */

static bool sym_is_true(const Expr* e) {
    return e && e->type == EXPR_SYMBOL && e->data.symbol.name == SYM_True;
}

/* True iff e contains a subexpression with head `name`. */
static bool contains_head_name(const Expr* e, const char* name) {
    if (!e || e->type != EXPR_FUNCTION) return false;
    if (head_name_is(e, name)) return true;
    for (size_t i = 0; i < e->data.function.arg_count; i++)
        if (contains_head_name(e->data.function.args[i], name)) return true;
    return false;
}

/* The convergence predicate of an exponential kernel E^(c x^n) in the Mellin
 * transform x^(sv-1) E^(c x^n), for a frequency c that may be complex.
 *   Re c < 0            decay at Infinity:   0 < Re sv
 *   Re c = 0, c != 0    pure oscillation:    0 < Re sv < n   (u = x^n turns it
 *                       into x^(sv/n - 1) E^(I beta u), the Fresnel/Euler
 *                       integral, conditionally convergent on 0 < sv/n < 1)
 * A comparison such as -c > 0 is only meaningful for a real c, so the real and
 * imaginary parts are separated first: a numeric c is decided outright, a
 * symbolic c = I r (r free of I) is the oscillatory case under r real and
 * nonzero, and any other symbolic c keeps the decay rate Re(-c) > 0, which a
 * weak assumption such as a > 0 discharges through Refine. */
static Expr* exp_kernel_strip(const Expr* c, const Expr* sv, long n) {
    Expr* nq = ev1("NumericQ", cp(c));
    bool numeric = sym_is_true(nq);
    expr_free(nq);
    if (numeric) {
        Expr* re = simp(mk_fn1("Re", cp(c)));
        Expr* nre = ev1("N", cp(re));
        double r = 0; bool have = false;
        if (nre && nre->type == EXPR_REAL) { r = nre->data.real; have = true; }
        else if (nre && nre->type == EXPR_INTEGER) { r = (double)nre->data.integer; have = true; }
        if (nre) expr_free(nre);
        bool re_zero = is_zero_now(re);
        expr_free(re);
        if (re_zero && !is_zero_now(c))
            return And2(Gt(cp(sv), mk_int(0)), Lt(cp(sv), mk_int(n)));
        if (have && !re_zero && r < 0) return Gt(cp(sv), mk_int(0));
        return mk_sym("False");
    }
    Expr* r = simp(Tms(Neg(mk_sym("I")), cp((Expr*)c)));                /* c = I r */
    bool imag = !contains_symbol_name(r, "I") && !contains_head_name(r, "Complex");
    if (imag)
        return And2(And2(mk_fn2("Element", r, mk_sym("Reals")),
                         mk_fn2("Unequal", cp(r), mk_int(0))),
                    And2(Gt(cp(sv), mk_int(0)), Lt(cp(sv), mk_int(n))));
    expr_free(r);
    /* Decay: Re(-c) > 0, stated on the real part so the carried condition is
     * right for a complex rate (Refine discharges it under a > 0). */
    return And2(Gt(cp(sv), mk_int(0)), Gt(mk_fn1("Re", Neg(cp(c))), mk_int(0)));
}

/* -------------------------------------------------------------------------
 * The region of a scale parameter.
 *
 * A base transform M[K(lam x)](sv) = lam^(-sv) M[K](sv) is the substitution
 * t = lam x, which keeps the half line (0, Inf) only for lam > 0.  Stating the
 * result for lam > 0 alone is sound but silently drops the rest of the
 * parameter's domain (Sin[a x]/x is Pi/2 Sign[a] for every real a), and a
 * condition `lam > 0` is not even Boolean at a complex lam (3 I > 0).  Each
 * kernel family instead carries the region on which its integral converges and
 * the formula that holds there:
 *
 *   SCALE_REAL   the kernel oscillates and grows like e^(|Im lam| x) off the
 *                real axis (Sin, Cos, Sin^k, BesselJ): the integral exists for
 *                real lam only.  For lam < 0 the kernel's parity
 *                K(-y) = (-1)^e K(y) (e = 0 even, 1 odd, nu for BesselJ[nu, .]
 *                on the principal branch) and t = |lam| x give
 *                  M = Sign[lam]^e |lam|^(-sv) M[K](sv),   lam real.
 *   SCALE_HALF   the kernel decays for Re lam > 0 and the formula is analytic
 *                there (BesselK, Gamma[nu, .], ExpIntegralE, ArcTan, Sech):
 *                lam^(-sv) M[K](sv) by analytic continuation in lam.  A kernel
 *                with a parity extends to Re lam < 0 by reflection:
 *                  M = sigma^e (sigma lam)^(-sv) M[K](sv),  sigma = Sign[Re lam].
 *   SCALE_CUT    the kernel is analytic for lam off (-Inf, 0] (Log[1 + lam x],
 *                PolyLog[nu, -lam x], a pFq with p = q + 1): the ray lam x
 *                never meets the kernel's cut, so lam^(-sv) M[K](sv) holds on
 *                Re lam > 0 || Im lam != 0.
 *   SCALE_POS    only lam > 0 is known (a pFq with p < q), stated as
 *                Element[lam, Reals] && lam > 0 so it stays Boolean.
 *
 * Every condition is a Boolean expression for every complex lam.  At lam = 0 an
 * odd (or vanishing) kernel integrates to 0, which the formula reproduces only
 * when |lam|^(-sv) stays finite there (Re sv < 0, or sv = 0 with a Sign
 * factor); otherwise lam != 0 is part of the region.
 *
 * Inside the integration-by-parts fallback (rec_ibp) no reflection is made: the
 * kernel being differentiated need not share its derivative's parity
 * (CosIntegral[a x] tends to I Pi, not 0, for a < 0), so there the derivative's
 * scale stays on lam > 0 and rec_ibp proves the boundary term itself.
 * ---------------------------------------------------------------------- */

typedef enum { SCALE_REAL, SCALE_HALF, SCALE_CUT, SCALE_POS } ScaleKind;

/* Recursion depth of the integration-by-parts fallback (rec_ibp, below). */
static int g_mellin_ibp_depth = 0;

/* The assumptions of the current Mellin term, consulted only to recognise a
 * provably real scale (borrowed; set around the recognizer calls by
 * try_recognizers, which saves and restores it, so nesting is safe). */
static Expr* g_scale_as = NULL;

/* True iff `pred` (consumed) is proved True by Refine under g_scale_as. */
static bool scale_proves(Expr* pred) {
    Expr* v = g_scale_as ? ev2("Refine", pred, cp(g_scale_as)) : ev1("Refine", pred);
    bool t = sym_is_true(v);
    if (v) expr_free(v);
    return t;
}

/* Element[lam, Reals] && lam > 0, Boolean for a complex lam (And stops at the
 * False Element before the comparison is evaluated). */
static Expr* scale_pos_cond(const Expr* lam) {
    return And2(mk_fn2("Element", cp(lam), mk_sym("Reals")), Gt(cp(lam), mk_int(0)));
}

/* May lam = 0 stay in a real-line region?  Yes when the kernel's integral at
 * lam = 0 is 0 and the formula gives 0 there: a numeric sv with Re sv < 0
 * (|lam|^(-sv) -> 0), or sv = 0 with an odd kernel (the Sign factor -> 0).  A
 * convergence strip that admits Re sv <= 0 already forces K(0) = 0. */
static bool scale_zero_admissible(const Expr* sv, bool odd) {
    Expr* nq = ev1("NumericQ", cp(sv));
    bool numeric = sym_is_true(nq);
    expr_free(nq);
    if (!numeric) return false;
    if (is_zero_now(sv)) return odd;
    Expr* neg = ev1("N", mk_fn1("Re", cp(sv)));
    bool ok = (neg && neg->type == EXPR_REAL && neg->data.real < 0) ||
              (neg && neg->type == EXPR_INTEGER && neg->data.integer < 0);
    if (neg) expr_free(neg);
    return ok;
}

/* Parity exponent class: 0 even, 1 odd, -1 neither literal (a symbolic nu). */
static int scale_parity_class(const Expr* e) {
    if (!e) return -1;
    if (e->type == EXPR_INTEGER) return (int)(((e->data.integer % 2) + 2) % 2);
    Expr* ev = ev1("EvenQ", cp(e));
    Expr* od = ev1("OddQ", cp(e));
    int r = sym_is_true(ev) ? 0 : (sym_is_true(od) ? 1 : -1);
    expr_free(ev); expr_free(od);
    return r;
}

/* The region of the scale `lam` for a kernel of family `kind` whose parity
 * exponent is `par` (NULL: no parity).  Returns the condition (owned) and sets
 * *lam_eff (owned) -- the scale to use in place of lam in the closed form -- and
 * *factor (owned, or NULL for 1), the multiplier of the closed form. */
static Expr* scale_region(ScaleKind kind, const Expr* lam, const Expr* par,
                          const Expr* sv, Expr** lam_eff, Expr** factor) {
    *factor = NULL;
    /* A provably positive scale needs no region at all (numeric lam > 0, or a
     * lam > 0 the assumptions prove): the plain formula, unconditionally. */
    if (scale_proves(Gt(cp(lam), mk_int(0)))) {
        *lam_eff = cp(lam);
        return mk_sym("True");
    }
    if (g_mellin_ibp_depth > 0) kind = SCALE_POS;           /* see header */
    if (kind == SCALE_HALF && par &&
        scale_proves(mk_fn2("Element", cp(lam), mk_sym("Reals"))))
        kind = SCALE_REAL;                                  /* real: Abs/Sign form */
    if (kind == SCALE_REAL && !par) kind = SCALE_POS;

    int pc = scale_parity_class(par);
    switch (kind) {
    case SCALE_REAL: {
        *lam_eff = mk_fn1("Abs", cp(lam));
        Expr* sg = mk_fn1("Sign", cp(lam));
        if (pc == 0) expr_free(sg);
        else if (pc == 1) *factor = sg;
        else *factor = Pw(sg, cp(par));
        Expr* cond = mk_fn2("Element", cp(lam), mk_sym("Reals"));
        if (!scale_zero_admissible(sv, pc == 1))
            cond = And2(cond, mk_fn2("Unequal", cp(lam), mk_int(0)));
        return cond;
    }
    case SCALE_HALF: {
        if (!par) {                                         /* Re lam > 0 only */
            *lam_eff = cp(lam);
            return Gt(mk_fn1("Re", cp(lam)), mk_int(0));
        }
        Expr* sigma = mk_fn1("Sign", mk_fn1("Re", cp(lam)));
        *lam_eff = Tms(cp(sigma), cp(lam));
        if (pc == 0) expr_free(sigma);
        else if (pc == 1) *factor = sigma;
        else *factor = Pw(sigma, cp(par));
        return mk_fn2("Unequal", mk_fn1("Re", cp(lam)), mk_int(0));
    }
    case SCALE_CUT:
        *lam_eff = cp(lam);
        return mk_fn2("Or", Gt(mk_fn1("Re", cp(lam)), mk_int(0)),
                            mk_fn2("Unequal", mk_fn1("Im", cp(lam)), mk_int(0)));
    case SCALE_POS:
    default:
        *lam_eff = cp(lam);
        return scale_pos_cond(lam);
    }
}

/* M times an optional factor (consumes both). */
static Expr* scale_times(Expr* factor, Expr* M) {
    return factor ? Tms(factor, M) : M;
}

/* Exp[c x], Re(c) < 0:  M = e^{c0} Gamma(sv) (-c)^(-sv),  0 < Re sv. */
static bool rec_exp(const Expr* K, const Expr* x, const Expr* sv,
                    Expr** M, Expr** P) {
    Expr* arg = exp_exponent(K);
    if (!arg) return false;
    Expr* c1 = dx(arg, x);                                  /* linear coeff */
    if (!free_of_x_now(c1, x)) { expr_free(c1); return false; }
    Expr* c0 = simp(Pls(cp(arg), Neg(Tms(cp(c1), cp(x)))));
    if (!free_of_x_now(c0, x)) { expr_free(c1); expr_free(c0); return false; }
    *M = Tms3(ExpE(cp(c0)), Gamma_(cp(sv)),
              Pw(Neg(cp(c1)), Neg(cp(sv))));
    /* Convergence: decay (Re c < 0) or pure oscillation (exp_kernel_strip). */
    *P = exp_kernel_strip(c1, sv, 1);
    expr_free(c1); expr_free(c0);
    return true;
}

/* Exp[c x^2], Re(c) < 0:  M = e^{c0} (1/2) (-c)^(-sv/2) Gamma(sv/2). */
static bool rec_gauss(const Expr* K, const Expr* x, const Expr* sv,
                      Expr** M, Expr** P) {
    Expr* arg = exp_exponent(K);
    if (!arg) return false;
    Expr* c1d = dx(arg, x);
    Expr* c2d = dx(c1d, x);                                 /* = 2 c2 */
    if (!free_of_x_now(c2d, x) || is_zero_now(c2d)) {       /* not a pure quadratic */
        expr_free(c1d); expr_free(c2d); return false;
    }
    /* No linear cross term (a genuine e^{b x} shift would need Erf). */
    Expr* cross = simp(Pls(cp(c1d), Neg(Tms(cp(c2d), cp(x)))));
    bool bad = !is_zero_now(cross);
    expr_free(cross);
    if (bad) { expr_free(c1d); expr_free(c2d); return false; }
    Expr* c2 = simp(Half(cp(c2d)));
    Expr* c0 = simp(Pls(cp(arg),
                        Neg(Tms(cp(c2), Pw(cp(x), mk_int(2))))));
    if (!free_of_x_now(c0, x)) {
        expr_free(c1d); expr_free(c2d); expr_free(c2); expr_free(c0); return false;
    }
    *M = Tms(ExpE(cp(c0)),
             Tms3(Rat(1, 2), Pw(Neg(cp(c2)), Neg(Half(cp(sv)))),
                  Gamma_(Half(cp(sv)))));
    /* Convergence: decay (Re c < 0) or pure oscillation (exp_kernel_strip). */
    *P = exp_kernel_strip(c2, sv, 2);
    expr_free(c1d); expr_free(c2d); expr_free(c2); expr_free(c0);
    return true;
}

/* (p + q x^m)^(-a), p,q > 0, m > 0:
 *   M = (1/m) p^(sv/m - a) q^(-sv/m) Beta(sv/m, a - sv/m),  0 < Re sv < m Re a. */
static bool rec_algebraic(const Expr* K, const Expr* x, const Expr* sv,
                          Expr** M, Expr** P) {
    if (!head_name_is(K, "Power") || K->data.function.arg_count != 2) return false;
    Expr* base = K->data.function.args[0];
    Expr* exp  = K->data.function.args[1];
    if (!free_of_x_now(exp, x)) return false;
    if (!head_name_is(base, "Plus")) return false;         /* need a constant term */
    Expr* a = simp(Neg(cp(exp)));                   /* a = -exp */

    /* Split base = (x-free part p) + (single x-part). */
    Expr* p = mk_int(0);
    Expr* xpart = NULL;
    for (size_t i = 0; i < base->data.function.arg_count; i++) {
        Expr* ai = base->data.function.args[i];
        if (free_of_x_now(ai, x)) { p = Pls(p, cp(ai)); continue; }
        if (xpart) { expr_free(p); expr_free(a); return false; }   /* two x-parts */
        xpart = ai;                                        /* borrow */
    }
    p = simp(p);
    if (!xpart || is_zero_now(p)) { expr_free(p); expr_free(a); return false; }

    /* Parse xpart = q x^m. */
    Expr* facs[32];
    size_t nf = collect_factors(xpart, facs, 32, 0);
    Expr* q = mk_int(1);
    Expr* m = NULL;
    for (size_t i = 0; i < nf; i++) {
        Expr* F = facs[i];
        if (free_of_x_now(F, x)) { q = Tms(q, cp(F)); continue; }
        Expr* e = x_power_exponent(F, x);
        if (!e || m) { if (e) expr_free(e); expr_free(q); if (m) expr_free(m);
                       expr_free(p); expr_free(a); return false; }
        m = e;
    }
    q = simp(q);
    if (!m || !prove_true(Gt(cp(m), mk_int(0)), NULL)) {
        if (m) { expr_free(m); } expr_free(q); expr_free(p); expr_free(a); return false;
    }

    Expr* sm = simp(Tms(cp(sv), Pw(cp(m), mk_int(-1))));   /* s/m */
    Expr* strip = And2(Gt(cp(sm), mk_int(0)), Lt(cp(sm), cp(a)));
    /* Region of the coefficients.  For x in (0, Inf) the base p + q x^m runs
     * along the ray from p in the direction q.
     *  - p, q > 0 (proved, or numeric): the plain formula, unconditionally.
     *  - integer exponent: only a zero of the base on the ray matters (no
     *    cut), i.e. p/q on (-Inf, 0]; off it, p^(-a) (1 + (q/p) x^m)^(-a) is the
     *    integrand and rotating the contour gives
     *      (1/m) p^(-a) (p/q)^(s/m) Beta(s/m, a - s/m),
     *    the region being q != 0 && (Re[p/q] > 0 || Im[p/q] != 0)  (for
     *    1/(x^2 + a^2): a not on the imaginary axis, Pi/(2 Sqrt[a^2])).
     *  - otherwise the principal power has a cut: Re p > 0 && Re q >= 0 &&
     *    q != 0 keeps the base in the right half-plane (no cut crossing) and
     *    makes Arg p - Arg q lie in (-Pi, Pi), so p^(s/m - a) q^(-s/m) is the
     *    same value.  (Exact for real p, q; sufficient for complex ones.) */
    Expr* gp = scale_proves(And2(Gt(cp(p), mk_int(0)), Gt(cp(q), mk_int(0))))
             ? mk_sym("True") : NULL;
    bool int_exp = a->type == EXPR_INTEGER;
    if (!gp && int_exp) {
        Expr* r = simp(Tms(cp(p), Pw(cp(q), mk_int(-1))));             /* p/q */
        *M = Tms(Pw(cp(m), mk_int(-1)),
                 Tms3(Pw(cp(p), Neg(cp(a))),
                      Pw(r, cp(sm)),
                      Beta_(cp(sm), Pls(cp(a), Neg(cp(sm))))));
        Expr* rr = simp(Tms(cp(p), Pw(cp(q), mk_int(-1))));
        gp = And2(mk_fn2("Unequal", cp(q), mk_int(0)),
                  mk_fn2("Or", Gt(mk_fn1("Re", cp(rr)), mk_int(0)),
                               mk_fn2("Unequal", mk_fn1("Im", cp(rr)), mk_int(0))));
        expr_free(rr);
    } else {
        *M = Tms(Pw(cp(m), mk_int(-1)),
                 Tms3(Pw(cp(p), Pls(cp(sm), Neg(cp(a)))),
                      Pw(cp(q), Neg(cp(sm))),
                      Beta_(cp(sm), Pls(cp(a), Neg(cp(sm))))));
        if (!gp)
            gp = And2(And2(Gt(mk_fn1("Re", cp(p)), mk_int(0)),
                           mk_fn2("GreaterEqual", mk_fn1("Re", cp(q)), mk_int(0))),
                      mk_fn2("Unequal", cp(q), mk_int(0)));
    }
    *P = And2(gp, strip);
    expr_free(p); expr_free(a); expr_free(q); expr_free(m); expr_free(sm);
    return true;
}

/* Cos[lam x] / Sin[lam x], lam > 0:
 *   Sin: M = pi / (2 Cos(pi sv/2) Gamma(1-sv)) lam^(-sv),  -1 < Re sv < 1
 *   Cos: M = pi / (2 Sin(pi sv/2) Gamma(1-sv)) lam^(-sv),   0 < Re sv < 1
 * These are the reflection-formula rewrites of Gamma(sv) Sin/Cos(pi sv/2):
 * using Gamma(sv) = pi/(Sin(pi sv) Gamma(1-sv)) and Sin(pi sv) =
 * 2 Sin(pi sv/2) Cos(pi sv/2), the transform becomes a form with NO removable
 * 0*Infinity coincidence (the Sin[x]/x value pi/2 falls out directly at sv=0,
 * where Gamma(sv) Sin(pi sv/2) would need a limit the engine cannot take). */
static bool rec_trig(const Expr* K, const Expr* x, const Expr* sv,
                     Expr** M, Expr** P) {
    bool is_sin = head_name_is(K, "Sin");
    bool is_cos = head_name_is(K, "Cos");
    if ((!is_sin && !is_cos) || K->data.function.arg_count != 1) return false;
    Expr* arg = K->data.function.args[0];
    Expr* lam = dx(arg, x);
    if (!free_of_x_now(lam, x)) { expr_free(lam); return false; }
    Expr* cross = simp(Pls(cp(arg), Neg(Tms(cp(lam), cp(x)))));
    bool bad = !is_zero_now(cross);                        /* no constant phase */
    expr_free(cross);
    if (bad) { expr_free(lam); return false; }
    Expr* trig = is_sin                                    /* denominator trig */
        ? mk_fn1("Cos", Half(Tms(mk_sym("Pi"), cp(sv))))
        : mk_fn1("Sin", Half(Tms(mk_sym("Pi"), cp(sv))));
    Expr* denom = Tms3(mk_int(2), trig, Gamma_(Pls(mk_int(1), Neg(cp(sv)))));
    /* Real lam only (growth off the axis); Sin odd, Cos even. */
    Expr *leff = NULL, *fac = NULL;
    Expr* par = mk_int(is_sin ? 1 : 0);
    Expr* reg = scale_region(SCALE_REAL, lam, par, sv, &leff, &fac);
    expr_free(par);
    *M = scale_times(fac, Tms3(mk_sym("Pi"), Pw(denom, mk_int(-1)),
                               Pw(leff, Neg(cp(sv)))));
    *P = And2(reg,
              And2(Gt(cp(sv), mk_int(is_sin ? -1 : 0)),
                   Lt(cp(sv), mk_int(1))));
    expr_free(lam);
    return true;
}

/* BesselJ[nu, lam x], lam > 0:
 *   M = 2^(sv-1) lam^(-sv) Gamma((nu+sv)/2)/Gamma((nu-sv)/2+1);
 *   -Re nu < Re sv < 3/2. */
static bool rec_bessel(const Expr* K, const Expr* x, const Expr* sv,
                       Expr** M, Expr** P) {
    if (!head_name_is(K, "BesselJ") || K->data.function.arg_count != 2) return false;
    Expr* nu  = K->data.function.args[0];
    Expr* arg = K->data.function.args[1];
    if (!free_of_x_now(nu, x)) return false;
    Expr* lam = dx(arg, x);
    if (!free_of_x_now(lam, x)) { expr_free(lam); return false; }
    Expr* cross = simp(Pls(cp(arg), Neg(Tms(cp(lam), cp(x)))));
    bool bad = !is_zero_now(cross);
    expr_free(cross);
    if (bad) { expr_free(lam); return false; }
    /* Real lam only; J_nu(-y) = (-1)^nu J_nu(y) on the principal branch. */
    Expr *leff = NULL, *fac = NULL;
    Expr* reg = scale_region(SCALE_REAL, lam, nu, sv, &leff, &fac);
    *M = scale_times(fac, Tms3(Pw(mk_int(2), Pls(cp(sv), mk_int(-1))),
              Pw(leff, Neg(cp(sv))),
              Tms(Gamma_(Half(Pls(cp(nu), cp(sv)))),
                  Pw(Gamma_(Pls(Half(Pls(cp(nu), Neg(cp(sv)))),
                                mk_int(1))),
                     mk_int(-1)))));
    *P = And2(reg,
              And2(Gt(cp(sv), Neg(cp(nu))),
                   Lt(cp(sv), Rat(3, 2))));
    expr_free(lam);
    return true;
}

/* BesselK[nu, lam x], lam > 0:  (the modified Bessel K is a cancelling
 * combination of two individually-divergent series, so it has no single-pFq RMT
 * reduction -- a dedicated base transform, like rec_bessel for BesselJ.)
 *   M = 2^(sv-2) lam^(-sv) Gamma((sv+nu)/2) Gamma((sv-nu)/2),  Re sv > |Re nu|.
 * The two Gamma-argument positivity conditions (sv+nu > 0 && sv-nu > 0) are
 * exactly Re sv > |Re nu| and reduce to sv > 0 at nu = 0. */
static bool rec_besselk(const Expr* K, const Expr* x, const Expr* sv,
                        Expr** M, Expr** P) {
    if (!head_name_is(K, "BesselK") || K->data.function.arg_count != 2) return false;
    Expr* nu  = K->data.function.args[0];
    Expr* arg = K->data.function.args[1];
    if (!free_of_x_now(nu, x)) return false;
    Expr* lam = dx(arg, x);
    if (!free_of_x_now(lam, x)) { expr_free(lam); return false; }
    Expr* cross = simp(Pls(cp(arg), Neg(Tms(cp(lam), cp(x)))));
    bool bad = !is_zero_now(cross);
    expr_free(cross);
    if (bad) { expr_free(lam); return false; }
    /* K_nu(lam x) decays for Re lam > 0, where lam^(-sv) is analytic. */
    Expr *leff = NULL, *fac = NULL;
    Expr* reg = scale_region(SCALE_HALF, lam, NULL, sv, &leff, &fac);
    *M = Tms3(Pw(mk_int(2), Pls(cp(sv), mk_int(-2))),
              Pw(leff, Neg(cp(sv))),
              Tms(Gamma_(Half(Pls(cp(sv), cp(nu)))),
                  Gamma_(Half(Pls(cp(sv), Neg(cp(nu)))))));
    *P = And2(reg,
              And2(Gt(Pls(cp(sv), cp(nu)), mk_int(0)),
                   Gt(Pls(cp(sv), Neg(cp(nu))), mk_int(0))));
    expr_free(lam);
    return true;
}

/* Log[1 + lam x], lam > 0:  M = pi/(sv Sin(pi sv)) lam^(-sv),  -1 < Re sv < 0.
 * (From Integrate[x^s/(1+x)] = -pi/Sin(pi s) by parts.) */
static bool rec_log(const Expr* K, const Expr* x, const Expr* sv,
                    Expr** M, Expr** P) {
    if (!head_name_is(K, "Log") || K->data.function.arg_count != 1) return false;
    Expr* arg = K->data.function.args[0];
    if (!head_name_is(arg, "Plus")) return false;             /* need 1 + lam x */
    Expr* c = mk_int(0);
    Expr* xpart = NULL;
    for (size_t i = 0; i < arg->data.function.arg_count; i++) {
        Expr* ai = arg->data.function.args[i];
        if (free_of_x_now(ai, x)) { c = Pls(c, cp(ai)); continue; }
        if (xpart) { expr_free(c); return false; }
        xpart = ai;
    }
    c = simp(c);
    bool c_is_one = c->type == EXPR_INTEGER && c->data.integer == 1;
    expr_free(c);
    if (!xpart || !c_is_one) return false;                    /* constant term must be 1 */
    Expr* lam = dx(xpart, x);
    if (!free_of_x_now(lam, x)) { expr_free(lam); return false; }
    Expr* cross = simp(Pls(cp(xpart), Neg(Tms(cp(lam), cp(x)))));
    bool bad = !is_zero_now(cross);                           /* xpart == lam x, linear */
    expr_free(cross);
    if (bad) { expr_free(lam); return false; }
    /* 1 + lam x avoids the Log cut for every lam off (-Inf, 0]. */
    Expr *leff = NULL, *fac = NULL;
    Expr* reg = scale_region(SCALE_CUT, lam, NULL, sv, &leff, &fac);
    Expr* denom = Tms(cp(sv), mk_fn1("Sin", Tms(mk_sym("Pi"), cp(sv))));
    *M = Tms3(mk_sym("Pi"), Pw(denom, mk_int(-1)), Pw(leff, Neg(cp(sv))));
    *P = And2(reg,
              And2(Gt(cp(sv), mk_int(-1)), Lt(cp(sv), mk_int(0))));
    expr_free(lam);
    return true;
}

/* ArcTan[lam x], lam > 0:  M = -pi/(2 sv Cos(pi sv/2)) lam^(-sv),  -1 < Re sv < 0. */
static bool rec_arctan(const Expr* K, const Expr* x, const Expr* sv,
                       Expr** M, Expr** P) {
    if (!head_name_is(K, "ArcTan") || K->data.function.arg_count != 1) return false;
    Expr* arg = K->data.function.args[0];
    Expr* lam = dx(arg, x);
    if (!free_of_x_now(lam, x)) { expr_free(lam); return false; }
    Expr* cross = simp(Pls(cp(arg), Neg(Tms(cp(lam), cp(x)))));
    bool bad = !is_zero_now(cross);                           /* no constant phase */
    expr_free(cross);
    if (bad) { expr_free(lam); return false; }
    /* Analytic for Re lam > 0 (the ray lam x misses the cuts on the imaginary
     * axis); odd, so Re lam < 0 follows by reflection. */
    Expr *leff = NULL, *fac = NULL;
    Expr* par = mk_int(1);
    Expr* reg = scale_region(SCALE_HALF, lam, par, sv, &leff, &fac);
    expr_free(par);
    Expr* denom = Tms3(mk_int(2), cp(sv),
                       mk_fn1("Cos", Half(Tms(mk_sym("Pi"), cp(sv)))));
    *M = scale_times(fac, Tms3(mk_int(-1),
              Tms(mk_sym("Pi"), Pw(denom, mk_int(-1))),
              Pw(leff, Neg(cp(sv)))));
    *P = And2(reg,
              And2(Gt(cp(sv), mk_int(-1)), Lt(cp(sv), mk_int(0))));
    expr_free(lam);
    return true;
}

/* AiryAi[lam x], lam > 0:  (Ai is a cancelling combination of two 0F1 series,
 * individually divergent -- a dedicated base transform, not an RMT reduction.)
 *   M = lam^(-sv) Gamma(sv) / (3^((sv+2)/3) Gamma((sv+2)/3)),  Re sv > 0.
 * (Check: sv = 1 gives Integrate[AiryAi[x], {x,0,Infinity}] = 1/3.) */
static bool rec_airy(const Expr* K, const Expr* x, const Expr* sv,
                     Expr** M, Expr** P) {
    if (!head_name_is(K, "AiryAi") || K->data.function.arg_count != 1) return false;
    Expr* arg = K->data.function.args[0];
    Expr* lam = dx(arg, x);
    if (!free_of_x_now(lam, x)) { expr_free(lam); return false; }
    Expr* cross = simp(Pls(cp(arg), Neg(Tms(cp(lam), cp(x)))));
    bool bad = !is_zero_now(cross);
    expr_free(cross);
    if (bad) { expr_free(lam); return false; }
    Expr* sp2o3 = Tms(Pls(cp(sv), mk_int(2)), Rat(1, 3));      /* (sv+2)/3 */
    *M = Tms3(Pw(cp(lam), Neg(cp(sv))),
              Gamma_(cp(sv)),
              Pw(Tms(Pw(mk_int(3), cp(sp2o3)), Gamma_(cp(sp2o3))), mk_int(-1)));
    /* AiryAi decays only in the sector |Arg z| < Pi/3; the positive axis is
     * stated (Boolean at a complex lam). */
    Expr *leff = NULL, *fac = NULL;
    Expr* reg = scale_region(SCALE_POS, lam, NULL, sv, &leff, &fac);
    expr_free(leff);
    *P = And2(reg, Gt(cp(sv), mk_int(0)));
    expr_free(lam); expr_free(sp2o3);
    return true;
}

/* Gamma[nu, lam x] -- the upper incomplete gamma, lam > 0:
 *   M = lam^(-sv) Gamma(sv + nu) / sv,   Re sv > 0 && Re(sv + nu) > 0.
 * Derivation (operational calculus / IBP): d/dx Gamma(nu, x) = -x^(nu-1) e^(-x),
 * so M_Gamma(sv) = -(1/sv) M_{Gamma'}(sv+1) = -(1/sv)(-Gamma(sv+nu))
 *               = Gamma(sv+nu)/sv.
 * A dedicated recognizer rather than the rec_ibp fallback, which cannot absorb
 * the x^(nu-1) monomial that the derivative introduces.  The strip is the x->0
 * convergence: the constant term Gamma(nu) needs Re sv > 0, the leading
 * -x^nu/nu term needs Re(sv+nu) > 0.  (The two-argument head distinguishes the
 * incomplete gamma from the complete Gamma[nu], which is a plain constant.) */
static bool rec_gamma_upper(const Expr* K, const Expr* x, const Expr* sv,
                            Expr** M, Expr** P) {
    if (!head_name_is(K, "Gamma") || K->data.function.arg_count != 2) return false;
    Expr* nu  = K->data.function.args[0];
    Expr* arg = K->data.function.args[1];
    if (!free_of_x_now(nu, x)) return false;
    Expr* lam = dx(arg, x);
    if (!free_of_x_now(lam, x)) { expr_free(lam); return false; }
    Expr* cross = simp(Pls(cp(arg), Neg(Tms(cp(lam), cp(x)))));
    bool bad = !is_zero_now(cross);
    expr_free(cross);
    if (bad) { expr_free(lam); return false; }
    Expr *leff = NULL, *fac = NULL;                     /* decays on Re lam > 0 */
    Expr* reg = scale_region(SCALE_HALF, lam, NULL, sv, &leff, &fac);
    *M = Tms3(Pw(leff, Neg(cp(sv))),
              Gamma_(Pls(cp(sv), cp(nu))),
              Pw(cp(sv), mk_int(-1)));
    *P = And2(reg,
              And2(Gt(cp(sv), mk_int(0)),
                   Gt(Pls(cp(sv), cp(nu)), mk_int(0))));
    expr_free(lam);
    return true;
}

/* HypergeometricPFQ[{a1..ap}, {b1..bq}, -lam x], lam > 0, p <= q+1:
 *   M = (prod_j Gamma(b_j) / prod_i Gamma(a_i)) Gamma(sv)
 *        (prod_i Gamma(a_i - sv) / prod_j Gamma(b_j - sv)) lam^(-sv),
 *   0 < Re sv < min_i Re a_i.
 * This is the Ramanujan Master Theorem applied to the pFq power series:
 *   pFq(-lam x) = sum (-1)^k phi(k) (lam x)^k / k!,  phi(k) = prod (a_i)_k / prod (b_j)_k,
 *   giving  Integrate[x^(sv-1) pFq] = Gamma(sv) phi(-sv) lam^(-sv). */
static bool rec_pfq_core(const Expr* K, const Expr* x, const Expr* sv,
                         Expr** M, Expr** P);

/* Hypergeometric0F1/1F1/2F1 are the pFq they stand for (they keep their own
 * head when unevaluated). */
static bool rec_pfq(const Expr* K, const Expr* x, const Expr* sv,
                    Expr** M, Expr** P) {
    Expr* pfq = hyper_named_to_pfq(K);
    if (!pfq) return rec_pfq_core(K, x, sv, M, P);
    bool ok = rec_pfq_core(pfq, x, sv, M, P);
    expr_free(pfq);
    return ok;
}

static bool rec_pfq_core(const Expr* K, const Expr* x, const Expr* sv,
                         Expr** M, Expr** P) {
    /* Integrate`RMTPFQ is the inert pFq reduce_to_hypergeometric writes: a live
     * HypergeometricPFQ would evaluate straight back to its closed form
     * (1F1(1/2;3/2;-x) is the error function) before this recognizer saw it. */
    if ((!head_name_is(K, "HypergeometricPFQ") && !head_name_is(K, "Integrate`RMTPFQ")) ||
        K->data.function.arg_count != 3)
        return false;
    Expr* as  = K->data.function.args[0];
    Expr* bs  = K->data.function.args[1];
    Expr* arg = K->data.function.args[2];
    if (!head_name_is(as, "List") || !head_name_is(bs, "List")) return false;
    if (as->data.function.arg_count > bs->data.function.arg_count + 1) return false;
    if (!free_of_x_now(as, x) || !free_of_x_now(bs, x)) return false;
    Expr* c1 = dx(arg, x);
    if (!free_of_x_now(c1, x)) { expr_free(c1); return false; }
    Expr* cross = simp(Pls(cp(arg), Neg(Tms(cp(c1), cp(x)))));
    bool bad = !is_zero_now(cross);                           /* arg == c1 x, linear */
    expr_free(cross);
    if (bad) { expr_free(c1); return false; }
    Expr* lam = simp(Neg(cp(c1)));                            /* arg = -lam x, lam > 0 */
    expr_free(c1);

    Expr* prod = Gamma_(cp(sv));                              /* Gamma(sv) */
    Expr* smin = NULL;                                        /* strip: sv < a_i, all i */
    for (size_t i = 0; i < as->data.function.arg_count; i++) {
        Expr* ai = as->data.function.args[i];
        prod = Tms(prod, Gamma_(Pls(cp(ai), Neg(cp(sv)))));   /* Gamma(a_i - sv) */
        prod = Tms(prod, Pw(Gamma_(cp(ai)), mk_int(-1)));     /* / Gamma(a_i)    */
        Expr* ci = Lt(cp(sv), cp(ai));
        smin = smin ? And2(smin, ci) : ci;
    }
    for (size_t j = 0; j < bs->data.function.arg_count; j++) {
        Expr* bj = bs->data.function.args[j];
        prod = Tms(prod, Gamma_(cp(bj)));                     /* Gamma(b_j)      */
        prod = Tms(prod, Pw(Gamma_(Pls(cp(bj), Neg(cp(sv)))), mk_int(-1)));
    }                                                         /* / Gamma(b_j-sv) */
    /* Scale region by growth class: p = q + 1 decays algebraically and has
     * its cut on [1, Inf), so the ray -lam x avoids it for lam off (-Inf, 0];
     * p = q (1F1-like) carries an e^(-lam x) term, so Re lam > 0; p < q
     * (0F1 ~ Bessel J of 2 Sqrt[lam x]) is only known for lam > 0. */
    size_t np = as->data.function.arg_count, nq = bs->data.function.arg_count;
    ScaleKind kind = (np == nq + 1) ? SCALE_CUT : (np == nq ? SCALE_HALF : SCALE_POS);
    Expr *leff = NULL, *fac = NULL;
    Expr* reg = scale_region(kind, lam, NULL, sv, &leff, &fac);
    *M = Tms(prod, Pw(leff, Neg(cp(sv))));
    Expr* pos = Gt(cp(sv), mk_int(0));
    *P = And2(reg, smin ? And2(pos, smin) : pos);
    expr_free(lam);
    return true;
}

/* PolyLog[nu, -lam x], lam > 0:  M = pi (-sv)^(-nu) lam^(-sv) / Sin(pi sv),
 *   -1 < Re sv < 0.
 * From the Fermi-Dirac / Bose integral representation
 *   -Li_nu(-x) = (1/Gamma(nu)) Integrate[t^(nu-1) x/(e^t+x), {t,0,Inf}]
 * with Integrate[x^s/(beta+x), {x,0,Inf}] = -beta^s pi/Sin(pi s).  Consistency:
 * at nu=1, -Li_1(-x)=Log(1+x) and the transform reduces to rec_log's. */
static bool rec_polylog(const Expr* K, const Expr* x, const Expr* sv,
                        Expr** M, Expr** P) {
    if (!head_name_is(K, "PolyLog") || K->data.function.arg_count != 2) return false;
    Expr* nu  = K->data.function.args[0];
    Expr* arg = K->data.function.args[1];
    if (!free_of_x_now(nu, x)) return false;
    Expr* c1 = dx(arg, x);
    if (!free_of_x_now(c1, x)) { expr_free(c1); return false; }
    Expr* cross = simp(Pls(cp(arg), Neg(Tms(cp(c1), cp(x)))));
    bool bad = !is_zero_now(cross);                           /* arg == c1 x, linear */
    expr_free(cross);
    if (bad) { expr_free(c1); return false; }
    Expr* lam = simp(Neg(cp(c1)));                            /* arg = -lam x, lam > 0 */
    expr_free(c1);
    /* -lam x misses the PolyLog cut [1, Inf) for lam off (-Inf, 0]. */
    Expr *leff = NULL, *fac = NULL;
    Expr* reg = scale_region(SCALE_CUT, lam, NULL, sv, &leff, &fac);
    Expr* denom = mk_fn1("Sin", Tms(mk_sym("Pi"), cp(sv)));
    *M = Tms(mk_sym("Pi"),
             Tms(Pw(Neg(cp(sv)), Neg(cp(nu))),
                 Tms(Pw(leff, Neg(cp(sv))), Pw(denom, mk_int(-1)))));
    *P = And2(reg,
              And2(Gt(cp(sv), mk_int(-1)), Lt(cp(sv), mk_int(0))));
    expr_free(lam);
    return true;
}

/* -------------------------------------------------------------------------
 * Interval-arithmetic bound prover -- the assumption gate for a SYMBOLIC
 * fugacity in the exponential-geometric kernel below.
 *
 * The built-in assumption engine (Simplify[pred, as]) discharges only a
 * predicate that syntactically matches an assumption atom: from `0 < z < 1` it
 * proves neither `1/z > 0` (reciprocal sign) nor `-1 <= -z <= 1` (strict ->
 * nonstrict + transitivity).  So no reformulation of prove_true closes the
 * general Bose integral 1/(z^-1 e^x - 1) with a symbolic z.
 *
 * Instead we prove the two sign / interval conditions on A_eff and gamma' by a
 * small, sound interval evaluation over the parameter box read off the
 * Assumptions.  Interval arithmetic yields a guaranteed ENCLOSURE of the true
 * value set, so a proof is never a false positive; a dependency (a symbol
 * occurring more than once) only widens the enclosure, which can at worst make
 * the gate decline -- it can never wrongly accept.  Endpoint openness is
 * tracked (and propagated conservatively) so a strict bound `gamma' > -1` --
 * needed to exclude the Bose boundary z = 1 where the convergence strip changes
 * -- can be certified from an open assumption box.
 * ---------------------------------------------------------------------- */

typedef struct { double lo, hi; bool lo_open, hi_open; } Iv;

/* Machine value of a concrete numeric expression (Integer/Real/Rational/...),
 * else false for a symbolic one. */
static bool num_dbl(const Expr* e, double* out) {
    Expr* n = ev1("N", cp(e));
    bool ok = false;
    if (n) {
        if (n->type == EXPR_INTEGER) { *out = (double)n->data.integer; ok = true; }
        else if (n->type == EXPR_REAL) { *out = n->data.real; ok = true; }
        expr_free(n);
    }
    return ok;
}

/* Tighten `iv` by one binary relation.  `op` is a comparison head; the relation
 * is (sym op c) when sym_on_left, else (c op sym). */
static void iv_tighten(Iv* iv, const char* op, double c, bool sym_on_left) {
    bool lt = (op == SYM_Less || op == SYM_LessEqual);
    bool gt = (op == SYM_Greater || op == SYM_GreaterEqual);
    bool strict = (op == SYM_Less || op == SYM_Greater);
    if (!lt && !gt) return;
    bool upper = sym_on_left ? lt : gt;              /* sym < c => c bounds above */
    if (upper) {
        if (c < iv->hi) { iv->hi = c; iv->hi_open = strict; }
        else if (c == iv->hi && strict) iv->hi_open = true;
    } else {
        if (c > iv->lo) { iv->lo = c; iv->lo_open = strict; }
        else if (c == iv->lo && strict) iv->lo_open = true;
    }
}

/* Read the tightest box [lo, hi] the Assumptions impose on the bare symbol
 * `sym` (And/List conjunctions, chained Inequality, the four binary relations).
 * Returns the box; an absent bound stays +-inf (open at infinity). */
static Iv sym_bound(const Expr* fact, const char* sym) {
    Iv iv = { -HUGE_VAL, HUGE_VAL, true, true };
    if (!fact || fact->type != EXPR_FUNCTION) return iv;
    const Expr* head = fact->data.function.head;
    if (head->type != EXPR_SYMBOL) return iv;
    const char* h = head->data.symbol.name;
    size_t ac = fact->data.function.arg_count;
    if (h == SYM_And || h == SYM_List) {
        for (size_t i = 0; i < ac; i++) {
            Iv sub = sym_bound(fact->data.function.args[i], sym);
            if (sub.lo > iv.lo) { iv.lo = sub.lo; iv.lo_open = sub.lo_open; }
            else if (sub.lo == iv.lo && sub.lo_open) iv.lo_open = true;
            if (sub.hi < iv.hi) { iv.hi = sub.hi; iv.hi_open = sub.hi_open; }
            else if (sub.hi == iv.hi && sub.hi_open) iv.hi_open = true;
        }
        return iv;
    }
    if (h == SYM_Inequality && ac >= 3) {
        for (size_t i = 0; i + 2 < ac; i += 2) {
            Expr* L = fact->data.function.args[i];
            Expr* opE = fact->data.function.args[i + 1];
            Expr* R = fact->data.function.args[i + 2];
            double c;
            if (opE->type != EXPR_SYMBOL) continue;
            if (L->type == EXPR_SYMBOL && strcmp(L->data.symbol.name, sym) == 0 && num_dbl(R, &c))
                iv_tighten(&iv, opE->data.symbol.name, c, true);
            else if (R->type == EXPR_SYMBOL && strcmp(R->data.symbol.name, sym) == 0 && num_dbl(L, &c))
                iv_tighten(&iv, opE->data.symbol.name, c, false);
        }
        return iv;
    }
    if (ac == 2) {
        Expr* L = fact->data.function.args[0];
        Expr* R = fact->data.function.args[1];
        double c;
        if (L->type == EXPR_SYMBOL && strcmp(L->data.symbol.name, sym) == 0 && num_dbl(R, &c))
            iv_tighten(&iv, h, c, true);
        else if (R->type == EXPR_SYMBOL && strcmp(R->data.symbol.name, sym) == 0 && num_dbl(L, &c))
            iv_tighten(&iv, h, c, false);
    }
    return iv;
}

static bool iv_finite(double v) { return v > -HUGE_VAL && v < HUGE_VAL; }

/* c = a * b.  When one operand is a nonzero exact point, openness carries
 * exactly; otherwise (both genuine intervals) endpoints are marked CLOSED --
 * a sound over-approximation of attainment (never claims a strict bound it
 * cannot guarantee). */
static bool iv_mul(Iv a, Iv b, Iv* out) {
    bool a_pt = (a.lo == a.hi && !a.lo_open && !a.hi_open);
    bool b_pt = (b.lo == b.hi && !b.lo_open && !b.hi_open);
    if (a_pt || b_pt) {
        Iv pt = a_pt ? a : b, iv = a_pt ? b : a;
        double k = pt.lo;
        if (k == 0.0) { out->lo = out->hi = 0.0; out->lo_open = out->hi_open = false; return true; }
        if (k > 0) { out->lo = k * iv.lo; out->hi = k * iv.hi;
                     out->lo_open = iv.lo_open; out->hi_open = iv.hi_open; }
        else       { out->lo = k * iv.hi; out->hi = k * iv.lo;
                     out->lo_open = iv.hi_open; out->hi_open = iv.lo_open; }
        return true;
    }
    if (!iv_finite(a.lo) || !iv_finite(a.hi) || !iv_finite(b.lo) || !iv_finite(b.hi))
        return false;
    double c[4] = { a.lo * b.lo, a.lo * b.hi, a.hi * b.lo, a.hi * b.hi };
    double mn = c[0], mx = c[0];
    for (int i = 1; i < 4; i++) { if (c[i] < mn) mn = c[i]; if (c[i] > mx) mx = c[i]; }
    out->lo = mn; out->hi = mx; out->lo_open = out->hi_open = false;
    return true;
}

/* c = a + b.  The sum-min is attained only when both mins are attained, so an
 * open endpoint on either side makes the sum endpoint open (sound even under a
 * shared symbol: a > a.lo forces a + b > a.lo + b.lo). */
static bool iv_add(Iv a, Iv b, Iv* out) {
    out->lo = a.lo + b.lo; out->hi = a.hi + b.hi;
    out->lo_open = a.lo_open || b.lo_open;
    out->hi_open = a.hi_open || b.hi_open;
    return true;
}

/* out = 1 / r.  Requires r sign-definite away from 0; 1/x is decreasing on each
 * sign, so 1/[lo,hi] = [1/hi, 1/lo] with openness swapped (0 -> +-inf). */
static bool iv_recip(Iv r, Iv* out) {
    bool pos = (r.lo > 0.0) || (r.lo == 0.0 && r.lo_open);
    bool neg = (r.hi < 0.0) || (r.hi == 0.0 && r.hi_open);
    if (!pos && !neg) return false;                  /* straddles 0 */
    out->lo = (r.hi == 0.0) ? -HUGE_VAL : (iv_finite(r.hi) ? 1.0 / r.hi : 0.0);
    out->hi = (r.lo == 0.0) ?  HUGE_VAL : (iv_finite(r.lo) ? 1.0 / r.lo : 0.0);
    out->lo_open = r.hi_open;
    out->hi_open = r.lo_open;
    return true;
}

/* Sound interval enclosure of `e` over the Assumptions box.  Supports numeric
 * constants, bounded symbols, Plus, Times, and Power[base, +-1]; declines
 * (returns false) on anything else -- which only forfeits a proof, never
 * fabricates one. */
static bool iv_eval(const Expr* e, const Expr* as, Iv* out) {
    double v;
    if (num_dbl(e, &v)) { out->lo = out->hi = v; out->lo_open = out->hi_open = false; return true; }
    if (e->type == EXPR_SYMBOL) {
        Iv b = sym_bound(as, e->data.symbol.name);
        if (!iv_finite(b.lo) && !iv_finite(b.hi)) return false;    /* unbounded */
        *out = b;
        return true;
    }
    if (head_name_is(e, "Power") && e->data.function.arg_count == 2) {
        Expr* base = e->data.function.args[0];
        Expr* ex = e->data.function.args[1];
        if (ex->type != EXPR_INTEGER) return false;
        long n = (long)ex->data.integer;
        Iv b;
        if (!iv_eval(base, as, &b)) return false;
        if (n == 1) { *out = b; return true; }
        if (n == -1) return iv_recip(b, out);
        return false;                                              /* |n| >= 2: decline */
    }
    if (head_name_is(e, "Times")) {
        Iv acc = { 1.0, 1.0, false, false };
        for (size_t i = 0; i < e->data.function.arg_count; i++) {
            Iv f;
            if (!iv_eval(e->data.function.args[i], as, &f)) return false;
            if (!iv_mul(acc, f, &acc)) return false;
        }
        *out = acc; return true;
    }
    if (head_name_is(e, "Plus")) {
        Iv acc = { 0.0, 0.0, false, false };
        for (size_t i = 0; i < e->data.function.arg_count; i++) {
            Iv t;
            if (!iv_eval(e->data.function.args[i], as, &t)) return false;
            if (!iv_add(acc, t, &acc)) return false;
        }
        *out = acc; return true;
    }
    return false;
}

/* Prove `e > 0` everywhere on the Assumptions box (lower enclosure end > 0). */
static bool iv_prove_pos(const Expr* e, const Expr* as) {
    Iv v;
    return iv_eval(e, as, &v) && ((v.lo > 0.0) || (v.lo == 0.0 && v.lo_open));
}

/* Prove the no-interior-pole gate gamma' > -1 on the box.  The lower bound is
 * STRICT (exclude the Bose boundary gamma' = -1, whose convergence strip differs
 * and which the concrete `bose` branch handles).  There is deliberately NO upper
 * bound: for every gamma' > -1 the denominator A e^(c x) + gamma is zero-free on
 * (0,Inf) (a root needs e^(c x) = -gamma' > 1, i.e. gamma' < -1), so the integral
 * converges and equals its Fermi-Dirac analytic continuation for arbitrarily
 * large fugacity gamma' > 1 (the degenerate Fermi gas), not just |gamma'| <= 1. */
static bool iv_prove_fugacity(const Expr* e, const Expr* as) {
    Iv v;
    if (!iv_eval(e, as, &v)) return false;
    bool lower = (v.lo > -1.0) || (v.lo == -1.0 && v.lo_open);
    return lower;
}

/* A_eff > 0: engine proof, else the interval gate (symbolic fugacity). */
static bool prove_pos(const Expr* e, Expr* as) {
    return prove_true(Gt(cp(e), mk_int(0)), as) || iv_prove_pos(e, as);
}

/* 1/(A e^(c x) + gamma), A e^(c0) > 0, c > 0, gamma real with gamma' >= -1
 * (gamma' = gamma / A_eff, A_eff = A e^(c0)):  the exponential-geometric kernel of
 * the Bose-Einstein / Fermi-Dirac / general-fugacity integrals.  With u = e^(-c x),
 *   1/(e^(c x)+g') = u/(1+g' u) = (-1/g') sum_{j>=1} (-g')^j u^j    (|g'| e^(-c x) < 1)
 * and Integrate[x^(sv-1) u^j] = Gamma(sv) (j c)^(-sv), so term-by-term
 *   M = (1/A_eff) Gamma(sv) c^(-sv) (-1/g') PolyLog(sv, -g').
 * Special cases:  g' = -1 (Bose) -> Gamma(sv) c^(-sv) Zeta(sv), strip Re sv > 1;
 *                 g' = +1 (Fermi) -> Gamma(sv) c^(-sv) (-PolyLog(sv,-1)) = ... eta(sv),
 *                 strip Re sv > 0 (the -PolyLog form stays finite at sv=1, unlike
 *                 (1-2^(1-sv)) Zeta(sv) which is 0*Infinity there).
 * The admissible range is the exact CONVERGENCE region gamma' >= -1, NOT |g'| <= 1:
 * the denominator A_eff(e^(c x) + g') is pole-free on (0,Inf) iff e^(c x) = -g' has
 * no root x > 0, i.e. iff -g' <= 1, i.e. g' >= -1.  For g' > 1 -- the high-fugacity
 * / positive-chemical-potential DEGENERATE Fermi gas (electrons in metals,
 * white-dwarf matter) -- the geometric series above diverges near x=0, but the
 * integral still converges and equals the same closed form by analytic
 * continuation: the standard Fermi-Dirac integral identity
 *   F_{sv-1}(eta) = -Li_{sv}(-e^{eta})    (Dingle/Blakemore),
 * Li_sv being analytic off the cut [1,Inf) while its argument -g' < -1 sits on the
 * negative real axis.  So the gate below is a single lower bound g' >= -1; the old
 * upper cap |g'| <= 1 tracked the *series'* convergence, not the *integral's*.
 * At x=0 the denominator is A_eff(1+g'), zero only for g' = -1, hence the extra
 * Re sv > 1 there.  The keyhole/reflection identity PolyLog(sv,1) = Zeta(sv) is
 * used to land the Bose case on the canonical Zeta head (Simplify does not do this
 * for a symbolic sv). */
static bool rec_expgeom(const Expr* K, const Expr* x, const Expr* sv,
                        Expr* assumptions, Expr** M, Expr** P) {
    if (!head_name_is(K, "Power") || K->data.function.arg_count != 2) return false;
    Expr* base = K->data.function.args[0];
    Expr* ex   = K->data.function.args[1];
    if (ex->type != EXPR_INTEGER || ex->data.integer != -1) return false;  /* K = 1/base */
    if (!head_name_is(base, "Plus")) return false;

    /* Split base into x-free constant gamma and exactly one x-dependent term. */
    Expr* gamma = mk_int(0);
    Expr* expterm = NULL;                              /* borrowed A e^(...) summand */
    for (size_t i = 0; i < base->data.function.arg_count; i++) {
        Expr* ai = base->data.function.args[i];
        if (free_of_x_now(ai, x)) { gamma = Pls(gamma, cp(ai)); continue; }
        if (expterm) { expr_free(gamma); return false; }        /* two x-terms */
        expterm = ai;
    }
    gamma = simp(gamma);
    if (!expterm) { expr_free(gamma); return false; }

    /* expterm = A * Exp[arg], A x-free, arg = c x + c0 linear in x. */
    Expr* facs[32];
    size_t nf = collect_factors((Expr*)expterm, facs, 32, 0);
    Expr* A = mk_int(1);
    Expr* earg = NULL;
    for (size_t i = 0; i < nf; i++) {
        Expr* F = facs[i];
        if (free_of_x_now(F, x)) { A = Tms(A, cp(F)); continue; }
        Expr* a = exp_exponent(F);                              /* Exp[a] / Power[E,a] */
        if (!a || earg) { expr_free(A); if (earg) expr_free(earg); expr_free(gamma); return false; }
        earg = cp(a);
    }
    if (!earg) { expr_free(A); expr_free(gamma); return false; }

    Expr* c1 = dx(earg, x);                                     /* rate c = d(arg)/dx */
    if (!free_of_x_now(c1, x)) { expr_free(c1); expr_free(earg); expr_free(A); expr_free(gamma); return false; }
    Expr* c0 = simp(Pls(cp(earg), Neg(Tms(cp(c1), cp(x)))));    /* constant offset */
    expr_free(earg);
    if (!free_of_x_now(c0, x)) { expr_free(c0); expr_free(c1); expr_free(A); expr_free(gamma); return false; }

    Expr* Aeff = simp(Tms(cp(A), ExpE(cp(c0))));               /* A_eff = A e^(c0) */
    expr_free(A); expr_free(c0);
    if (!prove_pos(c1, assumptions) || !prove_pos(Aeff, assumptions)) {
        expr_free(c1); expr_free(Aeff); expr_free(gamma); return false;
    }

    Expr* gp = simp(Tms(cp(gamma), Pw(cp(Aeff), mk_int(-1))));  /* gamma' = gamma/A_eff */
    expr_free(gamma);
    /* Real gamma' with gamma' >= -1 (a complex gamma' leaves the inequality
     * unevaluated, so prove_true is False -> declined).  The single lower bound
     * gamma' >= -1 IS the exact convergence condition (no interior pole; see
     * iv_prove_fugacity): it admits gamma' = -1 (Bose -> Zeta, strip Re s > 1),
     * the Fermi boundary gamma' = 1, and the high-fugacity Fermi region gamma' > 1
     * (degenerate gas), while still declining the divergent Bose region gamma' < -1.
     * A concrete gamma' is discharged by the engine; a SYMBOLIC fugacity is
     * admitted by the interval gate when the Assumptions bound it above -1 (e.g.
     * 0 < z < 1 proves 1/(z^-1 e^x - 1) -> Gamma[s] PolyLog[s, z]; z > 0 proves the
     * degenerate Fermi 1/(e^x + z) -> -Gamma[s] PolyLog[s, -z]/z). */
    if (!prove_true(mk_fn2("GreaterEqual", cp(gp), mk_int(-1)), assumptions) &&
        !iv_prove_fugacity(gp, assumptions)) {
        expr_free(c1); expr_free(Aeff); expr_free(gp); return false;
    }

    Expr* gpp1 = simp(Pls(cp(gp), mk_int(1)));
    bool bose = is_zero_now(gpp1);                              /* gamma' == -1 */
    expr_free(gpp1);

    /* closed = (-1/gamma') PolyLog(sv, -gamma'), canonicalised to Zeta for Bose. */
    Expr* closed = bose
        ? mk_fn1("Zeta", cp(sv))
        : Tms(Tms(mk_int(-1), Pw(cp(gp), mk_int(-1))),
              mk_fn2("PolyLog", cp(sv), Neg(cp(gp))));
    *M = Tms(Pw(cp(Aeff), mk_int(-1)),
             Tms3(Gamma_(cp(sv)), Pw(cp(c1), Neg(cp(sv))), closed));
    /* Strip: Re sv > 0, tightened to Re sv > 1 for the Bose case (denominator
     * zero at x=0).  sv > 1 already implies sv > 0, so the Bose bound is stated
     * alone -- carrying the redundant sv > 0 would survive Simplify (which does
     * not detect the subsumption) and wrongly claim validity on 0 < sv <= 1. */
    Expr* strip = Gt(cp(sv), mk_int(bose ? 1 : 0));
    *P = And2(Gt(cp(c1), mk_int(0)), strip);
    expr_free(c1); expr_free(Aeff); expr_free(gp);
    return true;
}

/* Hyperbolic Dirichlet kernels Sech[lam x], Csch[lam x], lam > 0.  Both are the
 * two-exponential sibling of rec_expgeom (which handles 1/(A e^{cx}+gamma)):
 * expanding e^{-lam x} geometrically gives an odd-argument Dirichlet series that
 * integrates term-by-term against x^(sv-1) to Gamma(sv) times a closed sum.
 *   Csch[lam x] = 2 sum_{k>=0} e^{-(2k+1) lam x}
 *       -> M = 2 lam^(-sv) Gamma(sv) sum (2k+1)^(-sv)
 *            = 2 lam^(-sv) Gamma(sv) (1 - 2^(-sv)) Zeta(sv),   Re sv > 1
 *   Sech[lam x] = 2 sum_{k>=0} (-1)^k e^{-(2k+1) lam x}
 *       -> M = 2 lam^(-sv) Gamma(sv) sum (-1)^k (2k+1)^(-sv)
 *            = 2^(1-sv) lam^(-sv) Gamma(sv) LerchPhi(-1, sv, 1/2),   Re sv > 0
 * (using sum (-1)^k (k+1/2)^(-sv) = LerchPhi(-1, sv, 1/2) and 2^(-sv) rescaling).
 * The strip is the x->0 behaviour: Csch ~ 1/(lam x) needs Re sv > 1, Sech ~ 1
 * needs Re sv > 0.  Both verified numerically in the tests. */
static bool rec_hypergeom_dirichlet(const Expr* K, const Expr* x, const Expr* sv,
                                    Expr** M, Expr** P) {
    bool is_sech = head_name_is(K, "Sech");
    bool is_csch = head_name_is(K, "Csch");
    if ((!is_sech && !is_csch) || K->data.function.arg_count != 1) return false;
    Expr* arg = K->data.function.args[0];
    Expr* lam = dx(arg, x);
    if (!free_of_x_now(lam, x)) { expr_free(lam); return false; }
    Expr* cross = simp(Pls(cp(arg), Neg(Tms(cp(lam), cp(x)))));
    bool bad = !is_zero_now(cross);                              /* arg == lam x */
    expr_free(cross);
    if (bad) { expr_free(lam); return false; }
    /* Decays for Re lam > 0 (the poles of Sech/Csch lie on the imaginary
     * axis); Sech is even and Csch odd, so Re lam < 0 follows by reflection. */
    Expr *leff = NULL, *fac = NULL;
    Expr* par = mk_int(is_csch ? 1 : 0);
    Expr* reg = scale_region(SCALE_HALF, lam, par, sv, &leff, &fac);
    expr_free(par);
    if (is_csch) {
        /* 2 lam^(-sv) Gamma(sv) (1 - 2^(-sv)) Zeta(sv) */
        *M = Tms(mk_int(2),
                 Tms3(Pw(leff, Neg(cp(sv))),
                      Gamma_(cp(sv)),
                      Tms(Pls(mk_int(1), Neg(Pw(mk_int(2), Neg(cp(sv))))),
                          mk_fn1("Zeta", cp(sv)))));
        *P = And2(reg, Gt(cp(sv), mk_int(1)));
    } else {
        /* 2^(1-sv) lam^(-sv) Gamma(sv) LerchPhi(-1, sv, 1/2) */
        *M = Tms(Pw(mk_int(2), Pls(mk_int(1), Neg(cp(sv)))),
                 Tms3(Pw(leff, Neg(cp(sv))),
                      Gamma_(cp(sv)),
                      mk_fn3("LerchPhi", mk_int(-1), cp(sv), Rat(1, 2))));
        *P = And2(reg, Gt(cp(sv), mk_int(0)));
    }
    *M = scale_times(fac, *M);
    expr_free(lam);
    return true;
}

/* ---- monomial internal substitution K = g(x^k) ------------------------- */

/* Record exponent `e` (an owned Simplify'd copy) into out[] if not present. */
static void expo_add(Expr** out, size_t* n, size_t cap, const Expr* e) {
    Expr* es = simp(cp(e));
    for (size_t i = 0; i < *n; i++)
        if (expr_eq(out[i], es)) { expr_free(es); return; }
    if (*n < cap) out[(*n)++] = es; else expr_free(es);
}
/* Collect the distinct exponents with which x occurs (bare x counts as 1).
 * Returns false if x occurs under an exponent that itself depends on x. */
static bool expo_walk(const Expr* e, const Expr* x, Expr** out, size_t* n, size_t cap) {
    if (!e) return true;
    if (e->type == EXPR_SYMBOL) {
        if (contains_symbol(e, x)) {
            Expr* one = mk_int(1); expo_add(out, n, cap, one); expr_free(one);
        }
        return true;
    }
    if (e->type != EXPR_FUNCTION) return true;
    if (head_name_is(e, "Power") && e->data.function.arg_count == 2) {
        Expr* base = e->data.function.args[0];
        Expr* ex   = e->data.function.args[1];
        if (base->type == EXPR_SYMBOL && x->type == EXPR_SYMBOL &&
            strcmp(base->data.symbol.name, x->data.symbol.name) == 0) {
            if (!free_of_x_now(ex, x)) return false;
            expo_add(out, n, cap, ex);
            return true;                                      /* don't recurse into x^ex */
        }
    }
    if (!expo_walk(e->data.function.head, x, out, n, cap)) return false;
    for (size_t i = 0; i < e->data.function.arg_count; i++)
        if (!expo_walk(e->data.function.args[i], x, out, n, cap)) return false;
    return true;
}
/* If x occurs in K solely as x^k for one constant k, return an owned copy of k. */
static Expr* single_distinct_x_exponent(const Expr* K, const Expr* x) {
    Expr* out[8]; size_t n = 0;
    bool ok = expo_walk(K, x, out, &n, 8);
    Expr* r = (ok && n == 1) ? out[0] : NULL;
    for (size_t i = 0; i < n; i++) if (out[i] != r) expr_free(out[i]);
    return r;
}

/* Forward declarations: rec_trigpow (below) reuses the trig-power linearizer
 * sinpow_term and the linear-argument helper linear_coeff, both defined later. */
static Expr* linear_coeff(const Expr* arg, const Expr* x);
static Expr* sinpow_term(Expr* term, const Expr* x, const Expr* sExpr);

/* ExpIntegralE[n, lam x], lam > 0:  M = lam^(-sv) Gamma(sv)/(sv + n - 1),
 *   Re sv > 0 && Re(sv + n) > 1.
 * E_n(z) = Integrate[t^(-n) e^(-z t), {t,1,Inf}], so interchanging,
 *   M_E(sv) = lam^(-sv) Gamma(sv) Integrate[t^(-n-sv), {t,1,Inf}]
 *           = lam^(-sv) Gamma(sv)/(sv + n - 1).
 * Strip: the x->0 constant E_n(0)=1/(n-1) needs Re sv>0; for Re n<1 the leading
 * branch term z^(n-1) needs Re(sv+n)>1, which binds for small n and is NOT
 * implied by {Re sv>0, Re(sv-n)<0} -- so those assumptions correctly leave a
 * ConditionalExpression.  A dedicated recognizer: the rec_ibp E_n->E_(n-1) chain
 * cannot bottom out for symbolic n. */
static bool rec_expintegrale(const Expr* K, const Expr* x, const Expr* sv,
                             Expr** M, Expr** P) {
    if (!head_name_is(K, "ExpIntegralE") || K->data.function.arg_count != 2) return false;
    Expr* n   = K->data.function.args[0];
    Expr* arg = K->data.function.args[1];
    if (!free_of_x_now(n, x)) return false;
    Expr* lam = dx(arg, x);
    if (!free_of_x_now(lam, x)) { expr_free(lam); return false; }
    Expr* cross = simp(Pls(cp(arg), Neg(Tms(cp(lam), cp(x)))));
    bool bad = !is_zero_now(cross);
    expr_free(cross);
    if (bad) { expr_free(lam); return false; }
    Expr *leff = NULL, *fac = NULL;                     /* decays on Re lam > 0 */
    Expr* reg = scale_region(SCALE_HALF, lam, NULL, sv, &leff, &fac);
    *M = Tms3(Pw(leff, Neg(cp(sv))),
              Gamma_(cp(sv)),
              Pw(Pls(Pls(cp(sv), cp(n)), mk_int(-1)), mk_int(-1)));   /* 1/(sv+n-1) */
    *P = And2(reg,
              And2(Gt(cp(sv), mk_int(0)),
                   Gt(Pls(cp(sv), cp(n)), mk_int(1))));               /* Re(sv+n) > 1 */
    expr_free(lam);
    return true;
}

/* Sin[lam x]^k / Cos[lam x]^k (k >= 2 integer), lam > 0:  linearize with
 * TrigReduce into a sum of harmonics c_j {Cos,Sin}(b_j x) plus a possible
 * x-free mean; transform each harmonic with the rec_trig reflection form at the
 * symbolic sv (sinpow_term), and DROP the mean (its Mellin transform is 0 on the
 * Re sv < 0 half of the strip, where the even-power mean lives).
 * The convergence strip is read off the WHOLE function's asymptotics, not the
 * per-harmonic strips (which intersect to empty): left edge -k for a Sin base
 * (f ~ (lam x)^k at 0), 0 for a Cos base (f -> 1 at 0); right edge 0 when a
 * nonzero mean survives at infinity (even power), 1 when the mean is 0 (odd
 * power).  An empty strip (Cos^even: 0 < Re sv < 0, i.e. Integrate[x^(s-1)
 * Cos^2] genuinely diverges everywhere) declines. */
static bool rec_trigpow(const Expr* K, const Expr* x, const Expr* sv,
                        Expr** M, Expr** P) {
    if (!head_name_is(K, "Power") || K->data.function.arg_count != 2) return false;
    Expr* base = K->data.function.args[0];
    Expr* e    = K->data.function.args[1];
    bool is_sin = head_name_is(base, "Sin");
    bool is_cos = head_name_is(base, "Cos");
    if ((!is_sin && !is_cos) || base->data.function.arg_count != 1) return false;
    if (e->type != EXPR_INTEGER || e->data.integer < 2) return false;
    long k = (long)e->data.integer;
    Expr* lam = linear_coeff(base->data.function.args[0], x);   /* arg == lam x */
    if (!lam) return false;
    /* Real lam only; Sin^k has parity k, Cos^k is even.  The harmonics are
     * built at the effective scale |lam| and the Sign factor applied after. */
    Expr *leff = NULL, *fac = NULL;
    Expr* par = mk_int(is_sin ? k : 0);
    Expr* reg = scale_region(SCALE_REAL, lam, par, sv, &leff, &fac);
    expr_free(par);
    Expr* base_eff = mk_fn1(is_sin ? "Sin" : "Cos", Tms(leff, cp(x)));

    Expr* G = ev1("Expand", mk_fn1("TrigReduce", Pw(base_eff, mk_int(k))));
    if (!G) { expr_free(lam); expr_free(reg); if (fac) expr_free(fac); return false; }
    size_t nt; Expr** terms; Expr* single[1];
    if (head_name_is(G, "Plus")) { nt = G->data.function.arg_count; terms = G->data.function.args; }
    else { nt = 1; single[0] = G; terms = single; }

    Expr* total = mk_int(0);
    bool has_mean = false, good = true;
    for (size_t t = 0; t < nt && good; t++) {
        if (free_of_x_now(terms[t], x)) { has_mean = true; continue; }   /* drop mean */
        Expr* v = sinpow_term(terms[t], x, sv);                 /* harmonic -> reflection */
        if (!v) { good = false; break; }
        total = Pls(total, v);
    }
    expr_free(G);
    long leftedge  = is_sin ? -k : 0;
    long rightedge = has_mean ? 0 : 1;
    if (!good || leftedge >= rightedge) {
        expr_free(total); expr_free(lam); expr_free(reg); if (fac) expr_free(fac);
        return false;
    }
    *M = scale_times(fac, total);
    *P = And2(reg,
              And2(Gt(cp(sv), mk_int(leftedge)), Lt(cp(sv), mk_int(rightedge))));
    expr_free(lam);
    return true;
}

/* ArcTan[lam x]^2, lam > 0:  M = (pi lam^(-sv)/(2 sv)) Csc(pi sv/2)
 *     (PolyGamma[0, (1-sv)/2] - PolyGamma[0, 1/2]),   -2 < Re sv < 0.
 * The Mellin convolution of ArcTan with itself; the Barnes residue sum closes to
 * a digamma difference.  (Check: sv=-1 gives pi Log 2 = Integrate[ArcTan[x]^2/x^2,
 * {x,0,Inf}].)  Mathematica returns this unevaluated. */
static bool rec_arctan_sq(const Expr* K, const Expr* x, const Expr* sv,
                          Expr** M, Expr** P) {
    if (!head_name_is(K, "Power") || K->data.function.arg_count != 2) return false;
    Expr* base = K->data.function.args[0];
    Expr* e    = K->data.function.args[1];
    if (!head_name_is(base, "ArcTan") || base->data.function.arg_count != 1) return false;
    if (e->type != EXPR_INTEGER || e->data.integer != 2) return false;
    Expr* arg = base->data.function.args[0];
    Expr* lam = dx(arg, x);
    if (!free_of_x_now(lam, x)) { expr_free(lam); return false; }
    Expr* cross = simp(Pls(cp(arg), Neg(Tms(cp(lam), cp(x)))));
    bool bad = !is_zero_now(cross);
    expr_free(cross);
    if (bad) { expr_free(lam); return false; }
    Expr* pg = mk_fn2("Subtract",
        mk_fn2("PolyGamma", mk_int(0), Half(Pls(mk_int(1), Neg(cp(sv))))),  /* psi((1-sv)/2) */
        mk_fn2("PolyGamma", mk_int(0), Rat(1, 2)));                         /* psi(1/2) */
    Expr* csc = mk_fn1("Csc", Half(Tms(mk_sym("Pi"), cp(sv))));
    /* Analytic for Re lam > 0, even: Re lam < 0 by reflection. */
    Expr *leff = NULL, *fac = NULL;
    Expr* par = mk_int(0);
    Expr* reg = scale_region(SCALE_HALF, lam, par, sv, &leff, &fac);
    expr_free(par);
    *M = Tms(Tms(mk_sym("Pi"), Pw(leff, Neg(cp(sv)))),
             Tms(Tms(Rat(1, 2), Pw(cp(sv), mk_int(-1))), Tms(csc, pg)));
    *P = And2(reg,
              And2(Gt(cp(sv), mk_int(-2)), Lt(cp(sv), mk_int(0))));
    expr_free(lam);
    return true;
}

/* Try every base recognizer at spectral variable sv. */
static bool try_recognizers_core(const Expr* K, const Expr* x, const Expr* sv,
                                 Expr* assumptions, Expr** M, Expr** P);
static bool try_recognizers(const Expr* K, const Expr* x, const Expr* sv,
                            Expr* assumptions, Expr** M, Expr** P) {
    Expr* saved = g_scale_as;            /* scale_region reads the assumptions */
    g_scale_as = assumptions;
    bool ok = try_recognizers_core(K, x, sv, assumptions, M, P);
    g_scale_as = saved;
    return ok;
}
static bool try_recognizers_core(const Expr* K, const Expr* x, const Expr* sv,
                                 Expr* assumptions, Expr** M, Expr** P) {
    if (rec_exp(K, x, sv, M, P))       return true;
    if (rec_gauss(K, x, sv, M, P))     return true;
    if (rec_algebraic(K, x, sv, M, P)) return true;
    if (rec_trig(K, x, sv, M, P))      return true;
    if (rec_trigpow(K, x, sv, M, P))   return true;
    if (rec_bessel(K, x, sv, M, P))    return true;
    if (rec_besselk(K, x, sv, M, P))   return true;
    if (rec_log(K, x, sv, M, P))       return true;
    if (rec_arctan(K, x, sv, M, P))    return true;
    if (rec_arctan_sq(K, x, sv, M, P)) return true;
    if (rec_airy(K, x, sv, M, P))      return true;
    if (rec_gamma_upper(K, x, sv, M, P)) return true;
    if (rec_expintegrale(K, x, sv, M, P)) return true;
    if (rec_pfq(K, x, sv, M, P))       return true;
    if (rec_polylog(K, x, sv, M, P))   return true;
    if (rec_expgeom(K, x, sv, assumptions, M, P)) return true;
    if (rec_hypergeom_dirichlet(K, x, sv, M, P)) return true;
    return false;
}

/* Operational-calculus IBP fallback (defined after split_term); the recursion
 * depth is bounded so an E_n -> E_(n-1) -> ... chain terminates. */
static bool rec_ibp(const Expr* K, const Expr* x, const Expr* sv,
                    Expr* assumptions, Expr** M, Expr** P);

/* Dispatch a kernel to a recognizer, transparently handling a monomial internal
 * substitution K = g(x^k), k != 1.  With y = x^k,
 *   Integrate[x^(sv-1) g(x^k)] = (1/k) Integrate[y^(sv/k-1) g(y)],
 * so the transform is the base transform evaluated at sv/k, scaled by 1/k, and
 * the convergence strip transfers verbatim (an exact change of variables).
 * When neither a direct recognizer nor the monomial substitution matches, the
 * operational-calculus IBP fallback gets the last word. */
static bool dispatch_kernel(const Expr* K, const Expr* x, const Expr* sv,
                            Expr* assumptions, Expr** M, Expr** P) {
    *M = *P = NULL;
    if (try_recognizers(K, x, sv, assumptions, M, P)) return true;

    Expr* k = single_distinct_x_exponent(K, x);
    if (k && !(k->type == EXPR_INTEGER && k->data.integer == 1)) {
        Expr* rule   = mk_fn2("Rule", Pw(cp(x), cp(k)), cp(x));   /* x^k -> x */
        Expr* Klin   = ev2("ReplaceAll", cp(K), rule);
        Expr* sv_eff = simp(Tms(cp(sv), Pw(cp(k), mk_int(-1))));  /* sv / k */
        bool ok = Klin && try_recognizers(Klin, x, sv_eff, assumptions, M, P);
        /* Jacobian is 1/|k|, not 1/k: for k < 0 the substitution y = x^k reverses
         * the (0, Inf) limits, contributing the sign that keeps the factor
         * positive.  Using 1/k flips the sign of every reciprocal-argument kernel
         * (e.g. ArcTan[a/x], k = -1).  Abs folds on the literal k. */
        if (ok) *M = Tms(Pw(mk_fn1("Abs", cp(k)), mk_int(-1)), *M);   /* x 1/|k| */
        if (Klin) expr_free(Klin);
        expr_free(sv_eff);
        expr_free(k);
        if (ok) return true;
    } else if (k) {
        expr_free(k);
    }
    return rec_ibp(K, x, sv, assumptions, M, P);
}

/* If F is Log[x] or Power[Log[x], k] (k a positive integer) whose argument is
 * exactly the variable x, return the log weight k (>= 1); else 0.  Only the bare
 * Log[x] qualifies -- Log[1+x] / Log[a x] are ordinary kernels, not weights. */
static long log_x_weight(const Expr* F, const Expr* x) {
    const Expr* logf;
    long k;
    if (head_name_is(F, "Log") && F->data.function.arg_count == 1) { logf = F; k = 1; }
    else if (head_name_is(F, "Power") && F->data.function.arg_count == 2 &&
             head_name_is(F->data.function.args[0], "Log") &&
             F->data.function.args[0]->data.function.arg_count == 1) {
        Expr* e = F->data.function.args[1];
        if (e->type != EXPR_INTEGER || e->data.integer <= 0) return 0;
        logf = F->data.function.args[0];
        k = (long)e->data.integer;
    } else return 0;
    Expr* arg = logf->data.function.args[0];
    return (arg->type == EXPR_SYMBOL && x->type == EXPR_SYMBOL &&
            strcmp(arg->data.symbol.name, x->data.symbol.name) == 0) ? k : 0;
}

/* Decompose `term` into C (x-free), rho (net power of x), a Log[x] weight kw
 * (the total power of a bare Log[x] factor), and the list of x-dependent
 * non-(x-power, non-Log[x]) kernel factors (borrowed pointers into `term`).
 * Returns false only on kernel-list overflow. */
static bool split_term(Expr* term, const Expr* x, Expr** C_out, Expr** rho_out,
                       Expr** kernels, size_t* nk, size_t cap, long* kw_out) {
    Expr* facs[64];
    size_t nf = collect_factors(term, facs, 64, 0);
    Expr* C = mk_int(1);
    Expr* rho = mk_int(0);
    long kw = 0;
    *nk = 0;
    for (size_t i = 0; i < nf; i++) {
        Expr* F = facs[i];
        if (!contains_symbol(F, x)) { C = Tms(C, cp(F)); continue; }
        Expr* e = x_power_exponent(F, x);
        if (e) { rho = Pls(rho, e); continue; }
        long lw = log_x_weight(F, x);
        if (lw > 0) { kw += lw; continue; }
        if (*nk >= cap) { expr_free(C); expr_free(rho); return false; }
        kernels[(*nk)++] = F;
    }
    *C_out = simp(C);
    *rho_out = simp(rho);
    *kw_out = kw;
    return true;
}

/* Operational-calculus (integration-by-parts) fallback, the last resort in
 * dispatch_kernel for a kernel K that no base recognizer and no monomial
 * substitution closes.  Integrating by parts on the half line,
 *   Integrate[x^(sv-1) K] = [x^sv K / sv]_0^inf - (1/sv) Integrate[x^sv K'],
 * so where the boundary term vanishes at both ends,
 *   M_K(sv) = -(1/sv) M_{K'}(sv+1).
 * We accept this when K' = D[K,x] is a single term  C x^rho g  with g a
 * recognized kernel (its transform M_g and strip P_g carry the upper boundary
 * and the kernel-side analytic structure) and rho >= -1, which makes K bounded
 * or at worst logarithmic -- never a pole -- at the origin.  The lower boundary
 * x^sv K -> 0 as x -> 0 then holds exactly for Re sv > 0 (a constant or a Log
 * is killed by any positive power), and is conservatively sound when K instead
 * vanishes at 0; a rho < -1 pole is declined.  g's own strip P_g supplies the
 * upper bound (its decay class matches K's).  Closes Erfc (K' = Gaussian),
 * CosIntegral (K' = Cos/x), and ExpIntegralE (K' = -Exp/x, with the E_n ->
 * E_(n-1) chain bottoming at E_0 = Exp/x); none of these is a single pFq. */
static bool rec_ibp(const Expr* K, const Expr* x, const Expr* sv,
                    Expr* assumptions, Expr** M, Expr** P) {
    if (g_mellin_ibp_depth >= 6) return false;
    Expr* Kp = simp(dx(K, x));                               /* K' */
    if (!Kp || is_zero_now(Kp) || !contains_symbol(Kp, x)) {
        if (Kp) expr_free(Kp);
        return false;
    }
    /* K' = C x^rho g  (single kernel, no bare Log[x] weight). */
    Expr *C = NULL, *rho = NULL; Expr* kernels[8]; size_t nk = 0; long kw = 0;
    if (!split_term(Kp, x, &C, &rho, kernels, &nk, 8, &kw) || nk != 1 || kw != 0) {
        if (C) expr_free(C);
        if (rho) expr_free(rho);
        expr_free(Kp);
        return false;
    }
    /* rho >= -1: K has at worst a logarithmic singularity at 0 (no pole). */
    if (!prove_true(mk_fn2("GreaterEqual", cp(rho), mk_int(-1)), NULL)) {
        expr_free(C); expr_free(rho); expr_free(Kp); return false;
    }
    /* Integrate[x^((sv+1)-1) C x^rho g] = C M_g(sv+1+rho). */
    Expr* sg = simp(Pls(Pls(cp(sv), mk_int(1)), cp(rho)));
    Expr *Mg = NULL, *Pg = NULL;
    g_mellin_ibp_depth++;
    bool ok = dispatch_kernel(kernels[0], x, sg, assumptions, &Mg, &Pg);
    g_mellin_ibp_depth--;
    expr_free(sg); expr_free(rho); expr_free(Kp);
    if (!ok) { expr_free(C); return false; }

    /* The boundary term x^sv K / sv at Infinity vanishes only if K -> 0 there;
     * K' decaying does not imply it (K' integrable makes K tend to SOME limit:
     * Erfc[-x] -> 2, CosIntegral[a x] -> I Pi for a < 0, SinIntegral -> Pi/2),
     * and with Re sv > 0 a nonzero limit makes the integral diverge.  Prove
     * K -> 0 under the assumptions and the derivative's own region Pg (which
     * carries the scale's sign); otherwise decline. */
    Expr* lim_as = assumptions ? And2(cp(assumptions), cp(Pg)) : cp(Pg);
    Expr* Kinf = eval_take(mk_fn3("Limit", cp(K),
                                  mk_fn2("Rule", cp(x), mk_sym("Infinity")),
                                  mk_fn2("Rule", mk_sym("Assumptions"), cp(lim_as))));
    Expr* Kinf_s = ev2("Simplify", Kinf, lim_as);            /* consumes both */
    bool vanishes = Kinf_s && ((Kinf_s->type == EXPR_INTEGER && Kinf_s->data.integer == 0) ||
                               (Kinf_s->type == EXPR_REAL && Kinf_s->data.real == 0.0));
    if (Kinf_s) expr_free(Kinf_s);
    if (!vanishes) { expr_free(C); expr_free(Mg); expr_free(Pg); return false; }

    *M = Tms3(mk_int(-1), Pw(cp(sv), mk_int(-1)), Tms(C, Mg));   /* -(1/sv) C M_g */
    *P = And2(Pg, Gt(cp(sv), mk_int(0)));                        /* P_g && Re sv > 0 */
    return true;
}

/* If `base` is exactly 1 + lam x (constant term 1, a single linear x-term),
 * return lam (owned); else NULL. */
static Expr* parse_unit_plus_linear(const Expr* base, const Expr* x) {
    if (!head_name_is(base, "Plus")) return NULL;
    Expr* c = mk_int(0);
    Expr* xpart = NULL;
    for (size_t i = 0; i < base->data.function.arg_count; i++) {
        Expr* ai = base->data.function.args[i];
        if (free_of_x_now(ai, x)) { c = Pls(c, cp(ai)); continue; }
        if (xpart) { expr_free(c); return NULL; }
        xpart = ai;
    }
    c = simp(c);
    bool one = c->type == EXPR_INTEGER && c->data.integer == 1;
    expr_free(c);
    if (!xpart || !one) return NULL;
    Expr* lam = dx(xpart, x);
    if (!free_of_x_now(lam, x)) { expr_free(lam); return NULL; }
    Expr* cross = simp(Pls(cp(xpart), Neg(Tms(cp(lam), cp(x)))));
    bool bad = !is_zero_now(cross);
    expr_free(cross);
    if (bad) { expr_free(lam); return NULL; }
    return lam;
}

/* Set *base (borrowed) on first use, else require the candidate to equal it. */
static bool base_ok(Expr** base, Expr* cand) {
    if (!*base) { *base = cand; return true; }
    Expr* d = simp(Pls(cp(*base), Neg(cp(cand))));
    bool same = is_zero_now(d);
    expr_free(d);
    return same;
}

/* Tier F -- parametric differentiation.  Kernel factors forming
 *   Log[1+lam x]^n * (1+lam x)^(-w0)   (n >= 1)
 * equal (-1)^n d^n/dw^n[(1+lam x)^(-w)] at w=w0, so
 *   M = (-1)^n d^n/dw^n[ lam^(-sv) Beta(sv, w-sv) ] |_{w=w0},
 * with strip -n < Re sv < w0 (w0 = 0 => upper bound 0).  The Beta factor is
 * built in the manifestly-w=0-regular form lam^(-sv) Gamma(sv) w Gamma(w-sv) /
 * Gamma(1+w) (= lam^(-sv) Gamma(sv) Gamma(w-sv)/Gamma(w)), so the w->w0 limit is
 * a plain substitution even at w0=0.  Consumes nothing; borrows kernels[]. */
static bool rec_logpow(Expr** kernels, size_t nk, const Expr* x, const Expr* sv,
                       Expr** M, Expr** P) {
    long n = 0;
    Expr* base = NULL;                       /* shared 1+lam x (borrowed) */
    Expr* w0 = mk_int(0);                     /* sum of exponent offsets */
    for (size_t i = 0; i < nk; i++) {
        Expr* F = kernels[i];
        if (head_name_is(F, "Log") && F->data.function.arg_count == 1) {
            if (!base_ok(&base, F->data.function.args[0])) { expr_free(w0); return false; }
            n += 1;
        } else if (head_name_is(F, "Power") && F->data.function.arg_count == 2 &&
                   head_name_is(F->data.function.args[0], "Log") &&
                   F->data.function.args[0]->data.function.arg_count == 1) {
            Expr* mexp = F->data.function.args[1];
            if (mexp->type != EXPR_INTEGER || mexp->data.integer <= 0) { expr_free(w0); return false; }
            if (!base_ok(&base, F->data.function.args[0]->data.function.args[0])) { expr_free(w0); return false; }
            n += (long)mexp->data.integer;
        } else if (head_name_is(F, "Power") && F->data.function.arg_count == 2 &&
                   head_name_is(F->data.function.args[0], "Plus")) {
            Expr* e = F->data.function.args[1];
            if (!free_of_x_now(e, x)) { expr_free(w0); return false; }
            if (!base_ok(&base, F->data.function.args[0])) { expr_free(w0); return false; }
            w0 = simp(Pls(w0, Neg(cp(e))));   /* (1+lam x)^e contributes -e to w0 */
        } else { expr_free(w0); return false; }
    }
    if (n < 1 || !base) { expr_free(w0); return false; }
    Expr* lam = parse_unit_plus_linear(base, x);
    if (!lam) { expr_free(w0); return false; }

    /* 1 + lam x avoids the Log cut for every lam off (-Inf, 0]. */
    Expr *leff = NULL, *fac = NULL;
    Expr* reg = scale_region(SCALE_CUT, lam, NULL, sv, &leff, &fac);

    /* The w-derivatives are taken at a symbolic spectral point and only then
     * evaluated at sv.  At a numeric sv on a pole of Gamma(sv) (sv = -1 for
     * Log[1 + x]^2/x^2) the Gamma would collapse to ComplexInfinity before
     * differentiation, and D[ComplexInfinity w, {w, 2}] is the constant 0 --
     * a confident wrong value (the integral is Pi^2/3).  Inside the strip the
     * transform is analytic in sv, so its value there is the limit. */
    Expr* w  = mk_sym("RmtParamW");
    Expr* sy = mk_sym("RmtLogPowS");
    Expr* T = Tms(Pw(leff, Neg(cp(sy))),
                  Tms(Gamma_(cp(sy)),
                      Tms(cp(w),
                          Tms(Gamma_(Pls(cp(w), Neg(cp(sy)))),
                              Pw(Gamma_(Pls(mk_int(1), cp(w))), mk_int(-1))))));
    Expr* Dn = T;
    for (long i = 0; i < n; i++) Dn = ev2("D", Dn, cp(w));
    Expr* atw0 = ev2("ReplaceAll", Dn, mk_fn2("Rule", cp(w), cp(w0)));
    Expr* at = ev2("ReplaceAll", cp(atw0), mk_fn2("Rule", cp(sy), cp(sv)));
    if (!is_finite_value(at)) {                    /* removable point of Gamma(sv) */
        if (at) expr_free(at);
        at = ev2("Limit", simp(cp(atw0)), mk_fn2("Rule", cp(sy), cp(sv)));
    }
    expr_free(atw0);
    *M = Tms(mk_int((n % 2) ? -1 : 1), at);
    *P = And2(reg,
              And2(Gt(cp(sv), mk_int(-n)), Lt(cp(sv), cp(w0))));
    expr_free(lam); expr_free(w); expr_free(sy); expr_free(w0);
    return true;
}

/* Build (M, P) for a whole term's kernel list: single-kernel base recognizers
 * (with the monomial wrapper), else the parametric-differentiation family. */
/* -------------------------------------------------------------------------
 * Mellin convolution -- product of two transcendental kernels.
 *
 * M[K1 K2](s) = (1/2 pi i) Integrate[M[K1](z) M[K2](s-z), {z, Barnes line}].
 * Each factor's Mellin transform is a Gamma ratio, so the Barnes integral is a
 * product of Gammas that closes in two regimes: equal internal scales give a
 * pure Gamma ratio (Barnes' first lemma / Kummer's theorem), and distinct
 * scales give a 2F1 / 1F1 in the scale ratio.  The product-of-two-BesselJ case
 * is handled one layer up (reduce_to_hypergeometric, J.J -> 2F3), leaving the
 * families below.  Each closed form is a proven identity, verified numerically
 * in the tests. */

/* BesselJ/BesselK[nu, lam x]: set *nu, *lam (both owned) on a linear argument. */
static bool conv_bessel(const Expr* K, const char* head, const Expr* x,
                        Expr** nu, Expr** lam) {
    if (!head_name_is(K, head) || K->data.function.arg_count != 2) return false;
    const Expr* n   = K->data.function.args[0];
    const Expr* arg = K->data.function.args[1];
    if (!free_of_x_now(n, x)) return false;
    Expr* l = dx(arg, x);
    if (!free_of_x_now(l, x)) { expr_free(l); return false; }
    Expr* cross = simp(Pls(cp(arg), Neg(Tms(cp(l), cp(x)))));
    bool bad = !is_zero_now(cross);
    expr_free(cross);
    if (bad) { expr_free(l); return false; }
    *nu = cp(n); *lam = l;
    return true;
}

/* Exp[c x], pure linear (no constant offset): *a = -c, the rate in e^(-a x). */
static bool conv_exp_rate(const Expr* K, const Expr* x, Expr** a) {
    Expr* e = exp_exponent(K);
    if (!e) return false;
    Expr* c1 = dx(e, x);
    if (!free_of_x_now(c1, x)) { expr_free(c1); return false; }
    Expr* cross = simp(Pls(cp(e), Neg(Tms(cp(c1), cp(x)))));
    bool bad = !is_zero_now(cross);
    expr_free(cross);
    if (bad) { expr_free(c1); return false; }
    *a = simp(Neg(c1));
    return true;
}

/* Exp[c x^2], pure quadratic: *A2 = -c, i.e. a^2 in e^(-a^2 x^2). */
static bool conv_gauss_a2(const Expr* K, const Expr* x, Expr** A2) {
    Expr* e = exp_exponent(K);
    if (!e) return false;
    Expr* c = simp(Tms(cp(e), Pw(cp(x), mk_int(-2))));
    if (!free_of_x_now(c, x)) { expr_free(c); return false; }
    Expr* cross = simp(Pls(cp(e), Neg(Tms(cp(c), Pw(cp(x), mk_int(2))))));
    bool bad = !is_zero_now(cross);
    expr_free(cross);
    if (bad) { expr_free(c); return false; }
    *A2 = simp(Neg(c));
    return true;
}

/* True iff simp(p - q) == 0 (borrowed p, q). */
static bool conv_equal(const Expr* p, const Expr* q) {
    Expr* d = simp(Pls(cp(p), Neg(cp(q))));
    bool eq = is_zero_now(d);
    expr_free(d);
    return eq;
}

/* BesselK[mu, a x] BesselK[nu, a x], equal scale (Barnes' first lemma):
 *   M = 2^(s-3) a^(-s) Gamma((s+mu+nu)/2) Gamma((s+mu-nu)/2)
 *         Gamma((s-mu+nu)/2) Gamma((s-mu-nu)/2) / Gamma(s),  Re s > |mu| + |nu|. */
static bool conv_KK(const Expr* ka, const Expr* kb, const Expr* x,
                    const Expr* sv, Expr** M, Expr** P) {
    Expr *mu = NULL, *nu = NULL, *la = NULL, *lb = NULL;
    if (!conv_bessel(ka, "BesselK", x, &mu, &la)) return false;
    if (!conv_bessel(kb, "BesselK", x, &nu, &lb)) { expr_free(mu); expr_free(la); return false; }
    if (!conv_equal(la, lb)) { expr_free(mu); expr_free(nu); expr_free(la); expr_free(lb); return false; }
    Expr *leff = NULL, *fac = NULL;                     /* decays on Re a > 0 */
    Expr* reg = scale_region(SCALE_HALF, la, NULL, sv, &leff, &fac);
    *M = Tms(Pw(mk_int(2), Pls(cp(sv), mk_int(-3))),
         Tms(Pw(leff, Neg(cp(sv))),
         Tms(Pw(Gamma_(cp(sv)), mk_int(-1)),
         Tms(Gamma_(Half(Pls(cp(sv), Pls(cp(mu), cp(nu))))),
         Tms(Gamma_(Half(Pls(cp(sv), Pls(cp(mu), Neg(cp(nu)))))),
         Tms(Gamma_(Half(Pls(cp(sv), Pls(Neg(cp(mu)), cp(nu))))),
             Gamma_(Half(Pls(cp(sv), Neg(Pls(cp(mu), cp(nu))))))))))));
    *P = And2(reg,
         And2(And2(Gt(Pls(cp(sv), Pls(cp(mu), cp(nu))), mk_int(0)),
                   Gt(Pls(cp(sv), Pls(cp(mu), Neg(cp(nu)))), mk_int(0))),
              And2(Gt(Pls(cp(sv), Pls(Neg(cp(mu)), cp(nu))), mk_int(0)),
                   Gt(Pls(cp(sv), Neg(Pls(cp(mu), cp(nu)))), mk_int(0)))));
    expr_free(mu); expr_free(nu); expr_free(la); expr_free(lb);
    return true;
}

/* BesselJ[nu, a x] BesselK[nu, a x], equal order and scale (Kummer's theorem):
 *   M = 2^(s-2) a^(-s) Gamma(s/2) Gamma(1+nu/2+s/4)
 *         / ((nu+s/2) Gamma(1+nu/2-s/4)),   Re s > 0 && Re(s+2 nu) > 0. */
static bool conv_JK(const Expr* kj, const Expr* kk, const Expr* x,
                    const Expr* sv, Expr** M, Expr** P) {
    Expr *nj = NULL, *nk = NULL, *lj = NULL, *lk = NULL;
    if (!conv_bessel(kj, "BesselJ", x, &nj, &lj)) return false;
    if (!conv_bessel(kk, "BesselK", x, &nk, &lk)) { expr_free(nj); expr_free(lj); return false; }
    bool ok = conv_equal(lj, lk) && conv_equal(nj, nk);   /* equal scale AND order */
    if (!ok) { expr_free(nj); expr_free(nk); expr_free(lj); expr_free(lk); return false; }
    Expr* nuh = Half(cp(nj));                  /* nu/2 */
    Expr* sq  = Tms(Rat(1, 4), cp(sv));        /* s/4  */
    *M = Tms(Pw(mk_int(2), Pls(cp(sv), mk_int(-2))),
         Tms(Pw(cp(lj), Neg(cp(sv))),
         Tms(Gamma_(Half(cp(sv))),
         Tms(Gamma_(Pls(mk_int(1), Pls(cp(nuh), cp(sq)))),
         Tms(Pw(Pls(cp(nj), Half(cp(sv))), mk_int(-1)),
             Pw(Gamma_(Pls(mk_int(1), Pls(cp(nuh), Neg(cp(sq))))), mk_int(-1)))))));
    /* J_nu(a x) grows like e^(|Im a| x) and K_nu(a x) decays like
     * e^(-Re a x): the product converges for Re a > |Im a| (|Arg a| < Pi/4),
     * where a^(-s) is analytic. */
    Expr* reg = scale_proves(Gt(cp(lj), mk_int(0))) ? mk_sym("True")
              : Gt(mk_fn1("Re", cp(lj)), mk_fn1("Abs", mk_fn1("Im", cp(lj))));
    *P = And2(reg,
         And2(Gt(cp(sv), mk_int(0)),
              Gt(Pls(cp(sv), Tms(mk_int(2), cp(nj))), mk_int(0))));
    expr_free(nuh); expr_free(sq);
    expr_free(nj); expr_free(nk); expr_free(lj); expr_free(lk);
    return true;
}

/* Exp[-a x] BesselJ[nu, b x] (distinct scales), the 2F1:
 *   M = (b/2)^nu Gamma(s+nu) / (a^(s+nu) Gamma(nu+1))
 *         2F1((s+nu)/2, (s+nu+1)/2; nu+1; -b^2/a^2),  Re(s+nu) > 0 && Re a > 0. */
static bool conv_expJ(const Expr* ke, const Expr* kj, const Expr* x,
                      const Expr* sv, Expr** M, Expr** P) {
    Expr* a = NULL;
    if (!conv_exp_rate(ke, x, &a)) return false;
    Expr *nu = NULL, *b = NULL;
    if (!conv_bessel(kj, "BesselJ", x, &nu, &b)) { expr_free(a); return false; }
    Expr* spn = Pls(cp(sv), cp(nu));           /* s+nu */
    Expr* f = mk_fn4("Hypergeometric2F1",
                     Half(cp(spn)),
                     Half(Pls(cp(spn), mk_int(1))),
                     Pls(cp(nu), mk_int(1)),
                     Neg(Tms(Pw(cp(b), mk_int(2)), Pw(cp(a), mk_int(-2)))));
    *M = Tms(Pw(Half(cp(b)), cp(nu)),
         Tms(Gamma_(cp(spn)),
         Tms(Pw(cp(a), Neg(cp(spn))),
         Tms(Pw(Gamma_(Pls(cp(nu), mk_int(1))), mk_int(-1)), f))));
    /* J_nu(b x) grows like e^(|Im b| x): convergence is Re a > |Im b|.  The
     * closed form depends on b through (b/2)^nu and b^2 only, which is J_nu's
     * own (b x/2)^nu-times-entire structure on the principal branch, so it
     * holds for every b in that region -- b < 0 included -- with no
     * reflection (and the 2F1 argument -b^2/a^2 never reaches its cut there). */
    *P = And2(Gt(mk_fn1("Re", cp(a)), mk_fn1("Abs", mk_fn1("Im", cp(b)))),
              Gt(cp(spn), mk_int(0)));
    expr_free(spn); expr_free(a); expr_free(nu); expr_free(b);
    return true;
}

/* Exp[-a^2 x^2] BesselJ[nu, b x] (Weber's 2nd exponential integral), the 1F1:
 *   M = b^nu Gamma((s+nu)/2) / (2^(nu+1) (a^2)^((s+nu)/2) Gamma(nu+1))
 *         1F1((s+nu)/2; nu+1; -b^2/(4 a^2)),  Re(s+nu) > 0 && Re a^2 > 0. */
static bool conv_gaussJ(const Expr* kg, const Expr* kj, const Expr* x,
                        const Expr* sv, Expr** M, Expr** P) {
    Expr* A2 = NULL;
    if (!conv_gauss_a2(kg, x, &A2)) return false;
    Expr *nu = NULL, *b = NULL;
    if (!conv_bessel(kj, "BesselJ", x, &nu, &b)) { expr_free(A2); return false; }
    Expr* shalf = Half(Pls(cp(sv), cp(nu)));   /* (s+nu)/2 */
    Expr* f = mk_fn3("Hypergeometric1F1",
                     cp(shalf),
                     Pls(cp(nu), mk_int(1)),
                     Neg(Tms(Pw(cp(b), mk_int(2)),
                             Pw(Tms(mk_int(4), cp(A2)), mk_int(-1)))));
    *M = Tms(Pw(cp(b), cp(nu)),
         Tms(Gamma_(cp(shalf)),
         Tms(Pw(mk_int(2), Neg(Pls(cp(nu), mk_int(1)))),
         Tms(Pw(cp(A2), Neg(cp(shalf))),
         Tms(Pw(Gamma_(Pls(cp(nu), mk_int(1))), mk_int(-1)), f)))));
    /* The Gaussian dominates J_nu's e^(|Im b| x) growth, so Re a^2 > 0 is the
     * whole convergence condition; the closed form depends on b through b^nu
     * and b^2 only (J_nu's own branch structure), so it holds for every b. */
    *P = And2(Gt(mk_fn1("Re", cp(A2)), mk_int(0)),
              Gt(Pls(cp(sv), cp(nu)), mk_int(0)));
    expr_free(shalf); expr_free(A2); expr_free(nu); expr_free(b);
    return true;
}

/* BesselJ[mu, a x] BesselJ[nu, a x], equal scale (Weber-Schafheitlin): the
 * product is a single 2F3, so dispatch_kernel (rec_pfq + the x^2 monomial
 * wrapper) closes it to the Weber-Schafheitlin Gamma ratio.  The x^(mu+nu)
 * prefactor folds in by shifting the spectral variable to s+mu+nu.  (A Times
 * pattern rule cannot do this: the matcher will not pull the two BesselJ out of
 * a larger flat product such as x^(s-1) J J.) */
static bool conv_JJ(const Expr* ka, const Expr* kb, const Expr* x,
                    const Expr* sv, Expr* assumptions, Expr** M, Expr** P) {
    Expr *mu = NULL, *nu = NULL, *la = NULL, *lb = NULL;
    if (!conv_bessel(ka, "BesselJ", x, &mu, &la)) return false;
    if (!conv_bessel(kb, "BesselJ", x, &nu, &lb)) { expr_free(mu); expr_free(la); return false; }
    if (!conv_equal(la, lb)) { expr_free(mu); expr_free(nu); expr_free(la); expr_free(lb); return false; }
    Expr* mpn = Pls(cp(mu), cp(nu));                              /* mu+nu */
    Expr* up  = mk_fn2("List", Half(Pls(cp(mpn), mk_int(1))),     /* (mu+nu+1)/2 */
                               Half(Pls(cp(mpn), mk_int(2))));    /* (mu+nu+2)/2 */
    Expr* lo  = mk_fn3("List", Pls(cp(mu), mk_int(1)),            /* mu+1 */
                               Pls(cp(nu), mk_int(1)),            /* nu+1 */
                               Pls(cp(mpn), mk_int(1)));          /* mu+nu+1 */
    /* The 2F3 is taken at unit scale, -x^2; the scale is applied after:
     * real a only, J_mu J_nu(-y) = (-1)^(mu+nu) J_mu J_nu(y), so
     * M = Sign[a]^(mu+nu) |a|^(-s) M_unit (scale_region, SCALE_REAL). */
    Expr* arg = Neg(Pw(cp(x), mk_int(2)));                        /* -x^2 */
    Expr* K   = mk_fn3("HypergeometricPFQ", up, lo, arg);
    Expr* sv0 = simp(Pls(cp(sv), cp(mpn)));                       /* s + mu + nu */
    Expr* Mk = NULL; Expr* Pk = NULL;
    bool ok = dispatch_kernel(K, x, sv0, assumptions, &Mk, &Pk);
    expr_free(K); expr_free(sv0);
    if (!ok) {
        expr_free(mu); expr_free(nu); expr_free(la); expr_free(lb); expr_free(mpn);
        return false;
    }
    Expr *leff = NULL, *fac = NULL;
    Expr* reg = scale_region(SCALE_REAL, la, mpn, sv, &leff, &fac);
    Expr* C = Tms(Pw(Rat(1, 2), cp(mpn)),                         /* (1/2)^(mu+nu) */
                  Pw(Tms(Gamma_(Pls(cp(mu), mk_int(1))),
                         Gamma_(Pls(cp(nu), mk_int(1)))), mk_int(-1)));
    *M = scale_times(fac, Tms(Pw(leff, Neg(cp(sv))), Tms(C, Mk)));
    *P = And2(reg, Pk ? Pk : mk_sym("True"));
    expr_free(mu); expr_free(nu); expr_free(la); expr_free(lb); expr_free(mpn);
    return true;
}

/* Exp[-a x] Sin[b x] / Exp[-a x] Cos[b x], a > 0, b > 0:
 *   M = Gamma(s) (a^2 + b^2)^(-s/2) {Sin,Cos}(s ArcTan[b/a]),
 *   strip Re s > -1 (Sin) / Re s > 0 (Cos).
 * From e^{-a x} sin(b x) = Im e^{-(a - i b) x}, e^{-a x} cos(b x) = Re e^{-(a - i b) x},
 * and M[e^{-c x}](s) = c^{-s} Gamma(s) for Re c > 0, with c = a - i b:
 * |c| = sqrt(a^2 + b^2), arg c = -ArcTan(b/a), so c^{-s} = (a^2+b^2)^(-s/2)
 * e^{i s ArcTan(b/a)}, and taking the imaginary/real part gives the sin/cos.
 * (Generalizes the bare exp and bare trig transforms: a=0 recovers M[sin/cos],
 * b=0 recovers M[exp].) */
static bool conv_exp_trig(const Expr* ke, const Expr* kt, const Expr* x,
                          const Expr* sv, Expr** M, Expr** P) {
    bool is_sin = head_name_is(kt, "Sin");
    bool is_cos = head_name_is(kt, "Cos");
    if ((!is_sin && !is_cos) || kt->data.function.arg_count != 1) return false;
    Expr* a = NULL;
    if (!conv_exp_rate(ke, x, &a)) return false;                /* ke = Exp[-a x] */
    Expr* b = linear_coeff(kt->data.function.args[0], x);       /* kt = {Sin,Cos}[b x] */
    if (!b) { expr_free(a); return false; }
    Expr* at = mk_fn1("ArcTan", Tms(cp(b), Pw(cp(a), mk_int(-1))));   /* ArcTan[b/a] */
    Expr* trig = is_sin ? mk_fn1("Sin", Tms(cp(sv), cp(at)))
                        : mk_fn1("Cos", Tms(cp(sv), cp(at)));
    expr_free(at);
    *M = Tms(Gamma_(cp(sv)),
             Tms(Pw(Pls(Pw(cp(a), mk_int(2)), Pw(cp(b), mk_int(2))), Neg(Half(cp(sv)))),
                 trig));
    /* {Sin,Cos}[b x] = combination of e^(+-I b x), so the two exponentials
     * e^(-(a -+ I b) x) both decay iff Re a > |Im b|.  On that region
     * Re(a -+ I b) > 0, so Log(a^2 + b^2) = Log(a - I b) + Log(a + I b) and
     * ArcTan[b/a] = (I/2)(Log(a - I b) - Log(a + I b)) hold on the principal
     * branch: the closed form is exact for every such (a, b) -- every real b
     * (negative b included, ArcTan being odd) and complex a, b alike. */
    *P = And2(Gt(mk_fn1("Re", cp(a)), mk_fn1("Abs", mk_fn1("Im", cp(b)))),
              Gt(cp(sv), mk_int(is_sin ? -1 : 0)));
    expr_free(a); expr_free(b);
    return true;
}

/* Dispatch a two-kernel product to the convolution closed forms (both orderings
 * for the asymmetric families). */
static bool rec_convolution_core(Expr** kernels, size_t nk, const Expr* x,
                                 const Expr* sv, Expr* assumptions, Expr** M, Expr** P);
static bool rec_convolution(Expr** kernels, size_t nk, const Expr* x,
                            const Expr* sv, Expr* assumptions, Expr** M, Expr** P) {
    Expr* saved = g_scale_as;            /* scale_region reads the assumptions */
    g_scale_as = assumptions;
    bool ok = rec_convolution_core(kernels, nk, x, sv, assumptions, M, P);
    g_scale_as = saved;
    return ok;
}
static bool rec_convolution_core(Expr** kernels, size_t nk, const Expr* x,
                                 const Expr* sv, Expr* assumptions, Expr** M, Expr** P) {
    if (nk != 2) return false;
    Expr* k0 = kernels[0];
    Expr* k1 = kernels[1];
    if (conv_JJ(k0, k1, x, sv, assumptions, M, P)) return true;
    if (conv_KK(k0, k1, x, sv, M, P)) return true;
    if (conv_JK(k0, k1, x, sv, M, P) || conv_JK(k1, k0, x, sv, M, P)) return true;
    if (conv_expJ(k0, k1, x, sv, M, P) || conv_expJ(k1, k0, x, sv, M, P)) return true;
    if (conv_gaussJ(k0, k1, x, sv, M, P) || conv_gaussJ(k1, k0, x, sv, M, P)) return true;
    if (conv_exp_trig(k0, k1, x, sv, M, P) || conv_exp_trig(k1, k0, x, sv, M, P)) return true;
    return false;
}

static bool dispatch_term(Expr** kernels, size_t nk, const Expr* x,
                          const Expr* sv, Expr* assumptions, Expr** M, Expr** P) {
    *M = *P = NULL;
    if (nk == 1 && dispatch_kernel(kernels[0], x, sv, assumptions, M, P)) return true;
    Expr* saved = g_scale_as;            /* scale_region reads the assumptions */
    g_scale_as = assumptions;
    bool ok = rec_logpow(kernels, nk, x, sv, M, P) ||
              rec_convolution(kernels, nk, x, sv, assumptions, M, P);
    g_scale_as = saved;
    return ok;
}

/* True iff `e` is the bare symbol `name`. */
static bool sym_is(const Expr* e, const char* name) {
    return e && e->type == EXPR_SYMBOL && strcmp(e->data.symbol.name, name) == 0;
}

/* Refine verdict for `pred` under `as`: +1 proved True, -1 proved False,
 * 0 undecided.  Non-consuming. */
static int refine_verdict(const Expr* pred, const Expr* as) {
    if (!as) return 0;
    Expr* rf = ev2("Refine", cp((Expr*)pred), cp((Expr*)as));
    int v = sym_is(rf, "True") ? 1 : (sym_is(rf, "False") ? -1 : 0);
    expr_free(rf);
    return v;
}

/* Append the atomic assumption predicates of `as` to out[] (flattening And and
 * List; each binary relation or chained Inequality stays whole -- Refine
 * discharges a strip conjunct from such a single atom, e.g. 0<Re[s]<3/4 proves
 * s>0 and even 2s<3/2, but cannot use several atoms jointly).  Borrowed
 * pointers into `as`; returns the new count. */
static size_t collect_assumption_atoms(const Expr* as, const Expr** out,
                                       size_t n, size_t cap) {
    if (!as || n >= cap) return n;
    if (head_name_is(as, "And") || head_name_is(as, "List")) {
        for (size_t i = 0; i < as->data.function.arg_count && n < cap; i++)
            n = collect_assumption_atoms(as->data.function.args[i], out, n, cap);
        return n;
    }
    out[n++] = as;
    return n;
}

/* Verdict for one predicate: try the full assumptions (joint), then each atom
 * alone, since Refine discharges only against a single matching atom. */
static int discharge_atom(const Expr* pred, const Expr* as,
                          const Expr** atoms, size_t na) {
    int v = refine_verdict(pred, as);
    if (v != 0) return v;
    for (size_t i = 0; i < na; i++) {
        int av = refine_verdict(pred, atoms[i]);
        if (av != 0) return av;                 /* first decisive atom wins */
    }
    return 0;
}

/* Reduce a convergence strip `pred` under `as`, returning True / False / a
 * residual predicate (owned; consumes `pred`).  Simplify decides the cases it
 * can; a residual it leaves open is re-attempted with Refine, which reasons
 * about real parts where Simplify does not -- so a user assumption phrased on
 * Re[...] (or a sign, a>0) collapses a bare-s strip (e.g. Re[s]>0 discharges s>0)
 * that Simplify alone leaves as a ConditionalExpression.  Refine does NOT
 * distribute over And (it proves `a>0` and `s>0` separately but leaves
 * `s>0 && a>0` intact), so a conjunction strip is discharged conjunct by
 * conjunct: proved-True conjuncts drop, a proved-False one declines, the rest
 * remain as the carried residual.  The Mellin strip is intrinsically a condition
 * on Re s, so this matches the engine's real-by-default convention (prove_true,
 * iv_prove_*) and Mathematica.  Sound and additive: Refine only upgrades an
 * undecided residual; it never manufactures acceptance of a divergent strip. */
static Expr* discharge_strip(Expr* pred, Expr* as) {
    Expr* ps = simp2(pred, as);                 /* consumes pred */
    if (!as || sym_is(ps, "True") || sym_is(ps, "False")) return ps;
    const Expr* atoms[32];
    size_t na = collect_assumption_atoms(as, atoms, 0, 32);
    int v = discharge_atom(ps, as, atoms, na);  /* whole-predicate attempt */
    if (v != 0) { expr_free(ps); return mk_sym(v > 0 ? "True" : "False"); }
    if (head_name_is(ps, "And")) {              /* all-or-nothing conjunct check */
        bool all_true = true;
        for (size_t i = 0; i < ps->data.function.arg_count; i++) {
            int cv = discharge_atom(ps->data.function.args[i], as, atoms, na);
            if (cv < 0) { expr_free(ps); return mk_sym("False"); } /* decline */
            if (cv == 0) all_true = false;
        }
        /* Collapse only when the assumptions prove the WHOLE strip; otherwise
         * carry it intact (Mathematica does not partially drop conjuncts -- a
         * ConditionalExpression must state its full convergence region, sound
         * even outside the assumptions that produced it). */
        if (all_true) { expr_free(ps); return mk_sym("True"); }
    }
    return ps;                                  /* genuine residual, carried whole */
}

/* Every occurrence of the subtree s in e replaced by Re[s] (consumes e); e
 * unchanged when s is numeric (Re is the identity on a real number, and a
 * numeric strip is decided outright). */
static Expr* re_subst_rec(const Expr* e, const Expr* s) {
    if (expr_eq((Expr*)e, (Expr*)s)) return mk_fn1("Re", cp(s));
    if (e->type != EXPR_FUNCTION) return cp(e);
    size_t n = e->data.function.arg_count;
    Expr** args = malloc((n ? n : 1) * sizeof(Expr*));
    for (size_t i = 0; i < n; i++) args[i] = re_subst_rec(e->data.function.args[i], s);
    Expr* r = expr_new_function(cp(e->data.function.head), args, n);
    free(args);
    return r;
}
/* True iff `u` is real by construction: a real number, or a Re/Im/Abs value. */
static bool real_by_construction(const Expr* u) {
    if (head_name_is(u, "Re") || head_name_is(u, "Im") || head_name_is(u, "Abs"))
        return true;
    Expr* q = ev1("NumericQ", cp(u));
    bool num = sym_is(q, "True");
    expr_free(q);
    if (!num) return false;
    Expr* im = ev1("Im", cp(u));
    bool real = is_zero_now(im);
    expr_free(im);
    return real;
}

/* `u` is asserted real by a sibling Element[u, Reals] of the same And. */
static bool real_guarded(const Expr* u, const Expr** guards, size_t ng) {
    for (size_t i = 0; i < ng; i++) if (expr_eq((Expr*)u, (Expr*)guards[i])) return true;
    return false;
}

/* Every ordering comparison of P stated on real parts (non-consuming).  A
 * convergence strip is a set of conditions Re(linear form) > c -- on the
 * spectral variable AND on the parameters of the kernel: s > -nu for BesselJ is
 * Re(s + nu) > 0, so at s = 1 the carried condition must read Re[nu] > -1, not
 * nu > -1 (which is not Boolean at a complex nu).  A side that is real by
 * construction, or that a sibling Element[u, Reals] guards (the positive-axis
 * scale condition Element[lam, Reals] && lam > 0), is left as written. */
static Expr* cmp_on_real_parts(const Expr* e, const Expr** guards, size_t ng) {
    if (e->type != EXPR_FUNCTION) return cp(e);
    size_t n = e->data.function.arg_count;
    bool cmp = n == 2 && (head_name_is(e, "Greater") || head_name_is(e, "Less") ||
                          head_name_is(e, "GreaterEqual") || head_name_is(e, "LessEqual"));
    const Expr* gl[16];
    size_t ngl = ng;
    if (head_name_is(e, "And")) {                       /* collect Element guards */
        for (size_t i = 0; i < ng && i < 16; i++) gl[i] = guards[i];
        for (size_t i = 0; i < n && ngl < 16; i++) {
            const Expr* a = e->data.function.args[i];
            if (head_name_is(a, "Element") && a->data.function.arg_count == 2 &&
                sym_is(a->data.function.args[1], "Reals"))
                gl[ngl++] = a->data.function.args[0];
        }
        guards = gl;
        ng = ngl;
    }
    Expr** args = malloc((n ? n : 1) * sizeof(Expr*));
    for (size_t i = 0; i < n; i++) {
        const Expr* a = e->data.function.args[i];
        if (cmp && !real_by_construction(a) && !real_guarded(a, guards, ng))
            args[i] = mk_fn1("Re", cp(a));
        else if (cmp)
            args[i] = cp(a);
        else
            args[i] = cmp_on_real_parts(a, guards, ng);
    }
    Expr* r = expr_new_function(cp(e->data.function.head), args, n);
    free(args);
    return r;
}

static Expr* strip_on_real_part(Expr* P, const Expr* s) {
    if (!P || !s) return P;
    Expr* nq = ev1("NumericQ", cp(s));
    bool numeric = sym_is(nq, "True");
    if (nq) expr_free(nq);
    if (!numeric) {
        Expr* r = re_subst_rec(P, s);
        expr_free(P);
        P = r;
    }
    Expr* r = cmp_on_real_parts(P, NULL, 0);
    expr_free(P);
    return r;
}

/* Value of Integrate[term, {x, 0, Infinity}], or NULL if the term is out of
 * scope or provably divergent.  On success the convergence strip, reduced under
 * `assumptions`, is returned via *cond_out: NULL if it is discharged (proved
 * True), else the residual predicate to carry as a ConditionalExpression. */
static Expr* mellin_term_core(Expr* term, const Expr* x, Expr* assumptions,
                              Expr** cond_out) {
    *cond_out = NULL;
    Expr *C = NULL, *rho = NULL;
    Expr* kernels[16]; size_t nk = 0; long kw = 0;
    if (!split_term(term, x, &C, &rho, kernels, &nk, 16, &kw)) return NULL;
    if (nk == 0) { expr_free(C); expr_free(rho); return NULL; }  /* pure (log)power diverges */

    Expr* s = simp(Pls(cp(rho), mk_int(1)));             /* s = rho + 1 */
    expr_free(rho);

    Expr *M = NULL, *P = NULL;
    if (kw == 0) {
        if (!dispatch_term(kernels, nk, x, s, assumptions, &M, &P)) {
            expr_free(C); expr_free(s); return NULL;
        }
    } else {
        /* x^rho Log[x]^kw R(x): since d/ds x^(s-1) = x^(s-1) Log x, a Log[x]^kw
         * weight is the kw-th s-derivative of the base transform M_R(s).  Build
         * M_R in a fresh spectral symbol, differentiate kw times, then set s.
         * Log^kw is dominated by x^(+-eps), so R's OPEN strip carries unchanged. */
        Expr* sv = mk_sym("RmtLogSpectral");
        if (!dispatch_term(kernels, nk, x, sv, assumptions, &M, &P)) {
            expr_free(sv); expr_free(C); expr_free(s); return NULL;
        }
        for (long i = 0; i < kw; i++) M = ev2("D", M, cp(sv));
        M = ev2("ReplaceAll", M, mk_fn2("Rule", cp(sv), cp(s)));
        P = ev2("ReplaceAll", P, mk_fn2("Rule", cp(sv), cp(s)));
        expr_free(sv);
    }
    /* Reduce the strip against the assumptions.  True -> discharged; False ->
     * provably divergent (decline); otherwise carry it as a residual. */
    /* The strip is a condition on Re s (the recognizers write it on s itself,
     * the engine's real-by-default convention).  State it on Re s, so a
     * carried ConditionalExpression is correct for a complex parameter too:
     * x^k E^-x converges for Re[k] > -1, and `k > -1` is False at k = I where
     * the integral exists.  Real assumptions still discharge it (Refine maps
     * Re[k] -> k under k > 0).  Scale conditions (lam > 0) do not contain s
     * and are untouched. */
    P = strip_on_real_part(P, s);
    Expr* Ps = discharge_strip(cp(P), assumptions);
    expr_free(P);
    if (sym_is(Ps, "False")) {
        expr_free(Ps); expr_free(C); expr_free(s); expr_free(M); return NULL;
    }

    Expr* val = simp2(Tms(cp(C), cp(M)), assumptions);
    expr_free(M);
    /* Removable singularity of the closed form at an interior point.  Inside
     * the open convergence strip the Mellin transform is analytic in s, but its
     * Gamma-product closed form can be a 0 * ComplexInfinity there (e^-x Sin[x]
     * at s = 0: Gamma[s] Sin[s Pi/4] 2^(-s/2)), which evaluates to Indeterminate.
     * Only when the strip is PROVED (Ps == True) is the value the limit of the
     * transform in a fresh spectral variable -- at a strip boundary the strip
     * test has already declined, so this never manufactures a divergent value. */
    if (!is_finite_value(val) && sym_is(Ps, "True") && kw == 0) {
        Expr* sv = mk_sym("RmtLimitSpectral");
        Expr *Ml = NULL, *Pl = NULL;
        if (dispatch_term(kernels, nk, x, sv, assumptions, &Ml, &Pl)) {
            Expr* lim = ev2("Limit", Tms(cp(C), Ml),
                            mk_fn2("Rule", cp(sv), cp(s)));
            Ml = NULL;
            if (is_finite_value(lim)) {
                if (val) expr_free(val);
                val = simp2(lim, assumptions);
            } else if (lim) expr_free(lim);
        }
        if (Ml) expr_free(Ml);
        if (Pl) expr_free(Pl);
        expr_free(sv);
    }
    expr_free(C); expr_free(s);
    if (!is_finite_value(val)) {                           /* boundary/divergent */
        if (val) expr_free(val);
        expr_free(Ps);
        return NULL;
    }
    if (sym_is(Ps, "True")) expr_free(Ps);                 /* strip discharged */
    else *cond_out = Ps;                                   /* residual condition */
    return val;
}

/* mellin_term_core under the arithmetic-warning probe mute.  Building the
 * closed form evaluates the transform AT the evaluation point, which can land
 * on a pole or a removable 0 * ComplexInfinity of the Gamma product: that is
 * an internal probe (an Indeterminate there declines, or is replaced by the
 * limit), never a user event, so its Infinity::indet / Power::infy must not
 * reach the user -- nor an enclosing Check[], which would otherwise return its
 * failure branch for an integral a later stage closes.  Single exit, so the
 * push/pop pair cannot unbalance. */
static Expr* mellin_term(Expr* term, const Expr* x, Expr* assumptions,
                         Expr** cond_out) {
    arith_warnings_mute_push();
    Expr* r = mellin_term_core(term, x, assumptions, cond_out);
    arith_warnings_mute_pop();
    return r;
}

/* Reduction pre-pass (applied before Expand): rewrite special-function and
 * product kernels that are hypergeometric but not stored as HypergeometricPFQ
 * into pFq form, so rec_pfq (with the monomial wrapper for x^k arguments) closes
 * them.
 *
 * Crucially this runs on the *whole* integrand before Expand distributes, so a
 * cancellation kernel such as the lower incomplete gamma
 *   Gamma[a] - Gamma[a, x] = z^a/a 1F1(a; a+1; -z)
 * is recognised as one convergent kernel -- if Expand split it first, each half
 * (Gamma[a] x^(...) and -Gamma[a,x] x^(...)) would be individually divergent.
 *
 * The Bessel-square rule turns a genuine product of two transcendental kernels
 * (a Mellin convolution) into a single 1F2 via
 *   J_nu(z)^2 = (z/2)^(2nu)/Gamma(nu+1)^2 1F2(nu+1/2; 2nu+1, nu+1; -z^2),
 * so the convolution closes through rec_pfq rather than a Barnes integral.
 * Each rule is a proven identity (all verified numerically in the tests). */
static Expr* reduce_to_hypergeometric(const Expr* f) {
    /* Cheap guard: only pay the parse/replace cost when a reducible head is
     * present. */
    if (!contains_symbol_name(f, "Erf") &&
        !contains_symbol_name(f, "Gamma") && !contains_symbol_name(f, "BesselJ") &&
        !contains_symbol_name(f, "SinIntegral") && !contains_symbol_name(f, "StruveH") &&
        !contains_symbol_name(f, "EllipticK") && !contains_symbol_name(f, "EllipticE") &&
        !contains_symbol_name(f, "BesselY") && !contains_symbol_name(f, "Coth"))
        return cp(f);
    /* Each kernel that IS a single entire/alternating pFq collapses here into
     * HypergeometricPFQ, so the Ramanujan-Master-Theorem recognizer rec_pfq (with
     * the monomial x^k wrapper) closes it uniformly with the correct Gamma-ratio
     * and strip.  Erfc is deliberately NOT reduced: its series carries a bare
     * constant 1 (so 1 - erf would split into a divergent term under Expand) --
     * it is handled instead by the operational-calculus IBP fallback, which
     * differentiates it to the Gaussian.  Each rule is a proven identity (the
     * tests verify numerically):
     *   Si(z) = z 1F2(1/2; 3/2,3/2; -z^2/4)
     *   H_nu(z) = (z/2)^(nu+1) (2/(Sqrt[Pi] Gamma[nu+3/2])) 1F2(1; 3/2,nu+3/2; -z^2/4)
     * (the Struve prefactor 2/(Sqrt[Pi]Gamma[nu+3/2]) gives the correct leading
     *  H_0(z) ~ 2z/Pi). */
    static const char* RULES =
        "{ Erf[u_] :> (2/Sqrt[Pi]) u Integrate`RMTPFQ[{1/2}, {3/2}, -u^2], "
        "  Gamma[a_] - Gamma[a_, z_] :> z^a/a Integrate`RMTPFQ[{a}, {a+1}, -z], "
        "  BesselJ[nu_, z_]^2 :> (z/2)^(2 nu)/Gamma[nu+1]^2 "
        "      Integrate`RMTPFQ[{nu+1/2}, {2 nu+1, nu+1}, -z^2], "
        "  SinIntegral[u_] :> u Integrate`RMTPFQ[{1/2}, {3/2, 3/2}, -u^2/4], "
        "  StruveH[nu_, u_] :> (u/2)^(nu+1) (2/(Sqrt[Pi] Gamma[nu+3/2])) "
        "      Integrate`RMTPFQ[{1}, {3/2, nu+3/2}, -u^2/4], "
        /* Complete elliptic integrals are single 2F1s (Gauss), so rec_pfq
         * closes them with the right Gamma-ratio and strip 0 < Re s < 1/2. */
        "  EllipticK[z_] :> (Pi/2) Integrate`RMTPFQ[{1/2, 1/2}, {1}, z], "
        "  EllipticE[z_] :> (Pi/2) Integrate`RMTPFQ[{-1/2, 1/2}, {1}, z], "
        /* Y_nu is a cos(nu pi)/sin(nu pi) combination of J_nu and J_{-nu}; after
         * Expand each half is a single BesselJ closed by rec_bessel, and the two
         * strips intersect to Re s > |Re nu|, Re s < 3/2.  (Integer nu is a
         * removable 0/0 that this rule leaves to decline.) */
        "  BesselY[nu_, z_] :> (Cos[nu Pi] BesselJ[nu, z] - BesselJ[-nu, z]) / "
        "      Sin[nu Pi], "
        /* Coth[u] - 1 = 2/(e^{2u}-1) is the Bose kernel (gamma = -1), closed by
         * rec_expgeom as 2 (2 lam)^(-s) Gamma(s) Zeta(s) = 2^(1-s) lam^(-s)
         * Gamma(s) Zeta(s), Re s > 1.  The rule fires only with the explicit -1,
         * so bare Coth[lam x] (which diverges at both ends, no strip) stays
         * unreduced and declines -- exactly the Gamma[a]-Gamma[a,z] precedent. */
        "  Coth[u_] - 1 :> 2/(E^(2 u) - 1) }";
    Expr* rules = parse_expression(RULES);
    if (!rules) return cp(f);
    return ev2("ReplaceRepeated", cp(f), rules);
}

/* -------------------------------------------------------------------------
 * Frullani integrals -- Integrate[(f(a x) - f(b x))/x, {x, 0, Infinity}]
 *                         = (f(0+) - f(Infinity)) Log(b/a),   a, b > 0.
 *
 * A whole-integrand pre-pass (BEFORE Expand splits the sum): each half of a
 * Frullani integrand is individually divergent, so the term-by-term Mellin path
 * cannot see it -- it must be recognised as a single unit.  The scale ratio
 * rho = b/a is read off the two terms structurally and the pairing is verified
 * by the exact identity (t1 /. x -> rho x) + t2 == 0; the two boundary values
 * are the finite limits of f.  Correct-by-construction (Frullani's theorem).
 * ---------------------------------------------------------------------- */

/* The x-scale k of a Frullani term t = C f(k x): C, k x-free, k != 0, with a
 * single x-dependent factor that is Exp[k x] or a unary g[k x] whose argument is
 * exactly k x (no constant offset).  Returns k (owned) or NULL. */
static Expr* frullani_scale(const Expr* t, const Expr* x) {
    Expr* facs[32];
    size_t nf = collect_factors((Expr*)t, facs, 32, 0);
    Expr* F = NULL;                                    /* the sole x-dependent factor */
    for (size_t i = 0; i < nf; i++) {
        if (free_of_x_now(facs[i], x)) continue;
        if (F) return NULL;                            /* more than one x-factor */
        F = facs[i];
    }
    if (!F) return NULL;
    Expr* arg = exp_exponent(F);                       /* Exp[..] / Power[E,..] */
    if (!arg) {
        if (F->type == EXPR_FUNCTION && F->data.function.arg_count == 1)
            arg = F->data.function.args[0];            /* unary g[arg] */
        else return NULL;
    }
    Expr* k = dx(arg, x);
    if (!free_of_x_now(k, x) || is_zero_now(k)) { expr_free(k); return NULL; }
    Expr* off = simp(Pls(cp(arg), Neg(Tms(cp(k), cp(x)))));   /* arg - k x */
    bool linear = is_zero_now(off);
    expr_free(off);
    if (!linear) { expr_free(k); return NULL; }
    return k;
}

/* Resolve a boundary value that Limit could not close because the direction of
 * an exponential infinity depends on a parameter sign: E^DirectedInfinity[dir]
 * (or E^(±Infinity)).  Under the assumptions, a provably-negative real
 * direction decays to 0, a provably-positive one diverges (returns Infinity so
 * the finiteness gate rejects it).  Any other value is returned untouched.
 * Consumes `val`; borrows `assumptions`; returns owned. */
static Expr* frullani_resolve_boundary(Expr* val, Expr* assumptions) {
    if (!val) return val;
    Expr* ex = exp_exponent(val);          /* exponent of E^... / Exp[...] */
    if (!ex) return val;
    Expr* dir = NULL;
    if (head_name_is(ex, "DirectedInfinity") && ex->data.function.arg_count == 1) {
        dir = ex->data.function.args[0];   /* E^DirectedInfinity[dir] */
    } else if (ex->type == EXPR_SYMBOL && ex->data.symbol.name == SYM_Infinity) {
        dir = ex;                            /* E^(+Infinity) => dir > 0 */
    }
    if (!dir) return val;
    if (prove_true(Gt(Neg(cp(dir)), mk_int(0)), assumptions)) {  /* dir < 0 */
        expr_free(val);
        return mk_int(0);
    }
    if (prove_true(Gt(cp(dir), mk_int(0)), assumptions)) {       /* dir > 0 */
        expr_free(val);
        return mk_sym("Infinity");
    }
    return val;
}

/* The boundary value f(point) of a Frullani term.
 *
 * Limit is asked first.  It legitimately declines on the parametric
 * exponential -- Limit[E^(-a x), x -> Infinity] has no value without knowing
 * sign(a), and returning something like E^DirectedInfinity[-a] would be a
 * non-answer dressed up as one -- so when it does, the limit of the *exponent*
 * is taken instead.  That one is decidable (DirectedInfinity[-a]), and
 * re-wrapping it as E^(...) hands frullani_resolve_boundary exactly the shape
 * it settles against the assumptions: a > 0 makes -a < 0, so the tail is 0.
 *
 * Only the x-dependent exponential factor is treated this way; its x-free
 * cofactor C rides along, since lim C E^g = C lim E^g.  Borrows every
 * argument; returns owned (possibly NULL, or a non-finite value the caller's
 * finiteness gate then rejects). */
static Expr* frullani_boundary(const Expr* t, const Expr* x, const Expr* point,
                               Expr* assumptions) {
    Expr* rule = mk_fn2("Rule", cp(x), cp(point));
    Expr* lim  = frullani_resolve_boundary(
                     ev2("Limit", cp(t), cp(rule)), assumptions);
    if (is_finite_value(lim) && !contains_symbol(lim, x)) {
        expr_free(rule);
        return lim;
    }

    /* Oscillatory mean at infinity.  A bounded trig term  C Cos[k x] / C Sin[k x]
     * (k provably real and nonzero) has no ordinary limit at infinity, but its
     * Cesaro mean is 0 -- the value the generalized Frullani theorem uses for a
     * bounded f whose limit at infinity does not exist.  This closes
     * Integrate[(Cos[a x] - Cos[b x])/x, {x,0,Inf}] = Log[b/a].  Gated to the
     * infinity boundary (at 0 the ordinary limit, 1 or 0, is taken above) and to
     * a single trig factor of a linear real argument, so Cos[k x]^2 (mean 1/2,
     * head Power) and Cosh (k imaginary, sign not provable) do not match. */
    if (point->type == EXPR_SYMBOL &&
        point->data.symbol.name == SYM_Infinity) {
        Expr* facs[32];
        size_t nf = collect_factors((Expr*)t, facs, 32, 0);
        Expr* F = NULL; bool many = false;
        for (size_t i = 0; i < nf; i++) {
            if (free_of_x_now(facs[i], x)) continue;
            if (F) { many = true; break; }
            F = facs[i];
        }
        if (!many && F && F->type == EXPR_FUNCTION && F->data.function.arg_count == 1 &&
            (head_name_is(F, "Cos") || head_name_is(F, "Sin"))) {
            Expr* k = frullani_scale(t, x);
            if (k) {
                bool real_nonzero = prove_true(Gt(cp(k), mk_int(0)), assumptions) ||
                                    prove_true(Gt(Neg(cp(k)), mk_int(0)), assumptions);
                expr_free(k);
                if (real_nonzero) {
                    expr_free(lim);
                    expr_free(rule);
                    return mk_int(0);
                }
            }
        }
    }

    /* Fallback: t = C E^g(x) with a single x-dependent factor. */
    Expr* facs[32];
    size_t nf = collect_factors((Expr*)t, facs, 32, 0);
    Expr* F = NULL;
    Expr* C = mk_int(1);
    for (size_t i = 0; i < nf; i++) {
        if (free_of_x_now(facs[i], x)) { C = Tms(C, cp(facs[i])); continue; }
        if (F) { expr_free(C); expr_free(rule); return lim; }   /* >1 x-factor */
        F = facs[i];
    }
    Expr* g = F ? exp_exponent(F) : NULL;
    if (!g) { expr_free(C); expr_free(rule); return lim; }

    Expr* gl  = ev2("Limit", cp(g), rule);                  /* consumes rule */
    Expr* alt = frullani_resolve_boundary(ExpE(gl), assumptions);
    if (!is_finite_value(alt) || contains_symbol(alt, x)) {
        expr_free(alt); expr_free(C);
        return lim;
    }
    expr_free(lim);
    return simp(Tms(C, alt));
}

/* Integrate[(f(a x) - f(b x))/x, {x, 0, Infinity}].  Borrows f, x, assumptions;
 * returns the owned value or NULL (out of scope / boundary limits not finite). */
static Expr* frullani_try(Expr* f, const Expr* x, Expr* assumptions) {
    Expr* G = ev1("Expand", Tms(cp((Expr*)x), cp(f)));        /* x f = f(a x) - f(b x) */
    if (!G || !head_name_is(G, "Plus") || G->data.function.arg_count != 2) {
        if (G) { expr_free(G); } return NULL;
    }
    Expr* t1 = G->data.function.args[0];
    Expr* t2 = G->data.function.args[1];
    Expr* k1 = frullani_scale(t1, x);
    Expr* k2 = frullani_scale(t2, x);
    Expr* result = NULL;
    if (k1 && k2) {
        Expr* rho = simp(Tms(cp(k2), Pw(cp(k1), mk_int(-1))));    /* b/a */
        Expr* rm1 = simp(Pls(cp(rho), mk_int(-1)));
        /* rho > 0  <=>  k1, k2 have the same sign.  Prove each scale's sign
         * separately in the ">0" orientation: Simplify discharges a linear sign
         * against the assumptions, but not the ratio b/a > 0 directly (nor a
         * "-a < 0" form, which it normalises to "a > 0" without re-discharging). */
        bool both_pos = prove_true(Gt(cp(k1), mk_int(0)), assumptions) &&
                        prove_true(Gt(cp(k2), mk_int(0)), assumptions);
        bool both_neg = prove_true(Gt(Neg(cp(k1)), mk_int(0)), assumptions) &&
                        prove_true(Gt(Neg(cp(k2)), mk_int(0)), assumptions);
        bool ok = (both_pos || both_neg) && !is_zero_now(rm1);
        expr_free(rm1);
        if (ok) {
            /* Verify the pairing: (t1 /. x -> rho x) + t2 == 0 (either split order
             * gives the same value, so one check suffices). */
            Expr* subst = ev2("ReplaceAll", cp(t1),
                              mk_fn2("Rule", cp((Expr*)x), Tms(cp(rho), cp((Expr*)x))));
            Expr* chk = simp(Pls(subst, cp(t2)));
            bool identity = is_zero_now(chk);
            expr_free(chk);
            if (identity) {
                Expr* zero = mk_int(0);
                Expr* inf  = mk_sym("Infinity");
                Expr* f0   = frullani_boundary(t1, x, zero, assumptions);
                Expr* finf = frullani_boundary(t1, x, inf,  assumptions);
                expr_free(zero);
                expr_free(inf);
                if (is_finite_value(f0) && is_finite_value(finf) &&
                    !contains_symbol(f0, x) && !contains_symbol(finf, x)) {
                    result = simp2(Tms(Pls(cp(f0), Neg(cp(finf))),
                                       mk_fn1("Log", cp(rho))), assumptions);
                    if (!is_finite_value(result) || contains_symbol(result, x)) {
                        if (result) { expr_free(result); } result = NULL;
                    }
                }
                if (f0) expr_free(f0);
                if (finf) expr_free(finf);
            }
        }
        expr_free(rho);
    }
    if (k1) expr_free(k1);
    if (k2) expr_free(k2);
    expr_free(G);
    return result;
}

/* -------------------------------------------------------------------------
 * Sin[r x]^k / x^m on [0, Inf) -- the ssp family (Wang pp. 86-87).
 *
 * Reduce the power with TrigReduce (Sin^k -> a sum of 1 / cos(c x) / sin(c x))
 * and apply the analytically-continued Mellin transforms of cos / sin,
 *   Int_0^Inf x^(s-1) cos(c x) dx = Gamma(s) cos(pi s/2) c^(-s),
 *   Int_0^Inf x^(s-1) sin(c x) dx = Gamma(s) sin(pi s/2) c^(-s),   c > 0,
 * at s = 1 - m.  Gamma(s) has a pole at the non-positive integer s, cancelled
 * by the trig zero exactly in the convergent regime; the reflection forms
 *   Gamma(s) cos(pi s/2) = pi / (2 sin(pi s/2) Gamma(1-s)),
 *   Gamma(s) sin(pi s/2) = pi / (2 cos(pi s/2) Gamma(1-s))
 * make that finite value manifest (and blow up to Infinity for a divergent
 * integrand, which the finiteness gate then rejects).  The scaleless constant
 * term of TrigReduce (c = 0) has no Mellin transform and is dropped.
 * ---------------------------------------------------------------------- */

/* Coefficient c of x in a purely-linear argument c*x (c free of x, and
 * arg - c*x simplifies to 0).  Returns NULL if arg is not of that form. */
static Expr* linear_coeff(const Expr* arg, const Expr* x) {
    Expr* c = simp(mk_fn2("Divide", cp((Expr*)arg), cp((Expr*)x)));
    if (!c || contains_symbol(c, x)) { if (c) expr_free(c); return NULL; }
    Expr* resid = simp(mk_fn2("Subtract", cp((Expr*)arg), Tms(cp(c), cp((Expr*)x))));
    bool zero = resid && ((resid->type == EXPR_INTEGER && resid->data.integer == 0) ||
                          (resid->type == EXPR_REAL && resid->data.real == 0.0));
    if (resid) expr_free(resid);
    if (!zero) { expr_free(c); return NULL; }
    return c;
}

/* Mellin contribution of one TrigReduce term `coeff * trig(c x)` at s = 1 - m,
 * or the constant/zero term (returns 0), or NULL if the term is not of the
 * expected form.  `sExpr` is the (owned-by-caller) exponent 1 - m. */
static Expr* sinpow_term(Expr* term, const Expr* x, const Expr* sExpr) {
    /* Split the term into an x-free coefficient and the trig kernel. */
    size_t nf; Expr** fs; Expr* one[1];
    if (head_name_is(term, "Times")) { nf = term->data.function.arg_count; fs = term->data.function.args; }
    else { nf = 1; one[0] = term; fs = one; }

    Expr* coeff = mk_int(1);
    Expr* kernel = NULL;                 /* the Cos[..]/Sin[..] factor */
    for (size_t i = 0; i < nf; i++) {
        Expr* g = fs[i];
        if (!contains_symbol(g, x)) { coeff = Tms(coeff, cp(g)); continue; }
        if ((head_name_is(g, "Cos") || head_name_is(g, "Sin")) &&
            g->data.function.arg_count == 1 && !kernel) {
            kernel = g; continue;
        }
        expr_free(coeff); return NULL;   /* x-dependent non-trig factor */
    }
    if (!kernel) { expr_free(coeff); return mk_int(0); }   /* scaleless constant -> drop */

    Expr* c = linear_coeff(kernel->data.function.args[0], x);
    if (!c) { expr_free(coeff); return NULL; }

    /* Reflection-form bracket, finite in the convergent regime. */
    bool is_cos = head_name_is(kernel, "Cos");
    Expr* halfPis = Tms(Rat(1, 2), Tms(mk_sym("Pi"), cp(sExpr)));   /* pi s / 2 */
    Expr* trig_denom = is_cos ? mk_fn1("Sin", cp(halfPis)) : mk_fn1("Cos", cp(halfPis));
    expr_free(halfPis);
    Expr* bracket = mk_fn2("Divide", mk_sym("Pi"),
        Tms(mk_int(2), Tms(trig_denom, Gamma_(mk_fn2("Subtract", mk_int(1), cp(sExpr))))));
    /* coeff * bracket * c^(-s). */
    Expr* term_val = Tms3(coeff, bracket, Pw(c, Neg(cp(sExpr))));
    return term_val;
}

Expr* integrate_sinpowmono_try(Expr* f, Expr* x, Expr* a, Expr* b, Expr* assumptions) {
    if (!f || !x || !a || !b || x->type != EXPR_SYMBOL) return NULL;
    if (!is_zero_expr(a) || !is_pos_inf(b)) return NULL;
    if (!contains_symbol(f, x)) return NULL;

    /* Parse f = C * Sin[r x]^k * x^(-m), C free of x, r > 0, k>=1, m>=1 ints. */
    size_t nf; Expr** fs; Expr* one[1];
    if (head_name_is(f, "Times")) { nf = f->data.function.arg_count; fs = f->data.function.args; }
    else { nf = 1; one[0] = f; fs = one; }

    Expr* Cc = mk_int(1);
    Expr* rarg = NULL;         /* Sin argument */
    long k = 0, m = 0;
    bool ok = true;
    for (size_t i = 0; i < nf && ok; i++) {
        Expr* g = fs[i];
        if (!contains_symbol(g, x)) { Cc = Tms(Cc, cp(g)); continue; }
        /* Sin[arg] or Sin[arg]^k */
        if (head_name_is(g, "Sin") && g->data.function.arg_count == 1 && !rarg) {
            rarg = g->data.function.args[0]; k = 1; continue;
        }
        if (head_name_is(g, "Power") && g->data.function.arg_count == 2) {
            Expr* base = g->data.function.args[0];
            Expr* e    = g->data.function.args[1];
            if (head_name_is(base, "Sin") && base->data.function.arg_count == 1 &&
                e->type == EXPR_INTEGER && e->data.integer >= 1 && !rarg) {
                rarg = base->data.function.args[0]; k = e->data.integer; continue;
            }
            if (base->type == EXPR_SYMBOL && base->data.symbol.name == x->data.symbol.name &&
                e->type == EXPR_INTEGER && e->data.integer < 0 && m == 0) {
                m = -e->data.integer; continue;
            }
        }
        ok = false;
    }
    if (!ok || !rarg || k < 1 || m < 1) { expr_free(Cc); return NULL; }

    /* The TrigReduce/Mellin sum below is the analytic continuation in s = 1-m:
     * it is finite also where the integral diverges (Sin[x]/x^3 at 0, where
     * m >= k+1; Sin[x]^2/x at Infinity, where the mean term survives).  The
     * shared certificate proves convergence at 0 and at Infinity first. */
    Expr* conv = NULL;
    IConvVerdict cv = integrate_conv_require(f, x, a, b, assumptions, &conv);
    if (cv != ICONV_PROVED && cv != ICONV_CONDITIONAL) { expr_free(Cc); return NULL; }

    Expr* r = linear_coeff(rarg, x);
    if (!r) { expr_free(Cc); if (conv) expr_free(conv); return NULL; }
    /* A positive harmonic frequency is required for the closed form c^(m-1)
     * (= c^(-s)) to carry the magnitude correctly.  A proven-NEGATIVE frequency
     * is handled by analytic continuation: with F(r) the formula the code below
     * computes, Sin oddness gives I(r) = (-1)^k I(|r|) and the per-harmonic
     * c^(m-1) scaling gives F(|r|) = (-1)^(m-1) F(r), so
     *   I(r) = (-1)^(k+m-1) F(r)   for r < 0.
     * (So Sin[a x]/x on [0, Inf) is Pi/2 for a > 0 and -Pi/2 for a < 0.) */
    long freq_sign = 1;
    if (!prove_pos(r, assumptions)) {
        Expr* negr = Neg(cp(r));
        bool neg = prove_pos(negr, assumptions);
        expr_free(negr);
        if (!neg) { expr_free(Cc); expr_free(r); if (conv) expr_free(conv); return NULL; }
        if ((k + m - 1) % 2 != 0) freq_sign = -1;
    }
    expr_free(r);

    Expr* sExpr = mk_int(1 - m);                       /* s = 1 - m */
    /* G = Expand[TrigReduce[Sin[r x]^k]] -- TrigReduce returns a *factored*
     * form like (1/2)(1 - Cos[2x]); Expand distributes it into a sum of
     * coefficient*harmonic terms the loop below can split. */
    Expr* sink = Pw(mk_fn1("Sin", cp(rarg)), mk_int(k));
    Expr* G = ev1("Expand", mk_fn1("TrigReduce", sink));
    if (!G) { expr_free(Cc); expr_free(sExpr); if (conv) expr_free(conv); return NULL; }

    size_t nt; Expr** terms; Expr* single[1];
    if (head_name_is(G, "Plus")) { nt = G->data.function.arg_count; terms = G->data.function.args; }
    else { nt = 1; single[0] = G; terms = single; }

    Expr* total = mk_int(0);
    bool good = true;
    for (size_t t = 0; t < nt && good; t++) {
        Expr* v = sinpow_term(terms[t], x, sExpr);
        if (!v) { good = false; break; }
        total = Pls(total, v);
    }
    expr_free(G); expr_free(sExpr);
    if (!good) { expr_free(total); expr_free(Cc); if (conv) expr_free(conv); return NULL; }

    Expr* value = fullsimp2(Tms(mk_int(freq_sign), Tms(Cc, total)), assumptions);
    if (!value || !is_finite_value(value) || contains_symbol(value, x)) {
        if (value) expr_free(value);
        if (conv) expr_free(conv);
        return NULL;
    }
    return integrate_conv_wrap(value, conv);
}

/* -------------------------------------------------------------------------
 * R(x) Log[x]^n on [0, Inf) with R a proper rational whose poles are all on the
 * negative real axis (real linear factors) -- the log*rat / logquad0 family for
 * multi-pole R that the single-generator (a + x^m)^(-p) Mellin path does not
 * cover.  Uses the Mellin transform of a shifted pole,
 *   Int_0^Inf x^(s-1)/(x+a)^p dx = a^(s-p) B(s, p-s)   (a > 0, 0 < Re s < p),
 * summed over the partial fractions of R to give M(s); then
 *   Int_0^Inf R(x) Log[x]^n dx = d^n/ds^n M(s) |_{s=1}.
 * Each per-term Mellin converges on 0 < Re s < p even where the log-weighted
 * integral's partial fractions individually diverge, so M(s) is analytic and
 * the derivative-at-1 is the finite answer.
 * ---------------------------------------------------------------------- */

/* Parse one Apart term `c * (x + a)^(-p)` (a > 0 real, p >= 1 int, c free of x).
 * On success returns the Mellin contribution c * a^(s-p) * Beta[s, p-s] (with
 * the caller's symbolic `s`), else NULL. */
static Expr* ratlog_term(Expr* term, const Expr* x, const Expr* s, Expr* as) {
    size_t nf; Expr** fs; Expr* one[1];
    if (head_name_is(term, "Times")) { nf = term->data.function.arg_count; fs = term->data.function.args; }
    else { nf = 1; one[0] = term; fs = one; }

    Expr* c = mk_int(1);
    Expr* a = NULL; long p = 0;
    for (size_t i = 0; i < nf; i++) {
        Expr* g = fs[i];
        if (!contains_symbol(g, x)) { c = Tms(c, cp(g)); continue; }
        if (head_name_is(g, "Power") && g->data.function.arg_count == 2 &&
            g->data.function.args[1]->type == EXPR_INTEGER &&
            g->data.function.args[1]->data.integer < 0 && !a) {
            Expr* base = g->data.function.args[0];
            /* base must be linear, alpha x + beta (alpha != 0 free of x):
             * (alpha x + beta)^(-p) = alpha^(-p) (x + a)^(-p),  a = beta/alpha. */
            Expr* slope = simp(mk_fn2("D", cp(base), cp((Expr*)x)));
            bool lin = slope && !contains_symbol(slope, x) && !is_zero_now(slope);
            if (!lin) { if (slope) expr_free(slope); expr_free(c); return NULL; }
            Expr* aval = simp(Tms(mk_fn2("Subtract", cp(base), Tms(cp(slope), cp((Expr*)x))),
                                  Pw(cp(slope), mk_int(-1))));          /* a = beta/alpha */
            if (!aval || contains_symbol(aval, x)) {
                if (aval) { expr_free(aval); }
                expr_free(slope); expr_free(c); return NULL;
            }
            p = -g->data.function.args[1]->data.integer;
            c = Tms(c, Pw(slope, mk_int(-p)));                         /* alpha^(-p) */
            a = aval;
            continue;
        }
        expr_free(c); return NULL;                 /* polynomial part or unexpected factor */
    }
    if (!a) { expr_free(c); return NULL; }          /* pole-free term -> divergent */
    if (!prove_pos(a, as)) { expr_free(c); expr_free(a); return NULL; }

    /* c * a^(s-p) * Beta[s, p-s].  For a simple pole (p = 1) Beta[s, 1-s] is
     * singular at s = 1 and the Limit engine cannot resolve the derivative
     * there, so use the reflection form Beta[s, 1-s] = Pi/Sin[Pi s], which it
     * handles; for p >= 2 the Beta is finite at s = 1 and needs no rewrite. */
    Expr* sp = mk_int(p);
    Expr* kernel = (p == 1)
        ? mk_fn2("Divide", mk_sym("Pi"), mk_fn1("Sin", Tms(mk_sym("Pi"), cp(s))))
        : Beta_(cp(s), mk_fn2("Subtract", cp(sp), cp(s)));
    Expr* contrib = Tms3(c, Pw(a, mk_fn2("Subtract", cp(s), cp(sp))), kernel);
    expr_free(sp);
    return contrib;
}

/* a == -Infinity (Times[-1, Infinity] or DirectedInfinity[-1]). */
static bool is_neg_inf_r(const Expr* a) {
    if (!a) return false;
    if (head_name_is(a, "Times") && a->data.function.arg_count == 2 &&
        a->data.function.args[0]->type == EXPR_INTEGER &&
        a->data.function.args[0]->data.integer == -1 &&
        is_pos_inf(a->data.function.args[1])) return true;
    if (head_name_is(a, "DirectedInfinity") && a->data.function.arg_count == 1) {
        Expr* d = a->data.function.args[0];
        return d->type == EXPR_INTEGER && d->data.integer == -1;
    }
    return false;
}

/* Whole-line Log[Abs[affine]] over a quadratic denominator:
 *   Integrate[C Log[Abs[al x + be]]/(E x^2 + D), {x,-Inf,Inf}]
 *     = (C/E) (Pi/p) (Log[Abs[al]] + (1/2) Log[r^2 + p^2]),
 *   p = Sqrt[D/E] > 0, r = -be/al real  (Log|x-r| = Re Log(x-r); closing in the
 * upper half-plane, the pole at i p contributes Re Log(i p - r) =
 * (1/2) Log(r^2 + p^2)).  Must run BEFORE the piecewise splitter, which would
 * otherwise cut at x = r into two half-infinite pieces that grind in the
 * parametric (DiffUnderInt) cascade.  Tightly gated (Log[Abs[affine]] numerator,
 * pure-quadratic denominator with no real root), so every other integrand
 * declines cheaply and reaches piecewise unchanged. */
Expr* integrate_logabs_quad_try(Expr* f, Expr* x, Expr* a, Expr* b, Expr* assumptions) {
    if (!f || !x || x->type != EXPR_SYMBOL) return NULL;
    if (!(is_neg_inf_r(a) && is_pos_inf(b))) return NULL;

    Expr* facs[32]; size_t nf = collect_factors(f, facs, 32, 0);
    Expr* C = mk_int(1); Expr* g = NULL;
    Expr* rest[32]; size_t nrest = 0;
    for (size_t i = 0; i < nf; i++) {
        Expr* fe = facs[i];
        if (free_of_x_now(fe, x)) { C = Tms(C, cp(fe)); continue; }
        if (!g && head_name_is(fe, "Log") && fe->data.function.arg_count == 1 &&
            head_name_is(fe->data.function.args[0], "Abs") &&
            fe->data.function.args[0]->data.function.arg_count == 1) {
            g = fe->data.function.args[0]->data.function.args[0]; continue;
        }
        if (nrest < 32) rest[nrest++] = fe;
    }
    if (!g || !contains_symbol(g, x)) { expr_free(C); return NULL; }

    /* g = al x + be (affine). */
    Expr* al = eval_take(mk_fn3("Coefficient", cp(g), cp(x), mk_int(1)));
    Expr* be = eval_take(mk_fn3("Coefficient", cp(g), cp(x), mk_int(0)));
    Expr* affchk = simp(Pls(cp(g), Neg(Pls(Tms(cp(al), cp(x)), cp(be)))));
    bool aff = al && !contains_symbol(al, x) && be && !contains_symbol(be, x) && is_zero_now(affchk);
    expr_free(affchk);
    if (!aff) { expr_free(C); if (al) expr_free(al); if (be) expr_free(be); return NULL; }

    /* rest = C2 / (E x^2 + D). */
    Expr* Rrest;
    if (nrest == 0) {
        Rrest = mk_int(1);
    } else if (nrest == 1) {
        Rrest = cp(rest[0]);
    } else {
        Rrest = cp(rest[0]);
        for (size_t i = 1; i < nrest; i++) Rrest = Tms(Rrest, cp(rest[i]));
    }
    Expr* tog = ev1("Together", Rrest);
    Expr* num = ev1("Numerator", cp(tog));
    Expr* den = ev1("Denominator", tog);
    Expr* qc2 = eval_take(mk_fn3("Coefficient", cp(den), cp(x), mk_int(2)));
    Expr* qc1 = eval_take(mk_fn3("Coefficient", cp(den), cp(x), mk_int(1)));
    Expr* qc0 = eval_take(mk_fn3("Coefficient", cp(den), cp(x), mk_int(0)));
    Expr* denchk = simp(Pls(cp(den), Neg(Pls(Tms(cp(qc2), Pw(cp(x), mk_int(2))), cp(qc0)))));
    bool qok = !contains_symbol(num, x) && qc1 && is_zero_now(qc1) &&
               qc2 && !contains_symbol(qc2, x) && qc0 && !contains_symbol(qc0, x) &&
               is_zero_now(denchk);
    expr_free(denchk);
    if (qc1) expr_free(qc1);
    if (!qok) {
        expr_free(C); expr_free(al); expr_free(be); expr_free(num); expr_free(den);
        if (qc2) expr_free(qc2);
        if (qc0) expr_free(qc0);
        return NULL;
    }
    expr_free(den);

    Expr* DoverE = simp(Tms(cp(qc0), Pw(cp(qc2), mk_int(-1))));         /* p^2 */
    Expr* r      = simp(Tms(Neg(cp(be)), Pw(cp(al), mk_int(-1))));      /* -be/al */
    /* Gates: D/E > 0 (no real denom root) and r real.  Refine discharges the
     * nonlinear D/E > 0 (e.g. b^2 > 0 from b > 0) that Simplify leaves bare. */
    bool ok = prove_ref(Gt(cp(DoverE), mk_int(0)), assumptions) &&
              prove_ref(mk_fn2("Element", cp(r), mk_sym("Reals")), assumptions);
    Expr* val = NULL;
    if (ok) {
        Expr* p = mk_fn1("Sqrt", cp(DoverE));
        Expr* Cprime = Tms(cp(C), Tms(cp(num), Pw(cp(qc2), mk_int(-1))));   /* C num / E */
        Expr* bracket = Pls(mk_fn1("Log", mk_fn1("Abs", cp(al))),
                            Tms(mk_fn2("Rational", mk_int(1), mk_int(2)),
                                mk_fn1("Log", Pls(Pw(cp(r), mk_int(2)), cp(DoverE)))));
        val = Tms(Cprime, Tms(Tms(mk_sym("Pi"), Pw(p, mk_int(-1))), bracket));
        val = assumptions ? simp2(val, assumptions) : simp(val);
    }
    expr_free(C); expr_free(al); expr_free(be); expr_free(num); expr_free(qc2); expr_free(qc0);
    expr_free(DoverE); expr_free(r);
    if (val && (contains_symbol(val, x) || !is_finite_value(val))) { expr_free(val); val = NULL; }
    return val;
}

/* Match G = 1 - x^d (returns +1) or x^d - 1 (returns -1); sets *dexp = d (owned,
 * free of x).  Returns 0 for 1 + x^d or any other shape. */
static int match_one_minus_xpow(Expr* G, const Expr* x, Expr** dexp) {
    if (!head_name_is(G, "Plus") || G->data.function.arg_count != 2) return 0;
    Expr* t0 = G->data.function.args[0];
    Expr* t1 = G->data.function.args[1];
    Expr* cst = NULL; Expr* xterm = NULL;
    if (t0->type == EXPR_INTEGER && (t0->data.integer == 1 || t0->data.integer == -1)) { cst = t0; xterm = t1; }
    else if (t1->type == EXPR_INTEGER && (t1->data.integer == 1 || t1->data.integer == -1)) { cst = t1; xterm = t0; }
    if (!cst) return 0;
    long cval = (long) cst->data.integer;
    int sign_x = 1; Expr* pw = xterm;
    if (head_name_is(xterm, "Times") && xterm->data.function.arg_count == 2 &&
        xterm->data.function.args[0]->type == EXPR_INTEGER &&
        xterm->data.function.args[0]->data.integer == -1) {
        sign_x = -1; pw = xterm->data.function.args[1];
    }
    if (!(head_name_is(pw, "Power") && pw->data.function.arg_count == 2 &&
          expr_eq(pw->data.function.args[0], (Expr*)x))) return 0;
    Expr* d = pw->data.function.args[1];
    if (contains_symbol(d, x)) return 0;
    if (cval == 1 && sign_x == -1) { *dexp = cp(d); return +1; }   /* 1 - x^d */
    if (cval == -1 && sign_x == 1) { *dexp = cp(d); return -1; }   /* x^d - 1 */
    return 0;                                                       /* 1 + x^d, etc. */
}

/* Like match_one_minus_xpow but also matches 1 + x^d (returns +2) and a bare
 * denominator x (d = 1, written without an explicit Power).  Codes:
 *   +1  1 - x^d   (on-axis pole, PV)
 *   -1  x^d - 1   (on-axis pole, PV)
 *   +2  1 + x^d   (poles off the positive axis, convergent -- no PV) */
static int match_pm1_xpow(Expr* G, const Expr* x, Expr** dexp) {
    if (!head_name_is(G, "Plus") || G->data.function.arg_count != 2) return 0;
    Expr* t0 = G->data.function.args[0];
    Expr* t1 = G->data.function.args[1];
    Expr* cst = NULL; Expr* xterm = NULL;
    if (t0->type == EXPR_INTEGER && (t0->data.integer == 1 || t0->data.integer == -1)) { cst = t0; xterm = t1; }
    else if (t1->type == EXPR_INTEGER && (t1->data.integer == 1 || t1->data.integer == -1)) { cst = t1; xterm = t0; }
    if (!cst) return 0;
    long cval = (long) cst->data.integer;
    int sign_x = 1; Expr* pw = xterm;
    if (head_name_is(xterm, "Times") && xterm->data.function.arg_count == 2 &&
        xterm->data.function.args[0]->type == EXPR_INTEGER &&
        xterm->data.function.args[0]->data.integer == -1) {
        sign_x = -1; pw = xterm->data.function.args[1];
    }
    Expr* d = NULL;
    if (expr_eq(pw, (Expr*)x)) d = mk_int(1);                        /* bare x -> d = 1 */
    else if (head_name_is(pw, "Power") && pw->data.function.arg_count == 2 &&
             expr_eq(pw->data.function.args[0], (Expr*)x) &&
             !contains_symbol(pw->data.function.args[1], x)) d = cp(pw->data.function.args[1]);
    if (!d) return 0;
    if (cval == 1 && sign_x == -1) { *dexp = d; return +1; }         /* 1 - x^d */
    if (cval == -1 && sign_x == 1) { *dexp = d; return -1; }         /* x^d - 1 */
    if (cval == 1 && sign_x == 1)  { *dexp = d; return +2; }         /* 1 + x^d */
    expr_free(d);
    return 0;
}

/* Log-weighted Mellin  Integrate[C x^(c-1) Log[x]^k / D, {x,0,Inf}], k >= 1,
 * D in {1 - x^d, x^d - 1, 1 + x^d}.  The base Mellin M(s) = Integrate[C x^(s-1)/D]:
 *   1 - x^d :  C (Pi/d) Cot[s Pi/d]   (PV; on-axis pole at x = 1)
 *   x^d - 1 : -C (Pi/d) Cot[s Pi/d]   (PV)
 *   1 + x^d :  C (Pi/d) Csc[s Pi/d]   (convergent; poles off the positive axis)
 * and  Integrate[... Log[x]^k ...] = d^k/ds^k M(s) |_{s=c}  (differentiating the
 * Mellin weight x^(s-1) under the integral).  The on-axis (Cot) forms require
 * PrincipalValue; the 1 + x^d (Csc) form does not.  Strip 0 < c < d.  k >= 1 keeps
 * this disjoint from the k = 0 Mellin handlers (mellinpv_oneminus, Ramanujan). */
Expr* integrate_mellin_logpow_try(Expr* f, Expr* x, Expr* a, Expr* b,
                                  bool principal_value, Expr* assumptions) {
    if (!f || !x || x->type != EXPR_SYMBOL) return NULL;
    if (!is_zero_expr(a) || !is_pos_inf(b)) return NULL;

    Expr* facs[32]; size_t nf = collect_factors(f, facs, 32, 0);
    Expr* C = mk_int(1); Expr* xexp = mk_int(0); Expr* dexp = NULL;
    int form = 0; long k = 0; bool bad = false;
    for (size_t i = 0; i < nf && !bad; i++) {
        Expr* fe = facs[i];
        if (free_of_x_now(fe, x)) { C = Tms(C, cp(fe)); continue; }
        if (expr_eq(fe, (Expr*)x)) { xexp = Pls(xexp, mk_int(1)); continue; }
        if (head_name_is(fe, "Log") && fe->data.function.arg_count == 1 &&
            expr_eq(fe->data.function.args[0], (Expr*)x)) { k += 1; continue; }
        if (head_name_is(fe, "Power") && fe->data.function.arg_count == 2) {
            Expr* base = fe->data.function.args[0];
            Expr* ex   = fe->data.function.args[1];
            if (expr_eq(base, (Expr*)x) && free_of_x_now(ex, x)) { xexp = Pls(xexp, cp(ex)); continue; }
            if (head_name_is(base, "Log") && base->data.function.arg_count == 1 &&
                expr_eq(base->data.function.args[0], (Expr*)x) &&
                ex->type == EXPR_INTEGER && ex->data.integer >= 1) { k += ex->data.integer; continue; }
            if (!dexp && ex->type == EXPR_INTEGER && ex->data.integer == -1) {
                int fm = match_pm1_xpow(base, x, &dexp);
                if (fm) { form = fm; continue; }
            }
        }
        bad = true;
    }
    if (bad || !dexp || form == 0 || k < 1) {
        expr_free(C); expr_free(xexp); if (dexp) expr_free(dexp); return NULL;
    }
    bool needs_pv = (form == 1 || form == -1);          /* on-axis pole -> PV only */
    if (needs_pv && !principal_value) { expr_free(C); expr_free(xexp); expr_free(dexp); return NULL; }

    Expr* c = simp(Pls(xexp, mk_int(1)));               /* c = (x-exponent) + 1 */
    bool conv = prove_true(Gt(cp(c), mk_int(0)), assumptions) &&
                prove_true(Gt(cp(dexp), cp(c)), assumptions);   /* 0 < c < d */
    if (!conv) { expr_free(C); expr_free(c); expr_free(dexp); return NULL; }

    /* base M(s) = C sgn (Pi/d) {Cot|Csc}[s Pi/d] */
    Expr* s = mk_sym("Integrate`ML`s");
    Expr* arg = Tms(cp(s), Tms(mk_sym("Pi"), Pw(cp(dexp), mk_int(-1))));
    Expr* basefn = (form == 2) ? mk_fn1("Csc", arg) : mk_fn1("Cot", arg);
    int sgn = (form == -1) ? -1 : 1;
    Expr* piOverD = Tms(mk_sym("Pi"), Pw(cp(dexp), mk_int(-1)));
    Expr* M = Tms(cp(C), Tms(mk_int(sgn), Tms(piOverD, basefn)));
    expr_free(C); expr_free(dexp);

    /* d^k/ds^k M(s), then s -> c. */
    Expr* Mk = eval_take(mk_fn2("D", M, mk_fn2("List", cp(s), mk_int(k))));  /* consumes M */
    Expr* at = Mk ? eval_take(mk_fn2("ReplaceAll", Mk,
                        mk_fn2("Rule", cp(s), cp(c)))) : NULL;
    expr_free(s); expr_free(c);
    if (!at) return NULL;
    Expr* val = assumptions ? simp2(at, assumptions) : simp(at);
    if (val && (contains_symbol(val, x) || contains_symbol_name(val, "Integrate`ML`s") ||
                !is_finite_value(val))) { expr_free(val); val = NULL; }
    return val;
}

/* Cauchy principal value  Integrate[C x^(c-1)/(1 - x^d), {x,0,Inf}, PV]
 *   = C (Pi/d) Cot[c Pi/d],   0 < Re c < d   (the on-axis pole at x=1 taken as a
 * principal value).  The d-th-root-of-unity poles make the residue root-finder
 * decline on a symbolic d, so this closed form (the reflection of the 1+x^d
 * binomial Beta value) is matched directly.  A 1/(x^d - 1) denominator flips the
 * sign.  Gated on PrincipalValue and the proved convergence strip 0 < c < d. */
Expr* integrate_mellinpv_oneminus_try(Expr* f, Expr* x, Expr* a, Expr* b,
                                      bool principal_value, Expr* assumptions) {
    if (!principal_value || !f || !x || x->type != EXPR_SYMBOL) return NULL;
    if (!is_zero_expr(a) || !is_pos_inf(b)) return NULL;

    Expr* facs[32]; size_t nf = collect_factors(f, facs, 32, 0);
    Expr* C = mk_int(1); Expr* xexp = mk_int(0); Expr* dexp = NULL; int form = 0; bool bad = false;
    for (size_t i = 0; i < nf && !bad; i++) {
        Expr* fe = facs[i];
        if (free_of_x_now(fe, x)) { C = Tms(C, cp(fe)); continue; }
        if (expr_eq(fe, (Expr*)x)) { xexp = Pls(xexp, mk_int(1)); continue; }
        if (head_name_is(fe, "Power") && fe->data.function.arg_count == 2) {
            Expr* base = fe->data.function.args[0];
            Expr* ex   = fe->data.function.args[1];
            if (expr_eq(base, (Expr*)x) && free_of_x_now(ex, x)) { xexp = Pls(xexp, cp(ex)); continue; }
            if (!dexp && ex->type == EXPR_INTEGER && ex->data.integer == -1) {
                int fm = match_one_minus_xpow(base, x, &dexp);
                if (fm) { form = fm; continue; }
            }
        }
        bad = true;
    }
    if (bad || !dexp || form == 0) { expr_free(C); expr_free(xexp); if (dexp) expr_free(dexp); return NULL; }

    Expr* c = simp(Pls(xexp, mk_int(1)));                       /* c = (x-exponent) + 1 */
    /* Convergence strip 0 < c < d.  Prove the orderings in the direct relational
     * form (Simplify discharges `d > c` against `d > c > 0` but normalizes the
     * subtractive `d - c > 0` to the undischarged `c < d`). */
    bool conv = prove_true(Gt(cp(c), mk_int(0)), assumptions) &&
                prove_true(Gt(cp(dexp), cp(c)), assumptions);   /* d > c */
    if (!conv) { expr_free(C); expr_free(c); expr_free(dexp); return NULL; }

    Expr* piOverD = Tms(mk_sym("Pi"), Pw(cp(dexp), mk_int(-1)));
    Expr* cot = mk_fn1("Cot", Tms(cp(c), Tms(mk_sym("Pi"), Pw(cp(dexp), mk_int(-1)))));
    Expr* val = Tms(cp(C), Tms(mk_int(form), Tms(piOverD, cot)));
    expr_free(C); expr_free(c); expr_free(dexp);
    val = assumptions ? simp2(val, assumptions) : simp(val);
    if (val && (contains_symbol(val, x) || !is_finite_value(val))) { expr_free(val); val = NULL; }
    return val;
}

Expr* integrate_ratlogpow_try(Expr* f, Expr* x, Expr* a, Expr* b, Expr* assumptions) {
    if (!f || !x || !a || !b || x->type != EXPR_SYMBOL) return NULL;
    if (!is_zero_expr(a) || !is_pos_inf(b)) return NULL;
    if (!contains_symbol(f, x)) return NULL;

    /* Separate the Log[x]^n weight from the rational part R. */
    size_t nf; Expr** fs; Expr* one[1];
    if (head_name_is(f, "Times")) { nf = f->data.function.arg_count; fs = f->data.function.args; }
    else { nf = 1; one[0] = f; fs = one; }

    long n = 0;
    Expr* R = mk_int(1);
    bool ok = true;
    for (size_t i = 0; i < nf && ok; i++) {
        Expr* g = fs[i];
        if (head_name_is(g, "Log") && g->data.function.arg_count == 1 &&
            g->data.function.args[0]->type == EXPR_SYMBOL &&
            g->data.function.args[0]->data.symbol.name == x->data.symbol.name && n == 0) {
            n = 1; continue;
        }
        if (head_name_is(g, "Power") && g->data.function.arg_count == 2) {
            Expr* base = g->data.function.args[0];
            Expr* e    = g->data.function.args[1];
            if (head_name_is(base, "Log") && base->data.function.arg_count == 1 &&
                base->data.function.args[0]->type == EXPR_SYMBOL &&
                base->data.function.args[0]->data.symbol.name == x->data.symbol.name &&
                e->type == EXPR_INTEGER && e->data.integer >= 1 && n == 0) {
                n = e->data.integer; continue;
            }
        }
        if (contains_symbol_name(g, "Log")) { ok = false; break; }   /* other Log -> out of scope */
        R = Tms(R, cp(g));
    }
    if (!ok || n < 1) { expr_free(R); return NULL; }

    /* The Mellin derivative M^(n)(1) below is the analytic continuation of the
     * transform: it is finite also where the integral diverges (Log[x]/(x+1):
     * R decays only like 1/x, and no Log weight rescues that).  Prove
     * convergence first, with the shared certificate. */
    Expr* conv = NULL;
    IConvVerdict cv = integrate_conv_require(f, x, a, b, assumptions, &conv);
    if (cv != ICONV_PROVED && cv != ICONV_CONDITIONAL) { expr_free(R); return NULL; }

    /* Partial-fraction R over x (Together first so a product of factors becomes
     * a single fraction Apart can decompose). */
    Expr* Rtog = ev1("Together", R);          /* consumes R */
    Expr* Ap = Rtog ? ev2("Apart", Rtog, cp((Expr*)x)) : NULL;
    if (!Ap) { if (conv) expr_free(conv); return NULL; }

    Expr* s = mk_sym("Integrate`RL`s");
    size_t nt; Expr** terms; Expr* single[1];
    if (head_name_is(Ap, "Plus")) { nt = Ap->data.function.arg_count; terms = Ap->data.function.args; }
    else { nt = 1; single[0] = Ap; terms = single; }

    Expr* M = mk_int(0);
    bool good = true;
    for (size_t t = 0; t < nt && good; t++) {
        Expr* v = ratlog_term(terms[t], x, s, assumptions);
        if (!v) { good = false; break; }
        M = Pls(M, v);
    }
    expr_free(Ap);
    if (!good) { expr_free(M); expr_free(s); if (conv) expr_free(conv); return NULL; }

    /* Int R Log^n = M^(n)(1) = n! * [coefficient of (s-1)^n in M(s)].  The
     * SeriesCoefficient handles the removable singularity of M at s = 1 (where
     * the individual reflection factors Pi/Sin[Pi s] blow up but the residue sum
     * stays analytic) more robustly than a repeated-derivative Limit. */
    Expr* spec = expr_new_function(expr_new_symbol(SYM_List),
        (Expr*[]){ cp(s), mk_int(1), mk_int(n) }, 3);
    Expr* coef = eval_take(mk_fn2("SeriesCoefficient", M, spec));   /* consumes M */
    Expr* ats1 = Tms(mk_fn1("Factorial", mk_int(n)), coef);
    expr_free(s);

    Expr* value = fullsimp2(ats1, assumptions);
    if (!value || !is_finite_value(value) || contains_symbol_name(value, "Integrate`RL`s")) {
        if (value) expr_free(value);
        if (conv) expr_free(conv);
        return NULL;
    }
    return integrate_conv_wrap(value, conv);
}

/* -------------------------------------------------------------------------
 * Public entry point.
 * ---------------------------------------------------------------------- */
/* Gaussian-moment combination on [0, Inf):
 *   Integrate[x^k Sum_i C_i Exp[-p_i x^2], {x,0,Inf}]
 *     = (1/2) Gamma[s/2] Sum_i C_i p_i^(-s/2),   s = k+1,  p_i > 0,
 * the Mellin transform of a Gaussian (M[Exp[-p x^2]](s) = (1/2) p^(-s/2)
 * Gamma[s/2]) summed over the terms, analytically continued.  A single term with
 * s <= 0 diverges at 0; a difference such as (Exp[-a x^2]-Exp[-b x^2])/x^2
 * converges because the lower-power coefficients cancel.  Gated: every
 * divergent-at-0 power coefficient Sum_i C_i p_i^m  (m = 0 .. floor((-1-k)/2))
 * must vanish, Gamma[s/2] must be finite (s not a non-positive even integer),
 * and each p_i proved > 0.  Must be summed as a whole (the term-by-term Mellin
 * path cannot see the cancellation). */
static Expr* gaussdiff_try(Expr* f, const Expr* x, Expr* assumptions) {
    Expr* g = ev1("Expand", cp((Expr*)f));
    Expr** terms; size_t nt; Expr* tone[1];
    if (head_name_is(g, "Plus")) { terms = g->data.function.args; nt = g->data.function.arg_count; }
    else { tone[0] = g; terms = tone; nt = 1; }
    if (nt < 1 || nt > 64) { expr_free(g); return NULL; }

    Expr* Cs[64]; Expr* Ps[64]; size_t ns = 0;
    long kcommon = 0; bool have_k = false, bad = false;
    for (size_t ti = 0; ti < nt && !bad; ti++) {
        Expr* facs[32];
        size_t nf = collect_factors((Expr*)terms[ti], facs, 32, 0);
        Expr* C = mk_int(1); Expr* expo = NULL; long k = 0; bool kbad = false;
        for (size_t i = 0; i < nf; i++) {
            Expr* fe = facs[i];
            if (free_of_x_now(fe, x)) { C = Tms(C, cp(fe)); continue; }
            Expr* ea = exp_exponent(fe);
            if (ea && !expo) { expo = ea; continue; }
            if (expr_eq(fe, (Expr*)x)) { k += 1; continue; }
            if (head_name_is(fe, "Power") && fe->data.function.arg_count == 2 &&
                expr_eq(fe->data.function.args[0], (Expr*)x) &&
                fe->data.function.args[1]->type == EXPR_INTEGER) {
                k += (long) fe->data.function.args[1]->data.integer; continue;
            }
            kbad = true; break;
        }
        if (kbad || !expo) { expr_free(C); bad = true; break; }
        /* expo must be -p x^2 (x^2 coeff = -p, x^1 and x^0 coeffs 0). */
        Expr* c2 = eval_take(mk_fn3("Coefficient", cp(expo), cp((Expr*)x), mk_int(2)));
        Expr* c1 = eval_take(mk_fn3("Coefficient", cp(expo), cp((Expr*)x), mk_int(1)));
        Expr* c0 = eval_take(mk_fn3("Coefficient", cp(expo), cp((Expr*)x), mk_int(0)));
        bool shape = c1 && is_zero_now(c1) && c0 && is_zero_now(c0) &&
                     c2 && !contains_symbol(c2, (Expr*)x);
        /* ...and nothing else: Coefficient cannot see an x^-2 term, so without
         * this reconstruction E^(-x^2 - x^-2) passed as the Gaussian E^(-x^2)
         * and the Cauchy-Schlomilch integral lost its E^-2. */
        if (shape) {
            Expr* rest = simp(Pls(cp(expo), Neg(Tms(cp(c2), Pw(cp((Expr*)x), mk_int(2))))));
            shape = rest && is_zero_now(rest);
            if (rest) expr_free(rest);
        }
        if (c1) expr_free(c1);
        if (c0) expr_free(c0);
        if (!shape) { if (c2) expr_free(c2); expr_free(C); bad = true; break; }
        Expr* p = simp(Neg(c2));                       /* p = -c2 */
        /* Decay needs Re p > 0; a comparison p > 0 is meaningless for a complex
         * p (E^(I x^2): Greater::nord), so the real part is tested there. */
        Expr* pre = ev1("NumericQ", cp(p));
        bool pnum = sym_is_true(pre);
        expr_free(pre);
        bool decays = pnum ? prove_true(Gt(mk_fn1("Re", cp(p)), mk_int(0)), assumptions)
                           : prove_true(Gt(cp(p), mk_int(0)), assumptions);
        if (!decays) { expr_free(p); expr_free(C); bad = true; break; }
        if (!have_k) { kcommon = k; have_k = true; }
        else if (k != kcommon) { expr_free(p); expr_free(C); bad = true; break; }
        Cs[ns] = C; Ps[ns] = p; ns++;
    }
    expr_free(g);
    if (bad || ns < 1) { for (size_t i = 0; i < ns; i++) { expr_free(Cs[i]); expr_free(Ps[i]); } return NULL; }

    long k = kcommon, s = k + 1;
    bool ok = !(s <= 0 && (s % 2 == 0));               /* Gamma[s/2] finite */
    long mmax = (k >= 0) ? -1 : (-1 - k) / 2;
    for (long m = 0; m <= mmax && ok; m++) {
        Expr* sum = mk_int(0);
        for (size_t i = 0; i < ns; i++)
            sum = Pls(sum, Tms(cp(Cs[i]), Pw(cp(Ps[i]), mk_int(m))));
        Expr* sm = simp(sum);
        if (!is_zero_now(sm)) ok = false;              /* divergent power survives */
        expr_free(sm);
    }
    Expr* val = NULL;
    if (ok) {
        Expr* sum = mk_int(0);
        for (size_t i = 0; i < ns; i++)
            sum = Pls(sum, Tms(cp(Cs[i]), Pw(cp(Ps[i]), mk_fn2("Rational", mk_int(-s), mk_int(2)))));
        val = Tms(mk_fn2("Rational", mk_int(1), mk_int(2)),
                  Tms(mk_fn1("Gamma", mk_fn2("Rational", mk_int(s), mk_int(2))), sum));
        val = assumptions ? eval_take(mk_fn2("Refine", simp(val), cp(assumptions))) : simp(val);
    }
    for (size_t i = 0; i < ns; i++) { expr_free(Cs[i]); expr_free(Ps[i]); }
    if (val && (contains_symbol(val, x) || !is_finite_value(val))) { expr_free(val); val = NULL; }
    return val;
}

Expr* integrate_ramanujan_try(Expr* f, Expr* x, Expr* a, Expr* b,
                              Expr* assumptions) {
    if (!f || !x || !a || !b || x->type != EXPR_SYMBOL) return NULL;
    if (!is_zero_expr(a) || !is_pos_inf(b)) return NULL;   /* half-line only */
    if (!contains_symbol(f, x)) return NULL;

    /* Frullani pre-pass: (f(a x) - f(b x))/x must match as a whole (each half is
     * individually divergent, so the term-by-term Mellin path below cannot). */
    Expr* fru = frullani_try(f, x, assumptions);
    if (fru) return fru;

    /* Gaussian-moment combination pre-pass: x^k Sum C_i Exp[-p_i x^2] (the
     * difference converges where each Gaussian moment individually diverges). */
    Expr* gd = gaussdiff_try(f, x, assumptions);
    if (gd) return gd;

    /* Sin[r x]^k / x^m pre-pass (the ssp family): the constant TrigReduce term is
     * scaleless and the individual cos/sin terms straddle a Gamma pole, so this
     * too must be summed as a whole rather than through the term loop below. */
    Expr* ssp = integrate_sinpowmono_try(f, x, a, b, assumptions);
    if (ssp) return ssp;

    /* R(x) Log[x]^n pre-pass (log*rat): the partial fractions of R Log^n are
     * individually divergent, so the Mellin-derivative M^(n)(1) is summed as a
     * whole rather than through the term loop. */
    Expr* rlp = integrate_ratlogpow_try(f, x, a, b, assumptions);
    if (rlp) return rlp;

    /* A pre-pass that PROVED the integral divergent ends the method: the
     * term-by-term Mellin loop below would only look for a continuation. */
    if (integrate_conv_divergence_recorded(f, x, a, b, assumptions)) return NULL;

    Expr* fr = reduce_to_hypergeometric(f);
    if (!fr) return NULL;
    Expr* g = ev1("Expand", fr);
    if (!g) return NULL;

    size_t nt; Expr** terms; Expr* single[1];
    if (head_name_is(g, "Plus")) {
        nt = g->data.function.arg_count;
        terms = g->data.function.args;
    } else { nt = 1; single[0] = g; terms = single; }

    Expr* total = mk_int(0);
    Expr* cond  = NULL;                                     /* And of residual strips */
    bool ok = true;
    for (size_t t = 0; t < nt && ok; t++) {
        Expr* c = NULL;
        Expr* v = mellin_term(terms[t], x, assumptions, &c);
        if (!v) { ok = false; if (c) expr_free(c); break; }
        total = Pls(total, v);
        if (c) cond = cond ? And2(cond, c) : c;
    }
    expr_free(g);
    if (!ok) { expr_free(total); if (cond) expr_free(cond); return NULL; }

    Expr* res = fullsimp2(total, assumptions);
    if (!res || !is_finite_value(res) || contains_symbol(res, x)) {
        if (res) expr_free(res);
        if (cond) expr_free(cond);
        return NULL;
    }
    if (!cond) return res;                                  /* strip fully discharged */

    /* Carry the residual strip as a ConditionalExpression (it collapses to the
     * bare value when the assumptions later prove it, to Undefined if refuted). */
    Expr* cs = discharge_strip(cond, assumptions);
    if (sym_is(cs, "False")) { expr_free(cs); expr_free(res); return NULL; }
    if (sym_is(cs, "True"))  { expr_free(cs); return res; }
    return eval_take(mk_fn2("ConditionalExpression", res, cs));
}

/* -------------------------------------------------------------------------
 * `Integrate`RamanujanMasterTheorem[f, {x,0,Infinity}]` (optionally
 * Assumptions -> ...) builtin.
 * ---------------------------------------------------------------------- */
Expr* builtin_integrate_ramanujan(Expr* res) {
    if (res->type != EXPR_FUNCTION) return NULL;
    size_t argc = res->data.function.arg_count;
    if (argc < 2) return NULL;

    Expr* f    = res->data.function.args[0];
    Expr* spec = res->data.function.args[1];
    if (!head_name_is(spec, "List") || spec->data.function.arg_count != 3)
        return NULL;
    Expr* x = spec->data.function.args[0];
    Expr* a = spec->data.function.args[1];
    Expr* b = spec->data.function.args[2];
    if (x->type != EXPR_SYMBOL) return NULL;

    Expr* assumptions = NULL;
    for (size_t t = 2; t < argc; t++) {
        Expr* opt = res->data.function.args[t];
        if (opt->type == EXPR_FUNCTION && opt->data.function.arg_count == 2 &&
            opt->data.function.head->type == EXPR_SYMBOL &&
            (opt->data.function.head->data.symbol.name == SYM_Rule ||
             opt->data.function.head->data.symbol.name == SYM_RuleDelayed)) {
            Expr* lhs = opt->data.function.args[0];
            if (lhs->type == EXPR_SYMBOL &&
                lhs->data.symbol.name == SYM_Assumptions) {
                assumptions = opt->data.function.args[1];
                continue;
            }
        }
        return NULL;                                       /* unknown trailing arg */
    }
    return integrate_ramanujan_try(f, x, a, b, assumptions);
}

/* Shared spec parse for the half-line builtins: head[f, {x,0,Inf}, Assumptions].
 * Returns false on malformed input; on success sets the borrowed pointers. */
static bool half_line_parse(Expr* res, Expr** f, Expr** x, Expr** a, Expr** b,
                            Expr** assumptions) {
    if (res->type != EXPR_FUNCTION) return false;
    size_t argc = res->data.function.arg_count;
    if (argc < 2) return false;
    *f = res->data.function.args[0];
    Expr* spec = res->data.function.args[1];
    if (!head_name_is(spec, "List") || spec->data.function.arg_count != 3) return false;
    *x = spec->data.function.args[0];
    *a = spec->data.function.args[1];
    *b = spec->data.function.args[2];
    if ((*x)->type != EXPR_SYMBOL) return false;
    *assumptions = NULL;
    for (size_t t = 2; t < argc; t++) {
        Expr* opt = res->data.function.args[t];
        if (opt->type == EXPR_FUNCTION && opt->data.function.arg_count == 2 &&
            opt->data.function.head->type == EXPR_SYMBOL &&
            (opt->data.function.head->data.symbol.name == SYM_Rule ||
             opt->data.function.head->data.symbol.name == SYM_RuleDelayed)) {
            Expr* lhs = opt->data.function.args[0];
            if (lhs->type == EXPR_SYMBOL && lhs->data.symbol.name == SYM_Assumptions) {
                *assumptions = opt->data.function.args[1];
                continue;
            }
        }
        return false;
    }
    return true;
}

Expr* builtin_integrate_sinpowmono(Expr* res) {
    Expr *f, *x, *a, *b, *as;
    if (!half_line_parse(res, &f, &x, &a, &b, &as)) return NULL;
    return integrate_sinpowmono_try(f, x, a, b, as);
}

Expr* builtin_integrate_oscpower(Expr* res) {
    Expr *f, *x, *a, *b, *as;
    if (!half_line_parse(res, &f, &x, &a, &b, &as)) return NULL;
    /* Cos/Sin[b x^n] is closed by the Mellin engine's monomial-substitution
     * path; this builtin is the named entry point / Method for that family. */
    return integrate_ramanujan_try(f, x, a, b, as);
}

Expr* builtin_integrate_ratlogpow(Expr* res) {
    Expr *f, *x, *a, *b, *as;
    if (!half_line_parse(res, &f, &x, &a, &b, &as)) return NULL;
    return integrate_ratlogpow_try(f, x, a, b, as);
}

void integrate_ramanujan_init(void) {
    /* nesting counters a TimeConstrained unwind must restore */
    tc_register_unwind_counter(&g_mellin_ibp_depth);
    symtab_add_builtin("Integrate`SinPowerMonomial", builtin_integrate_sinpowmono);
    symtab_get_def("Integrate`SinPowerMonomial")->attributes |=
        ATTR_PROTECTED;
    symtab_set_docstring("Integrate`SinPowerMonomial",
        "Integrate`SinPowerMonomial[f, {x, 0, Infinity}] evaluates Sin[r x]^k / "
        "x^m over the half line (the ssp family): TrigReduce lowers the power to "
        "a sum of cos/sin harmonics and the analytically-continued Mellin "
        "transforms of cos and sin (reflection form, so the Gamma pole cancels "
        "against the trig zero) are summed.  The sum is an analytic continuation, "
        "so convergence is proved first by Integrate`ConvergenceCertificate (at "
        "0 m < k + 1, at Infinity m > 1 or m = 1 with k odd).  Returns "
        "unevaluated when the integrand is not of this form or diverges.");

    symtab_add_builtin("Integrate`RationalLog", builtin_integrate_ratlogpow);
    symtab_get_def("Integrate`RationalLog")->attributes |=
        ATTR_PROTECTED;
    symtab_set_docstring("Integrate`RationalLog",
        "Integrate`RationalLog[f, {x, 0, Infinity}] evaluates R(x) Log[x]^n over "
        "the half line for a proper rational R whose poles all lie on the "
        "negative real axis (linear factors alpha x + beta of any slope): the "
        "Mellin transform M(s) = Integrate[x^(s-1) R(x)] "
        "is summed over the partial fractions of R (each pole x = -a contributing "
        "a^(s-p) Beta[s, p-s]) and the integral is the n-th s-derivative of M at "
        "s = 1.  Convergence is proved first by Integrate`ConvergenceCertificate "
        "(R must decay like x^-2).  Returns unevaluated when R has a "
        "positive-real / complex pole, is improper, or the integral diverges.");

    symtab_add_builtin("Integrate`OscillatoryPower", builtin_integrate_oscpower);
    symtab_get_def("Integrate`OscillatoryPower")->attributes |=
        ATTR_PROTECTED;
    symtab_set_docstring("Integrate`OscillatoryPower",
        "Integrate`OscillatoryPower[f, {x, 0, Infinity}] evaluates the Fresnel-"
        "type oscillatory integrals Cos[b x^n] and Sin[b x^n] over the half line "
        "to Gamma[1/n]/(n b^(1/n)) {Cos,Sin}[Pi/(2 n)] (b > 0, n > 1).  It is the "
        "named entry point for this family, which the Mellin / Ramanujan engine "
        "closes via its monomial-substitution path.  Returns unevaluated "
        "otherwise.");

    symtab_add_builtin("Integrate`RamanujanMasterTheorem",
                       builtin_integrate_ramanujan);
    symtab_get_def("Integrate`RamanujanMasterTheorem")->attributes |=
        ATTR_PROTECTED;
    symtab_set_docstring("Integrate`RamanujanMasterTheorem",
        "Integrate`RamanujanMasterTheorem[f, {x, 0, Infinity}] evaluates a "
        "half-line definite integral by the Mellin-transform / Ramanujan Master "
        "Theorem method: the integrand is split term-by-term into a power of x "
        "times a base kernel whose Mellin transform is known in closed form -- "
        "exponential, Gaussian, algebraic binomial, Cos, Sin, ArcTan, Log[1+x], "
        "BesselJ, HypergeometricPFQ, PolyLog, or the exponential-geometric kernel "
        "1/(e^(c x)+g) -> Gamma PolyLog (Bose-Einstein 1/(e^x-1) -> Gamma Zeta, "
        "Fermi-Dirac 1/(e^x+1) -> Gamma eta) -- with a monomial substitution for "
        "x^k arguments (e.g. Sin[Sqrt[x]]), a Log[x]^k weight handled as the k-th "
        "s-derivative of the base transform, and parametric differentiation for "
        "Log[1+x]-power kernels.  A whole-integrand Frullani pre-pass evaluates "
        "(f(a x)-f(b x))/x -> (f(0)-f(Infinity)) Log(b/a).  Erf, the lower "
        "incomplete gamma, and BesselJ^2 are reduced to pFq form first.  Each "
        "transform is gated on its convergence strip; when Assumptions do not "
        "prove the strip the result is a ConditionalExpression stating it.  "
        "A symbolic scale lam keeps its whole region: real-line kernels (Sin, "
        "Cos, BesselJ) reflect by parity to Sign[lam]^e Abs[lam]^-s for real "
        "lam, decaying kernels hold on Re[lam] > 0 (extended by parity), and "
        "every condition is Boolean at a complex parameter.  "
        "Returns unevaluated when the integrand is out of scope or provably "
        "divergent.");
}
