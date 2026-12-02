/*
 * solverad.c
 *
 * Radical-equation specialist.  Backs `Solve` for single-variable
 * equations containing fractional-power subterms (Sqrt, x^(p/q), nested
 * radicals).  Algorithm summary: solverad.h.  Memory contract: every
 * helper returns a freshly-owned Expr* (or Expr**); inputs are borrowed
 * and deep-copied wherever they appear in the output.  On NULL return
 * from the top-level dispatcher, the caller leaves its enclosing Solve
 * unevaluated.
 */

#include "solverad.h"
#include "core.h"           /* tc_register_unwind_counter */

#include <stdbool.h>
#include <stddef.h>
#include <stdint.h>
#include <stdlib.h>
#include <stdio.h>
#include <string.h>
#include <math.h>

#include "arithmetic.h"
#include "attr.h"
#include "eval.h"
#include "expr.h"
#include "internal.h"
#include "poly.h"
#include "solvepoly.h"
#include "sym_intern.h"
#include "sym_names.h"
#include "symtab.h"
#include "message.h"   /* mth_message: Quiet/Check funnel */

/* ------------------------------------------------------------------ *
 *  Expression-building shorthand.  The mk_* helpers take ownership of *
 *  their pointer arguments; they do not deep-copy.  Callers pass      *
 *  freshly built or expr_copy()'d Expr*'s.                            *
 * ------------------------------------------------------------------ */

static Expr* mk_int(int64_t v) { return expr_new_integer(v); }
static Expr* mk_sym(const char* name) { return expr_new_symbol(name); }

static Expr* mk_fn1(const char* head, Expr* a) {
    return expr_new_function(mk_sym(head), (Expr*[]){ a }, 1);
}
static Expr* mk_fn2(const char* head, Expr* a, Expr* b) {
    return expr_new_function(mk_sym(head), (Expr*[]){ a, b }, 2);
}

static Expr* mk_pow(Expr* base, Expr* exp) { return mk_fn2("Power", base, exp); }
static Expr* mk_neg(Expr* e) { return mk_fn2("Times", mk_int(-1), e); }
static Expr* mk_rule(Expr* lhs, Expr* rhs) { return mk_fn2("Rule", lhs, rhs); }

static Expr* mk_list(Expr** args, size_t n) {
    return expr_new_function(mk_sym("List"), args, n);
}

/* ------------------------------------------------------------------ *
 *  Numeric predicates.                                                *
 * ------------------------------------------------------------------ */

/* True iff `e` is structurally a *concrete* zero.  Mirrors the helper
 * in solvepoly.c.  Used by the verification pass to decide whether the
 * back-substitution of a candidate proves it spurious. */
static bool is_definite_zero(const Expr* e) {
    if (!e) return false;
    if (e->type == EXPR_INTEGER) return e->data.integer == 0;
    if (e->type == EXPR_BIGINT)  return mpz_sgn(e->data.bigint) == 0;
    if (e->type == EXPR_REAL)    return e->data.real == 0.0;
#ifdef USE_MPFR
    if (e->type == EXPR_MPFR)    return mpfr_zero_p(e->data.mpfr) != 0;
#endif
    if (e->type == EXPR_FUNCTION
        && e->data.function.head->type == EXPR_SYMBOL
        && e->data.function.head->data.symbol.name == SYM_Rational
        && e->data.function.arg_count == 2) {
        return is_definite_zero(e->data.function.args[0]);
    }
    return false;
}

/* If `e` is a *concrete* numeric leaf (Integer, Real, BigInt, Rational
 * with integer parts, MPFR), write |e| (in double) to *mag and return
 * true.  Returns false for symbolic / Complex / unhandled forms. */
static bool numeric_magnitude(const Expr* e, double* mag) {
    if (!e) return false;
    if (e->type == EXPR_INTEGER) { *mag = fabs((double)e->data.integer); return true; }
    if (e->type == EXPR_REAL)    { *mag = fabs(e->data.real); return true; }
    if (e->type == EXPR_BIGINT)  {
        double v = mpz_get_d(e->data.bigint);
        *mag = fabs(v);
        return true;
    }
#ifdef USE_MPFR
    if (e->type == EXPR_MPFR) {
        *mag = fabs(mpfr_get_d(e->data.mpfr, MPFR_RNDN));
        return true;
    }
#endif
    if (e->type == EXPR_FUNCTION
        && e->data.function.head->type == EXPR_SYMBOL
        && e->data.function.head->data.symbol.name == SYM_Rational
        && e->data.function.arg_count == 2) {
        double n, d;
        if (numeric_magnitude(e->data.function.args[0], &n)
            && numeric_magnitude(e->data.function.args[1], &d)
            && d != 0.0) {
            *mag = n / d;
            return true;
        }
    }
    /* Complex[re, im] — magnitude = sqrt(re^2 + im^2). */
    if (e->type == EXPR_FUNCTION
        && e->data.function.head->type == EXPR_SYMBOL
        && e->data.function.head->data.symbol.name == SYM_Complex
        && e->data.function.arg_count == 2) {
        double re, im;
        if (numeric_magnitude(e->data.function.args[0], &re)
            && numeric_magnitude(e->data.function.args[1], &im)) {
            *mag = sqrt(re*re + im*im);
            return true;
        }
    }
    return false;
}

/* True iff the head of `e` is the symbol with the given interned name.
 * Callers should pass one of the cached SYM_* pointers from sym_names.h
 * -- this routine uses pointer equality against the global intern table
 * to keep the check O(1). */
static bool head_eq(const Expr* e, const char* sym) {
    return e && e->type == EXPR_FUNCTION
        && e->data.function.head->type == EXPR_SYMBOL
        && e->data.function.head->data.symbol.name == sym;
}

/* ------------------------------------------------------------------ *
 *  Radical-atom detection.                                            *
 * ------------------------------------------------------------------ */

/* Return true iff `e` is a Power[base, p/q] node with q > 1 and `base`
 * depending on `var`.  On success populate *base_out (borrowed, NOT
 * deep-copied) and *p_out / *q_out. */
static bool is_radical_atom(const Expr* e, Expr* var,
                            Expr** base_out, int64_t* p_out, int64_t* q_out) {
    if (!e || e->type != EXPR_FUNCTION) return false;
    if (e->data.function.head->type != EXPR_SYMBOL) return false;
    if (e->data.function.head->data.symbol.name != SYM_Power) return false;
    if (e->data.function.arg_count != 2) return false;
    Expr* exp = e->data.function.args[1];
    int64_t p, q;
    if (!is_rational(exp, &p, &q)) return false;
    /* Canonical Rational has q > 0; we only treat the magnitude > 1
     * as "radical".  Integer exponents (q == 1) are ordinary
     * polynomial powers and must not be treated as radicals. */
    int64_t q_abs = q < 0 ? -q : q;
    if (q_abs <= 1) return false;
    Expr* b = e->data.function.args[0];
    if (!contains_any_symbol_from(b, var)) return false;
    *base_out = b;
    *p_out = p;
    *q_out = q;
    return true;
}

/* Walk `e` depth-first; on the first radical-atom hit return its base
 * (DEEP-COPIED into *base_out so the walker can free its inputs without
 * affecting the caller). */
static bool find_first_radical(Expr* e, Expr* var, Expr** base_out) {
    if (!e) return false;
    Expr* b; int64_t p, q;
    if (is_radical_atom(e, var, &b, &p, &q)) {
        *base_out = expr_copy(b);
        return true;
    }
    if (e->type != EXPR_FUNCTION) return false;
    if (find_first_radical(e->data.function.head, var, base_out)) return true;
    for (size_t i = 0; i < e->data.function.arg_count; i++) {
        if (find_first_radical(e->data.function.args[i], var, base_out)) return true;
    }
    return false;
}

/* Walk `e`; for every Power[base, k/q] (structural equality on base),
 * fold q into the running LCM.  Returns the result. */
static int64_t collect_lcm_for_base(Expr* e, Expr* base) {
    if (!e) return 1;
    int64_t L = 1;
    if (e->type == EXPR_FUNCTION
        && e->data.function.head->type == EXPR_SYMBOL
        && e->data.function.head->data.symbol.name == SYM_Power
        && e->data.function.arg_count == 2
        && expr_eq(e->data.function.args[0], base)) {
        int64_t p, q;
        if (is_rational(e->data.function.args[1], &p, &q)) {
            int64_t qa = q < 0 ? -q : q;
            if (qa > 1) L = lcm(L, qa);
        }
    }
    if (e->type == EXPR_FUNCTION) {
        L = lcm(L, collect_lcm_for_base(e->data.function.head, base));
        for (size_t i = 0; i < e->data.function.arg_count; i++) {
            L = lcm(L, collect_lcm_for_base(e->data.function.args[i], base));
        }
    }
    return L;
}

/* Replace every Power[base, p/q] with Power[u, p*L/q] in `e`.  Returns
 * a freshly-owned new tree.  `u_name` is the interned generator-symbol
 * name. */
static Expr* subst_radical_to_u(Expr* e, Expr* base, int64_t L, const char* u_name) {
    if (!e) return NULL;
    if (e->type == EXPR_FUNCTION
        && e->data.function.head->type == EXPR_SYMBOL
        && e->data.function.head->data.symbol.name == SYM_Power
        && e->data.function.arg_count == 2
        && expr_eq(e->data.function.args[0], base)) {
        int64_t p, q;
        if (is_rational(e->data.function.args[1], &p, &q)) {
            int64_t qa = q < 0 ? -q : q;
            if (qa > 1 && (L % qa) == 0) {
                /* k = p * L / q (preserving sign of p/q). */
                int64_t sign = (q < 0) ? -1 : 1;
                int64_t k = sign * p * (L / qa);
                if (k == 0) return mk_int(1);            /* u^0 == 1 */
                if (k == 1) return mk_sym(u_name);       /* u^1 == u */
                return mk_pow(mk_sym(u_name), mk_int(k));
            }
        }
    }
    if (e->type != EXPR_FUNCTION) return expr_copy(e);

    size_t n = e->data.function.arg_count;
    Expr** new_args = (Expr**)malloc(sizeof(Expr*) * (n > 0 ? n : 1));
    for (size_t i = 0; i < n; i++) {
        new_args[i] = subst_radical_to_u(e->data.function.args[i], base, L, u_name);
    }
    Expr* new_head = subst_radical_to_u(e->data.function.head, base, L, u_name);
    Expr* out = expr_new_function(new_head, new_args, n);
    free(new_args);
    /* Evaluate so that newly-introduced u^k terms collapse cleanly
     * (Power[u, 2] * Power[u, 3] -> Power[u, 5], etc.) and so that
     * Plus / Times re-canonicalise. */
    return eval_and_free(out);
}

/* True iff `e` contains the bare symbol with the given interned name. */
static bool walk_contains_name(const Expr* e, const char* name) {
    if (!e) return false;
    if (e->type == EXPR_SYMBOL) return e->data.symbol.name == name;
    if (e->type != EXPR_FUNCTION) return false;
    if (walk_contains_name(e->data.function.head, name)) return true;
    for (size_t i = 0; i < e->data.function.arg_count; i++) {
        if (walk_contains_name(e->data.function.args[i], name)) return true;
    }
    return false;
}

/* ------------------------------------------------------------------ *
 *  Verification.                                                      *
 * ------------------------------------------------------------------ */

/* Verification result. */
typedef enum {
    VERIFY_ACCEPT,    /* candidate provably satisfies the equation */
    VERIFY_REJECT,    /* candidate provably fails */
    VERIFY_UNKNOWN    /* indeterminate (symbolic parameters) */
} VerifyResult;

/* Indeterminate / infinity markers that can survive N[] without being a
 * genuine free parameter. */
static bool sym_is_indeterminate_marker(const char* n) {
    return n == SYM_Indeterminate || n == SYM_ComplexInfinity
        || n == SYM_Infinity || n == SYM_Undefined
        || n == SYM_DirectedInfinity;
}

/* True if `e` contains a free parameter -- any symbol other than the
 * indeterminate / infinity markers above (C[k] counts: its head `C` is a plain
 * parameter symbol).  A residual that N[] could not numericise is
 * parameter-DEPENDENT when this holds, and parameter-FREE (a removable
 * singularity) otherwise. */
static bool has_free_parameter(const Expr* e) {
    if (!e) return false;
    if (e->type == EXPR_SYMBOL)
        return !sym_is_indeterminate_marker(e->data.symbol.name);
    if (e->type == EXPR_FUNCTION) {
        if (has_free_parameter(e->data.function.head)) return true;
        for (size_t i = 0; i < e->data.function.arg_count; i++)
            if (has_free_parameter(e->data.function.args[i])) return true;
    }
    return false;
}

/* Decide whether `cand` is a valid root of the *original* equation.
 *
 * Verification order is N[]-first, then a guarded Simplify only for a
 * parameter-free residual.  N[] on the residual evaluates in microseconds;
 * Simplify on a nested-radical substitution with symbolic parameters can run
 * for seconds -- or unboundedly (denesting `Sqrt[q^4 x^2/(1+q^2)^2]` hung
 * `Solve[Sqrt[t]/(x - Sqrt[t]) == q^2, t]`).  Crucially, when a free parameter
 * survives, rejection is *unsound* anyway: a squared-radical candidate can hold
 * on one parameter regime and fail on another (both branches survive with
 * Solve::nongen), so the only correct verdict is UNKNOWN -- which we return
 * WITHOUT ever calling Simplify.  Simplify is reserved for the parameter-free
 * removable-singularity case, where it terminates and can genuinely accept or
 * reject. */
/* True when e contains ComplexInfinity, Indeterminate or a DirectedInfinity:
 * the equation evaluated at the candidate is singular there. */
static bool has_singular_value(const Expr* e) {
    if (!e) return false;
    if (e->type == EXPR_SYMBOL)
        return e->data.symbol.name == SYM_ComplexInfinity
            || e->data.symbol.name == SYM_Indeterminate;
    if (e->type != EXPR_FUNCTION) return false;
    if (head_eq(e, SYM_DirectedInfinity)) return true;
    if (has_singular_value(e->data.function.head)) return true;
    for (size_t i = 0; i < e->data.function.arg_count; i++)
        if (has_singular_value(e->data.function.args[i])) return true;
    return false;
}

static VerifyResult verify_candidate(Expr* e_orig, Expr* var, Expr* cand) {
    /* Root[] candidates are NOT exempt from verification.  They are roots
     * of the *cleared resultant polynomial in x* (the substitution
     * u^L = base handed every L-th branch of `base` to the polynomial
     * solver), not roots of the original radical equation -- only the
     * branch matching the principal Sqrt / x^(p/q) satisfies it.  N[] on a
     * Root object (companion-matrix + Sturm + Newton) is well defined, so
     * the numeric back-substitution below rejects the extraneous branches:
     * N[Sqrt[Root[..]] + 3 Root[..]^(1/3) - 5] is ~0 for the valid root and
     * O(1) for the spurious complex ones.  When the Root cannot be
     * numericalized (USE_MPFR=0, non-integer coeffs), N[] leaves it
     * symbolic, numeric_magnitude() below fails, and the candidate is kept
     * via VERIFY_UNKNOWN -- preserving prior behaviour rather than dropping
     * a possibly-valid solution. */

    /* Substitute var -> cand without Simplify; the bare evaluator
     * collapses anything obvious already, and N[] handles structural
     * cancellations (Sqrt[(Sqrt[3]-1)^2] etc.) numerically. */
    /* Under the arithmetic-warning mute: a candidate on a pole of the
     * equation is a probe result, not a user-facing 1/0. */
    Expr* rule = mk_rule(expr_copy(var), expr_copy(cand));
    arith_warnings_mute_push();
    Expr* sub  = eval_and_free(internal_replace_all(
        (Expr*[]){ expr_copy(e_orig), rule }, 2));
    arith_warnings_mute_pop();

    if (is_definite_zero(sub)) {
        expr_free(sub);
        return VERIFY_ACCEPT;
    }
    /* The equation is singular AT the candidate (it evaluates to
     * ComplexInfinity or Indeterminate there): the candidate is a zero of a
     * denominator the polynomial reduction cleared, not a solution -- an
     * equation that has no value at a point does not hold there.  This holds
     * for every parameter value at which the expression above is evaluated,
     * so it is a rejection even when parameters survive:
     * w == (1 + Sqrt[1 + b t^2])/t has t -> 0 among its cleared roots. */
    if (has_singular_value(sub)) {
        expr_free(sub);
        return VERIFY_REJECT;
    }

    /* Numerical check.  N[sub] yields a concrete numeric leaf when
     * the candidate is closed-form (no free parameters).  Compare
     * magnitude against a generous absolute threshold -- the residual
     * is dimensionless in the equation's units so 1e-9 catches the
     * roundoff floor of double precision while comfortably rejecting
     * spurious roots, which typically miss by O(1). */
    Expr* nval = eval_and_free(mk_fn1("N", expr_copy(sub)));
    double mag;
    if (numeric_magnitude(nval, &mag)) {
        expr_free(nval);
        expr_free(sub);
        return (mag < 1.0e-9) ? VERIFY_ACCEPT : VERIFY_REJECT;
    }
    /* N[] left the residual non-numeric.  If a free parameter survives, we
     * cannot soundly accept or reject (see the header comment): keep the
     * candidate as UNKNOWN and skip Simplify entirely -- this is both correct
     * (matches the Solve::nongen convention for parametric radicals) and the
     * fix for the Simplify hang on symbolic nested-radical residuals. */
    if (has_free_parameter(nval)) {
        expr_free(nval);
        expr_free(sub);
        return VERIFY_UNKNOWN;
    }
    expr_free(nval);

    /* Parameter-free but N[] cannot read it (the residual itself is finite:
     * a singular one was rejected above): a symbolic Simplify catches structural cancellations like Sqrt[(Sqrt[3]-1)^2] ->
     * Sqrt[3]-1, then a final N[] retry handles residuals that only Simplify
     * could unwrap.  Without free parameters this terminates. */
    Expr* simp = eval_and_free(mk_fn1("Simplify", sub));
    if (is_definite_zero(simp)) {
        expr_free(simp);
        return VERIFY_ACCEPT;
    }
    Expr* nval2 = eval_and_free(mk_fn1("N", expr_copy(simp)));
    bool concrete = numeric_magnitude(nval2, &mag);
    expr_free(nval2);
    expr_free(simp);

    if (concrete) {
        return (mag < 1.0e-9) ? VERIFY_ACCEPT : VERIFY_REJECT;
    }

    /* Residual still symbolic -- candidate carries free parameters
     * neither N[] nor Simplify could discharge.  Keep, with nongen
     * flagging. */
    return VERIFY_UNKNOWN;
}

/* ------------------------------------------------------------------ *
 *  Generic validity of a parametric candidate.                        *
 *                                                                     *
 *  Squaring (more generally, u^L = base) hands the polynomial solver  *
 *  every branch of every radical, so a candidate with free parameters *
 *  is a root of the ORIGINAL equation on some region of parameter     *
 *  space -- possibly all of it, possibly none of it.  verify_candidate *
 *  cannot decide that symbolically (it returns UNKNOWN), and keeping  *
 *  every UNKNOWN candidate returned, for p/Sqrt[1 + p^2] == u, a      *
 *  candidate that is valid almost nowhere next to the true one.       *
 *                                                                     *
 *  The decision is made at sample points instead: the parameters are  *
 *  replaced by fixed pseudo-random exact numbers, the residual is     *
 *  decided at each point by the zero test, and the candidate is       *
 *  classified                                                         *
 *                                                                     *
 *    GENERIC  -- the residual vanishes at every decided point;        *
 *    NOWHERE  -- it vanishes at none: the candidate is not a solution *
 *                for generic parameters, and is dropped;              *
 *    REGIONAL -- it vanishes at some: a solution on a region (x -> a^2 *
 *                for Sqrt[x] == a, valid for Re a > 0), kept.         *
 *                                                                     *
 *  A REGIONAL candidate is usually a branch-mixed form of a GENERIC   *
 *  one: the quadratic formula's Sqrt[u^2 (1 - u^2)]/(1 - u^2) is      *
 *  u/Sqrt[1 - u^2] where Re u > 0 and -u/Sqrt[1 - u^2] elsewhere.     *
 *  Pulling the perfect-power factors out of each radicand             *
 *  (Sqrt[s^2 d] -> s Sqrt[d]) re-chooses the branch per factor; the   *
 *  rewrite is not an identity, so it is accepted only if IT is        *
 *  GENERIC.  Finally a REGIONAL candidate is redundant -- and dropped *
 *  -- when at each point where it is valid it equals a GENERIC one:   *
 *  it adds no solution.                                               *
 *                                                                     *
 *  "Generic" is measured where the parameters live: Solve over the    *
 *  complexes treats them as complex, so the points are complex (a     *
 *  real point is a measure-zero special value there -- -u/Sqrt[1-u^2] *
 *  solves p/Sqrt[1 + p^2] == u only on the real rays |u| > 1, and is  *
 *  dropped like any other special-value solution); over Reals they    *
 *  are real.                                                          *
 * ------------------------------------------------------------------ */

#include "zero_test_generic.h"

/* The residual e_orig /. var -> cand (unevaluated: the sampler evaluates it
 * at each point). */
static Expr* gen_residual(Expr* e_orig, Expr* var, Expr* cand) {
    Expr* rule = mk_rule(expr_copy(var), expr_copy(cand));
    return internal_replace_all((Expr*[]){ expr_copy(e_orig), rule }, 2);
}

/* True when the valid set a (per-point verdicts, 1 = valid) strictly contains
 * the valid set b. */
static bool gen_dominates(const int* a, const int* b) {
    bool more = false;
    for (size_t k = 0; k < ZT_GEN_POINTS; k++) {
        if (b[k] == 1 && a[k] != 1) return false;
        if (a[k] == 1 && b[k] != 1) more = true;
    }
    return more;
}

static ZtGenClass gen_classify(const ZtGenSampler* g, Expr* e_orig, Expr* var,
                               Expr* cand, int* valid) {
    Expr* res = gen_residual(e_orig, var, cand);
    ZtGenClass c = zt_gen_classify(g, res, valid);
    expr_free(res);
    return c;
}

/* Pull perfect-power factors out of every radicand:
 *   (c f1^e1 ... fm^em)^(p/q)  ->  f1^(k1 p) ... fm^(km p) (c f1^r1 ... fm^rm)^(p/q)
 * with e_i = k_i q + r_i, the radicand factored over Q.  Each radical is
 * thereby re-chosen on a branch that varies with its factors -- NOT an
 * identity, which is why the caller re-verifies the result. */
static Expr* gen_extract_powers(const Expr* e) {
    if (!e || e->type != EXPR_FUNCTION) return expr_copy((Expr*)e);
    size_t n = e->data.function.arg_count;
    Expr** args = (Expr**)malloc(sizeof(Expr*) * (n ? n : 1));
    for (size_t i = 0; i < n; i++) args[i] = gen_extract_powers(e->data.function.args[i]);
    /* evaluated, so a rewritten radical combines with its neighbours */
    Expr* out = eval_and_free(expr_new_function(expr_copy(e->data.function.head), args, n));
    free(args);
    if (!(head_eq(out, SYM_Power) && out->data.function.arg_count == 2)) return out;

    Expr* ex = out->data.function.args[1];
    if (!head_eq(ex, SYM_Rational)
        || ex->data.function.args[0]->type != EXPR_INTEGER
        || ex->data.function.args[1]->type != EXPR_INTEGER)
        return out;
    int64_t p = ex->data.function.args[0]->data.integer;
    int64_t q = ex->data.function.args[1]->data.integer;
    if (q < 2) return out;
    Expr* base = out->data.function.args[0];
    if (base->type != EXPR_FUNCTION && base->type != EXPR_SYMBOL) return out;

    Expr* fac = eval_and_free(internal_factor((Expr*[]){ expr_copy(base) }, 1));
    size_t nf = head_eq(fac, SYM_Times) ? fac->data.function.arg_count : 1;
    Expr** fs = head_eq(fac, SYM_Times) ? fac->data.function.args : &fac;
    Expr** outside = (Expr**)malloc(sizeof(Expr*) * (nf + 1));   /* + the radical */
    Expr** inside  = (Expr**)malloc(sizeof(Expr*) * nf);
    size_t no = 0, ni = 0;
    for (size_t i = 0; i < nf; i++) {
        Expr* f = fs[i];
        if (head_eq(f, SYM_Power) && f->data.function.arg_count == 2
            && f->data.function.args[1]->type == EXPR_INTEGER
            && (f->data.function.args[1]->data.integer >= q
                || f->data.function.args[1]->data.integer <= -q)) {
            int64_t m = f->data.function.args[1]->data.integer;
            int64_t kq = m / q, r = m % q;
            outside[no++] = mk_pow(expr_copy(f->data.function.args[0]),
                                   mk_int(kq * p));
            if (r) inside[ni++] = mk_pow(expr_copy(f->data.function.args[0]),
                                         mk_int(r));
        } else {
            inside[ni++] = expr_copy(f);
        }
    }
    expr_free(fac);
    if (no == 0) {
        for (size_t i = 0; i < ni; i++) expr_free(inside[i]);
        free(outside); free(inside);
        return out;
    }
    /* Multiply the remaining radicand back out, so it reads -- and combines
     * with equal bases outside the radical -- as the user's polynomial
     * (Sqrt[1 - u^2]/(1 - u^2) -> 1/Sqrt[1 - u^2]), not as Factor's form. */
    Expr* in_prod = eval_and_free(expr_new_function(mk_sym("Times"), inside, ni));
    Expr* in_num = eval_and_free(internal_expand((Expr*[]){
        eval_and_free(internal_numerator((Expr*[]){ expr_copy(in_prod) }, 1)) }, 1));
    Expr* in_den = eval_and_free(internal_expand((Expr*[]){
        eval_and_free(internal_denominator((Expr*[]){ in_prod }, 1)) }, 1));
    outside[no++] = mk_pow(mk_fn2("Times", in_num, mk_pow(in_den, mk_int(-1))),
                           expr_copy(ex));
    Expr* rew = eval_and_free(expr_new_function(mk_sym("Times"), outside, no));
    free(outside); free(inside);
    expr_free(out);
    return rew;
}

/* ------------------------------------------------------------------ *
 *  Generator-variable management.                                     *
 * ------------------------------------------------------------------ */

typedef struct {
    char* name;       /* interned symbol pointer (intern_symbol) */
    Expr* side_eq;    /* u^L - base (post-substitution; polynomial in
                       * x and previously-introduced u's) */
} UVar;

typedef struct {
    UVar* items;
    size_t count;
    size_t cap;
} UVarList;

static void uvars_init(UVarList* L) { L->items = NULL; L->count = 0; L->cap = 0; }
static void uvars_push(UVarList* L, char* name, Expr* side_eq) {
    if (L->count == L->cap) {
        size_t nc = L->cap ? L->cap * 2 : 4;
        L->items = (UVar*)realloc(L->items, sizeof(UVar) * nc);
        L->cap = nc;
    }
    L->items[L->count].name = name;
    L->items[L->count].side_eq = side_eq;
    L->count++;
}
static void uvars_free(UVarList* L) {
    for (size_t i = 0; i < L->count; i++) {
        expr_free(L->items[i].side_eq);
        /* `name` points into the global intern table -- do NOT free. */
    }
    free(L->items);
    L->items = NULL;
    L->count = L->cap = 0;
}

/* Produce a fresh, never-before-used generator-symbol name.  Returns
 * the interned pointer (suitable for direct == comparison with symbol
 * names elsewhere in the system).  The chosen names follow the same
 * `$radu<n>$` template used by poly_make_fresh_gen, but namespaced
 * separately so we never clash with the polynomial GCD's helper
 * generators. */
static const char* fresh_u_name(Expr* witness1, Expr* witness2, int* counter) {
    char buf[32];
    for (;;) {
        snprintf(buf, sizeof(buf), "$radu%d$", (*counter)++);
        /* Intern first so we can do pointer-equality membership checks. */
        const char* interned = intern_symbol(buf);
        if (!walk_contains_name(witness1, interned)
            && !walk_contains_name(witness2, interned)) {
            return interned;
        }
    }
}

/* ------------------------------------------------------------------ *
 *  Main entry.                                                        *
 * ------------------------------------------------------------------ */

/* Hard ceiling on the number of radical atoms we are willing to
 * eliminate.  Each pass adds one Resultant call, which is polynomial in
 * the inputs' Sylvester dimension -- big problems explode rapidly. */
#define SOLVERAD_MAX_GENS 12
/* Cap on the lcm of exponent denominators (= the radical substitution exponent
 * u^L).  The cleared polynomial degree scales with L, so an absurd denominator
 * such as x^(p/67890) would otherwise build a degree-67890 polynomial and hang.
 * Real radical equations use small denominators (2, 3, 4, 6, 12, ...). */
#define SOLVERAD_MAX_LCM 120

/* The isolation step (see its use below): e_orig = a F(var) + b with a, b
 * free of var; solve F(var) == t for a fresh symbol t and substitute
 * t -> -b/a.  Returns NULL when it does not apply (fewer than two parameter
 * atoms -- one is already isolated -- or no var-free part) or when the
 * isolated equation is not solved; the caller then solves e_orig directly.
 * Not re-entered: the isolated equation has a single parameter t outside F. */
static int g_isolate_depth = 0;

static Expr* solverad_isolated(Expr* e_orig, Expr* var, Expr* dom) {
    if (g_isolate_depth > 0) return NULL;

    ZtGenSampler all; zt_gen_init(&all);
    zt_gen_collect(&all, e_orig, var);
    size_t n_all = all.n_atoms;
    zt_gen_free(&all);
    if (n_all < 2) return NULL;

    bool is_plus = head_eq(e_orig, SYM_Plus);
    size_t nt = is_plus ? e_orig->data.function.arg_count : 1;
    Expr** ts = is_plus ? e_orig->data.function.args : &e_orig;
    Expr** dep = (Expr**)malloc(sizeof(Expr*) * nt);
    Expr** fre = (Expr**)malloc(sizeof(Expr*) * nt);
    size_t nd = 0, nf = 0;
    for (size_t i = 0; i < nt; i++) {
        if (contains_any_symbol_from(ts[i], var)) dep[nd++] = expr_copy(ts[i]);
        else fre[nf++] = expr_copy(ts[i]);
    }
    if (nd == 0) {
        for (size_t i = 0; i < nf; i++) expr_free(fre[i]);
        free(dep); free(fre);
        return NULL;
    }
    Expr* b = eval_and_free(expr_new_function(mk_sym("Plus"), fre, nf));
    free(fre);

    Expr* a = mk_int(1);
    Expr* F;
    if (nd == 1 && head_eq(dep[0], SYM_Times)) {
        Expr* tm = dep[0];
        size_t nm = tm->data.function.arg_count;
        Expr** fd = (Expr**)malloc(sizeof(Expr*) * nm);
        Expr** ff = (Expr**)malloc(sizeof(Expr*) * nm);
        size_t nfd = 0, nff = 0;
        for (size_t i = 0; i < nm; i++) {
            Expr* f = tm->data.function.args[i];
            if (contains_any_symbol_from(f, var)) fd[nfd++] = expr_copy(f);
            else ff[nff++] = expr_copy(f);
        }
        expr_free(a);
        a = eval_and_free(expr_new_function(mk_sym("Times"), ff, nff));
        F = eval_and_free(expr_new_function(mk_sym("Times"), fd, nfd));
        free(fd); free(ff);
        expr_free(tm);
    } else {
        F = eval_and_free(expr_new_function(mk_sym("Plus"), dep, nd));
    }
    free(dep);

    /* t = -b/a must carry a parameter, else there is nothing to isolate.
     * And it must carry ONLY parameters that F does not see.  The generic-
     * validity pass treats t as a free parameter, sampled independently of
     * F's own parameters; the substitution t -> -b/a keeps its verdicts only
     * when the map from the original parameters to (F's parameters, t) is
     * onto an open set, i.e. when -b/a moves t independently of them.  With
     * a parameter shared (1/(2 a u) + Sqrt[1 + 4 a b u^2]/(2 a u) == y,
     * cleared of u to Sqrt[1 + 4 a b u^2]/(2 a) - u y + 1/(2 a), t = -1/(2 a))
     * the original parameters reach only the measure-zero subvariety
     * t = -1/(2 a) of the sampled space: there each regional candidate of the
     * isolated equation collapses onto a branch-mixed form,
     * (4 a y +- 4 Sqrt[a^2 y^2])/(...), whose - member is 0 wherever
     * Sqrt[a^2 y^2] == a y, and the root y/(a y^2 - b) is never produced.
     * Then the equation is solved directly. */
    Expr* t_val = eval_and_free(mk_fn2("Times", mk_neg(b),
                                       mk_pow(a, mk_int(-1))));
    ZtGenSampler tv; zt_gen_init(&tv);
    zt_gen_collect(&tv, t_val, var);
    size_t n_t = tv.n_atoms;
    bool shared = false;
    for (size_t i = 0; i < tv.n_atoms && !shared; i++)
        if (contains_any_symbol_from(F, tv.atoms[i])) shared = true;
    zt_gen_free(&tv);
    if (n_t == 0 || shared) {
        expr_free(t_val);
        expr_free(F);
        return NULL;
    }

    int counter = 0;
    char buf[32];
    const char* t_name = NULL;
    for (;;) {
        snprintf(buf, sizeof(buf), "$radt%d$", counter++);
        t_name = intern_symbol(buf);
        if (!walk_contains_name(e_orig, t_name)) break;
    }
    Expr* eq = mk_fn2("Equal", F, mk_sym(t_name));
    g_isolate_depth++;
    Expr* sols = solverad_solve_radicals_equality(eq, var, dom);
    g_isolate_depth--;
    expr_free(eq);
    if (!sols) {
        expr_free(t_val);
        return NULL;
    }
    Expr* out = eval_and_free(internal_replace_all(
        (Expr*[]){ sols, mk_rule(mk_sym(t_name), t_val) }, 2));
    return out;
}

Expr* solverad_solve_radicals_equality(Expr* equation, Expr* var, Expr* dom) {
    if (!equation || !var) return NULL;
    if (var->type != EXPR_SYMBOL) return NULL;
    if (equation->type != EXPR_FUNCTION
        || equation->data.function.head->type != EXPR_SYMBOL
        || equation->data.function.head->data.symbol.name != SYM_Equal
        || equation->data.function.arg_count != 2) {
        return NULL;
    }

    Expr* lhs = equation->data.function.args[0];
    Expr* rhs = equation->data.function.args[1];

    /* e_orig = lhs - rhs.  Retained for verification at the tail. */
    Expr* e_orig = eval_and_free(mk_fn2("Plus",
        expr_copy(lhs),
        mk_neg(expr_copy(rhs))));

    /* Together canonicalises rational radical expressions like
     *   (x + Sqrt[x]) / Sqrt[x] + Sqrt[x] / (x + Sqrt[x]) - 4
     * into a single fraction whose numerator we can hand to the
     * substitution pipeline.  The denominator is implicitly cleared by
     * cross-multiplying -- exactly the same trick solvepoly uses, with
     * the same caveat: extraneous roots at the denominator's zeros
     * will be filtered out at verification time. */
    Expr* e_together = eval_and_free(internal_together(
        (Expr*[]){ expr_copy(e_orig) }, 1));
    Expr* current = eval_and_free(internal_numerator(
        (Expr*[]){ expr_copy(e_together) }, 1));
    expr_free(e_together);

    /* Bail out cleanly if there are no radicals at all -- in that case
     * the polynomial specialist is the correct dispatch and we should
     * not steal the equation from it. */
    {
        Expr* probe = NULL;
        if (!find_first_radical(current, var, &probe)) {
            expr_free(current);
            expr_free(e_orig);
            return NULL;
        }
        expr_free(probe);
    }

    /* ------ Isolation of the parameters. ------ *
     *
     * Write e_orig = a F(var) + b with a, b free of var, and solve
     * F(var) == t for a fresh symbol t, then put t -> -b/a back.  The
     * quadratic formula fixes the branch of each radical by the parameters
     * it sees: for k p/Sqrt[1 + p^2] == w it sees k and w separately and
     * yields +-w/Sqrt[k^2 - w^2], each valid only on a region of (k, w) --
     * the solution is (w/k)/Sqrt[1 - (w/k)^2], whose branch follows the
     * ratio.  With one parameter t the generic-validity pass below can find
     * the generic form, and validity for generic t carries over to generic
     * parameters (t = -b/a is a non-constant analytic function of them, so
     * the preimage of a measure-zero set is measure-zero). */
    {
        Expr* sol = solverad_isolated(e_orig, var, dom);
        if (sol) {
            expr_free(current);
            expr_free(e_orig);
            return sol;
        }
    }

    /* ------ Substitution loop. ------ */
    UVarList uvars; uvars_init(&uvars);
    int u_counter = 0;
    bool overflow = false;

    for (;;) {
        Expr* base = NULL;
        bool found_in_main = false;
        size_t found_in_side = (size_t)-1;

        /* Scan main first, then each side eq in introduction order. */
        if (find_first_radical(current, var, &base)) {
            found_in_main = true;
        } else {
            for (size_t i = 0; i < uvars.count; i++) {
                if (find_first_radical(uvars.items[i].side_eq, var, &base)) {
                    found_in_side = i;
                    break;
                }
            }
        }
        if (!base) break;
        (void)found_in_main; (void)found_in_side;

        if (uvars.count >= SOLVERAD_MAX_GENS) {
            expr_free(base);
            overflow = true;
            break;
        }

        /* L = lcm of all exponent denominators across every equation
         * that contains a Power[base, _] subterm. */
        int64_t L = collect_lcm_for_base(current, base);
        for (size_t i = 0; i < uvars.count; i++) {
            L = lcm(L, collect_lcm_for_base(uvars.items[i].side_eq, base));
        }
        if (L <= 1) {
            /* Shouldn't happen -- is_radical_atom rejects q<=1.  Defensive. */
            expr_free(base);
            overflow = true;
            break;
        }
        /* Guard against an exponent-denominator explosion: the substitution
         * u^L makes the cleared polynomial degree scale with L, so a base like
         * x^(123451/67890) (L = 67890) would build an astronomically high-degree
         * polynomial and hang the resultant/root step.  Real radical equations
         * use small denominators; bail (leave Solve unevaluated) past the cap. */
        if (L > SOLVERAD_MAX_LCM) {
            expr_free(base);
            overflow = true;
            break;
        }

        const char* u_name = fresh_u_name(current, e_orig, &u_counter);

        /* Substitute Power[base, p/q] -> u^(p*L/q) everywhere. */
        Expr* new_main = subst_radical_to_u(current, base, L, u_name);
        expr_free(current);
        current = new_main;
        for (size_t i = 0; i < uvars.count; i++) {
            Expr* ns = subst_radical_to_u(uvars.items[i].side_eq, base, L, u_name);
            expr_free(uvars.items[i].side_eq);
            uvars.items[i].side_eq = ns;
        }

        /* New side eq: u^L - base.  Note: `base` here was captured BEFORE
         * the substitution pass above, so it may still hold radicals
         * (the inner ones for nested cases).  Apply the same
         * substitution we just applied to `current` so future loop
         * iterations can find the now-fresh inner atoms. */
        Expr* base_subst = subst_radical_to_u(base, base, L, u_name);
        /* In normal use base_subst != base only if base structurally
         * matched itself as a power, which is impossible (base is the
         * raw base of a Power node, not a Power node).  Keep the
         * defensive subst to handle pathological inputs. */

        Expr* new_side = eval_and_free(mk_fn2("Plus",
            mk_pow(mk_sym(u_name), mk_int(L)),
            mk_neg(base_subst)));
        char* name_cstr = (char*)u_name;  /* interned */
        uvars_push(&uvars, name_cstr, new_side);
        expr_free(base);
    }

    if (overflow) {
        uvars_free(&uvars);
        expr_free(current);
        expr_free(e_orig);
        return NULL;
    }

    /* ------ Resultant chain. ------ *
     *
     * `current` is now a polynomial in `var` and every u_i; each u_i
     * has a side equation that is polynomial in `var` and a *subset* of
     * the u_j's introduced earlier in the loop.  Eliminate them in
     * introduction order: side_eq[i] is linear-or-higher in u_i and
     * polynomial in the rest, so Resultant_{u_i}(current, side_eq[i],
     * u_i) drops u_i while introducing whatever u_j's appear in
     * side_eq[i] (already in `current` anyway).  After processing every
     * u_i in this way the result is in `var` alone. */
    Expr* poly = eval_and_free(internal_expand((Expr*[]){ current }, 1));
    current = NULL;

    for (size_t i = 0; i < uvars.count; i++) {
        Expr* uvar = mk_sym(uvars.items[i].name);
        Expr* side = eval_and_free(internal_expand(
            (Expr*[]){ expr_copy(uvars.items[i].side_eq) }, 1));
        /* internal_resultant takes ownership of its arg array entries. */
        Expr* r = internal_resultant(
            (Expr*[]){ poly, side, uvar }, 3);
        if (!r) {
            uvars_free(&uvars);
            expr_free(e_orig);
            return NULL;
        }
        poly = eval_and_free(internal_expand((Expr*[]){ r }, 1));
        /* Eliminate u_i from the side equations still to come as well.  A
         * later side equation can carry an EARLIER generator: an inner
         * radical found first (x^(1/2) -> u_0 in Sqrt[2 x^(5/2) + 4 x^3])
         * leaves u_0 in the outer base, so side_1 = u_1^2 - 2 u_0^5 - 4 x^3.
         * Without this, Resultant_{u_1}(poly, side_1) re-introduces u_0
         * after it was eliminated and the internal placeholder leaks into
         * the Root[] answer.  Resultant_{u_i}(side_j, side_i) is a relation
         * in the same ideal, so the chain stays sound (candidates are still
         * verified against e_orig below). */
        for (size_t j = i + 1; j < uvars.count && poly; j++) {
            if (!walk_contains_name(uvars.items[j].side_eq,
                                    uvars.items[i].name))
                continue;
            Expr* sj = eval_and_free(internal_expand(
                (Expr*[]){ expr_copy(uvars.items[j].side_eq) }, 1));
            Expr* si = eval_and_free(internal_expand(
                (Expr*[]){ expr_copy(uvars.items[i].side_eq) }, 1));
            Expr* rj = internal_resultant(
                (Expr*[]){ sj, si, mk_sym(uvars.items[i].name) }, 3);
            if (!rj) {
                expr_free(poly);
                uvars_free(&uvars);
                expr_free(e_orig);
                return NULL;
            }
            expr_free(uvars.items[j].side_eq);
            uvars.items[j].side_eq =
                eval_and_free(internal_expand((Expr*[]){ rj }, 1));
        }
        /* Sanity: if Resultant degenerated to a non-zero constant, the
         * system is inconsistent (no solutions).  Return the empty
         * list rather than handing a constant equation to solvepoly. */
        if (poly && poly->type == EXPR_FUNCTION
            && contains_any_symbol_from(poly, var) == false) {
            if (is_definite_zero(poly)) {
                /* 0 == 0: every x is a solution -- but we never see
                 * this for a finite radical system; pass through to
                 * solvepoly which knows how to render it as {{}} too. */
            } else {
                /* Concrete non-zero: empty solution set. */
                expr_free(poly);
                uvars_free(&uvars);
                expr_free(e_orig);
                return mk_list(NULL, 0);
            }
        } else if (poly && (poly->type == EXPR_INTEGER || poly->type == EXPR_REAL
                            || poly->type == EXPR_BIGINT)) {
            if (is_definite_zero(poly)) {
                /* fall through to solvepoly */
            } else {
                expr_free(poly);
                uvars_free(&uvars);
                expr_free(e_orig);
                return mk_list(NULL, 0);
            }
        }
    }
    uvars_free(&uvars);

    /* ------ Polynomial solve. ------ */
    Expr* eqn = mk_fn2("Equal", poly, mk_int(0));
    SolvePolyOpts opts = { false, false };
    Expr* candidates = solvepoly_solve_polynomial_equality(eqn, var, dom, &opts);
    expr_free(eqn);

    if (!candidates) {
        expr_free(e_orig);
        return NULL;
    }
    if (candidates->type != EXPR_FUNCTION
        || candidates->data.function.head->type != EXPR_SYMBOL
        || candidates->data.function.head->data.symbol.name != SYM_List) {
        /* Should never happen, but be defensive. */
        expr_free(e_orig);
        return candidates;
    }

    /* ------ Verification + dedupe. ------ *
     *
     * The resultant chain can introduce extraneous roots in two ways:
     *
     *   (1) cross-multiplication by the Together denominator
     *       (denominator zeros become spurious solutions);
     *   (2) the substitution u^L = base hands every L-th root of `base`
     *       to the polynomial solver, while only the principal branch
     *       satisfies the original Sqrt / x^(1/L) on the real line.
     *
     * Per-candidate verification rejects (1) and (2) numerically;
     * candidates that depend on free parameters are decided for generic
     * parameter values (the "Generic validity" section above), and every
     * one that survives triggers Solve::nongen.  We also deduplicate the surviving
     * candidates (structural equality) because the resultant can
     * produce repeated factors -- e.g. an irrelevant x^2 factor in the
     * rational test case.  Multiplicity > 1 in a *valid* root would
     * already have been preserved by solvepoly's Factor / multiplicity
     * pipeline. */
    size_t nc = candidates->data.function.arg_count;
    Expr** good = nc ? (Expr**)malloc(sizeof(Expr*) * nc) : NULL;
    size_t kept = 0;
    bool any_nongen = false;

    /* Parametric candidates (verify_candidate UNKNOWN) are decided for
     * GENERIC parameter values at shared sample points; see the
     * "Generic validity" section.  gcls[j] / gval[j] belong to good[j]. */
    ZtGenSampler gs; zt_gen_init(&gs);
    bool gs_ready = false;
    ZtGenClass* gcls = nc ? (ZtGenClass*)malloc(sizeof(ZtGenClass) * nc) : NULL;
    int (*gval)[ZT_GEN_POINTS] = nc
        ? (int (*)[ZT_GEN_POINTS])malloc(sizeof(int[ZT_GEN_POINTS]) * nc) : NULL;

    for (size_t i = 0; i < nc; i++) {
        Expr* sol = candidates->data.function.args[i];
        /* sol is expected to be List[Rule[var, val]]. */
        if (sol->type != EXPR_FUNCTION
            || !head_eq(sol, SYM_List)
            || sol->data.function.arg_count != 1
            || !head_eq(sol->data.function.args[0], SYM_Rule)) {
            /* Unusual shape -- pass through unverified, conservatively. */
            gcls[kept] = ZT_GEN_UNDECIDED;
            for (size_t k = 0; k < ZT_GEN_POINTS; k++) gval[kept][k] = -1;
            good[kept++] = expr_copy(sol);
            any_nongen = true;
            continue;
        }
        Expr* rule = sol->data.function.args[0];
        Expr* val  = rule->data.function.args[1];

        VerifyResult v = verify_candidate(e_orig, var, val);
        if (v == VERIFY_REJECT) continue;

        Expr* keep = expr_copy(sol);
        ZtGenClass cls = ZT_GEN_UNDECIDED;
        int pv[ZT_GEN_POINTS];
        for (size_t k = 0; k < ZT_GEN_POINTS; k++) pv[k] = -1;
        if (v == VERIFY_UNKNOWN) {
            if (!gs_ready) {
                zt_gen_collect(&gs, e_orig, var);
                for (size_t j = 0; j < nc; j++) {
                    Expr* sj = candidates->data.function.args[j];
                    if (head_eq(sj, SYM_List) && sj->data.function.arg_count == 1
                        && head_eq(sj->data.function.args[0], SYM_Rule))
                        zt_gen_collect(&gs, sj->data.function.args[0]
                                            ->data.function.args[1], var);
                }
                zt_gen_build(&gs, dom && dom->type == EXPR_SYMBOL
                                      && dom->data.symbol.name == SYM_Reals);
                gs_ready = true;
            }
            if (gs.n_atoms > 0) {
                cls = gen_classify(&gs, e_orig, var, val, pv);
                if (cls == ZT_GEN_SOME) {
                    /* Try the branch-rechosen form; adopt it only if it is a
                     * solution wherever the candidate is, and somewhere more. */
                    Expr* alt = gen_extract_powers(val);
                    int av[ZT_GEN_POINTS];
                    if (!expr_eq(alt, val)) {
                        ZtGenClass ac = gen_classify(&gs, e_orig, var, alt, av);
                        if (ac == ZT_GEN_ALL || (ac == ZT_GEN_SOME && gen_dominates(av, pv))) {
                            expr_free(keep);
                            keep = mk_list((Expr*[]){ mk_rule(expr_copy(var), alt) }, 1);
                            alt = NULL;
                            cls = ac;
                            memcpy(pv, av, sizeof pv);
                        }
                    }
                    expr_free(alt);
                }
                if (cls == ZT_GEN_NONE) {
                    Expr* res = gen_residual(e_orig, var, val);
                    bool gone = zt_gen_none_confirmed(&gs, res);
                    expr_free(res);
                    if (gone) { expr_free(keep); continue; }
                    cls = ZT_GEN_SOME;   /* valid somewhere after all: keep */
                }
            }
        }

        /* Dedupe against already-kept candidates. */
        bool dup = false;
        for (size_t j = 0; j < kept; j++) {
            if (expr_eq(good[j], keep)) { dup = true; break; }
        }
        if (dup) { expr_free(keep); continue; }

        if (v == VERIFY_UNKNOWN) any_nongen = true;
        gcls[kept] = cls;
        memcpy(gval[kept], pv, sizeof pv);
        good[kept++] = keep;
    }

    /* A REGIONAL candidate adds no solution when another kept candidate is
     * valid on strictly more of the points (a superset of its own) and equals
     * it at each point where it is valid: drop it.  Strictness keeps two
     * candidates that coincide from removing each other. */
    for (size_t j = 0; gs_ready && j < kept; ) {
        bool redundant = false;
        if (gcls[j] == ZT_GEN_SOME) {
            Expr* cj = good[j]->data.function.args[0]->data.function.args[1];
            for (size_t m = 0; m < kept && !redundant; m++) {
                if (m == j || (gcls[m] != ZT_GEN_ALL && gcls[m] != ZT_GEN_SOME)
                    || !gen_dominates(gval[m], gval[j]))
                    continue;
                Expr* cm = good[m]->data.function.args[0]->data.function.args[1];
                Expr* d = eval_and_free(mk_fn2("Plus", expr_copy(cj),
                                               mk_neg(expr_copy(cm))));
                /* judged on at least one point (a candidate kept on the
                 * confirmation points alone has no base point to compare) */
                bool same = true, seen = false;
                for (size_t k = 0; k < ZT_GEN_POINTS && same; k++)
                    if (gval[j][k] == 1) {
                        seen = true;
                        if (zt_gen_zero_at(&gs, k, d) != 1) same = false;
                    }
                expr_free(d);
                redundant = same && seen;
            }
        }
        if (redundant) {
            expr_free(good[j]);
            for (size_t m = j + 1; m < kept; m++) {
                good[m - 1] = good[m];
                gcls[m - 1] = gcls[m];
                memcpy(gval[m - 1], gval[m], sizeof gval[m]);
            }
            kept--;
        } else {
            j++;
        }
    }
    if (gs_ready) zt_gen_free(&gs);
    free(gcls);
    free(gval);

    if (any_nongen) {
        mth_message("Solve", "nongen", "There may be values of the parameters for which some or all solutions are not valid.");
    }

    expr_free(candidates);
    expr_free(e_orig);

    Expr* res_list = mk_list(good, kept);   /* adopts good's contents, not the array */
    free(good);                             /* the container buffer (free(NULL) safe when nc==0) */
    return res_list;
}

/* ------------------------------------------------------------------ *
 *  Builtin entry & init.                                              *
 * ------------------------------------------------------------------ */

Expr* builtin_solve_radicals_equality(Expr* res) {
    if (!res || res->type != EXPR_FUNCTION) return NULL;
    size_t argc = res->data.function.arg_count;
    if (argc < 2 || argc > 3) return NULL;
    Expr* equation = res->data.function.args[0];
    Expr* var      = res->data.function.args[1];
    Expr* dom      = (argc >= 3) ? res->data.function.args[2] : NULL;
    return solverad_solve_radicals_equality(equation, var, dom);
}

void solverad_init(void) {
    /* nesting counters a TimeConstrained unwind must restore */
    tc_register_unwind_counter(&g_isolate_depth);
    symtab_add_builtin("Solve`SolveRadicalsEquality",
                       builtin_solve_radicals_equality);
    SymbolDef* def = symtab_get_def("Solve`SolveRadicalsEquality");
    if (def) def->attributes |= ATTR_PROTECTED;
    symtab_set_docstring("Solve`SolveRadicalsEquality",
        "Solve`SolveRadicalsEquality[lhs == rhs, var]\n"
        "Solve`SolveRadicalsEquality[lhs == rhs, var, dom]\n"
        "\tThe radical-equation specialist used by Solve.  Handles\n"
        "\tequations containing Sqrt and fractional powers x^(p/q),\n"
        "\tincluding multi-base and nested cases such as\n"
        "\tSqrt[x + 1] + Sqrt[x - 1] == 3 and\n"
        "\tSqrt[x + Sqrt[x + Sqrt[x]]] == 2.\n"
        "\n"
        "\tIntroduces fresh generators u_i for each distinct radical\n"
        "\tbase, builds the elimination system, chains Resultant calls\n"
        "\tto reduce to a polynomial in var, and verifies each candidate\n"
        "\tby back-substitution into the original equation.  Candidates\n"
        "\tthat depend on free parameters and cannot be verified\n"
        "\tsymbolically trigger Solve::nongen.\n"
        "\n"
        "\tReturns NULL (i.e. leaves the call unevaluated) when the\n"
        "\tequation has no radical atom in var; the polynomial\n"
        "\tspecialist is the correct dispatch in that case.");
}
