/*
 * reduce.c
 *
 * `Reduce` -- front-end and dispatch skeleton (docs/notes/REDUCE_PLAN.md, Phase 0).
 *
 * Mirrors builtin_solve's argument handling: positional `expr [, vars [, dom]]`,
 * a Solve::ivar-style bad-variable diagnostic, and a True/False short-circuit.
 * The input logical combination is normalised into the internal DNF layer
 * (reduce_form.h); Phase 0 returns True/False when the statement decides and
 * leaves everything else unevaluated (NULL).  The per-domain solving engines
 * (equational, sign-diagram, Fourier-Motzkin, CAD, integer, quantifier) are
 * wired on top of this skeleton in later phases.
 */
#include "reduce.h"
#include "solve_canon.h"   /* Element conditions as the domain */
#include "solve_surd.h"    /* Surd[g, n]: the real root under an Exists */
#include "stack_guard.h"
#include "reduce_form.h"
#include "reduce_opts.h"
#include "reduce_eq.h"
#include "reduce_univar.h"
#include "reduce_fm.h"
#include "reduce_int.h"
#include "reduce_sys.h"
#include "reduce_cad.h"
#include "reduce_sos.h"
#include "reduce_realfn.h"
#include "reduce_realdiag.h"
#include "reduce_qe.h"
#include "reduce_zerodim.h"
#include "reduce_companions.h"
#include "reduce_trigregion.h"
#include "reduce_cxbool.h"

#include <stdio.h>
#include <stdlib.h>
#include <stdint.h>
#include <string.h>
#include <math.h>        /* floor, ceil, HUGE_VAL: integer enumeration bounds */

#include "attr.h"
#include "expr.h"
#include "eval.h"
#include "message.h"   /* mth_msg_ifun_suppress_push/pop: silence Solve::ifun inside Reduce */
#include "print.h"
#include "symtab.h"
#include "sym_names.h"
#include "numeric.h"         /* numeric_machine_value, expr_is_numeric_quantity */
#include "simp_internal.h"   /* is_real_constant_symbol: exclude Pi/E/... from inferred vars */
#include "modular.h"   /* mth_scratch_symbol */
#include "common.h"   /* comparison_chains_call */

/* ------------------------------------------------------------------ *
 *  Small helpers                                                      *
 * ------------------------------------------------------------------ */

static bool is_sym(const Expr* e, const char* name) {
    return e && e->type == EXPR_SYMBOL && e->data.symbol.name == name;
}

static bool is_head(const Expr* e, const char* name) {
    return e && e->type == EXPR_FUNCTION
        && e->data.function.head->type == EXPR_SYMBOL
        && e->data.function.head->data.symbol.name == name;
}

/* True iff `var` occurs anywhere in `e` (interned-name pointer compare). */
static bool reduce_contains_var(const Expr* e, const Expr* var) {
    if (!e || !var || var->type != EXPR_SYMBOL) return false;
    if (e->type == EXPR_SYMBOL) return e->data.symbol.name == var->data.symbol.name;
    if (e->type == EXPR_FUNCTION) {
        if (reduce_contains_var(e->data.function.head, var)) return true;
        for (size_t i = 0; i < e->data.function.arg_count; i++)
            if (reduce_contains_var(e->data.function.args[i], var)) return true;
    }
    return false;
}

/* A real numeric constant: an integer, Rational or machine/MPFR real. */
static bool reduce_real_number(const Expr* e) {
    return e->type == EXPR_INTEGER || e->type == EXPR_BIGINT || e->type == EXPR_REAL ||
           (e->type == EXPR_FUNCTION && e->data.function.head->type == EXPR_SYMBOL &&
            e->data.function.head->data.symbol.name == SYM_Rational);
}

/* Is e of the form c var + d with real numeric c != 0, d (so an ordering
 * relation on it pins var real)? */
static bool reduce_real_linear_in(const Expr* e, const Expr* var) {
    if (expr_eq((Expr*)e, (Expr*)var)) return true;
    if (e->type != EXPR_FUNCTION || e->data.function.head->type != EXPR_SYMBOL) return false;
    const char* h = e->data.function.head->data.symbol.name;
    size_t n = e->data.function.arg_count;
    if (h == SYM_Times && n == 2)
        return reduce_real_number(e->data.function.args[0]) &&
               expr_eq(e->data.function.args[1], (Expr*)var);
    if (h == SYM_Plus) {
        bool has_var = false;
        for (size_t i = 0; i < n; i++) {
            const Expr* t = e->data.function.args[i];
            if (reduce_real_number(t)) continue;
            if (has_var || !reduce_real_linear_in(t, var)) return false;
            has_var = true;
        }
        return has_var;
    }
    return false;
}

/* True iff `e` contains a Log[g(var)] or an exponential b^g(var) (var-free
 * base b, so Exp = E^g and general a^t) somewhere.  This is exactly the
 * Log/Exp surface this feature targets; it deliberately excludes forward-trig
 * (Sin/Cos/...) and inverse-trig, which solveinv_looks_invertible also matches
 * but which the Reals sign-diagram engines already own. */
static bool reduce_has_log_or_exp(const Expr* e, const Expr* var) {
    if (!e || e->type != EXPR_FUNCTION) return false;
    const Expr* h = e->data.function.head;
    if (h && h->type == EXPR_SYMBOL) {
        const char* hn = h->data.symbol.name;
        if (hn == SYM_Log && e->data.function.arg_count == 1
            && reduce_contains_var(e->data.function.args[0], var)) return true;
        if (hn == SYM_Power && e->data.function.arg_count == 2) {
            const Expr* base = e->data.function.args[0];
            const Expr* exp_ = e->data.function.args[1];
            if (!reduce_contains_var(base, var) && reduce_contains_var(exp_, var))
                return true;   /* b^g(var): Exp (base E) or a general base */
        }
    }
    for (size_t i = 0; i < e->data.function.arg_count; i++)
        if (reduce_has_log_or_exp(e->data.function.args[i], var)) return true;
    return false;
}

/* True iff the residual `resid` (lhs - rhs) is a genuine Log/Exp transcendental
 * in `var`: it carries a Log[g(var)] or exponential b^g(var) AND is not a
 * positive-integer-degree polynomial in `var`.  The degree test excludes mixed
 * forms such as t^2 + E^t (no closed form) and, together with the Log/Exp
 * restriction, keeps ordinary polynomials -- which have neither a Log/Exp head
 * nor a zero degree -- on the polynomial engine (preserving, e.g., the
 * leading-coefficient case split of Reduce[a x^2 + b x + c == 0, x]). */
static bool reduce_is_transcendental_resid(const Expr* resid, const Expr* var) {
    if (!reduce_has_log_or_exp(resid, var)) return false;
    Expr* e = eval_and_free(expr_new_function(expr_new_symbol(SYM_Exponent),
        (Expr*[]){ expr_copy((Expr*)resid), expr_copy((Expr*)var) }, 2));
    bool poly_pos_deg = (e->type == EXPR_INTEGER && e->data.integer >= 1);
    expr_free(e);
    return !poly_pos_deg;
}

static bool is_hyp_head(const char* hn) {
    return hn == SYM_Sinh || hn == SYM_Cosh || hn == SYM_Tanh
        || hn == SYM_Coth || hn == SYM_Sech || hn == SYM_Csch;
}
static bool is_circular_trig_head(const char* hn) {
    return hn == SYM_Sin || hn == SYM_Cos || hn == SYM_Tan
        || hn == SYM_Cot || hn == SYM_Sec || hn == SYM_Csc;
}
static bool is_trighyp_head(const char* hn) {
    return is_circular_trig_head(hn) || is_hyp_head(hn);
}

/* Count trig/hyperbolic heads applied to a var-bearing argument. */
static int reduce_count_trig_over_var(const Expr* e, const Expr* var) {
    if (!e || e->type != EXPR_FUNCTION) return 0;
    int n = 0;
    const Expr* h = e->data.function.head;
    if (h && h->type == EXPR_SYMBOL && e->data.function.arg_count == 1
        && is_trighyp_head(h->data.symbol.name)
        && reduce_contains_var(e->data.function.args[0], var)) n = 1;
    for (size_t i = 0; i < e->data.function.arg_count; i++)
        n += reduce_count_trig_over_var(e->data.function.args[i], var);
    return n;
}

/* True iff `e` carries a hyperbolic head over `var` anywhere. */
static bool reduce_has_hyp_over_var(const Expr* e, const Expr* var) {
    if (!e || e->type != EXPR_FUNCTION) return false;
    const Expr* h = e->data.function.head;
    if (h && h->type == EXPR_SYMBOL && e->data.function.arg_count == 1
        && is_hyp_head(h->data.symbol.name)
        && reduce_contains_var(e->data.function.args[0], var)) return true;
    for (size_t i = 0; i < e->data.function.arg_count; i++)
        if (reduce_has_hyp_over_var(e->data.function.args[i], var)) return true;
    return false;
}

/* True iff `e` carries a circular-trig head (Sin/Cos/Tan/Cot/Sec/Csc) over
 * `var` anywhere.  Mirrors reduce_has_hyp_over_var. */
static bool reduce_has_circular_trig_over_var(const Expr* e, const Expr* var) {
    if (!e || e->type != EXPR_FUNCTION) return false;
    const Expr* h = e->data.function.head;
    if (h && h->type == EXPR_SYMBOL && e->data.function.arg_count == 1
        && is_circular_trig_head(h->data.symbol.name)
        && reduce_contains_var(e->data.function.args[0], var)) return true;
    for (size_t i = 0; i < e->data.function.arg_count; i++)
        if (reduce_has_circular_trig_over_var(e->data.function.args[i], var)) return true;
    return false;
}

/* True iff `e` is a genuine TWO-argument trig/hyperbolic pair over `var`:
 * at least two trig/hyperbolic heads over the variable, which the argument-pair
 * reducer (solvetrigpair.c) targets and the single-peel isolator declines. */
static bool reduce_has_trig_pair(const Expr* e, const Expr* var) {
    return reduce_count_trig_over_var(e, var) >= 2;
}

static bool reduce_resid_degree_zero(const Expr* resid, const Expr* var) {
    Expr* e = eval_and_free(expr_new_function(expr_new_symbol(SYM_Exponent),
        (Expr*[]){ expr_copy((Expr*)resid), expr_copy((Expr*)var) }, 2));
    bool poly_pos_deg = (e->type == EXPR_INTEGER && e->data.integer >= 1);
    expr_free(e);
    return !poly_pos_deg;
}

/* True iff the residual is a genuine two-argument trig/hyperbolic pair in `var`
 * (not a positive-degree polynomial).  Mirrors reduce_is_transcendental_resid. */
static bool reduce_is_trig_resid(const Expr* resid, const Expr* var) {
    return reduce_has_trig_pair(resid, var) && reduce_resid_degree_zero(resid, var);
}

/* True iff the residual is a single hyperbolic equation in `var` (the Reals
 * sign-diagram mishandles these, e.g. Reduce[Sinh[y]==0,y,Reals] wrongly
 * returns True), so it is pre-empted to Solve over Reals only. */
static bool reduce_is_hyp_resid(const Expr* resid, const Expr* var) {
    return reduce_has_hyp_over_var(resid, var) && reduce_resid_degree_zero(resid, var);
}

/* True iff the residual is a single circular-trig equation in `var` (e.g.
 * Sin[x]==1/2, Cos[2x]==0, Tan[x]==1): a circular-trig head over the variable
 * and NOT a positive-degree polynomial.  Like the hyperbolics, every domain
 * mishandled these before routing to Solve: the Complexes polynomial engine
 * merely echoes `poly == 0`, and the Reals sign diagram is unsound
 * (Reduce[Sin[x]==1/2,x,Reals] wrongly -> False; Reduce[Sin[x]==0,x,Reals]
 * wrongly -> True).  Solve inverts the kernel into its complete periodic
 * family, which reduce_eq_transcendental renders as a logical formula. */
static bool reduce_is_circular_trig_resid(const Expr* resid, const Expr* var) {
    return reduce_has_circular_trig_over_var(resid, var)
        && reduce_resid_degree_zero(resid, var);
}

/* True iff `e` carries a Log[g(var)] somewhere. */
static bool reduce_has_log(const Expr* e, const Expr* var) {
    if (!e || e->type != EXPR_FUNCTION) return false;
    const Expr* h = e->data.function.head;
    if (h && h->type == EXPR_SYMBOL && h->data.symbol.name == SYM_Log
        && e->data.function.arg_count == 1
        && reduce_contains_var(e->data.function.args[0], var)) return true;
    for (size_t i = 0; i < e->data.function.arg_count; i++)
        if (reduce_has_log(e->data.function.args[i], var)) return true;
    return false;
}

/* True iff `resid` is a pure exponential equation over `var` (an exponential
 * b^g(var) but NO Log over var).  The Reals sign-diagram mishandles these
 * (Reduce[Exp[y]==3,y,Reals] wrongly returns False), so they are pre-empted to
 * Solve.  Log is excluded because it keeps its sign-diagram-first handling for
 * real identities such as Log[x^2]==2 Log[-x] -> x < 0. */
static bool reduce_is_pure_exp_resid(const Expr* resid, const Expr* var) {
    return reduce_is_transcendental_resid(resid, var) && !reduce_has_log(resid, var);
}

/* True iff `e` applies a principal-branch inverse to `var`: Log, a radical
 * g^(p/q), an inverse trig or hyperbolic function, or ProductLog.  Such a
 * residual is never a polynomial in var, and its complete solution set over
 * the Complexes is Solve's: each inverse is single-valued, and Solve keeps a
 * candidate only when the right side lies in the inverse's range (the strip
 * -Pi < Im <= Pi for Log, Re > 0 or the boundary for Sqrt, ...). */
static bool reduce_has_inverse_head(const Expr* e, const Expr* var) {
    if (!e || e->type != EXPR_FUNCTION) return false;
    const Expr* h = e->data.function.head;
    size_t n = e->data.function.arg_count;
    if (h && h->type == EXPR_SYMBOL && n >= 1 && reduce_contains_var(e, var)) {
        const char* hn = h->data.symbol.name;
        if (((hn == SYM_Log || hn == SYM_ProductLog) && n <= 2)
            || (n == 1 && (hn == SYM_ArcSin || hn == SYM_ArcCos || hn == SYM_ArcTan
            || hn == SYM_ArcCot || hn == SYM_ArcSec || hn == SYM_ArcCsc
            || hn == SYM_ArcSinh || hn == SYM_ArcCosh || hn == SYM_ArcTanh
            || hn == SYM_ArcCoth || hn == SYM_ArcSech || hn == SYM_ArcCsch)))
            return true;
        if (hn == SYM_Power && n == 2 && is_head(e->data.function.args[1], SYM_Rational)
            && reduce_contains_var(e->data.function.args[0], var))
            return true;
    }
    for (size_t i = 0; i < n; i++)
        if (reduce_has_inverse_head(e->data.function.args[i], var)) return true;
    return false;
}

/* True iff `e` holds an explicit non-real number: the symbol I or a Complex[...]. */
static bool reduce_has_complex_number(const Expr* e) {
    if (!e) return false;
    if (e->type == EXPR_SYMBOL) return e->data.symbol.name == SYM_I;
    if (e->type != EXPR_FUNCTION) return false;
    if (is_head(e, SYM_Complex)) return true;
    for (size_t i = 0; i < e->data.function.arg_count; i++)
        if (reduce_has_complex_number(e->data.function.args[i])) return true;
    return false;
}

/* True iff `e` contains a call with head `h`. */
static bool reduce_mentions_head(const Expr* e, const char* h) {
    if (!e || e->type != EXPR_FUNCTION) return false;
    if (is_head(e, h)) return true;
    for (size_t i = 0; i < e->data.function.arg_count; i++)
        if (reduce_mentions_head(e->data.function.args[i], h)) return true;
    return false;
}

/* `ComplexExpand[part[d]]` with every symbol real (the Reals reading), or
 * NULL when that does not come out real (a Re, Im or I survives). Owned. */
static Expr* reduce_real_part_of(const char* part, const Expr* d) {
    Expr* in = expr_new_function(expr_new_symbol(part), (Expr*[]){ expr_copy((Expr*)d) }, 1);
    Expr* r = eval_and_free(expr_new_function(expr_new_symbol(SYM_ComplexExpand), &in, 1));
    if (reduce_has_complex_number(r) || reduce_mentions_head(r, SYM_Re) || reduce_mentions_head(r, SYM_Im)) {
        expr_free(r);
        return NULL;
    }
    return r;
}

/* Over the Reals an ordering inequality holds only where both sides are real,
 * so `l > r` between possibly non-real quantities means Im[l - r] == 0 &&
 * Re[l - r] > 0 (likewise <, <=, >=). The sign-diagram engines assume a
 * real-valued function: they sampled E^(I x) at x = 0, saw 1 > 0 and no real
 * root, and returned True for Reduce[E^(I x) > 0, x, Reals] (the answer is
 * x == 2 Pi C[1]) -- which in turn made Refine take E^((2 I) n Pi) > 0 and
 * Arg[E^(I x)] = 0 for every real x. Rebuilds `e` with each such atom split.
 * Sets *had when one was found; returns NULL (decline) when an atom with a
 * visibly complex side cannot be split (an Inequality chain, or a part that
 * ComplexExpand leaves non-real). Owned. */
static Expr* reduce_split_complex_ineqs(const Expr* e, bool* had) {
    if (!e || e->type != EXPR_FUNCTION) return expr_copy((Expr*)e);
    MTH_STACK_CHECK();   /* allocates before it descends: the shared depth guard */
    const Expr* h = e->data.function.head;
    size_t n = e->data.function.arg_count;
    const char* hn = (h->type == EXPR_SYMBOL) ? h->data.symbol.name : NULL;
    bool ord = (hn == SYM_Less || hn == SYM_LessEqual || hn == SYM_Greater || hn == SYM_GreaterEqual);
    if ((ord && n == 2) || hn == SYM_Inequality) {
        bool cx = false;
        for (size_t i = 0; i < n; i++)
            if (reduce_has_complex_number(e->data.function.args[i])) { cx = true; break; }
        if (!cx) return expr_copy((Expr*)e);
        *had = true;
        if (!ord) return NULL;
        Expr* d = eval_and_free(expr_new_function(expr_new_symbol(SYM_Plus),
            (Expr*[]){ expr_copy(e->data.function.args[0]),
                       expr_new_function(expr_new_symbol(SYM_Times),
                           (Expr*[]){ expr_new_integer(-1), expr_copy(e->data.function.args[1]) }, 2) }, 2));
        Expr* re = reduce_real_part_of(SYM_Re, d);
        Expr* im = reduce_real_part_of(SYM_Im, d);
        expr_free(d);
        if (!re || !im) { expr_free(re); expr_free(im); return NULL; }
        Expr* im_eq = expr_new_function(expr_new_symbol(SYM_Equal), (Expr*[]){ im, expr_new_integer(0) }, 2);
        Expr* re_rel = expr_new_function(expr_new_symbol(hn), (Expr*[]){ re, expr_new_integer(0) }, 2);
        return expr_new_function(expr_new_symbol(SYM_And), (Expr*[]){ im_eq, re_rel }, 2);
    }
    Expr** args = (Expr**)malloc((n ? n : 1) * sizeof(Expr*));
    if (!args) return NULL;
    for (size_t i = 0; i < n; i++) {
        args[i] = reduce_split_complex_ineqs(e->data.function.args[i], had);
        if (!args[i]) {
            for (size_t j = 0; j < i; j++) expr_free(args[j]);
            free(args);
            return NULL;
        }
    }
    Expr* out = expr_new_function(expr_copy((Expr*)h), args, n);
    free(args);
    return out;
}

/* Residual lhs - rhs of an Equal[lhs, rhs] atom (owned, evaluated). */
static Expr* reduce_eq_atom_resid(const Expr* eqatom) {
    return eval_and_free(expr_new_function(expr_new_symbol(SYM_Plus),
        (Expr*[]){ expr_copy(eqatom->data.function.args[0]),
                   expr_new_function(expr_new_symbol(SYM_Times),
                       (Expr*[]){ expr_new_integer(-1),
                           expr_copy(eqatom->data.function.args[1]) }, 2) }, 2));
}

/* True iff `atom` is Equal[l, r] whose residual is a single circular-trig or
 * hyperbolic equation over `var` -- the periodic kernels the sign diagram
 * cannot represent inside a bounding region. */
static bool reduce_is_periodic_eq(const Expr* atom, const Expr* var) {
    if (!is_head(atom, SYM_Equal) || atom->data.function.arg_count != 2) return false;
    Expr* resid = reduce_eq_atom_resid(atom);
    bool ok = reduce_is_circular_trig_resid(resid, var)
           || reduce_is_hyp_resid(resid, var);
    expr_free(resid);
    return ok;
}

/* True iff `atom` is an inequality relation (`<`, `<=`, `>`, `>=`, Inequality)
 * that mentions `var`. */
static bool reduce_is_ineq_over_var(const Expr* atom, const Expr* var) {
    if (!atom || atom->type != EXPR_FUNCTION
        || atom->data.function.head->type != EXPR_SYMBOL) return false;
    const char* hn = atom->data.function.head->data.symbol.name;
    bool is_ineq = (hn == SYM_Less || hn == SYM_LessEqual
                 || hn == SYM_Greater || hn == SYM_GreaterEqual
                 || hn == SYM_Inequality);
    return is_ineq && reduce_contains_var(atom, var);
}

/* True iff `atom` is a relation free of `var`: a side condition on the
 * parameters (the `a > 0` of Cos[x] == a && 0 < x < Pi && a > 0), which the
 * periodic-region enumerator carries into every member's parameter condition. */
static bool reduce_is_param_relation(const Expr* atom, const Expr* var) {
    if (!atom || atom->type != EXPR_FUNCTION
        || atom->data.function.head->type != EXPR_SYMBOL) return false;
    const char* hn = atom->data.function.head->data.symbol.name;
    bool is_rel = (hn == SYM_Less || hn == SYM_LessEqual || hn == SYM_Greater
                || hn == SYM_GreaterEqual || hn == SYM_Inequality
                || hn == SYM_Equal || hn == SYM_Unequal);
    return is_rel && !reduce_contains_var(atom, var);
}

/* True iff `atom` is `lhs != rhs` over `var` with no trig/hyperbolic head over
 * var: a point excluded from the region (Sin[x^2] == 0 && 0 <= x <= 5 &&
 * x != Sqrt[Pi]).  The periodic-region enumerator re-checks every member
 * against the whole statement, and Reduce splits the region around it. */
static bool reduce_is_plain_uneq_over_var(const Expr* atom, const Expr* var) {
    return is_head(atom, SYM_Unequal) && atom->data.function.arg_count == 2
        && reduce_contains_var(atom, var)
        && reduce_count_trig_over_var(atom, var) == 0;
}

/* Recognise `And[<one periodic equation over var>, <inequalities over var>…]`.
 * On success sets *peq_out to the (borrowed) periodic-equation atom and returns
 * a NEW `And` of the remaining constraint atoms (owned; a lone atom is returned
 * bare).  Returns NULL when the shape does not match. */
static Expr* reduce_periodic_conj_split(const Expr* conj, const Expr* var,
                                        const Expr** peq_out) {
    if (!is_head(conj, SYM_And) || conj->data.function.arg_count < 2) return NULL;
    size_t n = conj->data.function.arg_count;
    const Expr* peq = NULL;
    for (size_t i = 0; i < n; i++) {
        const Expr* a = conj->data.function.args[i];
        if (reduce_is_periodic_eq(a, var)) {
            if (peq) return NULL;               /* more than one periodic eq */
            peq = a;
        } else if (!reduce_is_ineq_over_var(a, var)
                   && !reduce_is_param_relation(a, var)
                   && !reduce_is_plain_uneq_over_var(a, var)) {
            return NULL;                        /* an atom we do not handle */
        }
    }
    if (!peq) return NULL;
    Expr** rest = (Expr**)malloc(n * sizeof(Expr*));
    size_t nr = 0;
    for (size_t i = 0; i < n; i++)
        if (conj->data.function.args[i] != peq)
            rest[nr++] = expr_copy(conj->data.function.args[i]);
    Expr* region = (nr == 1) ? rest[0]
                 : expr_new_function(expr_new_symbol(SYM_And), rest, nr);
    free(rest);
    *peq_out = peq;
    return region;
}

bool reduce_is_periodic_region_conj(const Expr* conj, const Expr* var) {
    if (!var || var->type != EXPR_SYMBOL) return false;
    const Expr* peq = NULL;
    Expr* region = reduce_periodic_conj_split(conj, var, &peq);
    if (!region) return false;
    expr_free(region);
    return true;
}

/* True iff `atom` is an inequality (`<`, `<=`, `>`, `>=`, `!=`, Inequality) with
 * a trig/hyperbolic head over `var`. */
static bool reduce_atom_is_trig_ineq(const Expr* atom, const Expr* var) {
    if (!atom || atom->type != EXPR_FUNCTION
        || atom->data.function.head->type != EXPR_SYMBOL) return false;
    const char* hn = atom->data.function.head->data.symbol.name;
    bool is_ineq = (hn == SYM_Less || hn == SYM_LessEqual || hn == SYM_Greater
                 || hn == SYM_GreaterEqual || hn == SYM_Unequal
                 || hn == SYM_Inequality);
    return is_ineq && reduce_count_trig_over_var(atom, var) >= 1;
}

/* True iff `conj` is an `And` with at least one trig/hyperbolic inequality atom
 * over `var` -- the shape the bounded-region cell engine targets. */
static bool reduce_has_trig_ineq_conj(const Expr* conj, const Expr* var) {
    if (!is_head(conj, SYM_And)) return false;
    for (size_t i = 0; i < conj->data.function.arg_count; i++)
        if (reduce_atom_is_trig_ineq(conj->data.function.args[i], var)) return true;
    return false;
}

/* ------------------------------------------------------------------ *
 *  Option parsing (mirrors solve.c's peeler)                          *
 * ------------------------------------------------------------------ */

/* Recognised Reduce option-name symbols (see Options[Reduce]). */
static bool is_reduce_option_name(const char* s) {
    return s == SYM_Backsubstitution
        || s == SYM_Cubics
        || s == SYM_GeneratedParameters
        || s == SYM_Method
        || s == SYM_Modulus
        || s == SYM_Quartics
        || s == SYM_WorkingPrecision;
}

/* True iff `e` is Rule[opt,_] / RuleDelayed[opt,_] for a recognised name. */
static bool reduce_is_option_arg(const Expr* e) {
    if (!e || e->type != EXPR_FUNCTION) return false;
    if (e->data.function.head->type != EXPR_SYMBOL) return false;
    const char* h = e->data.function.head->data.symbol.name;
    if (h != SYM_Rule && h != SYM_RuleDelayed) return false;
    if (e->data.function.arg_count != 2) return false;
    const Expr* lhs = e->data.function.args[0];
    if (lhs->type != EXPR_SYMBOL) return false;
    return is_reduce_option_name(lhs->data.symbol.name);
}

/* Apply one option rule to `opts`.  Values borrowed from `res`. */
static void reduce_apply_option(const Expr* rule, ReduceOpts* opts) {
    const Expr* lhs = rule->data.function.args[0];
    const Expr* rhs = rule->data.function.args[1];
    const char* name = lhs->data.symbol.name;
    if (name == SYM_Cubics)   { opts->poly.cubics_radical   = is_sym(rhs, SYM_True); return; }
    if (name == SYM_Quartics) { opts->poly.quartics_radical = is_sym(rhs, SYM_True); return; }
    if (name == SYM_GeneratedParameters) {
        if (rhs && rhs->type == EXPR_SYMBOL) opts->param_head = rhs->data.symbol.name;
        return;
    }
    if (name == SYM_Modulus) {
        /* Any non-zero value routes to the modular pre-pass; 0 (the default)
         * stays characteristic 0.  A symbolic or out-of-range modulus makes
         * the pre-pass decline, so Reduce stays unevaluated rather than
         * silently solving over the complexes. */
        bool zero_int = (rhs && rhs->type == EXPR_INTEGER && rhs->data.integer == 0);
        if (rhs && !zero_int) opts->modulus = (Expr*)rhs;
        return;
    }
    if (name == SYM_Backsubstitution) { opts->backsub = is_sym(rhs, SYM_True); return; }
    if (name == SYM_WorkingPrecision) { opts->working_precision = (Expr*)rhs; return; }
    if (name == SYM_Method)           { opts->method = (Expr*)rhs; return; }
}

/* Warn once per distinct form about an unrecognised trailing option. */
static void warn_reduce_bad_option(const Expr* res, const Expr* opt) {
    static uint64_t last_warned_hash = 0;
    uint64_t h = expr_hash((Expr*)res);
    if (h == last_warned_hash) return;
    last_warned_hash = h;
    const Expr* lhs = (opt && opt->type == EXPR_FUNCTION
                       && opt->data.function.arg_count == 2)
        ? opt->data.function.args[0] : NULL;
    const char* name = (lhs && lhs->type == EXPR_SYMBOL)
        ? lhs->data.symbol.name : "?";
    mth_message("Reduce", "optx", "Unknown option %s in Reduce.", name);
}

/* Warn once per distinct form that the variable spec is invalid.  Mirrors
 * solve.c's warn_ivar, with the Reduce::ivar tag. */
static void warn_reduce_ivar(const Expr* vars) {
    static uint64_t last_warned_hash = 0;
    if (!vars) return;
    uint64_t h = expr_hash(vars);
    if (h == last_warned_hash) return;
    last_warned_hash = h;
    char* shown = expr_to_string((Expr*)vars);
    mth_message("Reduce", "ivar", "%s is not a valid variable.", shown ? shown : "?");
    free(shown);
}

/* Phase 0 accepts a single symbol or a non-empty List of symbols.  (Compound
 * generalised variables, as Solve allows, are a later refinement.) */
static bool reduce_valid_vars(const Expr* vars) {
    if (!vars) return false;
    if (vars->type == EXPR_SYMBOL) return true;
    if (vars->type == EXPR_FUNCTION
        && vars->data.function.head->type == EXPR_SYMBOL
        && vars->data.function.head->data.symbol.name == SYM_List) {
        if (vars->data.function.arg_count == 0) return false;
        for (size_t i = 0; i < vars->data.function.arg_count; i++)
            if (vars->data.function.args[i]->type != EXPR_SYMBOL) return false;
        return true;
    }
    return false;
}

/* Flatten `vars` (symbol or List of symbols) into a borrowed pointer array. */
static Expr** collect_vars(Expr* vars, int* nv_out) {
    if (vars->type == EXPR_SYMBOL) {
        Expr** v = malloc(sizeof(Expr*));
        v[0] = vars;
        *nv_out = 1;
        return v;
    }
    int nv = (int)vars->data.function.arg_count;
    Expr** v = malloc((size_t)nv * sizeof(Expr*));
    for (int i = 0; i < nv; i++) v[i] = vars->data.function.args[i];
    *nv_out = nv;
    return v;
}

/* ------------------------------------------------------------------ *
 *  M1: domain detection + free-variable inference                     *
 *                                                                     *
 *  Reduce[expr], Reduce[expr, dom] and Reduce[expr, vars, dom] all    *
 *  behave as in Mathematica: when the variable list is omitted the    *
 *  free variables of `expr` are inferred, and a domain symbol in the  *
 *  last positional slot is recognised as the domain (not a variable). *
 * ------------------------------------------------------------------ */

/* A domain symbol may legitimately occupy the last positional slot.
 * Reals/Complexes/Integers/Rationals drive the per-domain engines; Booleans and
 * Primes are protected symbols that can never be a user variable, so matching
 * them here only prevents the misparse -- they then decline through the normal
 * path exactly as the 3-arg form does. */
static bool reduce_is_domain_symbol(const Expr* e) {
    if (!e || e->type != EXPR_SYMBOL) return false;
    const char* n = e->data.symbol.name;
    return n == SYM_Reals || n == SYM_Complexes || n == SYM_Integers
        || n == SYM_Rationals || n == SYM_Booleans || n == SYM_Primes;
}

/* True for a symbol that must never be collected as a solve variable: a named
 * numeric constant (Pi, E, EulerGamma, Degree, ...), a domain symbol, or a
 * reserved literal.  Mirrors the exclusion Mathematica applies when inferring
 * the variables of a statement. */
static bool reduce_excluded_var_sym(const char* n) {
    return is_real_constant_symbol(n)
        || n == SYM_Reals || n == SYM_Complexes || n == SYM_Integers
        || n == SYM_Rationals || n == SYM_Booleans || n == SYM_Primes
        || n == SYM_I || n == SYM_Infinity || n == SYM_ComplexInfinity
        || n == SYM_Indeterminate || n == SYM_True || n == SYM_False;
}

/* DFS: append owned copies of the distinct solve-variable symbol leaves of `e`.
 * Descends into function arguments only -- a call head (Plus, Sin, ...) is
 * structural, never a variable.  Models refine.c's collect_bare_vars. */
static void reduce_collect_free_vars(const Expr* e, Expr*** arr, int* n, int* cap) {
    if (!e) return;
    if (e->type == EXPR_SYMBOL) {
        const char* nm = e->data.symbol.name;
        if (reduce_excluded_var_sym(nm)) return;
        for (int i = 0; i < *n; i++)
            if ((*arr)[i]->data.symbol.name == nm) return;   /* dup (interned ptr) */
        if (*n == *cap) {
            *cap = *cap ? *cap * 2 : 8;
            *arr = (Expr**)realloc(*arr, (size_t)*cap * sizeof(Expr*));
        }
        (*arr)[(*n)++] = expr_copy((Expr*)e);
        return;
    }
    if (e->type == EXPR_FUNCTION)
        for (size_t i = 0; i < e->data.function.arg_count; i++)
            reduce_collect_free_vars(e->data.function.args[i], arr, n, cap);
}

/* Build an owned List[...] of the inferred solve variables of `expr`, sorted
 * alphabetically for a deterministic order that matches the explicit var-list
 * form.  Returns an empty List when `expr` has no free variable (a constant
 * statement -- the caller's True/False short-circuit then decides it). */
static Expr* reduce_infer_var_list(const Expr* expr) {
    Expr** arr = NULL;
    int n = 0, cap = 0;
    reduce_collect_free_vars(expr, &arr, &n, &cap);
    for (int i = 1; i < n; i++) {   /* insertion sort by symbol name */
        Expr* key = arr[i];
        int j = i - 1;
        while (j >= 0 && strcmp(arr[j]->data.symbol.name, key->data.symbol.name) > 0) {
            arr[j + 1] = arr[j];
            j--;
        }
        arr[j + 1] = key;
    }
    Expr* list = expr_new_function(expr_new_symbol(SYM_List), arr, (size_t)n);
    free(arr);   /* expr_new_function copied the array and adopted the elements */
    return list;
}

/* ------------------------------------------------------------------ *
 *  builtin                                                            *
 * ------------------------------------------------------------------ */

/* ------------------------------------------------------------------ *
 *  Inequalities over the default (complex) domain                     *
 *                                                                     *
 *  With no domain, Reduce assumes that the quantities appearing       *
 *  ALGEBRAICALLY in inequalities are real and everything else is      *
 *  complex.  A variable that occurs algebraically (through Plus,      *
 *  Times and numeric powers) in some inequality is a real variable;   *
 *  a variable that occurs in inequalities only inside a non-algebraic *
 *  subterm -- 3^x, E^x, Sin[x], Abs[x], Log[x] -- stays complex, and  *
 *  that subterm is the real quantity.  So Reduce[3^(x + 2) > 3^x]     *
 *  constrains the reals 3^x and 3^(x + 2), not x: the inequality is   *
 *  false at x = I Pi/Log[3], where it reads -9 > -1, and the answer   *
 *  is not True but 3^x < 3^(2 + x) (the reference writes it           *
 *  Element[3^x, Reals] && 3^(2 + x) > 3^x).  A real quantity the      *
 *  answer does not constrain is stated real: Reduce[x^2 > -1] is      *
 *  Element[x, Reals], Reduce[E^x + 1 > E^x] is Element[E^x, Reals].   *
 *                                                                     *
 *  reduce_cx_ineq substitutes a fresh real symbol for each such       *
 *  subterm, reduces over the Reals and substitutes back.  The subterms *
 *  are treated as independent reals, which is what the reference does *
 *  (Reduce[E^x > E^(x - 1)] keeps both).  It applies only when every  *
 *  occurrence of a complex variable lies inside such a subterm of an  *
 *  inequality; a complex variable that also occurs in an equation     *
 *  takes the ordinary path.                                           *
 * ------------------------------------------------------------------ */

static bool cx_is_ineq(const Expr* e) {
    return is_head(e, SYM_Less) || is_head(e, SYM_LessEqual) || is_head(e, SYM_Greater) ||
           is_head(e, SYM_GreaterEqual) || is_head(e, SYM_Inequality);
}

/* A numeric power exponent keeps its base algebraic: x^2, Sqrt[x], x^(-1/3). */
static bool cx_numeric_exponent(const Expr* e) {
    return reduce_real_number(e);
}

/* Does any of the vars occur in `e`? */
static bool cx_has_any(const Expr* e, Expr** v, int nv) {
    for (int i = 0; i < nv; i++) if (reduce_contains_var(e, v[i])) return true;
    return false;
}

/* Mark (in alg[]) the vars that occur algebraically in the term `e`. */
static void cx_mark_algebraic(const Expr* e, Expr** v, int nv, bool* alg) {
    if (e->type == EXPR_SYMBOL) {
        for (int i = 0; i < nv; i++)
            if (v[i]->data.symbol.name == e->data.symbol.name) alg[i] = true;
        return;
    }
    if (is_head(e, SYM_Plus) || is_head(e, SYM_Times)) {
        for (size_t i = 0; i < e->data.function.arg_count; i++)
            cx_mark_algebraic(e->data.function.args[i], v, nv, alg);
    } else if (is_head(e, SYM_Power) && e->data.function.arg_count == 2 &&
               cx_numeric_exponent(e->data.function.args[1])) {
        cx_mark_algebraic(e->data.function.args[0], v, nv, alg);
    }
}

/* Walk the logical structure of the statement and mark the vars that occur
 * algebraically on a side of some inequality. */
static void cx_scan(const Expr* e, Expr** v, int nv, bool* alg) {
    if (is_head(e, SYM_And) || is_head(e, SYM_Or) || is_head(e, SYM_Not) ||
        is_head(e, SYM_Implies) || is_head(e, SYM_Xor)) {
        for (size_t i = 0; i < e->data.function.arg_count; i++)
            cx_scan(e->data.function.args[i], v, nv, alg);
        return;
    }
    if (cx_is_ineq(e)) {
        size_t n = e->data.function.arg_count;
        bool chain = is_head(e, SYM_Inequality);
        for (size_t i = 0; i < n; i++) {
            if (chain && (i % 2) == 1) continue;           /* the relation symbols */
            cx_mark_algebraic(e->data.function.args[i], v, nv, alg);
        }
    }
}

/* Does `var` occur inside one of the statement's inequalities? */
static bool cx_in_ineq(const Expr* e, const Expr* var) {
    if (is_head(e, SYM_And) || is_head(e, SYM_Or) || is_head(e, SYM_Not) ||
        is_head(e, SYM_Implies) || is_head(e, SYM_Xor)) {
        for (size_t i = 0; i < e->data.function.arg_count; i++)
            if (cx_in_ineq(e->data.function.args[i], var)) return true;
        return false;
    }
    return cx_is_ineq(e) && reduce_contains_var(e, var);
}

/* Does a complex var occur in the statement outside an inequality? */
static bool cx_outside_ineq(const Expr* e, Expr** cv, int ncv) {
    if (is_head(e, SYM_And) || is_head(e, SYM_Or) || is_head(e, SYM_Not) ||
        is_head(e, SYM_Implies) || is_head(e, SYM_Xor)) {
        for (size_t i = 0; i < e->data.function.arg_count; i++)
            if (cx_outside_ineq(e->data.function.args[i], cv, ncv)) return true;
        return false;
    }
    if (cx_is_ineq(e)) return false;
    return cx_has_any(e, cv, ncv);
}

typedef struct {
    Expr** atom;   /* owned: the non-algebraic subterms */
    Expr** sym;    /* owned: their stand-in real symbols */
    int n, cap;
} CxAtoms;

/* Copy of the term `e` with every maximal non-algebraic subterm that mentions a
 * complex var replaced by its stand-in (registered in `at`). */
static Expr* cx_subst_term(const Expr* e, Expr** cv, int ncv, CxAtoms* at) {
    if (!cx_has_any(e, cv, ncv)) return expr_copy((Expr*)e);
    bool alg = is_head(e, SYM_Plus) || is_head(e, SYM_Times) ||
               (is_head(e, SYM_Power) && e->data.function.arg_count == 2 &&
                cx_numeric_exponent(e->data.function.args[1]));
    if (alg) {
        size_t n = e->data.function.arg_count;
        Expr** a = (Expr**)malloc(n * sizeof(Expr*));
        for (size_t i = 0; i < n; i++) a[i] = cx_subst_term(e->data.function.args[i], cv, ncv, at);
        Expr* out = expr_new_function(expr_copy(e->data.function.head), a, n);
        free(a);
        return out;
    }
    for (int i = 0; i < at->n; i++)
        if (expr_eq(at->atom[i], (Expr*)e)) return expr_copy(at->sym[i]);
    if (at->n == at->cap) {
        at->cap = at->cap ? 2 * at->cap : 4;
        at->atom = (Expr**)realloc(at->atom, (size_t)at->cap * sizeof(Expr*));
        at->sym = (Expr**)realloc(at->sym, (size_t)at->cap * sizeof(Expr*));
    }
    char nm[64];
    snprintf(nm, sizeof nm, "Reduce`Private`cxq$%d", at->n + 1);
    at->atom[at->n] = expr_copy((Expr*)e);
    at->sym[at->n] = expr_new_symbol(nm);
    return expr_copy(at->sym[at->n++]);
}

/* The statement with the subterms substituted inside its inequalities. */
static Expr* cx_subst_stmt(const Expr* e, Expr** cv, int ncv, CxAtoms* at) {
    if (is_head(e, SYM_And) || is_head(e, SYM_Or) || is_head(e, SYM_Not) ||
        is_head(e, SYM_Implies) || is_head(e, SYM_Xor) || cx_is_ineq(e)) {
        bool chain = is_head(e, SYM_Inequality);
        bool rel = cx_is_ineq(e);
        size_t n = e->data.function.arg_count;
        Expr** a = (Expr**)malloc((n ? n : 1) * sizeof(Expr*));
        for (size_t i = 0; i < n; i++) {
            const Expr* c = e->data.function.args[i];
            a[i] = (chain && (i % 2) == 1) ? expr_copy((Expr*)c)
                 : rel ? cx_subst_term(c, cv, ncv, at)
                       : cx_subst_stmt(c, cv, ncv, at);
        }
        Expr* out = expr_new_function(expr_copy(e->data.function.head), a, n);
        free(a);
        return out;
    }
    return expr_copy((Expr*)e);
}

static bool cx_stmt_has_ineq(const Expr* e) {
    if (cx_is_ineq(e)) return true;
    if (is_head(e, SYM_And) || is_head(e, SYM_Or) || is_head(e, SYM_Not) ||
        is_head(e, SYM_Implies) || is_head(e, SYM_Xor))
        for (size_t i = 0; i < e->data.function.arg_count; i++)
            if (cx_stmt_has_ineq(e->data.function.args[i])) return true;
    return false;
}

bool reduce_cx_bound_complex(const Expr* stmt, const char** names, int n) {
    if (n <= 0 || !cx_stmt_has_ineq(stmt)) return false;
    Expr** v = (Expr**)malloc((size_t)n * sizeof(Expr*));
    bool* alg = (bool*)calloc((size_t)n, sizeof(bool));
    for (int i = 0; i < n; i++) v[i] = expr_new_symbol(names[i]);
    cx_scan(stmt, v, n, alg);
    bool hit = false;
    for (int i = 0; i < n && !hit; i++)
        if (!alg[i] && cx_in_ineq(stmt, v[i])) hit = true;
    for (int i = 0; i < n; i++) expr_free(v[i]);
    free(v); free(alg);
    return hit;
}

static Expr* reduce_cx_ineq(const Expr* expr, Expr* vars, bool* handled);

/* An And whose conjuncts fall into two groups sharing no variable -- those
 * holding an inequality and those that do not -- is reduced group by group:
 * the equations over the complex numbers, the inequalities by reduce_cx_ineq.
 * So Reduce[x^2 == -1 && y > 0] is (x == -I || x == I) && y > 0, where reading
 * x as real gave False.  Anything else takes the ordinary path. */
static Expr* cx_split_conjunction(const Expr* expr, Expr** v, int nv, bool* handled) {
    *handled = false;
    if (!is_head(expr, SYM_And)) return NULL;
    size_t n = expr->data.function.arg_count;
    Expr** ineq = (Expr**)malloc(n * sizeof(Expr*));
    Expr** other = (Expr**)malloc(n * sizeof(Expr*));
    size_t ni = 0, no = 0;
    for (size_t i = 0; i < n; i++) {
        Expr* c = expr->data.function.args[i];
        if (cx_stmt_has_ineq(c)) ineq[ni++] = c; else other[no++] = c;
    }
    Expr* out = NULL;
    bool disjoint = ni > 0 && no > 0;
    Expr** iv = (Expr**)malloc((size_t)(nv ? nv : 1) * sizeof(Expr*));
    Expr** ov = (Expr**)malloc((size_t)(nv ? nv : 1) * sizeof(Expr*));
    int niv = 0, nov = 0;
    for (int k = 0; disjoint && k < nv; k++) {
        bool in_i = false, in_o = false;
        for (size_t i = 0; i < ni; i++) if (reduce_contains_var(ineq[i], v[k])) in_i = true;
        for (size_t i = 0; i < no; i++) if (reduce_contains_var(other[i], v[k])) in_o = true;
        if (in_i && in_o) disjoint = false;
        else if (in_i) iv[niv++] = expr_copy(v[k]);
        else if (in_o) ov[nov++] = expr_copy(v[k]);
    }
    if (disjoint && niv > 0 && nov > 0) {
        Expr** a = (Expr**)malloc(ni * sizeof(Expr*));
        for (size_t i = 0; i < ni; i++) a[i] = expr_copy(ineq[i]);
        Expr* istmt = ni == 1 ? a[0] : expr_new_function(expr_new_symbol(SYM_And), a, ni);
        free(a);
        Expr* ivl = expr_new_function(expr_new_symbol(SYM_List), iv, (size_t)niv);
        niv = 0;
        bool h2 = false;
        Expr* r1 = reduce_cx_ineq(istmt, ivl, &h2);
        if (!h2) {
            r1 = eval_and_free(expr_new_function(expr_new_symbol(SYM_Reduce),
                (Expr*[]){ expr_copy(istmt), expr_copy(ivl), expr_new_symbol(SYM_Reals) }, 3));
        }
        expr_free(istmt);
        expr_free(ivl);
        a = (Expr**)malloc(no * sizeof(Expr*));
        for (size_t i = 0; i < no; i++) a[i] = expr_copy(other[i]);
        Expr* ostmt = no == 1 ? a[0] : expr_new_function(expr_new_symbol(SYM_And), a, no);
        free(a);
        Expr* ovl = expr_new_function(expr_new_symbol(SYM_List), ov, (size_t)nov);
        nov = 0;
        Expr* r2 = eval_and_free(expr_new_function(expr_new_symbol(SYM_Reduce),
            (Expr*[]){ ostmt, ovl }, 2));
        bool good1 = r1 && !is_head(r1, SYM_Reduce) && !eval_is_inflight_unwind(r1);
        bool good2 = r2 && !is_head(r2, SYM_Reduce) && !eval_is_inflight_unwind(r2);
        *handled = true;
        if (good1 && good2) {
            out = eval_and_free(expr_new_function(expr_new_symbol(SYM_And),
                (Expr*[]){ r2, r1 }, 2));
        } else {
            expr_free(r1);
            expr_free(r2);
        }
    }
    for (int k = 0; k < niv; k++) expr_free(iv[k]);
    for (int k = 0; k < nov; k++) expr_free(ov[k]);
    free(iv); free(ov); free(ineq); free(other);
    return out;
}

/* ------------------------------------------------------------------ *
 *  Equations in a complex variable, relations on its real functions   *
 *                                                                     *
 *  Re[x], Im[x], Abs[x] and Arg[x] are real for every complex x, so a *
 *  relation on them (-10 < Im[x] < 10, Abs[x] < 4) constrains x       *
 *  without making it real.  Reading x as real gave                    *
 *  Reduce[Exp[x] == 1 && -10 < Im[x] < 10, x] as x == 0, and          *
 *  Reduce[x^2 == -1 && Im[x] > 0, x] as False.  Such a statement is   *
 *  reduced in two steps: the equations alone over the Complexes,      *
 *  which gives a union of cases x == v, possibly a family in C[k]     *
 *  (C[k] in Integers) and possibly with side conditions; then the     *
 *  relations, at each case.  At a finite value they evaluate to a     *
 *  condition (often True/False).  On a family they become relations   *
 *  in the integer C[k] -- ComplexExpand reads it as real, the other   *
 *  symbols stay complex -- which Reduce solves over the Integers: a   *
 *  finite set is substituted back member by member, anything else is  *
 *  kept as the condition on C[k].                                     *
 * ------------------------------------------------------------------ */

/* Does every occurrence of a var of cv in `e` lie inside Re/Im/Abs/Arg? */
static bool cx_only_in_real_valued(const Expr* e, Expr** cv, int ncv) {
    if (e->type == EXPR_SYMBOL) return !cx_has_any(e, cv, ncv);
    if (e->type != EXPR_FUNCTION) return true;
    if ((is_head(e, SYM_Re) || is_head(e, SYM_Im) || is_head(e, SYM_Abs) ||
         is_head(e, SYM_Arg)) && e->data.function.arg_count == 1)
        return true;
    if (!cx_only_in_real_valued(e->data.function.head, cv, ncv)) return false;
    for (size_t i = 0; i < e->data.function.arg_count; i++)
        if (!cx_only_in_real_valued(e->data.function.args[i], cv, ncv)) return false;
    return true;
}

/* Append to `out` the free symbols among the arguments of `e` (heads are
 * skipped), other than the numeric constants and `skip`. */
static void cx_free_symbols(const Expr* e, const Expr* skip, Expr*** out, int* n, int* cap) {
    if (e->type == EXPR_SYMBOL) {
        const char* nm = e->data.symbol.name;
        if (nm == SYM_I || is_real_constant_symbol(nm) || (skip && expr_eq(e, skip))) return;
        Expr* probe = eval_and_free(expr_new_function(expr_new_symbol(SYM_NumericQ),
            (Expr*[]){ expr_copy((Expr*)e) }, 1));
        bool numeric = is_sym(probe, SYM_True);
        expr_free(probe);
        if (numeric) return;
        for (int i = 0; i < *n; i++) if (expr_eq((*out)[i], e)) return;
        if (*n == *cap) {
            *cap = *cap ? 2 * *cap : 4;
            *out = (Expr**)realloc(*out, (size_t)*cap * sizeof(Expr*));
        }
        (*out)[(*n)++] = expr_copy((Expr*)e);
        return;
    }
    if (e->type != EXPR_FUNCTION) return;
    bool chain = is_head(e, SYM_Inequality);
    for (size_t i = 0; i < e->data.function.arg_count; i++)
        if (!(chain && (i % 2) == 1))                  /* the relation symbols */
            cx_free_symbols(e->data.function.args[i], skip, out, n, cap);
}

/* `rels` (borrowed) at one case `d` of the equations' answer, whose atoms are
 * in a[0..na): x == v for every var of cv, Element[C[k], Integers] for its
 * family parameters, and other conditions.  The owned answer for this case
 * (False when the relations exclude it), or NULL to decline. */
static Expr* cx_case_with_relations(const Expr* rels, Expr* const* a, size_t na,
                                    Expr** cv, int ncv, const Expr* rvars) {
    Expr** rules = (Expr**)malloc((size_t)ncv * sizeof(Expr*));
    Expr** ks = (Expr**)malloc((na ? na : 1) * sizeof(Expr*));
    Expr** rest = (Expr**)malloc((na ? na : 1) * sizeof(Expr*));
    int nk = 0;
    size_t nrest = 0;
    for (int j = 0; j < ncv; j++) rules[j] = NULL;
    bool ok = true;
    for (size_t i = 0; i < na && ok; i++) {
        const Expr* c = a[i];
        if (is_head(c, SYM_Element) && c->data.function.arg_count == 2 &&
            is_head(c->data.function.args[0], SYM_C) &&
            is_sym(c->data.function.args[1], SYM_Integers)) {
            ks[nk++] = c->data.function.args[0];
            continue;
        }
        rest[nrest++] = (Expr*)c;
        if (is_head(c, SYM_Equal) && c->data.function.arg_count == 2) {
            for (int j = 0; j < ncv; j++)
                if (expr_eq(c->data.function.args[0], cv[j]) && !rules[j] &&
                    !cx_has_any(c->data.function.args[1], cv, ncv))
                    rules[j] = expr_new_function(expr_new_symbol(SYM_Rule),
                        (Expr*[]){ expr_copy(cv[j]), expr_copy(c->data.function.args[1]) }, 2);
        }
    }
    for (int j = 0; j < ncv; j++) if (!rules[j]) ok = false;
    Expr* out = NULL;
    if (ok) {
        Expr* rl = expr_new_function(expr_new_symbol(SYM_List), rules, (size_t)ncv);
        for (int j = 0; j < ncv; j++) rules[j] = NULL;
        Expr* at = eval_and_free(expr_new_function(expr_new_symbol(SYM_ReplaceAll),
            (Expr*[]){ expr_copy((Expr*)rels), rl }, 2));
        Expr** parts = (Expr**)malloc((nrest + 2) * sizeof(Expr*));
        if (nk == 0) {
            /* a finite value: the relations are a condition at it, reduced
             * over the Reals in the real vars when there are any */
            if (rvars) {
                mth_msg_suppress_push();
                at = eval_and_free(expr_new_function(expr_new_symbol(SYM_Reduce),
                    (Expr*[]){ at, expr_copy((Expr*)rvars), expr_new_symbol(SYM_Reals) }, 3));
                mth_msg_suppress_pop();
                if (!at || is_head(at, SYM_Reduce) || eval_is_inflight_unwind(at)) ok = false;
            }
            for (size_t i = 0; i < nrest; i++) parts[i] = expr_copy(rest[i]);
            parts[nrest] = at;
            out = eval_and_free(expr_new_function(expr_new_symbol(SYM_And), parts, nrest + 1));
        } else if (rvars) {
            /* a family in the integers and real vars together: decline */
            expr_free(at);
            ok = false;
        } else {
            /* a family: the relations in the integers C[k], read as reals */
            Expr** kv = (Expr**)malloc((size_t)nk * sizeof(Expr*));
            Expr** kr = (Expr**)malloc((size_t)nk * sizeof(Expr*));
            Expr** kb = (Expr**)malloc((size_t)nk * sizeof(Expr*));
            for (int i = 0; i < nk; i++) {
                kv[i] = mth_scratch_symbol("Reduce$k");
                kr[i] = expr_new_function(expr_new_symbol(SYM_Rule),
                    (Expr*[]){ expr_copy(ks[i]), expr_copy(kv[i]) }, 2);
                kb[i] = expr_new_function(expr_new_symbol(SYM_Rule),
                    (Expr*[]){ expr_copy(kv[i]), expr_copy(ks[i]) }, 2);
            }
            Expr* atk = eval_and_free(expr_new_function(expr_new_symbol(SYM_ReplaceAll),
                (Expr*[]){ at, expr_new_function(expr_new_symbol(SYM_List), kr, (size_t)nk) }, 2));
            free(kr);
            Expr** others = NULL;
            int no = 0, ocap = 0;
            for (int i = 0; i < nk; i++) {
                int before = no;
                cx_free_symbols(atk, kv[i], &others, &no, &ocap);
                /* a scratch k collected for another k is not complex */
                for (int q = before; q < no; q++)
                    for (int r = 0; r < nk; r++)
                        if (expr_eq(others[q], kv[r])) { expr_free(others[q]); others[q] = others[--no]; q--; break; }
            }
            Expr* ol = expr_new_function(expr_new_symbol(SYM_List), others, (size_t)no);
            free(others);
            Expr* real = eval_and_free(expr_new_function(expr_new_symbol(SYM_ComplexExpand),
                (Expr*[]){ atk, ol }, 2));
            Expr* kl = expr_new_function(expr_new_symbol(SYM_List), NULL, (size_t)nk);
            for (int i = 0; i < nk; i++) kl->data.function.args[i] = expr_copy(kv[i]);
            mth_msg_suppress_push();
            Expr* pts = eval_and_free(expr_new_function(expr_new_symbol(SYM_Reduce),
                (Expr*[]){ real, kl, expr_new_symbol(SYM_Integers) }, 3));
            mth_msg_suppress_pop();
            Expr* back = expr_new_function(expr_new_symbol(SYM_List), kb, (size_t)nk);
            free(kb);
            if (!pts || is_head(pts, SYM_Reduce) || eval_is_inflight_unwind(pts)) {
                ok = false;
            } else if (is_sym(pts, SYM_False)) {
                out = expr_new_symbol(SYM_False);
            } else {
                /* each alternative: a point of the k's is substituted into the
                 * case, any other condition is kept on C[k] */
                const Expr* const* alts = is_head(pts, SYM_Or)
                    ? (const Expr* const*)pts->data.function.args : (const Expr* const*)&pts;
                size_t nalt = is_head(pts, SYM_Or) ? pts->data.function.arg_count : 1;
                Expr** pieces = (Expr**)malloc(nalt * sizeof(Expr*));
                for (size_t q = 0; q < nalt; q++) {
                    const Expr* p = alts[q];
                    const Expr* const* ps = is_head(p, SYM_And)
                        ? (const Expr* const*)p->data.function.args : (const Expr* const*)&p;
                    size_t np = is_head(p, SYM_And) ? p->data.function.arg_count : 1;
                    Expr** pr = (Expr**)malloc((size_t)nk * sizeof(Expr*));
                    int npr = 0;
                    for (size_t t = 0; t < np; t++)
                        for (int i = 0; i < nk; i++)
                            if (is_head(ps[t], SYM_Equal) && ps[t]->data.function.arg_count == 2 &&
                                expr_eq(ps[t]->data.function.args[0], kv[i]) &&
                                expr_is_integer_like(ps[t]->data.function.args[1]))
                                pr[npr++] = expr_new_function(expr_new_symbol(SYM_Rule),
                                    (Expr*[]){ expr_copy(ks[i]), expr_copy(ps[t]->data.function.args[1]) }, 2);
                    Expr* caseand = expr_new_function(expr_new_symbol(SYM_And), NULL, nrest);
                    for (size_t i = 0; i < nrest; i++) caseand->data.function.args[i] = expr_copy(rest[i]);
                    if (npr == nk && (size_t)nk == np) {
                        pieces[q] = eval_and_free(expr_new_function(expr_new_symbol(SYM_ReplaceAll),
                            (Expr*[]){ caseand, expr_new_function(expr_new_symbol(SYM_List), pr, (size_t)npr) }, 2));
                    } else {
                        for (int i = 0; i < npr; i++) expr_free(pr[i]);
                        Expr** el = (Expr**)malloc(((size_t)nk + 2) * sizeof(Expr*));
                        for (int i = 0; i < nk; i++)
                            el[i] = expr_new_function(expr_new_symbol(SYM_Element),
                                (Expr*[]){ expr_copy(ks[i]), expr_new_symbol(SYM_Integers) }, 2);
                        el[nk] = eval_and_free(expr_new_function(expr_new_symbol(SYM_ReplaceAll),
                            (Expr*[]){ expr_copy((Expr*)p), expr_copy(back) }, 2));
                        el[nk + 1] = caseand;
                        pieces[q] = eval_and_free(expr_new_function(expr_new_symbol(SYM_And), el, (size_t)nk + 2));
                        free(el);
                    }
                    free(pr);
                }
                out = eval_and_free(expr_new_function(expr_new_symbol(SYM_Or), pieces, nalt));
                free(pieces);
            }
            if (pts) expr_free(pts);
            expr_free(back);
            for (int i = 0; i < nk; i++) expr_free(kv[i]);
            free(kv);
        }
        free(parts);
    }
    for (int j = 0; j < ncv; j++) if (rules[j]) expr_free(rules[j]);
    free(rules); free(ks); free(rest);
    if (!ok && out) { expr_free(out); out = NULL; }
    return out;
}

/* Reduce the And `expr` (borrowed) whose complex vars cv occur in its
 * equations and, in its relations, only inside Re/Im/Abs/Arg (see above).
 * Sets *handled when the shape applies; the answer, or NULL to leave Reduce
 * unevaluated -- never the reading of cv as real. */
static Expr* cx_equations_then_relations(const Expr* expr, Expr** v, int nv,
                                         const bool* alg, bool* handled) {
    *handled = false;
    if (!is_head(expr, SYM_And)) return NULL;
    Expr** cv = (Expr**)malloc((size_t)(nv ? nv : 1) * sizeof(Expr*));
    Expr** rv = (Expr**)malloc((size_t)(nv ? nv : 1) * sizeof(Expr*));
    int ncv = 0, nrv = 0;
    for (int i = 0; i < nv; i++) {
        if (!reduce_contains_var(expr, v[i])) continue;
        if (alg[i]) rv[nrv++] = v[i];      /* real: algebraic in a relation */
        else cv[ncv++] = v[i];
    }
    size_t n = expr->data.function.arg_count, ne = 0, ni = 0;
    Expr** eqs = (Expr**)malloc(n * sizeof(Expr*));
    Expr** rels = (Expr**)malloc(n * sizeof(Expr*));
    bool ok = ncv > 0;
    for (size_t i = 0; i < n && ok; i++) {
        Expr* c = expr->data.function.args[i];
        if (cx_stmt_has_ineq(c)) {
            if (!cx_only_in_real_valued(c, cv, ncv)) ok = false;
            rels[ni++] = c;
        } else eqs[ne++] = c;
    }
    if (ok && (ne == 0 || ni == 0)) ok = false;
    /* relations that leave the complex vars alone are the disjoint split's
     * (cx_split_conjunction): (x == -I || x == I) && y > 0 */
    bool touches = false;
    for (size_t i = 0; ok && i < ni && !touches; i++) touches = cx_has_any(rels[i], cv, ncv);
    if (!touches) ok = false;
    /* a real var stays out of the equations (it is solved for in the
     * relations, at each case) */
    for (int j = 0; ok && j < nrv; j++)
        for (size_t i = 0; i < ne && ok; i++)
            if (reduce_contains_var(eqs[i], rv[j])) ok = false;
    /* every complex var must be fixed by the equations */
    for (int j = 0; ok && j < ncv; j++) {
        bool in_eq = false;
        for (size_t i = 0; i < ne && !in_eq; i++) in_eq = reduce_contains_var(eqs[i], cv[j]);
        if (!in_eq) ok = false;
    }
    Expr* out = NULL;
    if (ok) {
        *handled = true;
        Expr** a = (Expr**)malloc(ne * sizeof(Expr*));
        for (size_t i = 0; i < ne; i++) a[i] = expr_copy(eqs[i]);
        Expr* estmt = ne == 1 ? a[0] : expr_new_function(expr_new_symbol(SYM_And), a, ne);
        free(a);
        a = (Expr**)malloc(ni * sizeof(Expr*));
        for (size_t i = 0; i < ni; i++) a[i] = expr_copy(rels[i]);
        Expr* rstmt = ni == 1 ? a[0] : expr_new_function(expr_new_symbol(SYM_And), a, ni);
        free(a);
        Expr* cl = expr_new_function(expr_new_symbol(SYM_List), NULL, (size_t)ncv);
        for (int j = 0; j < ncv; j++) cl->data.function.args[j] = expr_copy(cv[j]);
        Expr* re = eval_and_free(expr_new_function(expr_new_symbol(SYM_Reduce),
            (Expr*[]){ estmt, cl }, 2));
        Expr* rvl = NULL;
        if (nrv > 0) {
            rvl = expr_new_function(expr_new_symbol(SYM_List), NULL, (size_t)nrv);
            for (int j = 0; j < nrv; j++) rvl->data.function.args[j] = expr_copy(rv[j]);
        }
        if (re && eval_is_inflight_unwind(re)) out = re;
        else if (!re || is_head(re, SYM_Reduce) || is_sym(re, SYM_True)) expr_free(re);
        else if (is_sym(re, SYM_False)) out = re;
        else {
            const Expr* const* ds = is_head(re, SYM_Or)
                ? (const Expr* const*)re->data.function.args : (const Expr* const*)&re;
            size_t nd = is_head(re, SYM_Or) ? re->data.function.arg_count : 1;
            Expr** pieces = (Expr**)malloc(nd * sizeof(Expr*));
            size_t np = 0;
            bool good = true;
            for (size_t i = 0; i < nd && good; i++) {
                const Expr* d = ds[i];
                Expr* const* at = is_head(d, SYM_And) ? d->data.function.args : (Expr* const*)&d;
                size_t na = is_head(d, SYM_And) ? d->data.function.arg_count : 1;
                Expr* p = cx_case_with_relations(rstmt, at, na, cv, ncv, rvl);
                if (!p) good = false;
                else if (eval_is_inflight_unwind(p)) { good = false; out = p; }
                else pieces[np++] = p;
            }
            if (good)
                out = eval_and_free(expr_new_function(expr_new_symbol(SYM_Or), pieces, np));
            else
                for (size_t i = 0; i < np; i++) expr_free(pieces[i]);
            free(pieces);
            expr_free(re);
        }
        expr_free(rvl);
        expr_free(rstmt);
    }
    free(eqs); free(rels); free(cv); free(rv);
    return out;
}

/* Reduce `expr` (borrowed) in `vars` over the default domain when it holds an
 * inequality.  Sets *handled and returns the answer (NULL = leave Reduce
 * unevaluated); leaves *handled false to take the ordinary path. */
static Expr* reduce_cx_ineq(const Expr* expr, Expr* vars, bool* handled) {
    *handled = false;
    if (!cx_stmt_has_ineq(expr)) return NULL;
    int nv = 0;
    Expr** v = collect_vars(vars, &nv);
    bool syms = nv > 0;
    for (int i = 0; i < nv; i++) if (v[i]->type != EXPR_SYMBOL) syms = false;
    if (!syms) { free(v); return NULL; }
    bool* alg = (bool*)calloc((size_t)nv, sizeof(bool));
    cx_scan(expr, v, nv, alg);

    /* Complex vars: in an inequality, but only non-algebraically. */
    Expr** cv = (Expr**)malloc((size_t)nv * sizeof(Expr*));
    int ncv = 0;
    bool any_real = false;
    for (int i = 0; i < nv; i++) {
        if (alg[i]) { any_real = true; continue; }
        if (reduce_contains_var(expr, v[i])) cv[ncv++] = v[i];
    }
    /* Every var mentioned must be real or a complex var confined to the
     * inequalities; otherwise (a complex var in an equation) take the
     * ordinary path. */
    bool ok = (any_real || ncv > 0) && !(ncv > 0 && cx_outside_ineq(expr, cv, ncv));
    for (int i = 0; ok && i < nv; i++)
        if (!alg[i] && reduce_contains_var(expr, v[i])) {
            bool in_cv = false;
            for (int j = 0; j < ncv; j++) if (cv[j] == v[i]) in_cv = true;
            if (!in_cv) ok = false;
        }
    if (!ok) {
        free(cv);
        Expr* r = cx_equations_then_relations(expr, v, nv, alg, handled);
        free(alg);
        if (*handled) { free(v); return r; }
        r = cx_split_conjunction(expr, v, nv, handled);
        free(v);
        return r;
    }

    CxAtoms at = { NULL, NULL, 0, 0 };
    Expr* stmt = ncv ? cx_subst_stmt(expr, cv, ncv, &at) : expr_copy((Expr*)expr);
    /* A complex var left outside every substituted subterm cannot happen (it
     * would have been algebraic); guard anyway. */
    if (ncv && cx_has_any(stmt, cv, ncv)) {
        expr_free(stmt);
        for (int i = 0; i < at.n; i++) { expr_free(at.atom[i]); expr_free(at.sym[i]); }
        free(at.atom); free(at.sym); free(alg); free(cv); free(v);
        return NULL;
    }

    /* The real unknowns: the algebraic vars, then the stand-ins. */
    int nr = 0;
    Expr** rv = (Expr**)malloc((size_t)(nv + at.n) * sizeof(Expr*));
    for (int i = 0; i < nv; i++) if (alg[i]) rv[nr++] = expr_copy(v[i]);
    for (int i = 0; i < at.n; i++) rv[nr++] = expr_copy(at.sym[i]);
    Expr* rlist = expr_new_function(expr_new_symbol(SYM_List), rv, (size_t)nr);
    free(rv);

    Expr* r = eval_and_free(expr_new_function(expr_new_symbol(SYM_Reduce),
        (Expr*[]){ stmt, expr_copy(rlist), expr_new_symbol(SYM_Reals) }, 3));
    *handled = true;
    Expr* out = NULL;
    if (r && !is_head(r, SYM_Reduce) && !eval_is_inflight_unwind(r)) {
        /* State real every real unknown the answer does not constrain. */
        if (!is_sym(r, SYM_False)) {
            size_t k = 0, nl = rlist->data.function.arg_count;
            Expr** parts = (Expr**)malloc((nl + 1) * sizeof(Expr*));
            for (size_t i = 0; i < nl; i++) {
                Expr* u = rlist->data.function.args[i];
                if (!reduce_contains_var(r, u))
                    parts[k++] = expr_new_function(expr_new_symbol(SYM_Element),
                        (Expr*[]){ expr_copy(u), expr_new_symbol(SYM_Reals) }, 2);
            }
            if (k > 0) {
                if (!is_sym(r, SYM_True)) parts[k++] = expr_copy(r);
                expr_free(r);
                r = eval_and_free(k == 1 ? parts[0]
                                         : expr_new_function(expr_new_symbol(SYM_And), parts, k));
                if (k == 1) parts[0] = NULL;
            }
            free(parts);
        }
        /* Back from the stand-ins to the subterms. */
        if (at.n > 0) {
            Expr** rules = (Expr**)malloc((size_t)at.n * sizeof(Expr*));
            for (int i = 0; i < at.n; i++)
                rules[i] = expr_new_function(expr_new_symbol(SYM_Rule),
                    (Expr*[]){ expr_copy(at.sym[i]), expr_copy(at.atom[i]) }, 2);
            Expr* rl = expr_new_function(expr_new_symbol(SYM_List), rules, (size_t)at.n);
            free(rules);
            r = eval_and_free(expr_new_function(expr_new_symbol(SYM_ReplaceAll),
                (Expr*[]){ r, rl }, 2));
        }
        out = r;
    } else {
        if (r && eval_is_inflight_unwind(r)) out = r;
        else expr_free(r);
    }
    expr_free(rlist);
    for (int i = 0; i < at.n; i++) { expr_free(at.atom[i]); expr_free(at.sym[i]); }
    free(at.atom); free(at.sym); free(alg); free(cv); free(v);
    return out;
}

static Expr* reduce_impl(Expr* res);

/* Reduce is, by definition, the complete-solution path.  Bracket the whole
 * evaluation in the ifun-suppression scope so that no internal Solve emits
 * `Solve::ifun` ("use Reduce for complete solution information") -- advice that
 * is self-contradictory when the caller already is Reduce.  There are ~13
 * distinct Solve re-entry points across the reduce_* engines; guarding here (one
 * push, one guaranteed pop) covers them all, and leaves genuine Solve
 * diagnostics (svars/nsdim/nongen) untouched.  See message.h. */
/* The relation head that is the negation of binary relation `h`, or NULL. */
static const char* reduce_negated_relation(const char* h) {
    if (h == SYM_Less)         return SYM_GreaterEqual;
    if (h == SYM_GreaterEqual) return SYM_Less;
    if (h == SYM_Greater)      return SYM_LessEqual;
    if (h == SYM_LessEqual)    return SYM_Greater;
    if (h == SYM_Equal)        return SYM_Unequal;
    if (h == SYM_Unequal)      return SYM_Equal;
    return NULL;
}

/* Fold Not into binary relations through And/Or: Not[a > b] -> a <= b, as
 * Mathematica's own Not evaluates it.  Mathilda keeps Not[a > b] literal, and
 * several Reduce engines (the bounded trig-region enumerator among them) only
 * recognise bare relations, so Refine's entailment query
 * Reduce[A && !(Cos[x] > 0)] declined where Reduce[A && Cos[x] <= 0] is
 * False.  Returns an owned rewrite, or NULL when nothing changes. */
/* True iff `e` contains Re, Im or Conjugate. */
static bool reduce_has_reim(const Expr* e) {
    if (!e || e->type != EXPR_FUNCTION) return false;
    const Expr* hd = e->data.function.head;
    if (hd->type == EXPR_SYMBOL) {
        const char* h = hd->data.symbol.name;
        if (h == SYM_Re || h == SYM_Im || h == SYM_Conjugate) return true;
    }
    for (size_t i = 0; i < e->data.function.arg_count; i++)
        if (reduce_has_reim(e->data.function.args[i])) return true;
    return false;
}

/* Over Reals every variable is real, which is exactly ComplexExpand's
 * assumption, so ComplexExpand of a relation side that carries Re/Im/
 * Conjugate is an equivalence: Im[2 I x] -> 2 x.  Without it the sign
 * diagram cannot root Im[2 I x] - Pi and declines (Simplify's branch-strip
 * queries for Sqrt[E^(2 I x)] send exactly that). */
static Expr* reduce_reals_side(const Expr* side) {
    if (!reduce_has_reim(side)) return expr_copy((Expr*)side);
    return eval_and_free(expr_new_function(expr_new_symbol(SYM_ComplexExpand),
        (Expr*[]){ expr_copy((Expr*)side) }, 1));
}

static bool reduce_is_relation_head(const char* h) {
    return h == SYM_Less || h == SYM_LessEqual || h == SYM_Greater
        || h == SYM_GreaterEqual || h == SYM_Equal || h == SYM_Unequal;
}

static Expr* reduce_fold_not_relations(const Expr* e, bool reals) {
    if (!e || e->type != EXPR_FUNCTION || e->data.function.head->type != EXPR_SYMBOL)
        return NULL;
    const char* h = e->data.function.head->data.symbol.name;
    size_t n = e->data.function.arg_count;
    if (reals && n == 2 && reduce_is_relation_head(h)
        && (reduce_has_reim(e->data.function.args[0])
            || reduce_has_reim(e->data.function.args[1])))
        return eval_and_free(expr_new_function(expr_new_symbol(h),
            (Expr*[]){ reduce_reals_side(e->data.function.args[0]),
                       reduce_reals_side(e->data.function.args[1]) }, 2));
    if (h == SYM_Not && n == 1) {
        const Expr* r = e->data.function.args[0];
        if (r->type == EXPR_FUNCTION && r->data.function.head->type == EXPR_SYMBOL
            && r->data.function.arg_count == 2) {
            const char* nh = reduce_negated_relation(r->data.function.head->data.symbol.name);
            if (nh)
                return eval_and_free(expr_new_function(expr_new_symbol(nh),
                    (Expr*[]){ reals ? reduce_reals_side(r->data.function.args[0])
                                     : expr_copy(r->data.function.args[0]),
                               reals ? reduce_reals_side(r->data.function.args[1])
                                     : expr_copy(r->data.function.args[1]) }, 2));
        }
        if (r->type == EXPR_FUNCTION && r->data.function.head->type == EXPR_SYMBOL
            && (r->data.function.head->data.symbol.name == SYM_And
                || r->data.function.head->data.symbol.name == SYM_Or)) {
            /* De Morgan, so the negated relations inside fold too. */
            const char* dual = r->data.function.head->data.symbol.name == SYM_And ? SYM_Or : SYM_And;
            size_t m = r->data.function.arg_count;
            Expr** k = (Expr**)calloc(m, sizeof(Expr*));
            for (size_t i = 0; i < m; i++) {
                Expr* ni = expr_new_function(expr_new_symbol(SYM_Not),
                    (Expr*[]){ expr_copy(r->data.function.args[i]) }, 1);
                Expr* fi = reduce_fold_not_relations(ni, reals);
                if (fi) { expr_free(ni); k[i] = fi; } else k[i] = ni;
            }
            Expr* out = expr_new_function(expr_new_symbol(dual), k, m);
            free(k);
            return out;
        }
        return NULL;
    }
    if (h != SYM_And && h != SYM_Or) return NULL;
    Expr** kids = NULL;
    for (size_t i = 0; i < n; i++) {
        Expr* k = reduce_fold_not_relations(e->data.function.args[i], reals);
        if (!k) continue;
        if (!kids) {
            kids = (Expr**)calloc(n, sizeof(Expr*));
            for (size_t j = 0; j < i; j++) kids[j] = expr_copy(e->data.function.args[j]);
        }
        kids[i] = k;
    }
    if (!kids) return NULL;
    for (size_t i = 0; i < n; i++)
        if (!kids[i]) kids[i] = expr_copy(e->data.function.args[i]);
    Expr* out = expr_new_function(expr_new_symbol(h), kids, n);
    free(kids);
    return out;
}

/* ------------------------------------------------------------------ *
 *  Fallbacks for statements the engines leave unevaluated (audit       *
 *  Reduce#1, #2, #3, #5, #6).  Each runs only when reduce_impl         *
 *  declined, so no answer the engines already give changes.            *
 * ------------------------------------------------------------------ */

/* Reduce[expr, vars (, dom)] evaluated; NULL when it stays unevaluated. */
static Expr* rfb_reduce(Expr* expr, const Expr* vars, const char* dom) {
    Expr* a[3]; size_t n = 0;
    a[n++] = expr;
    a[n++] = expr_copy((Expr*)vars);
    if (dom) a[n++] = expr_new_symbol(dom);
    Expr* r = eval_and_free(expr_new_function(expr_new_symbol(SYM_Reduce), a, n));
    if (!r || is_head(r, SYM_Reduce)) { if (r) expr_free(r); return NULL; }
    return r;
}

static Expr* rfb_eval2(const char* h, Expr* a, Expr* b) {
    return eval_and_free(expr_new_function(expr_new_symbol(h), (Expr*[]){ a, b }, 2));
}

/* The single symbol a variable spec names (x or {x}), else NULL. */
static const Expr* rfb_single_var(const Expr* vars) {
    if (vars->type == EXPR_SYMBOL) return vars;
    if (is_head(vars, SYM_List) && vars->data.function.arg_count == 1 &&
        vars->data.function.args[0]->type == EXPR_SYMBOL)
        return vars->data.function.args[0];
    return NULL;
}

static bool rfb_num(const Expr* e, double* out);

/* (a) lhs != rhs in one variable over the complexes: the complement of the
 * points lhs == rhs reduces to -- Reduce[x^2 != 1, x] is
 * x != -1 && x != 1. */
static Expr* rfb_unequal(const Expr* expr, const Expr* vars) {
    if (!is_head(expr, SYM_Unequal) || expr->data.function.arg_count != 2) return NULL;
    const Expr* x = rfb_single_var(vars);
    if (!x) return NULL;
    Expr* r = rfb_reduce(rfb_eval2("Equal", expr_copy(expr->data.function.args[0]),
                                   expr_copy(expr->data.function.args[1])), vars, NULL);
    if (!r) return NULL;
    if (is_sym(r, SYM_True))  { expr_free(r); return expr_new_symbol(SYM_False); }
    if (is_sym(r, SYM_False)) { expr_free(r); return expr_new_symbol(SYM_True); }
    size_t n = is_head(r, SYM_Or) ? r->data.function.arg_count : 1;
    Expr** parts = malloc(n * sizeof(Expr*));
    for (size_t i = 0; i < n; i++) {
        const Expr* q = is_head(r, SYM_Or) ? r->data.function.args[i] : r;
        if (!is_head(q, SYM_Equal) || q->data.function.arg_count != 2 ||
            !expr_eq(q->data.function.args[0], (Expr*)x) ||
            reduce_contains_var(q->data.function.args[1], x)) {
            for (size_t j = 0; j < i; j++) expr_free(parts[j]);
            free(parts); expr_free(r);
            return NULL;
        }
        parts[i] = expr_new_function(expr_new_symbol(SYM_Unequal),
                       (Expr*[]){ expr_copy((Expr*)x), expr_copy(q->data.function.args[1]) }, 2);
    }
    expr_free(r);
    Expr* out = (n == 1) ? parts[0] : expr_new_function(expr_new_symbol(SYM_And), parts, n);
    free(parts);
    return eval_and_free(out);
}

/* (b) a product equal to zero over the complexes: the union of its
 * factors' zero sets -- Reduce[x y == 0, {x, y}] is x == 0 || y == 0. */
static Expr* rfb_product_zero(const Expr* expr, const Expr* vars) {
    if (!is_head(expr, SYM_Equal) || expr->data.function.arg_count != 2) return NULL;
    Expr* diff = rfb_eval2("Plus", expr_copy(expr->data.function.args[0]),
                           rfb_eval2("Times", expr_new_integer(-1),
                                     expr_copy(expr->data.function.args[1])));
    Expr* f = eval_and_free(expr_new_function(expr_new_symbol(SYM_Factor), &diff, 1));
    if (!is_head(f, SYM_Times)) { expr_free(f); return NULL; }
    int nv = 0;
    Expr** vl = collect_vars((Expr*)vars, &nv);
    size_t n = f->data.function.arg_count, k = 0;
    Expr** parts = malloc(n * sizeof(Expr*));
    bool ok = true;
    for (size_t i = 0; i < n && ok; i++) {
        Expr* fi = f->data.function.args[i];
        if (is_head(fi, SYM_Power) && fi->data.function.args[1]->type == EXPR_INTEGER &&
            fi->data.function.args[1]->data.integer > 0)
            fi = fi->data.function.args[0];
        bool dep = false;
        for (int v = 0; v < nv && !dep; v++) dep = reduce_contains_var(fi, vl[v]);
        if (!dep) continue;                    /* a constant factor (nonzero) */
        Expr* ri = rfb_reduce(rfb_eval2("Equal", expr_copy(fi), expr_new_integer(0)), vars, NULL);
        if (!ri) { ok = false; break; }
        parts[k++] = ri;
    }
    free(vl);
    expr_free(f);
    if (!ok || k < 2) {
        for (size_t i = 0; i < k; i++) expr_free(parts[i]);
        free(parts);
        return NULL;
    }
    Expr* out = eval_and_free(expr_new_function(expr_new_symbol(SYM_Or), parts, k));
    free(parts);
    return out;
}

/* (c) a linear inequality c x + d REL 0 over the reals whose coefficient c
 * has an unknown sign: split on the sign of c -- Reduce[a x > 1, x, Reals]
 * is (a < 0 && x < 1/a) || (a > 0 && x > 1/a). */
static Expr* rfb_linear_param_ineq(const Expr* expr, const Expr* vars) {
    if (!(is_head(expr, SYM_Less) || is_head(expr, SYM_LessEqual) ||
          is_head(expr, SYM_Greater) || is_head(expr, SYM_GreaterEqual)) ||
        expr->data.function.arg_count != 2) return NULL;
    const Expr* x = rfb_single_var(vars);
    if (!x) return NULL;
    const char* rel = expr->data.function.head->data.symbol.name;
    const char* flip = rel == SYM_Less ? SYM_Greater : rel == SYM_Greater ? SYM_Less
                     : rel == SYM_LessEqual ? SYM_GreaterEqual : SYM_LessEqual;
    Expr* p = eval_and_free(expr_new_function(expr_new_symbol(SYM_Expand),
                  (Expr*[]){ rfb_eval2("Plus", expr_copy(expr->data.function.args[0]),
                                rfb_eval2("Times", expr_new_integer(-1),
                                          expr_copy(expr->data.function.args[1]))) }, 1));
    Expr* deg = rfb_eval2("Exponent", expr_copy(p), expr_copy((Expr*)x));
    bool lin = deg->type == EXPR_INTEGER && deg->data.integer == 1;
    expr_free(deg);
    if (!lin) { expr_free(p); return NULL; }
    Expr* c = eval_and_free(expr_new_function(expr_new_symbol(SYM_Coefficient),
                  (Expr*[]){ expr_copy(p), expr_copy((Expr*)x), expr_new_integer(1) }, 3));
    Expr* d = eval_and_free(expr_new_function(expr_new_symbol(SYM_Coefficient),
                  (Expr*[]){ expr_copy(p), expr_copy((Expr*)x), expr_new_integer(0) }, 3));
    expr_free(p);
    Expr* out = NULL;
    double cv;
    if (!reduce_contains_var(c, x) && !reduce_contains_var(d, x) &&
        expr_is_numeric_quantity(c) && rfb_num(c, &cv) && cv != 0.0) {
        /* A numeric coefficient with a parametric constant term (x > a):
         * the bound is -d/c, the relation flipped when c < 0. */
        Expr* b = eval_and_free(expr_new_function(expr_new_symbol(SYM_Together),
                      (Expr*[]){ rfb_eval2("Times", expr_new_integer(-1),
                                    rfb_eval2("Times", expr_copy(d),
                                              rfb_eval2("Power", expr_copy(c),
                                                        expr_new_integer(-1)))) }, 1));
        out = eval_and_free(expr_new_function(expr_new_symbol(cv > 0 ? rel : flip),
                  (Expr*[]){ expr_copy((Expr*)x), b }, 2));
    } else if (!reduce_contains_var(c, x) && !reduce_contains_var(d, x) &&
        !expr_is_numeric_quantity(c)) {
        /* c == 0 leaves d REL 0, which must be decided outright. */
        Expr* z = eval_and_free(expr_new_function(expr_new_symbol(rel),
                      (Expr*[]){ expr_copy(d), expr_new_integer(0) }, 2));
        if (is_sym(z, SYM_True) || is_sym(z, SYM_False)) {
            Expr* b = eval_and_free(expr_new_function(expr_new_symbol(SYM_Together),
                          (Expr*[]){ rfb_eval2("Times", expr_new_integer(-1),
                                        rfb_eval2("Times", expr_copy(d),
                                                  rfb_eval2("Power", expr_copy(c),
                                                            expr_new_integer(-1)))) }, 1));
            Expr* neg = expr_new_function(expr_new_symbol(SYM_And), (Expr*[]){
                expr_new_function(expr_new_symbol(SYM_Less), (Expr*[]){ expr_copy(c), expr_new_integer(0) }, 2),
                expr_new_function(expr_new_symbol(flip), (Expr*[]){ expr_copy((Expr*)x), expr_copy(b) }, 2) }, 2);
            Expr* pos = expr_new_function(expr_new_symbol(SYM_And), (Expr*[]){
                expr_new_function(expr_new_symbol(SYM_Greater), (Expr*[]){ expr_copy(c), expr_new_integer(0) }, 2),
                expr_new_function(expr_new_symbol(rel), (Expr*[]){ expr_copy((Expr*)x), expr_copy(b) }, 2) }, 2);
            Expr* br[3]; size_t nb = 0;
            br[nb++] = neg;
            if (is_sym(z, SYM_True))
                br[nb++] = expr_new_function(expr_new_symbol(SYM_Equal),
                               (Expr*[]){ expr_copy(c), expr_new_integer(0) }, 2);
            br[nb++] = pos;
            out = eval_and_free(expr_new_function(expr_new_symbol(SYM_Or), br, nb));
            expr_free(b);
        }
        expr_free(z);
    }
    expr_free(c); expr_free(d);
    return out;
}

/* (e) a quadratic c2 x^2 + c1 x + c0 == 0 over the reals with a numeric
 * c2 and parametric c1, c0: split on the sign of the discriminant --
 * Reduce[x^2 + a == 0, x, Reals] is
 * (a < 0 && (x == -Sqrt[-a] || x == Sqrt[-a])) || (a == 0 && x == 0)
 * (audit Reduce#4).  The conditions on the parameters are themselves
 * reduced; NULL when either does not reduce. */
static Expr* rfb_param_quadratic(const Expr* expr, const Expr* vars) {
    if (!is_head(expr, SYM_Equal) || expr->data.function.arg_count != 2) return NULL;
    const Expr* x = rfb_single_var(vars);
    if (!x) return NULL;
    Expr* p = eval_and_free(expr_new_function(expr_new_symbol(SYM_Expand),
                  (Expr*[]){ rfb_eval2("Plus", expr_copy(expr->data.function.args[0]),
                                rfb_eval2("Times", expr_new_integer(-1),
                                          expr_copy(expr->data.function.args[1]))) }, 1));
    Expr* deg = rfb_eval2("Exponent", expr_copy(p), expr_copy((Expr*)x));
    bool quad = deg->type == EXPR_INTEGER && deg->data.integer == 2;
    expr_free(deg);
    if (!quad) { expr_free(p); return NULL; }
    Expr* c[3];
    for (int k = 0; k < 3; k++)
        c[k] = eval_and_free(expr_new_function(expr_new_symbol(SYM_Coefficient),
                   (Expr*[]){ expr_copy(p), expr_copy((Expr*)x), expr_new_integer(k) }, 3));
    expr_free(p);
    double c2v;
    Expr* out = NULL;
    bool ok = !reduce_contains_var(c[0], x) && !reduce_contains_var(c[1], x) &&
              expr_is_numeric_quantity(c[2]) && rfb_num(c[2], &c2v) && c2v != 0.0 &&
              !(expr_is_numeric_quantity(c[0]) && expr_is_numeric_quantity(c[1]));
    if (ok) {
        /* the parameters: the free symbols of c1, c0 */
        Expr* pv = eval_and_free(expr_new_function(expr_new_symbol(SYM_Variables),
                       (Expr*[]){ rfb_eval2("Plus", expr_copy(c[0]), expr_copy(c[1])) }, 1));
        Expr* disc = eval_and_free(expr_new_function(expr_new_symbol(SYM_Expand),
            (Expr*[]){ rfb_eval2("Plus", rfb_eval2("Power", expr_copy(c[1]), expr_new_integer(2)),
                                 rfb_eval2("Times", expr_new_integer(-4),
                                           rfb_eval2("Times", expr_copy(c[2]), expr_copy(c[0])))) }, 1));
        Expr* cpos = rfb_reduce(rfb_eval2("Greater", expr_copy(disc), expr_new_integer(0)), pv, SYM_Reals);
        Expr* czero = rfb_reduce(rfb_eval2("Equal", expr_copy(disc), expr_new_integer(0)), pv, SYM_Reals);
        if (cpos && czero) {
            /* the two roots, the smaller first (c2 > 0: minus the root) */
            Expr* sq = rfb_eval2("Power", expr_copy(disc),
                                 expr_new_function(expr_new_symbol(SYM_Rational),
                                     (Expr*[]){ expr_new_integer(1), expr_new_integer(2) }, 2));
            Expr* inv2a = rfb_eval2("Power", rfb_eval2("Times", expr_new_integer(2), expr_copy(c[2])),
                                    expr_new_integer(-1));
            Expr* r[2];
            for (int k = 0; k < 2; k++) {
                int sgn = ((k == 0) ? -1 : 1) * (c2v > 0 ? 1 : -1);
                r[k] = eval_and_free(expr_new_function(expr_new_symbol(SYM_Expand),
                    (Expr*[]){ rfb_eval2("Times", expr_copy(inv2a),
                                   rfb_eval2("Plus", rfb_eval2("Times", expr_new_integer(-1), expr_copy(c[1])),
                                             rfb_eval2("Times", expr_new_integer(sgn), expr_copy(sq)))) }, 1));
            }
            Expr* r0 = eval_and_free(expr_new_function(expr_new_symbol(SYM_Expand),
                (Expr*[]){ rfb_eval2("Times", expr_new_integer(-1),
                               rfb_eval2("Times", expr_copy(c[1]), expr_copy(inv2a))) }, 1));
            Expr* two = expr_new_function(expr_new_symbol(SYM_Or), (Expr*[]){
                expr_new_function(expr_new_symbol(SYM_Equal), (Expr*[]){ expr_copy((Expr*)x), r[0] }, 2),
                expr_new_function(expr_new_symbol(SYM_Equal), (Expr*[]){ expr_copy((Expr*)x), r[1] }, 2) }, 2);
            Expr* b1 = expr_new_function(expr_new_symbol(SYM_And), (Expr*[]){ cpos, two }, 2);
            Expr* b2 = expr_new_function(expr_new_symbol(SYM_And), (Expr*[]){ czero,
                expr_new_function(expr_new_symbol(SYM_Equal), (Expr*[]){ expr_copy((Expr*)x), r0 }, 2) }, 2);
            out = eval_and_free(expr_new_function(expr_new_symbol(SYM_Or), (Expr*[]){ b1, b2 }, 2));
            cpos = czero = NULL;
            expr_free(sq); expr_free(inv2a);
        }
        if (cpos) expr_free(cpos);
        if (czero) expr_free(czero);
        expr_free(disc); expr_free(pv);
    }
    for (int k = 0; k < 3; k++) expr_free(c[k]);
    return out;
}

/* The machine value of a real numeric quantity (-Sqrt[2], 7/2, Pi). */
static bool rfb_num(const Expr* e, double* out) {
    if (numeric_machine_value(e, out)) return true;
    if (!expr_is_numeric_quantity(e)) return false;
    Expr* n = numericalize_machine_unplanned(e);
    bool ok = n && n->type == EXPR_REAL && isfinite(n->data.real);
    if (ok) *out = n->data.real;
    if (n) expr_free(n);
    return ok;
}

/* Hull [lo, hi] of the real set a Reduce answer in x describes: a chain
 * lo <= x <= hi, x == c, one-sided bounds intersected by And, and the hull
 * of an Or.  False when some part is not a finite bound on x. */
static bool rfb_bounds(const Expr* b, const Expr* x, double* lo, double* hi) {
    double v;
    if (is_head(b, SYM_Or)) {
        double L = HUGE_VAL, H = -HUGE_VAL;
        for (size_t i = 0; i < b->data.function.arg_count; i++) {
            double l2, h2;
            if (!rfb_bounds(b->data.function.args[i], x, &l2, &h2)) return false;
            if (l2 < L) L = l2;
            if (h2 > H) H = h2;
        }
        *lo = L; *hi = H;
        return b->data.function.arg_count > 0;
    }
    if (is_head(b, SYM_And)) {
        double L = -HUGE_VAL, H = HUGE_VAL;
        bool any = false;
        for (size_t i = 0; i < b->data.function.arg_count; i++) {
            const Expr* q = b->data.function.args[i];
            if (!reduce_contains_var(q, x)) continue;
            double l2 = -HUGE_VAL, h2 = HUGE_VAL;
            /* a one-sided bound is fine inside an And */
            if (q->type == EXPR_FUNCTION && q->data.function.arg_count == 2 &&
                (is_head(q, SYM_Less) || is_head(q, SYM_LessEqual) ||
                 is_head(q, SYM_Greater) || is_head(q, SYM_GreaterEqual))) {
                bool upper = is_head(q, SYM_Less) || is_head(q, SYM_LessEqual);
                const Expr* l = q->data.function.args[0];
                const Expr* r = q->data.function.args[1];
                if (expr_eq((Expr*)l, (Expr*)x) && rfb_num(r, &v)) {
                    if (upper) h2 = v; else l2 = v;
                } else if (expr_eq((Expr*)r, (Expr*)x) && rfb_num(l, &v)) {
                    if (upper) l2 = v; else h2 = v;
                } else return false;
            } else if (!rfb_bounds(q, x, &l2, &h2)) return false;
            if (l2 > L) L = l2;
            if (h2 < H) H = h2;
            any = true;
        }
        *lo = L; *hi = H;
        return any && L > -HUGE_VAL && H < HUGE_VAL;
    }
    if (is_head(b, SYM_Equal) && b->data.function.arg_count == 2 &&
        expr_eq(b->data.function.args[0], (Expr*)x) &&
        rfb_num(b->data.function.args[1], &v)) {
        *lo = *hi = v; return true;
    }
    if ((is_head(b, SYM_Less) || is_head(b, SYM_LessEqual)) && b->data.function.arg_count == 3 &&
        expr_eq(b->data.function.args[1], (Expr*)x)) {
        double l, h;
        if (!rfb_num(b->data.function.args[0], &l) ||
            !rfb_num(b->data.function.args[2], &h)) return false;
        *lo = l; *hi = h; return true;
    }
    if (is_head(b, SYM_Inequality) && b->data.function.arg_count == 5 &&
        expr_eq(b->data.function.args[2], (Expr*)x)) {
        double l, h;
        if (!rfb_num(b->data.function.args[0], &l) ||
            !rfb_num(b->data.function.args[4], &h)) return false;
        *lo = l; *hi = h; return true;
    }
    return false;
}

#define RFB_INT_MAX_POINTS 20000

/* The integer points of `stmt` in vars[k..n), each a conjunction
 * x1 == c1 && ...; appended to *out.  The range of vars[k] is the real hull
 * of Exists[rest, stmt] (or, when that stays unevaluated, of the plain
 * inequality conjuncts -- a superset); every candidate is checked against
 * the full statement.  False when a range cannot be bounded or a
 * substituted statement is not decided. */
static bool rfb_int_points(Expr* stmt, Expr** vl, int k, int nv, Expr** fixed,
                           Expr*** out, size_t* nout, size_t* cap, size_t* budget) {
    if (k == nv) {
        Expr* t = evaluate(stmt);
        bool tv = is_sym(t, SYM_True), fv = is_sym(t, SYM_False);
        expr_free(t);
        if (!tv && !fv) return false;
        if (tv) {
            Expr** eqs = malloc((size_t)nv * sizeof(Expr*));
            for (int i = 0; i < nv; i++)
                eqs[i] = expr_new_function(expr_new_symbol(SYM_Equal),
                             (Expr*[]){ expr_copy(vl[i]), expr_copy(fixed[i]) }, 2);
            Expr* pt = (nv == 1) ? eqs[0] : expr_new_function(expr_new_symbol(SYM_And), eqs, (size_t)nv);
            free(eqs);
            if (*nout == *cap) { *cap = *cap ? 2 * *cap : 16; *out = realloc(*out, *cap * sizeof(Expr*)); }
            (*out)[(*nout)++] = pt;
        }
        return true;
    }
    Expr* x = vl[k];
    Expr* body = expr_copy(stmt);
    if (k + 1 < nv) {
        Expr** rest = malloc((size_t)(nv - k - 1) * sizeof(Expr*));
        for (int i = k + 1; i < nv; i++) rest[i - k - 1] = expr_copy(vl[i]);
        Expr* rl = expr_new_function(expr_new_symbol(SYM_List), rest, (size_t)(nv - k - 1));
        free(rest);
        body = expr_new_function(expr_new_symbol(SYM_Exists), (Expr*[]){ rl, body }, 2);
    }
    Expr* b = rfb_reduce(body, x, SYM_Reals);
    if (!b && is_head(stmt, SYM_And)) {
        /* bounds from the inequality conjuncts alone */
        size_t m = stmt->data.function.arg_count, j = 0;
        Expr** ineq = malloc(m * sizeof(Expr*));
        for (size_t i = 0; i < m; i++) {
            Expr* q = stmt->data.function.args[i];
            if (is_head(q, SYM_Less) || is_head(q, SYM_LessEqual) || is_head(q, SYM_Greater) ||
                is_head(q, SYM_GreaterEqual) || is_head(q, SYM_Inequality))
                ineq[j++] = expr_copy(q);
        }
        if (j > 0 && k + 1 == nv) {
            Expr* conj = (j == 1) ? ineq[0] : expr_new_function(expr_new_symbol(SYM_And), ineq, j);
            b = rfb_reduce(conj, x, SYM_Reals);
        } else {
            for (size_t i = 0; i < j; i++) expr_free(ineq[i]);
        }
        free(ineq);
    }
    if (!b) return false;
    if (is_sym(b, SYM_False)) { expr_free(b); return true; }
    double lo, hi;
    bool bounded = rfb_bounds(b, x, &lo, &hi);
    expr_free(b);
    if (!bounded || !(hi - lo < (double)RFB_INT_MAX_POINTS)) return false;
    double flo = floor(lo), fhi = ceil(hi);
    for (double kv = flo; kv <= fhi; kv += 1.0) {
        if (*budget == 0) return false;
        (*budget)--;
        Expr* kval = expr_new_integer((int64_t)kv);
        Expr* rule = expr_new_function(expr_new_symbol(SYM_Rule),
                         (Expr*[]){ expr_copy(x), expr_copy(kval) }, 2);
        Expr* sk = rfb_eval2("ReplaceAll", expr_copy(stmt), rule);
        fixed[k] = kval;
        bool ok = rfb_int_points(sk, vl, k + 1, nv, fixed, out, nout, cap, budget);
        expr_free(sk);
        expr_free(kval);
        fixed[k] = NULL;
        if (!ok) return false;
    }
    return true;
}

/* (d) a bounded statement over the integers: enumerate its lattice points --
 * Reduce[Mod[x, 3] == 1 && 0 < x < 10, x, Integers] is
 * x == 1 || x == 4 || x == 7. */
static Expr* rfb_integer_enumerate(const Expr* expr, const Expr* vars) {
    int nv = 0;
    Expr** vl = collect_vars((Expr*)vars, &nv);
    if (!vl || nv < 1 || nv > 4) { free(vl); return NULL; }
    for (int i = 0; i < nv; i++) if (vl[i]->type != EXPR_SYMBOL) { free(vl); return NULL; }
    Expr** fixed = calloc((size_t)nv, sizeof(Expr*));
    Expr** pts = NULL; size_t np = 0, cap = 0, budget = RFB_INT_MAX_POINTS;
    bool ok = rfb_int_points((Expr*)expr, vl, 0, nv, fixed, &pts, &np, &cap, &budget);
    free(fixed); free(vl);
    Expr* out = NULL;
    if (ok) {
        if (np == 0) out = expr_new_symbol(SYM_False);
        else if (np == 1) { out = pts[0]; np = 0; }
        else { out = expr_new_function(expr_new_symbol(SYM_Or), pts, np); np = 0; }
    }
    for (size_t i = 0; i < np; i++) expr_free(pts[i]);
    free(pts);
    return out;
}

/* An integer bound of the exact real `a`, evaluated: the least integer above
 * (above = true) or the greatest below, strictly when `strict`.  NULL when it
 * does not evaluate to an integer. */
static Expr* rfb_round_bound(const Expr* a, bool above, bool strict) {
    Expr* r;
    if (above)
        r = strict ? eval_and_free(expr_new_function(expr_new_symbol(SYM_Plus),
                         (Expr*[]){ eval_and_free(expr_new_function(expr_new_symbol(SYM_Floor),
                             (Expr*[]){ expr_copy((Expr*)a) }, 1)), expr_new_integer(1) }, 2))
                   : eval_and_free(expr_new_function(expr_new_symbol(SYM_Ceiling),
                         (Expr*[]){ expr_copy((Expr*)a) }, 1));
    else
        r = strict ? eval_and_free(expr_new_function(expr_new_symbol(SYM_Plus),
                         (Expr*[]){ eval_and_free(expr_new_function(expr_new_symbol(SYM_Ceiling),
                             (Expr*[]){ expr_copy((Expr*)a) }, 1)), expr_new_integer(-1) }, 2))
                   : eval_and_free(expr_new_function(expr_new_symbol(SYM_Floor),
                         (Expr*[]){ expr_copy((Expr*)a) }, 1));
    if (r && expr_is_integer_like(r)) return r;
    expr_free(r);
    return NULL;
}

/* Read one interval of a univariate real answer: x == c, x op a, a op x, or
 * a chain a op x op b (Inequality or a 3-argument relation).  Sets the
 * bounds it has (owned) and their strictness; false when not an interval. */
static bool rfb_interval(const Expr* d, const Expr* x, Expr** lo, bool* slo,
                         Expr** hi, bool* shi, Expr** pt) {
    *lo = *hi = *pt = NULL;
    *slo = *shi = false;
    if (is_head(d, SYM_Equal) && d->data.function.arg_count == 2 &&
        expr_eq(d->data.function.args[0], x) && !reduce_contains_var(d->data.function.args[1], x)) {
        *pt = expr_copy(d->data.function.args[1]);
        return true;
    }
    /* a chain, as (operand, relation) pairs */
    const Expr* ops[3];
    const char* rels[2];
    size_t no = 0;
    if (is_head(d, SYM_Inequality) && d->data.function.arg_count == 5) {
        for (size_t i = 0; i < 5; i += 2) ops[no++] = d->data.function.args[i];
        for (size_t i = 0; i < 2; i++) {
            const Expr* r = d->data.function.args[2 * i + 1];
            if (r->type != EXPR_SYMBOL) return false;
            rels[i] = r->data.symbol.name;
        }
    } else if (d->type == EXPR_FUNCTION && d->data.function.head->type == EXPR_SYMBOL &&
               (d->data.function.arg_count == 2 || d->data.function.arg_count == 3)) {
        const char* h = d->data.function.head->data.symbol.name;
        if (h != SYM_Less && h != SYM_LessEqual && h != SYM_Greater && h != SYM_GreaterEqual)
            return false;
        for (size_t i = 0; i < d->data.function.arg_count; i++) ops[no++] = d->data.function.args[i];
        rels[0] = rels[1] = h;
    } else return false;
    size_t xi = no;
    for (size_t i = 0; i < no; i++) if (expr_eq(ops[i], x)) xi = i;
    if (xi == no) return false;
    for (size_t i = 0; i < no; i++)
        if (i != xi && reduce_contains_var(ops[i], x)) return false;
    for (size_t i = 0; i + 1 < no; i++) {
        const char* r = rels[i];
        if (r != SYM_Less && r != SYM_LessEqual && r != SYM_Greater && r != SYM_GreaterEqual)
            return false;
        bool strict = r == SYM_Less || r == SYM_Greater;
        bool increasing = r == SYM_Less || r == SYM_LessEqual;   /* ops[i] below ops[i+1] */
        const Expr* other = (i == xi) ? ops[i + 1] : (i + 1 == xi) ? ops[i] : NULL;
        if (!other) continue;
        /* is `other` a lower bound of x? */
        bool lower = (i + 1 == xi) ? increasing : !increasing;
        Expr** slot = lower ? lo : hi;
        if (*slot) { expr_free(*lo); expr_free(*hi); *lo = *hi = NULL; return false; }
        *slot = expr_copy((Expr*)other);
        if (lower) *slo = strict; else *shi = strict;
    }
    return *lo || *hi;
}

/* (e) a univariate statement over the integers whose real solution set is a
 * union of intervals: each interval's integers -- Reduce[Pi k > 1, k,
 * Integers] is k >= 1, Reduce[k^2 > 2, k, Integers] k <= -2 || k >= 2.  The
 * real answer comes from Reduce over the Reals; endpoints may be any exact
 * reals Floor/Ceiling evaluate.  A bounded interval lists its points. */
static Expr* rfb_integer_from_reals(const Expr* expr, const Expr* vars) {
    const Expr* x = rfb_single_var(vars);
    if (!x) return NULL;
    Expr* r = rfb_reduce(expr_copy((Expr*)expr), x, SYM_Reals);
    if (!r) return NULL;
    if (eval_is_inflight_unwind(r)) return r;
    if (is_sym(r, SYM_False)) return r;
    const Expr* const* ds = is_head(r, SYM_Or) ? (const Expr* const*)r->data.function.args
                                               : (const Expr* const*)&r;
    size_t nd = is_head(r, SYM_Or) ? r->data.function.arg_count : 1;
    size_t cap = 8, np = 0;
    Expr** pieces = (Expr**)malloc(cap * sizeof(Expr*));
    bool ok = true;
    for (size_t i = 0; i < nd && ok; i++) {
        Expr *lo, *hi, *pt;
        bool slo, shi;
        if (!rfb_interval(ds[i], x, &lo, &slo, &hi, &shi, &pt)) { ok = false; break; }
        if (pt) {
            Expr* iq = eval_and_free(expr_new_function(expr_new_symbol(SYM_IntegerQ),
                (Expr*[]){ expr_copy(pt) }, 1));
            Expr* ev = eval_and_free(expr_new_function(expr_new_symbol(SYM_Element),
                (Expr*[]){ expr_copy(pt), expr_new_symbol(SYM_Integers) }, 2));
            if (is_sym(iq, SYM_True) || is_sym(ev, SYM_True)) {
                if (np == cap) { cap *= 2; pieces = (Expr**)realloc(pieces, cap * sizeof(Expr*)); }
                pieces[np++] = expr_new_function(expr_new_symbol(SYM_Equal),
                    (Expr*[]){ expr_copy((Expr*)x), expr_copy(pt) }, 2);
            } else if (!is_sym(ev, SYM_False)) ok = false;
            expr_free(iq); expr_free(ev); expr_free(pt);
            continue;
        }
        Expr* L = lo ? rfb_round_bound(lo, true, slo) : NULL;
        Expr* U = hi ? rfb_round_bound(hi, false, shi) : NULL;
        if ((lo && !L) || (hi && !U)) ok = false;
        expr_free(lo); expr_free(hi);
        if (ok && L && U) {
            double dl, du;
            if (!rfb_num(L, &dl) || !rfb_num(U, &du) || du - dl >= (double)RFB_INT_MAX_POINTS) ok = false;
            else for (double kv = dl; kv <= du; kv += 1.0) {
                if (np == cap) { cap *= 2; pieces = (Expr**)realloc(pieces, cap * sizeof(Expr*)); }
                pieces[np++] = expr_new_function(expr_new_symbol(SYM_Equal),
                    (Expr*[]){ expr_copy((Expr*)x), expr_new_integer((int64_t)kv) }, 2);
            }
        } else if (ok) {
            if (np == cap) { cap *= 2; pieces = (Expr**)realloc(pieces, cap * sizeof(Expr*)); }
            pieces[np++] = L ? expr_new_function(expr_new_symbol(SYM_GreaterEqual),
                                   (Expr*[]){ expr_copy((Expr*)x), expr_copy(L) }, 2)
                             : expr_new_function(expr_new_symbol(SYM_LessEqual),
                                   (Expr*[]){ expr_copy((Expr*)x), expr_copy(U) }, 2);
        }
        expr_free(L); expr_free(U);
    }
    expr_free(r);
    if (!ok) {
        for (size_t i = 0; i < np; i++) expr_free(pieces[i]);
        free(pieces);
        return NULL;
    }
    Expr* out = eval_and_free(expr_new_function(expr_new_symbol(SYM_Or), pieces, np));
    free(pieces);
    return out;
}

static Expr* reduce_fallbacks(Expr* res) {
    if (!res || res->type != EXPR_FUNCTION) return NULL;
    size_t argc = res->data.function.arg_count;
    if (argc < 2 || argc > 3) return NULL;
    Expr* expr = res->data.function.args[0];
    Expr* vars = res->data.function.args[1];
    const Expr* dom = argc == 3 ? res->data.function.args[2] : NULL;
    if (dom && dom->type != EXPR_SYMBOL) return NULL;
    if (!reduce_valid_vars(vars)) return NULL;
    const char* d = dom ? dom->data.symbol.name : NULL;
    if (!d || d == SYM_Complexes) {
        Expr* r = rfb_unequal(expr, vars);
        if (!r) r = rfb_product_zero(expr, vars);
        return r;
    }
    if (d == SYM_Reals) {
        Expr* r = rfb_linear_param_ineq(expr, vars);
        if (!r) r = rfb_param_quadratic(expr, vars);
        return r;
    }
    if (d == SYM_Integers) {
        Expr* r = rfb_integer_enumerate(expr, vars);
        if (!r) r = rfb_integer_from_reals(expr, vars);
        return r;
    }
    return NULL;
}

/* Element[vars, Reals] over a statement whose values may be non-real (Log,
 * a fractional power): the variables are real, the function values need not
 * be.  Two shapes are decided (est is consumed, edom is NULL here):
 *   - only inequalities, and no head that is real at non-real arguments
 *     (Abs, Re, Im, Arg, Conjugate): an inequality compares real quantities,
 *     so the statement is the same over the Reals domain;
 *   - otherwise, the Complexes answer when it is a disjunction of points
 *     v == value, keeping the points with a provably real value.
 * NULL (unevaluated) in every other case, or when a value's reality is
 * undecided. */
static bool reduce_er_has_complex_real_head(const Expr* e) {
    if (!e || e->type != EXPR_FUNCTION) return false;
    if (is_head(e, SYM_Abs) || is_head(e, SYM_Re) || is_head(e, SYM_Im)
        || is_head(e, SYM_Arg) || is_head(e, SYM_Conjugate)) return true;
    for (size_t i = 0; i < e->data.function.arg_count; i++)
        if (reduce_er_has_complex_real_head(e->data.function.args[i])) return true;
    return false;
}

static bool reduce_er_only_ineqs(const Expr* e) {
    if (is_head(e, SYM_And) || is_head(e, SYM_List)) {
        for (size_t i = 0; i < e->data.function.arg_count; i++)
            if (!reduce_er_only_ineqs(e->data.function.args[i])) return false;
        return true;
    }
    return is_head(e, SYM_Less) || is_head(e, SYM_Greater) || is_head(e, SYM_LessEqual)
        || is_head(e, SYM_GreaterEqual) || is_head(e, SYM_Inequality);
}

static int reduce_er_value_real(const Expr* v) {   /* 1 real, 0 non-real, -1 undecided */
    Expr* im = eval_and_free(expr_new_function(expr_new_symbol(SYM_Im),
                                               (Expr*[]){ expr_copy((Expr*)v) }, 1));
    Expr* z = eval_and_free(expr_new_function(expr_new_symbol(SYM_PossibleZeroQ),
                                              (Expr*[]){ expr_copy(im) }, 1));
    int r = -1;
    if (is_sym(z, SYM_True)) r = 1;
    else {
        Expr* nq = eval_and_free(expr_new_function(expr_new_symbol(SYM_NumericQ),
                                                   (Expr*[]){ expr_copy(im) }, 1));
        if (is_sym(nq, SYM_True) && is_sym(z, SYM_False)) r = 0;
        expr_free(nq);
    }
    expr_free(im); expr_free(z);
    return r;
}

static Expr* reduce_element_reals(Expr* est, const Expr* vars, Expr* edom) {
    expr_free(edom);
    if (reduce_er_only_ineqs(est) && !reduce_er_has_complex_real_head(est)) {
        Expr* call = expr_new_function(expr_new_symbol(SYM_Reduce),
            (Expr*[]){ est, expr_copy((Expr*)vars), expr_new_symbol(SYM_Reals) }, 3);
        return call;
    }
    Expr* r = eval_and_free(expr_new_function(expr_new_symbol(SYM_Reduce),
                  (Expr*[]){ est, expr_copy((Expr*)vars) }, 2));
    if (is_sym(r, SYM_False)) return r;
    size_t n = is_head(r, SYM_Or) ? r->data.function.arg_count : 1;
    Expr** kept = (Expr**)malloc(sizeof(Expr*) * n);
    size_t nk = 0;
    bool ok = true;
    for (size_t i = 0; i < n && ok; i++) {
        const Expr* d = is_head(r, SYM_Or) ? r->data.function.args[i] : r;
        if (!is_head(d, SYM_Equal) || d->data.function.arg_count != 2
            || d->data.function.args[0]->type != EXPR_SYMBOL
            || reduce_contains_var(d->data.function.args[1], d->data.function.args[0])) {
            ok = false;
            break;
        }
        int re = reduce_er_value_real(d->data.function.args[1]);
        if (re < 0) ok = false;
        else if (re == 1) kept[nk++] = expr_copy((Expr*)d);
    }
    expr_free(r);
    if (!ok) {
        for (size_t i = 0; i < nk; i++) expr_free(kept[i]);
        free(kept);
        return NULL;
    }
    Expr* out = (nk == 0) ? expr_new_symbol(SYM_False)
              : (nk == 1) ? kept[0]
              : expr_new_function(expr_new_symbol(SYM_Or), kept, nk);
    free(kept);
    return out;
}

Expr* builtin_reduce(Expr* res) {
    /* Its condition logic is written against Inequality: a same-operator
     * chain (0 <= x <= 10, parsed as LessEqual[0, x, 10]) is read as one. */
    { Expr* cc = solver_equations_call(res, 0); if (cc) return cc; }
    /* Element conditions naming every variable are the domain argument when
     * the two mean the same (solve_canon_element_domain); the rewritten call
     * is re-evaluated. */
    if (res && res->type == EXPR_FUNCTION && res->data.function.arg_count >= 2
        && !reduce_is_domain_symbol(res->data.function.args[1])
        && reduce_valid_vars(res->data.function.args[1])) {
        size_t argc = res->data.function.arg_count;
        const Expr* dom = (argc >= 3 && reduce_is_domain_symbol(res->data.function.args[2]))
                        ? res->data.function.args[2] : NULL;
        size_t rest = dom ? 3 : 2;
        Expr *est = NULL, *edom = NULL;
        bool real_filter = false;
        if (solve_canon_element_domain(res->data.function.args[0], res->data.function.args[1],
                                       dom, &est, &edom, &real_filter)) {
            if (real_filter) {
                Expr* r = reduce_element_reals(est, res->data.function.args[1], edom);
                if (r) return r;
            } else {
                Expr** na = (Expr**)malloc((argc + 1) * sizeof(Expr*));
                size_t w = 0;
                na[w++] = est;
                na[w++] = expr_copy(res->data.function.args[1]);
                na[w++] = edom;
                for (size_t i = rest; i < argc; i++) na[w++] = expr_copy(res->data.function.args[i]);
                Expr* call = expr_new_function(expr_copy(res->data.function.head), na, w);
                free(na);
                return call;
            }
        }
    }
    /* A real n-th root Surd[g, n] of a variable-dependent g: an auxiliary
     * unknown under Exists, over the Reals (solve_surd.h).  The rewritten
     * call is re-evaluated. */
    { Expr* sr = reduce_surd(res); if (sr) return sr; }
    if (res && res->type == EXPR_FUNCTION && res->data.function.arg_count >= 1) {
        bool reals = false;
        for (size_t i = 1; i < res->data.function.arg_count; i++) {
            const Expr* d = res->data.function.args[i];
            if (d->type == EXPR_SYMBOL && d->data.symbol.name == SYM_Reals) reals = true;
        }
        Expr* folded = reduce_fold_not_relations(res->data.function.args[0], reals);
        if (folded) {
            expr_free(res->data.function.args[0]);
            res->data.function.args[0] = folded;
        }
        /* A quantifier inside And/Or/Not is eliminated first, then the
         * quantifier-free statement is reduced (audit ForAll#1). */
        {
            Expr* d = NULL;
            for (size_t i = 2; i < res->data.function.arg_count; i++)
                if (res->data.function.args[i]->type == EXPR_SYMBOL &&
                    (res->data.function.args[i]->data.symbol.name == SYM_Reals ||
                     res->data.function.args[i]->data.symbol.name == SYM_Complexes))
                    d = res->data.function.args[i];
            Expr* q = reduce_qe_eliminate_inner(res->data.function.args[0], d);
            if (q) {
                expr_free(res->data.function.args[0]);
                res->data.function.args[0] = q;
            }
        }
    }
    mth_msg_ifun_suppress_push();
    Expr* out = NULL;
    /* A Boolean combination of univariate polynomial (in)equations over the
     * Complexes: the gcd-free-basis decision procedure (reduce_cxbool.h). */
    if (res && res->type == EXPR_FUNCTION
        && (res->data.function.arg_count == 2
            || (res->data.function.arg_count == 3
                && is_sym(res->data.function.args[2], SYM_Complexes)))
        && !reduce_is_domain_symbol(res->data.function.args[1]))
        out = reduce_cx_boolean(res->data.function.args[0], res->data.function.args[1]);
    if (!out) out = reduce_impl(res);
    if (!out) out = reduce_fallbacks(res);
    mth_msg_ifun_suppress_pop();
    return out;
}

static Expr* reduce_impl(Expr* res) {
    if (!res || res->type != EXPR_FUNCTION) return NULL;
    size_t argc = res->data.function.arg_count;
    if (argc < 1) return NULL;   /* M1: Reduce[expr] (1-arg) infers its variables */

    /* Peel trailing option Rules; the first non-option arg from the end marks
     * the end of the positional args (expr, vars, [dom]).  A trailing
     * Rule[sym,_] whose name is not a known Reduce option is a syntax error. */
    size_t pos_end = argc;
    while (pos_end > 0) {
        Expr* a = res->data.function.args[pos_end - 1];
        if (a->type == EXPR_FUNCTION
            && a->data.function.head->type == EXPR_SYMBOL
            && (a->data.function.head->data.symbol.name == SYM_Rule
                || a->data.function.head->data.symbol.name == SYM_RuleDelayed)
            && a->data.function.arg_count == 2
            && a->data.function.args[0]->type == EXPR_SYMBOL) {
            const char* name = a->data.function.args[0]->data.symbol.name;
            if (is_reduce_option_name(name)) { pos_end--; continue; }
            warn_reduce_bad_option(res, a);
            return NULL;
        }
        break;
    }
    if (pos_end < 1 || pos_end > 3) return NULL;

    ReduceOpts opts;
    reduce_opts_default(&opts);
    for (size_t i = pos_end; i < argc; i++) {
        Expr* a = res->data.function.args[i];
        if (reduce_is_option_arg(a)) reduce_apply_option(a, &opts);
    }

    Expr* expr = res->data.function.args[0];
    Expr* vars = NULL;
    Expr* dom  = NULL;
    /* M1: synthetic var-list inferred from `expr` when none was given.  Owned
     * temporary -- freed on EVERY return path below that also frees owned_list. */
    Expr* owned_vars = NULL;

    if (pos_end >= 3) {
        /* Reduce[expr, vars, dom] -- explicit var list and domain (unchanged). */
        vars = res->data.function.args[1];
        dom  = res->data.function.args[2];
    } else if (pos_end == 2) {
        /* Reduce[expr, vars]  OR  Reduce[expr, dom]: a domain symbol in the
         * second slot is the domain (infer vars); anything else is the vars. */
        Expr* a1 = res->data.function.args[1];
        if (reduce_is_domain_symbol(a1)) dom = a1;
        else                             vars = a1;
    }
    /* pos_end == 1: Reduce[expr] -- vars inferred, dom defaulted (NULL). */

    if (vars) {
        if (!reduce_valid_vars(vars)) { warn_reduce_ivar(vars); return NULL; }
    } else {
        /* Infer the free variables.  An empty list (constant statement) flows
         * through so the True/False short-circuits below still decide it. */
        vars = owned_vars = reduce_infer_var_list(expr);
        if (!vars) return NULL;   /* allocation failure only */
    }

    /* A list of statements in the `expr` slot is their conjunction, exactly as
     * in Mathematica: Reduce[{e1, e2, ...}, vars] == Reduce[e1 && e2 && ..., vars].
     * Rewrite the List into an And of (copies of) its elements so the rest of
     * the pipeline sees a single logical statement.  `owned_list` is a new owned
     * temporary (like `owned_pre` below) and must be freed on every return path
     * reachable from here; expr_copy is a refcount bump, so freeing it only
     * drops this reference.  Mirrors reduce_int.c's (n==1 ? parts[0] : And) idiom. */
    Expr* owned_list = NULL;
    if (is_head(expr, SYM_List) && expr->data.function.arg_count == 0) {
        expr_free(owned_vars);           /* the empty conjunction */
        return expr_new_symbol(SYM_True);
    }
    if (is_head(expr, SYM_List) && expr->data.function.arg_count >= 1) {
        size_t nl = expr->data.function.arg_count;
        Expr** parts = malloc(nl * sizeof(Expr*));
        for (size_t i = 0; i < nl; i++)
            parts[i] = expr_copy(expr->data.function.args[i]);
        owned_list = (nl == 1) ? parts[0]
                   : expr_new_function(expr_new_symbol(SYM_And), parts, nl);
        free(parts);   /* expr_new_function memcpy's the array and adopts the elements */
        expr = owned_list;
    }

    /* Reduce does not hold its args: `expr` arrives already evaluated, so a
     * decidable statement is frequently already True/False here. */
    if (is_sym(expr, SYM_True))  { expr_free(owned_list); expr_free(owned_vars); return expr_new_symbol(SYM_True); }
    if (is_sym(expr, SYM_False)) { expr_free(owned_list); expr_free(owned_vars); return expr_new_symbol(SYM_False); }

    /* Phase 7: a top-level Exists / ForAll makes this a quantifier-elimination
     * problem -- eliminate the bound variables and reduce over the remaining
     * free ones.  A NULL / Reals domain proceeds; another explicit domain
     * declines (leaving the input unevaluated). */
    if (is_head(expr, SYM_Exists) || is_head(expr, SYM_ForAll)) {
        Expr* r = reduce_qe_dispatch(expr, dom);   /* borrows expr */
        expr_free(owned_list);
        expr_free(owned_vars);
        return r;
    }

    /* Modulus -> p (p != 0): residue enumeration over Z/pZ overrides the
     * domain.  Reuses Solve's modular engine and reformats the result; a
     * symbolic / out-of-range modulus makes it decline (unevaluated). */
    if (opts.modulus) {
        Expr* r = reduce_modular(expr, vars, &opts);   /* borrows expr */
        expr_free(owned_list);
        expr_free(owned_vars);
        return r;
    }

    /* No domain and an inequality: real only what appears algebraically in
     * the inequalities (see reduce_cx_ineq). */
    if (dom == NULL) {
        bool handled = false;
        Expr* r = reduce_cx_ineq(expr, vars, &handled);
        if (handled) {
            expr_free(owned_list);
            expr_free(owned_vars);
            return r;
        }
    }

    int nv = 0;
    Expr** vlist = collect_vars(vars, &nv);

    /* The equation as it stands BEFORE the realfn rewrite below reassigns
     * `expr`.  A single invertible transcendental equation (Log/Exp/inverse-
     * trig over the sole variable) is force-routed to the Reals sign-diagram
     * engines, which invert real-domain identities (Log[x^2]==2Log[-x] -> x<0)
     * but decline the genuinely invertible ones; those get a Solve-based
     * fallback in the Reals branch, and this borrowed pointer feeds it the
     * un-rewritten residual.  Owned by `res` (or `owned_list`), alive until
     * return. */
    const Expr* orig_eq = expr;

    /* Phase 9: a univariate statement built from Abs / real radicals / Log /
     * bounded-domain inverse-trig / Floor / Mod is a real-domain object.  Route
     * it to the Reals, and rewrite Abs (sign-split), Mod->Floor and isolated
     * integer-part relations away so the sign-diagram engines can consume it. */
    bool force_reals = false;
    Expr* owned_pre = NULL;
    bool reals_dom = (dom == NULL
                      || (dom->type == EXPR_SYMBOL && dom->data.symbol.name == SYM_Reals));

    /* An ordering inequality between non-real quantities: split it into its
     * real meaning (see reduce_split_complex_ineqs) and reduce that, or leave
     * the call unevaluated -- never hand it to the real-valued engines. */
    if (reals_dom) {
        bool had = false;
        Expr* split = reduce_split_complex_ineqs(expr, &had);
        if (had) {
            Expr* out = NULL;
            if (split) {
                Expr* r = eval_and_free(expr_new_function(expr_new_symbol(SYM_Reduce),
                    (Expr*[]){ split, expr_copy((Expr*)vars), expr_new_symbol(SYM_Reals) }, 3));
                if (is_head(r, SYM_Reduce)) expr_free(r);
                else out = r;
            }
            free(vlist);
            expr_free(owned_list);
            expr_free(owned_vars);
            return out;
        }
        expr_free(split);
    }
    /* ... but not a single holomorphic equation over the default domain: its
     * solutions may be non-real (Log[x] == I Pi at x = -1, Sqrt[x] == I at
     * x = -1), which the real sign diagram cannot see -- it answered False.
     * That equation stays on the Complexes path and is inverted on the
     * principal branches by Solve (reduce_has_inverse_head below). */
    bool cx_analytic_eq = dom == NULL && nv == 1
                       && reduce_stmt_is_analytic_equation(expr, vlist[0]);
    if (nv == 1 && reals_dom && !cx_analytic_eq && reduce_stmt_has_realfn(expr, vlist[0])) {
        force_reals = true;
        bool changed = false;
        Expr* pre = reduce_realfn_preprocess(expr, vlist[0], &changed);
        if (pre) { owned_pre = pre; expr = pre; }
    } else if (nv >= 2 && reals_dom && (reduce_stmt_has_piecewise(expr, vlist, nv)
                                        || reduce_stmt_has_radical(expr, vlist, nv)
                                        || reduce_stmt_has_fraction(expr, vlist, nv))) {
        /* Multivariate piecewise (Max/Min/Abs/Piecewise/...), real radicals
         * (Sqrt[u]) and/or rational atoms (p/q): case-split the selectors into
         * polynomial branches, rationalize the radicals, and clear variable
         * denominators into polynomial constraints, then let Fourier-Motzkin /
         * CAD solve over the Reals (otherwise a variable-denominator atom is
         * declined by the engines' nonconst_denom backstop). */
        force_reals = true;
        bool changed = false;
        Expr* pre = reduce_piecewise_preprocess(expr, vlist, nv, &changed);
        if (pre) { owned_pre = pre; expr = pre; }
    }

    /* Normalise the input logical combination into DNF, then run the
     * constant-atom simplifier. */
    bool ok = true;
    RForm* f = reduce_form_from_expr(expr, vlist, nv, &ok);
    if (!ok) { rform_free(f); free(vlist); expr_free(owned_pre); expr_free(owned_list); expr_free(owned_vars); return NULL; }

    rform_simplify(f, vlist, nv);

    Expr* out = NULL;
    if (f->is_true)      out = expr_new_symbol(SYM_True);
    else if (f->n == 0)  out = expr_new_symbol(SYM_False);
    else {
        /* Ordering inequalities (< <= > >=, canonicalised to R_LT/R_LE) are only
         * meaningful over an ordered field, so a statement that contains one and
         * was given no explicit domain defaults to the Reals -- matching
         * Mathematica.  Equations and Unequal (!=) remain over the default
         * Complexes. */
        bool default_reals = force_reals;
        /* An explicit Complexes domain where every variable is pinned real is
         * a real problem: an ordering inequality asserts its value real, so an
         * atom linear in one variable alone (x > 0, 2 x + 1 <= 3) makes that
         * variable real, and x > 0 && y < 0 && x == y is False, as in the
         * reference.  x^2 < 1 or x + y > 0 pin nothing (x = I satisfies the
         * first), so those stay on the Complexes path. */
        if (!default_reals && dom && dom->type == EXPR_SYMBOL &&
            dom->data.symbol.name == SYM_Complexes) {
            bool all_ordered = nv > 0;
            for (int v = 0; v < nv && all_ordered; v++) {
                bool seen = false;
                for (int i = 0; i < f->n && !seen; i++)
                    for (int k = 0; k < f->c[i]->n && !seen; k++)
                        if ((f->c[i]->a[k].rel == R_LT || f->c[i]->a[k].rel == R_LE) &&
                            reduce_real_linear_in(f->c[i]->a[k].poly, vlist[v]))
                            seen = true;
                all_ordered = seen;
            }
            if (all_ordered) default_reals = true;
        }
        if (dom == NULL && !default_reals) {
            for (int i = 0; i < f->n && !default_reals; i++)
                for (int k = 0; k < f->c[i]->n; k++)
                    if (f->c[i]->a[k].rel == R_LT || f->c[i]->a[k].rel == R_LE) {
                        default_reals = true;
                        break;
                    }
        }

        /* Phase 1: a single univariate polynomial equation over Complexes gets
         * its complete (parametric) solution set.  Everything else still needs a
         * per-domain engine not yet wired (Phases 2+) -- leave it unevaluated. */
        bool complexes = !default_reals && ((dom == NULL)
            || (dom->type == EXPR_SYMBOL && dom->data.symbol.name == SYM_Complexes));
        bool reals = default_reals || (dom && dom->type == EXPR_SYMBOL
                      && dom->data.symbol.name == SYM_Reals);
        bool integers = (dom && dom->type == EXPR_SYMBOL
                         && (dom->data.symbol.name == SYM_Integers
                             || dom->data.symbol.name == SYM_Rationals));
        if (integers) {
            /* Phase 5: Integers / Rationals via the Diophantine engine. */
            out = reduce_integers(expr, vars, f, vlist, nv, dom, &opts);
        } else if (complexes) {
            /* Over Complexes only equations are meaningful. */
            bool all_eq = true;
            for (int i = 0; i < f->n && all_eq; i++)
                for (int k = 0; k < f->c[i]->n; k++)
                    if (f->c[i]->a[k].rel != R_EQ) { all_eq = false; break; }
            if (nv == 1 && f->n == 1 && f->c[0]->n == 1 && all_eq) {
                const Expr* apoly = f->c[0]->a[0].poly;
                /* A single transcendental equation (Log/Exp/inverse-trig over
                 * the variable) is degree 0 as a polynomial in var, so the
                 * polynomial engine below would only echo `poly == 0`.  Route
                 * it back through Solve -- which combines multi-log residuals
                 * and inverts Exp kernels -- and render the rule-list as a
                 * logical formula.  Falls through when Solve declines. */
                bool inverse = reduce_has_inverse_head(apoly, vlist[0]);
                if (inverse
                    || reduce_is_transcendental_resid(apoly, vlist[0])
                    || reduce_is_trig_resid(apoly, vlist[0])
                    || reduce_is_circular_trig_resid(apoly, vlist[0])) {
                    out = reduce_eq_transcendental(apoly, vlist[0], dom, &opts);
                }
                /* A principal-branch inverse is not a polynomial: when Solve
                 * cannot invert it (Sqrt[z^2] == z, whose solution set is a
                 * half-plane) the statement is left unevaluated, never handed
                 * to the polynomial engine. */
                if (!out && !inverse) {
                    /* Phase 1: single univariate polynomial equation. */
                    bool ok2 = true;
                    RForm* sol = reduce_eq_univariate(apoly, vlist[0],
                                                      vlist, nv, &ok2, &opts);
                    if (ok2) {
                        rform_simplify(sol, vlist, nv);
                        out = rform_to_expr(sol, vlist, nv);
                    }
                    rform_free(sol);
                }
            } else if (all_eq) {
                /* Phase 4: parametric linear system (declines if non-linear).
                 * Backsubstitution is accepted/echoed at the front-end; the
                 * current linear engine always emits the fully-solved
                 * (grafted) form, which is Reduce's Backsubstitution -> False
                 * default and also what -> True requests, so there is no
                 * behavioural fork to thread here.  A nonlinear (but
                 * zero-dimensional) system falls through to reduce_zerodim. */
                out = reduce_eq_system(f, vlist, nv);
                if (!out) out = reduce_zerodim(f, vlist, nv, false, &opts);
            } else {
                /* Equations plus disequations (!=) over the complexes: the
                 * zero-dimensional engine solves the equations and filters the
                 * != side relations exactly. */
                out = reduce_zerodim(f, vlist, nv, false, &opts);
            }
        } else if (reals && nv == 1) {
            /* Pre-empt over Reals: trig/hyperbolic and pure-exponential single
             * equations are NOT handled correctly by the sign-diagram engines
             * (Reduce[Sinh[y]==0,y,Reals] wrongly -> True; Reduce[Exp[y]==3,y,
             * Reals] wrongly -> False), and those engines return a (wrong)
             * non-NULL result that would otherwise block the transcendental
             * fallback below.  Route such equations through Solve first; Log
             * keeps its sign-diagram-first handling (real identities). */
            if (is_head(orig_eq, SYM_Equal)
                && orig_eq->data.function.arg_count == 2) {
                Expr* resid0 = eval_and_free(expr_new_function(
                    expr_new_symbol(SYM_Plus),
                    (Expr*[]){ expr_copy(orig_eq->data.function.args[0]),
                               expr_new_function(expr_new_symbol(SYM_Times),
                                   (Expr*[]){ expr_new_integer(-1),
                                       expr_copy(orig_eq->data.function.args[1]) },
                                   2) }, 2));
                if (reduce_is_trig_resid(resid0, vlist[0])
                    || reduce_is_circular_trig_resid(resid0, vlist[0])
                    || reduce_is_hyp_resid(resid0, vlist[0])
                    || reduce_is_pure_exp_resid(resid0, vlist[0])) {
                    const Expr* solve_dom =
                        (dom && dom->type == EXPR_SYMBOL
                         && dom->data.symbol.name == SYM_Reals) ? dom : NULL;
                    out = reduce_eq_transcendental(resid0, vlist[0], solve_dom, &opts);
                }
                expr_free(resid0);
            }
            /* Pre-empt over Reals: a conjunction of a periodic (circular-trig /
             * hyperbolic) equation with bounding inequalities selects the
             * finitely many family members inside the region.  The sign diagram
             * cannot represent a periodic family (it returns a WRONG result --
             * e.g. Reduce[Sin[x]==1/2 && 0<x<2Pi, x] -> False), so on this shape
             * we run ONLY the family enumerator and, if it declines (unbounded /
             * unrecognised region), leave the statement unevaluated rather than
             * fall through to the (unsound) sign diagram. */
            bool trig_region_shape = false;
            if (!out) {
                const Expr* peq = NULL;
                Expr* region_stmt = reduce_periodic_conj_split(orig_eq, vlist[0], &peq);
                if (region_stmt) {
                    /* One periodic EQUATION + bounds: enumerate family members. */
                    trig_region_shape = true;
                    out = reduce_periodic_region(peq, region_stmt, vlist[0], &opts);
                    expr_free(region_stmt);
                } else if (reduce_has_trig_ineq_conj(orig_eq, vlist[0])) {
                    /* A trig/hyperbolic INEQUALITY + bounds: sign-decompose the
                     * bounded region into cells (reduce_trigregion.c).  When it
                     * declines (x Sin[x] < 1 && -5 < x < 5: a non-periodic
                     * residual), the general sign diagram below may still
                     * decide it -- it is sound here, since a residual whose
                     * roots Solve cannot list is either root-isolated with
                     * certified arithmetic or makes it decline, and a periodic
                     * root family always makes it decline. */
                    out = reduce_trig_ineq_region(orig_eq, vlist[0], &opts);
                }
            }
            /* Phase 2: any univariate combination of polynomial equations and
             * inequalities over the reals -> sign diagram.  Phase 9: when an atom
             * is a real radical / pole / bounded-domain transcendental (so the
             * exact polynomial engine declines), the general sign diagram takes
             * over.  Skipped on the periodic-region shapes above (the sign
             * diagram cannot represent a periodic family and is unsound there). */
            if (!out && !trig_region_shape) out = reduce_univar(f, vlist[0], vlist, nv, &opts);
            if (!out && !trig_region_shape) out = reduce_univar_general(f, vlist[0], vlist, nv, &opts);
            if (!out && is_head(orig_eq, SYM_Equal)
                && orig_eq->data.function.arg_count == 2) {
                /* The sign-diagram engines declined this univariate equation.
                 * If it is an invertible transcendental (e.g. Log[2t]-Log[x+t]
                 * ==C[1]), re-enter Solve on the original (pre-realfn-rewrite)
                 * residual and render its rule-list as a formula.  A NULL domain
                 * here is the realfn-forced default, not an explicit Reals
                 * request, so solve over Complexes to match how Mathematica
                 * inverts a bare equation. */
                Expr* resid = eval_and_free(expr_new_function(
                    expr_new_symbol(SYM_Plus),
                    (Expr*[]){ expr_copy(orig_eq->data.function.args[0]),
                               expr_new_function(expr_new_symbol(SYM_Times),
                                   (Expr*[]){ expr_new_integer(-1),
                                       expr_copy(orig_eq->data.function.args[1]) },
                                   2) }, 2));
                if (reduce_is_transcendental_resid(resid, vlist[0])) {
                    const Expr* solve_dom =
                        (dom && dom->type == EXPR_SYMBOL
                         && dom->data.symbol.name == SYM_Reals) ? dom : NULL;
                    out = reduce_eq_transcendental(resid, vlist[0], solve_dom, &opts);
                }
                expr_free(resid);
            }
        } else if (reals && nv >= 2) {
            /* Phase 3: a multivariate LINEAR system over the reals ->
             * Fourier-Motzkin (declines to NULL if it is not linear).  Phase 6:
             * anything nonlinear falls through to the CAD engine.  A
             * zero-dimensional nonlinear system whose fibres are irrational
             * (which CAD declines) is finally caught by reduce_zerodim: solve
             * the equations exactly and filter the inequalities. */
            out = reduce_fm(f, vlist, nv);
            /* D5: a Positivstellensatz/SOS emptiness certificate runs BEFORE the
             * CAD -- it fast-declines (NULL) on any shape that is not "polynomial
             * constraints + a strict inequality", and otherwise proves the region
             * empty (-> False) with an EXACT rational certificate.  It precedes
             * reduce_cad because the high-degree cases it targets are exactly the
             * ones on which the CAD grinds (it would never fall through in time). */
            if (!out) out = reduce_sos(f, vlist, nv);
            if (!out) out = reduce_cad(f, vlist, nv);
            if (!out) out = reduce_zerodim(f, vlist, nv, true, &opts);
        }
    }

    rform_free(f);
    free(vlist);
    expr_free(owned_pre);
    expr_free(owned_list);
    expr_free(owned_vars);
    return out;
}

/* ------------------------------------------------------------------ *
 *  Registration                                                       *
 * ------------------------------------------------------------------ */

void reduce_init(void) {
    symtab_add_builtin("Reduce", builtin_reduce);
    SymbolDef* def = symtab_get_def("Reduce");
    if (def) def->attributes |= ATTR_PROTECTED;
    symtab_set_docstring("Reduce",
        "Reduce[expr, vars]\n"
        "\tReduces the statement expr -- a logical combination (&&, ||, !,\n"
        "\tImplies, Xor) of equations (==, !=) and inequalities (<, <=, >,\n"
        "\t>=) -- to a complete, quantifier-free description of its solution\n"
        "\tset for the variables vars.  The default domain is Complexes, or\n"
        "\tReals when expr contains an ordering inequality (ordering is\n"
        "\tundefined over the complexes), so e.g. Reduce[-5 < 3x+7 <= 22, x]\n"
        "\tis solved over the Reals.\n"
        "Reduce[expr]\n"
        "\tInfers the variables from expr (all free symbols, excluding named\n"
        "\tconstants such as Pi), so Reduce[x^2 < 1] is Reduce[x^2 < 1, {x}].\n"
        "Reduce[expr, dom]\n"
        "\tA domain symbol (Reals, Complexes, Integers, Rationals) in the\n"
        "\tsecond slot infers the variables and reduces over dom, so\n"
        "\tReduce[x^2 < 1, Reals] is Reduce[x^2 < 1, {x}, Reals].\n"
        "Reduce[expr, vars, dom]\n"
        "\tReduces over the domain dom: Complexes, Reals, Integers, or\n"
        "\tRationals.\n"
        "A list {e1, e2, ...} in the expr slot is taken as the conjunction\n"
        "e1 && e2 && ... , so Reduce[{x + y == 3, x - y == 1}, {x, y}] is the\n"
        "same as Reduce[x + y == 3 && x - y == 1, {x, y}].\n"
        "\n"
        "Where Solve returns the generic solution of a set of equations as a\n"
        "list of replacement rules and silently drops the degenerate cases,\n"
        "Reduce returns an And/Or tree of equations and inequalities that\n"
        "describes the WHOLE solution set -- every parametric and boundary\n"
        "case kept -- and it solves inequalities over the reals.  A statement\n"
        "that decides returns True or False; an out-of-reach input is left\n"
        "unevaluated, never guessed.\n"
        "\n"
        "Handled so far:\n"
        "  - Complexes: univariate polynomial equations carrying the full\n"
        "    leading-coefficient case tree -- Reduce[a x == b, x] ->\n"
        "    (a != 0 && x == b/a) || (a == 0 && b == 0) -- parametric linear\n"
        "    systems by symbolic Gaussian elimination, and zero-dimensional\n"
        "    nonlinear systems solved exactly (finitely many points).\n"
        "  - Reals, one variable: any Boolean combination of polynomial and\n"
        "    rational-function equations and inequalities, solved as a union\n"
        "    of intervals and points on an exact real-algebraic sign diagram\n"
        "    (denominator roots are breakpoints and are excluded as poles);\n"
        "    plus statements built from Abs, real radicals, Log, bounded\n"
        "    inverse-trig, Floor/Ceiling/Round/Mod/IntegerPart, Min/Max, and\n"
        "    the piecewise heads (Piecewise, Sign, UnitStep, Ramp, Clip,\n"
        "    HeavisideTheta, Boole, ...).\n"
        "  - Reals, several variables: linear systems by Fourier-Motzkin\n"
        "    elimination and nonlinear systems (conics and beyond) by\n"
        "    Cylindrical Algebraic Decomposition (McCallum projection),\n"
        "    including multivariate Abs/Min/Max/piecewise selectors and\n"
        "    square-root radical rationalization.  A zero-dimensional system\n"
        "    (equations pinning finitely many points, e.g. three circles with\n"
        "    sign constraints) is solved exactly and its branches filtered by\n"
        "    the inequalities via the algebraic-number oracle.\n"
        "  - Integers / Rationals: the Solve Diophantine engine, reformatted\n"
        "    as an Or of Ands with Element[C[k], dom] for a free parameter.\n"
        "\n"
        "Options (Options[Reduce]):\n"
        "  Backsubstitution -> False     the linear-system output is fully\n"
        "                                solved (grafted); accepted/echoed.\n"
        "  Cubics -> False               emit radicals (True) or Root[]\n"
        "  Quartics -> False             (False) for irreducible cubic /\n"
        "                                quartic equations.\n"
        "  GeneratedParameters -> C      head of the free parameters C[k]\n"
        "                                for parametric Integers/Rationals\n"
        "                                solutions.\n"
        "  Method -> Automatic           reserved (Automatic is the only\n"
        "                                method).\n"
        "  Modulus -> 0                  a nonzero p solves the equations\n"
        "                                over Z/pZ by residue enumeration,\n"
        "                                overriding the domain.\n"
        "  WorkingPrecision -> Infinity  numeric-fallback tolerance for\n"
        "                                transcendental sign decisions;\n"
        "                                Infinity keeps the exact-first path.\n"
        "\n"
        "Reduce is sound over complete: an undecidable sign, an unsupported\n"
        "construct, or a positive-dimensional nonlinear system over Complexes\n"
        "(no CAD there yet) leaves the input unevaluated rather than risk a\n"
        "wrong formula.");

    reduce_qe_init();
    reduce_companions_init();

    /* The exact certificate behind the SOS stage, for Lean certification
     * (src/internal/lean/Lean.m).  In the Reduce` context, which is never on
     * $ContextPath, so no user short name is captured. */
    symtab_add_builtin("Reduce`SOSCertificate", builtin_reduce_sos_certificate);
    symtab_get_def("Reduce`SOSCertificate")->attributes |= ATTR_PROTECTED;
    symtab_set_docstring("Reduce`SOSCertificate",
        "Reduce`SOSCertificate[q, {g1, ...}, {x1, ...}]\n"
        "\tgives an exact Putinar certificate that the polynomial q is\n"
        "\tnon-negative where every gi >= 0: a list of blocks {m, b, Q} with\n"
        "\tm = 1 or gi, b a list of basis polynomials and Q an exact rational\n"
        "\tpositive semidefinite Gram matrix, such that q equals\n"
        "\tSum[m b.Q.b] identically.  The same engine as Reduce's\n"
        "\tsum-of-squares stage (numeric SDP guide, exact rational\n"
        "\tverification).  $Failed when no certificate is found, the degree\n"
        "\texceeds 8, or LAPACK is unavailable.");
}
