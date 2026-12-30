/*
 * reduce_eq.c
 *
 * Complete univariate equation engine for `Reduce` (docs/notes/REDUCE_PLAN.md, Phase 1).
 * See reduce_eq.h for the algorithm.  Everything numeric is done by reusing the
 * existing Expr-level builtins (Exponent, Coefficient, Expand, Solve) rather
 * than reimplementing polynomial arithmetic.
 */
#include "reduce_eq.h"

#include "core.h"        /* tc_register_unwind_counter */
#include "eval.h"
#include "message.h"     /* mth_msg_suppress_push/pop */
#include "reduce_logsum.h"
#include "sym_names.h"
#include "zero_test.h"

#include <math.h>
#include <stdlib.h>
#include <string.h>

/* ------------------------------------------------------------------ *
 *  Expr-level polynomial helpers (via evaluate)                       *
 * ------------------------------------------------------------------ */

static bool is_head(const Expr* e, const char* name) {
    return e && e->type == EXPR_FUNCTION
        && e->data.function.head->type == EXPR_SYMBOL
        && e->data.function.head->data.symbol.name == name;
}

/* Degree of `poly` in `var` via Exponent[poly, var]; -1 if not a plain int. */
static int poly_degree(const Expr* poly, const Expr* var) {
    Expr* e = eval_and_free(expr_new_function(expr_new_symbol(SYM_Exponent),
        (Expr*[]){ expr_copy((Expr*)poly), expr_copy((Expr*)var) }, 2));
    int d = (e->type == EXPR_INTEGER) ? (int)e->data.integer : -1;
    expr_free(e);
    return d;
}

/* Coefficient[poly, var, deg]. */
static Expr* poly_coeff(const Expr* poly, const Expr* var, int deg) {
    return eval_and_free(expr_new_function(expr_new_symbol(SYM_Coefficient),
        (Expr*[]){ expr_copy((Expr*)poly), expr_copy((Expr*)var),
                   expr_new_integer(deg) }, 3));
}

/* Expand[poly - lc*var^deg] -- `poly` with its leading term removed. */
static Expr* poly_drop_leading(const Expr* poly, const Expr* var,
                               const Expr* lc, int deg) {
    Expr* pw = expr_new_function(expr_new_symbol(SYM_Power),
        (Expr*[]){ expr_copy((Expr*)var), expr_new_integer(deg) }, 2);
    Expr* term = expr_new_function(expr_new_symbol(SYM_Times),
        (Expr*[]){ expr_new_integer(-1), expr_copy((Expr*)lc), pw }, 3);
    Expr* sum = expr_new_function(expr_new_symbol(SYM_Plus),
        (Expr*[]){ expr_copy((Expr*)poly), term }, 2);
    return eval_and_free(expr_new_function(expr_new_symbol(SYM_Expand),
        (Expr*[]){ sum }, 1));
}

static bool is_zero(const Expr* e) {
    return e && e->type == EXPR_INTEGER && e->data.integer == 0;
}

/* A nonzero numeric literal: the leading coefficient is definitely nonzero, so
 * no `lc != 0 / lc == 0` case split is needed. */
static bool is_nonzero_numeric(const Expr* e) {
    if (!e) return false;
    switch (e->type) {
        case EXPR_INTEGER: return e->data.integer != 0;
        case EXPR_REAL:    return e->data.real != 0.0;
        case EXPR_BIGINT:  return mpz_sgn(e->data.bigint) != 0;
#ifdef USE_MPFR
        case EXPR_MPFR:    return mpfr_sgn(e->data.mpfr) != 0;
#endif
        case EXPR_FUNCTION:
            /* A Rational is always nonzero (a zero would be Integer 0). */
            return is_head(e, SYM_Rational);
        default: return false;
    }
}

/* Collect the distinct parameter symbols of `e` -- leaves that are NOT one of the
 * reduce vars (a condition is a relation among the free parameters).  Owned. */
static void collect_params(const Expr* e, Expr** vars, int nv, Expr*** out, int* n) {
    if (!e) return;
    if (e->type == EXPR_SYMBOL) {
        for (int i = 0; i < nv; i++) if (expr_eq(e, vars[i])) return;    /* a reduce var */
        for (int i = 0; i < *n; i++) if (expr_eq((*out)[i], e)) return;  /* dup */
        *out = realloc(*out, (size_t)(*n + 1) * sizeof(Expr*));
        (*out)[(*n)++] = expr_copy((Expr*)e);
        return;
    }
    if (e->type == EXPR_FUNCTION)
        for (size_t i = 0; i < e->data.function.arg_count; i++)
            collect_params(e->data.function.args[i], vars, nv, out, n);
}

/* When `poly` is linear in a single parameter `a` with a nonzero numeric
 * coefficient, return the solved display  a REL (-const/coeff)  (owned); else
 * NULL.  Mirrors reduce_sys.c's sys_norm_condition so a leading-coefficient
 * condition prints minimally: `-1 + a != 0` becomes `a != 1`, `-1 + 2 a == 0`
 * becomes `a == 1/2`.  A nonlinear or multi-parameter condition is left verbatim. */
static Expr* cond_solved_display(const char* rel_head, const Expr* poly,
                                 Expr** vars, int nv) {
    Expr** params = NULL; int nparams = 0;
    collect_params(poly, vars, nv, &params, &nparams);
    Expr* result = NULL;
    if (nparams == 1 && poly_degree(poly, params[0]) == 1) {
        Expr* a = params[0];
        Expr* coeff = poly_coeff(poly, a, 1);
        if (is_nonzero_numeric(coeff)) {
            Expr* c0 = poly_coeff(poly, a, 0);              /* constant term */
            Expr* val = eval_and_free(expr_new_function(expr_new_symbol(SYM_Times),
                (Expr*[]){ expr_new_integer(-1), c0,
                           expr_new_function(expr_new_symbol(SYM_Power),
                               (Expr*[]){ expr_copy(coeff), expr_new_integer(-1) }, 2) }, 3));
            result = expr_new_function(expr_new_symbol(rel_head),
                (Expr*[]){ expr_copy(a), val }, 2);
        }
        expr_free(coeff);
    }
    for (int i = 0; i < nparams; i++) expr_free(params[i]);
    free(params);
    return result;
}

/* Build a bare relational atom  poly REL 0  (rel is Equal or Unequal).  When the
 * condition is single-parameter-linear, attach a minimal solved-form display. */
static RForm* condition_form(const char* rel_head, const Expr* poly,
                             Expr** vars, int nv, bool* ok) {
    Expr* rel = expr_new_function(expr_new_symbol(rel_head),
        (Expr*[]){ expr_copy((Expr*)poly), expr_new_integer(0) }, 2);
    RAtom a = reduce_atom_canonicalize(rel, vars, nv, ok);
    expr_free(rel);
    if (*ok) {
        Expr* disp = cond_solved_display(rel_head, poly, vars, nv);
        if (disp) { if (a.display) expr_free(a.display); a.display = disp; }
    }
    return rform_single_atom(a);
}

/* ------------------------------------------------------------------ *
 *  Generic solutions via Solve                                        *
 * ------------------------------------------------------------------ */

/* Solve[poly == 0, var] over Complexes, reformatted as an OR of solved atoms
 * (x == r_k).  Sets *ok=false on any unexpected shape (declined, conditional,
 * multi-rule, wrong variable). */
static RForm* solve_generic(const Expr* poly, const Expr* var,
                            Expr** vars, int nv, bool* ok,
                            const ReduceOpts* opts) {
    Expr* eqn = expr_new_function(expr_new_symbol(SYM_Equal),
        (Expr*[]){ expr_copy((Expr*)poly), expr_new_integer(0) }, 2);
    Expr* base[2] = { eqn, expr_copy((Expr*)var) };
    Expr* call = reduce_opts_build_solve(base, 2, opts);
    Expr* sols = eval_and_free(call);

    if (!is_head(sols, SYM_List)) { *ok = false; expr_free(sols); return rform_false(); }

    RForm* out = rform_false();
    size_t nsol = sols->data.function.arg_count;
    for (size_t i = 0; i < nsol; i++) {
        Expr* row = sols->data.function.args[i];
        if (!is_head(row, SYM_List)) { *ok = false; break; }
        if (row->data.function.arg_count == 0) {   /* {{}} -> all values */
            rform_free(out);
            out = rform_true();
            break;
        }
        if (row->data.function.arg_count != 1) { *ok = false; break; }
        Expr* rule = row->data.function.args[0];
        if (!(is_head(rule, SYM_Rule) || is_head(rule, SYM_RuleDelayed))
            || rule->data.function.arg_count != 2) { *ok = false; break; }
        Expr* lhs = rule->data.function.args[0];
        Expr* val = rule->data.function.args[1];
        if (!expr_eq(lhs, var)) { *ok = false; break; }
        if (is_head(val, SYM_ConditionalExpression)) { *ok = false; break; }
        out = rform_or(out, rform_single_atom(ratom_solved(var, val, vars, nv)));
    }
    expr_free(sols);
    if (!*ok) { rform_free(out); return rform_false(); }
    return out;
}

/* ------------------------------------------------------------------ *
 *  The leading-coefficient-vanishing recursion                        *
 * ------------------------------------------------------------------ */

static RForm* solve_case(const Expr* poly, const Expr* var,
                         Expr** vars, int nv, bool* ok,
                         const ReduceOpts* opts) {
    if (!*ok) return rform_false();

    /* An identically-zero polynomial is `0 == 0`, true for every value of the
     * remaining variable.  This is the base case of a leading-coefficient split
     * whose lower-order part vanished: `Reduce[a x == 0, x]` drops the `a x`
     * term in its `a == 0` branch, leaving 0 -> True, so the branch is `a == 0`
     * (not a decline).  Guard it here because Exponent[0, x] is -Infinity, which
     * poly_degree cannot classify. */
    if (is_zero(poly)) return rform_true();

    int deg = poly_degree(poly, var);
    if (deg < 0) { *ok = false; return rform_false(); }

    if (deg == 0) {
        /* No x left: the equation is the parameter condition poly == 0. */
        if (is_zero(poly)) return rform_true();
        return condition_form(SYM_Equal, poly, vars, nv, ok);
    }

    Expr* lc = poly_coeff(poly, var, deg);
    RForm* gen = solve_generic(poly, var, vars, nv, ok, opts);
    if (!*ok) { expr_free(lc); rform_free(gen); return rform_false(); }

    if (is_nonzero_numeric(lc)) {          /* terminal: no case split needed */
        expr_free(lc);
        return gen;
    }

    /* Branch A: lc != 0  &&  (generic solutions of degree deg). */
    RForm* A = rform_and(condition_form(SYM_Unequal, lc, vars, nv, ok), gen);

    /* Branch B: lc == 0  &&  solve(poly with leading term dropped). */
    Expr* reduced = poly_drop_leading(poly, var, lc, deg);
    RForm* B = rform_and(condition_form(SYM_Equal, lc, vars, nv, ok),
                         solve_case(reduced, var, vars, nv, ok, opts));
    expr_free(reduced);
    expr_free(lc);

    return rform_or(A, B);
}

RForm* reduce_eq_univariate(const Expr* poly, const Expr* var,
                            Expr** vars, int nv, bool* ok,
                            const ReduceOpts* opts) {
    *ok = true;
    return solve_case(poly, var, vars, nv, ok, opts);
}

/* ------------------------------------------------------------------ *
 *  Transcendental single equation -> logical formula                  *
 * ------------------------------------------------------------------ */

/* ------------------------------------------------------------------ *
 *  Reality of a solution value over Reals                             *
 * ------------------------------------------------------------------ */

static Expr* rc_fn2(const char* h, Expr* a, Expr* b) {
    return expr_new_function(expr_new_symbol(h), (Expr*[]){ a, b }, 2);
}
static Expr* rc_fn3(const char* h, Expr* a, Expr* b, Expr* c) {
    return expr_new_function(expr_new_symbol(h), (Expr*[]){ a, b, c }, 3);
}
/* And[a, b] (both adopted; either may be NULL meaning "no condition"). */
static Expr* rc_and(Expr* a, Expr* b) {
    if (!a) return b;
    if (!b) return a;
    /* The value's own reality condition and the row's side condition are
     * often the same relation (Log[a] over the Reals: Solve already returns
     * ConditionalExpression[Log[a], a > 0]); conjoin it once. */
    if (expr_eq(a, b)) { expr_free(b); return a; }
    return rc_fn2(SYM_And, a, b);
}

/* True iff `e` has a leaf symbol that is not a numeric constant (Pi, E, ...):
 * a free parameter such as `a`.  Head symbols (ArcSin, Log) are not leaves. */
static bool has_free_symbol(const Expr* e) {
    if (!e) return false;
    if (e->type == EXPR_SYMBOL) {
        Expr* q = eval_and_free(expr_new_function(expr_new_symbol(SYM_NumericQ),
            (Expr*[]){ expr_copy((Expr*)e) }, 1));
        bool free_sym = !(q->type == EXPR_SYMBOL && q->data.symbol.name == SYM_True);
        expr_free(q);
        return free_sym;
    }
    if (e->type != EXPR_FUNCTION) return false;
    if (e->data.function.head->type == EXPR_FUNCTION
        && has_free_symbol(e->data.function.head)) return true;
    for (size_t i = 0; i < e->data.function.arg_count; i++)
        if (has_free_symbol(e->data.function.args[i])) return true;
    return false;
}

/* Unevaluated EXACT condition (owned) on the real parameters of `e` under which
 * the value `e` is real, or NULL when no exact condition is known.  Over Reals
 * every parameter is real (Mathematica's Reduce convention), so the condition
 * is the conjunction of the domain restrictions of the real-valued branches of
 * the heads in `e`: Log[u] needs u > 0, ArcSin/ArcCos[u] need -1 <= u <= 1, a
 * fractional power needs a non-negative base, ArcCosh[u] needs u >= 1, ...;
 * heads that are real on the whole real line (Sin, Exp, ArcTan, ArcSinh, ...)
 * contribute only their argument's condition.  A complex literal or an unknown
 * head yields NULL: the caller then falls back to a provable decision or
 * declines -- it never guesses. */
static Expr* real_value_cond_rec(const Expr* e) {
    if (!e) return NULL;
    switch (e->type) {
        case EXPR_INTEGER: case EXPR_REAL: case EXPR_BIGINT:
            return expr_new_symbol(SYM_True);
        case EXPR_SYMBOL: {
            const char* n = e->data.symbol.name;
            if (n == SYM_I || n == SYM_ComplexInfinity || n == SYM_Indeterminate)
                return NULL;
            return expr_new_symbol(SYM_True);         /* real parameter / constant */
        }
        case EXPR_FUNCTION: break;
        default: return NULL;
    }
    const Expr* hd = e->data.function.head;
    if (hd->type != EXPR_SYMBOL) return NULL;
    const char* h = hd->data.symbol.name;
    size_t n = e->data.function.arg_count;
    if (h == SYM_Rational) return expr_new_symbol(SYM_True);
    if (h == SYM_Complex) return NULL;

    if (h == SYM_Plus || h == SYM_Times) {
        Expr* acc = NULL;
        for (size_t i = 0; i < n; i++) {
            Expr* c = real_value_cond_rec(e->data.function.args[i]);
            if (!c) { expr_free(acc); return NULL; }
            acc = rc_and(acc, c);
        }
        return acc ? acc : expr_new_symbol(SYM_True);
    }

    if (h == SYM_Power && n == 2) {
        const Expr* b = e->data.function.args[0];
        const Expr* x = e->data.function.args[1];
        if (x->type == EXPR_INTEGER) {
            Expr* cb = real_value_cond_rec(b);
            if (!cb) return NULL;
            if (x->data.integer < 0)
                cb = rc_and(cb, rc_fn2(SYM_Unequal, expr_copy((Expr*)b),
                                       expr_new_integer(0)));
            return cb;
        }
        if (is_head(x, SYM_Rational) && x->data.function.arg_count == 2) {
            /* Principal fractional power: real iff the base is >= 0 (> 0 for a
             * negative exponent); (-8)^(1/3) is NOT real. */
            Expr* cb = real_value_cond_rec(b);
            if (!cb) return NULL;
            const Expr* num = x->data.function.args[0];
            bool neg = (num->type == EXPR_INTEGER && num->data.integer < 0);
            return rc_and(cb, rc_fn2(neg ? SYM_Greater : SYM_GreaterEqual,
                                     expr_copy((Expr*)b), expr_new_integer(0)));
        }
        /* b^x with a positive constant base (E, 2, Pi, ...): real iff x is. */
        if (!has_free_symbol(b)) {
            Expr* pos = eval_and_free(rc_fn2(SYM_Greater, expr_copy((Expr*)b),
                                             expr_new_integer(0)));
            bool bpos = (pos->type == EXPR_SYMBOL && pos->data.symbol.name == SYM_True);
            expr_free(pos);
            if (bpos) return real_value_cond_rec(x);
        }
        return NULL;
    }

    if (n == 2 && h == SYM_ArcTan) {
        Expr* c0 = real_value_cond_rec(e->data.function.args[0]);
        if (!c0) return NULL;
        Expr* c1 = real_value_cond_rec(e->data.function.args[1]);
        if (!c1) { expr_free(c0); return NULL; }
        return rc_and(c0, c1);
    }
    if (n == 2 && h == SYM_ProductLog
        && e->data.function.args[0]->type == EXPR_INTEGER) {
        /* Branch k of W at u: W_0 is real iff u >= -1/E; W_{-1} iff
         * -1/E <= u < 0; every other branch is never real. */
        int64_t k = e->data.function.args[0]->data.integer;
        const Expr* u = e->data.function.args[1];
        if (k != 0 && k != -1) return expr_new_symbol(SYM_False);
        Expr* cu = real_value_cond_rec(u);
        if (!cu) return NULL;
        Expr* lo = rc_fn2(SYM_GreaterEqual, expr_copy((Expr*)u),
                          rc_fn2(SYM_Times, expr_new_integer(-1),
                                 rc_fn2(SYM_Power, expr_new_symbol(SYM_E), expr_new_integer(-1))));
        Expr* dom = k == 0 ? lo
                  : rc_fn2(SYM_And, lo, rc_fn2(SYM_Less, expr_copy((Expr*)u), expr_new_integer(0)));
        return rc_and(cu, dom);
    }
    if (n == 2 && h == SYM_Surd && e->data.function.args[1]->type == EXPR_INTEGER) {
        /* The real root: real at every real argument for an odd index, at a
         * non-negative one for an even index (and non-zero for a negative). */
        int64_t k = e->data.function.args[1]->data.integer;
        const Expr* u = e->data.function.args[0];
        if (k == 0) return NULL;
        Expr* cu = real_value_cond_rec(u);
        if (!cu) return NULL;
        if (k % 2 == 0)
            cu = rc_and(cu, rc_fn2(k < 0 ? SYM_Greater : SYM_GreaterEqual,
                                   expr_copy((Expr*)u), expr_new_integer(0)));
        else if (k < 0)
            cu = rc_and(cu, rc_fn2(SYM_Unequal, expr_copy((Expr*)u), expr_new_integer(0)));
        return cu;
    }
    if (n != 1) return NULL;

    const Expr* u = e->data.function.args[0];
    Expr* cu = real_value_cond_rec(u);
    if (!cu) return NULL;
    Expr* uc = expr_copy((Expr*)u);
    Expr* dom = NULL;                                  /* NULL: whole real line */
    if (h == SYM_Sin || h == SYM_Cos || h == SYM_Tan || h == SYM_Cot
        || h == SYM_Sec || h == SYM_Csc || h == SYM_Exp || h == SYM_Sinh
        || h == SYM_Cosh || h == SYM_Tanh || h == SYM_ArcTan || h == SYM_ArcCot
        || h == SYM_ArcSinh || h == SYM_Abs) {
        expr_free(uc);
    } else if (h == SYM_Log) {
        dom = rc_fn2(SYM_Greater, uc, expr_new_integer(0));
    } else if (h == SYM_Sqrt) {
        dom = rc_fn2(SYM_GreaterEqual, uc, expr_new_integer(0));
    } else if (h == SYM_ArcSin || h == SYM_ArcCos) {
        dom = rc_fn3(SYM_LessEqual, expr_new_integer(-1), uc, expr_new_integer(1));
    } else if (h == SYM_ArcCosh) {
        dom = rc_fn2(SYM_GreaterEqual, uc, expr_new_integer(1));
    } else if (h == SYM_ArcTanh) {
        dom = rc_fn3(SYM_Less, expr_new_integer(-1), uc, expr_new_integer(1));
    } else if (h == SYM_ArcSec || h == SYM_ArcCsc) {
        dom = rc_fn2(SYM_Or,
                     rc_fn2(SYM_LessEqual, expr_copy(uc), expr_new_integer(-1)),
                     rc_fn2(SYM_GreaterEqual, uc, expr_new_integer(1)));
    } else if (h == SYM_ArcCoth) {
        dom = rc_fn2(SYM_Or,
                     rc_fn2(SYM_Less, expr_copy(uc), expr_new_integer(-1)),
                     rc_fn2(SYM_Greater, uc, expr_new_integer(1)));
    } else if (h == SYM_ArcSech) {
        dom = rc_fn2(SYM_And,
                     rc_fn2(SYM_Greater, expr_copy(uc), expr_new_integer(0)),
                     rc_fn2(SYM_LessEqual, uc, expr_new_integer(1)));
    } else if (h == SYM_ArcCsch) {
        dom = rc_fn2(SYM_Unequal, uc, expr_new_integer(0));
    } else if (h == SYM_ProductLog) {
        /* Principal branch W0: real iff u >= -1/E. */
        dom = rc_fn2(SYM_GreaterEqual, uc,
                     rc_fn2(SYM_Times, expr_new_integer(-1),
                            rc_fn2(SYM_Power, expr_new_symbol(SYM_E),
                                   expr_new_integer(-1))));
    } else {
        expr_free(uc); expr_free(cu);
        return NULL;
    }
    return rc_and(cu, dom);
}

/* Collect the free leaf symbols of `e` (unique) into `out`. */
static void free_symbols_rec(const Expr* e, Expr*** out, size_t* n) {
    if (!e) return;
    if (e->type == EXPR_SYMBOL) {
        if (!has_free_symbol(e)) return;
        for (size_t i = 0; i < *n; i++) if (expr_eq((*out)[i], e)) return;
        *out = (Expr**)realloc(*out, (*n + 1) * sizeof(Expr*));
        (*out)[(*n)++] = expr_copy((Expr*)e);
        return;
    }
    if (e->type != EXPR_FUNCTION) return;
    if (e->data.function.head->type == EXPR_FUNCTION)
        free_symbols_rec(e->data.function.head, out, n);
    for (size_t i = 0; i < e->data.function.arg_count; i++)
        free_symbols_rec(e->data.function.args[i], out, n);
}

/* Reduce[c, {params of c}, Reals] (owned).  The parameters are named
 * explicitly: the implicit-variable form solved -1 <= Sqrt[a] <= 1 to the
 * redundant 0 <= a <= 1 || a == 1. */
static Expr* reduce_in_params(const Expr* c) {
    Expr** ps = NULL;
    size_t np = 0;
    free_symbols_rec(c, &ps, &np);
    Expr* vl = expr_new_function(expr_new_symbol(SYM_List), ps, np);
    free(ps);
    return eval_and_free(expr_new_function(expr_new_symbol(SYM_Reduce),
        (Expr*[]){ expr_copy((Expr*)c), vl, expr_new_symbol(SYM_Reals) }, 3));
}

/* The reality condition the equation itself imposes on the parameters, in
 * force while a collapse runs (see reduce_reals_rhs_assumption): NULL outside
 * one.  Borrowed. */
static const Expr* g_assume_real = NULL;

/* Does the active equation assumption imply the (evaluated) condition `c`?
 * Exact: `c` is the assumption itself, one of its conjuncts, or Reduce proves
 * the implication over the reals. */
static bool assumption_implies(const Expr* c) {
    if (!g_assume_real || !c) return false;
    if (expr_eq(c, g_assume_real)) return true;
    if (is_head(g_assume_real, SYM_And))
        for (size_t i = 0; i < g_assume_real->data.function.arg_count; i++)
            if (expr_eq(c, g_assume_real->data.function.args[i])) return true;
    Expr* imp = rc_fn2(SYM_Implies, expr_copy((Expr*)g_assume_real), expr_copy((Expr*)c));
    Expr* r = reduce_in_params(imp);
    expr_free(imp);
    bool ok = r->type == EXPR_SYMBOL && r->data.symbol.name == SYM_True;
    expr_free(r);
    return ok;
}

/* Realness of a solution value over Reals: 1 real, 0 never real, 2 real
 * exactly when the owned, evaluated *cond_out holds (a condition on the real
 * parameters), -1 undecidable (the caller must decline).
 *
 * A value carrying free parameters is decided by its exact reality condition
 * (real_value_cond_rec), NOT by the numeric zero test: Im[ArcSin[a]] is
 * nonzero for a generically sampled `a`, and trusting that verdict is
 * precisely what made Reduce[Sin[x] == a, x, Reals] drop both families and
 * return False.  A parameter-free value is decided by the zero test, with the
 * reality condition (which then evaluates to True/False) tried first. */
int reduce_value_reality(const Expr* v, Expr** cond_out) {
    *cond_out = NULL;
    bool params = has_free_symbol(v);
    Expr* rc = real_value_cond_rec(v);
    if (rc) {
        rc = eval_and_free(rc);
        if (rc->type == EXPR_SYMBOL && rc->data.symbol.name == SYM_True) {
            expr_free(rc); return 1;
        }
        if (rc->type == EXPR_SYMBOL && rc->data.symbol.name == SYM_False) {
            expr_free(rc); return 0;
        }
        if (params) {
            /* Restate the condition in its solved form over the parameters
             * (ArcSin[-1 - a] gives -1 <= -1 - a <= 1, i.e. -2 <= a <= 0) when
             * Reduce decides it; otherwise keep it as built. */
            Expr* red = reduce_in_params(rc);
            if (is_head(red, SYM_Reduce)) {
                expr_free(red);
            } else {
                expr_free(rc);
                rc = red;
                if (rc->type == EXPR_SYMBOL && rc->data.symbol.name == SYM_True) {
                    expr_free(rc); return 1;
                }
                if (rc->type == EXPR_SYMBOL && rc->data.symbol.name == SYM_False) {
                    expr_free(rc); return 0;
                }
            }
            *cond_out = rc;
            return 2;
        }
        expr_free(rc);                 /* numeric but unevaluated: zero-test below */
    } else if (params && is_head(v, SYM_Plus)) {
        /* c + r with a parameter-free non-real constant c and an
         * UNCONDITIONALLY real rest r (Sinh's offset I Pi - ArcSinh[a]) is never
         * real.  A rest that is only conditionally real is not decided here: a
         * complex rest could cancel Im[c]. */
        size_t n = v->data.function.arg_count;
        Expr** cs = (Expr**)malloc(n * sizeof(Expr*));
        Expr** rs = (Expr**)malloc(n * sizeof(Expr*));
        size_t nc = 0, nr = 0;
        for (size_t i = 0; i < n; i++) {
            const Expr* t = v->data.function.args[i];
            if (has_free_symbol(t)) rs[nr++] = expr_copy((Expr*)t);
            else                    cs[nc++] = expr_copy((Expr*)t);
        }
        Expr* csum = expr_new_function(expr_new_symbol(SYM_Plus), cs, nc);
        Expr* rsum = expr_new_function(expr_new_symbol(SYM_Plus), rs, nr);
        free(cs); free(rs);
        Expr* rrc = real_value_cond_rec(rsum);
        bool rest_real = false;
        if (rrc) {
            rrc = eval_and_free(rrc);
            rest_real = (rrc->type == EXPR_SYMBOL && rrc->data.symbol.name == SYM_True)
                     || assumption_implies(rrc);
            expr_free(rrc);
        }
        int verdict = -1;
        if (rest_real && nc > 0) {
            Expr* imc = eval_and_free(expr_new_function(expr_new_symbol(SYM_Im),
                (Expr*[]){ csum }, 1));
            csum = NULL;
            if (zero_test_decide(imc) == ZERO_TEST_FALSE) verdict = 0;
            expr_free(imc);
        }
        expr_free(csum); expr_free(rsum);
        if (verdict == 0) return 0;
    }
    Expr* im = eval_and_free(expr_new_function(expr_new_symbol(SYM_Im),
        (Expr*[]){ expr_copy((Expr*)v) }, 1));
    ZeroTestResult z = zero_test_decide(im);
    expr_free(im);
    if (z == ZERO_TEST_TRUE) return 1;
    if (z == ZERO_TEST_FALSE && !params) return 0;
    return -1;
}

/* A Solve side condition restated for REAL parameters (owned, evaluated; NULL
 * when it reduces to True): Im[u] -> 0 and Re[u] -> u wherever u is provably
 * real.  Log's branch strip -Pi < Im[a] <= Pi is vacuous for a real `a`. */
static Expr* realify_rec(const Expr* c) {
    if (c->type != EXPR_FUNCTION) return expr_copy((Expr*)c);
    if ((is_head(c, SYM_Im) || is_head(c, SYM_Re)) && c->data.function.arg_count == 1) {
        Expr* rc = NULL;
        if (reduce_value_reality(c->data.function.args[0], &rc) == 1)
            return is_head(c, SYM_Im) ? expr_new_integer(0)
                                      : expr_copy(c->data.function.args[0]);
        expr_free(rc);
        return expr_copy((Expr*)c);
    }
    size_t n = c->data.function.arg_count;
    Expr** a = (Expr**)malloc((n ? n : 1) * sizeof(Expr*));
    for (size_t i = 0; i < n; i++) a[i] = realify_rec(c->data.function.args[i]);
    Expr* out = expr_new_function(expr_copy(c->data.function.head), a, n);
    free(a);
    return out;
}
static Expr* realify_cond(const Expr* c) {
    if (!c) return NULL;
    Expr* r = eval_and_free(realify_rec(c));
    if (r->type == EXPR_SYMBOL && r->data.symbol.name == SYM_True) {
        expr_free(r); return NULL;
    }
    return r;
}

/* realify_cond of an owned (possibly NULL) condition. */
static Expr* realify_cond_owned(Expr* c) {
    if (!c) return NULL;
    Expr* r = realify_cond(c);
    expr_free(c);
    return r;
}

/* Element[C[k], Integers]: the condition that makes a value a family. */
static bool is_family_element(const Expr* c) {
    return is_head(c, SYM_Element) && c->data.function.arg_count == 2
        && c->data.function.args[1]->type == EXPR_SYMBOL
        && c->data.function.args[1]->data.symbol.name == SYM_Integers;
}

/* Append the conjuncts of `c` (borrowed; an And is flattened) to the list
 * `xs` of length *n, skipping any already present.  `xs` has room for them. */
static void conj_push_unique(Expr** xs, size_t* n, const Expr* c) {
    if (!c) return;
    if (is_head(c, SYM_And)) {
        for (size_t i = 0; i < c->data.function.arg_count; i++)
            conj_push_unique(xs, n, c->data.function.args[i]);
        return;
    }
    if (c->type == EXPR_SYMBOL && c->data.symbol.name == SYM_True) return;
    for (size_t i = 0; i < *n; i++) if (expr_eq(xs[i], c)) return;
    xs[(*n)++] = expr_copy((Expr*)c);
}
static size_t conj_count(const Expr* c) {
    if (!c) return 0;
    if (!is_head(c, SYM_And)) return 1;
    size_t k = 0;
    for (size_t i = 0; i < c->data.function.arg_count; i++)
        k += conj_count(c->data.function.args[i]);
    return k;
}
/* And of the conjuncts of `a` and `b` (both adopted, either NULL), each
 * conjunct once and in first-seen order; NULL when nothing remains.  Makes the
 * collapse idempotent: Reduce re-collapses the rows Solve's Reals funnel has
 * already collapsed, and must not conjoin a parameter condition twice. */
static Expr* rc_and_unique(Expr* a, Expr* b) {
    size_t cap = conj_count(a) + conj_count(b);
    Expr** xs = (Expr**)malloc((cap ? cap : 1) * sizeof(Expr*));
    size_t n = 0;
    conj_push_unique(xs, &n, a);
    conj_push_unique(xs, &n, b);
    expr_free(a); expr_free(b);
    Expr* out = NULL;
    if (n == 1) out = xs[0];
    else if (n > 1) out = expr_new_function(expr_new_symbol(SYM_And), xs, n);
    free(xs);
    return out;
}

/* The integer member of the family v0 + p C (parameter-free, borrowed) with a
 * NON-real period p: for integer C the value is real iff
 *     Im[v0] + Im[p] C == 0,
 * so the only candidate is C = -Im[v0]/Im[p].  Returns 1 with *member set
 * (owned) when that C is an integer and the member is provably real, 0 when
 * the family provably has no real member (C is certified non-integral), and -1
 * when undecided.  The candidate is not always C = 0: Sinh[x] == 0 written as
 * -2 I Pi + 2 I Pi C has its real member x = 0 at C = 1. */
static int nonreal_period_member(const Expr* v0, const Expr* p, Expr** member) {
    *member = NULL;
    Expr* c = eval_and_free(expr_new_function(expr_new_symbol(SYM_N),
        (Expr*[]){ rc_fn2(SYM_Times, expr_new_integer(-1),
                       rc_fn2(SYM_Times,
                           expr_new_function(expr_new_symbol(SYM_Im),
                               (Expr*[]){ expr_copy((Expr*)v0) }, 1),
                           rc_fn2(SYM_Power,
                               expr_new_function(expr_new_symbol(SYM_Im),
                                   (Expr*[]){ expr_copy((Expr*)p) }, 1),
                               expr_new_integer(-1)))),
                   expr_new_integer(40) }, 2));
    Expr* k = eval_and_free(expr_new_function(expr_new_symbol(SYM_Round),
        (Expr*[]){ expr_copy(c) }, 1));
    int rc = -1;
    if (k->type == EXPR_INTEGER) {
        Expr* dist = eval_and_free(rc_fn2(SYM_Plus, expr_copy(c),
            rc_fn2(SYM_Times, expr_new_integer(-1), expr_copy(k))));
        ZeroTestResult zd = zero_test_decide(dist);
        expr_free(dist);
        if (zd == ZERO_TEST_FALSE) {
            rc = 0;                                   /* no integer C */
        } else {
            Expr* v = eval_and_free(rc_fn2(SYM_Plus, expr_copy((Expr*)v0),
                rc_fn2(SYM_Times, expr_copy((Expr*)p), expr_copy(k))));
            Expr* vc = NULL;
            int r = reduce_value_reality(v, &vc);
            expr_free(vc);
            if (r == 1) { *member = v; rc = 1; }
            else if (r == 0) { expr_free(v); rc = 0; }
            else expr_free(v);
        }
    }
    expr_free(c); expr_free(k);
    return rc;
}

/* Is `value` affine in the family parameter `param` (a + b C[k])? */
static bool family_affine(const Expr* value, const Expr* param) {
    Expr* ex = eval_and_free(expr_new_function(expr_new_symbol(SYM_Expand),
        (Expr*[]){ expr_copy((Expr*)value) }, 1));
    Expr* d2 = eval_and_free(rc_fn2(SYM_D, expr_copy(ex),
        expr_new_function(expr_new_symbol(SYM_List),
            (Expr*[]){ expr_copy((Expr*)param), expr_new_integer(2) }, 2)));
    expr_free(ex);
    bool aff = d2->type == EXPR_INTEGER && d2->data.integer == 0;
    if (!aff) aff = zero_test_decide(d2) == ZERO_TEST_TRUE;
    expr_free(d2);
    return aff;
}

/* An integer bound on k from `k rel c` (c numeric): *lo / *hi (owned
 * integers) tightened accordingly.  False when `rel` is not such a relation. */
static bool int_bound_from(const Expr* rel, const Expr* k, Expr** lo, Expr** hi) {
    if (rel->type != EXPR_FUNCTION || rel->data.function.arg_count != 2) return false;
    const Expr* a = rel->data.function.args[0];
    const Expr* b = rel->data.function.args[1];
    bool kl = expr_eq(a, k), kr = expr_eq(b, k);
    if (kl == kr) return false;
    const Expr* c = kl ? b : a;
    if (has_free_symbol(c)) return false;
    const char* h = rel->data.function.head->type == EXPR_SYMBOL
                  ? rel->data.function.head->data.symbol.name : NULL;
    /* Normalise to k OP c. */
    if (kr) {
        if (h == SYM_Less) h = SYM_Greater;
        else if (h == SYM_Greater) h = SYM_Less;
        else if (h == SYM_LessEqual) h = SYM_GreaterEqual;
        else if (h == SYM_GreaterEqual) h = SYM_LessEqual;
    }
    Expr* v = NULL; bool lower = false;
    if (h == SYM_GreaterEqual) { v = expr_new_function(expr_new_symbol(SYM_Ceiling), (Expr*[]){ expr_copy((Expr*)c) }, 1); lower = true; }
    else if (h == SYM_Greater) { v = rc_fn2(SYM_Plus, expr_new_function(expr_new_symbol(SYM_Floor), (Expr*[]){ expr_copy((Expr*)c) }, 1), expr_new_integer(1)); lower = true; }
    else if (h == SYM_LessEqual) v = expr_new_function(expr_new_symbol(SYM_Floor), (Expr*[]){ expr_copy((Expr*)c) }, 1);
    else if (h == SYM_Less) v = rc_fn2(SYM_Plus, expr_new_function(expr_new_symbol(SYM_Ceiling), (Expr*[]){ expr_copy((Expr*)c) }, 1), expr_new_integer(-1));
    else return false;
    v = eval_and_free(v);
    if (v->type != EXPR_INTEGER) { expr_free(v); return false; }
    Expr** slot = lower ? lo : hi;
    if (*slot) {
        bool better = lower ? v->data.integer > (*slot)->data.integer
                            : v->data.integer < (*slot)->data.integer;
        if (better) { expr_free(*slot); *slot = v; } else expr_free(v);
    } else {
        *slot = v;
    }
    return true;
}

/* The integers C[k] = `param` for which every member of the non-affine family
 * `value` is real.  *st: 1 all, 0 none, 2 a range (returned, owned: C[k] >= lo,
 * C[k] <= hi or lo <= C[k] <= hi), -1 undecided. */
static Expr* nonaffine_family_range(const Expr* value, const Expr* param, int* st) {
    *st = -1;
    Expr* k = expr_new_symbol("Solve`famk");
    Expr* vk = eval_and_free(expr_new_function(expr_new_symbol(SYM_ReplaceAll),
        (Expr*[]){ expr_copy((Expr*)value), rc_fn2(SYM_Rule, expr_copy((Expr*)param), expr_copy(k)) }, 2));
    Expr* rc = real_value_cond_rec(vk);
    expr_free(vk);
    Expr* out = NULL;
    if (rc) {
        rc = eval_and_free(rc);
        if (rc->type == EXPR_SYMBOL && rc->data.symbol.name == SYM_True) *st = 1;
        else if (rc->type == EXPR_SYMBOL && rc->data.symbol.name == SYM_False) *st = 0;
        else {
            Expr* red = eval_and_free(expr_new_function(expr_new_symbol(SYM_Reduce),
                (Expr*[]){ expr_copy(rc), expr_copy(k), expr_new_symbol(SYM_Reals) }, 3));
            Expr* lo = NULL; Expr* hi = NULL;
            bool ok = true;
            if (is_head(red, SYM_Inequality) && red->data.function.arg_count == 5
                && expr_eq(red->data.function.args[2], k)) {
                Expr* r1 = rc_fn2(red->data.function.args[1]->data.symbol.name,
                                  expr_copy(red->data.function.args[0]), expr_copy(k));
                Expr* r2 = rc_fn2(red->data.function.args[3]->data.symbol.name,
                                  expr_copy(k), expr_copy(red->data.function.args[4]));
                ok = int_bound_from(r1, k, &lo, &hi) && int_bound_from(r2, k, &lo, &hi);
                expr_free(r1); expr_free(r2);
            } else if (is_head(red, SYM_And)) {
                for (size_t i = 0; i < red->data.function.arg_count && ok; i++)
                    ok = int_bound_from(red->data.function.args[i], k, &lo, &hi);
            } else if (red->type == EXPR_SYMBOL && red->data.symbol.name == SYM_True) {
                *st = 1; ok = false;
            } else if (red->type == EXPR_SYMBOL && red->data.symbol.name == SYM_False) {
                *st = 0; ok = false;
            } else {
                ok = int_bound_from(red, k, &lo, &hi);
            }
            if (ok && (lo || hi)) {
                if (lo && hi && lo->data.integer > hi->data.integer) *st = 0;
                else {
                    *st = 2;
                    if (lo && hi)
                        out = expr_new_function(expr_new_symbol(SYM_Inequality), (Expr*[]){
                            expr_copy(lo), expr_new_symbol(SYM_LessEqual), expr_copy((Expr*)param),
                            expr_new_symbol(SYM_LessEqual), expr_copy(hi) }, 5);
                    else if (lo) out = rc_fn2(SYM_GreaterEqual, expr_copy((Expr*)param), expr_copy(lo));
                    else         out = rc_fn2(SYM_LessEqual, expr_copy((Expr*)param), expr_copy(hi));
                }
            }
            expr_free(lo); expr_free(hi); expr_free(red);
        }
        expr_free(rc);
    }
    expr_free(k);
    return out;
}

/* `c` (adopted) without its Unequal conjuncts; NULL when nothing remains. */
static Expr* drop_unequal_conjuncts(Expr* c) {
    if (!c) return NULL;
    if (is_head(c, SYM_Unequal)) { expr_free(c); return NULL; }
    if (!is_head(c, SYM_And)) return c;
    size_t n = c->data.function.arg_count, k = 0;
    Expr** xs = (Expr**)malloc((n ? n : 1) * sizeof(Expr*));
    for (size_t i = 0; i < n; i++)
        if (!is_head(c->data.function.args[i], SYM_Unequal))
            xs[k++] = expr_copy(c->data.function.args[i]);
    expr_free(c);
    Expr* out = NULL;
    if (k == 1) out = xs[0];
    else if (k > 1) out = expr_new_function(expr_new_symbol(SYM_And), xs, k);
    free(xs);
    return out;
}

/* A `{lhs -> ConditionalExpression[value, cond]}` row (`value` and `cond`
 * adopted; a NULL cond gives the plain `{lhs -> value}` row). */
static Expr* cond_row(const Expr* lhs, Expr* value, Expr* cond) {
    Expr* v = cond ? rc_fn2(SYM_ConditionalExpression, value, cond) : value;
    Expr* r = rc_fn2(SYM_Rule, expr_copy((Expr*)lhs), v);
    return expr_new_function(expr_new_symbol(SYM_List), (Expr*[]){ r }, 1);
}

/* Over Reals, collapse each periodic solution family to its real members.
 * A ConditionalExpression value a + b*C[k] whose period b AND offset a are both
 * real keeps the whole family (e.g. a trig ArcSin[c] + 2 Pi C[k] with real c);
 * a real period with a NON-real offset (e.g. ArcSin[2] + 2 Pi C[k], where
 * ArcSin[2] is complex) has every member non-real and is dropped, so
 * Reduce[Sin[x]==2,x,Reals] -> False.  A non-real period (imaginary, e.g.
 * Sinh/Exp's 2 I Pi C[k]) has at most one real member, at the integer
 * C[k] = -Im[a]/Im[b] (kept if real, else dropped): Reduce[Sinh[y]==0,y,Reals]
 * -> y==0 and Reduce[Exp[y]==3,y,Reals] -> y==Log[3]; for a parametric offset
 * the candidate is C[k] = 0.
 *
 * Shared by Reduce and by Solve's Reals funnel (Solve[Sinh[x-1]==0,x,Reals] ->
 * {{x -> 1}}).  Idempotent: Reduce re-collapses rows Solve has collapsed, so a
 * family whose condition is `extra && Element[C[k], Integers]` is recognised
 * and its conditions are conjoined once.
 *
 * A PARAMETRIC offset (ArcSin[a], Log[a]) is real exactly when its reality
 * condition on the real parameters holds, and that condition is conjoined onto
 * the row: Reduce[Sin[x]==a,x,Reals] -> -1 <= a <= 1 && C[1] in Integers &&
 * ..., Reduce[Exp[x]==a,x,Reals] -> a > 0 && x == Log[a].  Returns NULL
 * (decline) when the reality of some value can be neither proved nor
 * conditioned.  Consumes `sols`.
 *
 * `families_only` (Solve's Reals funnel): only the periodic families are
 * collapsed; any other row is kept as it is, since Solve answers a generic
 * value without its reality condition (Solve[a/x + b == 0, x, Reals] is
 * -a/b, not ConditionalExpression[-a/b, b != 0]) and never declines on one. */
static Expr* collapse_reals_families(Expr* sols, bool families_only) {
    if (!is_head(sols, SYM_List)) return sols;
    size_t n = sols->data.function.arg_count;
    Expr** kept = (Expr**)malloc((n ? n : 1) * sizeof(Expr*));
    size_t nk = 0;
    bool declined = false;
    for (size_t i = 0; i < n && !declined; i++) {
        Expr* row = sols->data.function.args[i];
        if (!is_head(row, SYM_List) || row->data.function.arg_count != 1) {
            kept[nk++] = expr_copy(row);   /* {{}} (all reals) or unusual: keep */
            continue;
        }
        Expr* rule = row->data.function.args[0];
        if (!is_head(rule, SYM_Rule) || rule->data.function.arg_count != 2) {
            kept[nk++] = expr_copy(row);
            continue;
        }
        Expr* lhs = rule->data.function.args[0];
        Expr* val = rule->data.function.args[1];
        const Expr* value = val;
        const Expr* param = NULL;
        const Expr* row_cond = NULL;      /* the row's own (non-family) condition */
        Expr* fam_extra = NULL;           /* a family's other conjuncts (owned) */
        if (is_head(val, SYM_ConditionalExpression)
            && val->data.function.arg_count == 2) {
            value = val->data.function.args[0];
            Expr* cond = val->data.function.args[1];
            if (is_family_element(cond)) {
                param = cond->data.function.args[0];
            } else if (is_head(cond, SYM_And)) {
                /* A family Solve's Reals funnel already collapsed carries its
                 * parameter condition beside Element[C[k], Integers]. */
                size_t nc = cond->data.function.arg_count, nfam = 0;
                for (size_t j = 0; j < nc; j++)
                    if (is_family_element(cond->data.function.args[j])) {
                        param = cond->data.function.args[j]->data.function.args[0];
                        nfam++;
                    }
                if (nfam == 1) {
                    for (size_t j = 0; j < nc; j++)
                        if (!is_family_element(cond->data.function.args[j]))
                            fam_extra = rc_and_unique(fam_extra,
                                expr_copy(cond->data.function.args[j]));
                } else {
                    param = NULL;
                    row_cond = cond;
                }
            } else {
                row_cond = cond;
            }
        }
        if (param && !family_affine(value, param)) {
            /* A family not affine in C[k] (Cos[y^2] == 0: y == +-Sqrt[Pi/2 +
             * Pi C[1]]): its members are real exactly for the integers C[k]
             * in the range its reality condition gives (C[1] >= 0). */
            int st = 0;
            Expr* rng = nonaffine_family_range(value, param, &st);
            if (st < 0) { expr_free(fam_extra); declined = true; break; }
            if (st == 1) {                                     /* every member real */
                kept[nk++] = expr_copy(row);
            } else if (st == 2) {
                kept[nk++] = cond_row(lhs, expr_copy((Expr*)value),
                    rc_and_unique(expr_copy(val->data.function.args[1]), rng));
                rng = NULL;
            }
            expr_free(rng);
            expr_free(fam_extra);
            continue;
        }
        if (param) {
            Expr* coeff = eval_and_free(expr_new_function(
                expr_new_symbol(SYM_Coefficient),
                (Expr*[]){ expr_copy((Expr*)value), expr_copy((Expr*)param) }, 2));
            /* The family's offset: its member at param = 0. */
            Expr* v0 = eval_and_free(expr_new_function(
                expr_new_symbol(SYM_ReplaceAll),
                (Expr*[]){ expr_copy((Expr*)value),
                           expr_new_function(expr_new_symbol(SYM_Rule),
                               (Expr*[]){ expr_copy((Expr*)param),
                                          expr_new_integer(0) }, 2) }, 2));
            Expr* pc = NULL;
            int period = reduce_value_reality(coeff, &pc);
            if (period == 2 || period == -1) {   /* parametric / unknown period */
                expr_free(pc); expr_free(v0); expr_free(coeff); expr_free(fam_extra);
                declined = true; break;
            }
            if (period != 1 && !has_free_symbol(v0) && !has_free_symbol(coeff)) {
                /* Non-real period, constant family: its one candidate member. */
                Expr* m = NULL;
                int mr = nonreal_period_member(v0, coeff, &m);
                if (mr == 1)
                    kept[nk++] = cond_row(lhs, m, realify_cond_owned(fam_extra));
                else
                    expr_free(fam_extra);
                expr_free(v0); expr_free(coeff);
                if (mr == -1) { declined = true; break; }
                continue;
            }
            expr_free(coeff);
            Expr* oc = NULL;
            int off = reduce_value_reality(v0, &oc);
            if (off == -1) { expr_free(v0); expr_free(fam_extra); declined = true; break; }
            /* Solve answers for generic parameter values: a measure-zero
             * exclusion (ArcSinh[1/a]: a != 0) is not part of its condition. */
            if (off == 2 && families_only) {
                oc = drop_unequal_conjuncts(oc);
                if (!oc) off = 1;
            }
            if (period == 1) {
                /* Real period: the whole family is real iff the offset is (a
                 * real period cannot cancel a complex offset). */
                expr_free(v0);
                expr_free(fam_extra);
                if (off == 1)
                    kept[nk++] = expr_copy(row);
                else if (off == 2)
                    kept[nk++] = cond_row(lhs, expr_copy((Expr*)value),
                        rc_and_unique(oc, expr_copy(val->data.function.args[1])));
            } else {                                   /* non-real period */
                /* A parametric offset: its member at C[k] = 0 (Sinh[x] == a,
                 * whose other branch I Pi - ArcSinh[a] is never real). */
                Expr* extra = realify_cond_owned(fam_extra);
                if (off == 1)      kept[nk++] = cond_row(lhs, v0, extra);
                else if (off == 2) kept[nk++] = cond_row(lhs, v0, rc_and_unique(oc, extra));
                else             { expr_free(v0); expr_free(extra); }
            }
        } else if (families_only) {
            kept[nk++] = expr_copy(row);
        } else {
            Expr* vc = NULL;
            int r = reduce_value_reality(value, &vc);
            if (r == -1) { declined = true; break; }
            Expr* extra = realify_cond(row_cond);
            if (extra && extra->type == EXPR_SYMBOL
                && extra->data.symbol.name == SYM_False) {
                expr_free(extra); expr_free(vc);    /* side condition fails */
                continue;
            }
            if (r == 1)
                kept[nk++] = cond_row(lhs, expr_copy((Expr*)value), extra);
            else if (r == 2)
                kept[nk++] = cond_row(lhs, expr_copy((Expr*)value), rc_and(vc, extra));
            else
                expr_free(extra);              /* no real member -> drop */
        }
    }
    Expr* out = NULL;
    if (declined) {
        for (size_t i = 0; i < nk; i++) expr_free(kept[i]);
    } else {
        out = expr_new_function(expr_new_symbol(SYM_List), kept, nk);
    }
    free(kept);
    expr_free(sols);
    return out;
}

Expr* reduce_collapse_reals_families(Expr* sols) {
    return collapse_reals_families(sols, false);
}
Expr* reduce_collapse_reals_family_values(Expr* sols) {
    return collapse_reals_families(sols, true);
}

/* Nesting of Solve's parametric Reals pass (below): the Reduce calls it makes
 * reach Solve over the Reals again (the cylindrical decomposition solves its
 * specialisations), whose pass must then leave its rows as they are. */
static int g_rp_pass_depth = 0;

void reduce_eq_init(void) {
    tc_register_unwind_counter(&g_rp_pass_depth);
}

Expr* reduce_collapse_reals_assuming(Expr* sols, bool families_only,
                                     const Expr* assume) {
    const Expr* saved = g_assume_real;
    g_assume_real = assume;
    Expr* out = collapse_reals_families(sols, families_only);
    g_assume_real = saved;
    return out;
}

/* Does `e` mention `var`? */
static bool mentions_var(const Expr* e, const Expr* var) {
    if (!e) return false;
    if (expr_eq(e, var)) return true;
    if (e->type != EXPR_FUNCTION) return false;
    if (mentions_var(e->data.function.head, var)) return true;
    for (size_t i = 0; i < e->data.function.arg_count; i++)
        if (mentions_var(e->data.function.args[i], var)) return true;
    return false;
}

Expr* reduce_reals_rhs_assumption(const Expr* eq, const Expr* var) {
    if (!eq || !var) return NULL;
    Expr* resid;
    if (is_head(eq, SYM_Equal) && eq->data.function.arg_count == 2)
        resid = eval_and_free(rc_fn2(SYM_Plus, expr_copy(eq->data.function.args[0]),
            rc_fn2(SYM_Times, expr_new_integer(-1), expr_copy(eq->data.function.args[1]))));
    else
        resid = expr_copy((Expr*)eq);
    size_t n = is_head(resid, SYM_Plus) ? resid->data.function.arg_count : 1;
    Expr** dep = (Expr**)malloc(n * sizeof(Expr*));
    Expr** fre = (Expr**)malloc(n * sizeof(Expr*));
    size_t nd = 0, nf = 0;
    for (size_t i = 0; i < n; i++) {
        Expr* t = is_head(resid, SYM_Plus) ? resid->data.function.args[i] : resid;
        if (mentions_var(t, var)) dep[nd++] = expr_copy(t);
        else                      fre[nf++] = expr_copy(t);
    }
    expr_free(resid);
    Expr* d = expr_new_function(expr_new_symbol(SYM_Plus), dep, nd);
    Expr* f = expr_new_function(expr_new_symbol(SYM_Plus), fre, nf);
    free(dep); free(fre);
    Expr* out = NULL;
    if (nd > 0 && nf > 0 && has_free_symbol(f)) {
        /* The var side must be real at every real var (every head real on the
         * reals: Sinh, Exp, Sin, a real polynomial, ...). */
        Expr* dc = real_value_cond_rec(d);
        if (dc) dc = eval_and_free(dc);
        bool dep_real = dc && dc->type == EXPR_SYMBOL && dc->data.symbol.name == SYM_True;
        expr_free(dc);
        Expr* fc = dep_real ? real_value_cond_rec(f) : NULL;
        if (fc) {
            fc = eval_and_free(fc);
            if (fc->type == EXPR_SYMBOL) {
                expr_free(fc);                 /* True / False: no assumption */
            } else {
                Expr* red = reduce_in_params(fc);
                if (is_head(red, SYM_Reduce) || red->type == EXPR_SYMBOL) {
                    expr_free(red);
                    out = fc;
                } else {
                    expr_free(fc);
                    out = red;
                }
            }
        }
    }
    expr_free(d); expr_free(f);
    return out;
}

/* True iff `e` contains a generated parameter head[k] (C[1], ...). */
static bool has_generated_param(const Expr* e, const char* head) {
    if (!e || e->type != EXPR_FUNCTION) return false;
    const Expr* h = e->data.function.head;
    if (head && h->type == EXPR_SYMBOL && strcmp(h->data.symbol.name, head) == 0)
        return true;
    for (size_t i = 0; i < e->data.function.arg_count; i++)
        if (has_generated_param(e->data.function.args[i], head)) return true;
    return false;
}

/* Solve keeps a root with free parameters that it could not verify (the
 * principal branch may hold for some parameter values only: Sqrt[x] == a has
 * the root a^2 only where a is in the range of Sqrt).  Reduce's answer must be
 * the whole truth, so such a root carries its own validity: the residual at
 * the root vanishes.  Returns that condition (owned, `0 == r`), or NULL when
 * the root needs none -- no free parameter, a periodic family (its C[k]
 * condition is the solver's own), or a residual that is identically zero. */
static Expr* parametric_root_condition(const Expr* poly, const Expr* var,
                                       const Expr* val, const ReduceOpts* opts) {
    if (!has_free_symbol(val)) return NULL;
    if (has_generated_param(val, opts && opts->param_head ? opts->param_head : "C"))
        return NULL;
    Expr* r = eval_and_free(expr_new_function(expr_new_symbol(SYM_ReplaceAll),
        (Expr*[]){ expr_copy((Expr*)poly),
                   expr_new_function(expr_new_symbol(SYM_Rule),
                       (Expr*[]){ expr_copy((Expr*)var), expr_copy((Expr*)val) }, 2) }, 2));
    if (zero_test_decide(r) == ZERO_TEST_TRUE) { expr_free(r); return NULL; }
    return expr_new_function(expr_new_symbol(SYM_Equal),
        (Expr*[]){ expr_new_integer(0), r }, 2);
}

Expr* reduce_eq_transcendental(const Expr* poly, const Expr* var,
                               const Expr* dom, const ReduceOpts* opts) {
    /* A sum of logarithms with parameters over the Complexes: Solve's fused
     * root is valid only where the principal branches agree, and misses the
     * solutions where its denominator vanishes; built from first principles
     * instead (reduce_logsum.h). */
    if (!dom || (dom->type == EXPR_SYMBOL && dom->data.symbol.name == SYM_Complexes)) {
        Expr* r = reduce_log_sum(poly, var);
        if (r) return r;
    }
    /* Re-enter Solve[poly == 0, var (, dom)]; base args are adopted by the
     * Solve call.  An explicit `dom` (Reals/Complexes) is forwarded so the
     * inverse-function solver produces domain-appropriate solutions and
     * conditions; a NULL dom leaves Solve at its Complexes default. */
    Expr* eqn = expr_new_function(expr_new_symbol(SYM_Equal),
        (Expr*[]){ expr_copy((Expr*)poly), expr_new_integer(0) }, 2);
    Expr* base[3];
    int nb = 0;
    base[nb++] = eqn;
    base[nb++] = expr_copy((Expr*)var);
    if (dom) base[nb++] = expr_copy((Expr*)dom);
    /* Solve::nongen ("some solutions may not be valid for some parameter
     * values") is Solve's caveat for an unverified parametric root; Reduce
     * does not pass such a root on unconditionally (the residual check
     * below), so the caveat is moot here. */
    Expr* sols = eval_and_free(expr_new_function(expr_new_symbol(SYM_Quiet),
        (Expr*[]){ reduce_opts_build_solve(base, nb, opts),
                   expr_new_function(expr_new_symbol(SYM_MessageName),
                       (Expr*[]){ expr_new_symbol(SYM_Solve),
                                  expr_new_string("nongen") }, 2) }, 2));

    /* Solve declined (unevaluated / non-list): let the caller fall back. */
    if (!is_head(sols, SYM_List)) { expr_free(sols); return NULL; }

    /* Over Reals, keep only the real members of each periodic family. */
    bool reals = dom && dom->type == EXPR_SYMBOL && dom->data.symbol.name == SYM_Reals;
    if (reals) {
        Expr* assume = reduce_reals_rhs_assumption(poly, var);
        sols = reduce_collapse_reals_assuming(sols, false, assume);
        expr_free(assume);
        if (!sols) return NULL;          /* a value of undecidable reality */
    }

    size_t nsol = sols->data.function.arg_count;
    Expr** terms = (Expr**)malloc((nsol ? nsol : 1) * sizeof(Expr*));
    size_t nt = 0;
    bool ok = true;
    Expr* all_values = NULL;   /* set to True when a {{}} row means "any var" */

    for (size_t i = 0; i < nsol; i++) {
        Expr* row = sols->data.function.args[i];
        if (!is_head(row, SYM_List)) { ok = false; break; }
        if (row->data.function.arg_count == 0) {           /* {{}} -> True */
            all_values = expr_new_symbol(SYM_True);
            break;
        }
        if (row->data.function.arg_count != 1) { ok = false; break; }
        Expr* rule = row->data.function.args[0];
        if (!(is_head(rule, SYM_Rule) || is_head(rule, SYM_RuleDelayed))
            || rule->data.function.arg_count != 2) { ok = false; break; }
        Expr* lhs = rule->data.function.args[0];
        Expr* val = rule->data.function.args[1];
        if (!expr_eq(lhs, var)) { ok = false; break; }

        Expr* term;
        if (is_head(val, SYM_ConditionalExpression)
            && val->data.function.arg_count == 2) {
            /* ConditionalExpression[value, cond] -> cond && (var == value). */
            Expr* value = val->data.function.args[0];
            Expr* cond  = val->data.function.args[1];
            Expr* eq = expr_new_function(expr_new_symbol(SYM_Equal),
                (Expr*[]){ expr_copy((Expr*)var), expr_copy(value) }, 2);
            term = expr_new_function(expr_new_symbol(SYM_And),
                (Expr*[]){ expr_copy(cond), eq }, 2);
        } else {
            term = expr_new_function(expr_new_symbol(SYM_Equal),
                (Expr*[]){ expr_copy((Expr*)var), expr_copy(val) }, 2);
            /* Over the Reals the parameters are real and the Reals
             * collapse above has already judged each root. */
            Expr* chk = reals ? NULL : parametric_root_condition(poly, var, val, opts);
            if (chk) term = expr_new_function(expr_new_symbol(SYM_And),
                                              (Expr*[]){ chk, term }, 2);
        }
        terms[nt++] = term;
    }
    expr_free(sols);

    if (!ok) {
        for (size_t i = 0; i < nt; i++) expr_free(terms[i]);
        free(terms);
        if (all_values) expr_free(all_values);
        return NULL;
    }
    if (all_values) {
        for (size_t i = 0; i < nt; i++) expr_free(terms[i]);
        free(terms);
        /* Solve's {{}} ("every value") is generic: across a branch cut it can
         * fail (Sqrt[z^2] == z is false at z = -1).  Reduce passes it on only
         * when the residual is identically zero; otherwise it declines. */
        if (zero_test_decide(poly) != ZERO_TEST_TRUE) {
            expr_free(all_values);
            return NULL;
        }
        return all_values;
    }
    if (nt == 0) { free(terms); return expr_new_symbol(SYM_False); }  /* {} */

    Expr* out;
    if (nt == 1) { out = terms[0]; free(terms); }
    else { out = expr_new_function(expr_new_symbol(SYM_Or), terms, nt); free(terms); }
    /* Let the evaluator flatten / tidy the And/Or combination. */
    return eval_and_free(out);
}

/* ------------------------------------------------------------------ *
 *  Solve's parametric Reals pass                                      *
 * ------------------------------------------------------------------ *
 *
 * Over the Reals every parameter is real.  A Solve value with parameters is
 * then real for all, none, or some of their values, and Solve must say which:
 * Solve[(x - a)^2 + 1 == 0, x, Reals] is {} (the roots a +- I are never
 * real), Solve[x^2 == a, x, Reals] is ConditionalExpression[+-Sqrt[a], a >= 0],
 * and a root that is real only on a measure-zero set of parameter values
 * (I a, real only at a == 0) is dropped like any non-generic case. */

/* A machine double for an exact or machine real number; false otherwise. */
static bool rp_to_double(const Expr* e, double* out) {
    if (!e) return false;
    if (e->type == EXPR_INTEGER) { *out = (double)e->data.integer; return true; }
    if (e->type == EXPR_REAL)    { *out = e->data.real; return true; }
    if (is_head(e, SYM_Rational) && e->data.function.arg_count == 2
        && e->data.function.args[0]->type == EXPR_INTEGER
        && e->data.function.args[1]->type == EXPR_INTEGER
        && e->data.function.args[1]->data.integer != 0) {
        *out = (double)e->data.function.args[0]->data.integer
             / (double)e->data.function.args[1]->data.integer;
        return true;
    }
    return false;
}

/* The rules param_i -> sample point `k` (owned List), from a fixed table of
 * rationals chosen away from the small integers where conditions such as
 * a >= 0 or a^2 == 1 change. */
static Expr* rp_sample_rules(Expr* const* ps, size_t np, int k) {
    static const int64_t num[] = { 7, -11, 23, -3, 5, 13, -17 };
    static const int64_t den[] = { 13, 7, 9, 10, 2, 11, 6 };
    Expr** rs = (Expr**)malloc((np ? np : 1) * sizeof(Expr*));
    for (size_t i = 0; i < np; i++) {
        size_t j = (i * 3 + (size_t)k) % 7;
        rs[i] = rc_fn2(SYM_Rule, expr_copy(ps[i]),
                       eval_and_free(rc_fn2(SYM_Rational, expr_new_integer(num[j]),
                                            expr_new_integer(den[j]))));
    }
    Expr* L = expr_new_function(expr_new_symbol(SYM_List), rs, np);
    free(rs);
    return L;
}

/* `e` (borrowed) under the rules `pt` (borrowed), evaluated. */
static Expr* rp_at(const Expr* e, const Expr* pt) {
    return eval_and_free(rc_fn2(SYM_ReplaceAll, expr_copy((Expr*)e), expr_copy((Expr*)pt)));
}

/* Is v real at the sample point `pt`?  1 yes, 0 no, -1 unknown (not numeric,
 * or an imaginary part too small to tell from rounding). */
static int rp_sample_real(const Expr* v, const Expr* pt) {
    Expr* at = rp_at(v, pt);
    Expr* im = eval_and_free(expr_new_function(expr_new_symbol(SYM_N),
        (Expr*[]){ expr_new_function(expr_new_symbol(SYM_Im), (Expr*[]){ expr_copy(at) }, 1) }, 1));
    Expr* ab = eval_and_free(expr_new_function(expr_new_symbol(SYM_N),
        (Expr*[]){ expr_new_function(expr_new_symbol(SYM_Abs), (Expr*[]){ at }, 1) }, 1));
    double di = 0.0, da = 0.0;
    int r = -1;
    if (rp_to_double(im, &di) && rp_to_double(ab, &da) && isfinite(di) && isfinite(da)) {
        double tol = 1e-9 * (1.0 + da);
        if (fabs(di) == 0.0) r = 1;
        else if (fabs(di) > tol) r = 0;
    }
    expr_free(im); expr_free(ab);
    return r;
}

/* The truth of the condition `c` at `pt`: 1, 0, or -1 when undecided. */
static int rp_sample_cond(const Expr* c, const Expr* pt) {
    Expr* t = rp_at(c, pt);
    int r = (t->type == EXPR_SYMBOL && t->data.symbol.name == SYM_True) ? 1
          : (t->type == EXPR_SYMBOL && t->data.symbol.name == SYM_False) ? 0 : -1;
    expr_free(t);
    return r;
}

/* Does the expression contain a head that ComplexExpand leaves unresolved? */
static bool rp_has_unresolved(const Expr* e) {
    if (!e || e->type != EXPR_FUNCTION) return false;
    const Expr* h = e->data.function.head;
    if (h->type == EXPR_SYMBOL) {
        const char* n = h->data.symbol.name;
        if (n == SYM_Re || n == SYM_Im || n == SYM_Arg || n == SYM_Abs
            || n == SYM_Conjugate || n == SYM_Sign || n == SYM_Root) return true;
    } else if (rp_has_unresolved(h)) {
        return true;
    }
    for (size_t i = 0; i < e->data.function.arg_count; i++)
        if (rp_has_unresolved(e->data.function.args[i])) return true;
    return false;
}

static bool rp_is_sym(const Expr* e, const char* n) {
    return e && e->type == EXPR_SYMBOL && e->data.symbol.name == n;
}

/* Reduce[c, params, Reals] under message suppression (owned); *unwind is set
 * when an abort / timeout is in flight, and the result is then not usable. */
static Expr* rp_reduce(const Expr* c, bool* unwind) {
    mth_msg_suppress_push();
    Expr* r = reduce_in_params(c);
    mth_msg_suppress_pop();
    if (eval_is_inflight_unwind(r)) *unwind = true;
    return r;
}

/* Count the equations t == r in `e` (an Equal, or an Or of them); -1 when
 * `e` is something else. */
static int rp_count_points(const Expr* e, const Expr* t) {
    if (is_head(e, SYM_Equal) && e->data.function.arg_count == 2
        && expr_eq(e->data.function.args[0], t)) return 1;
    if (is_head(e, SYM_Or)) {
        int m = 0;
        for (size_t i = 0; i < e->data.function.arg_count; i++) {
            int k = rp_count_points(e->data.function.args[i], t);
            if (k < 0) return -1;
            m += k;
        }
        return m;
    }
    return -1;
}

static bool rp_measure_zero(const Expr* c);
static bool rp_mentions_name(const Expr* e, const char* name);
static Expr* rp_drop_measure_zero_disjuncts(Expr* c);
static int64_t rp_leaf_count(const Expr* e);

/* The reality of Root[f, k] with parameters in f: its real roots come first
 * in Root's order, ascending, so Root[f, k] is real exactly where f has at
 * least k real roots.  Reduce over the Reals (the one-parameter cylindrical
 * decomposition of reduce_realparam.c) gives that count on each cell; the
 * cells where it is at least k, less the measure-zero ones, are the
 * condition.  1 / 0 / 2 (with *cond_out, unreduced) as for
 * reduce_value_reality_generic, -1 when Reduce declines or answers in another
 * shape. */
static int rp_root_reality(const Expr* v, Expr** cond_out, bool* unwind) {
    *cond_out = NULL;
    if (!is_head(v, SYM_Root) || v->data.function.arg_count != 2
        || v->data.function.args[1]->type != EXPR_INTEGER) return -1;
    int64_t k = v->data.function.args[1]->data.integer;
    if (k < 1) return -1;
    Expr* t = expr_new_symbol("Solve`roott");
    Expr* p = eval_and_free(expr_new_function(expr_copy(v->data.function.args[0]),
                                              (Expr*[]){ expr_copy(t) }, 1));
    Expr* eq = rc_fn2(SYM_Equal, p, expr_new_integer(0));
    mth_msg_suppress_push();
    Expr* red = eval_and_free(rc_fn3(SYM_Reduce, eq, expr_copy(t), expr_new_symbol(SYM_Reals)));
    mth_msg_suppress_pop();
    int verdict = -1;
    if (eval_is_inflight_unwind(red)) {
        *unwind = true;
    } else if (rp_is_sym(red, SYM_False)) {
        verdict = 0;
    } else if (!is_head(red, SYM_Reduce)) {
        const Expr* const* ds = is_head(red, SYM_Or) ? (const Expr* const*)red->data.function.args
                                                     : (const Expr* const*)&red;
        size_t nd = is_head(red, SYM_Or) ? red->data.function.arg_count : 1;
        Expr** cs = (Expr**)malloc((nd ? nd : 1) * sizeof(Expr*));
        size_t nc = 0;
        bool ok = true;
        for (size_t i = 0; i < nd && ok; i++) {
            const Expr* d = ds[i];
            /* cond && (t == r1 || ...), or a bare t == r (no condition) */
            const Expr* pts = d;
            Expr* cond = NULL;
            if (is_head(d, SYM_And)) {
                size_t na = d->data.function.arg_count, npts = 0;
                Expr** cc = (Expr**)malloc(na * sizeof(Expr*));
                size_t ncc = 0;
                for (size_t j = 0; j < na; j++) {
                    const Expr* c = d->data.function.args[j];
                    if (rp_mentions_name(c, t->data.symbol.name)) { pts = c; npts++; }
                    else cc[ncc++] = expr_copy((Expr*)c);
                }
                if (npts != 1) ok = false;
                cond = ncc == 1 ? cc[0]
                     : expr_new_function(expr_new_symbol(SYM_And), cc, ncc);
                free(cc);
            }
            int m = ok ? rp_count_points(pts, t) : -1;
            if (m < 0) ok = false;
            if (ok && m >= k && !(cond && rp_measure_zero(cond)))
                cs[nc++] = cond ? cond : expr_new_symbol(SYM_True);
            else
                expr_free(cond);
        }
        if (ok) {
            if (nc == 0) verdict = 0;
            else {
                *cond_out = nc == 1 ? cs[0]
                          : expr_new_function(expr_new_symbol(SYM_Or), cs, nc);
                verdict = 2;
            }
        } else {
            for (size_t i = 0; i < nc; i++) expr_free(cs[i]);
        }
        free(cs);
    }
    expr_free(red);
    expr_free(t);
    return verdict;
}

int reduce_value_reality_generic(const Expr* v, Expr** cond_out) {
    *cond_out = NULL;
    if (!has_free_symbol(v)) return -1;
    bool unwind = false;
    int verdict = -1;
    Expr* cond = NULL;
    Expr* rc = NULL;
    if (is_head(v, SYM_Root)) {
        verdict = rp_root_reality(v, &rc, &unwind);
        if (unwind) { expr_free(rc); return -1; }
        if (verdict != 2) { expr_free(rc); rc = NULL; }
        if (verdict == -1) return -1;
        if (verdict == 0) goto crosscheck;
        /* rc: the condition, reduced below */
    } else {
        rc = real_value_cond_rec(v);
    }
    if (rc) {
        /* Solve answers for generic parameter values: a measure-zero
         * exclusion (b != 0 from a 1/b) is not part of the condition. */
        rc = drop_unequal_conjuncts(eval_and_free(rc));
        if (!rc) rc = expr_new_symbol(SYM_True);
        if (rp_is_sym(rc, SYM_True))       verdict = 1;
        else if (rp_is_sym(rc, SYM_False)) verdict = 0;
        else {
            Expr* red = rp_reduce(rc, &unwind);
            if (unwind) { expr_free(red); expr_free(rc); return -1; }
            if (is_head(red, SYM_Reduce)) { expr_free(red); cond = rc; rc = NULL; }
            else {
                if (!rp_is_sym(red, SYM_True) && !rp_is_sym(red, SYM_False)) {
                    red = rp_drop_measure_zero_disjuncts(red);
                    /* the reduced form may be only a longer restatement:
                     * b^2 - 4 a c >= 0, not a < 0 && c >= b^2/(4 a) || ... */
                    if (rp_leaf_count(rc) < rp_leaf_count(red)) {
                        expr_free(red);
                        red = expr_copy(rc);
                    }
                }
                expr_free(rc); rc = NULL; cond = red;
            }
            if (rp_is_sym(cond, SYM_True))       { verdict = 1; expr_free(cond); cond = NULL; }
            else if (rp_is_sym(cond, SYM_False)) { verdict = 0; expr_free(cond); cond = NULL; }
            else verdict = 2;
        }
        expr_free(rc);
    } else if (!is_head(v, SYM_Root)) {
        /* An explicit I (or a head the exact condition does not know): with
         * every parameter real, ComplexExpand gives the imaginary part, and
         * the value is real exactly where it vanishes. */
        Expr* im = eval_and_free(expr_new_function(expr_new_symbol(SYM_Together),
            (Expr*[]){ expr_new_function(expr_new_symbol(SYM_ComplexExpand),
                (Expr*[]){ expr_new_function(expr_new_symbol(SYM_Im),
                    (Expr*[]){ expr_copy((Expr*)v) }, 1) }, 1) }, 1));
        if (!rp_has_unresolved(im) && !eval_is_inflight_unwind(im)) {
            Expr* eq = eval_and_free(rc_fn2(SYM_Equal, expr_copy(im), expr_new_integer(0)));
            if (rp_is_sym(eq, SYM_True) || zero_test_decide(im) == ZERO_TEST_TRUE) {
                verdict = 1;
            } else if (rp_is_sym(eq, SYM_False)) {
                verdict = 0;                         /* I + a: Im is 1 */
            } else {
                Expr* red = rp_reduce(eq, &unwind);
                if (unwind || is_head(red, SYM_Reduce)) expr_free(red);
                else if (rp_is_sym(red, SYM_True))  { verdict = 1; expr_free(red); }
                else if (rp_is_sym(red, SYM_False)) { verdict = 0; expr_free(red); }
                else { verdict = 2; cond = red; }
            }
            expr_free(eq);
        }
        expr_free(im);
    }
crosscheck:
    if (verdict == 0 || verdict == 2) {
        /* The exact condition is sufficient by construction; that it is also
         * necessary holds for the values Solve builds (a radical appears
         * linearly), not for every expression (Sqrt[-1 - a^2] Sqrt[-2 - a^2]
         * is real).  Cross-check it at sample points and decline on any
         * disagreement. */
        Expr** ps = NULL;
        size_t np = 0;
        free_symbols_rec(v, &ps, &np);
        for (int k = 0; k < 5 && verdict != -1; k++) {
            Expr* pt = rp_sample_rules(ps, np, k);
            int s = rp_sample_real(v, pt);
            int c = verdict == 0 ? 0 : rp_sample_cond(cond, pt);
            if (s >= 0 && c >= 0 && s != c) verdict = -1;
            expr_free(pt);
        }
        for (size_t i = 0; i < np; i++) expr_free(ps[i]);
        free(ps);
    }
    if (verdict == 2) *cond_out = cond;
    else expr_free(cond);
    return verdict;
}

/* True when the reduced condition `c` holds only on a measure-zero set of
 * parameter values: every disjunct carries an equation (a == 0,
 * a == 1 && b > 0) or an integrality condition. */
static bool rp_measure_zero(const Expr* c) {
    if (!c) return false;
    if (c->type == EXPR_SYMBOL) return c->data.symbol.name == SYM_False;
    if (is_head(c, SYM_Equal)) return true;
    if (is_head(c, SYM_Element) && c->data.function.arg_count == 2
        && (rp_is_sym(c->data.function.args[1], SYM_Integers)
            || rp_is_sym(c->data.function.args[1], SYM_Rationals))) return true;
    if (is_head(c, SYM_And)) {
        for (size_t i = 0; i < c->data.function.arg_count; i++)
            if (rp_measure_zero(c->data.function.args[i])) return true;
        return false;
    }
    if (is_head(c, SYM_Or)) {
        for (size_t i = 0; i < c->data.function.arg_count; i++)
            if (!rp_measure_zero(c->data.function.args[i])) return false;
        return c->data.function.arg_count > 0;
    }
    return false;
}

/* Does `e` mention the symbol named `name` (a head or a leaf)? */
static bool rp_mentions_name(const Expr* e, const char* name) {
    if (!e) return false;
    if (e->type == EXPR_SYMBOL) return e->data.symbol.name == name;
    if (e->type != EXPR_FUNCTION) return false;
    if (rp_mentions_name(e->data.function.head, name)) return true;
    for (size_t i = 0; i < e->data.function.arg_count; i++)
        if (rp_mentions_name(e->data.function.args[i], name)) return true;
    return false;
}

/* LeafCount[e]. */
static int64_t rp_leaf_count(const Expr* e) {
    Expr* lc = eval_and_free(expr_new_function(expr_new_symbol(SYM_LeafCount),
                                               (Expr*[]){ expr_copy((Expr*)e) }, 1));
    int64_t n = lc->type == EXPR_INTEGER ? lc->data.integer : INT64_MAX;
    expr_free(lc);
    return n;
}

/* `c` (adopted) without its Element[_, Integers] conjuncts; NULL when nothing
 * remains. */
static Expr* rp_drop_family_conjuncts(Expr* c) {
    if (!c) return NULL;
    if (is_family_element(c)) { expr_free(c); return NULL; }
    if (!is_head(c, SYM_And)) return c;
    size_t n = c->data.function.arg_count, k = 0;
    Expr** xs = (Expr**)malloc((n ? n : 1) * sizeof(Expr*));
    for (size_t i = 0; i < n; i++)
        if (!is_family_element(c->data.function.args[i]))
            xs[k++] = expr_copy(c->data.function.args[i]);
    expr_free(c);
    Expr* out = NULL;
    if (k == 1) out = xs[0];
    else if (k > 1) out = expr_new_function(expr_new_symbol(SYM_And), xs, k);
    free(xs);
    return out;
}

/* Sets *drop when the parameter conditions of the family row `row` cannot hold
 * under `assume`. */
static void rp_family_infeasible(const Expr* row, const Expr* assume, bool* drop,
                                 bool* unwind) {
    for (size_t j = 0; j < row->data.function.arg_count && !*drop && !*unwind; j++) {
        const Expr* r = row->data.function.args[j];
        if (!is_head(r, SYM_Rule) || r->data.function.arg_count != 2) continue;
        const Expr* val = r->data.function.args[1];
        if (!is_head(val, SYM_ConditionalExpression) || val->data.function.arg_count != 2)
            continue;
        Expr* pc = rp_drop_family_conjuncts(expr_copy(val->data.function.args[1]));
        if (!pc) continue;
        if (has_free_symbol(pc)) {
            Expr* both = rc_fn2(SYM_And, expr_copy((Expr*)assume), expr_copy(pc));
            Expr* fe = rp_reduce(both, unwind);
            expr_free(both);
            if (!*unwind && rp_is_sym(fe, SYM_False)) *drop = true;
            expr_free(fe);
        }
        expr_free(pc);
    }
}

/* An Or condition without its measure-zero disjuncts, when one that is not
 * remains (a > 0 && c <= b^2/(4 a) || a == 0: the a == 0 case is no case of
 * the generic answer).  Adopts `c`. */
static Expr* rp_drop_measure_zero_disjuncts(Expr* c) {
    if (!is_head(c, SYM_Or)) return c;
    size_t n = c->data.function.arg_count, k = 0;
    Expr** xs = (Expr**)malloc((n ? n : 1) * sizeof(Expr*));
    for (size_t i = 0; i < n; i++)
        if (!rp_measure_zero(c->data.function.args[i]))
            xs[k++] = expr_copy(c->data.function.args[i]);
    Expr* out;
    if (k == 0 || k == n) {
        for (size_t i = 0; i < k; i++) expr_free(xs[i]);
        out = c;
    } else {
        expr_free(c);
        out = k == 1 ? xs[0] : expr_new_function(expr_new_symbol(SYM_Or), xs, k);
    }
    free(xs);
    return out;
}

/* One Solve row (borrowed) through the pass: *drop when it has no real
 * member, else the row to keep (owned; NULL keeps `row` as it is).  *unwind
 * on an in-flight abort. */
static Expr* rp_row(const Expr* row, const Expr* assume, const Expr* constraint,
                    const char* fam_head, bool* drop, bool* unwind) {
    *drop = false;
    if (!is_head(row, SYM_List) || row->data.function.arg_count == 0) return NULL;
    if (fam_head && rp_mentions_name(row, fam_head)) {
        /* A periodic family keeps its own conditions (the collapse decided
         * them); assumptions that contradict them drop it
         * (Solve[Sin[x] == a, x, Reals, Assumptions -> a > 2] is {}). */
        if (assume) rp_family_infeasible(row, assume, drop, unwind);
        return NULL;
    }
    size_t n = row->data.function.arg_count;
    for (size_t j = 0; j < n; j++) {
        const Expr* r = row->data.function.args[j];
        if (!is_head(r, SYM_Rule) || r->data.function.arg_count != 2) return NULL;
    }
    Expr* total = constraint ? expr_copy((Expr*)constraint) : NULL;
    bool changed = constraint != NULL, undecided = false;
    for (size_t j = 0; j < n && !*drop; j++) {
        const Expr* val = row->data.function.args[j]->data.function.args[1];
        const Expr* value = val;
        if (is_head(val, SYM_ConditionalExpression) && val->data.function.arg_count == 2) {
            value = val->data.function.args[0];
            /* -Pi < Im[a] <= Pi (Log's strip) is True for a real a */
            Expr* c = realify_cond(val->data.function.args[1]);
            changed = true;
            if (c && rp_is_sym(c, SYM_False)) { expr_free(c); *drop = true; break; }
            total = rc_and_unique(total, c);
        }
        if (!has_free_symbol(value)) continue;
        Expr* vc = NULL;
        int r = reduce_value_reality_generic(value, &vc);
        if (r == 0) *drop = true;
        else if (r == -1) undecided = true;
        else if (r == 2) { total = rc_and_unique(total, vc); changed = true; }
    }
    if (*drop) { expr_free(total); return NULL; }
    if (!changed) { expr_free(total); return NULL; }

    Expr* cond = NULL;
    if (total) {
        Expr* red = rp_reduce(total, unwind);
        if (*unwind) { expr_free(red); expr_free(total); return NULL; }
        if (is_head(red, SYM_Reduce)) { expr_free(red); red = expr_copy(total); }
        if (rp_is_sym(red, SYM_False) || (!undecided && rp_measure_zero(red))) {
            /* No real member, or real only on a measure-zero set of parameter
             * values: not a generic solution. */
            expr_free(red); expr_free(total);
            *drop = true;
            return NULL;
        }
        if (!rp_is_sym(red, SYM_True)) red = rp_drop_measure_zero_disjuncts(red);
        if (rp_is_sym(red, SYM_True)) { expr_free(red); red = NULL; }
        else if (rp_leaf_count(total) < rp_leaf_count(red)) {
            /* the reduced form is only a restatement: keep the shorter one
             * (b^2 - 4 c >= 0, not c <= 0 || c > 0 && (b <= -2 Sqrt[c] || ...)) */
            expr_free(red);
            red = eval_and_free(expr_copy(total));
        }
        cond = red;
        expr_free(total);
    }
    if (cond) {
        /* Under the assumptions, a condition they imply is dropped and a
         * contradicted one drops the row. */
        if (assume) {
            Expr* both = rc_fn2(SYM_And, expr_copy((Expr*)assume), expr_copy(cond));
            Expr* fe = rp_reduce(both, unwind);
            expr_free(both);
            bool infeasible = rp_is_sym(fe, SYM_False);
            expr_free(fe);
            if (*unwind) { expr_free(cond); return NULL; }
            if (infeasible) { expr_free(cond); *drop = true; return NULL; }
            Expr* imp = rc_fn2(SYM_Implies, expr_copy((Expr*)assume), expr_copy(cond));
            Expr* ie = rp_reduce(imp, unwind);
            expr_free(imp);
            bool implied = rp_is_sym(ie, SYM_True);
            expr_free(ie);
            if (*unwind) { expr_free(cond); return NULL; }
            if (implied) { expr_free(cond); cond = NULL; }
        }
    }
    if (cond) {
        /* A condition that fails only on a measure-zero set (a < 0 || a > 0)
         * is generic: no condition. */
        Expr* neg = expr_new_function(expr_new_symbol(SYM_Not), (Expr*[]){ expr_copy(cond) }, 1);
        Expr* ne = rp_reduce(neg, unwind);
        expr_free(neg);
        bool generic = !is_head(ne, SYM_Reduce) && rp_measure_zero(ne);
        expr_free(ne);
        if (*unwind) { expr_free(cond); return NULL; }
        if (generic) { expr_free(cond); cond = NULL; }
    }
    Expr** rules = (Expr**)malloc(n * sizeof(Expr*));
    for (size_t j = 0; j < n; j++) {
        const Expr* r = row->data.function.args[j];
        const Expr* val = r->data.function.args[1];
        const Expr* value = (is_head(val, SYM_ConditionalExpression)
                             && val->data.function.arg_count == 2)
                          ? val->data.function.args[0] : val;
        Expr* nv = cond ? rc_fn2(SYM_ConditionalExpression, expr_copy((Expr*)value),
                                 expr_copy(cond))
                        : expr_copy((Expr*)value);
        rules[j] = rc_fn2(SYM_Rule, expr_copy(r->data.function.args[0]), nv);
    }
    expr_free(cond);
    Expr* out = expr_new_function(expr_new_symbol(SYM_List), rules, n);
    free(rules);
    return out;
}

Expr* reduce_reals_param_rows(Expr* sols, const Expr* assume, const Expr* constraint,
                              const char* fam_head) {
    if (!is_head(sols, SYM_List) || g_rp_pass_depth > 0) return sols;
    if (assume && rp_is_sym(assume, SYM_True)) assume = NULL;
    g_rp_pass_depth++;
    size_t n = sols->data.function.arg_count;
    Expr** kept = (Expr**)malloc((n ? n : 1) * sizeof(Expr*));
    size_t nk = 0;
    bool unwind = false;
    for (size_t i = 0; i < n && !unwind; i++) {
        const Expr* row = sols->data.function.args[i];
        bool drop = false;
        Expr* nr = rp_row(row, assume, constraint, fam_head, &drop, &unwind);
        if (unwind) { expr_free(nr); break; }
        if (drop) continue;
        kept[nk++] = nr ? nr : expr_copy((Expr*)row);
    }
    if (g_rp_pass_depth > 0) g_rp_pass_depth--;
    if (unwind) {                       /* an abort in flight: leave it as it was */
        for (size_t i = 0; i < nk; i++) expr_free(kept[i]);
        free(kept);
        return sols;
    }
    Expr* out = eval_and_free(expr_new_function(expr_new_symbol(SYM_List), kept, nk));
    free(kept);
    expr_free(sols);
    return out;
}
