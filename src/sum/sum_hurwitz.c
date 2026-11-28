/*
 * sum_hurwitz.c -- Sum`Hurwitz: the p-series and its arithmetic-progression
 * shifts, for any exponent.
 *
 *     Sum_{k >= k0} c (a k + b)^(-s)  =  c a^(-s) Zeta[s, k0 + b/a]
 *
 * with a > 0 and c, a, b, s free of k (Zeta[s, 1] is written Zeta[s]).  This
 * is the definition of the Hurwitz zeta function, so the stage needs no
 * algebra on the summand: it reads the one power off the evaluated term and
 * proves the two conditions of the identity.
 *
 *   - Re s > 1: absolute convergence.  At Re s <= 1 the series diverges (its
 *     terms do not decay fast enough, and for Im s != 0 they rotate without
 *     cancelling), while Zeta[s, q] is the analytic continuation -- a finite
 *     number that is not the sum.
 *   - Re q > 0, q = k0 + b/a: every base a k + b then has a positive real part,
 *     so the principal power (a k + b)^(-s) = a^(-s) (k + b/a)^(-s) (a > 0) and
 *     (k + q)^(-s) = ((k + q)^2)^(-s/2), the summand of Zeta[s, q].  A base
 *     that reaches the negative axis breaks both.
 *
 * Each condition is decided exactly when its parts are numbers (Re[1 + 10^-13]
 * > 1 is a rational comparison, never a rounded one) and under $Assumptions
 * otherwise; one that stays undecided is returned as the condition of a
 * ConditionalExpression (Sum[1/k^s, {k, 1, Infinity}] is
 * ConditionalExpression[Zeta[s], Re[s] > 1]); one that is false declines.
 *
 * Why a stage of its own, first in the cascade.  A non-integer exponent makes
 * the summand non-rational, and every later family that takes it apart --
 * the term ratio (k/(k + 1))^s of Gosper and the hypergeometric stage, the
 * Together/Factor of the pole scan -- turns the exponent's denominator into a
 * polynomial degree: Sum[1/k^(1 + 10^-13), ...] ran Factor on k^(10^13 + 1)
 * (Factor::lrgexp, $RecursionLimit) and Simplify for minutes.  Recognising the
 * definition first costs one structural match.  Integer exponents are left to
 * Sum`Rational, whose partial fractions reduce even orders and rational
 * shifts to Pi powers and digamma values.
 *
 * Memory contract: takes ownership of res but must not free it; returns an
 * owned closed form or NULL to fall through.
 */

#include "sum_internal.h"
#include "sum.h"
#include "symtab.h"
#include "eval.h"
#include "expr.h"
#include "attr.h"
#include "arithmetic.h"   /* is_infinity_sym */
#include "sym_names.h"
#include <stdlib.h>

static bool hz_head(const Expr* e, const char* h) {
    return e && e->type == EXPR_FUNCTION && e->data.function.head->type == EXPR_SYMBOL
        && e->data.function.head->data.symbol.name == h;
}

static bool hz_is_sym(const Expr* e, const char* s) {
    return e && e->type == EXPR_SYMBOL && e->data.symbol.name == s;
}

/* base = a var + b with a, b free of var?  a_out, b_out owned on success. */
static bool hz_linear(Expr* base, Expr* var, Expr** a_out, Expr** b_out) {
    Expr* deg = sum_eval("Exponent", (Expr*[]){ expr_copy(base), expr_copy(var) }, 2);
    bool lin = deg && deg->type == EXPR_INTEGER && deg->data.integer == 1;
    if (deg) expr_free(deg);
    if (!lin) return false;
    /* Exponent reads the generic degree; PolynomialQ makes sure no other
     * function of var (Sqrt[k], Log[k]) hides beside the linear part. */
    Expr* pq = sum_eval("PolynomialQ", (Expr*[]){ expr_copy(base), expr_copy(var) }, 2);
    bool poly = hz_is_sym(pq, SYM_True);
    if (pq) expr_free(pq);
    if (!poly) return false;
    Expr* a = sum_eval("Coefficient", (Expr*[]){ expr_copy(base), expr_copy(var), sum_int(1) }, 3);
    Expr* b = sum_eval("Coefficient", (Expr*[]){ expr_copy(base), expr_copy(var), sum_int(0) }, 3);
    if (!a || !b || !sum_free_of(a, var) || !sum_free_of(b, var)) {
        if (a) expr_free(a);
        if (b) expr_free(b);
        return false;
    }
    *a_out = a; *b_out = b;
    return true;
}

/* A condition, decided: True / False symbols, or the condition still open.
 * Evaluated first (numbers compare exactly), then refined under
 * $Assumptions.  Consumes cond. */
static Expr* hz_decide(Expr* cond) {
    Expr* c = eval_and_free(cond);
    if (!c || hz_is_sym(c, SYM_True) || hz_is_sym(c, SYM_False)) return c;
    return sum_eval("Refine", (Expr*[]){ c }, 1);
}

/* t = c (a var + b)^e, with c, a, b, e free of var and exactly one factor of
 * t depending on var?  On success the four parts are owned by the caller
 * (c is 1 for a bare power); t is not consumed.  Shared with NSum's Hurwitz
 * closed form (nsum.c), which sums the same shape numerically. */
bool sum_power_of_linear(Expr* t, Expr* var, Expr** c_out, Expr** a_out,
                         Expr** b_out, Expr** e_out) {
    bool is_times = hz_head(t, SYM_Times);
    size_t n = is_times ? t->data.function.arg_count : 1;
    Expr* pw = NULL;
    size_t dep = 0;
    for (size_t i = 0; i < n; i++) {
        Expr* x = is_times ? t->data.function.args[i] : t;
        if (sum_free_of(x, var)) continue;
        dep++;
        pw = x;
    }
    if (dep != 1 || !hz_head(pw, SYM_Power) || pw->data.function.arg_count != 2)
        return false;
    Expr* ex = pw->data.function.args[1];
    if (!sum_free_of(ex, var)) return false;
    Expr *a = NULL, *b = NULL;
    if (!hz_linear(pw->data.function.args[0], var, &a, &b)) return false;
    /* c: the product of the other factors, taken structurally -- dividing by
     * the power would leave k^0. for an inexact order. */
    Expr* c;
    if (!is_times) {
        c = sum_int(1);
    } else {
        Expr** rest = malloc(sizeof(Expr*) * n);
        size_t nr = 0;
        for (size_t i = 0; i < n; i++)
            if (t->data.function.args[i] != pw) rest[nr++] = expr_copy(t->data.function.args[i]);
        c = eval_and_free(expr_new_function(expr_new_symbol(SYM_Times), rest, nr));
        free(rest);
    }
    *c_out = c; *a_out = a; *b_out = b; *e_out = expr_copy(ex);
    return true;
}

Expr* builtin_sum_hurwitz(Expr* res);

Expr* builtin_sum_hurwitz(Expr* res) {
    Expr *f, *var, *imin, *imax;
    bool definite;
    if (!sum_stage_args(res, &f, &var, &imin, &imax, &definite)) return NULL;
    if (!definite || !is_infinity_sym(imax) || is_infinity_sym(imin)) return NULL;
    if (!sum_free_of(imin, var)) return NULL;

    Expr* fn = evaluate(f);
    if (!fn) return NULL;
    Expr *c = NULL, *a = NULL, *b = NULL, *ex = NULL;
    bool shape = sum_power_of_linear(fn, var, &c, &a, &b, &ex);
    expr_free(fn);
    if (!shape) return NULL;

    /* An integer order is Sum`Rational's (see the header).  a > 0: the
     * factorisation a^(-s) (k + b/a)^(-s) needs a positive scale. */
    bool a_ok = false;
    if (!expr_is_integer_like(ex)) {
        Expr* apos = hz_decide(expr_new_function(expr_new_symbol(SYM_Greater),
                         (Expr*[]){ expr_copy(a), sum_int(0) }, 2));
        a_ok = hz_is_sym(apos, SYM_True);
        if (apos) expr_free(apos);
    }
    if (!a_ok) { expr_free(c); expr_free(a); expr_free(b); expr_free(ex); return NULL; }

    /* s = -e, q = imin + b/a. */
    Expr* s = sum_eval("Times", (Expr*[]){ sum_int(-1), ex }, 2);
    Expr* q = sum_eval("Together", (Expr*[]){
                  expr_new_function(expr_new_symbol(SYM_Plus), (Expr*[]){ expr_copy(imin),
                      expr_new_function(expr_new_symbol(SYM_Times), (Expr*[]){ b,
                          expr_new_function(expr_new_symbol(SYM_Power),
                              (Expr*[]){ expr_copy(a), sum_int(-1) }, 2) }, 2) }, 2) }, 1);

    /* The two conditions of the identity. */
    Expr* cs = hz_decide(expr_new_function(expr_new_symbol(SYM_Greater),
                   (Expr*[]){ expr_new_function(expr_new_symbol(SYM_Re), (Expr*[]){ expr_copy(s) }, 1),
                              sum_int(1) }, 2));
    Expr* cq = hz_decide(expr_new_function(expr_new_symbol(SYM_Greater),
                   (Expr*[]){ expr_new_function(expr_new_symbol(SYM_Re), (Expr*[]){ expr_copy(q) }, 1),
                              sum_int(0) }, 2));
    if (!cs || !cq || hz_is_sym(cs, SYM_False) || hz_is_sym(cq, SYM_False)) {
        if (cs) expr_free(cs);
        if (cq) expr_free(cq);
        expr_free(s); expr_free(q); expr_free(c); expr_free(a);
        return NULL;
    }

    /* value = c a^(-s) Zeta[s, q]  (Zeta[s] at q = 1). */
    bool q_one = q->type == EXPR_INTEGER && q->data.integer == 1;
    Expr* zeta = q_one
        ? expr_new_function(expr_new_symbol(SYM_Zeta), (Expr*[]){ expr_copy(s) }, 1)
        : expr_new_function(expr_new_symbol(SYM_Zeta), (Expr*[]){ expr_copy(s), expr_copy(q) }, 2);
    Expr* scale = expr_new_function(expr_new_symbol(SYM_Power),
                      (Expr*[]){ a, expr_new_function(expr_new_symbol(SYM_Times),
                                     (Expr*[]){ sum_int(-1), expr_copy(s) }, 2) }, 2);
    Expr* val = eval_and_free(expr_new_function(expr_new_symbol(SYM_Times),
                    (Expr*[]){ c, scale, zeta }, 3));
    expr_free(s); expr_free(q);

    /* Open conditions become the ConditionalExpression's condition. */
    bool open_s = !hz_is_sym(cs, SYM_True), open_q = !hz_is_sym(cq, SYM_True);
    if (!open_s && !open_q) { expr_free(cs); expr_free(cq); return val; }
    Expr* cond;
    if (open_s && open_q)
        cond = eval_and_free(expr_new_function(expr_new_symbol(SYM_And), (Expr*[]){ cs, cq }, 2));
    else if (open_s) { cond = cs; expr_free(cq); }
    else { cond = cq; expr_free(cs); }
    return eval_and_free(expr_new_function(expr_new_symbol(SYM_ConditionalExpression),
                                           (Expr*[]){ val, cond }, 2));
}

void sum_hurwitz_init(void) {
    symtab_add_builtin("Sum`Hurwitz", builtin_sum_hurwitz);
    symtab_get_def("Sum`Hurwitz")->attributes |= ATTR_PROTECTED;
    symtab_set_docstring("Sum`Hurwitz",
        "Sum`Hurwitz[f, i, imin, Infinity] sums c (a i + b)^(-s) (a > 0, a non-integer "
        "or symbolic order s) as c a^(-s) Zeta[s, imin + b/a]. Re s > 1 and "
        "Re (imin + b/a) > 0 are proved exactly or returned as the condition of a "
        "ConditionalExpression; a false condition declines.");
}
