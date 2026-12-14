/* rsolve.c -- RSolve and RSolveValue: closed forms of recurrence equations.
 *
 *   RSolve[eqns, a[n], n]        {{a[n] -> expr}}
 *   RSolve[eqns, a, n]           {{a -> Function[{n}, expr]}}
 *   RSolve[eqns, {a, b, ...}, n] systems
 *   RSolveValue[eqns, f, n]      the value (expr, Function, or a list) alone
 *
 * The methods are programs in the language itself, in src/internal/RSolve.m
 * (read on first use), over Solve, Sum, Product and the hypergeometric
 * solver Sum`HyperSolutions (Petkovsek's Hyper, src/sum/sum_zeilberger.c).
 *
 * PLAN (issue #166).  The equations are normalised first: a chained Equal
 * (a[0] == a[1] == 1) is split into its pairs, And and nested lists are
 * flattened, and each equation is classified as a recurrence (the function
 * at arguments n + k, k an integer) or an initial condition (the function at
 * explicit arguments only).  The recurrence is shifted so that its lowest
 * shift is 0, and the function values a[n + k] are replaced by placeholders,
 * which tells a linear recurrence (coefficients c_k(n), right side f(n)) from
 * a nonlinear one.  Methods, in order:
 *
 *  1. First order, linear (any coefficients): a(n + 1) = p(n) a(n) + q(n) is
 *     a(n) = P(n) (C[1] + Sum_{k=0}^{n-1} q(k)/P(k + 1)), P(n) = Prod_{j=1}^{n-1}
 *     p(j), through Product and Sum.  This is the reference's normalisation
 *     (a[n] == 3 a[n-1] gives 3^(n-1) C[1]).
 *  2. Constant coefficients, order >= 2: the characteristic polynomial's
 *     roots r with multiplicity m give the basis n^j r^n, j < m (Root objects
 *     for irreducible factors of degree >= 3, the binomial x^d - c in the
 *     order r w^k of its principal root; x^2 - x - 1 gives Fibonacci and
 *     LucasL).  A right side that is a sum of polynomial times exponential
 *     (trigonometric terms through their exponentials) gets a particular
 *     solution by undetermined coefficients, n^m Q(n) b^n.
 *  3. Polynomial coefficients, order 2 .. 5: the hypergeometric solutions
 *     from Hyper; a full set is the general solution, and at order 2 a single
 *     one is completed by reduction of order (the d'Alembertian solution
 *     y1 Sum Prod).  A hypergeometric right side h(n) is annihilated by one
 *     more order, and the particular solution read off the extended basis.
 *  4. Linear systems with constant coefficients: the roots of the
 *     determinant of the operator matrix give the basis, the coefficient
 *     vectors come from linear algebra, and the constants are the initial
 *     values (the reference's convention, C[i] = x_i(0) for a first-order
 *     system).
 *  5. Nonlinear first order: a(n+1) = c a(n)^k by a logarithm
 *     (c^(1/(1-k)) E^(k^n C[1])), the Mobius map (alpha a + beta)/(gamma a +
 *     delta) by the reciprocal (beta = 0) or the linear second-order
 *     recurrence of a(n) = u(n+1)/(gamma u(n)) - delta/gamma.
 *
 * Every candidate is verified before it is returned: each recurrence's
 * residual, with the solution substituted at its shifts, must be zero
 * (PossibleZeroQ), and each initial condition must hold.  A candidate that
 * fails is dropped, and when no method succeeds the call stays unevaluated.
 * q-difference equations (a[q n]) and recurrences of other shapes stay
 * unevaluated.  RSolve is symbolic: it has no numeric fast path (no
 * packed-array, NDArray or Compile surface applies). */

#include "expr.h"
#include "eval.h"
#include "symtab.h"
#include "attr.h"
#include "sym_names.h"
#include "message.h"
#include "loadmodule.h"
#include <stdlib.h>
#include <string.h>

static MthLazyLoad rs_load;          /* attempt state; see mathilda_lazy_due */
static bool rs_load_ok = false;

static bool rs_ensure_loaded(void) {
    if (mathilda_lazy_due(&rs_load)) {
        mth_msg_suppress_push();
        rs_load_ok = mathilda_lazy_load_module(&rs_load, "RSolve.m") != 0;
        mth_msg_suppress_pop();
        if (!rs_load_ok)
            mth_message("RSolve", "nofile", "cannot locate src/internal/RSolve.m on disk.");
    }
    return rs_load_ok;
}

/* RSolve`Main[eqns, funcs, n, {opts}, valueQ]; NULL (unevaluated) when the
 * program returns $Failed. */
static Expr* rs_dispatch(Expr* res, bool value) {
    if (res->type != EXPR_FUNCTION || res->data.function.arg_count < 3) return NULL;
    size_t argc = res->data.function.arg_count;
    Expr* n = res->data.function.args[2];
    if (n->type != EXPR_SYMBOL) return NULL;
    if (!rs_ensure_loaded()) return NULL;
    Expr** opts = malloc(sizeof(Expr*) * (argc - 3 + 1));
    for (size_t i = 3; i < argc; i++) opts[i - 3] = expr_copy(res->data.function.args[i]);
    Expr* optl = expr_new_function(expr_new_symbol(SYM_List), opts, argc - 3);
    free(opts);
    Expr* a[5] = { expr_copy(res->data.function.args[0]), expr_copy(res->data.function.args[1]),
                   expr_copy(n), optl, expr_new_symbol(value ? SYM_True : SYM_False) };
    Expr* call = expr_new_function(expr_new_symbol("RSolve`Main"), a, 5);
    Expr* r = evaluate(call);
    expr_free(call);
    if (r->type == EXPR_SYMBOL && r->data.symbol.name == SYM_DollarFailed) { expr_free(r); return NULL; }
    if (r->type == EXPR_FUNCTION && r->data.function.head->type == EXPR_SYMBOL &&
        strcmp(r->data.function.head->data.symbol.name, "RSolve`Main") == 0) {
        expr_free(r);
        return NULL;
    }
    return r;
}

Expr* builtin_rsolve(Expr* res)      { return rs_dispatch(res, false); }
Expr* builtin_rsolvevalue(Expr* res) { return rs_dispatch(res, true); }

void rsolve_init(void) {
    symtab_add_builtin(SYM_RSolve, builtin_rsolve);
    symtab_get_def(SYM_RSolve)->attributes |= ATTR_PROTECTED;
    symtab_add_builtin(SYM_RSolveValue, builtin_rsolvevalue);
    symtab_get_def(SYM_RSolveValue)->attributes |= ATTR_PROTECTED;
    symtab_set_docstring(SYM_RSolve,
        "RSolve[eqn, a[n], n]\n\tsolves a recurrence equation for a[n], giving {{a[n] -> expr}}.\n"
        "RSolve[eqn, a, n]\n\tgives the solution as a pure function, {{a -> Function[{n}, expr]}}.\n"
        "RSolve[{eqn1, ..., ic1, ...}, {a1, a2, ...}, n]\n\tsolves a system with initial conditions.\n"
        "\tCovers linear recurrences with constant coefficients (polynomial, exponential and\n"
        "\ttrigonometric right sides), first-order linear recurrences with any coefficients\n"
        "\t(product and sum), hypergeometric and d'Alembertian solutions of recurrences with\n"
        "\tpolynomial coefficients, constant-coefficient linear systems, and the nonlinear maps\n"
        "\tc a[n]^k and (alpha a[n] + beta)/(gamma a[n] + delta). Free constants are C[1], C[2], ...\n"
        "\t(option GeneratedParameters). Every answer is verified by substitution.");
    symtab_set_docstring(SYM_RSolveValue,
        "RSolveValue[eqn, a[n], n]\n\tgives the value of a[n] solving the recurrence equation.\n"
        "RSolveValue[eqn, a, n]\n\tgives a pure function; a list of functions gives a list of values.");
}
