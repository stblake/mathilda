/* roots.c -- Roots[lhs == rhs, var]: the roots of a polynomial equation as a
 * disjunction of equations, var == r1 || var == r2 || ..., each root repeated
 * by its multiplicity (Roots[(x - 1)^2 == 0, x] is x == 1 || x == 1).
 *
 * The root set is Solve's: Solve already returns a polynomial's roots with
 * multiplicity, in radicals through degree four and as Root objects beyond,
 * so Roots is a thin restatement of its answer rather than a second solver.
 * Two degenerate equations: an identity (0 == 0) is True and an inconsistent
 * one (1 == 0) is False.  A non-polynomial equation draws Roots::poly and
 * stays unevaluated. */

#include "expr.h"
#include "eval.h"
#include "symtab.h"
#include "attr.h"
#include "sym_names.h"
#include "message.h"
#include "print.h"
#include <stdlib.h>
#include <string.h>

static bool rt_is_head(const Expr* e, const char* h) {
    return e->type == EXPR_FUNCTION && e->data.function.head->type == EXPR_SYMBOL &&
           e->data.function.head->data.symbol.name == h;
}

static Expr* rt_fn2(const char* h, Expr* a, Expr* b) {
    Expr* args[2] = { a, b };
    return expr_new_function(expr_new_symbol(h), args, 2);
}

/* Roots[lhs == rhs, var] (options such as Cubics -> False are accepted and
 * ignored: the radical / Root form is Solve's). */
Expr* builtin_roots(Expr* res) {
    if (res->type != EXPR_FUNCTION || res->data.function.arg_count < 2) return NULL;
    Expr** A = res->data.function.args;
    for (size_t i = 2; i < res->data.function.arg_count; i++)
        if (!rt_is_head(A[i], SYM_Rule) && !rt_is_head(A[i], SYM_RuleDelayed)) return NULL;
    Expr* eqn = A[0];
    Expr* var = A[1];
    /* An equation that evaluated before Roots saw it (0 == 0, 1 == 0). */
    if (eqn->type == EXPR_SYMBOL &&
        (eqn->data.symbol.name == SYM_True || eqn->data.symbol.name == SYM_False))
        return expr_new_symbol(eqn->data.symbol.name);
    if (!rt_is_head(eqn, SYM_Equal) || eqn->data.function.arg_count != 2) return NULL;
    if (var->type == EXPR_INTEGER || var->type == EXPR_REAL) return NULL;

    /* lhs - rhs must be a polynomial in var. */
    Expr* diff = rt_fn2(SYM_Plus, expr_copy(eqn->data.function.args[0]),
                        rt_fn2(SYM_Times, expr_new_integer(-1),
                               expr_copy(eqn->data.function.args[1])));
    Expr* pq = rt_fn2(SYM_PolynomialQ, diff, expr_copy(var));
    Expr* pqv = evaluate(pq);
    expr_free(pq);
    bool poly = pqv->type == EXPR_SYMBOL && pqv->data.symbol.name == SYM_True;
    expr_free(pqv);
    if (!poly) {
        char* es = expr_to_string(eqn);
        char* vs = expr_to_string(var);
        mth_message("Roots", "poly", "%s is not a polynomial equation in %s.", es, vs);
        free(es); free(vs);
        return NULL;
    }

    Expr* call = rt_fn2(SYM_Solve, expr_copy(eqn), expr_copy(var));
    Expr* sols = evaluate(call);
    expr_free(call);
    if (!rt_is_head(sols, SYM_List)) { expr_free(sols); return NULL; }
    size_t n = sols->data.function.arg_count;
    if (n == 0) { expr_free(sols); return expr_new_symbol(SYM_False); }
    Expr** terms = malloc(sizeof(Expr*) * n);
    size_t nt = 0;
    bool ok = true;
    for (size_t i = 0; i < n && ok; i++) {
        Expr* s = sols->data.function.args[i];
        if (!rt_is_head(s, SYM_List)) { ok = false; break; }
        if (s->data.function.arg_count == 0) {       /* {{}}: every var is a root */
            for (size_t j = 0; j < nt; j++) expr_free(terms[j]);
            free(terms); expr_free(sols);
            return expr_new_symbol(SYM_True);
        }
        Expr* r = s->data.function.args[0];
        if (s->data.function.arg_count != 1 || !rt_is_head(r, SYM_Rule) ||
            !expr_eq(r->data.function.args[0], var)) { ok = false; break; }
        terms[nt++] = rt_fn2(SYM_Equal, expr_copy(var), expr_copy(r->data.function.args[1]));
    }
    expr_free(sols);
    if (!ok) {
        for (size_t j = 0; j < nt; j++) expr_free(terms[j]);
        free(terms);
        return NULL;
    }
    /* Built as an inert Or node: Or would merge the repeated roots that carry
     * the multiplicity, so a single root is returned bare and several are held
     * together without re-evaluating the disjunction. */
    Expr* out = nt == 1 ? terms[0] : expr_new_function(expr_new_symbol(SYM_Or), terms, nt);
    free(terms);
    return out;
}

void roots_init(void) {
    symtab_add_builtin("Roots", builtin_roots);
    symtab_get_def("Roots")->attributes |= ATTR_PROTECTED;
    symtab_set_docstring("Roots",
        "Roots[lhs == rhs, var]\n\tyields a disjunction of equations var == r1 || var == r2 || ... giving the\n"
        "\troots of the polynomial equation, each repeated by its multiplicity. Radicals\n"
        "\tthrough degree four, Root objects beyond (the roots are Solve's). An identity\n"
        "\tgives True and an inconsistent equation False; a non-polynomial equation\n"
        "\tdraws Roots::poly.");
}
