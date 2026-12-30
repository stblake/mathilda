/*
 * product_viete.c -- Product`Viete: Viete-type cosine products via the
 * double-angle telescoping identity.
 *
 * For a body Cos[a(k)] whose angle halves each step (a(k+1) == a(k)/2), the
 * infinite product telescopes:
 *
 *   prod_{k=imin}^Inf Cos[a(k)]
 *     = prod_{j=0}^Inf Cos[y / 2^j]              (y = a(imin))
 *     = Sin[2 y] / (2 y),
 *
 * because prod_{j=1}^N cos(x/2^j) = sin(x)/(2^N sin(x/2^N)) -> sin(x)/x, and
 * shifting the index so the product starts at j=0 replaces x by 2y.
 *
 *   Product[Cos[Pi/2^(k+1)], {k, 1, Infinity}]  ->  Sin[Pi/2]/(Pi/2) = 2/Pi.
 *
 * The angle-halving test is representation-independent: Simplify[a(k+1)/a(k)]
 * must be exactly 1/2.  This also guarantees convergence (the factors -> 1).
 *
 * Memory contract: takes ownership of res but must not free it; returns an
 * owned closed form or NULL to fall through.
 */

#include "product_internal.h"
#include "symtab.h"
#include "eval.h"
#include "expr.h"
#include "attr.h"
#include "sym_names.h"
#include <string.h>
#include <stdlib.h>

static bool is_inf_sym(const Expr* e) {
    return e->type == EXPR_SYMBOL && e->data.symbol.name == SYM_Infinity;
}

static bool head_sym_is(const Expr* e, const char* name) {
    return e && e->type == EXPR_FUNCTION
        && e->data.function.head->type == EXPR_SYMBOL
        && strcmp(e->data.function.head->data.symbol.name, name) == 0;
}

/* True iff e is exactly the rational 1/2 (Rational[1,2]). */
static bool is_one_half(const Expr* e) {
    return e && e->type == EXPR_FUNCTION
        && e->data.function.head->type == EXPR_SYMBOL
        && e->data.function.head->data.symbol.name == SYM_Rational
        && e->data.function.arg_count == 2
        && e->data.function.args[0]->type == EXPR_INTEGER
        && e->data.function.args[0]->data.integer == 1
        && e->data.function.args[1]->type == EXPR_INTEGER
        && e->data.function.args[1]->data.integer == 2;
}

/* The core: prod_{k >= imin} Cos[angle(k)] for a halving angle, or NULL.
 * Cosh[a] is Cos[I a] (prod Cosh[x/2^k], k >= 1, = Sinh[x]/x). */
static Expr* viete_cos(Expr* f, Expr* var, Expr* imin) {
    bool hyper = head_sym_is(f, "Cosh");
    if (!(head_sym_is(f, "Cos") || hyper) || f->data.function.arg_count != 1) return NULL;
    Expr* angle_own = hyper ? prod_eval("Times", (Expr*[]){ expr_new_symbol(SYM_I),
                                  expr_copy(f->data.function.args[0]) }, 2)
                            : expr_copy(f->data.function.args[0]);
    Expr* angle = angle_own;
    if (prod_free_of(angle, var)) { expr_free(angle_own); return NULL; }

    /* Angle-halving test: Simplify[angle(k+1)/angle(k)] == 1/2. */
    Expr* kp1 = expr_new_function(expr_new_symbol(SYM_Plus),
                    (Expr*[]){ expr_copy(var), expr_new_integer(1) }, 2);
    Expr* a_next = prod_subst(angle, var, kp1);
    expr_free(kp1);
    Expr* ratio_raw = prod_div(a_next, angle);      /* a(k+1) / a(k) */
    expr_free(a_next);
    Expr* ratio = prod_eval("Simplify", (Expr*[]){ ratio_raw }, 1);  /* adopts */
    bool halving = is_one_half(ratio);
    expr_free(ratio);
    if (!halving) { expr_free(angle_own); return NULL; }

    /* Closed form: y = angle(imin), x = 2 y, result = Sin[x]/x. */
    Expr* y = prod_subst(angle, var, imin);
    Expr* x = expr_new_function(expr_new_symbol(SYM_Times),
                  (Expr*[]){ expr_new_integer(2), y }, 2);   /* adopts y */
    Expr* xe = evaluate(x);
    expr_free(x);
    Expr* sinx = expr_new_function(expr_new_symbol(SYM_Sin),
                     (Expr*[]){ expr_copy(xe) }, 1);
    Expr* out = prod_div(sinx, xe);
    expr_free(sinx);
    expr_free(xe);
    expr_free(angle_own);
    return out;
}

Expr* builtin_product_viete(Expr* res) {
    Expr *f, *var, *imin, *imax;
    bool definite;
    if (!product_stage_args(res, &f, &var, &imin, &imax, &definite)) return NULL;
    if (!definite || !is_inf_sym(imax)) return NULL;

    /* A fixed integer power of a Viete body: the partial products are the
     * m-th powers of the Viete partial products, so the limit is too
     * (Product[Cos[x/2^k]^2, {k, 1, Infinity}] = Sin[x]^2/x^2). */
    Expr* g = f;
    int64_t m = 1;
    if (head_sym_is(f, "Power") && f->data.function.arg_count == 2
        && f->data.function.args[1]->type == EXPR_INTEGER
        && f->data.function.args[1]->data.integer != 0) {
        g = f->data.function.args[0];
        m = f->data.function.args[1]->data.integer;
    }
    /* Sec / Sech are Cos^-1 / Cosh^-1 (1/Cos[x/2^k] evaluates to Sec). */
    Expr* recip = NULL;
    if ((head_sym_is(g, "Sec") || head_sym_is(g, "Sech")) && g->data.function.arg_count == 1) {
        recip = prod_eval(head_sym_is(g, "Sec") ? "Cos" : "Cosh",
                          (Expr*[]){ expr_copy(g->data.function.args[0]) }, 1);
        g = recip;
        m = -m;
    }
    Expr* out = viete_cos(g, var, imin);
    if (recip) expr_free(recip);
    if (!out && m == 1) {
        /* The half-angle form (1 + Cos[a])/2 = Cos[a/2]^2. */
        Expr* c = prod_eval("Expand", (Expr*[]){ prod_eval("Plus", (Expr*[]){
                      prod_eval("Times", (Expr*[]){ expr_new_integer(2), expr_copy(f) }, 2),
                      expr_new_integer(-1) }, 2) }, 1);
        if (head_sym_is(c, "Cos") && c->data.function.arg_count == 1) {
            Expr* half = prod_eval("Cos", (Expr*[]){ prod_eval("Times", (Expr*[]){
                             expr_new_function(expr_new_symbol(SYM_Rational), (Expr*[]){
                                 expr_new_integer(1), expr_new_integer(2) }, 2),
                             expr_copy(c->data.function.args[0]) }, 2) }, 1);
            out = viete_cos(half, var, imin);
            expr_free(half);
            m = 2;
        }
        expr_free(c);
    }
    if (out && m != 1)
        out = prod_eval("Power", (Expr*[]){ out, expr_new_integer(m) }, 2);
    return out;
}

void product_viete_init(void) {
    symtab_add_builtin("Product`Viete", builtin_product_viete);
    symtab_get_def("Product`Viete")->attributes |= ATTR_PROTECTED;
    symtab_set_docstring("Product`Viete",
        "Product`Viete[f, i, imin, Infinity] evaluates Viete-type cosine "
        "products prod Cos[a(i)] whose angle halves each step "
        "(a(i+1)==a(i)/2) via Sin[2 a(imin)]/(2 a(imin)); also Cosh, Sec, Sech, "
        "a fixed integer power of these, and the half-angle form "
        "(1 + Cos[a(i)])/2. Returns unevaluated otherwise.");
}
