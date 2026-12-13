/*
 * ac_util.c
 * ---------
 * Small Expr construction helpers and number conversions shared by the
 * algebraic-curves package.  See ac_internal.h.
 */
#include "ac_internal.h"
#include "checked_alloc.h"   /* mth_x*alloc: internal buffers never NULL */

#include <stdarg.h>
#include <stdlib.h>

#include "eval.h"
#include "sym_names.h"

Expr* ac_fn(const char* head, size_t n, ...) {
    Expr* stack[8];
    Expr** args = n <= 8 ? stack : mth_xmalloc(n * sizeof(Expr*));
    va_list ap;
    va_start(ap, n);
    for (size_t i = 0; i < n; i++) args[i] = va_arg(ap, Expr*);
    va_end(ap);
    Expr* r = expr_new_function(expr_new_symbol(head), args, n);
    if (args != stack) free(args);
    return r;
}

Expr* ac_list(Expr** items, size_t n) {
    return expr_new_function(expr_new_symbol(SYM_List), items, n);
}

Expr* ac_rule(Expr* k, Expr* v) {
    return ac_fn(SYM_Rule, 2, k, v);
}

Expr* ac_srule(const char* name, Expr* v) {
    return ac_rule(expr_new_string(name), v);
}

Expr* ac_eval(Expr* e) {
    return eval_and_free(e);
}

int ac_is_head(const Expr* e, const char* head) {
    return e && e->type == EXPR_FUNCTION && e->data.function.head &&
           e->data.function.head->type == EXPR_SYMBOL &&
           e->data.function.head->data.symbol.name == head;
}

int ac_is_curve_expr(const Expr* e) {
    if (!ac_is_head(e, SYM_AlgebraicCurve) || e->data.function.arg_count != 2) return 0;
    const Expr* v = e->data.function.args[1];
    if (!ac_is_head(v, SYM_List)) return 0;
    size_t nv = v->data.function.arg_count;
    if (nv != 2 && nv != 3) return 0;
    for (size_t i = 0; i < nv; i++)
        if (v->data.function.args[i]->type != EXPR_SYMBOL) return 0;
    return 1;
}

#ifdef USE_FLINT

#include "flint_bridge_internal.h"

Expr* ac_fmpz_to_expr(const fmpz_t z) {
    if (fmpz_fits_si(z)) return expr_new_integer((int64_t)fmpz_get_si(z));
    mpz_t m;
    mpz_init(m);
    fmpz_get_mpz(m, z);
    Expr* r = expr_new_bigint_from_mpz(m);
    mpz_clear(m);
    return r;
}

Expr* ac_fmpq_to_expr(const fmpq_t q) {
    return fb_fmpq_to_expr(q);
}

int ac_expr_to_fmpq(const Expr* e, fmpq_t out) {
    return fb_expr_to_fmpq(e, out);
}

#endif /* USE_FLINT */
