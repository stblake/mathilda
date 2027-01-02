/*
 * indexed.c -- Indexed[expr, {i, j, ...}], an indexed object.
 *
 * Indexed[x, {i, j}] stands for the component x_(i,j) of x.  It stays symbolic
 * while x is not a List, so it can be differentiated, solved for and replaced
 * like a variable (D[Indexed[x, 1]^2, Indexed[x, 1]] is 2 Indexed[x, {1}]); once
 * x is a List it becomes the part (Indexed[x, {2}] /. x -> {a, b} is b).
 *
 * Evaluation, as measured against the reference:
 *   Indexed[expr, i]          a single index is the list {i}
 *   Indexed[expr, {}]         expr
 *   Indexed[list, {i, ...}]   takes Part one integer index at a time while the
 *                             value is a List (packed or not); the first index
 *                             that is not an integer (a symbol, All) ends the
 *                             walk and the rest stays indexed:
 *                             Indexed[{{a, b}, {c, d}}, {1, All}] is
 *                             Indexed[{a, b}, {All}]
 *   a zero / non-integer numeric index emits Indexed::ind, an index past the
 *   end Indexed::partw; the call then stays as entered.
 * An Association (atomic in the reference) is left alone.
 *
 * Attributes NHoldRest | Protected: N does not touch the indices.  Purely
 * structural, so the packed/NDArray kernel and Compile[] surfaces do not apply;
 * a packed List is indexed straight off its buffer (ndarray_part).
 */
#include "expr.h"
#include "symtab.h"
#include "attr.h"
#include "common.h"
#include "sym_names.h"
#include "message.h"
#include "print.h"
#include "ndarray.h"
#include "linkedlist.h"

#include <stdlib.h>
#include <string.h>

static bool head_is_sym(const Expr* e, const char* name) {
    return e && e->type == EXPR_FUNCTION && e->data.function.head->type == EXPR_SYMBOL &&
           e->data.function.head->data.symbol.name == name;
}

static void indexed_msg(const char* tag, const char* fmt, const Expr* a) {
    char* s = expr_to_string_outputform((Expr*)a);
    mth_message("Indexed", tag, fmt, s ? s : "");
    free(s);
}

/* Part `k` (an integer index, nonzero) of the List `cur`.  NULL when it does
 * not exist, with Indexed::partw when `say` (a walk that has already made
 * progress returns the remainder, whose own evaluation reports it). */
static Expr* indexed_part(const Expr* cur, const Expr* k, bool say) {
    int64_t len = is_packed_list(cur) ? cur->data.ndarray.dims[0]
                : cur->type == EXPR_LINKEDLIST ? ll_length(cur->data.llist)
                                      : (int64_t)cur->data.function.arg_count;
    int64_t i = k->type == EXPR_INTEGER ? k->data.integer : 0;
    if (k->type != EXPR_INTEGER || i == 0 || i > len || -i > len) {
        if (!say) return NULL;
        char* ks = expr_to_string_outputform((Expr*)k);
        char* ls = expr_to_string_outputform((Expr*)cur);
        mth_message("Indexed", "partw", "Part %s of %s does not exist.", ks ? ks : "", ls ? ls : "");
        free(ks);
        free(ls);
        return NULL;
    }
    if (is_packed_list(cur)) {
        bool degrade = false;
        Expr* idx = (Expr*)k;
        return ndarray_part(cur, &idx, 1, &degrade);
    }
    if (cur->type == EXPR_LINKEDLIST) return ll_get(cur->data.llist, i > 0 ? i - 1 : len + i);
    return expr_copy(cur->data.function.args[i > 0 ? i - 1 : len + i]);
}

Expr* builtin_indexed(Expr* res) {
    size_t argc = res->data.function.arg_count;
    if (argc != 2) return builtin_arg_error("Indexed", argc, 2, 2);
    Expr* base = res->data.function.args[0];
    Expr* spec = res->data.function.args[1];
    if (head_is_sym(base, SYM_Association)) return NULL;

    Expr* one[1] = { spec };
    Expr** idx = one;
    size_t n = 1;
    bool listed = head_is_sym(spec, SYM_List);
    if (listed) {
        idx = spec->data.function.args;
        n = spec->data.function.arg_count;
    }
    if (n == 0) return expr_copy(base);

    /* Walk the integer indices while the value is a List. */
    Expr* cur = expr_copy(base);
    size_t used = 0;
    while (used < n && (head_is_sym(cur, SYM_List) || is_packed_list(cur) ||
                        cur->type == EXPR_LINKEDLIST)) {
        Expr* k = idx[used];
        bool numeric = k->type == EXPR_INTEGER || k->type == EXPR_BIGINT || k->type == EXPR_REAL ||
#ifdef USE_MPFR
                       k->type == EXPR_MPFR ||
#endif
                       head_is_sym(k, SYM_Rational) || head_is_sym(k, SYM_Complex);
        if (!numeric) break;
        if (!expr_is_integer_like(k) || (k->type == EXPR_INTEGER && k->data.integer == 0)) {
            indexed_msg("ind", "The index %s is not a nonzero integer.", k);
            expr_free(cur);
            return NULL;
        }
        Expr* next = indexed_part(cur, k, used == 0);
        if (!next) {
            /* An index past the end after some progress keeps that progress:
             * Indexed[{{a, b}, {c, d}}, {1, 3}] is Indexed[{a, b}, {3}]. */
            if (used == 0) { expr_free(cur); return NULL; }
            break;
        }
        expr_free(cur);
        cur = next;
        used++;
    }
    if (used == n) return cur;
    if (used == 0 && listed) { expr_free(cur); return NULL; }   /* already canonical */

    Expr** rest = (Expr**)malloc((n - used) * sizeof(Expr*));
    for (size_t i = used; i < n; i++) rest[i - used] = expr_copy(idx[i]);
    Expr* rl = expr_new_function(expr_new_symbol(SYM_List), rest, n - used);
    free(rest);
    return expr_new_function(expr_new_symbol(SYM_Indexed), (Expr*[]){ cur, rl }, 2);
}

void indexed_init(void) {
    symtab_add_builtin("Indexed", builtin_indexed);
    symtab_get_def("Indexed")->attributes |= ATTR_NHOLDREST | ATTR_PROTECTED;
    symtab_set_docstring("Indexed",
        "Indexed[expr, i] or Indexed[expr, {i, j, ...}] represents the component of expr with\n"
        "indices i, j, ...; it stays symbolic until expr is a List, and then gives that part.");
}
