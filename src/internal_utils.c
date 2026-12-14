/*
 * internal_utils.c -- small Internal` utilities that code written for the
 * reference kernel uses:
 *
 *   Internal`ExceptionFreeQ[e1, e2, ...]
 *       True unless some ei contains an exceptional value: Indeterminate, an
 *       infinity (Infinity, ComplexInfinity, any DirectedInfinity, or the bare
 *       symbol DirectedInfinity), $Failed, or an Overflow[] / Underflow[] call.
 *       The search goes through every subexpression, heads and held parts
 *       included (Hold[Infinity] is not exception-free), but not into the
 *       atomic objects Association and SparseArray -- all as in the
 *       reference.  Strings, $Aborted, Missing[] and a bare Overflow symbol
 *       are not exceptions.
 *
 *   Internal`PartitionRagged[list, {n1, n2, ...}]
 *       splits list into consecutive sublists of lengths n1, n2, ... when the
 *       non-negative integers ni add up to Length[list]; otherwise it stays
 *       unevaluated.  Purely structural: a packed list arrives materialised
 *       through the transparency gate, and each sublist is offered for packing again.
 */
#include "expr.h"
#include "symtab.h"
#include "attr.h"
#include "common.h"
#include "sym_names.h"
#include "pack.h"      /* pack_offer: numeric sublists repack */

#include <stdlib.h>
#include <string.h>

static bool sym_is(const Expr* e, const char* name) {
    return e && e->type == EXPR_SYMBOL && e->data.symbol.name == name;
}

/* Does `e` contain an exceptional value (see the file comment)? */
static bool has_exception(const Expr* e) {
    if (!e) return false;
    if (e->type == EXPR_SYMBOL) {
        const char* n = e->data.symbol.name;
        return n == SYM_Indeterminate || n == SYM_Infinity || n == SYM_ComplexInfinity ||
               n == SYM_DirectedInfinity || n == SYM_DollarFailed;
    }
    if (e->type != EXPR_FUNCTION) return false;
    const Expr* h = e->data.function.head;
    if (sym_is(h, SYM_Association)) return false;            /* atomic in the reference */
    if (sym_is(h, SYM_Overflow) || sym_is(h, SYM_Underflow)) return true;
    if (has_exception(h)) return true;
    for (size_t i = 0; i < e->data.function.arg_count; i++)
        if (has_exception(e->data.function.args[i])) return true;
    return false;
}

static Expr* builtin_exception_free_q(Expr* res) {
    for (size_t i = 0; i < res->data.function.arg_count; i++)
        if (has_exception(res->data.function.args[i])) return expr_new_symbol(SYM_False);
    return expr_new_symbol(SYM_True);
}

static Expr* builtin_partition_ragged(Expr* res) {
    if (res->data.function.arg_count != 2) return NULL;
    Expr* list = res->data.function.args[0];
    Expr* lens = res->data.function.args[1];
    if (list->type != EXPR_FUNCTION || !sym_is(list->data.function.head, SYM_List)) return NULL;
    if (lens->type != EXPR_FUNCTION || !sym_is(lens->data.function.head, SYM_List)) return NULL;
    size_t total = list->data.function.arg_count, m = lens->data.function.arg_count, sum = 0;
    for (size_t j = 0; j < m; j++) {
        Expr* l = lens->data.function.args[j];
        if (l->type != EXPR_INTEGER || l->data.integer < 0 ||
            (uint64_t)l->data.integer > total - sum) return NULL;
        sum += (size_t)l->data.integer;
    }
    if (sum != total) return NULL;
    Expr** parts = (Expr**)malloc((m ? m : 1) * sizeof(Expr*));
    size_t at = 0;
    for (size_t j = 0; j < m; j++) {
        size_t len = (size_t)lens->data.function.args[j]->data.integer;
        Expr** items = (Expr**)malloc((len ? len : 1) * sizeof(Expr*));
        for (size_t k = 0; k < len; k++) items[k] = expr_copy(list->data.function.args[at + k]);
        at += len;
        parts[j] = pack_offer(expr_new_function(expr_new_symbol(SYM_List), items, len));
        free(items);
    }
    Expr* out = expr_new_function(expr_new_symbol(SYM_List), parts, m);
    free(parts);
    return out;
}

void internal_utils_init(void) {
    symtab_add_builtin("Internal`ExceptionFreeQ", builtin_exception_free_q);
    symtab_get_def("Internal`ExceptionFreeQ")->attributes |= ATTR_PROTECTED;
    symtab_set_docstring("Internal`ExceptionFreeQ",
        "Internal`ExceptionFreeQ[expr] gives True unless expr contains Indeterminate, an infinity\n"
        "(DirectedInfinity), $Failed, Overflow[] or Underflow[] anywhere, held parts included.");

    symtab_add_builtin("Internal`PartitionRagged", builtin_partition_ragged);
    symtab_get_def("Internal`PartitionRagged")->attributes |= ATTR_PROTECTED;
    symtab_set_docstring("Internal`PartitionRagged",
        "Internal`PartitionRagged[list, {n1, n2, ...}] splits list into consecutive sublists of\n"
        "lengths n1, n2, ..., which must be non-negative integers adding up to Length[list].");
}
