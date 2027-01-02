/*
 * assoc_gate.c -- heads applied to an Association.
 *
 * An Association is an EXPR_FUNCTION whose arguments are its rules, so a
 * builtin that walks data.function.args takes the rules for elements:
 * Riffle[<|a -> 1, b -> 2|>, 0] built Association[a -> 1, 0, b -> 2], which is
 * not an association at all, and Inner multiplied the rules together.
 *
 * There is no rule that serves every head (most structural and matrix heads do
 * not accept an Association; the statistics read its values; the windowed
 * means keep its keys), so the behaviour is declared head by head in the table
 * below and the evaluator applies it before the builtin runs. A head that is
 * absent from the table handles an Association itself, or treats it as any
 * other expression.
 */
#include "assoc_gate.h"
#include "assoc.h"
#include "eval.h"
#include "sym_names.h"
#include "symtab.h"
#include <stdlib.h>

static bool gate_pos(int pos, size_t i, size_t n) {
    if (pos & AG_ANY) return true;
    if (i < 6 && (pos & AG_POS(i))) return true;
    return (pos & AG_LAST) && i > 0 && i == n - 1;
}

/* A List with an Association among its elements. */
static bool holds_association(const Expr* e) {
    if (e->type != EXPR_FUNCTION || e->data.function.head->type != EXPR_SYMBOL ||
        e->data.function.head->data.symbol.name != SYM_List) return false;
    for (size_t i = 0; i < e->data.function.arg_count; i++)
        if (is_association(e->data.function.args[i])) return true;
    return false;
}

/* The keys of the values `found`, an answer of Nearest over the values of `a`:
 * in the answer's order (nearest first), equal values taking their keys in
 * order; for several targets, a List of such Lists. */
static Expr* nearest_keys(const Expr* a, const Expr* found) {
    size_t m = a->data.function.arg_count;
    if (found->type != EXPR_FUNCTION) return expr_copy((Expr*)found);
    size_t nf = found->data.function.arg_count;
    Expr** out = malloc(sizeof(Expr*) * (nf ? nf : 1));
    bool* used = calloc(m ? m : 1, sizeof(bool));
    for (size_t k = 0; k < nf; k++) {
        const Expr* v = found->data.function.args[k];
        size_t i = 0;
        while (i < m && (used[i] || !expr_eq(a->data.function.args[i]->data.function.args[1], v))) i++;
        if (i < m) used[i] = true;
        out[k] = i < m ? expr_copy(a->data.function.args[i]->data.function.args[0])
                       : nearest_keys(a, v);
    }
    free(used);
    Expr* r = expr_new_function(expr_new_symbol(SYM_List), out, nf);
    free(out);
    return r;
}

/* A List of associations with the same keys in the same order, as the matrix of
 * their values; NULL for anything else. */
static Expr* rows_of_values(const Expr* l) {
    if (l->type != EXPR_FUNCTION || l->data.function.head->type != EXPR_SYMBOL ||
        l->data.function.head->data.symbol.name != SYM_List) return NULL;
    size_t n = l->data.function.arg_count;
    Expr* const* rows = l->data.function.args;
    for (size_t i = 0; i < n; i++) {
        if (!is_association(rows[i]) ||
            rows[i]->data.function.arg_count != rows[0]->data.function.arg_count) return NULL;
        for (size_t j = 0; i > 0 && j < rows[0]->data.function.arg_count; j++)
            if (!expr_eq(rows[i]->data.function.args[j]->data.function.args[0],
                         rows[0]->data.function.args[j]->data.function.args[0])) return NULL;
    }
    if (n == 0) return NULL;
    Expr** v = malloc(sizeof(Expr*) * n);
    for (size_t i = 0; i < n; i++) v[i] = assoc_values_list(rows[i]);
    Expr* r = expr_new_function(expr_new_symbol(SYM_List), v, n);
    free(v);
    return r;
}

Expr* assoc_gate(Expr* res, int mode_bits, int pos, bool* rest) {
    int mode = mode_bits & AG_MODE_MASK;
    size_t n = res->data.function.arg_count;
    if (mode_bits & AG_IN_LIST)
        for (size_t i = 0; i < n; i++)
            if (gate_pos(pos, i, n) && holds_association(res->data.function.args[i])) {
                *rest = true;
                return NULL;
            }
    /* Median[{a1, a2}]: column by column, each answer under its key. */
    Expr* matrix = (mode_bits & AG_ROWS) && n == 1 ? rows_of_values(res->data.function.args[0]) : NULL;
    if (matrix) {
        const Expr* row = res->data.function.args[0]->data.function.args[0];
        Expr* call = expr_new_function(expr_copy(res->data.function.head), &matrix, 1);
        Expr* out = eval_callback(call);
        expr_free(call);
        Expr* keyed = out ? assoc_rekey_from_list(row, out) : NULL;
        if (out) expr_free(out);
        if (!keyed) *rest = true;
        return keyed;
    }
    const Expr* first = NULL;           /* the association an answer is keyed by */
    for (size_t i = 0; i < n && !first; i++)
        if (gate_pos(pos, i, n) && is_association(res->data.function.args[i]))
            first = res->data.function.args[i];
    if (!first) return NULL;
    if (mode == AG_INERT) { *rest = true; return NULL; }

    Expr** args = malloc(sizeof(Expr*) * n);
    for (size_t i = 0; i < n; i++) {
        Expr* a = res->data.function.args[i];
        if (!gate_pos(pos, i, n) || !is_association(a)) { args[i] = expr_copy(a); continue; }
        args[i] = assoc_values_list(a);
    }
    Expr* call = expr_new_function(expr_copy(res->data.function.head), args, n);
    free(args);
    Expr* out = eval_callback(call);
    /* The List call declined: show the association, not its values. */
    bool declined = out && out->type == EXPR_FUNCTION &&
                    expr_eq(out->data.function.head, res->data.function.head);
    expr_free(call);
    if (declined) { expr_free(out); *rest = true; return NULL; }
    if (mode == AG_NEAREST && out) {
        Expr* keys = nearest_keys(first, out);
        expr_free(out);
        return keys;
    }
    if (mode == AG_KEYED && out) {
        Expr* keyed = assoc_rekey_from_list(first, out);
        if (keyed) { expr_free(out); return keyed; }
    }
    return out;
}

typedef struct { const char* head; int mode, pos; } AssocGateEntry;
static const AssocGateEntry ASSOC_GATE[] = {
    /* -- not operations on an association: unevaluated -- */
    { "Riffle",          AG_INERT, AG_POS(0) },   /* as separator it is one element */
    { "Tuples",          AG_INERT | AG_IN_LIST, AG_ANY },
    { "Fourier",         AG_INERT | AG_IN_LIST, AG_POS(0) },
    { "InverseFourier",  AG_INERT | AG_IN_LIST, AG_POS(0) },
    { "Flatten",         AG_INERT, AG_POS(0) },
    { "FlattenAt",       AG_INERT, AG_POS(0) },
    { "Fold",            AG_INERT, AG_LAST },
    { "FoldList",        AG_INERT, AG_LAST },
    { "Inner",           AG_INERT, AG_POS(1) | AG_POS(2) },
    { "Split",           AG_INERT, AG_POS(0) },
    { "SplitBy",         AG_INERT, AG_POS(0) },
    { "Gather",          AG_INERT, AG_POS(0) },
    { "GatherBy",        AG_INERT, AG_POS(0) },
    { "Signature",       AG_INERT, AG_POS(0) },
    { "EuclideanDistance",        AG_INERT, AG_ANY },
    { "SquaredEuclideanDistance", AG_INERT, AG_ANY },
    { "ManhattanDistance",        AG_INERT, AG_ANY },
    { "Tr",              AG_INERT, AG_POS(0) },
    { "Clip",            AG_INERT | AG_IN_LIST, AG_POS(0) },
    { "Dt",              AG_INERT, AG_POS(0) },
    { "ConstantArray",   AG_INERT, AG_POS(1) },   /* an association may be the element */
    { "SatisfiableQ",    AG_INERT, AG_POS(1) },
    { "MatrixPower",     AG_INERT, AG_POS(0) },
    { "HankelMatrix",    AG_INERT, AG_ANY },
    { "ToeplitzMatrix",  AG_INERT, AG_ANY },
    { "SchurDecomposition",       AG_INERT, AG_ANY },
    { "HessenbergDecomposition",  AG_INERT, AG_ANY },
    { "SavitzkyGolayMatrix",      AG_INERT, AG_ANY },
    /* -- on the values -- */
    { "Max",             AG_VALUES, AG_ANY },
    { "Min",             AG_VALUES, AG_ANY },
    { "RankedMax",       AG_VALUES, AG_POS(0) },
    { "RankedMin",       AG_VALUES, AG_POS(0) },
    { "Quartiles",       AG_VALUES | AG_ROWS, AG_POS(0) },
    { "InterquartileRange", AG_VALUES, AG_POS(0) },
    { "Median", AG_VALUES | AG_ROWS, AG_POS(0) },
    { "MeanDeviation",   AG_VALUES | AG_ROWS, AG_POS(0) },
    { "MedianDeviation", AG_VALUES | AG_ROWS, AG_POS(0) },
    { "RootMeanSquare",  AG_VALUES, AG_POS(0) },
    { "GeometricMean",   AG_VALUES, AG_POS(0) },
    { "HarmonicMean",    AG_VALUES, AG_POS(0) },
    { "CountDistinct",   AG_VALUES, AG_POS(0) },
    { "DuplicateFreeQ",  AG_VALUES, AG_POS(0) },
    { "IntersectingQ",   AG_VALUES, AG_ANY },
    /* -- on the values, keys kept -- */
    { "MovingAverage",   AG_KEYED, AG_POS(0) },
    { "MovingMedian",    AG_KEYED, AG_POS(0) },
    { "ExponentialMovingAverage", AG_KEYED, AG_POS(0) },
    { "PossibleZeroQ",   AG_KEYED, AG_POS(0) },
    { "ComplexExpand",   AG_KEYED, AG_POS(0) },
    { "FactorTerms",     AG_KEYED, AG_POS(0) },
    { "Simplify",        AG_KEYED, AG_POS(0) },
    { "FullSimplify",    AG_KEYED, AG_POS(0) },
    /* -- answers with keys -- */
    { "Nearest",         AG_NEAREST, AG_POS(0) },
};

void assoc_gate_init(void) {
    for (size_t i = 0; i < sizeof ASSOC_GATE / sizeof ASSOC_GATE[0]; i++)
        symtab_set_assoc_mode(ASSOC_GATE[i].head, ASSOC_GATE[i].mode, ASSOC_GATE[i].pos);
}
