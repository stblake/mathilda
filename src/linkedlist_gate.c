/*
 * linkedlist_gate.c -- heads that took a LinkedList argument for an atom.
 *
 * A LinkedList is an atom to code that only knows expressions, and some
 * algebraic heads answer for an atom: Expand[ll] was ll, CoefficientList[ll, x]
 * was {ll}, and Solve[eqns, LinkedList[{x, y}]], with no variable it
 * recognised, was {}. Each head below declares one of two things:
 *   - LLG_MAP: it threads over a List in its first argument, so it is called on
 *     each element in turn (ll_map_arg: slot by slot, a new LinkedList);
 *   - LLG_REST(i): a LinkedList is not a specification it can read at argument
 *     i (data-structures.md, "Specifications"), so the call stays as written.
 */
#include "linkedlist_gate.h"
#include "linkedlist.h"
#include "symtab.h"

Expr* ll_gate(const Expr* call, int mode, bool* rest) {
    size_t n = call->data.function.arg_count;
    for (size_t i = 0; i < n && i < 7; i++)
        if ((mode & LLG_REST(i)) && call->data.function.args[i]->type == EXPR_LINKEDLIST) {
            *rest = true;
            return NULL;
        }
    if ((mode & LLG_MAP) && n > 0 && call->data.function.args[0]->type == EXPR_LINKEDLIST)
        return ll_map_arg(call, 0);
    return NULL;
}

typedef struct { const char* head; int mode; } LLGateEntry;
static const LLGateEntry LL_GATE[] = {
    { "Expand",                  LLG_MAP },
    { "ExpandAll",               LLG_MAP },
    { "ExpandNumerator",         LLG_MAP },
    { "ExpandDenominator",       LLG_MAP },
    { "FactorTerms",             LLG_MAP },
    { "Collect",                 LLG_MAP | LLG_REST(1) },
    { "CoefficientList",         LLG_MAP },
    { "NIntegrate",              LLG_MAP },
    { "LaplaceTransform",        LLG_MAP },
    { "InverseLaplaceTransform", LLG_MAP },
    { "FactorTermsList",         LLG_REST(0) },
    { "Residue",                 LLG_REST(0) | LLG_REST(1) },
    { "Solve",                   LLG_REST(1) },
    { "CoefficientRules",        LLG_REST(1) },
    { "CoefficientArrays",       LLG_REST(1) },
    { "SatisfiableQ",            LLG_REST(0) | LLG_REST(1) },
};

void ll_gate_init(void) {
    for (size_t i = 0; i < sizeof LL_GATE / sizeof *LL_GATE; i++)
        symtab_get_def(LL_GATE[i].head)->ll_mode = (uint8_t)LL_GATE[i].mode;
}
