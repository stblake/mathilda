/*
 * nd_gate.c -- a visible NDArray handed to a head with no buffer path.
 *
 * A PACKED List is materialised for every head that is not packed_aware
 * (pack.h), so such a head answers for it. A visible NDArray[...] is an object
 * the user named, and the evaluator passes it on: most heads then declined it,
 * and those that treat an unknown expression as an atom answered wrongly --
 * Denominator[NDArray[{1, 2}]] was 1, Insert[a, x, 2] gave a back, {a, a} of
 * two vectors was not a matrix.
 *
 * Two rules close that, both off the heads' fast paths:
 *   - a head that would misread the array declares it in ND_GATE below (a
 *     Listable head without a kernel needs no entry: an array is what it
 *     threads over), and is called on the List;
 *   - a head that DECLINES a call holding an NDArray is asked again with the
 *     List (nd_gate_retry).
 * The answer is the List's, as for a kernel that declines its buffer
 * (ndarray_delist_and_reeval).
 */
#include "nd_gate.h"
#include "eval.h"
#include "ndarray.h"
#include "pack.h"
#include "sym_names.h"
#include "symtab.h"
#include <stdlib.h>

#define NDG_DEPTH 2     /* List levels searched under NDG_NESTED */

static bool is_list(const Expr* e) {
    return e->type == EXPR_FUNCTION && e->data.function.head->type == EXPR_SYMBOL &&
           e->data.function.head->data.symbol.name == SYM_List;
}

static bool is_visible(const Expr* e) {
    return e->type == EXPR_NDARRAY && !is_packed_list(e);
}

static bool holds(const Expr* e, int depth) {
    if (is_visible(e)) return true;
    if (depth == 0 || !is_list(e)) return false;
    for (size_t i = 0; i < e->data.function.arg_count; i++)
        if (holds(e->data.function.args[i], depth - 1)) return true;
    return false;
}

static bool arg_covered(const Expr* a, size_t i, int mode) {
    if (is_visible(a)) return (mode & NDG_TOP) || ((mode & NDG_FIRST) && i == 0);
    return (mode & NDG_NESTED) && holds(a, NDG_DEPTH);
}

bool nd_gate_applies(const Expr* call, int mode) {
    for (size_t i = 0; i < call->data.function.arg_count; i++)
        if (arg_covered(call->data.function.args[i], i, mode)) return true;
    return false;
}

static Expr* as_list(const Expr* e, int depth) {
    if (is_visible(e)) return ndarray_to_nested_list(e);
    if (depth == 0 || !holds(e, depth)) return expr_copy((Expr*)e);
    size_t n = e->data.function.arg_count;
    Expr** a = malloc(sizeof(Expr*) * (n ? n : 1));
    for (size_t i = 0; i < n; i++) a[i] = as_list(e->data.function.args[i], depth - 1);
    Expr* r = expr_new_function(expr_copy(e->data.function.head), a, n);
    free(a);
    return r;
}

Expr* nd_gate_rewrite(const Expr* call, int mode) {
    size_t n = call->data.function.arg_count;
    Expr** a = malloc(sizeof(Expr*) * (n ? n : 1));
    for (size_t i = 0; i < n; i++) {
        Expr* x = call->data.function.args[i];
        a[i] = arg_covered(x, i, mode) ? as_list(x, NDG_DEPTH) : expr_copy(x);
    }
    Expr* r = expr_new_function(expr_copy(call->data.function.head), a, n);
    free(a);
    return r;
}

/* A head may itself put its List into an NDArray, decline that and so come back
 * here (the image filters): one retry at a time. */
static int g_retry_depth = 0;
int* nd_gate_depth_counter(void) { return &g_retry_depth; }

static Expr* eval_lists(const Expr* call, int mode) {
    Expr* lists = nd_gate_rewrite(call, mode);
    g_retry_depth++;
    Expr* r = evaluate(lists);
    g_retry_depth--;
    expr_free(lists);
    return r;
}

Expr* nd_gate_elements(const Expr* call, Expr* same) {
    if (!is_visible(same) || g_retry_depth) return same;
    Expr* r = eval_lists(call, NDG_FIRST);
    Expr* plain = ndarray_to_nested_list(same);
    bool unchanged = expr_eq(r, plain);
    expr_free(plain);
    if (unchanged) { expr_free(r); return same; }
    expr_free(same);
    return r;
}

Expr* nd_gate_retry(const Expr* call) {
    if (g_retry_depth) return NULL;
    Expr* h = call->data.function.head;
    if (h->type != EXPR_SYMBOL) return NULL;
    const char* nm = h->data.symbol.name;
    /* x + array is a value: arithmetic keeps an array beside a symbol. */
    if (nm == SYM_Plus || nm == SYM_Times || nm == SYM_Power ||
        nm == SYM_Subtract || nm == SYM_Divide) return NULL;
    if (!nd_gate_applies(call, NDG_TOP | NDG_NESTED)) return NULL;
    Expr* r = eval_lists(call, NDG_TOP | NDG_NESTED);
    /* The same head back: declined again (or a constructor, which is a value
     * with its array inside). The call stays as it was written. */
    if (r->type == EXPR_FUNCTION && expr_eq(r->data.function.head, h)) {
        expr_free(r);
        return NULL;
    }
    return r;
}

typedef struct { const char* head; int mode; } NdGateEntry;
static const NdGateEntry ND_GATE[] = {
    /* -- took the array for an atom -- */
    { "Insert",              NDG_FIRST },
    { "ReplacePart",         NDG_FIRST },
    { "Collect",             NDG_FIRST },
    { "Variables",           NDG_TOP | NDG_NESTED },
    { "Dt",                  NDG_TOP | NDG_NESTED },
    { "PossibleZeroQ",       NDG_TOP | NDG_NESTED },
    { "PolynomialQ",         NDG_TOP | NDG_NESTED },
    { "PolynomialMod",       NDG_TOP },
    { "Rationalize",         NDG_TOP | NDG_NESTED },
    { "Subdivide",           NDG_TOP },
    { "CoefficientList",     NDG_TOP },
    { "CoefficientRules",    NDG_TOP },
    { "Resultant",           NDG_TOP },
    { "StringRiffle",        NDG_TOP | NDG_NESTED },
    { "TextString",          NDG_TOP | NDG_NESTED },
    /* -- read one array, and took {a1, a2} for a vector of two atoms -- */
    { "MatrixQ",             NDG_NESTED },
    { "VectorQ",             NDG_NESTED },
    { "Dimensions",          NDG_NESTED },
    { "Tr",                  NDG_NESTED },
    { "Tuples",              NDG_NESTED },
    { "BinCounts",           NDG_NESTED },
    { "Kurtosis",            NDG_NESTED },
    { "Skewness",            NDG_NESTED },
    { "Fourier",             NDG_NESTED },
    { "InverseFourier",      NDG_NESTED },
    { "FromDigits",          NDG_NESTED },
    { "GeometricMean",       NDG_NESTED },
    { "HarmonicMean",        NDG_NESTED },
    { "ReIm",                NDG_TOP | NDG_NESTED },
    /* -- two arrays would pass for two scalars -- */
    { "EuclideanDistance",   NDG_TOP },
    { "SquaredEuclideanDistance", NDG_TOP },
    { "ManhattanDistance",   NDG_TOP },
    { "CosineDistance",      NDG_TOP },
    /* -- polynomials -- */
    { "FactorTerms",         NDG_TOP },
    { "FactorList",          NDG_TOP },
    { "FactorSquareFreeList", NDG_TOP },
    { "HornerForm",          NDG_FIRST },
    { "OrderedQ",            NDG_TOP },
    { "CoefficientArrays",   NDG_TOP | NDG_NESTED },
    { "Median",              NDG_NESTED },
    { "Quartiles",           NDG_NESTED },
    { "InterquartileRange",  NDG_NESTED },
    { "MeanDeviation",       NDG_NESTED },
    { "MedianDeviation",     NDG_NESTED },
    { "Covariance",          NDG_NESTED },
    { "Correlation",         NDG_NESTED },
    { "Transpose",           NDG_NESTED },
    { "ConjugateTranspose",  NDG_NESTED },
    { "LowerTriangularize",  NDG_NESTED },
    { "UpperTriangularize",  NDG_NESTED },
    { "RowReduce",           NDG_NESTED },
    { "NullSpace",           NDG_NESTED },
    { "MatrixRank",          NDG_NESTED },
    { "PseudoInverse",       NDG_NESTED },
    { "LUDecomposition",     NDG_NESTED },
    { "QRDecomposition",     NDG_NESTED },
    { "HermiteDecomposition", NDG_NESTED },
    { "SingularValueDecomposition", NDG_NESTED },
    { "FromCharacterCode",   NDG_NESTED },
    /* -- a pattern may match the array itself, or its elements -- */
    { "Replace",             NDG_UNCHANGED },
    { "ReplaceAll",          NDG_UNCHANGED },
    { "ReplaceRepeated",     NDG_UNCHANGED },
};

void nd_gate_init(void) {
    for (size_t i = 0; i < sizeof ND_GATE / sizeof *ND_GATE; i++)
        symtab_get_def(ND_GATE[i].head)->nd_mode = (uint8_t)ND_GATE[i].mode;
}
