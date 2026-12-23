/* matsol.c
 *
 * Method-aware dispatcher for `RowReduce[m]` and `LinearSolve[m, b]`.
 *
 * Both builtins accept an optional `Method -> "<name>"` argument
 * (RowReduce as arg 2, LinearSolve as arg 3) and route to one of
 * three explicit algorithms:
 *
 *   "Automatic"                  -- alias for "DivisionFreeRowReduction"
 *   "DivisionFreeRowReduction"   -- Bareiss-like fraction-free Gauss-Jordan
 *   "OneStepRowReduction"        -- classical Gauss-Jordan, one division per
 *                                   pivot per element of the pivot row
 *   "CofactorExpansion"          -- LinearSolve: Cramer's rule via Laplace
 *                                   cofactor expansion;
 *                                   RowReduce: identity-if-invertible (for a
 *                                   non-singular square matrix) with fallback
 *                                   to DivisionFreeRowReduction on
 *                                   singular / rectangular / empty input.
 *
 * The DivisionFreeRowReduction workers are direct lifts of the
 * previous bodies of `builtin_rowreduce` and `builtin_linearsolve` in
 * src/linalg.c, so existing behaviour is preserved bit-for-bit when
 * the user does not supply a Method option.
 *
 * Algorithm choice for the four supported matrix families:
 *   - Machine precision (Real)            -> OneStep is fastest; DivFree fine.
 *   - Bignum integer                      -> DivFree avoids GCD blow-up.
 *   - MPFR / arbitrary precision          -> Same as machine precision.
 *   - Symbolic                            -> DivFree avoids algebraic growth;
 *                                            CofactorExpansion gives the
 *                                            textbook Cramer form for small n.
 */

#include "options.h"
#include "rref_numeric.h"   /* inexact RowReduce / LinearSolve */
#include "linsolve.h"
#include "core.h"   /* tc_deadline_passed */
#include "pack.h"
#include "linalg.h"
#include "ndlinalg.h"
#include "eval.h"
#include "symtab.h"
#include "attr.h"
#include "print.h"
#include "poly.h"
#include "expand.h"
#include "sym_names.h"
#include "flint_mat_bridge.h"
#include "flint_bridge.h"
#include "flint_qqbar.h"
#include "message.h"   /* mth_message: Quiet/Check funnel */
#include "numeric.h"   /* expr_is_numeric_quantity */
#include "zero_test.h"
#include "linalg_mod.h" /* Modulus -> p */
#include "common.h"
#include "linsolvefn.h"
#include "ludecomp_internal.h"   /* MpfrLU: square MPFR systems */
#include "sparse/sparse_la.h"

#include <stdbool.h>
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

/* ------------------------------------------------------------------
 * Method-option parsing.  Mirrors the canonical SYM_Method / SYM_Rule
 * idiom (see src/integrate.c:199 and src/list.c:1480-1491).  Exposed
 * via matsol.h so src/matinv.c (Inverse) can reuse the same grammar.
 * ------------------------------------------------------------------ */
MatsolMethod matsol_parse_method_option(Expr* opt) {
    if (opt->type != EXPR_FUNCTION) return MATSOL_INVALID;
    if (opt->data.function.head->type != EXPR_SYMBOL) return MATSOL_INVALID;
    const char* hd = opt->data.function.head->data.symbol.name;
    if ((hd != SYM_Rule && hd != SYM_RuleDelayed) ||
        opt->data.function.arg_count != 2) return MATSOL_INVALID;
    Expr* lhs = opt->data.function.args[0];
    Expr* rhs = opt->data.function.args[1];
    if (lhs->type != EXPR_SYMBOL || lhs->data.symbol.name != SYM_Method)
        return MATSOL_INVALID;

    /* Accept Method -> Automatic (the symbol). */
    if (rhs->type == EXPR_SYMBOL && rhs->data.symbol.name == SYM_Automatic)
        return MATSOL_AUTOMATIC;
    if (rhs->type != EXPR_STRING) return MATSOL_INVALID;
    if (strcmp(rhs->data.string, "Automatic")                == 0) return MATSOL_AUTOMATIC;
    if (strcmp(rhs->data.string, "DivisionFreeRowReduction") == 0) return MATSOL_DIVFREE;
    if (strcmp(rhs->data.string, "OneStepRowReduction")      == 0) return MATSOL_ONESTEP;
    if (strcmp(rhs->data.string, "CofactorExpansion")        == 0) return MATSOL_COFACTOR;
    return MATSOL_INVALID;
}

/*
 * Resolve Method -> Automatic for a matrix argument.
 *
 * Automatic used to be a plain alias for DivisionFreeRowReduction. Bareiss-like
 * fraction-free elimination exists to stop rational coefficients exploding in
 * EXACT arithmetic; over machine floating point there are no fractions to keep
 * free, so it buys nothing and costs a polynomial GCD per pivot -- which
 * recurses. LinearSolve / Inverse / RowReduce of a 90x90 matrix of Reals
 * STACK-OVERFLOWED, and the file header above already said machine precision
 * should use OneStep. So: any inexact leaf selects OneStep.
 *
 * Under default settings a matrix that large is packed and reaches LAPACK long
 * before this, but MATHILDA_NO_PACK=1 / $AutoArrayPacking = False must not turn
 * a crash back on -- that switch is what the whole packing differential test
 * strategy rests on.
 *
 * "Inexact" is decided by the presence of a Real / MPFR leaf (including inside
 * a Complex), not by the absence of exact ones: a mixed exact/inexact matrix is
 * inexact overall, which is the same rule the evaluator's numeric contagion
 * uses. An all-exact matrix -- Integer, Rational, BigInt or symbolic -- keeps
 * DivisionFreeRowReduction, where being fraction-free is the entire point.
 */
bool matsol_is_inexact(const Expr* e) {
    if (!e) return false;
    switch (e->type) {
        case EXPR_REAL: return true;
#ifdef USE_MPFR
        case EXPR_MPFR: return true;
#endif
        case EXPR_FUNCTION:
            /* Complex[re, im], and any nested List row. */
            for (size_t i = 0; i < e->data.function.arg_count; i++)
                if (matsol_is_inexact(e->data.function.args[i])) return true;
            return false;
        case EXPR_NDARRAY:
            /* NDT_INT64 is the only exact dtype. Unreachable from the three
             * call sites (they run only after linalg_call_has_ndarray is
             * false), but a buffer nested in a List would land here. */
            return e->data.ndarray.dtype != NDT_INT64;
        default: return false;
    }
}

MatsolMethod matsol_resolve_automatic(const Expr* m) {
    return matsol_is_inexact(m) ? MATSOL_ONESTEP : MATSOL_DIVFREE;
}

/* Rate-limit a per-call warning so test loops don't spew. */
void matsol_warn_once(uint64_t* last_hash, Expr* key, const char* msg) {
    uint64_t h = expr_hash(key);
    if (h == *last_hash) return;
    *last_hash = h;
    mth_message_line(0, msg);   /* the funnel: Quiet, Off, Check, $MessageList */
}

/* ------------------------------------------------------------------
 * Elimination zero test (see linsolve.h).
 * ------------------------------------------------------------------ */

bool matsol_has_dependent_constant(const Expr* e) {
    if (!e) return false;
    if (e->type == EXPR_SYMBOL)
        return e->data.symbol.name == SYM_GoldenRatio || e->data.symbol.name == SYM_Degree;
    if (e->type != EXPR_FUNCTION) return false;
    if (matsol_has_dependent_constant(e->data.function.head)) return true;
    for (size_t i = 0; i < e->data.function.arg_count; i++)
        if (matsol_has_dependent_constant(e->data.function.args[i])) return true;
    return false;
}

bool matsol_is_zero(Expr* e) {
    if (is_zero_poly(e)) return true;
    /* Numbers and anything with a free symbol: the structural answer stands. */
    if (!e || e->type != EXPR_FUNCTION) return false;
    if (e->data.function.head->type == EXPR_SYMBOL &&
        (e->data.function.head->data.symbol.name == SYM_Rational ||
         e->data.function.head->data.symbol.name == SYM_Complex)) return false;
    if (matsol_is_inexact(e) || !expr_is_numeric_quantity(e)) return false;
    /* An exact closed-form constant: GoldenRatio^2 - GoldenRatio - 1 is a
     * polynomial in an indeterminate to is_zero_poly, but it is 0. */
    return zero_test_decide(e) == ZERO_TEST_TRUE;
}

bool matsol_cell_is_zero(Expr** cell) {
    if (!matsol_is_zero(*cell)) return false;
    if (!((*cell)->type == EXPR_INTEGER && (*cell)->data.integer == 0)) {
        expr_free(*cell);
        *cell = expr_new_integer(0);
    }
    return true;
}

/* ------------------------------------------------------------------
 * RowReduce -- DivisionFreeRowReduction (Bareiss-like)
 *
 * Direct lift of the previous body of `builtin_rowreduce` from
 * src/linalg.c.  The running pivot P is freed before being replaced
 * by a fresh expr_copy of the current pivot cell; do not change the
 * order of those two operations -- the pivot cell is *not* zeroed
 * until later in the same loop iteration.
 * ------------------------------------------------------------------ */
static Expr* rowreduce_divfree(Expr* arg) {
    int64_t dims[64];
    int rank = get_tensor_dims(arg, dims);
    if (rank != 2 || dims[0] == 0 || dims[1] == 0) {
        return expr_copy(arg);
    }

    int m = (int)dims[0];
    int n = (int)dims[1];

    Expr** matrix = malloc(sizeof(Expr*) * (size_t)m * (size_t)n);
    size_t idx = 0;
    flatten_tensor(arg, matrix, &idx);

    /* Exact fast path: the reduced row echelon form is unique, so FLINT's
     * exact rational RREF (fmpq_mat_rref) is identical to the classical
     * division-free result — but computed in polynomial time. Non-rational
     * matrices return NULL and fall through to the classical path. */
    {
        Expr* frref = flint_mat_rref(matrix, m, n);
        if (frref) {
            for (int i = 0; i < m * n; i++) expr_free(matrix[i]);
            free(matrix);
            return frref;
        }
    }
    /* Rational functions of symbols (Q(t1..tk)): the same fraction-free
     * elimination natively on fmpz_mpoly -- the evaluator-level loop below
     * pays several Expr round trips per cell update and does not finish on
     * the ~3,000-term entries of a parametric ansatz system. */
    {
        /* ...but not when an entry carries a named constant that satisfies an
         * algebraic relation (GoldenRatio^2 == GoldenRatio + 1, Degree == Pi/180):
         * as a free indeterminate it would make a singular matrix regular
         * (RowReduce[{{GoldenRatio, 1}, {1, GoldenRatio - 1}}] was the identity).
         * The classical loop below decides those cells with matsol_is_zero. */
        bool dependent = false;
        for (int i = 0; i < m * n && !dependent; i++)
            dependent = matsol_has_dependent_constant(matrix[i]);
        Expr* prref = dependent ? NULL : flint_mpoly_mat_rref(matrix, m, n);
        if (prref) {
            for (int i = 0; i < m * n; i++) expr_free(matrix[i]);
            free(matrix);
            return prref;
        }
    }

    Expr* P = expr_new_integer(1);
    int r = 0;

    for (int c = 0; c < n && r < m; c++) {
        int pivot_row = -1;
        for (int i = r; i < m; i++) {
            if (!matsol_cell_is_zero(&matrix[i * n + c])) {
                pivot_row = i;
                break;
            }
        }
        if (pivot_row == -1) continue;

        if (pivot_row != r) {
            for (int j = 0; j < n; j++) {
                Expr* tmp = matrix[r * n + j];
                matrix[r * n + j] = matrix[pivot_row * n + j];
                matrix[pivot_row * n + j] = tmp;
            }
        }

        Expr* pivot = matrix[r * n + c];

        for (int i = 0; i < m; i++) {
            if (i == r) continue;
            Expr* M_ic = matrix[i * n + c];
            if (matsol_is_zero(M_ic)) {
                for (int j = 0; j < n; j++) {
                    if (j == c) continue;
                    Expr* num_eval = eval_and_free(expr_new_function(expr_new_symbol(SYM_Times), (Expr*[]){expr_copy(pivot), expr_copy(matrix[i * n + j])}, 2));
                    Expr* new_val = exact_div_wrapper(num_eval, P);
                    expr_free(num_eval);
                    expr_free(matrix[i * n + j]);
                    matrix[i * n + j] = new_val;
                }
            } else {
                for (int j = 0; j < n; j++) {
                    if (j == c) continue;
                    Expr* t1 = eval_and_free(expr_new_function(expr_new_symbol(SYM_Times), (Expr*[]){expr_copy(pivot), expr_copy(matrix[i * n + j])}, 2));
                    Expr* t2 = eval_and_free(expr_new_function(expr_new_symbol(SYM_Times), (Expr*[]){expr_copy(M_ic), expr_copy(matrix[r * n + j])}, 2));
                    Expr* t2_neg = eval_and_free(expr_new_function(expr_new_symbol(SYM_Times), (Expr*[]){expr_new_integer(-1), t2}, 2));
                    Expr* num_eval = eval_and_free(expr_new_function(expr_new_symbol(SYM_Plus), (Expr*[]){t1, t2_neg}, 2));
                    Expr* new_val = exact_div_wrapper(num_eval, P);
                    expr_free(num_eval);
                    expr_free(matrix[i * n + j]);
                    matrix[i * n + j] = new_val;
                }
            }
            expr_free(matrix[i * n + c]);
            matrix[i * n + c] = expr_new_integer(0);
        }

        expr_free(P);
        P = expr_copy(pivot);
        r++;
    }
    expr_free(P);

    /* Final pass: scale each pivot row so its leading entry is 1, in
     * the same minimally-canonical way the previous code used. */
    for (int i = 0; i < m; i++) {
        Expr* leading = NULL;
        int lead_j = -1;
        for (int j = 0; j < n; j++) {
            if (!matsol_cell_is_zero(&matrix[i * n + j])) {
                leading = expr_copy(matrix[i * n + j]);
                lead_j = j;
                break;
            }
        }
        if (leading) {
            for (int j = lead_j; j < n; j++) {
                if (j == lead_j) {
                    expr_free(matrix[i * n + j]);
                    matrix[i * n + j] = expr_new_integer(1);
                } else if (!matsol_cell_is_zero(&matrix[i * n + j])) {
                    Expr* num_val = matrix[i * n + j];
                    Expr* den_val = expr_copy(leading);

                    Expr* g = eval_and_free(expr_new_function(expr_new_symbol(SYM_PolynomialGCD), (Expr*[]){expr_copy(num_val), expr_copy(den_val)}, 2));
                    Expr* new_num = exact_div_wrapper(num_val, g);
                    Expr* new_den = exact_div_wrapper(den_val, g);
                    expr_free(g);

                    if (new_den->type == EXPR_INTEGER && new_den->data.integer < 0) {
                        Expr* t = eval_and_free(expr_new_function(expr_new_symbol(SYM_Times), (Expr*[]){new_num, expr_new_integer(-1)}, 2));
                        new_num = expr_expand(t);
                        expr_free(t);
                        /* Replace, don't mutate: the integer atom may be
                         * shared (M3 atom-sharing). */
                        int64_t v = -new_den->data.integer;
                        expr_free(new_den);
                        new_den = expr_new_integer(v);
                    }

                    if (new_den->type == EXPR_INTEGER && new_den->data.integer == 1) {
                        expr_free(new_den);
                        matrix[i * n + j] = new_num;
                    } else {
                        Expr* inv_den = eval_and_free(expr_new_function(expr_new_symbol(SYM_Power), (Expr*[]){new_den, expr_new_integer(-1)}, 2));
                        Expr* final_val = eval_and_free(expr_new_function(expr_new_symbol(SYM_Times), (Expr*[]){new_num, inv_den}, 2));
                        matrix[i * n + j] = expr_expand(final_val);
                        expr_free(final_val);
                    }
                    expr_free(num_val);
                    expr_free(den_val);
                }
            }
            expr_free(leading);
        }
    }

    Expr** rows = malloc(sizeof(Expr*) * (size_t)m);
    for (int i = 0; i < m; i++) {
        Expr** row_elems = malloc(sizeof(Expr*) * (size_t)n);
        for (int j = 0; j < n; j++) {
            row_elems[j] = matrix[i * n + j];
        }
        rows[i] = expr_new_function(expr_new_symbol(SYM_List), row_elems, (size_t)n);
        free(row_elems);
    }

    Expr* result = expr_new_function(expr_new_symbol(SYM_List), rows, (size_t)m);
    free(rows);
    free(matrix);

    return result;
}

/* ------------------------------------------------------------------
 * Shared helpers used by the OneStep workers.
 *
 * `matsol_canon_entry(e)` -- canonicalise a matrix entry so subsequent
 * is_zero_poly checks behave correctly even on symbolic rationals.
 * For numeric input (Integer / Real / Bignum / Rational) Together is
 * a no-op cheaply; for symbolic input it combines everything over a
 * common denominator so e.g. `c + f - c - d c/a - f + d c/a` reduces
 * to 0 rather than persisting as a non-trivial sum that the
 * structural zero-check would miss.  Without this, OneStep on a
 * singular *symbolic* matrix mis-pivots and yields a wrong RREF.
 *
 * `matsol_div_entry(num, den)` -- num / den, canonicalised.  Prefers exact
 * polynomial division via exact_div_wrapper when applicable.
 * ------------------------------------------------------------------ */
Expr* matsol_canon_entry(Expr* e) {
    return eval_and_free(expr_new_function(
        expr_new_symbol(SYM_Together), (Expr*[]){expr_copy(e)}, 1));
}

Expr* matsol_div_entry(Expr* num, Expr* den) {
    Expr* q = exact_div_wrapper(num, den);
    if (!q) {
        Expr* inv = eval_and_free(expr_new_function(
            expr_new_symbol(SYM_Power),
            (Expr*[]){expr_copy(den), expr_new_integer(-1)}, 2));
        q = eval_and_free(expr_new_function(
            expr_new_symbol(SYM_Times),
            (Expr*[]){expr_copy(num), inv}, 2));
    }
    Expr* qc = matsol_canon_entry(q);
    expr_free(q);
    return qc;
}

/* ------------------------------------------------------------------
 * ZeroTest option, shared by RowReduce and NullSpace.
 * ------------------------------------------------------------------ */

Expr* matsol_parse_zerotest_option(Expr* opt) {
    if (!opt || opt->type != EXPR_FUNCTION) return NULL;
    Expr* h = opt->data.function.head;
    if (!h || h->type != EXPR_SYMBOL) return NULL;
    if ((h->data.symbol.name != SYM_Rule && h->data.symbol.name != SYM_RuleDelayed)
        || opt->data.function.arg_count != 2) return NULL;
    Expr* lhs = opt->data.function.args[0];
    if (lhs->type != EXPR_SYMBOL || lhs->data.symbol.name != SYM_ZeroTest) return NULL;
    return opt->data.function.args[1];
}

int matsol_zt_is_zero(Expr* e, Expr* zt) {
    if (!zt) return matsol_is_zero(e);
    Expr** a = malloc(sizeof(Expr*));
    a[0] = expr_copy(e);
    Expr* call = expr_new_function(expr_copy(zt), a, 1);
    free(a);
    Expr* r = eval_and_free(call);
    int z = (r->type == EXPR_SYMBOL && r->data.symbol.name == SYM_True);
    expr_free(r);
    return z;
}

void matsol_rref_with_zerotest(Expr** flat, int rows, int cols, Expr* zt) {
    int pr = 0;
    for (int c = 0; c < cols && pr < rows; c++) {
        int piv = -1;
        for (int i = pr; i < rows; i++)
            if (!matsol_zt_is_zero(flat[i * cols + c], zt)) { piv = i; break; }
        if (piv < 0) continue;
        if (piv != pr)
            for (int j = 0; j < cols; j++) {
                Expr* t = flat[pr * cols + j];
                flat[pr * cols + j] = flat[piv * cols + j];
                flat[piv * cols + j] = t;
            }
        /* scale the pivot row so the pivot becomes 1 (matsol_div_entry copies) */
        Expr* pivv = expr_copy(flat[pr * cols + c]);
        for (int j = 0; j < cols; j++) {
            Expr* nv = matsol_div_entry(flat[pr * cols + j], pivv);
            expr_free(flat[pr * cols + j]);
            flat[pr * cols + j] = nv;
        }
        expr_free(pivv);
        /* eliminate the pivot column from every other row */
        for (int i = 0; i < rows; i++) {
            if (i == pr) continue;
            if (matsol_zt_is_zero(flat[i * cols + c], zt)) continue;
            Expr* f = expr_copy(flat[i * cols + c]);
            for (int j = 0; j < cols; j++) {
                Expr* prod = eval_and_free(expr_new_function(expr_new_symbol(SYM_Times),
                                (Expr*[]){ expr_copy(f), expr_copy(flat[pr * cols + j]) }, 2));
                Expr* neg = eval_and_free(expr_new_function(expr_new_symbol(SYM_Times),
                                (Expr*[]){ expr_new_integer(-1), prod }, 2));
                Expr* diff = expr_new_function(expr_new_symbol(SYM_Plus),
                                (Expr*[]){ expr_copy(flat[i * cols + j]), neg }, 2);
                Expr* nv = matsol_canon_entry(diff);
                expr_free(diff);
                expr_free(flat[i * cols + j]);
                flat[i * cols + j] = nv;
            }
            expr_free(f);
        }
        pr++;
    }
    /* A cell the predicate calls zero IS zero in the reduced form: a skipped
     * pivot candidate or an eliminated cell that only zt recognises (for
     * Sin[x]^2 + Cos[x]^2 - 1) is written as the literal 0. */
    for (int k = 0; k < rows * cols; k++) {
        Expr* e = flat[k];
        if (e->type == EXPR_INTEGER && e->data.integer == 0) continue;
        if (matsol_zt_is_zero(e, zt)) {
            expr_free(flat[k]);
            flat[k] = expr_new_integer(0);
        }
    }
}

/* ------------------------------------------------------------------
 * RowReduce -- OneStepRowReduction (textbook Gauss-Jordan with division)
 *
 * Per pivot:
 *   1. Find a non-zero pivot in column c at row r' >= r; swap.
 *   2. Divide pivot row by pivot, in place (one division per entry).
 *      The pivot cell becomes 1 (so we skip dividing it -- store 1
 *      directly).
 *   3. For every other row i, subtract M[i,c] * pivot_row from row i,
 *      writing the result back.  After elimination M[i,c] is 0.
 *
 * Result is already RREF; no final scaling pass.
 *
 * Note: pivot detection still uses `is_zero_poly`, which is purely
 * structural.  For Real-input matrices a floating-cancellation pivot
 * of magnitude 1e-18 will not be detected as zero -- same property
 * as the DivisionFreeRowReduction path.
 * ------------------------------------------------------------------ */
static Expr* rowreduce_onestep(Expr* arg) {
    int64_t dims[64];
    int rank = get_tensor_dims(arg, dims);
    if (rank != 2 || dims[0] == 0 || dims[1] == 0) {
        return expr_copy(arg);
    }

    int m = (int)dims[0];
    int n = (int)dims[1];

    /* THE PIVOT 1 AND THE ELIMINATED 0 ARE INVENTED, so they take the input's
     * exactness -- `inverse_onestep` in inv.c has had ONESTEP_ONE/ONESTEP_ZERO
     * doing exactly this since the fifth sweep, and RowReduce, which shares the
     * algorithm, never got them. Writing an exact 1 into a machine-real matrix
     * left RowReduce[{{2., 0.}, {0., 4.}}] as {{1, 0.}, {0., 1}}: a result of
     * two heads, from an input of one.
     *
     * DELIBERATE DIVERGENCE FROM MATHEMATICA, and the only one in this class.
     * Mathematica writes the exact 1 and 0 regardless -- its
     * RowReduce[{{2., 0.}, {0., 4.}}] is {{1, 0.}, {0, 1}}, whose element heads
     * are {Integer, Real, Integer, Integer} and for which PackedArrayQ is
     * False. So Mathematica's own RREF of a machine matrix is two-headed and
     * unpacked. Mathilda follows the project rule instead: a routine handed a
     * machine array answers with a machine array. The values agree; only the
     * heads of the structural entries differ, and only for an inexact input. */
    bool rr_inexact = matsol_is_inexact(arg);
    #define RR_ONE  (rr_inexact ? expr_new_real(1.0) : expr_new_integer(1))
    #define RR_ZERO (rr_inexact ? expr_new_real(0.0) : expr_new_integer(0))

    Expr** matrix = malloc(sizeof(Expr*) * (size_t)m * (size_t)n);
    size_t idx = 0;
    flatten_tensor(arg, matrix, &idx);

    /* Exact fast path: the reduced row echelon form is unique, so FLINT's exact
     * rational RREF (fmpq_mat_rref) is identical to this division-free one-step
     * reduction but computed in polynomial time. This matters for the callers
     * that pass Method -> "OneStepRowReduction" over a PURE-RATIONAL system (the
     * ParallelMixedTower ansatz on its alg=False rungs -- e.g. Charlwood A1 --
     * whose 300+-row Q matrix was otherwise reduced by the Expr loop below). A
     * non-rational matrix returns NULL and falls through: AlgebraicNumber
     * matrices are taken by the nf_elem path upstream, and an inexact matrix
     * needs the invented-1/0 exactness handling below. */
    {
        Expr* frref = flint_mat_rref(matrix, m, n);
        if (frref) {
            for (int i = 0; i < m * n; i++) expr_free(matrix[i]);
            free(matrix);
            return frref;
        }
    }

    int r = 0;
    for (int c = 0; c < n && r < m; c++) {
        int pivot_row = -1;
        for (int i = r; i < m; i++) {
            if (!matsol_cell_is_zero(&matrix[i * n + c])) {
                pivot_row = i;
                break;
            }
        }
        if (pivot_row == -1) continue;

        if (pivot_row != r) {
            for (int j = 0; j < n; j++) {
                Expr* tmp = matrix[r * n + j];
                matrix[r * n + j] = matrix[pivot_row * n + j];
                matrix[pivot_row * n + j] = tmp;
            }
        }

        /* Capture pivot value, then normalise the pivot row in place.
         * Pivot cell itself becomes 1. */
        Expr* pivot = expr_copy(matrix[r * n + c]);
        for (int j = 0; j < n; j++) {
            if (j == c) {
                expr_free(matrix[r * n + j]);
                matrix[r * n + j] = RR_ONE;
            } else if (!matsol_cell_is_zero(&matrix[r * n + j])) {
                Expr* old = matrix[r * n + j];
                matrix[r * n + j] = matsol_div_entry(old, pivot);
                expr_free(old);
            }
        }

        /* Eliminate column c in every other row. */
        for (int i = 0; i < m; i++) {
            if (i == r) continue;
            Expr* factor = matrix[i * n + c];
            if (matsol_is_zero(factor)) continue;

            for (int j = 0; j < n; j++) {
                if (j == c) continue;
                /* M[i,j] <- M[i,j] - factor * M[r,j] */
                Expr* term = eval_and_free(expr_new_function(
                    expr_new_symbol(SYM_Times),
                    (Expr*[]){expr_copy(factor), expr_copy(matrix[r * n + j])}, 2));
                Expr* neg_term = eval_and_free(expr_new_function(
                    expr_new_symbol(SYM_Times),
                    (Expr*[]){expr_new_integer(-1), term}, 2));
                Expr* updated = eval_and_free(expr_new_function(
                    expr_new_symbol(SYM_Plus),
                    (Expr*[]){expr_copy(matrix[i * n + j]), neg_term}, 2));
                Expr* updated_c = matsol_canon_entry(updated);
                expr_free(updated);
                expr_free(matrix[i * n + j]);
                matrix[i * n + j] = updated_c;
            }
            expr_free(matrix[i * n + c]);
            matrix[i * n + c] = RR_ZERO;
        }

        expr_free(pivot);
        r++;
    }
    #undef RR_ONE
    #undef RR_ZERO

    Expr** rows = malloc(sizeof(Expr*) * (size_t)m);
    for (int i = 0; i < m; i++) {
        Expr** row_elems = malloc(sizeof(Expr*) * (size_t)n);
        for (int j = 0; j < n; j++) {
            row_elems[j] = matrix[i * n + j];
        }
        rows[i] = expr_new_function(expr_new_symbol(SYM_List), row_elems, (size_t)n);
        free(row_elems);
    }
    Expr* result = expr_new_function(expr_new_symbol(SYM_List), rows, (size_t)m);
    free(rows);
    free(matrix);
    /* Single-headed now, so it can be a buffer -- which is the point of the
     * RR_ONE / RR_ZERO rule above rather than a bonus on top of it. The call
     * arrived here having been delisted (builtin_rowreduce opens with
     * linalg_delist_and_reeval), so without this the machine matrix goes back
     * to its caller boxed and everything downstream is off the fast path. */
    return pack_offer(result);
}

/* ------------------------------------------------------------------
 * RowReduce -- CofactorExpansion
 *
 * For a square non-singular matrix the row-reduced echelon form is
 * the identity matrix.  We verify non-singularity by computing
 * Det[m] via Laplace cofactor expansion and checking it is not
 * structurally zero.
 *
 * For singular / rectangular / empty input the cofactor approach
 * does not give a closed-form RREF -- we emit a warning once per
 * distinct call and fall back to DivisionFreeRowReduction so the
 * user still gets a sensible answer.
 * ------------------------------------------------------------------ */
static Expr* rowreduce_cofactor(Expr* arg) {
    int64_t dims[64];
    int rank = get_tensor_dims(arg, dims);
    if (rank != 2 || dims[0] == 0 || dims[1] == 0) {
        return rowreduce_divfree(arg);
    }
    if (dims[0] != dims[1]) {
        static uint64_t last_hash = 0;
        matsol_warn_once(&last_hash, arg,
            "RowReduce::cofnsq: Method -> \"CofactorExpansion\" requires "
            "a non-singular square matrix; falling back to "
            "\"DivisionFreeRowReduction\".\n");
        return rowreduce_divfree(arg);
    }

    int n = (int)dims[0];
    Expr** flat = malloc(sizeof(Expr*) * (size_t)n * (size_t)n);
    size_t idx = 0;
    flatten_tensor(arg, flat, &idx);

    int* cols = malloc(sizeof(int) * (size_t)n);
    for (int i = 0; i < n; i++) cols[i] = i;
    Expr* det = laplace_det(flat, n, n, 0, cols);
    free(cols);

    bool singular = matsol_is_zero(det);
    expr_free(det);
    for (size_t i = 0; i < idx; i++) expr_free(flat[i]);
    free(flat);

    if (singular) {
        static uint64_t last_hash = 0;
        matsol_warn_once(&last_hash, arg,
            "RowReduce::cofnsq: Method -> \"CofactorExpansion\" requires "
            "a non-singular square matrix; falling back to "
            "\"DivisionFreeRowReduction\".\n");
        return rowreduce_divfree(arg);
    }

    /* Build the n x n identity matrix in place. */
    Expr** rows = malloc(sizeof(Expr*) * (size_t)n);
    for (int i = 0; i < n; i++) {
        Expr** row_elems = malloc(sizeof(Expr*) * (size_t)n);
        for (int j = 0; j < n; j++) {
            row_elems[j] = expr_new_integer(i == j ? 1 : 0);
        }
        rows[i] = expr_new_function(expr_new_symbol(SYM_List), row_elems, (size_t)n);
        free(row_elems);
    }
    Expr* result = expr_new_function(expr_new_symbol(SYM_List), rows, (size_t)n);
    free(rows);
    return result;
}

/* ------------------------------------------------------------------
 * Build a nested List of shape {dims[0], ..., dims[rank-1]} from a
 * row-major flat array.  Consumes one element of `flat` per leaf,
 * advancing `*idx`; ownership of every consumed Expr* transfers into
 * the returned tree.
 * ------------------------------------------------------------------ */
static Expr* build_nested_list(Expr** flat, int64_t* dims, int rank,
                                size_t* idx) {
    if (rank == 0) {
        return flat[(*idx)++];
    }
    size_t n = (size_t)dims[0];
    Expr** items = NULL;
    if (n > 0) items = malloc(sizeof(Expr*) * n);
    for (size_t i = 0; i < n; i++) {
        items[i] = build_nested_list(flat, dims + 1, rank - 1, idx);
    }
    Expr* result = expr_new_function(expr_new_symbol(SYM_List), items, n);
    if (items) free(items);
    return result;
}

/* Assemble the final LinearSolve result from a flat answer array.
 *
 * `flat` has length `c * k` (k = product of trail_dims, or 1 when
 * trail_rank == 0) and is indexed `flat[j * k + kk]` for unknown
 * index j (0..c-1) and trailing flat index kk (0..k-1).  The
 * resulting List has shape `{c, trail_dims[0], ..., trail_dims[trail_rank-1]}`
 * when `trail_rank >= 1`, and is a flat List of length c when
 * `trail_rank == 0` (legacy vector-RHS shape).  Takes ownership of
 * every entry in `flat`.
 * ------------------------------------------------------------------ */
static Expr* build_solution_tensor(Expr** flat, int c,
                                    int64_t* trail_dims, int trail_rank) {
    int64_t full_dims[64];
    full_dims[0] = (int64_t)c;
    for (int i = 0; i < trail_rank; i++) full_dims[i + 1] = trail_dims[i];
    size_t idx = 0;
    return build_nested_list(flat, full_dims, trail_rank + 1, &idx);
}

/* ------------------------------------------------------------------
 * LinearSolve -- DivisionFreeRowReduction (Bareiss-like)
 *
 * Direct lift of the previous body of `builtin_linearsolve` from
 * src/linalg.c (see that file's commit history and comments for the
 * algorithmic rationale and the under-determined / inconsistent
 * handling).
 *
 * `trail_dims` / `trail_rank` describe the trailing (non-leading)
 * dimensions of `b` after the leading dims that match `m`'s shape.
 * For a legacy vector RHS (b is rank-1 against a rank-2 m) the trail
 * is empty (trail_rank == 0, k == 1) and the answer is returned as a
 * flat List of c entries.  For a matrix RHS (trail_rank == 1) the
 * answer has shape {c, k}.  For higher-rank b the answer has shape
 * {c, trail_dims[0], ..., trail_dims[trail_rank-1]}.
 * ------------------------------------------------------------------ */
static Expr* linearsolve_divfree(Expr* m, Expr* b,
                                  int64_t* trail_dims, int trail_rank,
                                  int r, int c, int k) {
    int cols = c + k;
    bool free_inexact = matsol_is_inexact(m) || matsol_is_inexact(b);

    Expr** matrix = malloc(sizeof(Expr*) * (size_t)r * (size_t)cols);
    Expr** flat_m = malloc(sizeof(Expr*) * (size_t)r * (size_t)c);
    {
        size_t idx = 0;
        flatten_tensor(m, flat_m, &idx);
    }
    Expr** flat_b = malloc(sizeof(Expr*) * (size_t)r * (size_t)k);
    {
        size_t idx = 0;
        flatten_tensor(b, flat_b, &idx);
    }

    /* Exact fast path: a square nonsingular rational system has a unique
     * solution, so FLINT's fmpq_mat_solve yields the same answer as the
     * classical division-free reduction, in polynomial time. FLINT returns
     * NULL for non-square / singular / non-rational systems, which fall
     * through to the classical solver (rectangular, underdetermined,
     * inconsistent handling + LinearSolve::nosol). `matrix` is allocated but
     * not yet populated at this point, so only free() the array. */
    {
        Expr** fsol = flint_mat_solve(flat_m, r, c, flat_b, k);
        if (fsol) {
            for (int i = 0; i < r * c; i++) expr_free(flat_m[i]);
            for (int i = 0; i < r * k; i++) expr_free(flat_b[i]);
            free(flat_m);
            free(flat_b);
            free(matrix);
            /* build_solution_tensor adopts the entries, not the array */
            Expr* sol = build_solution_tensor(fsol, c, trail_dims, trail_rank);
            free(fsol);
            return sol;
        }
    }

    for (int i = 0; i < r; i++) {
        for (int j = 0; j < c; j++) {
            matrix[i * cols + j] = flat_m[i * c + j];
        }
        for (int j = 0; j < k; j++) {
            matrix[i * cols + c + j] = flat_b[i * k + j];
        }
    }
    free(flat_m);
    free(flat_b);

    /* Rational functions of symbols (Q(t1..tk)): the reduced row echelon form
     * of [m | b] natively on fmpz_mpoly, as RowReduce does.  The loop below
     * multiplies and exactly divides unreduced rational-function cells through
     * the evaluator; a 3 x 3 system over Q(k, x) with degree-12 entries (the
     * GeneralisedGoursat descent over a parameter) took over 20 s, the native
     * elimination milliseconds.  The answer is read off the RREF: each pivot
     * row's right-hand entries are its pivot variable's values, every free
     * variable is 0 (the classical loop's convention); a pivot in the
     * right-hand block is an inconsistent system, left to the loop below so
     * that LinearSolve::nosol is reported in one place. */
    {
        bool dependent = false;
        for (int i = 0; i < r * cols && !dependent; i++)
            dependent = matsol_has_dependent_constant(matrix[i]);
        Expr* rr = dependent ? NULL : flint_mpoly_mat_rref(matrix, r, cols);
        Expr** sol = NULL;
        bool ok = rr && rr->type == EXPR_FUNCTION && rr->data.function.arg_count == (size_t)r;
        if (ok) {
            sol = malloc(sizeof(Expr*) * (size_t)c * (size_t)k);
            for (int i = 0; i < c * k; i++) sol[i] = NULL;
            for (int i = 0; i < r && ok; i++) {
                Expr* rowe = rr->data.function.args[i];
                if (rowe->type != EXPR_FUNCTION || rowe->data.function.arg_count != (size_t)cols) {
                    ok = false; break;
                }
                int pc = -1;
                for (int j = 0; j < cols; j++)
                    if (!matsol_is_zero(rowe->data.function.args[j])) { pc = j; break; }
                if (pc < 0) continue;              /* a zero row */
                if (pc >= c) { ok = false; break; }   /* inconsistent */
                for (int kk = 0; kk < k; kk++)
                    sol[pc * k + kk] = expr_copy(rowe->data.function.args[c + kk]);
            }
            if (ok) {
                for (int i = 0; i < c * k; i++)
                    if (!sol[i]) sol[i] = free_inexact ? expr_new_real(0.0) : expr_new_integer(0);
            }
        }
        if (rr) expr_free(rr);
        if (ok) {
            for (int i = 0; i < r * cols; i++) expr_free(matrix[i]);
            free(matrix);
            Expr* out = build_solution_tensor(sol, c, trail_dims, trail_rank);
            free(sol);
            return out;
        }
        if (sol) {
            for (int i = 0; i < c * k; i++) if (sol[i]) expr_free(sol[i]);
            free(sol);
        }
    }

    int* pivot_col_for_row = malloc(sizeof(int) * (size_t)r);
    for (int i = 0; i < r; i++) pivot_col_for_row[i] = -1;

    Expr* P = expr_new_integer(1);
    int row = 0;
    for (int col = 0; col < c && row < r; col++) {
        int pivot_row = -1;
        for (int i = row; i < r; i++) {
            if (!matsol_cell_is_zero(&matrix[i * cols + col])) {
                pivot_row = i;
                break;
            }
        }
        if (pivot_row == -1) continue;

        if (pivot_row != row) {
            for (int j = 0; j < cols; j++) {
                Expr* tmp = matrix[row * cols + j];
                matrix[row * cols + j] = matrix[pivot_row * cols + j];
                matrix[pivot_row * cols + j] = tmp;
            }
        }

        Expr* pivot = matrix[row * cols + col];

        for (int i = 0; i < r; i++) {
            if (i == row) continue;
            Expr* M_ic = matrix[i * cols + col];
            if (matsol_is_zero(M_ic)) {
                for (int j = 0; j < cols; j++) {
                    if (j == col) continue;
                    Expr* num_eval = eval_and_free(expr_new_function(
                        expr_new_symbol(SYM_Times),
                        (Expr*[]){expr_copy(pivot), expr_copy(matrix[i * cols + j])}, 2));
                    Expr* new_val = exact_div_wrapper(num_eval, P);
                    expr_free(num_eval);
                    expr_free(matrix[i * cols + j]);
                    matrix[i * cols + j] = new_val;
                }
            } else {
                for (int j = 0; j < cols; j++) {
                    if (j == col) continue;
                    Expr* t1 = eval_and_free(expr_new_function(
                        expr_new_symbol(SYM_Times),
                        (Expr*[]){expr_copy(pivot), expr_copy(matrix[i * cols + j])}, 2));
                    Expr* t2 = eval_and_free(expr_new_function(
                        expr_new_symbol(SYM_Times),
                        (Expr*[]){expr_copy(M_ic), expr_copy(matrix[row * cols + j])}, 2));
                    Expr* t2_neg = eval_and_free(expr_new_function(
                        expr_new_symbol(SYM_Times),
                        (Expr*[]){expr_new_integer(-1), t2}, 2));
                    Expr* num_eval = eval_and_free(expr_new_function(
                        expr_new_symbol(SYM_Plus),
                        (Expr*[]){t1, t2_neg}, 2));
                    Expr* new_val = exact_div_wrapper(num_eval, P);
                    expr_free(num_eval);
                    expr_free(matrix[i * cols + j]);
                    matrix[i * cols + j] = new_val;
                }
            }
            expr_free(matrix[i * cols + col]);
            matrix[i * cols + col] = expr_new_integer(0);
        }

        expr_free(P);
        P = expr_copy(pivot);
        pivot_col_for_row[row] = col;
        row++;
    }
    expr_free(P);

    int pivots = row;

    bool inconsistent = false;
    for (int i = pivots; i < r && !inconsistent; i++) {
        for (int j = 0; j < k; j++) {
            if (!matsol_cell_is_zero(&matrix[i * cols + c + j])) {
                inconsistent = true;
                break;
            }
        }
    }
    if (inconsistent) {
        mth_message("LinearSolve", "nosol", "Linear equation encountered that has no solution.");
        for (int i = 0; i < r * cols; i++) expr_free(matrix[i]);
        free(matrix);
        free(pivot_col_for_row);
        return NULL;
    }

    /* Normalise pivot rows' RHS by pivot value, cancelling a common
     * polynomial factor as RowReduce / Inverse do. */
    for (int i = 0; i < pivots; i++) {
        int pc = pivot_col_for_row[i];
        Expr* pivot = matrix[i * cols + pc];
        for (int j = c; j < cols; j++) {
            if (matsol_cell_is_zero(&matrix[i * cols + j])) continue;

            Expr* num_val = matrix[i * cols + j];
            Expr* den_val = expr_copy(pivot);

            Expr* g = eval_and_free(expr_new_function(
                expr_new_symbol(SYM_PolynomialGCD),
                (Expr*[]){expr_copy(num_val), expr_copy(den_val)}, 2));
            Expr* new_num = exact_div_wrapper(num_val, g);
            Expr* new_den = exact_div_wrapper(den_val, g);
            expr_free(g);

            if (new_den->type == EXPR_INTEGER && new_den->data.integer < 0) {
                Expr* t = eval_and_free(expr_new_function(
                    expr_new_symbol(SYM_Times),
                    (Expr*[]){new_num, expr_new_integer(-1)}, 2));
                new_num = expr_expand(t);
                expr_free(t);
                int64_t v = -new_den->data.integer;
                expr_free(new_den);
                new_den = expr_new_integer(v);
            }

            if (new_den->type == EXPR_INTEGER && new_den->data.integer == 1) {
                expr_free(new_den);
                matrix[i * cols + j] = new_num;
            } else {
                Expr* inv_den = eval_and_free(expr_new_function(
                    expr_new_symbol(SYM_Power),
                    (Expr*[]){new_den, expr_new_integer(-1)}, 2));
                Expr* final_val = eval_and_free(expr_new_function(
                    expr_new_symbol(SYM_Times),
                    (Expr*[]){new_num, inv_den}, 2));
                matrix[i * cols + j] = expr_expand(final_val);
                expr_free(final_val);
            }
            expr_free(num_val);
            expr_free(den_val);
        }
    }

    int* pivot_for_col = malloc(sizeof(int) * (size_t)c);
    for (int j = 0; j < c; j++) pivot_for_col[j] = -1;
    for (int i = 0; i < pivots; i++) {
        pivot_for_col[pivot_col_for_row[i]] = i;
    }

    Expr** flat_answers = malloc(sizeof(Expr*) * (size_t)c * (size_t)k);
    for (int j = 0; j < c; j++) {
        for (int kk = 0; kk < k; kk++) {
            if (pivot_for_col[j] == -1) {
                /* A free variable is set to 0 -- an invented value, so it
                 * takes the system's exactness: a machine-real singular system
                 * answers 0., not a two-headed {3., 0}. */
                flat_answers[j * k + kk] = free_inexact ? expr_new_real(0.0)
                                                        : expr_new_integer(0);
            } else {
                int pr = pivot_for_col[j];
                flat_answers[j * k + kk] = matrix[pr * cols + c + kk];
                matrix[pr * cols + c + kk] = NULL;
            }
        }
    }
    Expr* result = build_solution_tensor(flat_answers, c, trail_dims, trail_rank);
    free(flat_answers);

    for (int i = 0; i < r * cols; i++) {
        if (matrix[i]) expr_free(matrix[i]);
    }
    free(matrix);
    free(pivot_col_for_row);
    free(pivot_for_col);

    return result;
}

/* ------------------------------------------------------------------
 * LinearSolve -- OneStepRowReduction
 *
 * Standard Gauss-Jordan with one division per pivot on the augmented
 * matrix [m | b].  After elimination each pivot row's pivot entry is
 * 1 and the rest of its pivot column is 0; reading off the answer is
 * direct -- the i-th pivot column's variable is matrix[pivot_row, c+kk]
 * for rhs column kk.
 * ------------------------------------------------------------------ */
static Expr* linearsolve_onestep(Expr* m, Expr* b,
                                  int64_t* trail_dims, int trail_rank,
                                  int r, int c, int k) {
    int cols = c + k;
    bool free_inexact = matsol_is_inexact(m) || matsol_is_inexact(b);

    Expr** matrix = malloc(sizeof(Expr*) * (size_t)r * (size_t)cols);
    Expr** flat_m = malloc(sizeof(Expr*) * (size_t)r * (size_t)c);
    {
        size_t idx = 0;
        flatten_tensor(m, flat_m, &idx);
    }
    Expr** flat_b = malloc(sizeof(Expr*) * (size_t)r * (size_t)k);
    {
        size_t idx = 0;
        flatten_tensor(b, flat_b, &idx);
    }
    for (int i = 0; i < r; i++) {
        for (int j = 0; j < c; j++)
            matrix[i * cols + j] = flat_m[i * c + j];
        for (int j = 0; j < k; j++)
            matrix[i * cols + c + j] = flat_b[i * k + j];
    }
    free(flat_m);
    free(flat_b);

    int* pivot_col_for_row = malloc(sizeof(int) * (size_t)r);
    for (int i = 0; i < r; i++) pivot_col_for_row[i] = -1;

    int row = 0;
    for (int col = 0; col < c && row < r; col++) {
        int pivot_row = -1;
        for (int i = row; i < r; i++) {
            if (!matsol_cell_is_zero(&matrix[i * cols + col])) {
                pivot_row = i;
                break;
            }
        }
        if (pivot_row == -1) continue;

        if (pivot_row != row) {
            for (int j = 0; j < cols; j++) {
                Expr* tmp = matrix[row * cols + j];
                matrix[row * cols + j] = matrix[pivot_row * cols + j];
                matrix[pivot_row * cols + j] = tmp;
            }
        }

        Expr* pivot = expr_copy(matrix[row * cols + col]);
        for (int j = 0; j < cols; j++) {
            if (j == col) {
                expr_free(matrix[row * cols + j]);
                matrix[row * cols + j] = expr_new_integer(1);
            } else if (!matsol_cell_is_zero(&matrix[row * cols + j])) {
                Expr* old = matrix[row * cols + j];
                matrix[row * cols + j] = matsol_div_entry(old, pivot);
                expr_free(old);
            }
        }

        for (int i = 0; i < r; i++) {
            if (i == row) continue;
            Expr* factor = matrix[i * cols + col];
            if (matsol_is_zero(factor)) continue;

            for (int j = 0; j < cols; j++) {
                if (j == col) continue;
                Expr* term = eval_and_free(expr_new_function(
                    expr_new_symbol(SYM_Times),
                    (Expr*[]){expr_copy(factor), expr_copy(matrix[row * cols + j])}, 2));
                Expr* neg_term = eval_and_free(expr_new_function(
                    expr_new_symbol(SYM_Times),
                    (Expr*[]){expr_new_integer(-1), term}, 2));
                Expr* updated = eval_and_free(expr_new_function(
                    expr_new_symbol(SYM_Plus),
                    (Expr*[]){expr_copy(matrix[i * cols + j]), neg_term}, 2));
                Expr* updated_c = matsol_canon_entry(updated);
                expr_free(updated);
                expr_free(matrix[i * cols + j]);
                matrix[i * cols + j] = updated_c;
            }
            expr_free(matrix[i * cols + col]);
            matrix[i * cols + col] = expr_new_integer(0);
        }

        expr_free(pivot);
        pivot_col_for_row[row] = col;
        row++;
    }

    int pivots = row;

    /* Consistency check: rows past the last pivot must have all-zero RHS. */
    bool inconsistent = false;
    for (int i = pivots; i < r && !inconsistent; i++) {
        for (int j = 0; j < k; j++) {
            if (!matsol_cell_is_zero(&matrix[i * cols + c + j])) {
                inconsistent = true;
                break;
            }
        }
    }
    if (inconsistent) {
        mth_message("LinearSolve", "nosol", "Linear equation encountered that has no solution.");
        for (int i = 0; i < r * cols; i++) expr_free(matrix[i]);
        free(matrix);
        free(pivot_col_for_row);
        return NULL;
    }

    int* pivot_for_col = malloc(sizeof(int) * (size_t)c);
    for (int j = 0; j < c; j++) pivot_for_col[j] = -1;
    for (int i = 0; i < pivots; i++) {
        pivot_for_col[pivot_col_for_row[i]] = i;
    }

    Expr** flat_answers = malloc(sizeof(Expr*) * (size_t)c * (size_t)k);
    for (int j = 0; j < c; j++) {
        for (int kk = 0; kk < k; kk++) {
            if (pivot_for_col[j] == -1) {
                /* A free variable is set to 0 -- an invented value, so it
                 * takes the system's exactness: a machine-real singular system
                 * answers 0., not a two-headed {3., 0}. */
                flat_answers[j * k + kk] = free_inexact ? expr_new_real(0.0)
                                                        : expr_new_integer(0);
            } else {
                int pr = pivot_for_col[j];
                flat_answers[j * k + kk] = matrix[pr * cols + c + kk];
                matrix[pr * cols + c + kk] = NULL;
            }
        }
    }
    Expr* result = build_solution_tensor(flat_answers, c, trail_dims, trail_rank);
    free(flat_answers);

    for (int i = 0; i < r * cols; i++) {
        if (matrix[i]) expr_free(matrix[i]);
    }
    free(matrix);
    free(pivot_col_for_row);
    free(pivot_for_col);

    return result;
}

/* ------------------------------------------------------------------
 * LinearSolve -- CofactorExpansion (Cramer's rule)
 *
 * Restricted to square m.  Computes det(m) via Laplace cofactor
 * expansion (the same primitive used by `Det`).  For each rhs column
 * kk and each variable j, x[j, kk] = det(m with column j replaced by
 * b[*, kk]) / det(m), computed via exact_div_wrapper.
 *
 * Errors:
 *   - non-square m  -> LinearSolve::cofnsq, return NULL.
 *   - det(m) == 0   -> LinearSolve::cofsng, return NULL.
 *
 * Time complexity: O(n! * (n columns of b + 1)).  Use only for small n.
 * ------------------------------------------------------------------ */
static Expr* linearsolve_cofactor(Expr* m, Expr* b,
                                   int64_t* trail_dims, int trail_rank,
                                   int r, int c, int k, Expr* call_key) {
    if (r != c) {
        static uint64_t last_hash = 0;
        matsol_warn_once(&last_hash, call_key,
            "LinearSolve::cofnsq: Method -> \"CofactorExpansion\" requires "
            "a non-singular square matrix.\n");
        return NULL;
    }
    int n = c;

    Expr** flat_m = malloc(sizeof(Expr*) * (size_t)n * (size_t)n);
    {
        size_t idx = 0;
        flatten_tensor(m, flat_m, &idx);
    }
    Expr** flat_b = malloc(sizeof(Expr*) * (size_t)r * (size_t)k);
    {
        size_t idx = 0;
        flatten_tensor(b, flat_b, &idx);
    }

    int* cols = malloc(sizeof(int) * (size_t)n);
    for (int i = 0; i < n; i++) cols[i] = i;
    Expr* det_m = laplace_det(flat_m, n, n, 0, cols);

    bool singular = matsol_is_zero(det_m);
    if (singular) {
        static uint64_t last_hash = 0;
        matsol_warn_once(&last_hash, call_key,
            "LinearSolve::cofsng: Method -> \"CofactorExpansion\" requires "
            "a non-singular matrix; det is structurally zero.\n");
        expr_free(det_m);
        free(cols);
        for (int i = 0; i < n * n; i++) expr_free(flat_m[i]);
        free(flat_m);
        for (int i = 0; i < r * k; i++) expr_free(flat_b[i]);
        free(flat_b);
        return NULL;
    }

    /* Build a scratch n x n matrix that initially mirrors m; we will
     * swap column j with b's kk-th column, compute det, then swap
     * back so the structure is reusable for the next (j, kk). */
    Expr** scratch = malloc(sizeof(Expr*) * (size_t)n * (size_t)n);
    for (int i = 0; i < n * n; i++) scratch[i] = expr_copy(flat_m[i]);

    /* Compute x[j, kk] = det(scratch_j) / det_m. */
    Expr** results = malloc(sizeof(Expr*) * (size_t)n * (size_t)k);

    for (int kk = 0; kk < k; kk++) {
        for (int j = 0; j < n; j++) {
            /* Replace column j with b[:, kk]. */
            Expr** saved = malloc(sizeof(Expr*) * (size_t)n);
            for (int i = 0; i < n; i++) {
                saved[i] = scratch[i * n + j];
                scratch[i * n + j] = expr_copy(flat_b[i * k + kk]);
            }

            Expr* dj = laplace_det(scratch, n, n, 0, cols);
            Expr* xj = matsol_div_entry(dj, det_m);
            expr_free(dj);
            results[j * k + kk] = xj;

            /* Restore column j. */
            for (int i = 0; i < n; i++) {
                expr_free(scratch[i * n + j]);
                scratch[i * n + j] = saved[i];
            }
            free(saved);
        }
    }

    /* Free scratch + flats + det. */
    for (int i = 0; i < n * n; i++) expr_free(scratch[i]);
    free(scratch);
    for (int i = 0; i < n * n; i++) expr_free(flat_m[i]);
    free(flat_m);
    for (int i = 0; i < r * k; i++) expr_free(flat_b[i]);
    free(flat_b);
    expr_free(det_m);
    free(cols);

    /* Assemble result.  `results[j * k + kk]` is the flat answer array
     * already in the layout expected by build_solution_tensor. */
    Expr* result = build_solution_tensor(results, n, trail_dims, trail_rank);
    free(results);
    return result;
}

/* ------------------------------------------------------------------
 * Dispatch shells
 * ------------------------------------------------------------------ */
/* True when every entry of the List-of-Lists `mat` is an exact rational. */
static bool rref_all_rational(const Expr* mat) {
    for (size_t i = 0; i < mat->data.function.arg_count; i++) {
        const Expr* row = mat->data.function.args[i];
        for (size_t j = 0; j < row->data.function.arg_count; j++) {
            const Expr* v = row->data.function.args[j];
            if (!(v->type == EXPR_INTEGER || v->type == EXPR_BIGINT || head_is(v, SYM_Rational)))
                return false;
        }
    }
    return true;
}

/* Does e hold a symbol that is not a numeric constant (a free variable)? */
static bool matsol_has_free_symbol(const Expr* e) {
    if (!e) return false;
    if (e->type == EXPR_SYMBOL) return !expr_is_numeric_quantity(e);
    if (e->type != EXPR_FUNCTION) return false;
    for (size_t i = 0; i < e->data.function.arg_count; i++)
        if (matsol_has_free_symbol(e->data.function.args[i])) return true;
    return false;
}

Expr* matsol_mixed_symbolic_exact(const Expr* res, size_t nmat, bool* handled) {
    *handled = false;
    if (!res || res->type != EXPR_FUNCTION) return NULL;
    size_t argc = res->data.function.arg_count;
    if (nmat > argc) nmat = argc;
    bool inexact = false, symbolic = false;
    long bits = 0;
    for (size_t i = 0; i < nmat; i++) {
        const Expr* a = res->data.function.args[i];
        if (!head_is((Expr*)a, SYM_List)) continue;
        CommonInexactInfo info = common_scan_inexact(a);
        if (info.has_inexact) {
            long b = info.min_bits <= 53 ? 53 : info.min_bits;
            if (!inexact || b < bits) bits = b;
            inexact = true;
        }
        if (matsol_has_free_symbol(a)) symbolic = true;
    }
    if (!inexact || !symbolic) return NULL;
    *handled = true;
    Expr** args = (Expr**)malloc(sizeof(Expr*) * (argc ? argc : 1));
    for (size_t i = 0; i < argc; i++) {
        const Expr* a = res->data.function.args[i];
        args[i] = (i < nmat && head_is((Expr*)a, SYM_List)) ? common_rationalize_input(a, bits)
                                                              : expr_copy((Expr*)a);
    }
    Expr* call = expr_new_function(expr_copy(res->data.function.head), args, argc);
    free(args);
    /* Inverse::sing names the matrix: the user's, not its rationalisation */
    bool inv = res->data.function.head->type == EXPR_SYMBOL
            && res->data.function.head->data.symbol.name == SYM_Inverse;
    if (inv) mth_msg_suppress_push();
    Expr* ex = eval_and_free(call);
    if (inv) mth_msg_suppress_pop();
    if (!ex || (ex->type == EXPR_FUNCTION && expr_eq(ex->data.function.head, res->data.function.head))) {
        expr_free(ex);
        if (inv) {
            char* ms = expr_to_string(res->data.function.args[0]);
            mth_message("Inverse", "sing", "Matrix %s is singular.", ms ? ms : "?");
            free(ms);
        }
        return NULL;
    }
    Expr* out = eval_and_free(common_numericalize_result(ex, bits));
    expr_free(ex);
    return out;
}

Expr* builtin_rowreduce(Expr* res) {
    if (res->type != EXPR_FUNCTION) return NULL;
    if (linalg_call_has_ndarray(res)) return linalg_delist_and_reeval(res);
    size_t argc = res->data.function.arg_count;
    if (argc < 1) return builtin_arg_error("RowReduce", argc, 1, SIZE_MAX);

    Expr* arg = res->data.function.args[0];

    {
        bool handled = false;
        Expr* mixed = matsol_mixed_symbolic_exact(res, 1, &handled);
        if (handled) return mixed;
    }

    /* A non-matrix is not "already reduced": RowReduce[5], a vector, a ragged
     * list are each RowReduce::matrix, left unevaluated. */
    {
        int64_t vd[64];
        int vr = get_tensor_dims(arg, vd);
        /* The empty matrix {} (and {{}, ...}) reduces to itself. */
        bool empty = head_is(arg, SYM_List) &&
                     (arg->data.function.arg_count == 0 ||
                      (vr == 2 && vd[1] == 0));
        if (empty) return expr_copy(arg);
        if (vr != 2 || vd[0] == 0 || vd[1] == 0) {
            char* s = expr_to_string(arg);
            mth_message("RowReduce", "matrix",
                        "Argument %s at position 1 is not a non-empty rectangular matrix.", s);
            free(s);
            return NULL;
        }
    }

    /* Options after the matrix: Method -> "<name>" and/or ZeroTest -> f. */
    MatsolMethod method = MATSOL_AUTOMATIC;
    Expr* zt = NULL;   /* borrowed from res */
    int64_t modp = 0;
    for (size_t k = 1; k < argc; k++) {
        Expr* opt = res->data.function.args[k];
        Expr* zf = matsol_parse_zerotest_option(opt);
        if (zf) {
            /* ZeroTest -> Automatic is the default zero test */
            if (!(zf->type == EXPR_SYMBOL && zf->data.symbol.name == SYM_Automatic)) zt = zf;
            continue;
        }
        int mr = linalg_mod_parse_option(opt, &modp);
        if (mr < 0) return NULL;
        if (mr > 0) continue;
        if (opt->type == EXPR_FUNCTION && opt->data.function.arg_count == 2 &&
            (head_is(opt, SYM_Rule) || head_is(opt, SYM_RuleDelayed)) &&
            opt->data.function.args[0]->type == EXPR_SYMBOL) {
            const char* key = opt->data.function.args[0]->data.symbol.name;
            if (key == SYM_Tolerance) {
                /* the default tolerance only; an explicit one is not
                 * implemented and stays unevaluated */
                Expr* tv = opt->data.function.args[1];
                if (tv->type == EXPR_SYMBOL && tv->data.symbol.name == SYM_Automatic) continue;
                return NULL;
            }
            if (key != SYM_Method) {
                char* ks = expr_to_string(opt->data.function.args[0]);
                char* cs = expr_to_string(res);
                mth_message("RowReduce", "optx", "Unknown option %s in %s.", ks ? ks : "?", cs ? cs : "?");
                free(ks); free(cs);
                return NULL;
            }
        }
        MatsolMethod mm = matsol_parse_method_option(opt);
        if (mm == MATSOL_INVALID) {
            static uint64_t last_warned = 0;
            matsol_warn_once(&last_warned, res,
                "RowReduce::method: Method option value is not one of "
                "\"Automatic\", \"DivisionFreeRowReduction\", "
                "\"OneStepRowReduction\", \"CofactorExpansion\".\n");
            return NULL;
        }
        method = mm;
    }

    /* Modulus -> p: the reduced form over Z/p (linalg_mod.c). */
    if (modp > 0) return linalg_mod_rowreduce(arg, modp, "RowReduce");

    /* A ZeroTest runs an exact Gauss-Jordan RREF that consults the predicate for
     * every zero decision (honouring the explicit option over the fast paths). */
    if (zt) {
        int64_t dims[64];
        if (get_tensor_dims(arg, dims) != 2 || dims[0] == 0 || dims[1] == 0)
            return expr_copy(arg);
        int m = (int)dims[0], n = (int)dims[1];
        Expr** flat = malloc(sizeof(Expr*) * (size_t)m * (size_t)n);
        size_t idx = 0;
        flatten_tensor(arg, flat, &idx);
        matsol_rref_with_zerotest(flat, m, n, zt);
        Expr** rows = malloc(sizeof(Expr*) * (size_t)m);
        for (int i = 0; i < m; i++) {
            Expr** el = malloc(sizeof(Expr*) * (size_t)n);
            for (int j = 0; j < n; j++) el[j] = flat[i * n + j];
            rows[i] = expr_new_function(expr_new_symbol(SYM_List), el, (size_t)n);
            free(el);
        }
        free(flat);
        Expr* out = expr_new_function(expr_new_symbol(SYM_List), rows, (size_t)m);
        free(rows);
        return out;
    }

    /* An inexact matrix (machine or MPFR, real or complex): the
     * tolerance-aware Gauss-Jordan, in the reference's form (exact 1 at the
     * pivots, exact 0 rows).  The exact eliminators below treat a pivot that
     * is zero up to rounding as nonzero and divide through it. */
    if (method == MATSOL_AUTOMATIC) {
        long nbits = rref_numeric_bits(arg, NULL);
        if (nbits) {
            Expr* rr = rref_numeric_rowreduce(arg, nbits);
            if (rr) return rr;
        }
    }

    if (method == MATSOL_AUTOMATIC) method = matsol_resolve_automatic(arg);

    /* Native number-field fast path: a matrix of rationals and
     * AlgebraicNumber[theta, ...] over one common theta reduces with FLINT
     * antic nf_elem arithmetic instead of per-element evaluator dispatch. The
     * reduced row echelon form is canonical, so the result is identical for
     * every Method. Returns NULL (falls through to the classical path) for a
     * pure-rational, mixed-generator, or non-field matrix. */
    if (!getenv("MATHILDA_NO_NF_RREF")) {
        int64_t dims[64];
        if (get_tensor_dims(arg, dims) == 2 && dims[0] > 0 && dims[1] > 0) {
            int m = (int)dims[0], n = (int)dims[1];
            Expr** flat = malloc(sizeof(Expr*) * (size_t)m * (size_t)n);
            size_t idx = 0;
            flatten_tensor(arg, flat, &idx);
            Expr* nfout = flint_qqbar_nf_mat_rref(flat, m, n);
            /* Entries in explicit radical / Root form (Sqrt[3], I, ...):
             * the same reduction over the field their atoms generate (a
             * 12x12 over Q(I Sqrt[3]) took 2 s by fraction-free elimination,
             * 2 ms here).  Its answer is kept only when it is rational -- a
             * full-rank matrix's identity, any rational RREF -- because then
             * it is the same expression whichever path computes it.  An
             * algebraic non-pivot entry would be written in the field's
             * monomial basis, a different form of the same number, and
             * NullSpace / Eigenvectors / SingularValueDecomposition build
             * their answers from those entries: for an eigenvalue Root of a
             * cubic the basis form has coefficients large enough that the
             * machine N of the SVD no longer reconstructed its matrix. */
            if (!nfout && !matsol_is_inexact(arg)) {
                nfout = flint_qqbar_alg_mat_rref(flat, m, n);
                if (nfout && !rref_all_rational(nfout)) { expr_free(nfout); nfout = NULL; }
            }
            for (size_t i = 0; i < idx; i++) expr_free(flat[i]);
            free(flat);
            if (nfout) return nfout;
        }
    }

    switch (method) {
        case MATSOL_AUTOMATIC:
        case MATSOL_DIVFREE:    return rowreduce_divfree(arg);
        case MATSOL_ONESTEP:    return rowreduce_onestep(arg);
        case MATSOL_COFACTOR:   return rowreduce_cofactor(arg);
        case MATSOL_INVALID:    return NULL;  /* unreachable */
    }
    return NULL;
}

/* LinearSolve[m, b, Method -> "Krylov" | {"Krylov", ...} | "Multifrontal" |
 * "Cholesky"]: the methods of the sparse solver (src/sparse/sparse_la_solve.c),
 * which also takes a dense machine matrix. Exact or arbitrary-precision input
 * keeps its exact solve; Krylov says so (LinearSolve::kryinfp), as the
 * reference does. NULL when the call names none of these methods. */
static Expr* linearsolve_sparse_methods(Expr* res, bool* handled) {
    *handled = false;
    size_t argc = res->data.function.arg_count;
    if (argc < 3) return NULL;
    const char* meth = NULL;
    for (size_t i = 2; i < argc; i++) {
        Expr* r = res->data.function.args[i];
        if (r->type != EXPR_FUNCTION || r->data.function.arg_count != 2 ||
            r->data.function.head->type != EXPR_SYMBOL ||
            r->data.function.head->data.symbol.name != SYM_Rule) continue;
        Expr* l = r->data.function.args[0];
        Expr* v = r->data.function.args[1];
        if (l->type != EXPR_SYMBOL || l->data.symbol.name != SYM_Method) continue;
        if (v->type == EXPR_FUNCTION && v->data.function.head->type == EXPR_SYMBOL &&
            v->data.function.head->data.symbol.name == SYM_List && v->data.function.arg_count >= 1)
            v = v->data.function.args[0];
        if (v->type == EXPR_STRING &&
            (strcmp(v->data.string, "Krylov") == 0 || strcmp(v->data.string, "Multifrontal") == 0 ||
             strcmp(v->data.string, "Cholesky") == 0))
            meth = v->data.string;
    }
    if (!meth) return NULL;
    *handled = true;
    Expr* r = spla_linearsolve_call(res, res->data.function.args[0], res->data.function.args[1],
                                    (const Expr* const*)res->data.function.args + 2, argc - 2);
    if (r && expr_eq(r, res)) { expr_free(r); return NULL; }   /* left as written, after a message */
    if (r) return r;
    /* the direct solve of the same system, without the Method option */
    Expr* a[2] = { expr_copy(res->data.function.args[0]), expr_copy(res->data.function.args[1]) };
    Expr* call = expr_new_function(expr_new_symbol(SYM_LinearSolve), a, 2);
    r = evaluate(call);
    expr_free(call);
    return r;
}

Expr* builtin_linearsolve(Expr* res) {
    if (res->type != EXPR_FUNCTION) return NULL;
    /* Options[LinearSolve]'s defaults spelled out, or any of its options
     * written with :>, read as the plain call (options.h).  ZeroTest ->
     * Automatic reached the Method parser below and was LinearSolve::method. */
    {
        static const OptDefault defaults[] = {
            { "Method", "Automatic" }, { "Modulus", "0" }, { "ZeroTest", "Automatic" },
        };
        bool handled;
        Expr* r = options_call_normalized(res, builtin_linearsolve, defaults, 3, &handled);
        if (handled) return r;
    }
    /* LinearSolve[m] / LinearSolve[m, opts]: a LinearSolveFunction */
    if (res->data.function.arg_count == 1 ||
        (res->data.function.arg_count >= 2 && res->data.function.args[1]->type == EXPR_FUNCTION &&
         res->data.function.args[1]->data.function.head->type == EXPR_SYMBOL &&
         (res->data.function.args[1]->data.function.head->data.symbol.name == SYM_Rule ||
          res->data.function.args[1]->data.function.head->data.symbol.name == SYM_RuleDelayed)))
        return linsolvefn_make(res);
    {
        bool handled = false;
        Expr* mixed = matsol_mixed_symbolic_exact(res, 2, &handled);
        if (handled) return mixed;
    }
    /* LinearSolve[m, b, Modulus -> p]: the solve over Z/p (linalg_mod.c).
     * Modulus -> 0 is the ordinary solve, re-entered without the option; a
     * Method next to a Modulus is accepted and has nothing to choose. */
    if (res->data.function.arg_count >= 3) {
        size_t argc = res->data.function.arg_count;
        int64_t p = -1;
        for (size_t i = 2; i < argc; i++) {
            int64_t q;
            int st = linalg_mod_parse_option(res->data.function.args[i], &q);
            if (st == 1) p = q;
            else if (st == -1) return NULL;
        }
        if (p > 0) return linalg_mod_linearsolve(res->data.function.args[0], res->data.function.args[1], p);
        if (p == 0) {
            Expr** a = malloc(sizeof(Expr*) * argc);
            size_t na = 0;
            for (size_t i = 0; i < argc; i++) {
                int64_t q;
                if (i >= 2 && linalg_mod_parse_option(res->data.function.args[i], &q) == 1) continue;
                a[na++] = expr_copy(res->data.function.args[i]);
            }
            Expr* call = expr_new_function(expr_new_symbol(SYM_LinearSolve), a, na);
            free(a);
            return call;
        }
    }
    {
        bool handled;
        Expr* r = linearsolve_sparse_methods(res, &handled);
        if (handled) return r;
    }
    if (linalg_call_has_ndarray(res)) {
        Expr* r = ndla_linearsolve(res);
        (void)linalg_fast_refused();
        return r;
    }

    /* Small machine-real system: pack both operands and take the same path.
     * See linalg_pack_machine_operand -- a 6x6 sits below the packing
     * threshold, so the "already a buffer" guard never fires for it. */
    Expr* packed_call = linalg_pack_machine_call2(res);
    if (packed_call) {
        Expr* fast = linalg_try_fast(ndla_linearsolve, packed_call);
        expr_free(packed_call);
        if (fast) return fast;
        if (linalg_fast_refused()) return NULL;   /* ::nosol already said */
    }

    /* Arbitrary precision (or a machine system the buffer path declined):
     * the tolerance-aware Gauss-Jordan on [m | b], every free variable 0 --
     * the reference's answer -- in O(n^2 (n + k)) MPFR operations instead of
     * the boxed symbolic elimination (a 54 x 54 complex system took > 10 s). */
    if (res->data.function.arg_count == 2) {
        long nbits = rref_numeric_bits(res->data.function.args[0], res->data.function.args[1]);
        /* A square arbitrary-precision system: one LU (n^3/3 fused
         * multiply-adds, threaded) and two triangular solves, against the
         * n^3 of Gauss-Jordan.  A matrix singular to working precision falls
         * through to the elimination, which handles the free variables. */
        const Expr* m0 = res->data.function.args[0];
        if (nbits > 53 && m0->type == EXPR_FUNCTION && !common_has_machine_real(m0) &&
            !common_has_machine_real(res->data.function.args[1])) {
            int64_t dm[3];
            if (get_tensor_dims((Expr*)m0, dm) == 2 && dm[0] == dm[1] && dm[0] > 1) {
                bool sing = false;
                MpfrLU* f = mpfr_lu_factor(m0, (int)dm[0], nbits, &sing);
                Expr* x = (f && !sing) ? mpfr_lu_solve(f, res->data.function.args[1]) : NULL;
                mpfr_lu_free(f);
                if (x) return x;
                /* A constraint (TimeConstrained, MemoryConstrained, an interrupt) that stopped
     * the factorisation must not hand the call to a slower path that ignores it:
     * decline, and the evaluator's poll raises the abort. */
                if (tc_deadline_passed()) return NULL;
            }
        }
        if (nbits) {
            bool nosol = false;
            Expr* x = rref_numeric_linearsolve(res->data.function.args[0],
                                               res->data.function.args[1], nbits, &nosol);
            if (x) return x;
            if (nosol) {
                mth_message("LinearSolve", "nosol",
                            "Linear equation encountered that has no solution.");
                return NULL;
            }
        }
    }

    size_t argc = res->data.function.arg_count;
    if (argc < 2 || argc > 3) return NULL;

    Expr* m = res->data.function.args[0];
    Expr* b = res->data.function.args[1];

    MatsolMethod method = MATSOL_AUTOMATIC;
    if (argc == 3) {
        method = matsol_parse_method_option(res->data.function.args[2]);
        if (method == MATSOL_INVALID) {
            static uint64_t last_warned = 0;
            matsol_warn_once(&last_warned, res,
                "LinearSolve::method: Method option value is not one of "
                "\"Automatic\", \"DivisionFreeRowReduction\", "
                "\"OneStepRowReduction\", \"CofactorExpansion\".\n");
            return NULL;
        }
    }

    /* Shape validation -- shared by every method.
     *
     * Mathematica's LinearSolve interprets a rank-N matrix `m`
     * (N >= 2) with dimensions {d_1, ..., d_{N-1}, n} as a
     * (d_1*...*d_{N-1}) x n linear system: the last dim is the
     * number of unknowns, the leading dims combine into rows.  The
     * right-hand side `b` then has dimensions
     * {d_1, ..., d_{N-1}, e_1, ..., e_p}: leading dims must match
     * `m`'s leading dims; trailing dims become the trailing dims of
     * the result, which has shape {n, e_1, ..., e_p}.  When `p == 0`
     * (b is rank N-1) the answer is a flat vector of length n. */
    int64_t m_dims[64];
    int m_rank = get_tensor_dims(m, m_dims);
    if (m_rank < 2) {
        char* m_str = expr_to_string(m);
        mth_message("LinearSolve", "matrix", "Argument %s at position 1 is not a non-empty rectangular matrix.", m_str);
        free(m_str);
        return NULL;
    }
    for (int i = 0; i < m_rank; i++) {
        if (m_dims[i] == 0) {
            char* m_str = expr_to_string(m);
            mth_message("LinearSolve", "matrix", "Argument %s at position 1 is not a non-empty rectangular matrix.", m_str);
            free(m_str);
            return NULL;
        }
    }

    int lead = m_rank - 1;                /* leading dims of m  */
    int r = 1;
    for (int i = 0; i < lead; i++) r *= (int)m_dims[i];
    int c = (int)m_dims[lead];

    int64_t b_dims[64];
    int b_rank = get_tensor_dims(b, b_dims);
    if (b_rank < lead) {
        char* b_str = expr_to_string(b);
        mth_message("LinearSolve", "lvec", "%s is neither a vector nor a matrix.", b_str);
        free(b_str);
        return NULL;
    }
    for (int i = 0; i < lead; i++) {
        if (b_dims[i] != m_dims[i]) {
            char* m_str = expr_to_string(m);
            char* b_str = expr_to_string(b);
            mth_message("LinearSolve", "lvec1", "Coefficient matrix and target vector %s . x == %s do not have the same dimensions.", m_str, b_str);
            free(m_str);
            free(b_str);
            return NULL;
        }
    }

    int trail_rank = b_rank - lead;
    int64_t* trail_dims = b_dims + lead;
    int k = 1;
    for (int i = 0; i < trail_rank; i++) k *= (int)trail_dims[i];

    if (method == MATSOL_AUTOMATIC)
        method = (matsol_resolve_automatic(m) == MATSOL_ONESTEP
                  || matsol_resolve_automatic(b) == MATSOL_ONESTEP)
               ? MATSOL_ONESTEP : MATSOL_DIVFREE;

    /* Algebraic-number entries (Sqrt[3], I, Root objects, ...): Gauss-Jordan
     * over the number field they generate, in native nf_elem arithmetic.  The
     * symbolic eliminators below treat each algebraic atom as an opaque
     * indeterminate that nothing reduces by its minimal polynomial, so the
     * entries swell and every exact division / zero test goes through
     * Together and PolynomialGCD over a multivariate ring -- a 12x12 system
     * over Q(I Sqrt[3]) did not finish in 40 s.  The answer (the solution
     * with every free variable 0) is the same for every Method, as for
     * RowReduce's number-field path.  Declines for rational, symbolic or
     * inexact input. */
    if (!matsol_is_inexact(m) && !matsol_is_inexact(b)) {
        Expr** fa = malloc(sizeof(Expr*) * (size_t)r * (size_t)c);
        Expr** fb = malloc(sizeof(Expr*) * (size_t)r * (size_t)k);
        size_t ia = 0, ib = 0;
        flatten_tensor(m, fa, &ia);
        flatten_tensor(b, fb, &ib);
        Expr** sol = NULL;
        int st = flint_qqbar_alg_mat_solve(fa, r, c, fb, k, &sol);
        for (size_t i = 0; i < ia; i++) expr_free(fa[i]);
        for (size_t i = 0; i < ib; i++) expr_free(fb[i]);
        free(fa);
        free(fb);
        if (st == 1) {
            /* build_solution_tensor adopts the entries, not the array */
            Expr* out = build_solution_tensor(sol, c, trail_dims, trail_rank);
            free(sol);
            return out;
        }
        if (st < 0) {
            mth_message("LinearSolve", "nosol", "Linear equation encountered that has no solution.");
            return NULL;
        }
    }

    switch (method) {
        case MATSOL_AUTOMATIC:
        case MATSOL_DIVFREE:
            return linearsolve_divfree(m, b, trail_dims, trail_rank, r, c, k);
        case MATSOL_ONESTEP:
            return linearsolve_onestep(m, b, trail_dims, trail_rank, r, c, k);
        case MATSOL_COFACTOR:
            return linearsolve_cofactor(m, b, trail_dims, trail_rank, r, c, k, res);
        case MATSOL_INVALID:
            return NULL;  /* unreachable */
    }
    return NULL;
}

/* ------------------------------------------------------------------
 * Registration
 * ------------------------------------------------------------------ */
void matsol_init(void) {
    symtab_add_builtin("RowReduce", builtin_rowreduce);
    symtab_get_def("RowReduce")->attributes |= ATTR_PROTECTED;
    {
        const char* keys[4] = { SYM_Method, SYM_Modulus, SYM_Tolerance, SYM_ZeroTest };
        Expr* ol[4];
        for (int i = 0; i < 4; i++) {
            Expr* kv[2] = { expr_new_symbol(keys[i]),
                            i == 1 ? expr_new_integer(0) : expr_new_symbol(SYM_Automatic) };
            ol[i] = expr_new_function(expr_new_symbol(SYM_Rule), kv, 2);
        }
        symtab_set_options("RowReduce", expr_new_function(expr_new_symbol(SYM_List), ol, 4));
    }

    symtab_add_builtin("LinearSolve", builtin_linearsolve);
    symtab_get_def("LinearSolve")->attributes |= ATTR_PROTECTED;
    linsolvefn_init();
}
