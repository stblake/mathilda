#include "eigen.h"
#include "eigen_internal.h"
#include "linalg.h"
#include "linsolve.h"   /* matsol_zt_is_zero: the ZeroTest predicate */
#include "ndlinalg.h"
#include "eval.h"
#include "symtab.h"
#include "attr.h"
#include "poly.h"
#include "sym_names.h"
#include "sym_intern.h"
#include "common.h"
#include "numeric.h"
#include "message.h"   /* mth_message: Quiet/Check funnel */
#include "ndarray.h"
#include "print.h"
#include "parse.h"     /* parse_expression: the number-field normal form */
#include <stdbool.h>
#include <stdlib.h>
#include <string.h>
#include <stdio.h>
#include <math.h>
#include <gmp.h>
#ifdef USE_MPFR
#include <mpfr.h>
#endif


/* A Method value that names no eigen method: say so, under the calling head
 * and naming the value given, and go on with the symbolic
 * characteristic-polynomial pipeline.  Every call: a once-per-process
 * message would let a second Check[] of the same call return the wrong
 * branch. */
static void eigen_warn_unknown_method(const EigenOpts* o) {
    char* v = o->method_value ? expr_to_string(o->method_value) : NULL;
    mth_message(o->head, "method", "Method -> %s is not a known eigen method; using the "
                "symbolic characteristic-polynomial pipeline.", v ? v : "?");
    free(v);
}

/* Apply k-spec (Integer k, -k, or UpTo[k]) to vals[0..count].  Returns a
 * freshly allocated trimmed array; the caller frees the originals it owns
 * for the values not selected.  *out_count holds the new size. */
static Expr** eigen_apply_k_spec(Expr** vals, size_t count, Expr* k_spec,
                                  size_t* out_count) {
    size_t result_count = count;
    bool from_end = false;
    if (k_spec) {
        if (k_spec->type == EXPR_INTEGER) {
            int64_t k = k_spec->data.integer;
            if (k >= 0) {
                result_count = ((size_t)k < count) ? (size_t)k : count;
            } else {
                int64_t abs_k = -k;
                result_count = ((size_t)abs_k < count) ? (size_t)abs_k : count;
                from_end = true;
            }
        } else if (k_spec->type == EXPR_FUNCTION
            && k_spec->data.function.head->type == EXPR_SYMBOL
            && k_spec->data.function.head->data.symbol.name == SYM_UpTo
            && k_spec->data.function.arg_count == 1
            && k_spec->data.function.args[0]->type == EXPR_INTEGER) {
            int64_t k = k_spec->data.function.args[0]->data.integer;
            result_count = ((size_t)k < count) ? (size_t)k : count;
        }
    }
    Expr** result = result_count ? malloc(sizeof(Expr*) * result_count) : NULL;
    if (from_end) {
        size_t start = count - result_count;
        for (size_t i = 0; i < start; i++) expr_free(vals[i]);
        for (size_t i = 0; i < result_count; i++) result[i] = vals[start + i];
    } else {
        for (size_t i = 0; i < result_count; i++) result[i] = vals[i];
        for (size_t i = result_count; i < count; i++) expr_free(vals[i]);
    }
    *out_count = result_count;
    return result;
}

/* Compute the eigenvalue list (padded to n entries with Infinity for the
 * generalised degree-drop case).  Returns a freshly allocated array; the
 * caller owns the entries and the array.  *out_count is set to n on success
 * or to 0 if the calculation cannot be completed (caller should leave the
 * outer Eigenvalues call unevaluated). */
static Expr* eigen_mk1(const char* h, Expr* x) {
    return eval_and_free(expr_new_function(expr_new_symbol(h), (Expr*[]){ x }, 1));
}
static Expr* eigen_mk2(const char* h, Expr* x, Expr* y) {
    return eval_and_free(expr_new_function(expr_new_symbol(h), (Expr*[]){ x, y }, 2));
}
static bool eigen_is_list_of(const Expr* e, size_t len) {
    return e && e->type == EXPR_FUNCTION && e->data.function.head->type == EXPR_SYMBOL
        && e->data.function.head->data.symbol.name == SYM_List
        && (len == (size_t)-1 || e->data.function.arg_count == len);
}

/* The generalised eigenvalues of a SINGULAR pencil, det(m - lambda a) == 0
 * identically, whose singularity is a null space shared by m and a (on both
 * sides): d = dim of that space eigenvalues are Indeterminate, and the rest
 * are those of the pencil deflated onto complements of it, W.m.P and W.a.P.
 * {Infinity, ...} for {{{1,2},{2,4}}, {{1,2},{2,4}}} claimed a.v = 0 with
 * m.v != 0, impossible when a == m (audit Eigenvalues#1).  NULL when the
 * left and right shared null spaces differ in dimension or the deflated
 * pencil is itself singular (the call is then left unevaluated). */
static Expr** eigen_singular_pencil(Expr* m, Expr* a, int64_t n, size_t* out_count) {
    *out_count = 0;
    Expr* right = eigen_mk1(SYM_NullSpace,
        eigen_mk2(SYM_Join, expr_copy(m), expr_copy(a)));
    Expr* left = eigen_mk1(SYM_NullSpace,
        eigen_mk2(SYM_Join, eigen_mk1(SYM_Transpose, expr_copy(m)),
                            eigen_mk1(SYM_Transpose, expr_copy(a))));
    Expr** vals = NULL;
    if (eigen_is_list_of(right, (size_t)-1) && eigen_is_list_of(left, (size_t)-1)
        && right->data.function.arg_count > 0
        && right->data.function.arg_count == left->data.function.arg_count) {
        size_t d = right->data.function.arg_count;
        Expr* vals_r = NULL;
        if ((int64_t)d < n) {
            /* complements: the null space of Conjugate[N] meets span(N^T) only in 0 */
            Expr* P = eigen_mk1(SYM_Transpose,
                eigen_mk1(SYM_NullSpace, eigen_mk1(SYM_Conjugate, expr_copy(right))));
            Expr* W = eigen_mk1(SYM_NullSpace, eigen_mk1(SYM_Conjugate, expr_copy(left)));
            Expr* mr = eigen_mk2(SYM_Dot, expr_copy(W), eigen_mk2(SYM_Dot, expr_copy(m), expr_copy(P)));
            Expr* ar = eigen_mk2(SYM_Dot, W, eigen_mk2(SYM_Dot, expr_copy(a), P));
            vals_r = eigen_mk1(SYM_Eigenvalues,
                expr_new_function(expr_new_symbol(SYM_List), (Expr*[]){ mr, ar }, 2));
        } else {
            vals_r = expr_new_function(expr_new_symbol(SYM_List), NULL, 0);
        }
        if (eigen_is_list_of(vals_r, (size_t)(n - (int64_t)d))) {
            vals = malloc(sizeof(Expr*) * (size_t)n);
            size_t k = 0;
            for (; k < vals_r->data.function.arg_count; k++)
                vals[k] = expr_copy(vals_r->data.function.args[k]);
            for (; k < (size_t)n; k++) vals[k] = expr_new_symbol(SYM_Indeterminate);
            *out_count = (size_t)n;
        }
        expr_free(vals_r);
    }
    expr_free(right);
    expr_free(left);
    return vals;
}

static Expr** eigen_compute_eigenvalues_full(Expr* m, Expr* a,
                                              int64_t n,
                                              bool cubics_radical,
                                              bool quartics_radical,
                                              bool deflate_singular,
                                              size_t* out_count) {
    *out_count = 0;
    const char* lam = eigen_lambda_name();
    Expr* poly;
    if (a == NULL) {
        Expr** tri = eigen_triangular_values(m, (int)n);
        if (tri) { *out_count = (size_t)n; return tri; }
        /* Ordinary case: Faddeev-Leverrier in O(n^4) matrix multiplications.
         * Far cheaper than Laplace expansion of the polynomial-entry
         * matrix det(m − λI) (which is O(n!)) once n grows past ~8. */
        poly = eigen_char_poly_faddeev(m, lam, (int)n);
        if (!poly) {
            return NULL;
        }
    } else {
        /* Generalised case: still use Laplace expansion of det(m − λa).
         * Acceptable in practice: generalised eigenproblems in the test
         * corpus are small (≤ 3×3). */
        Expr* M = eigen_build_lambda_matrix(m, a, lam, n);
        poly = eigen_compute_det(M, (int)n);
        expr_free(M);
        if (deflate_singular && poly) {
            Expr* z = eigen_mk1(SYM_Expand, expr_copy(poly));
            bool zero = z && z->type == EXPR_INTEGER && z->data.integer == 0;
            expr_free(z);
            if (zero) {
                expr_free(poly);
                return eigen_singular_pencil(m, a, n, out_count);
            }
        }
    }

    Expr* sols = eigen_solve_poly(poly, lam,
                                  cubics_radical, quartics_radical);
    expr_free(poly);
    if (!sols) return NULL;

    size_t val_count = 0;
    Expr** vals = eigen_extract_values(sols, &val_count);
    expr_free(sols);

    /* For generalised eigenvalues, pad short result with Infinity. */
    if ((size_t)n > val_count) {
        Expr** padded = realloc(vals, sizeof(Expr*) * n);
        if (padded) vals = padded;
        else if (!vals) {
            vals = malloc(sizeof(Expr*) * n);
        }
        for (size_t i = val_count; i < (size_t)n; i++) {
            vals[i] = expr_new_symbol(SYM_Infinity);
        }
        val_count = (size_t)n;
    }
    *out_count = val_count;
    return vals;
}

static bool eigensystem_check(Expr* res, const char* head, const char* noun, bool take);

Expr* builtin_eigenvalues(Expr* res) {
    /* The second argument is a count spec (k, -k, UpTo[k]) or an option: a
     * symbol, a Real, UpTo[-1] or a second matrix is not silently ignored. */
    if (res->type != EXPR_FUNCTION || !eigensystem_check(res, "Eigenvalues", "eigenvalues", false))
        return NULL;
    if (linalg_call_has_ndarray(res)) return ndla_eigenvalues(res);
    EigenOpts opts;
    if (!eigen_parse_args(res, &opts)) return NULL;

    Expr *m, *a; int64_t n;
    if (!eigen_extract_matrix_pair(opts.arg0, &m, &a, &n)) return NULL;

    bool inexact = eigen_matrix_is_inexact(m)
                || (a && eigen_matrix_is_inexact(a));

    /* Numerical dispatch: route inexact ordinary eigenproblems through
     * the hand-rolled numerical kernels.  Method selection follows the
     * grammar in mateigen.h:
     *   - "Banded" goes straight to banded_dispatch (Hermitian only).
     *   - "Arnoldi" goes straight to arnoldi_dispatch.
     *   - "FEAST" goes straight to feast_dispatch (Hermitian only,
     *     requires an Interval).
     *   - Automatic + Hermitian + narrow band prefers Banded.
     *   - Automatic + small k (k <= max(20, n/10)) prefers Arnoldi.
     *   - Otherwise (Automatic / "Direct") goes through direct_dispatch.
     * Each dispatcher returns NULL for shapes it doesn't yet support, in
     * which case we fall back through the next preference, ending at
     * the symbolic characteristic-polynomial pipeline. */
    if (inexact) {
        bool try_banded = (opts.method == MATEIGEN_BANDED)
                       || (opts.method == MATEIGEN_AUTOMATIC
                           && banded_automatic_prefers(m, n));
        if (try_banded) {
            Expr* out = banded_dispatch(m, a, n,
                                          MATEIGEN_WANT_VALUES,
                                          opts.k_spec, opts.method_value);
            if (out) return out;
        }
        bool try_arnoldi = (opts.method == MATEIGEN_ARNOLDI)
                        || (opts.method == MATEIGEN_AUTOMATIC
                            && arnoldi_automatic_prefers(opts.k_spec, (size_t)n));
        if (try_arnoldi) {
            Expr* out = arnoldi_dispatch(m, a, n,
                                          MATEIGEN_WANT_VALUES,
                                          opts.k_spec, opts.method_value);
            if (out) return out;
        }
        bool try_feast = (opts.method == MATEIGEN_FEAST)
                      || (opts.method == MATEIGEN_AUTOMATIC
                          && feast_automatic_prefers(m, n, opts.method_value));
        if (try_feast) {
            Expr* out = feast_dispatch(m, a, n,
                                         MATEIGEN_WANT_VALUES,
                                         opts.k_spec, opts.method_value);
            if (out) return out;
        }
        if (opts.method == MATEIGEN_AUTOMATIC
            || opts.method == MATEIGEN_DIRECT
            || opts.method == MATEIGEN_ARNOLDI  /* fall back to Direct on Arnoldi failure */
            || opts.method == MATEIGEN_BANDED   /* fall back to Direct when Banded refuses */
            || opts.method == MATEIGEN_FEAST    /* fall back to Direct when FEAST refuses (e.g. missing Interval) */) {
            Expr* out = direct_dispatch(m, a, n,
                                         MATEIGEN_WANT_VALUES,
                                         opts.k_spec);
            if (out) return out;
        }
    }

    /* Method warnings for the not-yet-implemented kernels.  These
     * always fall back to the symbolic path so the call still
     * produces a result. */
    if (inexact && opts.method_given
        && opts.method != MATEIGEN_AUTOMATIC
        && opts.method != MATEIGEN_DIRECT
        && opts.method != MATEIGEN_ARNOLDI
        && opts.method != MATEIGEN_BANDED
        && opts.method != MATEIGEN_FEAST) {
        eigen_warn_unknown_method(&opts);
    }

    size_t val_count = 0;
    Expr** vals = eigen_compute_eigenvalues_full(m, a, n,
        opts.cubics_radical, opts.quartics_radical, true, &val_count);
    if (!vals || val_count == 0) {
        free(vals);
        return NULL;
    }

    /* For inexact input, chop numerical-noise imaginary parts so real
     * eigenvalues of real matrices appear as real numbers. */
    if (inexact) {
        for (size_t i = 0; i < val_count; i++) {
            Expr* c = eigen_chop(vals[i]);
            expr_free(vals[i]);
            vals[i] = c;
        }
    }

    eigen_sort_by_abs_desc(vals, val_count);

    size_t result_count = val_count;
    Expr** result_vals = eigen_apply_k_spec(vals, val_count, opts.k_spec,
                                             &result_count);
    free(vals);

    Expr* out = expr_new_function(expr_new_symbol(SYM_List),
                                  result_vals, result_count);
    free(result_vals);
    return out;
}

/* ---------------- Eigenvectors ---------------- */

/* Substitute the lambda symbol in `M` with `val`, evaluating each entry.
 * Returns a freshly allocated matrix. */
static Expr* eigen_subst_lambda(Expr* M, const char* lambda_name, Expr* val) {
    /* Use ReplaceAll: M /. lambda_name -> val */
    Expr* rule = expr_new_function(expr_new_symbol(SYM_Rule),
        (Expr*[]){ expr_new_symbol(lambda_name), expr_copy(val) }, 2);
    Expr* replaced = eval_and_free(expr_new_function(
        expr_new_symbol(SYM_ReplaceAll),
        (Expr*[]){ expr_copy(M), rule }, 2));
    return replaced;
}

/* Build the m - λ*a matrix, then substitute λ = `val`.  Returns a numerical
 * (or symbolic-residual) n×n matrix.  Used by the eigenvector routine. */
static Expr* eigen_residual_matrix(Expr* m, Expr* a, Expr* val, int64_t n) {
    /* For ordinary case: just m - val*I, computed directly.
     * For generalised case: m - val*a. */
    const char* lam = eigen_lambda_name();
    Expr* M_lambda = eigen_build_lambda_matrix(m, a, lam, n);
    Expr* M_sub = eigen_subst_lambda(M_lambda, lam, val);
    expr_free(M_lambda);
    /* Try to canonicalise: expand each entry so RowReduce sees them in a
     * normalised form.  Many tests rely on integer-like cancellation here
     * (e.g. (7/2 - 4)*v1 + (1/2)*v3 -> -1/2 v1 + 1/2 v3). */
    return M_sub;
}

/* Build a length-n vector of zeros. */
static Expr* eigen_zero_vector(int64_t n) {
    Expr** v = malloc(sizeof(Expr*) * n);
    for (int64_t i = 0; i < n; i++) v[i] = expr_new_integer(0);
    Expr* out = expr_new_function(expr_new_symbol(SYM_List), v, (size_t)n);
    free(v);
    return out;
}

/* Normalise vector `v` (a List of n elements) by dividing by its Norm.
 * Used by the numerical eigenvector path to emit unit vectors. */
static Expr* eigen_normalize_vector(Expr* v) {
    Expr* norm = eval_and_free(expr_new_function(
        expr_new_symbol(SYM_Norm), (Expr*[]){ expr_copy(v) }, 1));
    /* If Norm is zero or symbolic, skip normalisation. */
    if (is_zero_poly(norm)) { expr_free(norm); return expr_copy(v); }
    Expr* inv = eval_and_free(expr_new_function(
        expr_new_symbol(SYM_Power),
        (Expr*[]){ norm, expr_new_integer(-1) }, 2));
    Expr* scaled = eval_and_free(expr_new_function(
        expr_new_symbol(SYM_Times),
        (Expr*[]){ inv, expr_copy(v) }, 2));
    return scaled;
}

/* The exact eigenvector v of the irrational algebraic eigenvalue `val`, in
 * the normal form of the number field Q(val).  The null-space computation
 * leaves each component a rational expression in val's radicals or Root
 * object -- -2/(-3/2 - Sqrt[33]/2), a nested fraction over a Root -- which is
 * a correct but unnormalised field element.  The normal form:
 *   - val a Root object (degree >= 3, held): each component is a rational
 *     function c(r) of r = val; with q the minimal polynomial of r, it is
 *     reduced to the polynomial N(x) D(x)^-1 mod q of degree < deg q (the
 *     inverse by the extended Euclidean algorithm; q irreducible, so it
 *     exists for every nonzero D), then x -> r, and that field element is
 *     written as its own Root object (RootReduce of the reduced polynomial:
 *     its minimal polynomial and root index), the canonical form of an
 *     algebraic number.  NOT left as the polynomial a0 + a1 r + ... : the
 *     power basis is exact but ill-conditioned in a large root -- {{1,2,3},
 *     {4,5,6},{7,8,10}}^T . same has r = 303.2, a component ~0.67 is a sum of
 *     terms ~900, and its square (SingularValueDecomposition's norm, a
 *     degree-4 polynomial in r) cancels terms ~2e14 to ~3e8, so N of the
 *     exact SVD lost ten digits.  A Root numericalises by root isolation, to
 *     full precision, and a sum of squares of Roots does not cancel;
 *   - val a radical: RootReduce gives the canonical radical form of a
 *     quadratic-field element, a + b Sqrt[d] over the least denominator
 *     ((-3 + Sqrt[33])/6); a component it can only express as a Root (a
 *     nested-radical field) keeps its radical form.
 * The scaling is unchanged (the null space's free component is 1).  Returns a
 * new vector, or a copy of v when no step applies. */
static Expr* eigen_vector_field_normal_form(Expr* v, Expr* val) {
    bool is_root = val->type == EXPR_FUNCTION && val->data.function.head->type == EXPR_SYMBOL &&
                   val->data.function.head->data.symbol.name == SYM_Root;
    Expr* f = is_root
        ? parse_expression(
            "Function[{Eigen`v, Eigen`r}, Module[{x, q, ok = True, out},"
            "  q = MinimalPolynomial[Eigen`r, x];"
            "  out = Map[Function[{Eigen`c}, Module[{t, g},"
            "      t = Together[Eigen`c /. Eigen`r -> x];"
            "      If[!PolynomialQ[Numerator[t], x] || !PolynomialQ[Denominator[t], x] ||"
            "         !FreeQ[t, _Root], ok = False; Eigen`c,"
            "        g = PolynomialExtendedGCD[Denominator[t], q, x];"
            "        If[!FreeQ[g[[1]], x], ok = False; Eigen`c,"
            "          RootReduce[Expand[PolynomialRemainder[Expand[Numerator[t] g[[2, 1]]/g[[1]]], q, x]]"
            "            /. x -> Eigen`r]]]]], Eigen`v];"
            "  If[ok && PolynomialQ[q, x] && Exponent[q, x] >= 2, out, Eigen`v]]]")
        : parse_expression(
            "Function[{Eigen`v}, Map[Function[{Eigen`c},"
            "  Module[{t = RootReduce[Eigen`c]}, If[FreeQ[t, _Root], t, Eigen`c]]], Eigen`v]]");
    if (!f) return expr_copy(v);
    Expr* a[2] = { expr_copy(v), expr_copy(val) };
    Expr* r = eval_and_free(expr_new_function(f, a, is_root ? 2 : 1));
    if (!is_root) expr_free(a[1]);
    if (!r || r->type != EXPR_FUNCTION || r->data.function.arg_count != v->data.function.arg_count) {
        expr_free(r);
        return expr_copy(v);
    }
    return r;
}

/* True for an exact numeric eigenvalue that is not a (Gaussian) rational: the
 * ones whose eigenvectors live in a proper extension of Q. */
static bool eigen_val_is_irrational_algebraic(const Expr* val) {
    if (!val || val->type == EXPR_INTEGER || val->type == EXPR_BIGINT) return false;
    if (val->type != EXPR_FUNCTION) return false;
    const char* h = val->data.function.head->type == EXPR_SYMBOL
                  ? val->data.function.head->data.symbol.name : NULL;
    if (h == SYM_Rational || h == SYM_Complex || h == SYM_DirectedInfinity) return false;
    return expr_is_numeric_quantity(val) && !eigen_matrix_is_inexact((Expr*)val);
}

/* The numerical dispatch shared by Eigenvectors (want = VECTORS) and
 * Eigensystem (want = BOTH): Banded / Arnoldi / FEAST / Direct in the same
 * preference order as builtin_eigenvalues.  NULL when no numerical kernel
 * answered (the caller then takes the symbolic path). */
static Expr* eigen_numeric_dispatch_raw(EigenOpts* o, Expr* m, Expr* a, int64_t n,
                                        MateigenWant want) {
    EigenOpts opts = *o;
    {
        bool try_banded = (opts.method == MATEIGEN_BANDED)
                       || (opts.method == MATEIGEN_AUTOMATIC
                           && banded_automatic_prefers(m, n));
        if (try_banded) {
            Expr* out = banded_dispatch(m, a, n,
                                          want,
                                          opts.k_spec, opts.method_value);
            if (out) return out;
        }
        bool try_arnoldi = (opts.method == MATEIGEN_ARNOLDI)
                        || (opts.method == MATEIGEN_AUTOMATIC
                            && arnoldi_automatic_prefers(opts.k_spec, (size_t)n));
        if (try_arnoldi) {
            Expr* out = arnoldi_dispatch(m, a, n,
                                          want,
                                          opts.k_spec, opts.method_value);
            if (out) return out;
        }
        bool try_feast = (opts.method == MATEIGEN_FEAST)
                      || (opts.method == MATEIGEN_AUTOMATIC
                          && feast_automatic_prefers(m, n, opts.method_value));
        if (try_feast) {
            Expr* out = feast_dispatch(m, a, n,
                                         want,
                                         opts.k_spec, opts.method_value);
            if (out) return out;
        }
        if (opts.method == MATEIGEN_AUTOMATIC
            || opts.method == MATEIGEN_DIRECT
            || opts.method == MATEIGEN_ARNOLDI
            || opts.method == MATEIGEN_BANDED
            || opts.method == MATEIGEN_FEAST) {
            Expr* out = direct_dispatch(m, a, n,
                                         want,
                                         opts.k_spec);
            if (out) return out;
        }
    }
    return NULL;
}

/* Build head[x, y] (or head[x] when y is NULL) and evaluate it. */
static Expr* eigen_call(const char* head, Expr* x, Expr* y) {
    Expr* args[2] = { x, y };
    return eval_and_free(expr_new_function(expr_new_symbol(head), args, y ? 2 : 1));
}

/* Post-process a numeric {vals, vecs} pair, in place, under a user
 * ZeroTest -> f (issue #190): eigenvalues l_j, l_k are equal when
 * f[l_j - l_k] is True (single linkage, so a chain of f-equal values is one
 * eigenvalue), and the vectors of a group of m equal values are a basis of
 * NullSpace[m - l a, ZeroTest -> f] (l the group's first value, a the
 * identity for a standard problem), padded with zero vectors to m, kept
 * vectors first, in the group's slots.  The reference answers
 * Eigenvectors[{{3., 1.}, {-1., 1.}}, ZeroTest -> (Abs[#] < 10^-6 &)] with
 * {{-1., 1.}, {0., 0.}}: the null-space vector, not normalised, which is what
 * this gives.  A value that is alone in its group keeps the kernel's unit
 * vector.  A group whose null space comes back empty (f stricter than the
 * computed residual allows) keeps the kernel's vectors: every eigenvalue has
 * an eigenvector, so a zero row there would be wrong.  The eigenvalues are
 * untouched.  O(n^2) calls of f in the worst case -- the price of a user
 * predicate; the default path never comes here. */
static void eigen_zerotest_fixup(Expr* zt, Expr* m, Expr* a, Expr* vals, Expr* vecs) {
    if (!eigen_is_list_of(vals, (size_t)-1)) return;
    size_t n = vals->data.function.arg_count;
    if (n < 2 || !eigen_is_list_of(vecs, n)) return;
    for (size_t k = 0; k < n; k++)
        if (!eigen_is_list_of(vecs->data.function.args[k], n)) return;

    CommonInexactInfo info = common_scan_inexact(m);
    if (a) {
        CommonInexactInfo ia = common_scan_inexact(a);
        if (ia.has_inexact && (!info.has_inexact || ia.min_bits < info.min_bits)) info = ia;
    }
    long bits = info.min_bits ? info.min_bits : 53;

    size_t* grp = (size_t*)malloc(sizeof(size_t) * n);
    size_t* stk = (size_t*)malloc(sizeof(size_t) * n);
    size_t* cl = (size_t*)malloc(sizeof(size_t) * n);
    if (!grp || !stk || !cl) { free(grp); free(stk); free(cl); return; }
    const size_t NONE = (size_t)-1;
    for (size_t k = 0; k < n; k++) grp[k] = NONE;
    for (size_t s = 0; s < n; s++) {
        if (grp[s] != NONE) continue;
        size_t sp = 0;
        grp[s] = s; stk[sp++] = s;
        while (sp) {
            size_t u = stk[--sp];
            for (size_t w = s + 1; w < n; w++) {
                if (grp[w] != NONE) continue;
                Expr* d = eigen_call(SYM_Subtract, expr_copy(vals->data.function.args[w]),
                                     expr_copy(vals->data.function.args[u]));
                int z = matsol_zt_is_zero(d, zt);
                expr_free(d);
                if (z) { grp[w] = s; stk[sp++] = w; }
            }
        }
    }

    for (size_t s = 0; s < n; s++) {
        if (grp[s] != s) continue;
        size_t mc = 0;
        for (size_t w = s; w < n; w++) if (grp[w] == s) cl[mc++] = w;
        if (mc < 2) continue;
        Expr* lam = vals->data.function.args[s];
        if (!expr_is_numeric_quantity(lam)) continue;     /* Infinity, Indeterminate */
        Expr* b = a ? expr_copy(a)
                    : eigen_call(SYM_IdentityMatrix, expr_new_integer((int64_t)n), NULL);
        Expr* res = eigen_call(SYM_Subtract, expr_copy(m),
                               eigen_call(SYM_Times, expr_copy(lam), b));
        Expr* rule = expr_new_function(expr_new_symbol(SYM_Rule),
                                       (Expr*[]){ expr_new_symbol(SYM_ZeroTest), expr_copy(zt) }, 2);
        Expr* ns = eigen_call(SYM_NullSpace, res, rule);
        size_t nb = 0;
        if (eigen_is_list_of(ns, (size_t)-1)) {
            nb = ns->data.function.arg_count;
            for (size_t k = 0; k < nb; k++)
                if (!eigen_is_list_of(ns->data.function.args[k], n)) { nb = 0; break; }
        }
        if (nb > 0) {
            /* the padding zero in the eigenvalue's own number class: 0. for
             * machine numbers, an accuracy-carrying zero for MPFR (as the
             * arbitrary-precision kernels pad) */
            Expr* zero = eigen_call(SYM_Subtract, eigen_call(SYM_Abs, expr_copy(lam), NULL),
                                    eigen_call(SYM_Abs, expr_copy(lam), NULL));
            for (size_t t = 0; t < mc; t++) {
                Expr* nv;
                if (t < nb) {
                    nv = common_numericalize_result(ns->data.function.args[t], bits);
                } else {
                    Expr** zs = (Expr**)malloc(sizeof(Expr*) * n);
                    for (size_t i = 0; i < n; i++) zs[i] = expr_copy(zero);
                    nv = expr_new_function(expr_new_symbol(SYM_List), zs, n);
                    free(zs);
                }
                expr_free(vecs->data.function.args[cl[t]]);
                vecs->data.function.args[cl[t]] = nv;
            }
            expr_free(zero);
        }
        expr_free(ns);
    }
    free(grp); free(stk); free(cl);
}

/* A List's elements selected by a k-spec (k, -k, UpTo[k]); consumes `list`. */
static Expr* eigen_list_k_spec(Expr* list, Expr* k_spec) {
    if (!k_spec || !eigen_is_list_of(list, (size_t)-1)) return list;
    size_t cnt = list->data.function.arg_count, kept = 0;
    Expr** items = (Expr**)malloc(sizeof(Expr*) * (cnt ? cnt : 1));
    for (size_t k = 0; k < cnt; k++) {
        items[k] = list->data.function.args[k];
        list->data.function.args[k] = NULL;
    }
    expr_free(list);
    Expr** sel = eigen_apply_k_spec(items, cnt, k_spec, &kept);
    free(items);
    Expr* out = expr_new_function(expr_new_symbol(SYM_List), sel, kept);
    free(sel);
    return out;
}

/* eigen_numeric_dispatch_raw plus the defective-matrix fix-up: the kernel is
 * always asked for values AND vectors so the repeated eigenvalues are known,
 * the dependent vectors of an eigenvalue identical (as a machine number) to an
 * earlier one become zero vectors (eigen_zero_dependent_vectors), and the
 * requested part is returned.  Issue #175: Eigenvectors[{{2.,1.},{0.,2.}}] was
 * {{1,0},{-1,~0}} where the reference (and the exact path) give {{1,0},{0,0}};
 * issue #190: computed eigenvalues that differ keep both vectors.  A user
 * ZeroTest -> f decides eigenvalue equality with f (eigen_zerotest_fixup);
 * the kernels then run on the whole spectrum so no group is cut by the
 * k-spec, which is applied afterwards. */
static Expr* eigen_numeric_dispatch(EigenOpts* o, Expr* m, Expr* a, int64_t n,
                                    MateigenWant want) {
    EigenOpts full = *o;
    if (o->zero_test) full.k_spec = NULL;
    Expr* out = eigen_numeric_dispatch_raw(&full, m, a, n, MATEIGEN_WANT_BOTH);
    if (!out) return NULL;
    if (out->type == EXPR_FUNCTION && out->data.function.arg_count == 2) {
        if (o->zero_test) {
            eigen_zerotest_fixup(o->zero_test, m, a, out->data.function.args[0],
                                 out->data.function.args[1]);
            for (int p = 0; p < 2; p++)
                out->data.function.args[p] = eigen_list_k_spec(out->data.function.args[p], o->k_spec);
        } else {
            eigen_zero_dependent_vectors(out->data.function.args[0], out->data.function.args[1]);
        }
        if (want == MATEIGEN_WANT_BOTH) return out;
        if (want == MATEIGEN_WANT_VECTORS) {
            Expr* vecs = out->data.function.args[1];
            out->data.function.args[1] = NULL;
            expr_free(out);
            return vecs;
        }
    }
    return out;
}

/* The symbolic path of Eigenvectors and Eigensystem: eigenvalues from the
 * characteristic polynomial (exactly, after rationalising an inexact matrix),
 * sorted by descending |lambda|, and one null-space computation per distinct
 * value.  Returns the eigenvector List (k-spec applied); when `vals_out` is
 * non-NULL also the eigenvalue List in the SAME order with the same k-spec --
 * both from the one computation (Eigensystem). */
static Expr* eigen_vectors_symbolic(EigenOpts* o, Expr* m, Expr* a, int64_t n,
                                    bool inexact, Expr** vals_out);

Expr* builtin_eigenvectors(Expr* res) {
    /* The second argument is a count spec (k, -k, UpTo[k]) or an option: a
     * symbol, a Real or a second matrix is not silently ignored. */
    if (res->type != EXPR_FUNCTION || !eigensystem_check(res, "Eigenvectors", "eigenvectors", true))
        return NULL;
    if (linalg_call_has_ndarray(res)) return ndla_eigenvectors(res);
    EigenOpts opts;
    if (!eigen_parse_args(res, &opts)) return NULL;

    Expr *m, *a; int64_t n;
    if (!eigen_extract_matrix_pair(opts.arg0, &m, &a, &n)) return NULL;

    bool inexact = eigen_matrix_is_inexact(m)
                || (a && eigen_matrix_is_inexact(a));
    if (inexact) {
        Expr* out = eigen_numeric_dispatch(&opts, m, a, n, MATEIGEN_WANT_VECTORS);
        if (out) return out;
    }
    return eigen_vectors_symbolic(&opts, m, a, n, inexact, NULL);
}

static Expr* eigen_vectors_symbolic(EigenOpts* o, Expr* m, Expr* a, int64_t n,
                                    bool inexact, Expr** vals_out) {
    EigenOpts opts = *o;
    if (vals_out) *vals_out = NULL;
    if (inexact && opts.method_given
        && opts.method != MATEIGEN_AUTOMATIC
        && opts.method != MATEIGEN_DIRECT
        && opts.method != MATEIGEN_ARNOLDI
        && opts.method != MATEIGEN_BANDED
        && opts.method != MATEIGEN_FEAST) {
        eigen_warn_unknown_method(&opts);
    }

    /* Inexact input: rationalise once up front so we can perform the
     * eigenvalue / null-space arithmetic in exact form -- numerical
     * RowReduce on a (m − λI) substituted with inexact λ would zero out
     * the rank-defect we need to discover the eigenvector.  Numericalize
     * + normalise the result at the end. */
    Expr* m_orig = m;
    Expr* a_orig = a;
    long prec_bits = 53;
    Expr* m_rat = NULL;
    Expr* a_rat = NULL;
    if (inexact) {
        CommonInexactInfo info = common_scan_inexact(m);
        if (a) {
            CommonInexactInfo info_a = common_scan_inexact(a);
            if (info_a.has_inexact
                && (!info.has_inexact || info_a.min_bits < info.min_bits)) {
                info = info_a;
            }
        }
        prec_bits = info.min_bits ? info.min_bits : 53;
        m_rat = common_rationalize_input(m, prec_bits);
        if (a) a_rat = common_rationalize_input(a, prec_bits);
        m = m_rat;
        if (a) a = a_rat;
    }

    /* Compute eigenvalues in the same arithmetic form as the matrix. */
    size_t val_count = 0;
    Expr** vals = eigen_compute_eigenvalues_full(m, a, n,
        opts.cubics_radical, opts.quartics_radical, false, &val_count);
    if (!vals || val_count == 0) {
        free(vals);
        if (m_rat) expr_free(m_rat);
        if (a_rat) expr_free(a_rat);
        return NULL;
    }
    eigen_sort_by_abs_desc(vals, val_count);

    /* Collect eigenvectors -- traverse eigenvalues in order, collapsing
     * runs of equal values into a single null-space computation that
     * yields up to `multiplicity` vectors. */
    Expr** vectors = malloc(sizeof(Expr*) * n);
    size_t vc = 0;

    size_t i = 0;
    while (i < val_count && vc < (size_t)n) {
        /* Determine run of equal eigenvalues. */
        size_t j = i + 1;
        while (j < val_count && expr_eq(vals[j], vals[i])) j++;
        int64_t mult = (int64_t)(j - i);

        Expr* val = vals[i];

        /* Special handling: Infinity eigenvalues correspond to the null
         * space of `a` (the generalised pencil's "infinite" branch). */
        bool is_inf = (val->type == EXPR_SYMBOL
                       && val->data.symbol.name == SYM_Infinity);

        Expr* residual = NULL;
        if (is_inf && a) {
            residual = expr_copy(a);
        } else {
            residual = eigen_residual_matrix(m, a, val, n);
        }

        size_t basis_count = 0;
        Expr** basis = eigen_null_space(residual, (int)n, &basis_count);
        expr_free(residual);

        /* No eigenvector at all for this eigenvalue is never a legal
         * answer -- an eigenvalue has one by definition.  It means the
         * RowReduce pivot test could not prove an entry zero (nested
         * radicals from an irreducible cubic / quartic) and reported the
         * residual as full rank.  Recover it exactly over Q[x]/(minpoly)
         * where no such test is needed.  Guarded on basis_count == 0 so a
         * genuinely defective eigenvalue keeps its zero-vector padding,
         * which is what Mathematica emits too. */
        if (basis_count == 0 && !is_inf) {
            free(basis);
            basis = eigen_null_space_algebraic(m, a, val, (int)n,
                                               &basis_count);
        }

        /* Take up to `mult` vectors. */
        size_t take = (basis_count < (size_t)mult) ? basis_count : (size_t)mult;
        for (size_t k = 0; k < take && vc < (size_t)n; k++) {
            Expr* v = basis[k];
            if (inexact) v = eigen_normalize_vector(v);
            else if (eigen_val_is_irrational_algebraic(val))
                v = eigen_vector_field_normal_form(v, val);
            else v = expr_copy(v);
            vectors[vc++] = v;
        }
        /* If null-space gives fewer vectors than multiplicity, the matrix
         * is defective for this eigenvalue: pad the shortfall in-line with
         * zero vectors so the i-th eigenvector still lines up positionally
         * with the i-th eigenvalue. */
        for (size_t k = take; k < (size_t)mult && vc < (size_t)n; k++) {
            vectors[vc++] = eigen_zero_vector(n);
        }
        for (size_t k = 0; k < basis_count; k++) expr_free(basis[k]);
        free(basis);

        i = j;
    }

    /* Pad with zero vectors. */
    while (vc < (size_t)n) {
        vectors[vc++] = eigen_zero_vector(n);
    }

    /* Eigensystem: the eigenvalues in the vectors' order, same k-spec. */
    if (vals_out) {
        Expr** vcopy = (Expr**)malloc(sizeof(Expr*) * (val_count ? val_count : 1));
        for (size_t k = 0; k < val_count; k++) vcopy[k] = expr_copy(vals[k]);
        size_t vk = 0;
        Expr** vsel = eigen_apply_k_spec(vcopy, val_count, opts.k_spec, &vk);
        free(vcopy);
        Expr* vl = expr_new_function(expr_new_symbol(SYM_List), vsel, vk);
        free(vsel);
        if (inexact) {
            Expr* nv = common_numericalize_result(vl, prec_bits);
            expr_free(vl);
            for (size_t k = 0; k < nv->data.function.arg_count; k++) {
                Expr* c = eigen_chop(nv->data.function.args[k]);
                expr_free(nv->data.function.args[k]);
                nv->data.function.args[k] = c;
            }
            vl = nv;
        }
        *vals_out = vl;
    }

    /* Free unused eigenvalues. */
    for (size_t k = 0; k < val_count; k++) expr_free(vals[k]);
    free(vals);

    size_t result_count = vc;
    Expr** result_vecs = eigen_apply_k_spec(vectors, vc, opts.k_spec,
                                             &result_count);
    free(vectors);

    Expr* out = expr_new_function(expr_new_symbol(SYM_List),
                                  result_vecs, result_count);
    free(result_vecs);

    /* Inexact path: numericalize the eigenvectors back to the original
     * precision.  We did all of the null-space and normalisation work in
     * exact (rational) form so the rank-deficient direction was correctly
     * captured.  Free the rationalised matrices we created. */
    if (inexact) {
        Expr* numeric = common_numericalize_result(out, prec_bits);
        expr_free(out);
        out = numeric;
        if (m_rat) expr_free(m_rat);
        if (a_rat) expr_free(a_rat);
    }
    (void)m_orig; (void)a_orig;
    return out;
}

/* ---------------- Eigensystem ---------------- */

/* Eigensystem[m, ...] == {Eigenvalues[m, ...], Eigenvectors[m, ...]}, computed
 * from ONE decomposition: the numerical kernels run once with
 * MATEIGEN_WANT_BOTH (they sort, pair and k-select both parts with the one
 * permutation), and the symbolic path returns the eigenvalues it found the
 * eigenvectors for.  Same argument forms and options as Eigenvalues. */
/* `take`: a count k past the matrix order is ::take (Eigenvectors,
 * Eigensystem); Eigenvalues clamps it to every eigenvalue instead. */
static bool eigensystem_check(Expr* res, const char* head, const char* noun, bool take) {
    size_t argc = res->data.function.arg_count;
    if (argc < 1) return false;
    Expr* m = res->data.function.args[0];
    int64_t dims[64];
    bool pair = m->type == EXPR_FUNCTION && head_is(m, SYM_List)
             && m->data.function.arg_count == 2
             && get_tensor_dims(m, dims) == 3 && dims[1] == dims[2];
    int rank = pair ? 3 : (is_ndarray(m) ? m->data.ndarray.rank : get_tensor_dims(m, dims));
    bool square = pair
        || (is_ndarray(m) ? (rank == 2 && m->data.ndarray.dims[0] == m->data.ndarray.dims[1]
                             && m->data.ndarray.dims[0] > 0)
                          : (rank == 2 && dims[0] == dims[1] && dims[0] > 0));
    if (!square) {
        if (m->type == EXPR_FUNCTION && head_is(m, SYM_List)) {
            char* s = expr_to_string(m);
            mth_message(head, "matsq", "Argument %s at position 1 is not a non-empty square matrix.", s ? s : "?");
            free(s);
        }
        return false;
    }
    int64_t n = pair ? dims[1] : (is_ndarray(m) ? m->data.ndarray.dims[0] : dims[0]);
    if (argc >= 2) {
        Expr* k = res->data.function.args[1];
        bool rule = k->type == EXPR_FUNCTION && (head_is(k, SYM_Rule) || head_is(k, SYM_RuleDelayed));
        if (!rule) {
            bool ok = k->type == EXPR_INTEGER
                   || (head_is(k, SYM_UpTo) && k->data.function.arg_count == 1
                       && k->data.function.args[0]->type == EXPR_INTEGER
                       && k->data.function.args[0]->data.integer >= 0);
            if (!ok) {
                char* s = expr_to_string(res);
                mth_message(head, "seqs", "Sequence specification (+n, -n, {+n}, {-n}, {m, n}, or {m, n, s}) expected at position 2 in %s.", s ? s : "?");
                free(s);
                return false;
            }
            if (take && k->type == EXPR_INTEGER) {
                int64_t kv = k->data.integer, ak = kv < 0 ? -kv : kv;
                if (ak > n) {
                    mth_message(head, "take", "Cannot take %s %lld through %lld out of the total of %lld %s.", noun,
                                (long long)(kv < 0 ? kv : 1), (long long)(kv < 0 ? -1 : kv), (long long)n, noun);
                    return false;
                }
            }
        }
    }
    return true;
}

Expr* builtin_eigensystem(Expr* res) {
    if (res->type != EXPR_FUNCTION || !eigensystem_check(res, "Eigensystem", "eigenvectors and eigenvalues", true)) return NULL;
    if (linalg_call_has_ndarray(res)) return ndla_eigensystem(res);
    EigenOpts opts;
    if (!eigen_parse_args(res, &opts)) return NULL;

    Expr *m, *a; int64_t n;
    if (!eigen_extract_matrix_pair(opts.arg0, &m, &a, &n)) return NULL;

    bool inexact = eigen_matrix_is_inexact(m)
                || (a && eigen_matrix_is_inexact(a));
    if (inexact) {
        Expr* out = eigen_numeric_dispatch(&opts, m, a, n, MATEIGEN_WANT_BOTH);
        if (out) return out;
    }
    Expr* vals = NULL;
    Expr* vecs = eigen_vectors_symbolic(&opts, m, a, n, inexact, &vals);
    if (!vecs || !vals) {
        if (vecs) expr_free(vecs);
        if (vals) expr_free(vals);
        return NULL;
    }
    return expr_new_function(expr_new_symbol(SYM_List), (Expr*[]){ vals, vecs }, 2);
}

void mateigen_init(void) {
    symtab_add_builtin("Eigenvalues", builtin_eigenvalues);
    symtab_get_def("Eigenvalues")->attributes |= ATTR_PROTECTED;
    symtab_add_builtin("Eigenvectors", builtin_eigenvectors);
    symtab_get_def("Eigenvectors")->attributes |= ATTR_PROTECTED;
    symtab_add_builtin("Eigensystem", builtin_eigensystem);
    symtab_get_def("Eigensystem")->attributes |= ATTR_PROTECTED;
    symtab_add_builtin("CharacteristicPolynomial",
                       builtin_characteristicpolynomial);
    symtab_get_def("CharacteristicPolynomial")->attributes |= ATTR_PROTECTED;
}
