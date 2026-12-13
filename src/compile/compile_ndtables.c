/* Mathilda — Compile[]: delegated ND dispatch tables.
 *
 * The heads here already have an NDArray entry point in the interpreter, and
 * each of those takes the WHOLE call and promises a result identical to the
 * equivalent List call.  So the compiled form is that same function, called
 * from the VM — which makes the compiled subset of these heads the interpreted
 * one by construction.  This file holds the three dispatch tables (ND_FNS /
 * ND_REDS / ND_FN2S — single-array structural, array→scalar reductions, and
 * two-array heads), the small adapter thunks that fit each interpreter entry
 * point to the table's `Expr* (*)(Expr*)` shape, and the lookup + static
 * result-type helpers the inference pass and emitter call.  The spec structs
 * and the lookup/result declarations live in compile_internal.h — the VM
 * dereferences a spec through an instruction immediate at run time. */
#include "compile_internal.h"      /* Nd*Spec structs, nd_*_lookup/result decls */
#include "../arithmetic.h"
#include "../ndarray.h"            /* EXPR_NDARRAY, builtin matrix producers */
#include "../ndreduce.h"           /* ndred_* reductions */
#include "../ndstruct.h"           /* ndstruct_* structural heads, ND_MOST/ND_REST */
#include "../list/list_gradient.h" /* list_gradient_ndarray — numerical gradient */
#include "../linalg/ndlinalg.h"    /* ndla_* single/rank-2 linalg */
#include "../linalg/linalg.h"      /* builtin_matrixpower, nd_dot_machine */
#include "../linalg/la_dense.h"    /* la_*_machine: the dense-head kernels */
#include "../list/transpose.h"     /* builtin_conjugate_transpose */
#include "../sort.h"               /* builtin_reverse_sort */
#include "../convolutions.h"       /* builtin_list_convolve / _correlate */
#include "../fourier.h"            /* fourier_compile / inverse_fourier_compile, DCT/DST */
#include "../ndinteger.h"
#include "../patterns.h"            /* builtin_memberq */
#include "../list/setops.h"         /* IntersectingQ / DuplicateFreeQ */          /* ndint_powermod */
#include "../sym_names.h"
#include <string.h>
#include <stddef.h>
#include <math.h>     /* INFINITY / NAN — the V_NORM p encoding */

/* ---- delegated structural heads -------------------------------------------
 *
 * These already have an NDArray entry point in the interpreter, and each of
 * those takes the WHOLE call and promises a result identical to the equivalent
 * List call (src/ndstruct.h:14, src/ndreduce.h:20).  So the compiled form is
 * that same function, called from the VM — which makes the compiled subset of
 * these heads the interpreted one by construction, exactly as A_PART does for
 * the general Part specs.  The win is not the operation (it was already a fast
 * buffer walk) but that a body CONTAINING one no longer bails wholesale.
 *
 * `rank_rule`: 0 = same rank as the operand, 1 = rank 1 (Flatten), 2 = rank 2
 * in and out (Transpose), 3 = rank 2 in -> rank 1 out (Diagonal: matrix ->
 * vector), 4 = rank 1 in and out (Normalize), 5 = rank 1 in -> rank 2 out
 * (the matrix producers DiagonalMatrix / HankelMatrix / ToeplitzMatrix /
 * VandermondeMatrix — COMPILE_MISSING.md §5).  Each entry preserves the element
 * type, restricted to the `elems` gate below (0 = any), unless `int_result`
 * forces CT_INT (Ordering: a permutation is integer for any input dtype) or
 * `complex_result` forces CT_COMPLEX (Fourier: real in, complex out); see
 * nd_fn_result below. */

/* ndstruct_rotate / _head_tail / _take_extreme take a second C-level argument
 * that selects the direction, so each spelling needs its own one-line adapter
 * to fit the table's `Expr* (*)(Expr*)` shape. */
static Expr* nd_rotate_left(Expr* r)  { return ndstruct_rotate(r, true); }
static Expr* nd_rotate_right(Expr* r) { return ndstruct_rotate(r, false); }
static Expr* nd_most(Expr* r)         { return ndstruct_head_tail(r, ND_MOST); }
static Expr* nd_rest(Expr* r)         { return ndstruct_head_tail(r, ND_REST); }
static Expr* nd_take_largest(Expr* r) { return ndstruct_take_extreme(r, true); }
static Expr* nd_take_smallest(Expr* r){ return ndstruct_take_extreme(r, false); }

/* COMPILE_MISSING.md §2/§3 adapters.  Two shapes need one:
 *   - a DIRECT-args entry point (ndla_pseudoinverse_direct / _leastsquares_direct
 *     take the extracted matrix + Tolerance values, not the call);
 *   - a call-shaped entry point that PRINTS a diagnostic or runs an expensive
 *     delist-and-reeval on a structural mismatch its fast path cannot use.  A
 *     cheap dimension check declines (NULL) BEFORE the noisy path, so a compiled
 *     degrade stays silent — the interpreter fallback then reports it once.
 * Each fits the table's `Expr* (*)(Expr*)` shape, BORROWS the call (the VM frees
 * it) and returns a freshly-owned result or NULL/non-NDArray to decline. */
static bool nd_square_matrix(const Expr* a) {
    return a && a->type == EXPR_NDARRAY && a->data.ndarray.rank == 2
        && a->data.ndarray.dims[0] == a->data.ndarray.dims[1];
}
static bool nd_rank2(const Expr* a) {
    return a && a->type == EXPR_NDARRAY && a->data.ndarray.rank == 2;
}
static bool nd_vec3(const Expr* a) {
    return a && a->type == EXPR_NDARRAY && a->data.ndarray.rank == 1
        && a->data.ndarray.dims[0] == 3;
}
/* §2 single-array */
static Expr* nd_inverse(Expr* call) {          /* non-square declines silently */
    if (call->data.function.arg_count != 1
        || !nd_square_matrix(call->data.function.args[0])) return NULL;
    return ndla_inverse(call);
}
/* A delegate whose answer's element type can depend on the DATA (the
 * principal log or power of a real matrix with a negative eigenvalue is
 * complex) declines when the answer does not have the operand's dtype, since
 * A_NDFN promised the operand's element type: the interpreter then answers. */
static Expr* nd_same_dtype(Expr* r, const Expr* operand) {
    if (r && r->type == EXPR_NDARRAY
        && ndt_is_complex(r->data.ndarray.dtype) != ndt_is_complex(operand->data.ndarray.dtype)) {
        expr_free(r);
        return NULL;
    }
    return r;
}
static Expr* nd_matrixpower(Expr* call) {      /* MatrixPower[m, e]: m square */
    if (call->data.function.arg_count != 2
        || !nd_square_matrix(call->data.function.args[0])) return NULL;
    return nd_same_dtype(builtin_matrixpower(call), call->data.function.args[0]);
}
static Expr* nd_matrixexp(Expr* call) {        /* MatrixExp[m]: real -> real always */
    if (call->data.function.arg_count != 1
        || !nd_square_matrix(call->data.function.args[0])) return NULL;
    return ndla_matrixexp(call);
}
static Expr* nd_matrixlog(Expr* call) {        /* MatrixLog[m]: real may go complex */
    if (call->data.function.arg_count != 1
        || !nd_square_matrix(call->data.function.args[0])) return NULL;
    return nd_same_dtype(ndla_matrixlog(call), call->data.function.args[0]);
}
static Expr* nd_matrixexp2(Expr* call) {       /* MatrixExp[m, v]: the action on v */
    if (call->data.function.arg_count != 2) return NULL;
    const Expr* a = call->data.function.args[0];
    const Expr* v = call->data.function.args[1];
    if (!nd_square_matrix(a) || !v || v->type != EXPR_NDARRAY || v->data.ndarray.rank != 1
        || v->data.ndarray.dims[0] != a->data.ndarray.dims[0]) return NULL;
    return ndla_matrixexp(call);
}
static Expr* nd_cholesky(Expr* call) {        /* silent machine kernel */
    if (call->data.function.arg_count != 1) return NULL;
    return la_cholesky_machine(call->data.function.args[0]);
}
static Expr* nd_singularvaluelist(Expr* call) {  /* silent machine kernel */
    if (call->data.function.arg_count != 1) return NULL;
    return la_singularvaluelist_machine(call->data.function.args[0]);
}
static Expr* nd_minors(Expr* call) {          /* Minors[m]: machine kernel */
    if (call->data.function.arg_count != 1) return NULL;
    return la_minors_machine(call->data.function.args[0]);
}
static Expr* nd_adjugate(Expr* call) {        /* Adjugate[m]: SVD kernel   */
    if (call->data.function.arg_count != 1) return NULL;
    return la_adjugate_machine(call->data.function.args[0]);
}
static Expr* nd_orthogonalize(Expr* call) {   /* default inner product */
    if (call->data.function.arg_count != 1) return NULL;
    return la_orthogonalize_machine(call->data.function.args[0]);
}
static Expr* nd_hessenberg(Expr* call) {      /* {p, h} stacked 2 x n x n */
    if (call->data.function.arg_count != 1) return NULL;
    return la_hessenberg_machine(call->data.function.args[0]);
}
static Expr* nd_pseudoinverse(Expr* call) {    /* direct-args, real float64 only */
    if (call->data.function.arg_count != 1) return NULL;
    const Expr* a = call->data.function.args[0];
    if (!nd_rank2(a)) return NULL;
    return ndla_pseudoinverse_direct(a, true, 0.0);
}
/* §3 two-array */
static Expr* nd_dot2(Expr* call) {             /* BLAS-first; scalar or matrix out */
    if (call->data.function.arg_count != 2) return NULL;
    return nd_dot_machine(call->data.function.args[0], call->data.function.args[1]);
}
static Expr* nd_linearsolve(Expr* call) {      /* non-conformable declines silently */
    if (call->data.function.arg_count != 2) return NULL;
    const Expr* a = call->data.function.args[0];
    const Expr* b = call->data.function.args[1];
    if (!nd_rank2(a) || !b || b->type != EXPR_NDARRAY
        || b->data.ndarray.dims[0] != a->data.ndarray.dims[0]) return NULL;
    return ndla_linearsolve(call);
}
static Expr* nd_cross(Expr* call) {            /* two length-3 vectors */
    if (call->data.function.arg_count != 2
        || !nd_vec3(call->data.function.args[0])
        || !nd_vec3(call->data.function.args[1])) return NULL;
    return ndla_cross(call);
}
static Expr* nd_leastsquares(Expr* call) {     /* direct-args, real float64 only */
    if (call->data.function.arg_count != 2) return NULL;
    const Expr* a = call->data.function.args[0];
    const Expr* b = call->data.function.args[1];
    if (!nd_rank2(a) || !b || b->type != EXPR_NDARRAY) return NULL;
    return ndla_leastsquares_direct(a, b, true, 0.0);
}

static const NdFnSpec ND_FNS[] = {
    /* PowerMod[v, e, m] (v an int64 array, e and m Integers): the interpreter's
     * own buffer path, so the two agree element for element. It declines (NULL
     * -> the VM aborts to the interpreter) for a negative exponent, a
     * non-positive modulus or one past its no-overflow bound. */
    { "PowerMod",   ndint_powermod,     2, 0, false, NDF_INT, false, false, false },
    { "Reverse",    ndstruct_reverse,   0, 0, false, 0, false, false, false },
    { "Sort",       ndstruct_sort,      0, 0, false, 0, false, false, false },   /* 1-arg only: a comparator is a
                                                   * function value the ND path
                                                   * cannot call back into */
    { "Ordering",   ndstruct_ordering,  0, 0, true, 0, false, false, false },  /* argsort -> int64 positions;
                                                   * int_result forces the CT_INT
                                                   * element type (a permutation is
                                                   * integer for any input dtype) */
    { "Accumulate", ndred_accumulate,   0, 0, false, 0, false, false, false },
    { "Flatten",    ndstruct_flatten,   0, 1, false, 0, false, false, false },
    { "Transpose",  ndstruct_transpose, 0, 2, false, 0, false, false, false },
    /* Diagonal[m] and Diagonal[m, k]: a rank-2 buffer to its k-th diagonal (a
     * rank-1 vector).  Two rows for the two arities nd_fn_lookup keys on
     * (na == 1 + nextra); the optional k is the trailing integer argument. */
    { "Diagonal",   ndstruct_diagonal,  0, 3, false, 0, false, false, false },
    { "Diagonal",   ndstruct_diagonal,  1, 3, false, 0, false, false, false },
    { "Take",       ndstruct_take,      1, 0, false, 0, false, false, false },
    { "Drop",       ndstruct_drop,      1, 0, false, 0, false, false, false },
    /* Added 2026-08-02 by the sixth sweep (tools/compile_coverage.py).  Each
     * already had a buffer path in the interpreter and no lowering here, which
     * is the contradiction that audit exists to find: a head fast at the REPL
     * and slow inside the Compile[] meant to speed it up — and, because the
     * subset is a cliff, dragging every other head in the body down with it.
     *
     * All seven answer with an array of the SAME rank and element type, so
     * rank_rule 0 covers them.  Where a head is exact-only over integers
     * (Ratios of an integer vector is a list of Rationals) its ND entry point
     * already declines by handing back a nested List, which the VM reads as
     * "not an NDArray" and aborts to the interpreter — the same faithful
     * degrade the existing seven rely on. */
    { "Differences",   ndstruct_differences, 0, 0, false, 0, false, false, false },
    /* ListGradient[v] (default centered, unit spacing) on a rank-1 real array
     * gives a same-shape real array; NDF_REAL keeps integer/complex bodies out
     * (the answer there is Rational/exact and declines to the interpreter). The
     * spacing/option forms and rank>=2 return a List and bail safely. */
    { "ListGradient",  list_gradient_ndarray, 0, 0, false, NDF_REAL, false, false, false },
    { "Ratios",        ndstruct_ratios,      0, 0, false, 0, false, false, false },
    { "Most",          nd_most,              0, 0, false, 0, false, false, false },
    { "Rest",          nd_rest,              0, 0, false, 0, false, false, false },
    { "Clip",          ndstruct_clip,        0, 0, false, 0, false, false, false },
    { "RotateLeft",    nd_rotate_left,       1, 0, false, 0, false, false, false },
    { "RotateRight",   nd_rotate_right,      1, 0, false, 0, false, false, false },
    { "MovingAverage", ndred_moving_average, 1, 0, false, 0, false, false, false },
    { "MovingMedian",  ndred_moving_median,  1, 0, false, 0, false, false, false },
    { "TakeLargest",   nd_take_largest,      1, 0, false, 0, false, false, false },
    { "TakeSmallest",  nd_take_smallest,     1, 0, false, 0, false, false, false },
    /* COMPILE_MISSING.md §2: single array -> array linalg heads, each delegating
     * to its interpreter entry point (an adapter where that entry takes direct
     * args or prints on a structural mismatch — see the adapter block above).
     * `elems` bars an operand dtype the fast path would CONVERT: Inverse /
     * Normalize / MatrixPower / PseudoInverse of an int operand are exact
     * Rationals/reals no int slot holds, so real (+complex where supported)
     * only; ReverseSort's buffer path declines complex (int+real); Conjugate-
     * Transpose preserves any dtype.  rank_rule 4 = require rank 1 -> rank 1. */
    { "Inverse",            nd_inverse,                   0, 2, false, NDF_REAL | NDF_CPLX, false, false, false },
    { "Normalize",          ndla_normalize,               0, 4, false, NDF_REAL | NDF_CPLX, false, false, false },
    { "MatrixPower",        nd_matrixpower,               1, 2, false, NDF_REAL | NDF_CPLX, false, false, false },
    /* MatrixPower[m, e] with a REAL e (the principal power, matfunc.c): the
     * second row (extra_real) takes a Real register as the trailing argument;
     * the emitter picks the row by the argument's type.  A real power of a real
     * matrix with a negative eigenvalue is complex, so nd_matrixpower declines a
     * dtype change. */
    { "MatrixPower",        nd_matrixpower,               1, 2, false, NDF_REAL | NDF_CPLX, false, false, true },
    /* MatrixExp[m] / MatrixLog[m] (src/linalg/matfunc.c): rank 2 in and out.
     * exp of a real matrix is real; MatrixLog's adapter declines when a real
     * matrix's logarithm is complex (a negative eigenvalue). */
    { "MatrixExp",          nd_matrixexp,                 0, 2, false, NDF_REAL | NDF_CPLX, false, false, false },
    { "MatrixLog",          nd_matrixlog,                 0, 2, false, NDF_REAL | NDF_CPLX, false, false, false },
    { "ReverseSort",        builtin_reverse_sort,         0, 0, false, NDF_INT | NDF_REAL, false, false, false },
    { "ConjugateTranspose", builtin_conjugate_transpose,  0, 2, false, NDF_INT | NDF_REAL | NDF_CPLX, false, false, false },
    { "PseudoInverse",      nd_pseudoinverse,             0, 2, false, NDF_REAL, false, false, false },
    /* CholeskyDecomposition: the interpreter's own machine kernel (dpotrf /
     * zpotrf), silent on a non-Hermitian or non-positive-definite operand so
     * the interpreter fallback reports it once.  An int operand's factor is
     * exact (Sqrt), so real/complex only. */
    { "CholeskyDecomposition", nd_cholesky,               0, 2, false, NDF_REAL | NDF_CPLX, false, false, false },
    /* SingularValueList[m]: rank 2 -> rank 1 (rule 3), a REAL vector for a real
     * or complex operand (real_result); the machine gesdd('N') kernel the
     * interpreter uses.  A matrix whose every value falls under the tolerance
     * would answer {} -- declined, the interpreter answers it. */
    { "SingularValueList",  nd_singularvaluelist,         0, 3, false, NDF_REAL | NDF_CPLX, false, true, false },
    /* Minors[m] (the (n-1)-minors, a C(r,n-1) x C(c,n-1) matrix) and
     * Adjugate[m]: rank 2 -> rank 2, the interpreter's own machine kernels.
     * An int operand's minors/adjugate are exact Integers no float slot should
     * promise, so real/complex only.  Minors[m, k] / Minors[m, k, f] are not
     * lowered (the table keys on arity; k and f fall to the interpreter). */
    { "Minors",             nd_minors,                    0, 2, false, NDF_REAL | NDF_CPLX, false, false, false },
    { "Adjugate",           nd_adjugate,                  0, 2, false, NDF_REAL | NDF_CPLX, false, false, false },
    /* Orthogonalize[m] (rows = vectors, default inner product, Automatic
     * method): rank 2 -> rank 2, the interpreter's machine kernel.  An int
     * operand orthonormalises to radicals, so real/complex only; a user
     * inner product or options run in the interpreter. */
    { "Orthogonalize",      nd_orthogonalize,             0, 2, false, NDF_REAL | NDF_CPLX, false, false, false },
    /* HessenbergDecomposition[m] -> {p, h}: two n x n factors of one element
     * type, which IS a rank-3 2 x n x n machine array -- rank_rule 6 (rank 2
     * -> rank 3).  The delegate stacks the interpreter's own gehrd/orghr
     * factors, so Compile[...][m] == HessenbergDecomposition[m] element for
     * element; Pivoting (a third factor) is not lowered. */
    { "HessenbergDecomposition", nd_hessenberg,           0, 6, false, NDF_REAL | NDF_CPLX, false, false, false },
    /* COMPILE_MISSING.md §4: the transforms.  Fourier / InverseFourier are
     * real-in complex-out — the ONLY heads that need complex_result (their
     * fourier_compile wrapper always builds NDT_COMPLEX64 so the buffer matches
     * the CT_COMPLEX promise; the interpreter's data-dependent real-collapse is
     * not statically typeable).  rank_rule 0 preserves rank, so 1-D and n-D FFT
     * both lower.  FourierDCT / FourierDST are real->real (deterministically for
     * a real operand), so they delegate straight to their builtins and are gated
     * NDF_REAL — an int operand would mis-promise CT_INT for a real buffer, a
     * complex operand would break the real result promise. */
    { "Fourier",            fourier_compile,          0, 0, false, NDF_INT | NDF_REAL | NDF_CPLX, true, false, false },
    { "InverseFourier",     inverse_fourier_compile,  0, 0, false, NDF_INT | NDF_REAL | NDF_CPLX, true, false, false },
    { "FourierDCT",         builtin_fourier_dct,      0, 0, false, NDF_REAL, false, false, false },
    { "FourierDST",         builtin_fourier_dst,      0, 0, false, NDF_REAL, false, false, false },
    /* COMPILE_MISSING.md §5: the matrix producers.  rank_rule 5 = rank 1 -> rank
     * 2; the delegate rebuilds H[ndarray] and the interpreter builtin returns a
     * packed rank-2 NDArray (DiagonalMatrix fills its buffer directly; Hankel /
     * Toeplitz / Vandermonde now do too — see their ndbuild_open branch).  This
     * needs no producing opcode: A_NDFN already stores whatever NDArray the
     * delegate returns, so the runtime shape is the delegate's; only the STATIC
     * rank+element rule lives here.  Gated NDF_INT|NDF_REAL: a complex operand
     * keeps the interpreter's exact delist path.  Single-vector form only (what
     * the coverage probe H[v] tests); the two-vector Hankel/Toeplitz[c, r] form
     * is a rank-1 x rank-1 -> rank-2 A_NDFN2 lowering, not done here. */
    { "DiagonalMatrix",     builtin_diagonalmatrix,    0, 5, false, NDF_INT | NDF_REAL, false, false, false },
    { "HankelMatrix",       builtin_hankelmatrix,      0, 5, false, NDF_INT | NDF_REAL, false, false, false },
    { "ToeplitzMatrix",     builtin_toeplitzmatrix,    0, 5, false, NDF_INT | NDF_REAL, false, false, false },
    { "VandermondeMatrix",  builtin_vandermondematrix, 0, 5, false, NDF_INT | NDF_REAL, false, false, false },
    /* Covariance[a] / Correlation[a]: the one-argument auto form, a rank-2 real
     * matrix to its p x p (co)variance matrix (rank_rule 2 = rank 2 in and out;
     * the n x p -> p x p dim change is fine, the register tracks only rank).  The
     * two-argument forms are the R2_DOT rows in ND_FN2S below.  NDF_REAL only: an
     * integer matrix's covariance is a matrix of Rationals no float slot holds, so
     * it declines to the interpreter's exact path (nd_covariance delists). */
    { "Covariance",         nd_covariance,             0, 2, false, NDF_REAL, false, false, false },
    { "Correlation",        nd_correlation,            0, 2, false, NDF_REAL, false, false, false },
    /* Upper/LowerTriangularize[m] and [m, k]: a rank-2 buffer to a rank-2
     * buffer of the same dtype (the kept run of each row copied, the rest
     * zero bits: 0, 0. or 0. + 0. I), so any element type keeps its type. */
    { "UpperTriangularize", builtin_uppertriangularize, 0, 2, false, 0, false, false, false },
    { "UpperTriangularize", builtin_uppertriangularize, 1, 2, false, 0, false, false, false },
    { "LowerTriangularize", builtin_lowertriangularize, 0, 2, false, 0, false, false, false },
    { "LowerTriangularize", builtin_lowertriangularize, 1, 2, false, 0, false, false, false },
};

/* ---- delegated array -> scalar reductions ---------------------------------
 *
 * The counterpart of ND_FNS for the heads that collapse an array to one
 * number.  Same contract and the same reason: each entry point takes the whole
 * call and promises the List call's answer, so the compiled subset is the
 * interpreted one and the ROUNDING is identical too — a compiled Mean that
 * summed in its own order would disagree with the interpreter in the last bits
 * for no benefit.
 *
 * Real element type only.  Mean, Variance, StandardDeviation, RootMeanSquare
 * and Median of an exact-integer vector are Rationals (Mean[{1, 2}] is 3/2,
 * Variance[Range[10]] is 55/6) and no machine slot holds one; the interpreter
 * is right to answer exactly, so the compiler declines rather than silently
 * rounding.  Max and Min are the exceptions — they SELECT an element, so an
 * integer vector gives an Integer — and carry int_ok to say so. */

static const NdRedSpec ND_REDS[] = {
    { "Mean",              ndred_mean,      false, 1, false, 0, false },
    { "Median",            ndred_median,    false, 1, false, 0, false },
    { "Variance",          ndred_variance,  false, 1, false, 0, false },
    /* Standardized central moments (real vector -> Real scalar; an int vector's
     * value is a radical, so it declines to the interpreter, like Variance). */
    { "Skewness",          ndred_skewness,  false, 1, false, 0, false },
    { "Kurtosis",          ndred_kurtosis,  false, 1, false, 0, false },
    { "StandardDeviation", ndred_std,       false, 1, false, 0, false },
    { "RootMeanSquare",    ndred_rms,       false, 1, false, 0, false },
    { "Max",               ndred_max,       true,  1, false, 0, false },
    { "Min",               ndred_min,       true,  1, false, 0, false },
    /* Order statistics with a trailing rank (nextra 1): RankedMin[v, n] /
     * RankedMax[v, n] SELECT an element, so an int vector yields an Integer
     * (int_ok), like Max/Min.  The sign of n is a runtime register value, so it
     * does not affect the static result type. */
    { "RankedMin",         ndred_ranked_min, true, 1, false, 1, false },
    { "RankedMax",         ndred_ranked_max, true, 1, false, 1, false },
    /* Moment[v, r] (raw (1/n)Sum[x^r]) and CentralMoment[v, r] (moment about the
     * mean): the same array+trailing-int shape as Ranked* (nextra 1). A real
     * vector answers a Real; an int vector's exact answer is a Rational no machine
     * slot holds, so both decline (int_ok false) and the interpreter answers
     * exactly, exactly like Variance/Mean. */
    { "Moment",            ndred_moment,         false, 1, false, 1, false },
    { "CentralMoment",     ndred_central_moment, false, 1, false, 1, false },
    /* Linalg rank-2 -> scalar reductions (COMPILE_MISSING.md §1), each delegating
     * to its ndla_* interpreter entry point (src/linalg/ndlinalg.h).  Real operand
     * only: an exact-integer Tr / Det / Norm is an exact number no machine slot
     * holds, so int (and complex) operands decline to the interpreter, which is
     * right to answer exactly.  A real matrix already routes through these same
     * ndla_* functions in the interpreter (all four are on pack.c's AWARE list),
     * so the compiled answer is identical by construction.  MatrixRank answers an
     * Integer for a real matrix (int_result).  Norm accepts rank 1 or 2 (rank 0). */
    { "Tr",                ndla_tr,         false, 2, false, 0, false },
    { "Det",               ndla_det,        false, 2, false, 0, false },
    /* Permanent: the same machine kernel as the interpreter (permanent.c). */
    { "Permanent",         ndla_permanent,  false, 2, false, 0, false },
    { "Norm",              ndla_norm,       false, 0, false, 0, false },
    { "MatrixRank",        ndla_matrixrank, false, 2, true , 0, false },
    /* Signature[v]: the sign of v's sorting permutation, an Integer for an int
     * or real vector alike (int_ok + int_result).  ndred_signature is the same
     * function the interpreter dispatches a packed/NDArray vector to. */
    { "Signature",         ndred_signature, true,  1, true , 0, false },
    /* DuplicateFreeQ[v]: a predicate (bool_result), delegated to the builtin
     * itself -- it answers an int64 buffer on the machine words and delists any
     * other operand, so it always returns True/False. */
    { "DuplicateFreeQ",    builtin_duplicatefreeq, true, 1, false, 0, true },
    /* MemberQ[v, k] with an Integer k (nextra 1): a predicate delegated to the
     * builtin, which scans the buffer's machine words (src/patterns.c) -- an
     * int64 element equal to k matches, a Real element never does. */
    { "MemberQ",           builtin_memberq,        true, 1, false, 1, true },
};

/* Name accessors for the disassembler; see compile_internal.h. */
const char* nd_fn_head_name(const void* imm) {
    return imm ? ((const NdFnSpec*)imm)->head : NULL;
}
const char* nd_red_head_name(const void* imm) {
    return imm ? ((const NdRedSpec*)imm)->head : NULL;
}

const NdRedSpec* nd_red_lookup(const char* h, size_t na) {
    /* na == 1 + nextra: the plain reductions take just the array (Max[x, y] is
     * the scalar opcode, not this); RankedMin/Max take the array plus one int. */
    for (size_t i = 0; i < sizeof ND_REDS / sizeof ND_REDS[0]; i++)
        if (strcmp(h, ND_REDS[i].head) == 0 && na == 1u + (size_t)ND_REDS[i].nextra)
            return &ND_REDS[i];
    return NULL;
}

/* Scalar result type of a delegated reduction over an operand of type `ta`,
 * or CT_ERR.  The required rank is per-entry (`s->rank`): the statistics
 * reductions are rank 1 only — at rank 2 the interpreter's Mean is a VECTOR of
 * column means, not a number, and the two must not disagree — while the linalg
 * reductions (Tr / Det / MatrixRank) are rank 2 and Norm is either (rank 0). */
CompileType nd_red_result(const NdRedSpec* s, CompileType ta) {
    if (!CT_IS_ARRAY(ta)) return CT_ERR;
    int rk = CT_RANK(ta);
    if (s->rank == 0) { if (rk != 1 && rk != 2) return CT_ERR; }  /* Norm: 1 or 2 */
    else if (rk != s->rank) return CT_ERR;
    CompileType el = CT_ELEM(ta);
    if (s->bool_result) return (el == CT_REAL || el == CT_INT) ? CT_BOOL : CT_ERR;
    /* MatrixRank: real -> Integer; Signature (int_ok too): real or int -> Integer. */
    if (s->int_result)
        return (el == CT_REAL || (el == CT_INT && s->int_ok)) ? CT_INT : CT_ERR;
    if (el == CT_REAL) return CT_REAL;
    if (el == CT_INT)  return s->int_ok ? CT_INT : CT_ERR;
    return CT_ERR;                       /* complex: no ND reduction promises it */
}

/* Norm[array, p]: is the two-arg form with this compile-time literal p, over an
 * operand of type `ta`, one that ndla_norm answers as a machine Real?  If so
 * return true and set *imm_r to the V_NORM encoding of p (opcode doc: +Inf for
 * Infinity, NaN for "Frobenius", else the positive value).  The validity mirrors
 * ndla_norm/ndla_matrix_norm_direct exactly (src/linalg/ndlinalg.c):
 *   - rank 1 (vector): any positive Integer/Real p, or Infinity.
 *   - rank 2 (matrix): p in {1, 2, Infinity, "Frobenius"} (an Integer, since the
 *     LAPACK path keys on Integer 1/2; a Real or other integer declines).
 * Real operand only — an exact-integer or complex Norm is not a machine real, so
 * it declines to the interpreter, exactly as the bare Norm[array] reduction does. */
bool nd_norm2_encode(const Expr* p, CompileType ta, double* imm_r) {
    if (!CT_IS_ARRAY(ta) || CT_ELEM(ta) != CT_REAL) return false;
    int rank = CT_RANK(ta);
    if (rank != 1 && rank != 2) return false;
    if (!p) return false;
    if (p->type == EXPR_SYMBOL && p->data.symbol.name
        && p->data.symbol.name == SYM_Infinity) { *imm_r = INFINITY; return true; }
    if (p->type == EXPR_STRING && p->data.string
        && strcmp(p->data.string, "Frobenius") == 0) {
        if (rank != 2) return false;                    /* ndla rank-1 rejects a string p */
        *imm_r = NAN; return true;
    }
    if (p->type == EXPR_INTEGER && p->data.integer > 0) {
        if (rank == 2 && p->data.integer != 1 && p->data.integer != 2) return false;
        *imm_r = (double)p->data.integer; return true;
    }
    if (p->type == EXPR_REAL && p->data.real > 0.0) {
        if (rank == 2) return false;                    /* ndla matrix norm: Integer p only */
        *imm_r = p->data.real; return true;
    }
    return false;
}

const NdFnSpec* nd_fn_lookup(const char* h, size_t na) {
    for (size_t i = 0; i < sizeof ND_FNS / sizeof ND_FNS[0]; i++)
        if (strcmp(h, ND_FNS[i].head) == 0 && na == 1u + (size_t)ND_FNS[i].nextra
            && !ND_FNS[i].extra_real)
            return &ND_FNS[i];
    return NULL;
}

/* The real-trailing-argument row of a head (NdFnSpec.extra_real), or NULL. */
const NdFnSpec* nd_fn_lookup_real(const char* h, size_t na) {
    for (size_t i = 0; i < sizeof ND_FNS / sizeof ND_FNS[0]; i++)
        if (strcmp(h, ND_FNS[i].head) == 0 && na == 1u + (size_t)ND_FNS[i].nextra
            && ND_FNS[i].extra_real)
            return &ND_FNS[i];
    return NULL;
}

/* Result type of a delegated head over an operand of type `ta`, or CT_ERR.
 * `elems` (when non-zero) gates the operand's element type — a head is declined
 * for a dtype its fast path would convert, since A_NDFN cannot check the result
 * dtype against the promise.  `int_result` forces CT_INT (Ordering returns an
 * int64 permutation whatever the input dtype); complex_result forces CT_COMPLEX
 * (Fourier: real in, complex out); otherwise the operand's element type is
 * preserved.  rank_rule: 0 = same rank, 1 = rank 1, 2 = rank 2 in/out,
 * 3 = rank 2 -> rank 1 (Diagonal), 4 = rank 1 in/out (Normalize),
 * 5 = rank 1 -> rank 2 (matrix producers), 6 = rank 2 -> rank 3 (a pair of
 * same-shape factors stacked, HessenbergDecomposition's {p, h}). */
CompileType nd_fn_result(const NdFnSpec* s, CompileType ta) {
    if (!CT_IS_ARRAY(ta)) return CT_ERR;
    if (s->elems && !((s->elems >> (unsigned)CT_ELEM(ta)) & 1u)) return CT_ERR;  /* operand gate */
    int rank = CT_RANK(ta);
    CompileType elem = s->complex_result ? CT_COMPLEX
                     : s->real_result    ? CT_REAL
                     : s->int_result     ? CT_INT
                     : CT_ELEM(ta);
    if (s->rank_rule == 1) return CT_ARRAY(elem, 1);
    if (s->rank_rule == 2) return rank == 2 ? CT_ARRAY(elem, 2) : CT_ERR;
    if (s->rank_rule == 3) return rank == 2 ? CT_ARRAY(elem, 1) : CT_ERR;  /* Diagonal */
    if (s->rank_rule == 4) return rank == 1 ? CT_ARRAY(elem, 1) : CT_ERR;  /* Normalize */
    if (s->rank_rule == 5) return rank == 1 ? CT_ARRAY(elem, 2) : CT_ERR;  /* matrix producers */
    if (s->rank_rule == 6) return rank == 2 ? CT_ARRAY(elem, 3) : CT_ERR;  /* factor pairs {p, h} */
    return CT_ARRAY(elem, rank);
}

/* ---- delegated TWO-array heads (COMPILE_MISSING.md §3) --------------------
 *
 * The binary counterpart of ND_FNS: two machine arrays in, an array (opcode
 * A_NDFN2) or a scalar (V_NDFN2 — only Dot's vector.vector) out.  Same contract
 * as the single-array table — each `fn` takes the whole rebuilt call and either
 * returns the interpreter's own answer or declines — so the compiled subset is
 * the interpreted one by construction.  The scalar branch exists because a body
 * containing `a.b` (an inner product) would otherwise bail wholesale: the subset
 * is a cliff.
 *
 * `rank2`: the result rank as a function of the operand ranks (ra, rb):
 *   R2_DOT    ra + rb - 2  (matrix.matrix -> 2, matrix.vector -> 1,
 *             vector.vector -> 0 == a SCALAR, which the emitter routes to V_NDFN2)
 *   R2_SOLVE  result rank = rb, requires ra == 2  (LinearSolve, LeastSquares)
 *   R2_VEC    requires ra == rb == 1, result rank 1  (Cross, ListConvolve/Correlate)
 *   R2_JOIN   requires ra == rb, result rank = ra
 *   R2_KRON   KroneckerProduct: rank 2 for two vectors or a matrix and a
 *             vector, ra + rb for a vector beside an even rank >= 4, else
 *             ceil((ra + rb) / 2) (src/linalg/kronecker.c)
 *   R2_PRED   requires ra == rb == 1, result a Boolean SCALAR (IntersectingQ),
 *             routed to V_NDFN2 like Dot's rank-0 case
 *   R2_MATVEC requires ra == 2, rb == 1, result rank 1  (MatrixExp[m, v]: the
 *             action of a matrix function on ONE vector -- unlike R2_SOLVE, a
 *             matrix second argument is an error, not a block of columns)
 *   R2_MATRIX requires ra == rb == 1, result rank 2  (the two-vector matrix
 *             PRODUCERS HankelMatrix[c, r] / ToeplitzMatrix[c, r] — a rank-1
 *             column and a rank-1 row build a rank-2 matrix; COMPILE_MISSING.md §5)
 * `elem`: the result element type: PROMOTE (complex iff either operand is
 *   complex, else real) for the numeric contractions; SAME (require equal
 *   operand dtypes, preserve) for the structural Join and the matrix producers
 *   (int+int -> int64, real+real -> real; a mixed int/real pair declines to the
 *   interpreter, which coerces it exactly).  `elems` gates BOTH operands exactly
 *   as NdFnSpec.elems gates the one. */

static const NdFn2Spec ND_FN2S[] = {
    { "Dot",           nd_dot2,                NDF_REAL | NDF_CPLX,           R2_DOT,   NDF2_PROMOTE },
    { "LinearSolve",   nd_linearsolve,         NDF_REAL | NDF_CPLX,           R2_SOLVE, NDF2_PROMOTE },
    { "Cross",         nd_cross,               NDF_REAL | NDF_CPLX,           R2_VEC,   NDF2_PROMOTE },
    /* Projection[u, v]: the interpreter's own machine kernel
     * (la_projection_machine); an int pair projects to exact rationals, so
     * real/complex only.  TensorProduct[a, b]: the outer product, rank
     * ra + rb (R2_OUTER), exact on an int pair like KroneckerProduct. */
    { "Projection",    ndla_projection,        NDF_REAL | NDF_CPLX,           R2_VEC,   NDF2_PROMOTE },
    { "TensorProduct", ndla_tensorproduct,     NDF_INT | NDF_REAL | NDF_CPLX, R2_OUTER, NDF2_EXACT },
    { "LeastSquares",  nd_leastsquares,        NDF_REAL,                      R2_SOLVE, NDF2_PROMOTE },
    /* An int pair convolves exactly to int64 (conv_exact_int); a sum past
     * int64 comes back as a List of Integers, which the VM's dtype guard
     * hands to the interpreter. */
    { "ListConvolve",  builtin_list_convolve,  NDF_INT | NDF_REAL | NDF_CPLX, R2_VEC,   NDF2_EXACT },
    { "ListCorrelate", builtin_list_correlate, NDF_INT | NDF_REAL | NDF_CPLX, R2_VEC,   NDF2_EXACT },
    { "Join",          ndstruct_join,          NDF_INT | NDF_REAL | NDF_CPLX, R2_JOIN,  NDF2_SAME },
    /* COMPILE_MISSING.md §5, two-vector form: HankelMatrix[c, r] /
     * ToeplitzMatrix[c, r] build a rank-2 matrix from a rank-1 column and a
     * rank-1 row.  Delegated to the builtins (which delist the two NDArrays to
     * the two-vector form and write the result buffer directly — see hk_build /
     * tz_build).  Gated NDF_INT|NDF_REAL and NDF2_SAME to match the single-vector
     * rows: int+int -> int64, real+real -> real; a mixed int/real pair declines
     * to the interpreter (which coerces to real), and a complex pair likewise. */
    { "HankelMatrix",   builtin_hankelmatrix,   NDF_INT | NDF_REAL, R2_MATRIX, NDF2_SAME },
    { "ToeplitzMatrix", builtin_toeplitzmatrix, NDF_INT | NDF_REAL, R2_MATRIX, NDF2_SAME },
    /* Covariance[v, w] / Covariance[a, b] (and Correlation): the rank arithmetic
     * is exactly Dot's — two rank-1 vectors give a scalar (R2_DOT rr = 0 -> a
     * V_NDFN2 scalar), two rank-2 matrices give a rank-2 matrix (rr = 2 -> an
     * A_NDFN2 array), so R2_DOT covers both without a bespoke rank rule.  The
     * n x p -> p x q dim change is invisible to the register.  NDF_REAL only (a
     * complex or integer pair keeps the interpreter's exact/complex path); the fn
     * is the same nd_covariance / nd_correlation the REPL uses, so the compiled
     * answer is identical by construction. */
    { "Covariance",     nd_covariance,          NDF_REAL,           R2_DOT,    NDF2_PROMOTE },
    { "Correlation",    nd_correlation,         NDF_REAL,           R2_DOT,    NDF2_PROMOTE },
    /* IntersectingQ[v, w]: two vectors -> a Boolean scalar (R2_PRED, routed to
     * V_NDFN2 like Dot's inner product).  The builtin answers two int64 buffers
     * on the machine words and delists every other pair, so any int/real mix
     * is answered (SameQ: an int never equals a real). */
    { "IntersectingQ",  builtin_intersectingq,  NDF_INT | NDF_REAL, R2_PRED,   NDF2_PROMOTE },
    /* KroneckerProduct[a, b]: the interpreter fills a fresh buffer (an int64
     * pair stays int64 -- an overflow hands back the exact List, which the VM
     * reads as a decline -- a real or complex operand makes it real or
     * complex), so NDF2_EXACT; R2_KRON is its shape rule. */
    { "KroneckerProduct", builtin_kroneckerproduct, NDF_INT | NDF_REAL | NDF_CPLX, R2_KRON, NDF2_EXACT },
    /* MatrixExp[m, v]: exp(m) v by the truncated-Taylor action (matfunc.c);
     * complex iff either operand is (PROMOTE), rank 1 out. */
    { "MatrixExp",        nd_matrixexp2,            NDF_REAL | NDF_CPLX,           R2_MATVEC, NDF2_PROMOTE },
};

/* Name accessor for the disassembler; see compile_internal.h. */
const char* nd_fn2_head_name(const void* imm) {
    return imm ? ((const NdFn2Spec*)imm)->head : NULL;
}

const NdFn2Spec* nd_fn2_lookup(const char* h, size_t na) {
    if (na != 2) return NULL;
    for (size_t i = 0; i < sizeof ND_FN2S / sizeof ND_FN2S[0]; i++)
        if (strcmp(h, ND_FN2S[i].head) == 0) return &ND_FN2S[i];
    return NULL;
}

/* Result type of a delegated two-array head over operands `ta`, `tb`, or CT_ERR.
 * A rank-0 result is a SCALAR CompileType (Dot's vector.vector), which the emit
 * path recognises via !CT_IS_ARRAY to pick V_NDFN2 over A_NDFN2. */
CompileType nd_fn2_result(const NdFn2Spec* s, CompileType ta, CompileType tb) {
    if (!CT_IS_ARRAY(ta) || !CT_IS_ARRAY(tb)) return CT_ERR;
    unsigned ea = (unsigned)CT_ELEM(ta), eb = (unsigned)CT_ELEM(tb);
    if (!((s->elems >> ea) & 1u) || !((s->elems >> eb) & 1u)) return CT_ERR;  /* gate both */
    int ra = CT_RANK(ta), rb = CT_RANK(tb);

    CompileType elem;
    if (s->elem == NDF2_EXACT) {                     /* int pair stays int */
        elem = (ea == (unsigned)CT_COMPLEX || eb == (unsigned)CT_COMPLEX) ? CT_COMPLEX
             : (ea == (unsigned)CT_INT && eb == (unsigned)CT_INT) ? CT_INT : CT_REAL;
    } else if (s->elem == NDF2_SAME) {
        if (ea != eb) return CT_ERR;                 /* Join needs equal operand dtypes */
        elem = CT_ELEM(ta);
    } else {                                          /* PROMOTE */
        elem = (ea == (unsigned)CT_COMPLEX || eb == (unsigned)CT_COMPLEX) ? CT_COMPLEX : CT_REAL;
    }

    int rr;
    switch (s->rank2) {
        case R2_DOT:   if (ra < 1 || rb < 1) return CT_ERR; rr = ra + rb - 2; break;
        case R2_SOLVE: if (ra != 2 || rb < 1 || rb > 2) return CT_ERR; rr = rb; break;
        case R2_MATVEC: if (ra != 2 || rb != 1) return CT_ERR; rr = 1; break;
        case R2_VEC:   if (ra != 1 || rb != 1) return CT_ERR; rr = 1; break;
        case R2_JOIN:  if (ra != rb) return CT_ERR; rr = ra; break;
        case R2_OUTER: rr = ra + rb; break;                              /* TensorProduct */
        case R2_MATRIX: if (ra != 1 || rb != 1) return CT_ERR; rr = 2; break;  /* Hankel/Toeplitz[c, r] */
        case R2_PRED:  if (ra != 1 || rb != 1) return CT_ERR; return CT_BOOL;    /* IntersectingQ */
        case R2_KRON:
            if (ra < 1 || rb < 1) return CT_ERR;
            if ((ra == 1 && rb == 1) || (ra == 2 && rb == 1)) rr = 2;
            else if ((ra == 1 && rb >= 4 && rb % 2 == 0) || (rb == 1 && ra >= 4 && ra % 2 == 0)) rr = ra + rb;
            else rr = (ra + rb + 1) / 2;
            break;
        default: return CT_ERR;
    }
    if (rr < 0 || rr > CT_MAX_RANK) return CT_ERR;
    if (rr == 0) return elem;                         /* scalar -> V_NDFN2 */
    return CT_ARRAY(elem, rr);
}
