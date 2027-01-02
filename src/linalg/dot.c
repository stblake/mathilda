/* Tensor contraction (Dot) and the shared dot2 helper.
 *
 * dot2 contracts the trailing axis of a with the leading axis of b and is
 * called from MatrixPower and the eigenvalue solver as well as from
 * builtin_dot itself.
 */

#include "linalg.h"
#include "linkedlist.h"
#include "common.h"
#include "eval.h"
#include "print.h"
#include "sym_names.h"
#include "ndarray.h"
#include "pack.h"
#include "ndlinalg.h"   /* linalg_pack_machine_operand: contagion packing */
#include "dot_mpfr.h"
#include "flint_mat_bridge.h"   /* flint_mat_mul: exact rational products */
#include "ndreduce.h"   /* ndred_result_degenerate: machine-boundary decline */
#include "numeric.h"    /* numeric_machine_value */
#include <float.h>
#include <math.h>
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include "message.h"   /* mth_message: Quiet/Check funnel */

#ifdef USE_LAPACK
#include "lapack.h"   /* pulls in Accelerate.h / cblas.h (CBLAS declarations) */
#include "ndarray_internal.h"   /* nd_parallel_reduce — threaded inner product */

/* Threaded inner product: each chunk is its own cblas_ddot, the partials are
 * summed afterwards.
 *
 * Accelerate's cblas_ddot appears to be single-threaded. A 10^7 inner product
 * touches 160 MB, and one core reached 20 GB/s (7.9 ms) against Mathematica's
 * 5.19 ms == 31 GB/s -- the shape of a memory-bound reduction that has not been
 * split. This is the same treatment nd_full_sum already gives Total, for the
 * same reason, and reuses the same machinery.
 *
 * Summation order therefore differs from a single ddot, as it already does for
 * Total. nd_parallel_reduce runs ONE serial chunk below its threading
 * threshold, so small vectors are bit-identical to the serial path and only
 * large ones -- where floating-point summation order was never pinned down
 * anyway -- reassociate. */
typedef struct { const double* x; const double* y; } nd_ddot_ctx;

static void nd_ddot_reduce(void* c, size_t lo, size_t hi, double* slot) {
    const nd_ddot_ctx* d = (const nd_ddot_ctx*)c;
    slot[0] = cblas_ddot((int)(hi - lo), d->x + lo, 1, d->y + lo, 1);
}

static double nd_ddot_threaded(const double* x, const double* y, size_t n) {
    nd_ddot_ctx c = { x, y };
    double slots[NDARRAY_MAX_THREADS];
    int k = nd_parallel_reduce(n, nd_ddot_reduce, &c, 1, slots);
    double acc = 0.0;
    for (int t = 0; t < k; t++) acc += slots[t];
    return acc;
}

/* Real contraction via the platform BLAS (Apple Accelerate or system CBLAS —
 * multithreaded + vectorized), for every rank combination BLAS covers:
 *
 *     rank 2 . rank 2   ->  dgemm   matrix * matrix
 *     rank 2 . rank 1   ->  dgemv   matrix * vector
 *     rank 1 . rank 2   ->  dgemv   vector * matrix (transposed)
 *     rank 1 . rank 1   ->  ddot    inner product, a scalar
 *
 * Both operands must be float64 NDArrays with compatible inner dims; anything
 * else returns NULL so the caller falls back to ndarray_dot2 (complex dtypes,
 * higher ranks, shape errors, which ndarray_dot2 reports).
 *
 * The three non-dgemm shapes were added 2026-07-30. cblas_ddot has been bound
 * since the LAPACK bridge landed but was reached only by the runtime
 * availability probe: an ordinary `x . y` on two rank-1 buffers fell through to
 * ndarray_dot2's scalar loop, measured at 12.3 ms for 10^7 elements against
 * Mathematica's 5.19 ms. Nothing needs marshalling here -- an NDArray is already
 * a contiguous row-major float64 buffer, which is exactly what BLAS wants. */
/* The BLAS contraction over raw row-major float64 buffers: the Ra x Sb result
 * (a scalar when both are vectors), or NULL when the shapes do not contract
 * (the caller reports). Shared by the packed path and the LinkedList arm. */
static double* nd_blas_buf(const double* A, int ra, const int64_t* da,
                           const double* B, int rb, const int64_t* db) {
    if (ra == 1 && rb == 1) {                          /* inner product */
        int64_t k = da[0];
        if (k != db[0]) return NULL;
        double* out = malloc(sizeof(double));
        if (out) out[0] = nd_ddot_threaded(A, B, (size_t)k);
        return out;
    }
    if (ra == 2 && rb == 1) {                          /* matrix * vector */
        int64_t m = da[0], k = da[1];
        if (k != db[0]) return NULL;
        double* out = malloc(sizeof(double) * (size_t)(m ? m : 1));
        if (!out) return NULL;
        cblas_dgemv(CblasRowMajor, CblasNoTrans, (int)m, (int)k,
                    1.0, A, (int)k, B, 1, 0.0, out, 1);
        return out;
    }
    if (ra == 1 && rb == 2) {                          /* vector * matrix */
        int64_t k = da[0];
        int64_t k2 = db[0], n = db[1];
        if (k != k2) return NULL;
        double* out = malloc(sizeof(double) * (size_t)(n ? n : 1));
        if (!out) return NULL;
        /* x^T B == (B^T x), so gemv over B with the transpose flag. */
        cblas_dgemv(CblasRowMajor, CblasTrans, (int)k2, (int)n,
                    1.0, B, (int)n, A, 1, 0.0, out, 1);
        return out;
    }
    if (ra != 2 || rb != 2) return NULL;
    int64_t m = da[0], k = da[1];
    int64_t k2 = db[0], n = db[1];
    if (k != k2) return NULL;                 /* shape error: let ndarray_dot2 report */
    double* out = malloc(sizeof(double) * (size_t)(m * n > 0 ? m * n : 1));
    if (!out) return NULL;
    cblas_dgemm(CblasRowMajor, CblasNoTrans, CblasNoTrans,
                (int)m, (int)n, (int)k, 1.0, A, (int)k, B, (int)n, 0.0, out, (int)n);
    return out;
}

static Expr* nd_blas_matmul(const Expr* a, const Expr* b) {
    if (a->data.ndarray.dtype != NDT_FLOAT64 ||
        b->data.ndarray.dtype != NDT_FLOAT64) return NULL;
    int ra = a->data.ndarray.rank, rb = b->data.ndarray.rank;
    const int64_t* da = a->data.ndarray.dims;
    const int64_t* db = b->data.ndarray.dims;
    double* out = nd_blas_buf((const double*)a->data.ndarray.data, ra, da,
                              (const double*)b->data.ndarray.data, rb, db);
    if (!out) return NULL;
    if (ra == 1 && rb == 1) {
        /* A scalar, so there is no presentation to inherit. */
        Expr* r = expr_new_real(out[0]);
        free(out);
        return r;
    }
    int64_t dims[2];
    int rc;
    if (ra == 2 && rb == 1)      { dims[0] = da[0]; rc = 1; }
    else if (ra == 1 && rb == 2) { dims[0] = db[1]; rc = 1; }
    else                         { dims[0] = da[0]; dims[1] = db[1]; rc = 2; }
    return expr_new_ndarray_like(nd_present_src2(a, b), rc, dims, out, NDT_FLOAT64); /* adopts out */
}
#endif

/* See ndarray.h. The caller has bounded every partial sum well inside 2^53, so
 * each double BLAS forms is an exact integer and the conversions both ways are
 * exact. The scalar of a vector . vector lands in out[0]. */
bool nd_dot_i64_via_f64(const int64_t* A, int rankA, const int64_t* dimsA,
                        const int64_t* B, int rankB, const int64_t* dimsB,
                        int64_t* out) {
#ifdef USE_LAPACK
    size_t na = (size_t)dimsA[0] * (rankA == 2 ? (size_t)dimsA[1] : 1);
    size_t nb = (size_t)dimsB[0] * (rankB == 2 ? (size_t)dimsB[1] : 1);
    double* Ad = malloc(sizeof(double) * (na ? na : 1));
    double* Bd = malloc(sizeof(double) * (nb ? nb : 1));
    if (!Ad || !Bd) { free(Ad); free(Bd); return false; }
    for (size_t i = 0; i < na; i++) Ad[i] = (double)A[i];
    for (size_t i = 0; i < nb; i++) Bd[i] = (double)B[i];
    double* r = nd_blas_buf(Ad, rankA, dimsA, Bd, rankB, dimsB);
    free(Ad); free(Bd);
    if (!r) return false;
    size_t nr = (size_t)(rankA == 2 ? dimsA[0] : 1) * (size_t)(rankB == 2 ? dimsB[1] : 1);
    for (size_t i = 0; i < nr; i++) out[i] = (int64_t)r[i];
    free(r);
    return true;
#else
    (void)A; (void)rankA; (void)dimsA; (void)B; (void)rankB; (void)dimsB; (void)out;
    return false;
#endif
}

/* Machine Dot for the compiler (COMPILE_MISSING.md §3, A_NDFN2 / V_NDFN2).
 *
 * Both operands are already dense NDArrays -- the compiled path never holds a
 * plain-List operand -- so there is nothing to pack and nothing to marshal.
 * Tries the threaded BLAS path FIRST (bit-identical to dot2's, so a compiled
 * matrix product matches the REPL and is not slower than it), then the in-house
 * kernel for the complex case BLAS declines.  Returns NULL SILENTLY on any
 * shape mismatch or int64 overflow -- with NO diagnostic -- because a declined
 * compiled op re-runs in the interpreter, which reports the error exactly once.
 * Returns a scalar leaf for vector.vector and an EXPR_NDARRAY for matrix shapes,
 * matching dot2.  The caller owns the result. */
Expr* nd_dot_machine(const Expr* a, const Expr* b) {
#ifdef USE_LAPACK
    Expr* bl = nd_blas_matmul(a, b);   /* real f64: ddot / dgemv / dgemm */
    if (bl) return bl;
#endif
    bool shape_error = false;          /* swallowed: the interpreter fallback reports it */
    return ndarray_dot2(a, b, &shape_error);
}

/* Build a nested-List tensor of shape dims[0..rank-1] by consuming leaves
 * from `flat` in row-major order.  Each leaf is deep-copied. */
static Expr* build_tensor(int64_t* dims, int rank, Expr** flat, size_t* idx) {
    if (rank == 0) {
        return expr_copy(flat[(*idx)++]);
    }
    int64_t len = dims[0];
    Expr** args = NULL;
    if (len > 0) args = malloc(sizeof(Expr*) * len);
    for (int64_t i = 0; i < len; i++) {
        args[i] = build_tensor(dims + 1, rank - 1, flat, idx);
    }
    Expr* res = expr_new_function(expr_new_symbol(SYM_List), args, len);
    if (args) free(args);
    return res;
}

/* The kinds of inexact number among an operand's leaves: bit 0 a machine one
 * (a Real, a 53-bit MPFR outside the double range, a buffer of machine reals),
 * bit 1 an arbitrary-precision one. Stops at the first machine number. */
static int dot_inexact_kinds(const Expr* e) {
    if (e->type == EXPR_REAL) return 1;
#ifdef USE_MPFR
    if (e->type == EXPR_MPFR) return mpfr_get_prec(e->data.mpfr) == 53 ? 1 : 2;
#endif
    if (e->type == EXPR_NDARRAY) return e->data.ndarray.dtype == NDT_INT64 ? 0 : 1;
    int k = 0;
    if (e->type == EXPR_FUNCTION)
        for (size_t i = 0; i < e->data.function.arg_count && !(k & 1); i++)
            k |= dot_inexact_kinds(e->data.function.args[i]);
    return k;
}

/* Arbitrary-precision numbers and no machine number in a . b: nothing makes
 * the product a machine one, so it must not be packed (dot_mpfr does it).
 * A 10-digit vector times {1, 1} was rounded to doubles. */
static bool dot_is_arbitrary(const Expr* a, const Expr* b) {
    int k = dot_inexact_kinds(a);
    if (!(k & 1)) k |= dot_inexact_kinds(b);
    return k == 2;
}

/* Pack a plain numeric List operand so a mixed pair can take the buffer path.
 * Returns a NEW packed Expr the caller owns, or NULL when `list` is not
 * packable at all (a symbolic list, a Rational, a jagged nesting).
 *
 * pack_force rather than pack_offer, i.e. ignoring PACK_MIN_ELEMENTS: the
 * threshold exists to bound blast radius on values too small for the
 * representation to pay for itself, and it decides that by looking at the list
 * IN ISOLATION. Dot is the case where that reasoning does not hold, because the
 * work is O(R*S*K) in BOTH operands -- a 40-element vector is far below the
 * threshold and entirely right to be, but contracting it against a 20000x40
 * matrix is 800,000 multiplies either way. Packing 40 elements to buy those is
 * never a bad trade. */
static Expr* dot_pack_operand(Expr* list) {
    if (!list || list->type != EXPR_FUNCTION) return NULL;
    Expr* cand = pack_force(expr_copy(list), false, NDT_FLOAT64);
    if (cand && cand->type == EXPR_NDARRAY) return cand;
    if (cand) expr_free(cand);
    /* Mixed heads under numeric contagion: machine Reals beside machine
     * Complexes (the usual shape of a complex factor -- q of a complex Schur
     * form), or exact numbers beside a machine Real.  pack_force declines a
     * mixture, and the product of two 166 x 166 such matrices then ran the
     * boxed Times/Plus loop: 18 s, against milliseconds as a complex128
     * buffer.  linalg_pack_machine_operand packs only a list that holds a
     * machine number, so an exact or symbolic operand still declines. */
    return linalg_pack_machine_operand(list);
}

/* Longest vector contracted in-line by dot_small_real. */
#define DOT_SMALL_REAL 16

/* v . w for two plain Lists of machine Reals of the same length n <= 16, with
 * the packed path's own inner product on the List elements copied to the
 * stack: nd_ddot_threaded (one serial cblas_ddot chunk at this size) under
 * LAPACK, else ndarray_dot2's float64 loop (sum = 0.0; sum += v[k] w[k], in
 * order).  dot2 would otherwise pack both operands into NDArrays -- two
 * allocations and a sniff each -- to reach that same kernel, and for a
 * 2-vector that was most of the cost of the call (a chaotic billiard takes
 * (c - p) . v for every candidate mirror).  The same kernel on the same
 * values, so the same bits as the packed path (the vectorised ddot's
 * summation order is not the serial loop's).  NULL when the shape is not
 * that. */
static Expr* dot_small_real(const Expr* a, const Expr* b) {
    if (a->type != EXPR_FUNCTION || b->type != EXPR_FUNCTION) return NULL;
    if (a->data.function.head->type != EXPR_SYMBOL || b->data.function.head->type != EXPR_SYMBOL ||
        a->data.function.head->data.symbol.name != SYM_List ||
        b->data.function.head->data.symbol.name != SYM_List) return NULL;
    size_t n = a->data.function.arg_count;
    if (n == 0 || n > DOT_SMALL_REAL || b->data.function.arg_count != n) return NULL;
    double x[DOT_SMALL_REAL], y[DOT_SMALL_REAL];
    for (size_t k = 0; k < n; k++) {
        if (a->data.function.args[k]->type != EXPR_REAL ||
            b->data.function.args[k]->type != EXPR_REAL) return NULL;
        x[k] = a->data.function.args[k]->data.real;
        y[k] = b->data.function.args[k]->data.real;
    }
#ifdef USE_LAPACK
    return expr_new_real(nd_ddot_threaded(x, y, n));
#else
    double sum = 0.0;
    for (size_t k = 0; k < n; k++) sum += x[k] * y[k];
    return expr_new_real(sum);
#endif
}

/* A machine Dot result that is not a machine number -- an entry that
 * overflowed, or a nonzero one below DBL_MIN (ndred_result_degenerate) -- or
 * a real inner product of 0 / a subnormal to which some nonzero term
 * underflowed. The generic Times/Plus path below keeps such a value at
 * machine precision in MPFR ({1.*^308, 1.*^308} . {1.*^308, 1.*^308} was
 * Overflow[], {1.*^-200} . {1.*^-200} was 0.). Frees `r` and returns true when
 * the caller must decline to it. A zero from cancellation ({1, -1} . {1, 1})
 * stays: only an underflowed TERM counts. */
static bool dot_decline_degenerate(Expr* r, const Expr* a, const Expr* b) {
    if (!r) return false;
    bool bad = ndred_result_degenerate(r);
    if (!bad && r->type == EXPR_REAL && fabs(r->data.real) < DBL_MIN) {
        Expr* la = (a->type == EXPR_NDARRAY) ? ndarray_to_nested_list(a) : NULL;
        Expr* lb = (b->type == EXPR_NDARRAY) ? ndarray_to_nested_list(b) : NULL;
        const Expr* va = la ? la : a;
        const Expr* vb = lb ? lb : b;
        if (va->type == EXPR_FUNCTION && vb->type == EXPR_FUNCTION
            && va->data.function.arg_count == vb->data.function.arg_count) {
            for (size_t k = 0; k < va->data.function.arg_count && !bad; k++) {
                double x, y;
                if (!numeric_machine_value(va->data.function.args[k], &x)
                    || !numeric_machine_value(vb->data.function.args[k], &y)) continue;
                double t = x * y;
                bad = x != 0.0 && y != 0.0 && fabs(t) < DBL_MIN;
            }
        }
        expr_free(la);
        expr_free(lb);
    }
    if (bad) expr_free(r);
    return bad;
}

/* The generic contraction of two flattened tensors (row-major leaves, owned
 * and freed here): FLINT for exact rationals, else Times/Plus per entry. The
 * nested-List result. Shared by dot2 and the LinkedList arm. */
static Expr* dot_generic_flat(Expr** flatA, size_t idxA, const int64_t* dimsA, int rankA,
                              Expr** flatB, size_t idxB, const int64_t* dimsB, int rankB) {
    int64_t K = dimsA[rankA - 1];
    int64_t N_A = 1; for (int i = 0; i < rankA; i++) N_A *= dimsA[i];
    int64_t N_B = 1; for (int i = 0; i < rankB; i++) N_B *= dimsB[i];
    /* Outer sizes: the product of the NON-contracted dimensions of each operand
     * (all but A's last axis, all but B's first). Computed as an explicit product
     * rather than N/K so that a zero contraction axis (K == 0, i.e. empty vectors)
     * still gives R = S = 1 for the rank1.rank1 case: the empty inner product then
     * fills the single result slot with the scalar 0 below, instead of leaving R
     * and S at 0 -- which produced a NULL flatC and a rank-0 build_tensor deref
     * (segfault on `{} . {}`). For K > 0 this is exactly N_A/K and N_B/K. */
    int64_t R = 1; for (int i = 0; i < rankA - 1; i++) R *= dimsA[i];
    int64_t S = 1; for (int i = 1; i < rankB; i++)     S *= dimsB[i];

    Expr** flatC = NULL;
    /* Integer / rational operands of rank <= 2: one exact matrix product in
     * FLINT (common denominator, multimodular integer product) instead of a
     * Times and a Plus evaluated per element.  The 21 x 101 by 101 x 21
     * normal matrix of a degree-20 polynomial fit (entries ((2i - 100)/100)^j)
     * took 154 ms on that path.  Declines (NULL) at the first non-rational
     * entry, so a symbolic or mixed product keeps the generic loop. */
    if (rankA <= 2 && rankB <= 2 && K > 0 && R * S > 0 &&
        R <= INT32_MAX && S <= INT32_MAX && K <= INT32_MAX &&
        (int64_t)idxA == N_A && (int64_t)idxB == N_B)
        flatC = flint_mat_mul(flatA, (int)R, (int)K, flatB, (int)S);
    if (!flatC && R * S > 0) {
        flatC = malloc(sizeof(Expr*) * (R * S));
        for (int64_t r = 0; r < R; r++) {
            for (int64_t s = 0; s < S; s++) {
                Expr** sum_args = NULL;
                if (K > 0) sum_args = malloc(sizeof(Expr*) * K);
                for (int64_t k = 0; k < K; k++) {
                    Expr* a_elem = flatA[r * K + k];
                    Expr* b_elem = flatB[k * S + s];
                    Expr* t_args[2] = { expr_copy(a_elem), expr_copy(b_elem) };
                    sum_args[k] = eval_and_free(expr_new_function(expr_new_symbol(SYM_Times), t_args, 2));
                }
                if (K == 0) {
                    flatC[r * S + s] = expr_new_integer(0);
                } else if (K == 1) {
                    flatC[r * S + s] = sum_args[0];
                } else {
                    flatC[r * S + s] = eval_and_free(expr_new_function(expr_new_symbol(SYM_Plus), sum_args, K));
                }
                if (sum_args) free(sum_args);
            }
        }
    }

    if (flatA) { for(size_t i=0; i<idxA; i++) expr_free(flatA[i]); free(flatA); }
    if (flatB) { for(size_t i=0; i<idxB; i++) expr_free(flatB[i]); free(flatB); }

    int64_t dimsC[64];
    int rankC = rankA + rankB - 2;
    for (int i = 0; i < rankA - 1; i++) dimsC[i] = dimsA[i];
    for (int i = 0; i < rankB - 1; i++) dimsC[rankA - 1 + i] = dimsB[i + 1];

    size_t c_idx = 0;
    Expr* result = build_tensor(dimsC, rankC, flatC, &c_idx);
    if (flatC) {
        for (int64_t i = 0; i < R * S; i++) expr_free(flatC[i]);
        free(flatC);
    }

    return result;
}

Expr* dot2(Expr* a, Expr* b, bool* error_printed) {
    {
        Expr* small = dot_small_real(a, b);
        if (small && !dot_decline_degenerate(small, a, b)) return small;
    }
    /* One operand packed and the other an ordinary List: pack the plain one and
     * let the pair take the buffer path.
     *
     * Without this a single unpacked operand disables the fast path for the
     * whole product, and the cost is charged in proportion to the OTHER operand.
     * The measured case is gradient descent -- w = ConstantArray[0., 32] is 32
     * elements, correctly below the packing threshold, and `X . w` for a
     * 20000x40 X then ran the generic Times/Plus-per-element loop at 320 ms
     * against 0.40 ms for the same product with both sides packed. 798x, from a
     * representation decision made about the small operand and paid for by the
     * large one.
     *
     * Guarded by pack_any_created() so a session that never packs anything does
     * not pay the probe, and declining is O(1) -- pack_force's sniff bails at
     * the first element that is not a machine number, so a symbolic Dot costs
     * one pointer test. */
    Expr* tmp_a = NULL;
    Expr* tmp_b = NULL;
    if ((a->type != EXPR_NDARRAY || b->type != EXPR_NDARRAY) && dot_is_arbitrary(a, b)) {
        /* no packing: dot_mpfr below */
    } else if (a->type == EXPR_NDARRAY && b->type != EXPR_NDARRAY) {
        if (pack_any_created()) tmp_b = dot_pack_operand(b);
    } else if (b->type == EXPR_NDARRAY && a->type != EXPR_NDARRAY) {
        if (pack_any_created()) tmp_a = dot_pack_operand(a);
    } else if (a->type != EXPR_NDARRAY && b->type != EXPR_NDARRAY) {
        /* NEITHER operand is packed, which is every product of matrices small
         * enough to sit below the packing threshold. A 6x6 is 36 elements, so
         * `m . m` on one ran the Times/Plus-per-element loop: 216 symbolic
         * multiplies per product, 334 ms over 10000 repeats against 3.8 ms for
         * the same product in numpy.
         *
         * Deliberately NOT behind pack_any_created(). That guard spares a
         * session which never packs anything from paying a probe, but here
         * nothing has been packed BY DEFINITION -- a session doing small-matrix
         * algebra never trips it, so the guard would permanently disable the
         * very path it is meant to protect. Declining is still O(1): pack_force's
         * sniff bails at the first element that is not a machine number, so a
         * symbolic Dot costs one pointer test.
         *
         * Both operands must pack or neither is used, so a mixed machine/exact
         * pair keeps the exact path and the exact answer that goes with it. */
        tmp_a = dot_pack_operand(a);
        if (tmp_a) {
            tmp_b = dot_pack_operand(b);
            if (!tmp_b) { expr_free(tmp_a); tmp_a = NULL; }
        }
    }
    Expr* fa = tmp_a ? tmp_a : a;
    Expr* fb = tmp_b ? tmp_b : b;

    /* Fast path: both operands are dense NDArray values of rank <= 2 —
     * contract directly over the flat double buffers, no symbolic
     * Times/Plus per element. Higher-rank NDArray operands fall through to
     * the generic tensor path below via a nested-List conversion. */
    if (fa->type == EXPR_NDARRAY && fb->type == EXPR_NDARRAY) {
#ifdef USE_LAPACK
        Expr* bl = nd_blas_matmul(fa, fb);   /* rank-2 f64 matmul -> BLAS dgemm */
        if (bl && dot_decline_degenerate(bl, fa, fb)) goto generic;
        if (bl) { expr_free(tmp_a); expr_free(tmp_b); return bl; }
#endif
        bool shape_error = false;
        Expr* fast = ndarray_dot2(fa, fb, &shape_error);
        if (fast && dot_decline_degenerate(fast, fa, fb)) goto generic;
        if (fast) { expr_free(tmp_a); expr_free(tmp_b); return fast; }
        if (shape_error) {
            if (!*error_printed) {
                char* a_str = expr_to_string(fa);
                char* b_str = expr_to_string(fb);
                mth_message("Dot", "dotsh", "Tensors %s and %s have incompatible shapes.", a_str, b_str);
                free(a_str);
                free(b_str);
                *error_printed = true;
            }
            expr_free(tmp_a);
            expr_free(tmp_b);
            return NULL;
        }
    }
    /* Fell through: the generic path below reads the ORIGINAL operands, so the
     * packed temporaries are dead here. */
generic:
    expr_free(tmp_a);
    expr_free(tmp_b);

    Expr* conv_a = NULL;
    Expr* conv_b = NULL;
    if (a->type == EXPR_NDARRAY) { conv_a = ndarray_to_nested_list(a); a = conv_a; }
    if (b->type == EXPR_NDARRAY) { conv_b = ndarray_to_nested_list(b); b = conv_b; }

    int64_t dimsA[64];
    int rankA = get_tensor_dims(a, dimsA);
    if (rankA <= 0) { // Not a tensor, or jagged
        if (conv_a) expr_free(conv_a);
        if (conv_b) expr_free(conv_b);
        return NULL;
    }

    int64_t dimsB[64];
    int rankB = get_tensor_dims(b, dimsB);
    if (rankB <= 0) {
        if (conv_a) expr_free(conv_a);
        if (conv_b) expr_free(conv_b);
        return NULL;
    }

    int64_t K = dimsA[rankA - 1];
    if (K != dimsB[0]) {
        if (!*error_printed) {
            char* a_str = expr_to_string(a);
            char* b_str = expr_to_string(b);
            mth_message("Dot", "dotsh", "Tensors %s and %s have incompatible shapes.", a_str, b_str);
            free(a_str);
            free(b_str);
            *error_printed = true;
        }
        if (conv_a) expr_free(conv_a);
        if (conv_b) expr_free(conv_b);
        return NULL;
    }

    /* Arbitrary-precision vectors / matrices: fused MPFR dot products. */
    if (rankA <= 2 && rankB <= 2 && K > 0) {
        Expr* fused = dot_mpfr(a, b);
        if (fused) {
            if (conv_a) expr_free(conv_a);
            if (conv_b) expr_free(conv_b);
            return fused;
        }
    }

    int64_t N_A = 1; for(int i=0; i<rankA; i++) N_A *= dimsA[i];
    int64_t N_B = 1; for(int i=0; i<rankB; i++) N_B *= dimsB[i];

    Expr** flatA = NULL; if (N_A > 0) flatA = malloc(sizeof(Expr*) * N_A);
    Expr** flatB = NULL; if (N_B > 0) flatB = malloc(sizeof(Expr*) * N_B);
    size_t idxA = 0; if (N_A > 0) flatten_tensor(a, flatA, &idxA);
    size_t idxB = 0; if (N_B > 0) flatten_tensor(b, flatB, &idxB);

    Expr* result = dot_generic_flat(flatA, idxA, dimsA, rankA, flatB, idxB, dimsB, rankB);
    if (conv_a) expr_free(conv_a);
    if (conv_b) expr_free(conv_b);
    return result;
}


/* ---- Dot with a LinkedList operand ----------------------------------------
 * A LinkedList is the List of its elements: a LinkedList vector, a LinkedList
 * of rows, or a List with LinkedList rows. The operands' leaves are read from
 * the slots; nothing is converted to a List or an array. The arithmetic is
 * dot2's: both operands machine (as dot_pack_operand would pack them) runs the
 * same kernels on raw buffers -- BLAS for two float64 operands, else
 * ndarray_dot2's loop (nd_dot2_buf) -- so the answer is the packed List's to
 * the bit; otherwise the generic contraction (dot_generic_flat). The result is
 * a LinkedList at its outer level when either operand is a LinkedList. */

/* A packed operand's buffer, or the leaves as a machine buffer the way
 * dot_pack_operand would pack them: every leaf a machine integer -> int64;
 * else, with at least one machine-inexact leaf, every numeric leaf at machine
 * precision -> float64 or complex128. False when the operand is not machine. */
static bool dot_machine_buf(const Expr* op, const LLLeaves* L, size_t n, NDType* dt, void** buf) {
    if (is_ndarray(op)) {
        NDType d = op->data.ndarray.dtype;
        if (d != NDT_INT64 && d != NDT_FLOAT64 && d != NDT_COMPLEX64) return false;
        size_t es = ndt_elem_size(d);
        *buf = malloc(es * (n ? n : 1));
        memcpy(*buf, op->data.ndarray.data, es * n);
        *dt = d;
        return true;
    }
    /* two passes over the leaves, each read on demand: classify, then fill */
    bool all_int = true, inexact = false, cplx = false;
    for (size_t i = 0; i < n; i++) {
        bool own;
        const Expr* e = ll_leaf(L, (int64_t)i, &own);
        if (e->type != EXPR_INTEGER) all_int = false;
        if (e->type == EXPR_REAL) inexact = true;
        else if (head_is(e, SYM_Complex) && e->data.function.arg_count == 2) {
            cplx = true;
            if (e->data.function.args[0]->type == EXPR_REAL ||
                e->data.function.args[1]->type == EXPR_REAL) inexact = true;
        }
        ll_elem_done((Expr*)e, own);
    }
    if (n > 0 && all_int) {
        int64_t* b = malloc(sizeof(int64_t) * n);
        for (size_t i = 0; i < n; i++) {
            bool own;
            Expr* e = ll_leaf(L, (int64_t)i, &own);
            b[i] = e->data.integer;
            ll_elem_done(e, own);
        }
        *dt = NDT_INT64; *buf = b;
        return true;
    }
    if (!inexact) return false;
    double* b = malloc(sizeof(double) * (cplx ? 2 : 1) * (n ? n : 1));
    for (size_t i = 0; i < n; i++) {
        bool own;
        Expr* e = ll_leaf(L, (int64_t)i, &own);
        double re = 0.0, im = 0.0;
        bool ok = true;
        if (e->type == EXPR_REAL) re = e->data.real;
        else if (e->type == EXPR_INTEGER) re = (double)e->data.integer;
        else {
            Expr* v = numericalize(e, numeric_machine_spec());
            ok = v != NULL;
            if (ok && v->type == EXPR_REAL) re = v->data.real;
            else if (ok && v->type == EXPR_INTEGER) re = (double)v->data.integer;
            else if (ok && head_is(v, SYM_Complex) && v->data.function.arg_count == 2 &&
                     numeric_machine_value(v->data.function.args[0], &re) &&
                     numeric_machine_value(v->data.function.args[1], &im)) { /* complex */ }
            else ok = false;
            if (v) expr_free(v);
        }
        ll_elem_done(e, own);
        if (!ok) { free(b); return false; }
        if (cplx) { b[2 * i] = re; b[2 * i + 1] = im; } else b[i] = re;
    }
    *dt = cplx ? NDT_COMPLEX64 : NDT_FLOAT64;
    *buf = b;
    return true;
}

/* dot_generic_flat's Times/Plus contraction with the leaves read on demand
 * (no FLINT shortcut: that needs every entry at once, and the exact entries
 * it would produce are the same). The R*S entries, row-major. */
static Expr** dot_generic_leaves(const LLLeaves* LA, const LLLeaves* LB,
                                 int64_t R, int64_t K, int64_t S) {
    Expr** flatC = malloc(sizeof(Expr*) * (size_t)(R * S > 0 ? R * S : 1));
    for (int64_t r = 0; r < R; r++)
        for (int64_t c = 0; c < S; c++) {
            if (K == 0) { flatC[r * S + c] = expr_new_integer(0); continue; }
            Expr** sum = malloc(sizeof(Expr*) * (size_t)K);
            for (int64_t k = 0; k < K; k++) {
                bool oa, ob;
                Expr* x = ll_leaf(LA, r * K + k, &oa);
                Expr* y = ll_leaf(LB, k * S + c, &ob);
                Expr* t[2] = { expr_copy(x), expr_copy(y) };
                ll_elem_done(x, oa);
                ll_elem_done(y, ob);
                sum[k] = eval_and_free(expr_new_function(expr_new_symbol(SYM_Times), t, 2));
            }
            flatC[r * S + c] = K == 1 ? sum[0]
                : eval_and_free(expr_new_function(expr_new_symbol(SYM_Plus), sum, (size_t)K));
            free(sum);
        }
    return flatC;
}

/* A machine result that is not a machine number, or an inner product to which
 * a nonzero term underflowed (dot_decline_degenerate, on raw buffers). */
static bool dot_raw_degenerate(const void* out, NDType dt, size_t n, const void* pa,
                               NDType dta, const void* pb, NDType dtb, size_t K, bool vv) {
    if (dt == NDT_INT64) return false;
    size_t w = dt == NDT_COMPLEX64 ? 2 : 1;
    const double* o = (const double*)out;
    for (size_t i = 0; i < n * w; i++) {
        double x = o[i];
        if (!isfinite(x) || (x != 0.0 && fabs(x) < DBL_MIN)) return true;
    }
    if (vv && w == 1 && fabs(o[0]) < DBL_MIN) {
        for (size_t k = 0; k < K; k++) {
            double x, xi, y, yi;
            ndt_get(pa, k, dta, &x, &xi);
            ndt_get(pb, k, dtb, &y, &yi);
            double t = x * y;
            if (x != 0.0 && y != 0.0 && fabs(t) < DBL_MIN) return true;
        }
    }
    return false;
}

/* A machine-typed LinkedList vector's slots as the raw buffer
 * dot_machine_buf would make of its leaves; false for anything else. */
static bool dot_typed_ll_buf(const Expr* op, NDType* dt, void** buf) {
    if (op->type != EXPR_LINKEDLIST) return false;
    const LinkedList* ll = op->data.llist;
    LLKind k = ll_kind(ll);
    if (k != LL_I64 && k != LL_REAL && k != LL_CPLX) return false;
    int64_t n = ll_length(ll);
    *buf = malloc(ll_slot_size(ll) * (size_t)n);
    ll_gather(ll, 0, n, *buf);
    *dt = k == LL_I64 ? NDT_INT64 : k == LL_REAL ? NDT_FLOAT64 : NDT_COMPLEX64;
    return true;
}

static Expr* dot_ll(Expr* a, Expr* b, bool* error_printed) {
    int64_t dimsA[64], dimsB[64];
    int rankA = ll_tensor_dims(a, dimsA, 64);
    int rankB = ll_tensor_dims(b, dimsB, 64);
    if (rankA <= 0 || rankB <= 0) return NULL;
    /* Two machine vectors (typed LinkedLists or packed): the slots straight
     * into the packed path's inner product, no leaf boxed. */
    if (rankA == 1 && rankB == 1 && dimsA[0] == dimsB[0] && dimsA[0] > 0) {
        NDType dta, dtb;
        void *pa = NULL, *pb = NULL;
        bool okA = dot_typed_ll_buf(a, &dta, &pa) ||
                   (is_ndarray(a) && dot_machine_buf(a, NULL, (size_t)dimsA[0], &dta, &pa));
        bool okB = okA && (dot_typed_ll_buf(b, &dtb, &pb) ||
                   (is_ndarray(b) && dot_machine_buf(b, NULL, (size_t)dimsB[0], &dtb, &pb)));
        if (okA && okB) {
            void* out = NULL;
            NDType dtc = NDT_FLOAT64;
            bool shape_error = false;
#ifdef USE_LAPACK
            if (dta == NDT_FLOAT64 && dtb == NDT_FLOAT64)
                out = nd_blas_buf((const double*)pa, 1, dimsA, (const double*)pb, 1, dimsB);
#endif
            if (!out) out = nd_dot2_buf(pa, dta, 1, dimsA, pb, dtb, 1, dimsB, &dtc, &shape_error);
            if (out && dot_raw_degenerate(out, dtc, 1, pa, dta, pb, dtb, (size_t)dimsA[0], true)) {
                free(out);
                out = NULL;
            }
            free(pa);
            free(pb);
            if (out) {
                Expr* r = ndarray_buffer_element_to_expr(out, 0, dtc);
                free(out);
                return r;
            }
        } else {
            free(pa);
            free(pb);
        }
    }
    if (dimsA[rankA - 1] != dimsB[0]) {
        if (!*error_printed) {
            char* a_str = expr_to_string(a);
            char* b_str = expr_to_string(b);
            mth_message("Dot", "dotsh", "Tensors %s and %s have incompatible shapes.", a_str, b_str);
            free(a_str);
            free(b_str);
            *error_printed = true;
        }
        return NULL;
    }
    int64_t NA = 1, NB = 1;
    for (int i = 0; i < rankA; i++) NA *= dimsA[i];
    for (int i = 0; i < rankB; i++) NB *= dimsB[i];
    LLLeaves LA, LB;
    if (!ll_leaves_nest(&LA, a, rankA, dimsA) || !ll_leaves_nest(&LB, b, rankB, dimsB)) return NULL;
    bool outer_ll = a->type == EXPR_LINKEDLIST || b->type == EXPR_LINKEDLIST;
    int rankC = rankA + rankB - 2;
    int64_t dimsC[64];
    for (int i = 0; i < rankA - 1; i++) dimsC[i] = dimsA[i];
    for (int i = 0; i < rankB - 1; i++) dimsC[rankA - 1 + i] = dimsB[i + 1];
    int64_t NC = 1;
    for (int i = 0; i < rankC; i++) NC *= dimsC[i];
    bool lvl[64];
    for (int i = 0; i < 64; i++) lvl[i] = false;
    lvl[0] = outer_ll;

    /* machine operands: the packed path's kernels on raw buffers */
    NDType dta, dtb;
    void *pa = NULL, *pb = NULL;
    if (rankA <= 2 && rankB <= 2 && NA > 0 && NB > 0 &&
        dot_machine_buf(a, &LA, (size_t)NA, &dta, &pa) &&
        dot_machine_buf(b, &LB, (size_t)NB, &dtb, &pb)) {
        void* out = NULL;
        NDType dtc = NDT_FLOAT64;
        bool shape_error = false;
#ifdef USE_LAPACK
        if (dta == NDT_FLOAT64 && dtb == NDT_FLOAT64)
            out = nd_blas_buf((const double*)pa, rankA, dimsA, (const double*)pb, rankB, dimsB);
#endif
        if (!out) out = nd_dot2_buf(pa, dta, rankA, dimsA, pb, dtb, rankB, dimsB, &dtc, &shape_error);
        if (out && dot_raw_degenerate(out, dtc, (size_t)NC, pa, dta, pb, dtb,
                                      (size_t)dimsA[rankA - 1], rankC == 0)) {
            free(out);
            out = NULL;
        }
        free(pa);
        free(pb);
        pa = pb = NULL;
        if (out) {
            Expr* r;
            if (rankC == 0) {
                r = ndarray_buffer_element_to_expr(out, 0, dtc);
            } else if (rankC == 1 && outer_ll) {
                /* straight into the LinkedList's typed slots */
                r = expr_new_linkedlist(ll_from_buffer(dtc == NDT_INT64 ? LL_I64 :
                                                       dtc == NDT_FLOAT64 ? LL_REAL : LL_CPLX,
                                                       out, NC));
            } else if (!outer_ll) {
                void* dst = NULL;
                Expr* nd = ndbuild_open(rankC, dimsC, dtc, &dst);
                if (nd) {
                    memcpy(dst, out, ndt_elem_size(dtc) * (size_t)NC);
                    r = nd;
                } else {
                    Expr** lv = malloc(sizeof(Expr*) * (size_t)NC);
                    for (int64_t i = 0; i < NC; i++) lv[i] = ndarray_buffer_element_to_expr(out, (size_t)i, dtc);
                    r = ll_tensor_build(dimsC, rankC, lv, NULL);
                    free(lv);
                }
            } else {
                /* a LinkedList of machine rows, each built from the buffer */
                int64_t rows = dimsC[0], w = NC / (rows ? rows : 1);
                LinkedList* ll = ll_new();
                size_t es = ndt_elem_size(dtc);
                for (int64_t i = 0; i < rows; i++) {
                    void* dst = NULL;
                    int64_t rd[1] = { w };
                    Expr* row = rankC == 2 ? ndbuild_open(1, rd, dtc, &dst) : NULL;
                    if (row) memcpy(dst, (char*)out + es * (size_t)(i * w), es * (size_t)w);
                    else {
                        Expr** lv = malloc(sizeof(Expr*) * (size_t)(w ? w : 1));
                        for (int64_t j = 0; j < w; j++)
                            lv[j] = ndarray_buffer_element_to_expr(out, (size_t)(i * w + j), dtc);
                        row = ll_tensor_build(dimsC + 1, rankC - 1, lv, NULL);
                        free(lv);
                    }
                    ll_push_back(ll, row);
                }
                r = expr_new_linkedlist(ll);
            }
            free(out);
            return r;
        }
    }
    free(pa);
    free(pb);
    int64_t R = 1, S = 1, K = dimsA[rankA - 1];
    for (int i = 0; i < rankA - 1; i++) R *= dimsA[i];
    for (int i = 1; i < rankB; i++) S *= dimsB[i];
    Expr** flatC = dot_generic_leaves(&LA, &LB, R, K, S);
    Expr* result = ll_tensor_build(dimsC, rankC, flatC, lvl);
    free(flatC);
    return result;
}

Expr* builtin_dot(Expr* res) {
    if (res->type != EXPR_FUNCTION) return NULL;
    size_t count = res->data.function.arg_count;
    if (count == 0) return NULL;
    if (count == 1) return expr_copy(res->data.function.args[0]);

    Expr** new_args = malloc(sizeof(Expr*) * count);
    for (size_t i=0; i<count; i++) new_args[i] = expr_copy(res->data.function.args[i]);
    size_t new_count = count;

    bool changed = false;
    bool error_printed = false;
    for (size_t i = 0; i < new_count - 1; i++) {
        Expr* a = new_args[i];
        Expr* b = new_args[i+1];

        int64_t dA[64], dB[64];
        if (ll_has_ll_level1(a) || ll_has_ll_level1(b)) {
            /* a LinkedList operand: its leaves from the slots (dot_ll) */
            Expr* d = dot_ll(a, b, &error_printed);
            if (d) {
                expr_free(a);
                expr_free(b);
                new_args[i] = d;
                for (size_t j = i + 2; j < new_count; j++) new_args[j - 1] = new_args[j];
                new_count--;
                changed = true;
                i--;
            } else if (error_printed) {
                for (size_t j = 0; j < new_count; j++) expr_free(new_args[j]);
                free(new_args);
                return NULL;
            }
            continue;
        }
        int ra = a->type == EXPR_NDARRAY ? 1 : get_tensor_dims(a, dA);
        int rb = b->type == EXPR_NDARRAY ? 1 : get_tensor_dims(b, dB);
        /* A ragged List operand (rank -1) is the reference's Dot::rect, once
         * per call; a non-List one (rank 0) stays unevaluated silently. */
        if ((ra < 0 || rb < 0) && !error_printed) {
            mth_message("Dot", "rect", "Nonrectangular tensor encountered.");
            error_printed = true;
        }
        bool a_is_tensor = ra > 0;
        bool b_is_tensor = rb > 0;
        if (a_is_tensor && b_is_tensor) {
            Expr* d = dot2(a, b, &error_printed);
            if (d) {
                expr_free(a);
                expr_free(b);
                new_args[i] = d;
                for (size_t j = i + 2; j < new_count; j++) {
                    new_args[j - 1] = new_args[j];
                }
                new_count--;
                changed = true;
                i--; // re-check the new element at index i with i+1 (which shifted)
                if (i == (size_t)-1) i = 0; // In case we backed up past 0 (wait, i-- makes i=2^64-1, then i++ in loop makes it 0, correct)
            } else if (error_printed) {
                for (size_t j=0; j<new_count; j++) expr_free(new_args[j]);
                free(new_args);
                return NULL;
            }
        }
    }

    if (!changed) {
        for (size_t j=0; j<new_count; j++) expr_free(new_args[j]);
        free(new_args);
        return NULL;
    }

    Expr* final_res;
    if (new_count == 1) {
        final_res = new_args[0];
    } else {
        final_res = expr_new_function(expr_new_symbol(SYM_Dot), new_args, new_count);
    }

    free(new_args);
    return final_res;
}
