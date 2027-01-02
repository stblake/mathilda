/* Mathilda — ListConvolve / ListCorrelate.
 *
 * See convolutions.h for the high-level description.
 *
 * With kernel K_r and list a_s:
 *   ListConvolve  computes  Sum_r K_r a_{s-r}
 *   ListCorrelate computes  Sum_r K_r a_{s+r}
 * over the alignment window fixed by the overhang parameters {kL, kR}.
 *
 * Alignment (derived to match the Wolfram Language). Per axis, normalise kL,kR
 * to positive kernel indices KL,KR in 1..m (a negative k maps to m+1+k), with a
 * single integer k meaning {k,k}. For output element t (1-based, 1..L) and
 * kernel element r (1-based, 1..m) the list index touched is
 *
 *   correlate: j = (t - KL) + r,   L = n + KL - KR
 *   convolve:  j = (t + KL) - r,   L = n - KL + KR
 *
 * result[t] = h( g(K_r, listval(j)) for r=1..m ), default g=Times, h=Plus, with
 * the h-arguments ordered by ascending j. listval(j) resolves out-of-range j via
 * the padding: cyclic list (default), a constant, a cyclic pad list, or empty
 * (the missing list factor is dropped, giving a single-argument g term).
 *
 * A fully general direct engine handles every case (symbolic / exact / numeric,
 * every padding and overhang, generalized g/h, and n dimensions). For large
 * numeric inputs with the default Times/Plus a separable FFT fast path is used
 * instead — FFTW for machine precision and the MPFR FFT for arbitrary precision,
 * in both 1-D and n-D (see fourier.h for the shared primitives). The fast path
 * materialises the padded list over the exact index window it needs, which
 * reduces every padding mode to a plain linear convolution computed by a
 * zero-padded FFT product; it then slices out the L outputs. */

#include "message.h"   /* mth_message: klist */
#include "print.h"     /* expr_to_string */
#include "convolutions.h"
#include "signal/sig_fir.h"
#include "signal/sig_fft.h"
#include "linkedlist.h"
#include "sym_names.h"
#include "symtab.h"
#include "attr.h"
#include "eval.h"
#include "common.h"
#include "arithmetic.h"
#include "numeric.h"
#include "fourier.h"
#include "ndarray.h"          /* packed operands read their buffer directly */
#include "ndarray_internal.h"
#include "pack.h"             /* ndbuild_open: packed integer results */
#include <gmp.h>
#ifdef USE_FLINT
#include <flint/fmpz.h>
#include <flint/fmpz_poly.h>
#endif

#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <float.h>

#ifdef USE_MPFR
#include "numeric_complex.h"
#include <mpfr.h>
#endif

#define CONV_MAX_RANK 8
/* Below this much direct work (prod(L) * prod(m)) small numeric inputs go
 * through the direct engine — the FFT setup/roundoff is not worth it. */
#define CONV_FFT_MIN_WORK 4096

/* ==================================================================== *
 *  Small helpers
 * ==================================================================== */

static int64_t floormod(int64_t a, int64_t m) {
    int64_t r = a % m;
    if (r < 0) r += m;
    return r;
}

/* Build Head[args...] and free the args array (elements are adopted). If
 * `custom` is non-NULL it is copied as the head, else `def_sym` is used. */
static Expr* mk_head_fn(const char* def_sym, const Expr* custom, Expr** args, size_t n) {
    Expr* head = custom ? expr_copy((Expr*)custom) : expr_new_symbol(def_sym);
    Expr* r = expr_new_function(head, args, n);
    free(args);
    return r;
}

static void row_major_strides(const int64_t* dims, int rank, int64_t* strides) {
    strides[rank - 1] = 1;
    for (int i = rank - 2; i >= 0; i--) strides[i] = strides[i + 1] * dims[i + 1];
}

/* Row-major rebuild of a nested list from row-major leaves (ownership in). */
static Expr* build_nested(Expr** leaves, const int64_t* dims, int rank,
                          int level, size_t* idx);

/* Extract one numeric leaf as a machine complex; false for anything non-numeric. */
static bool leaf_to_cdouble(const Expr* e, double* re, double* im) {
    if (!e) return false;
    switch (e->type) {
        case EXPR_INTEGER: *re = (double)e->data.integer; *im = 0.0; return true;
        case EXPR_REAL:    *re = e->data.real;            *im = 0.0; return true;
        case EXPR_BIGINT:  *re = numeric_mpz_to_double(e->data.bigint); *im = 0.0; return true;
#ifdef USE_MPFR
        case EXPR_MPFR:    *re = mpfr_get_d(e->data.mpfr, MPFR_RNDN); *im = 0.0; return true;
#endif
        default: break;
    }
    int64_t rn, rd;
    if (is_rational(e, &rn, &rd)) { *re = (double)rn / (double)rd; *im = 0.0; return true; }
    Expr *cr, *ci;
    if (is_complex((Expr*)e, &cr, &ci)) {
        double r1, i1, r2, i2;
        if (!leaf_to_cdouble(cr, &r1, &i1)) return false;
        if (!leaf_to_cdouble(ci, &r2, &i2)) return false;
        *re = r1 - i2;
        *im = i1 + r2;
        return true;
    }
    return false;
}

/* ==================================================================== *
 *  Rectangular nested-list shape
 * ==================================================================== */

static bool nest_verify(const Expr* e, const int64_t* dims, int level, int rank) {
    if (level == rank) return !head_is(e, SYM_List);
    if (!head_is(e, SYM_List)) return false;
    if ((int64_t)e->data.function.arg_count != dims[level]) return false;
    for (size_t i = 0; i < e->data.function.arg_count; i++)
        if (!nest_verify(e->data.function.args[i], dims, level + 1, rank)) return false;
    return true;
}

/* Fill dims for a rectangular nested List of scalar leaves. false if ragged,
 * not a List, or deeper than CONV_MAX_RANK. */
static bool nest_dims(const Expr* e, int64_t* dims, int* rank_out) {
    int rank = 0;
    const Expr* cur = e;
    while (head_is(cur, SYM_List)) {
        if (rank >= CONV_MAX_RANK) return false;
        dims[rank++] = (int64_t)cur->data.function.arg_count;
        if (cur->data.function.arg_count == 0) { *rank_out = rank; return true; }
        cur = cur->data.function.args[0];
    }
    if (rank == 0) return false;
    *rank_out = rank;
    return nest_verify(e, dims, 0, rank);
}

/* Is `e` a nest of Lists rectangular to depth `rank` (the parts below are
 * not looked at)?  The dims are read down the first-element spine. */
static bool nest_prefix_verify(const Expr* e, const int64_t* dims, int level, int rank) {
    if (level == rank) return true;
    if (!head_is(e, SYM_List)) return false;
    if ((int64_t)e->data.function.arg_count != dims[level]) return false;
    for (size_t i = 0; i < e->data.function.arg_count; i++)
        if (!nest_prefix_verify(e->data.function.args[i], dims, level + 1, rank)) return false;
    return true;
}

static bool nest_prefix_dims(const Expr* e, int rank, int64_t* dims) {
    if (rank < 1 || rank > CONV_MAX_RANK) return false;
    const Expr* cur = e;
    for (int k = 0; k < rank; k++) {
        if (!head_is(cur, SYM_List) || cur->data.function.arg_count == 0) return false;
        dims[k] = (int64_t)cur->data.function.arg_count;
        cur = cur->data.function.args[0];
    }
    return nest_prefix_verify(e, dims, 0, rank);
}

static void nest_flatten(const Expr* e, int level, int rank, Expr** out, size_t* idx) {
    if (level == rank) { out[(*idx)++] = (Expr*)e; return; }
    for (size_t i = 0; i < e->data.function.arg_count; i++)
        nest_flatten(e->data.function.args[i], level + 1, rank, out, idx);
}

/* Shape of a convolution operand, from either representation. An NDArray
 * already carries its rank and dims; a nested List has to be verified
 * rectangular and measured. */
static bool conv_operand_dims(const Expr* e, int64_t* dims, int* rank_out) {
    if (ll_has_ll_level1(e)) {
        /* a LinkedList level: the nest measured through its slots */
        int r = ll_tensor_dims(e, dims, CONV_MAX_RANK);
        if (r < 1) return false;
        *rank_out = r;
        return true;
    }
    if (is_ndarray(e)) {
        int r = e->data.ndarray.rank;
        if (r < 1 || r > CONV_MAX_RANK) return false;
        for (int i = 0; i < r; i++) dims[i] = e->data.ndarray.dims[i];
        *rank_out = r;
        return true;
    }
    return nest_dims(e, dims, rank_out);
}

/* ==================================================================== *
 *  Convolution specification
 * ==================================================================== */

typedef enum { PAD_LIST, PAD_CONST, PAD_EMPTY } PadKind;

typedef struct {
    ConvMode mode;
    int      rank;
    int64_t  kdims[CONV_MAX_RANK];   /* kernel dims */
    int64_t  ldims[CONV_MAX_RANK];   /* list dims */
    int64_t  Ldims[CONV_MAX_RANK];   /* output dims */
    int64_t  KL[CONV_MAX_RANK];      /* normalised positive kernel indices */
    int64_t  KR[CONV_MAX_RANK];
    int64_t  kstride[CONV_MAX_RANK];
    int64_t  lstride[CONV_MAX_RANK];
    Expr**   ker_leaves;             /* borrowed, row-major; NULL if ker_arr */
    Expr**   list_leaves;            /* borrowed, row-major; NULL if list_arr */
    /* Packed operands. An NDArray IS a row-major machine buffer already, so the
     * leaf array it would have been flattened into is pure overhead: one boxed
     * Expr per pixel on the way in, and another on the way out. Non-NULL here
     * means "read this buffer instead of those leaves" -- see convnum_operand. */
    const Expr* ker_arr;
    const Expr* list_arr;
    const Expr* pad_arr;
    bool     want_packed;            /* an operand was packed -> emit a buffer */

    PadKind  pad_kind;
    bool     cyclic_default;         /* padding absent => list treated cyclic */
    Expr*    pad_scalar;             /* PAD_CONST (borrowed) */
    int64_t  pdims[CONV_MAX_RANK];   /* PAD_LIST */
    int64_t  pstride[CONV_MAX_RANK];
    Expr**   pad_leaves;             /* PAD_LIST (borrowed); NULL if pad_arr */

    const Expr* g_head;              /* NULL => Times */
    const Expr* h_head;              /* NULL => Plus */
    /* With a LinkedList operand the leaves are read on demand from the nests
     * (ll_leaf) instead of the borrowed arrays above. */
    bool     use_L;
    LLLeaves kL, lL, pL;
    bool     out_ll;                 /* answer with a LinkedList outer level */
} ConvSpec;

/* Leaf i of the kernel / list / padding as a new reference. */
static Expr* cv_get(const ConvSpec* s, Expr** arr, const LLLeaves* L, int64_t i) {
    if (!s->use_L) return expr_copy(arr[i]);
    bool o;
    Expr* e = ll_leaf(L, i, &o);
    return o ? e : expr_copy(e);
}
#define cv_ker(s, i)  cv_get((s), (s)->ker_leaves, &(s)->kL, (i))
#define cv_list(s, i) cv_get((s), (s)->list_leaves, &(s)->lL, (i))
#define cv_pad(s, i)  cv_get((s), (s)->pad_leaves, &(s)->pL, (i))

/* Per-axis list index touched by output t and kernel r (1-based). */
static int64_t axis_j(const ConvSpec* s, int ax, int64_t t, int64_t r) {
    return (s->mode == CONV_MODE_CORRELATE) ? (t - s->KL[ax]) + r
                                            : (t + s->KL[ax]) - r;
}

/* Resolve the list value at multi-index jvec. Returns a new reference, or
 * NULL with *dropped = true when the position is out of range under empty
 * padding (the list factor is dropped from the term). */
static Expr* listval_leaf(const ConvSpec* s, const int64_t* jvec, bool* dropped) {
    *dropped = false;
    bool inrange = true;
    for (int ax = 0; ax < s->rank; ax++)
        if (jvec[ax] < 1 || jvec[ax] > s->ldims[ax]) { inrange = false; break; }
    if (inrange) {
        int64_t flat = 0;
        for (int ax = 0; ax < s->rank; ax++) flat += (jvec[ax] - 1) * s->lstride[ax];
        return cv_list(s, flat);
    }
    if (s->pad_kind == PAD_EMPTY) { *dropped = true; return NULL; }
    if (s->pad_kind == PAD_CONST) return expr_copy(s->pad_scalar);
    /* PAD_LIST */
    int64_t flat = 0;
    for (int ax = 0; ax < s->rank; ax++) {
        int64_t P = s->pdims[ax], j = jvec[ax], n = s->ldims[ax], idx;
        if (s->cyclic_default || s->rank > 1) {
            idx = floormod(j - 1, P);
        } else { /* explicit 1-D pad list: independent left/right tilings */
            idx = (j > n) ? floormod(j - n - 1, P) : floormod(j - 1, P);
        }
        flat += idx * s->pstride[ax];
    }
    return cv_pad(s, flat);
}

/* Numeric sibling of listval_leaf: resolve the list value at jvec straight to a
 * machine complex, reading a packed operand's buffer where there is one. Returns
 * false only for a leaf that is not machine-numeric (the caller abandons the
 * fast path); *dropped marks the empty-padding out-of-range case, for which the
 * value is left at zero and the caller drops the term. */
static bool listval_value(const ConvSpec* s, const int64_t* jvec,
                          double* re, double* im, bool* dropped) {
    *re = 0.0; *im = 0.0;
    if (!s->list_arr && !s->pad_arr) {
        Expr* v = listval_leaf(s, jvec, dropped);
        if (*dropped) return true;
        bool ok = v && leaf_to_cdouble(v, re, im);
        expr_free(v);
        return ok;
    }
    *dropped = false;
    bool inrange = true;
    for (int ax = 0; ax < s->rank; ax++)
        if (jvec[ax] < 1 || jvec[ax] > s->ldims[ax]) { inrange = false; break; }
    if (inrange) {
        int64_t flat = 0;
        for (int ax = 0; ax < s->rank; ax++) flat += (jvec[ax] - 1) * s->lstride[ax];
        if (s->list_arr) {
            ndt_get(s->list_arr->data.ndarray.data, (size_t)flat,
                    s->list_arr->data.ndarray.dtype, re, im);
            return true;
        }
        Expr* v = cv_list(s, flat);
        bool ok = leaf_to_cdouble(v, re, im);
        expr_free(v);
        return ok;
    }
    if (s->pad_kind == PAD_EMPTY) { *dropped = true; return true; }
    if (s->pad_kind == PAD_CONST) return leaf_to_cdouble(s->pad_scalar, re, im);
    int64_t flat = 0;
    for (int ax = 0; ax < s->rank; ax++) {
        int64_t P = s->pdims[ax], j = jvec[ax], n = s->ldims[ax], idx;
        if (s->cyclic_default || s->rank > 1) idx = floormod(j - 1, P);
        else idx = (j > n) ? floormod(j - n - 1, P) : floormod(j - 1, P);
        flat += idx * s->pstride[ax];
    }
    if (s->pad_arr) {
        ndt_get(s->pad_arr->data.ndarray.data, (size_t)flat,
                s->pad_arr->data.ndarray.dtype, re, im);
        return true;
    }
    Expr* v = cv_pad(s, flat);
    bool ok = leaf_to_cdouble(v, re, im);
    expr_free(v);
    return ok;
}

/* ==================================================================== *
 *  Direct engine (all cases)
 * ==================================================================== */

/* Build one g-term for a fully chosen kernel multi-index rvec at output tvec. */
static Expr* make_term(const ConvSpec* s, const int64_t* tvec, const int64_t* rvec) {
    int64_t jvec[CONV_MAX_RANK];
    int64_t kflat = 0;
    for (int ax = 0; ax < s->rank; ax++) {
        jvec[ax] = axis_j(s, ax, tvec[ax], rvec[ax]);
        kflat += (rvec[ax] - 1) * s->kstride[ax];
    }
    Expr* kleaf = cv_ker(s, kflat);
    bool dropped;
    Expr* val = listval_leaf(s, jvec, &dropped);
    if (dropped) {
        Expr** ga = malloc(sizeof(Expr*));
        ga[0] = kleaf;
        return mk_head_fn(SYM_Times, s->g_head, ga, 1);
    }
    Expr** ga = malloc(2 * sizeof(Expr*));
    ga[0] = kleaf;
    ga[1] = val;
    return mk_head_fn(SYM_Times, s->g_head, ga, 2);
}

/* Combine terms with h, nested by kernel axis, ordered by ascending list index
 * j on each axis (ascending r for correlate, descending r for convolve). */
static Expr* combine_axis(const ConvSpec* s, const int64_t* tvec, int kax, int64_t* rvec) {
    if (kax == s->rank) return make_term(s, tvec, rvec);
    int64_t m = s->kdims[kax];
    Expr** terms = malloc((size_t)m * sizeof(Expr*));
    for (int64_t idx = 0; idx < m; idx++) {
        int64_t r = (s->mode == CONV_MODE_CORRELATE) ? (idx + 1) : (m - idx);
        rvec[kax] = r;
        terms[idx] = combine_axis(s, tvec, kax + 1, rvec);
    }
    return mk_head_fn(SYM_Plus, s->h_head, terms, (size_t)m);
}

/* Recurse over the output multi-index, building the nested result list. */
static Expr* build_output(const ConvSpec* s, int oax, int64_t* tvec) {
    if (oax == s->rank) {
        /* Zeroed, not merely declared: combine_axis fills rvec[kax] on the way
         * down and make_term reads all `rank` entries at the bottom, so every
         * slot IS written before use -- but the recursion hides that from the
         * optimiser, which warns. Cheap enough to just be obviously correct. */
        int64_t rvec[CONV_MAX_RANK] = {0};
        return eval_and_free(combine_axis(s, tvec, 0, rvec));
    }
    int64_t L = s->Ldims[oax];
    Expr** els = malloc((size_t)L * sizeof(Expr*));
    for (int64_t t = 1; t <= L; t++) {
        tvec[oax] = t;
        els[t - 1] = build_output(s, oax + 1, tvec);
    }
    if (oax == 0 && s->out_ll) {                 /* straight into a LinkedList */
        LinkedList* ll = ll_new();
        for (int64_t t = 0; t < L; t++) ll_push_back(ll, els[t]);
        free(els);
        return expr_new_linkedlist(ll);
    }
    return mk_head_fn(SYM_List, NULL, els, (size_t)L);
}

static Expr* conv_direct(const ConvSpec* s) {
    int64_t tvec[CONV_MAX_RANK];
    return build_output(s, 0, tvec);
}

/* ==================================================================== *
 *  Direct numeric engine (default Times/Plus, inexact numeric data)
 *
 *  A tight O(L*m) complex sum with no Expr allocation or evaluator round
 *  trip — the fast path for numeric inputs below the FFT threshold. Returns
 *  NULL (fall back to the general engine) if any leaf is not directly
 *  representable as a machine complex (e.g. a symbolic constant like Pi).
 * ==================================================================== */

static Expr* num_leaf(double re, double im, bool any_complex) {
    if (!any_complex) return expr_new_real(re);
    if (fabs(im) <= 16.0 * DBL_EPSILON * (fabs(re) + fabs(im))) return expr_new_real(re);
    return make_complex(expr_new_real(re), expr_new_real(im));
}

/*
 * The numeric image of a ConvSpec: every leaf converted to a machine complex
 * ONCE, so the accumulation loop is arithmetic and indexing only.
 *
 * The loop below runs (output elements) x (kernel elements) times -- 26 million
 * for a 1024^2 image and a 5x5 kernel -- and it used to call leaf_to_cdouble on
 * BOTH operands on every one of those iterations. The kernel is the worse of
 * the two: 25 leaves, re-parsed out of their Expr nodes 1.04 million times
 * each. Converting up front is O(list + kernel) instead of O(product).
 */
typedef struct {
    double *kr, *ki;    /* kernel, mtot entries */
    double *lr, *li;    /* list, ltot entries */
    double *pr, *pi;    /* explicit pad list, ptot entries (PAD_LIST only) */
    double  sr, si;     /* pad scalar (PAD_CONST only) */
} ConvNum;

static void convnum_free(ConvNum* c) {
    free(c->kr); free(c->ki); free(c->lr); free(c->li); free(c->pr); free(c->pi);
    memset(c, 0, sizeof(*c));
}

/* Convert `n` leaves into a fresh (re, im) pair of arrays. false if any leaf is
 * not machine-numeric -- the caller then abandons the fast path entirely, which
 * is the same outcome the old per-iteration check produced. */
static bool convnum_leaves(const ConvSpec* s, Expr** arr, const LLLeaves* L, int64_t n,
                           double** re, double** im) {
    *re = malloc((size_t)(n ? n : 1) * sizeof(double));
    *im = malloc((size_t)(n ? n : 1) * sizeof(double));
    if (!*re || !*im) return false;
    const LinkedList* ll = s->use_L && L->rank == 1 && L->nest &&
                           L->nest->type == EXPR_LINKEDLIST ? L->nest->data.llist : NULL;
    if (ll && ll_kind(ll) == LL_REAL && ll_length(ll) == n) {   /* slots copied */
        ll_gather(ll, 0, n, *re);
        memset(*im, 0, (size_t)n * sizeof(double));
        return true;
    }
    for (int64_t i = 0; i < n; i++) {
        Expr* e = cv_get(s, arr, L, i);
        bool ok = leaf_to_cdouble(e, &(*re)[i], &(*im)[i]);
        expr_free(e);
        if (!ok) return false;
    }
    return true;
}

/* Fill (re, im) from an NDArray buffer -- the packed analogue of
 * convnum_leaves. Always succeeds for a real or complex dtype: a machine buffer
 * cannot hold a leaf that is not machine-numeric, which is the only thing the
 * leaf version can fail on. */
static bool convnum_ndarray(const Expr* a, int64_t n, double** re, double** im) {
    *re = malloc((size_t)(n ? n : 1) * sizeof(double));
    *im = malloc((size_t)(n ? n : 1) * sizeof(double));
    if (!*re || !*im) return false;
    NDType dt = a->data.ndarray.dtype;
    if (dt == NDT_FLOAT64) {
        memcpy(*re, a->data.ndarray.data, (size_t)n * sizeof(double));
        memset(*im, 0, (size_t)n * sizeof(double));
        return true;
    }
    for (int64_t i = 0; i < n; i++)
        ndt_get(a->data.ndarray.data, (size_t)i, dt, &(*re)[i], &(*im)[i]);
    return true;
}

/* One operand's numeric image, from whichever representation it arrived in. */
static bool convnum_operand(const Expr* arr, const ConvSpec* s, Expr** leaves,
                            const LLLeaves* L, int64_t n, double** re, double** im) {
    return arr ? convnum_ndarray(arr, n, re, im)
               : convnum_leaves(s, leaves, L, n, re, im);
}

/* The result of a machine convolution over packed input, as a buffer.
 * Real values only -- a complex result keeps the nested-List shape, which is
 * what the List path produces for it too. */
static Expr* build_nested(Expr** leaves, const int64_t* dims, int rank,
                          int level, size_t* idx);
/* The engines' row-major results as the answer: nested Lists, or with a
 * LinkedList outer level built directly (out_ll). */
static Expr* conv_build(const ConvSpec* s, Expr** leaves, size_t* idx) {
    if (!s->out_ll) return build_nested(leaves, s->Ldims, s->rank, 0, idx);
    bool lvl[CONV_MAX_RANK] = { false };
    lvl[0] = true;
    return ll_tensor_build(s->Ldims, s->rank, leaves, lvl);
}

static Expr* conv_pack_result(const ConvSpec* s, const double* vals, int64_t n) {
    double* out = malloc((size_t)(n ? n : 1) * sizeof(double));
    if (!out) return NULL;
    memcpy(out, vals, (size_t)n * sizeof(double));
    const Expr* like = s->list_arr ? s->list_arr : s->ker_arr;
    return expr_new_ndarray_like(like, s->rank, s->Ldims, out, NDT_FLOAT64);
}

/*
 * Which engine is cheaper -- a COST COMPARISON, not a size threshold.
 *
 * The rule used to be "total work >= CONV_FFT_MIN_WORK => FFT", where the work
 * is (output elements) x (kernel elements). But that quantity is the cost of the
 * DIRECT engine; the FFT engine's cost does not depend on the kernel size at
 * all, so a threshold on it sends every large problem to the transform however
 * small its kernel. Image filtering is exactly that shape: a 1024^2 image with a
 * 5x5 kernel is 26 million multiply-adds direct, against three 1024^2 complex
 * transforms -- and it took the transforms, at 495 ms.
 *
 * Direct costs Ltot*mtot fused multiply-adds. FFT costs three transforms over
 * the padded shape, ~5*P*log2(P) flops each, on COMPLEX data with far worse
 * locality and two full-size temporaries. The weight below is deliberately
 * conservative (it under-charges the FFT), so the transform still wins wherever
 * it genuinely does; near the crossover the two are within a factor of two of
 * each other and the choice barely matters.
 */
#define CONV_FFT_WEIGHT 3.0

static bool conv_prefer_fft(const ConvSpec* s) {
    double direct = 1.0, ptot = 1.0;
    int lg = 0;
    for (int ax = 0; ax < s->rank; ax++) {
        direct *= (double)s->Ldims[ax] * (double)s->kdims[ax];
        /* The transform is taken over the linear-convolution length, rounded up
         * to a power of two -- close enough to what fft_window picks for a
         * decision that only has to get the order of magnitude right. */
        double need = (double)s->Ldims[ax] + (double)s->kdims[ax] - 1.0;
        double p = 1.0;
        while (p < need) { p *= 2.0; lg++; }
        ptot *= p;
    }
    if (lg < 1) lg = 1;
    return direct > CONV_FFT_WEIGHT * ptot * (double)lg;
}

/* Advance a 1-based row-major multi-index by one position. */
static void conv_odometer_next(int64_t* tvec, const int64_t* dims, int rank) {
    for (int ax = rank - 1; ax >= 0; ax--) {
        if (++tvec[ax] <= dims[ax]) return;
        tvec[ax] = 1;
    }
}

/* Rank-1, real, unpadded (the VALID region): the signal subsystem's FIR
 * engine, which picks the direct sum or real-to-complex overlap-save by cost.
 * The generic machine path reaches its FFT only past conv_prefer_fft, so the
 * plain ListConvolve[k, list] ran the O(n m) direct loop at every size (121 ms
 * for 10^6 x 1001; scipy's fftconvolve 62 ms). NULL to decline. */
static Expr* conv_fir_machine(const ConvSpec* s) {
    /* exactly the valid region: the padding (whatever its kind) is never read */
    if (s->rank != 1) return NULL;
    int64_t m = s->kdims[0], n = s->ldims[0];
    if (m < 1 || n < m || s->Ldims[0] != n - m + 1) return NULL;
    double* h = malloc((size_t)m * sizeof(double));
    double* x = malloc((size_t)n * sizeof(double));
    double* y = malloc((size_t)(n - m + 1) * sizeof(double));
    bool ok = h && x && y;
    for (int64_t o = 0; ok && o < m; o++) {
        double re, im = 0.0;
        if (s->ker_arr) ndt_get(s->ker_arr->data.ndarray.data, (size_t)o, s->ker_arr->data.ndarray.dtype, &re, &im);
        else { Expr* kl = cv_ker(s, o); ok = leaf_to_cdouble(kl, &re, &im); expr_free(kl); }
        if (im != 0.0) ok = false;
        /* correlation is convolution with the reversed kernel */
        h[s->mode == CONV_MODE_CORRELATE ? m - 1 - o : o] = re;
    }
    for (int64_t o = 0; ok && o < n; o++) {
        double re, im = 0.0;
        if (s->list_arr) ndt_get(s->list_arr->data.ndarray.data, (size_t)o, s->list_arr->data.ndarray.dtype, &re, &im);
        else ok = leaf_to_cdouble(s->list_leaves[o], &re, &im);
        if (im != 0.0) ok = false;
        x[o] = re;
    }
    ok = ok && sig_fir_valid(h, m, x, n, 1, y, 1);
    free(h); free(x);
    if (!ok) { free(y); return NULL; }
    int64_t L = n - m + 1;
    Expr* r;
    if (s->want_packed) {
        r = conv_pack_result(s, y, L);
    } else {
        Expr** leaves = malloc((size_t)(L ? L : 1) * sizeof(Expr*));
        for (int64_t o = 0; o < L; o++) leaves[o] = expr_new_real(y[o]);
        size_t idx = 0;
        r = conv_build(s, leaves, &idx);
        free(leaves);
    }
    free(y);
    return r;
}

/* Rank-2, real, the VALID region (an image filtered by a kernel, scipy
 * convolve2d / fftconvolve 'valid'). The generic engines are complex: the
 * direct one ran 5.6 10^7 multiply-adds at ~1.2 ns for a 512^2 image and a
 * 15 x 15 kernel (68 ms; scipy 7 ms), and its FFT is three complex power-of-
 * two transforms. Here the direct sum runs a kernel tap at a time over whole
 * output rows (contiguous, so it vectorises), and the transform is real and
 * 2-3-5-7-smooth: the valid part of a circular convolution of the image's own
 * size (rounded up to a smooth size) is the linear one. Cost picks. NULL to
 * decline. */
static Expr* conv_fir2d_machine(const ConvSpec* s) {
    if (s->rank != 2) return NULL;
    int64_t k1 = s->kdims[0], k2 = s->kdims[1], n1 = s->ldims[0], n2 = s->ldims[1];
    if (k1 < 1 || k2 < 1 || n1 < k1 || n2 < k2) return NULL;
    int64_t L1 = n1 - k1 + 1, L2 = n2 - k2 + 1;
    if (s->Ldims[0] != L1 || s->Ldims[1] != L2) return NULL;
    int64_t mk = k1 * k2, nx = n1 * n2;
    double* h = malloc((size_t)mk * sizeof(double));
    double* x = malloc((size_t)nx * sizeof(double));
    double* y = calloc((size_t)(L1 * L2), sizeof(double));
    bool ok = h && x && y;
    for (int64_t o = 0; ok && o < mk; o++) {
        double re, im = 0.0;
        if (s->ker_arr) ndt_get(s->ker_arr->data.ndarray.data, (size_t)o, s->ker_arr->data.ndarray.dtype, &re, &im);
        else { Expr* kl = cv_ker(s, o); ok = leaf_to_cdouble(kl, &re, &im); expr_free(kl); }
        if (im != 0.0) ok = false;
        /* correlation is convolution with the kernel reversed on both axes */
        h[s->mode == CONV_MODE_CORRELATE ? mk - 1 - o : o] = re;
    }
    for (int64_t o = 0; ok && o < nx; o++) {
        double re, im = 0.0;
        if (s->list_arr) ndt_get(s->list_arr->data.ndarray.data, (size_t)o, s->list_arr->data.ndarray.dtype, &re, &im);
        else ok = leaf_to_cdouble(s->list_leaves[o], &re, &im);
        if (im != 0.0) ok = false;
        x[o] = re;
    }
    if (!ok) { free(h); free(x); free(y); return NULL; }
    int64_t N1 = sig_fft_good_size(n1), N2 = sig_fft_good_size(n2);
    double direct = (double)L1 * (double)L2 * (double)mk;
    double fftc = 4.0 * (double)N1 * (double)N2 * log2((double)N1 * (double)N2 + 1.0);
    if (direct <= fftc) {
        /* y[i][j] = sum_{a,b} h[a][b] x[i + k1-1-a][j + k2-1-b] */
        for (int64_t i = 0; i < L1; i++) {
            double* yr = y + i * L2;
            for (int64_t a = 0; a < k1; a++) {
                const double* xr = x + (i + k1 - 1 - a) * n2;
                for (int64_t b = 0; b < k2; b++) {
                    double c = h[a * k2 + b];
                    const double* xs = xr + (k2 - 1 - b);
                    for (int64_t j = 0; j < L2; j++) yr[j] += c * xs[j];
                }
            }
        }
    } else {
        int64_t nb = N2 / 2 + 1;
        double* xp = sig_fft_alloc((size_t)(N1 * N2));
        double* hp = sig_fft_alloc((size_t)(N1 * N2));
        double* X = sig_fft_alloc((size_t)(N1 * nb) * 2);
        double* H = sig_fft_alloc((size_t)(N1 * nb) * 2);
        ok = xp && hp && X && H;
        if (ok) {
            memset(xp, 0, (size_t)(N1 * N2) * sizeof(double));
            memset(hp, 0, (size_t)(N1 * N2) * sizeof(double));
            for (int64_t i = 0; i < n1; i++) memcpy(xp + i * N2, x + i * n2, (size_t)n2 * sizeof(double));
            for (int64_t a = 0; a < k1; a++) memcpy(hp + a * N2, h + a * k2, (size_t)k2 * sizeof(double));
            sig_fft_r2c_2d(xp, X, N1, N2);
            sig_fft_r2c_2d(hp, H, N1, N2);
            for (int64_t q = 0; q < N1 * nb; q++) {
                double xr = X[2*q], xi = X[2*q+1], hr = H[2*q], hi = H[2*q+1];
                X[2*q] = xr * hr - xi * hi;
                X[2*q+1] = xr * hi + xi * hr;
            }
            sig_fft_c2r_2d(X, xp, N1, N2);
            double sc = 1.0 / ((double)N1 * (double)N2);
            for (int64_t i = 0; i < L1; i++)
                for (int64_t j = 0; j < L2; j++)
                    y[i * L2 + j] = xp[(i + k1 - 1) * N2 + (j + k2 - 1)] * sc;
        }
        sig_fft_free(xp); sig_fft_free(hp); sig_fft_free(X); sig_fft_free(H);
    }
    free(h); free(x);
    if (!ok) { free(y); return NULL; }
    int64_t L = L1 * L2;
    Expr* r;
    if (s->want_packed) {
        r = conv_pack_result(s, y, L);
    } else {
        Expr** leaves = malloc((size_t)(L ? L : 1) * sizeof(Expr*));
        for (int64_t o = 0; o < L; o++) leaves[o] = expr_new_real(y[o]);
        size_t idx = 0;
        r = conv_build(s, leaves, &idx);
        free(leaves);
    }
    free(y);
    return r;
}

static Expr* conv_direct_machine(const ConvSpec* s, bool any_complex) {
    const bool real_only = !any_complex;
    int64_t Ltot = 1;
    for (int ax = 0; ax < s->rank; ax++) Ltot *= s->Ldims[ax];
    int64_t mtot = 1, ltot = 1, ptot = 1;
    for (int ax = 0; ax < s->rank; ax++) mtot *= s->kdims[ax];
    for (int ax = 0; ax < s->rank; ax++) ltot *= s->ldims[ax];
    for (int ax = 0; ax < s->rank; ax++) ptot *= s->pdims[ax];

    ConvNum c;
    memset(&c, 0, sizeof(c));
    if (!convnum_operand(s->ker_arr, s, s->ker_leaves, &s->kL, mtot, &c.kr, &c.ki) ||
        !convnum_operand(s->list_arr, s, s->list_leaves, &s->lL, ltot, &c.lr, &c.li)) {
        convnum_free(&c);
        return NULL;
    }
    if (s->pad_kind == PAD_LIST) {
        if (!convnum_operand(s->pad_arr, s, s->pad_leaves, &s->pL, ptot, &c.pr, &c.pi)) {
            convnum_free(&c);
            return NULL;
        }
    } else if (s->pad_kind == PAD_CONST) {
        if (!leaf_to_cdouble(s->pad_scalar, &c.sr, &c.si)) {
            convnum_free(&c);
            return NULL;
        }
    }

    /* The kernel's multi-index per flat position, decomposed ONCE.
     *
     * `(kf / kstride[ax]) % kdims[ax]` is two 64-bit integer divisions, and it
     * sat in the innermost loop -- so a rank-2 convolution paid four divisions,
     * ~100 cycles, per multiply-add, and the direct engine ran at 46 ns per MAC
     * against the ~1 ns the arithmetic costs. The decomposition depends only on
     * kf, and there are mtot of those (25 for a 5x5 kernel), not Ltot*mtot. */
    int64_t* rv = malloc((size_t)(mtot ? mtot : 1) * CONV_MAX_RANK * sizeof(int64_t));
    if (!rv) { convnum_free(&c); return NULL; }
    for (int64_t kf = 0; kf < mtot; kf++)
        for (int ax = 0; ax < s->rank; ax++)
            rv[kf * CONV_MAX_RANK + ax] = (kf / s->kstride[ax]) % s->kdims[ax] + 1;

    /* A packed real result is written straight into a double array and handed to
     * expr_new_ndarray_like; only the List path needs one Expr per output. */
    const bool pack_out = s->want_packed && real_only;
    Expr** leaves = pack_out ? NULL : malloc((size_t)Ltot * sizeof(Expr*));
    double* vals = pack_out ? malloc((size_t)(Ltot ? Ltot : 1) * sizeof(double)) : NULL;
    if ((!leaves && !pack_out) || (pack_out && !vals)) {
        convnum_free(&c); free(rv); free(leaves); free(vals); return NULL;
    }
    /* Flat list offset per kernel position, for the INTERIOR case.
     *
     * axis_j is affine in r -- j = base_ax +/- (r - 1) -- so once an output is
     * known to touch no padding, the list index for kernel element kf is just
     * flat_base + koff[kf], with koff fixed for the whole sweep. That collapses
     * the innermost body from a per-axis index rebuild plus a range test plus a
     * padding branch down to one load and one multiply-add, which is what lets
     * the compiler vectorise it. The general body below still defines every
     * boundary output, so nothing about the ANSWER changes -- only the interior,
     * which is almost all of a large convolution, gets the short path. */
    int64_t* koff = malloc((size_t)(mtot ? mtot : 1) * sizeof(int64_t));
    if (!koff) { convnum_free(&c); free(rv); free(leaves); free(vals); return NULL; }
    const int64_t jdir = (s->mode == CONV_MODE_CORRELATE) ? 1 : -1;
    for (int64_t kf = 0; kf < mtot; kf++) {
        int64_t off = 0;
        for (int ax = 0; ax < s->rank; ax++)
            off += jdir * (rv[kf * CONV_MAX_RANK + ax] - 1) * s->lstride[ax];
        koff[kf] = off;
    }
    /* When koff is an arithmetic progression the interior body is a strided dot
     * product, and at stride +/-1 a contiguous one -- which is the shape a
     * compiler will vectorise and the koff[] indirection is not. Every rank-1
     * convolution is this case (lstride[0] == 1, so koff[kf] == +/-kf), and a
     * rank-1 filter over a signal is the common one: it was running at 6 ns per
     * multiply-add against the ~0.3 ns NumPy's np.convolve manages. */
    bool koff_affine = true;
    int64_t koff_step = 0;
    if (mtot > 1) {
        koff_step = koff[1] - koff[0];
        for (int64_t kf = 2; kf < mtot; kf++)
            if (koff[kf] - koff[kf - 1] != koff_step) { koff_affine = false; break; }
    }

    /* The output multi-index as an ODOMETER, not as (o / Lstr[ax]) % Ldims[ax].
     * That expression is a 64-bit integer division PER AXIS PER OUTPUT, ~20-40
     * cycles each, and the strides are runtime values so the compiler cannot
     * strength-reduce them. On a rank-1 filter it was the whole cost: 10^6
     * divisions swamping 5x10^6 multiply-adds, and the interior loop below --
     * already contiguous and vectorisable -- never got to show. Incrementing
     * costs one compare and one add on the fast axis. */
    int64_t tvec[CONV_MAX_RANK];
    for (int ax = 0; ax < s->rank; ax++) tvec[ax] = 1;
    for (int64_t o = 0; o < Ltot; o++) {
        /* Interior test: axis_j is monotonic in r, so the two extreme kernel
         * indices bracket every index this output touches. */
        bool interior = true;
        int64_t flat_base = 0;
        for (int ax = 0; ax < s->rank; ax++) {
            int64_t j1 = axis_j(s, ax, tvec[ax], 1);
            int64_t jm = axis_j(s, ax, tvec[ax], s->kdims[ax]);
            int64_t lo = j1 < jm ? j1 : jm, hi = j1 < jm ? jm : j1;
            if (lo < 1 || hi > s->ldims[ax]) { interior = false; break; }
            flat_base += (j1 - 1) * s->lstride[ax];
        }
        if (interior && real_only) {
            double ar = 0.0;
            if (koff_affine) {
                const double* lr = c.lr + flat_base + koff[0];
                if (koff_step == 1)
                    for (int64_t kf = 0; kf < mtot; kf++) ar += c.kr[kf] * lr[kf];
                else if (koff_step == -1)
                    for (int64_t kf = 0; kf < mtot; kf++) ar += c.kr[kf] * lr[-kf];
                else
                    for (int64_t kf = 0; kf < mtot; kf++) ar += c.kr[kf] * lr[kf * koff_step];
            } else {
                const double* lr = c.lr + flat_base;
                for (int64_t kf = 0; kf < mtot; kf++) ar += c.kr[kf] * lr[koff[kf]];
            }
            if (pack_out) vals[o] = ar;
            else          leaves[o] = num_leaf(ar, 0.0, any_complex);
            conv_odometer_next(tvec, s->Ldims, s->rank);
            continue;
        }

        double ar = 0.0, ai = 0.0;
        for (int64_t kf = 0; kf < mtot; kf++) {
            /* Index resolution mirrors listval_leaf exactly -- same range test,
             * same pad tiling -- but lands on a double array. */
            int64_t jvec[CONV_MAX_RANK];
            bool inrange = true;
            for (int ax = 0; ax < s->rank; ax++) {
                jvec[ax] = axis_j(s, ax, tvec[ax], rv[kf * CONV_MAX_RANK + ax]);
                if (jvec[ax] < 1 || jvec[ax] > s->ldims[ax]) inrange = false;
            }
            double kr = c.kr[kf], ki = c.ki[kf];
            double vr, vi;
            if (inrange) {
                int64_t flat = 0;
                for (int ax = 0; ax < s->rank; ax++)
                    flat += (jvec[ax] - 1) * s->lstride[ax];
                vr = c.lr[flat]; vi = c.li[flat];
            } else if (s->pad_kind == PAD_EMPTY) {
                ar += kr; if (!real_only) ai += ki;   /* Times[ker] = ker */
                continue;
            } else if (s->pad_kind == PAD_CONST) {
                vr = c.sr; vi = c.si;
            } else {
                int64_t flat = 0;
                for (int ax = 0; ax < s->rank; ax++) {
                    int64_t P = s->pdims[ax], j = jvec[ax], n = s->ldims[ax], idx;
                    if (s->cyclic_default || s->rank > 1) idx = floormod(j - 1, P);
                    else idx = (j > n) ? floormod(j - n - 1, P) : floormod(j - 1, P);
                    flat += idx * s->pstride[ax];
                }
                vr = c.pr[flat]; vi = c.pi[flat];
            }
            /* Real data is the overwhelming case (an image, a signal, a
             * stencil), and it was paying the full complex product: four
             * multiplies and two adds where one multiply-add will do, with every
             * imaginary operand known to be zero. classify_leaves has already
             * established that, so the branch is hoisted out of the arithmetic
             * and predicts perfectly. */
            if (real_only) {
                ar += kr * vr;
            } else {
                ar += kr * vr - ki * vi;
                ai += kr * vi + ki * vr;
            }
        }
        if (pack_out) vals[o] = ar;
        else          leaves[o] = num_leaf(ar, ai, any_complex);
        conv_odometer_next(tvec, s->Ldims, s->rank);
    }
    convnum_free(&c);
    free(rv);
    free(koff);
    if (pack_out) {
        Expr* packed = conv_pack_result(s, vals, Ltot);
        free(vals);
        return packed;
    }
    size_t idx = 0;
    Expr* result = conv_build(s, leaves, &idx);
    free(leaves);
    return result;
}

#ifdef USE_MPFR
/* Arbitrary-precision analogue of conv_direct_machine (ncpx accumulation). */
static Expr* conv_direct_mpfr(const ConvSpec* s, bool any_complex, long target_bits) {
    int64_t Ltot = 1, Lstr[CONV_MAX_RANK];
    for (int ax = 0; ax < s->rank; ax++) Ltot *= s->Ldims[ax];
    row_major_strides(s->Ldims, s->rank, Lstr);
    int64_t mtot = 1;
    for (int ax = 0; ax < s->rank; ax++) mtot *= s->kdims[ax];

    long guard = 16;
    { int64_t t = mtot; while (t > 1) { guard += 1; t >>= 1; } }
    mpfr_prec_t wp = (mpfr_prec_t)(target_bits + guard);

    ncpx acc, kv, vv, prod;
    ncpx_init(&acc, wp); ncpx_init(&kv, wp); ncpx_init(&vv, wp); ncpx_init(&prod, wp);
    mpfr_t re, im; mpfr_init2(re, wp); mpfr_init2(im, wp);

    Expr** leaves = malloc((size_t)Ltot * sizeof(Expr*));
    int ok = 1;
    int64_t o = 0;
    for (; o < Ltot && ok; o++) {
        int64_t tvec[CONV_MAX_RANK];
        for (int ax = 0; ax < s->rank; ax++) tvec[ax] = (o / Lstr[ax]) % s->Ldims[ax] + 1;
        ncpx_set_ui(&acc, 0);
        for (int64_t kf = 0; kf < mtot; kf++) {
            int64_t jvec[CONV_MAX_RANK];
            for (int ax = 0; ax < s->rank; ax++) {
                int64_t r = (kf / s->kstride[ax]) % s->kdims[ax] + 1;
                jvec[ax] = axis_j(s, ax, tvec[ax], r);
            }
            bool inexact;
            Expr* kl = cv_ker(s, kf);
            bool kg = get_approx_mpfr(kl, re, im, &inexact);
            expr_free(kl);
            if (!kg) { ok = 0; break; }
            mpfr_set(kv.re, re, MPFR_RNDN); mpfr_set(kv.im, im, MPFR_RNDN);
            bool dropped;
            Expr* v = listval_leaf(s, jvec, &dropped);
            if (dropped) { ncpx_add(&acc, &acc, &kv); continue; }
            bool vg = get_approx_mpfr(v, re, im, &inexact);
            expr_free(v);
            if (!vg) { ok = 0; break; }
            mpfr_set(vv.re, re, MPFR_RNDN); mpfr_set(vv.im, im, MPFR_RNDN);
            ncpx_mul(&prod, &kv, &vv, wp);
            ncpx_add(&acc, &acc, &prod);
        }
        if (!ok) break;
        mpfr_t rre, rim; mpfr_init2(rre, target_bits); mpfr_init2(rim, target_bits);
        mpfr_set(rre, acc.re, MPFR_RNDN);
        if (!any_complex) {
            mpfr_set_zero(rim, 1);
        } else {
            mpfr_set(rim, acc.im, MPFR_RNDN);
            if (!mpfr_zero_p(rim)) {
                mpfr_t mag, thr; mpfr_init2(mag, target_bits); mpfr_init2(thr, target_bits);
                mpfr_hypot(mag, rre, rim, MPFR_RNDN);
                mpfr_mul_2si(thr, mag, -(long)target_bits, MPFR_RNDN);
                if (mpfr_cmpabs(rim, thr) <= 0) mpfr_set_zero(rim, 1);
                mpfr_clear(mag); mpfr_clear(thr);
            }
        }
        leaves[o] = numeric_mpfr_make_complex(rre, rim);
        mpfr_clear(rre); mpfr_clear(rim);
    }

    ncpx_clear(&acc); ncpx_clear(&kv); ncpx_clear(&vv); ncpx_clear(&prod);
    mpfr_clear(re); mpfr_clear(im);

    if (!ok) {
        for (int64_t q = 0; q < o; q++) expr_free(leaves[q]);
        free(leaves);
        return NULL;
    }
    size_t idx = 0;
    Expr* result = conv_build(s, leaves, &idx);
    free(leaves);
    return result;
}
#endif /* USE_MPFR */

/* ==================================================================== *
 *  FFT fast path (default Times/Plus, inexact numeric data)
 * ==================================================================== */

/* Per-axis materialisation window: A[p] = listval(jmin + p), p = 0..La-1. */
static void fft_window(const ConvSpec* s, int64_t* jmin, int64_t* La,
                       int64_t* Pdims) {
    for (int ax = 0; ax < s->rank; ax++) {
        int64_t m = s->kdims[ax], L = s->Ldims[ax], KL = s->KL[ax];
        jmin[ax] = (s->mode == CONV_MODE_CORRELATE) ? (2 - KL) : (1 + KL - m);
        La[ax]   = L + m - 1;
        Pdims[ax] = La[ax] + m - 1;      /* linear-convolution length */
    }
}

/* Machine-precision FFT convolution. Returns a nested List, or NULL to fall back. */
static Expr* conv_fft_machine(const ConvSpec* s, bool any_complex) {
    int64_t jmin[CONV_MAX_RANK], La[CONV_MAX_RANK], Pdims[CONV_MAX_RANK];
    fft_window(s, jmin, La, Pdims);
    int64_t P = 1;
    for (int ax = 0; ax < s->rank; ax++) P *= Pdims[ax];
    if (P <= 0) return NULL;

    int64_t Pstr[CONV_MAX_RANK];
    row_major_strides(Pdims, s->rank, Pstr);

    double* Kbuf = calloc((size_t)P * 2, sizeof(double));
    double* Abuf = calloc((size_t)P * 2, sizeof(double));
    if (!Kbuf || !Abuf) { free(Kbuf); free(Abuf); return NULL; }

    /* Place the kernel (reversed on every axis for correlate). */
    int64_t mtot = 1;
    for (int ax = 0; ax < s->rank; ax++) mtot *= s->kdims[ax];
    for (int64_t o = 0; o < mtot; o++) {
        int64_t pos = 0, rem = o;
        for (int ax = 0; ax < s->rank; ax++) {
            int64_t iax = (rem / s->kstride[ax]) % s->kdims[ax];
            int64_t p = (s->mode == CONV_MODE_CORRELATE) ? (s->kdims[ax] - 1 - iax) : iax;
            pos += p * Pstr[ax];
        }
        double re, im;
        if (s->ker_arr) {
            ndt_get(s->ker_arr->data.ndarray.data, (size_t)o,
                    s->ker_arr->data.ndarray.dtype, &re, &im);
        } else {
            Expr* kl = cv_ker(s, o);
            bool kg = leaf_to_cdouble(kl, &re, &im);
            expr_free(kl);
            if (!kg) { free(Kbuf); free(Abuf); return NULL; }
        }
        Kbuf[2 * pos] = re; Kbuf[2 * pos + 1] = im;
    }

    /* Materialise the padded list window into Abuf. */
    int64_t Atot = 1, Astr[CONV_MAX_RANK];
    for (int ax = 0; ax < s->rank; ax++) Atot *= La[ax];
    row_major_strides(La, s->rank, Astr);
    for (int64_t o = 0; o < Atot; o++) {
        int64_t jvec[CONV_MAX_RANK], pos = 0;
        for (int ax = 0; ax < s->rank; ax++) {
            int64_t p = (o / Astr[ax]) % La[ax];
            jvec[ax] = jmin[ax] + p;
            pos += p * Pstr[ax];
        }
        bool dropped;
        double re, im;
        if (!listval_value(s, jvec, &re, &im, &dropped)) { free(Kbuf); free(Abuf); return NULL; }
        Abuf[2 * pos] = re; Abuf[2 * pos + 1] = im;
    }

    /* Circular convolution via the FFT product; zero padding => linear conv. */
    fourier_fft_machine(Kbuf, Pdims, s->rank, +1);
    fourier_fft_machine(Abuf, Pdims, s->rank, +1);
    for (int64_t o = 0; o < P; o++) {
        double kr = Kbuf[2 * o], ki = Kbuf[2 * o + 1];
        double ar = Abuf[2 * o], ai = Abuf[2 * o + 1];
        Kbuf[2 * o]     = kr * ar - ki * ai;
        Kbuf[2 * o + 1] = kr * ai + ki * ar;
    }
    fourier_fft_machine(Kbuf, Pdims, s->rank, -1);
    double invP = 1.0 / (double)P;

    /* Extract the L outputs at index (o_ax + m_ax - 1) per axis. */
    int64_t Ltot = 1, Lstr[CONV_MAX_RANK];
    for (int ax = 0; ax < s->rank; ax++) Ltot *= s->Ldims[ax];
    row_major_strides(s->Ldims, s->rank, Lstr);
    const bool pack_out = s->want_packed && !any_complex;
    Expr** leaves = pack_out ? NULL : malloc((size_t)Ltot * sizeof(Expr*));
    double* vals = pack_out ? malloc((size_t)(Ltot ? Ltot : 1) * sizeof(double)) : NULL;
    if ((!leaves && !pack_out) || (pack_out && !vals)) {
        free(Kbuf); free(Abuf); free(leaves); free(vals); return NULL;
    }
    for (int64_t o = 0; o < Ltot; o++) {
        int64_t pos = 0;
        for (int ax = 0; ax < s->rank; ax++) {
            int64_t oc = (o / Lstr[ax]) % s->Ldims[ax];
            pos += (oc + s->kdims[ax] - 1) * Pstr[ax];
        }
        double re = Kbuf[2 * pos] * invP, im = Kbuf[2 * pos + 1] * invP;
        if (pack_out) {
            vals[o] = re;
        } else if (!any_complex) {
            leaves[o] = expr_new_real(re);
        } else if (fabs(im) <= 16.0 * DBL_EPSILON * (fabs(re) + fabs(im))) {
            leaves[o] = expr_new_real(re);
        } else {
            leaves[o] = make_complex(expr_new_real(re), expr_new_real(im));
        }
    }
    free(Kbuf); free(Abuf);

    if (pack_out) {
        Expr* packed = conv_pack_result(s, vals, Ltot);
        free(vals);
        return packed;
    }
    size_t idx = 0;
    Expr* result = conv_build(s, leaves, &idx);
    free(leaves);
    return result;
}

static Expr* build_nested(Expr** leaves, const int64_t* dims, int rank,
                          int level, size_t* idx) {
    if (level == rank) return leaves[(*idx)++];
    int64_t n = dims[level];
    Expr** a = malloc((size_t)n * sizeof(Expr*));
    for (int64_t i = 0; i < n; i++)
        a[i] = build_nested(leaves, dims, rank, level + 1, idx);
    return mk_head_fn(SYM_List, NULL, a, (size_t)n);
}

#ifdef USE_MPFR
/* Per-axis strided in-place MPFR FFT over a row-major block. */
static void mpfr_fft_block(ncpx* buf, const int64_t* dims, int rank, int sign,
                           mpfr_prec_t wp) {
    int64_t N = 1;
    for (int i = 0; i < rank; i++) N *= dims[i];
    int64_t strides[CONV_MAX_RANK];
    row_major_strides(dims, rank, strides);
    for (int ax = 0; ax < rank; ax++) {
        int64_t n = dims[ax], sstep = strides[ax];
        if (n <= 1) continue;
        ncpx* line = malloc((size_t)n * sizeof(ncpx));
        for (int64_t k = 0; k < n; k++) ncpx_init(&line[k], wp);
        for (int64_t o = 0; o < N; o++) {
            if ((o / sstep) % n != 0) continue;
            for (int64_t r = 0; r < n; r++) ncpx_set(&line[r], &buf[o + r * sstep]);
            fourier_fft_mpfr(line, (size_t)n, sign, wp);
            for (int64_t r = 0; r < n; r++) ncpx_set(&buf[o + r * sstep], &line[r]);
        }
        for (int64_t k = 0; k < n; k++) ncpx_clear(&line[k]);
        free(line);
    }
}

static Expr* conv_fft_mpfr(const ConvSpec* s, bool any_complex, long target_bits) {
    int64_t jmin[CONV_MAX_RANK], La[CONV_MAX_RANK], Pdims[CONV_MAX_RANK];
    fft_window(s, jmin, La, Pdims);
    int64_t P = 1;
    for (int ax = 0; ax < s->rank; ax++) P *= Pdims[ax];
    if (P <= 0) return NULL;

    long guard = 32;
    { int64_t t = P; while (t > 1) { guard += 2; t >>= 1; } }
    mpfr_prec_t wp = (mpfr_prec_t)(target_bits + guard);

    int64_t Pstr[CONV_MAX_RANK];
    row_major_strides(Pdims, s->rank, Pstr);

    ncpx* Kbuf = malloc((size_t)P * sizeof(ncpx));
    ncpx* Abuf = malloc((size_t)P * sizeof(ncpx));
    for (int64_t o = 0; o < P; o++) {
        ncpx_init(&Kbuf[o], wp); ncpx_set_ui(&Kbuf[o], 0);
        ncpx_init(&Abuf[o], wp); ncpx_set_ui(&Abuf[o], 0);
    }

    int ok = 1;
    mpfr_t re, im; mpfr_init2(re, wp); mpfr_init2(im, wp);

    int64_t mtot = 1;
    for (int ax = 0; ax < s->rank; ax++) mtot *= s->kdims[ax];
    for (int64_t o = 0; o < mtot && ok; o++) {
        int64_t pos = 0;
        for (int ax = 0; ax < s->rank; ax++) {
            int64_t iax = (o / s->kstride[ax]) % s->kdims[ax];
            int64_t p = (s->mode == CONV_MODE_CORRELATE) ? (s->kdims[ax] - 1 - iax) : iax;
            pos += p * Pstr[ax];
        }
        bool inexact;
        Expr* kl = cv_ker(s, o);
        bool kg = get_approx_mpfr(kl, re, im, &inexact);
        expr_free(kl);
        if (!kg) { ok = 0; break; }
        mpfr_set(Kbuf[pos].re, re, MPFR_RNDN);
        mpfr_set(Kbuf[pos].im, im, MPFR_RNDN);
    }

    int64_t Atot = 1, Astr[CONV_MAX_RANK];
    for (int ax = 0; ax < s->rank; ax++) Atot *= La[ax];
    row_major_strides(La, s->rank, Astr);
    for (int64_t o = 0; o < Atot && ok; o++) {
        int64_t jvec[CONV_MAX_RANK], pos = 0;
        for (int ax = 0; ax < s->rank; ax++) {
            int64_t p = (o / Astr[ax]) % La[ax];
            jvec[ax] = jmin[ax] + p;
            pos += p * Pstr[ax];
        }
        bool dropped, inexact;
        Expr* v = listval_leaf(s, jvec, &dropped);
        bool vg = v && get_approx_mpfr(v, re, im, &inexact);
        expr_free(v);
        if (!vg) { ok = 0; break; }
        mpfr_set(Abuf[pos].re, re, MPFR_RNDN);
        mpfr_set(Abuf[pos].im, im, MPFR_RNDN);
    }
    mpfr_clear(re); mpfr_clear(im);

    Expr* result = NULL;
    if (ok) {
        mpfr_fft_block(Kbuf, Pdims, s->rank, +1, wp);
        mpfr_fft_block(Abuf, Pdims, s->rank, +1, wp);
        ncpx tmp; ncpx_init(&tmp, wp);
        for (int64_t o = 0; o < P; o++) {
            ncpx_mul(&tmp, &Kbuf[o], &Abuf[o], wp);
            ncpx_set(&Kbuf[o], &tmp);
        }
        ncpx_clear(&tmp);
        mpfr_fft_block(Kbuf, Pdims, s->rank, -1, wp);

        mpfr_t invP; mpfr_init2(invP, wp);
        mpfr_set_si(invP, (long)P, MPFR_RNDN);
        mpfr_ui_div(invP, 1, invP, MPFR_RNDN);

        int64_t Ltot = 1, Lstr[CONV_MAX_RANK];
        for (int ax = 0; ax < s->rank; ax++) Ltot *= s->Ldims[ax];
        row_major_strides(s->Ldims, s->rank, Lstr);
        Expr** leaves = malloc((size_t)Ltot * sizeof(Expr*));
        for (int64_t o = 0; o < Ltot; o++) {
            int64_t pos = 0;
            for (int ax = 0; ax < s->rank; ax++) {
                int64_t oc = (o / Lstr[ax]) % s->Ldims[ax];
                pos += (oc + s->kdims[ax] - 1) * Pstr[ax];
            }
            mpfr_t rre, rim; mpfr_init2(rre, target_bits); mpfr_init2(rim, target_bits);
            mpfr_mul(rre, Kbuf[pos].re, invP, MPFR_RNDN);
            mpfr_mul(rim, Kbuf[pos].im, invP, MPFR_RNDN);
            if (!any_complex) {
                mpfr_set_zero(rim, 1);
            } else if (!mpfr_zero_p(rim)) {
                mpfr_t mag, thr; mpfr_init2(mag, target_bits); mpfr_init2(thr, target_bits);
                mpfr_hypot(mag, rre, rim, MPFR_RNDN);
                mpfr_mul_2si(thr, mag, -(long)target_bits, MPFR_RNDN);
                if (mpfr_cmpabs(rim, thr) <= 0) mpfr_set_zero(rim, 1);
                mpfr_clear(mag); mpfr_clear(thr);
            }
            leaves[o] = numeric_mpfr_make_complex(rre, rim);
            mpfr_clear(rre); mpfr_clear(rim);
        }
        mpfr_clear(invP);
        size_t idx = 0;
        result = conv_build(s, leaves, &idx);
        free(leaves);
    }

    for (int64_t o = 0; o < P; o++) { ncpx_clear(&Kbuf[o]); ncpx_clear(&Abuf[o]); }
    free(Kbuf); free(Abuf);
    return result;
}
#endif /* USE_MPFR */

/* ==================================================================== *
 *  Exact integer engine (default Times/Plus, every leaf an integer)
 *
 *  The general engine builds and evaluates a Plus of Times per output, which
 *  is O(L m) evaluator calls: a 1024-term negacyclic polynomial product
 *  (NTT / Kyber-style ring arithmetic) took 1.5 s.  Here the operands are read
 *  once into int64 (or GMP) arrays, and the sums are formed in one of three
 *  ways, all over the same index resolution the machine engine uses, so every
 *  padding, overhang and rank gives the general engine's answer exactly:
 *
 *    - int64 accumulation when |k|max |v|max m < 2^62 -- no partial sum can
 *      overflow, so no per-step check is needed;
 *    - GMP accumulation otherwise (any size of entry);
 *    - for a large rank-1 problem with padding, FLINT's fmpz_poly_mul on the
 *      materialised window (Kronecker substitution / FFT): the padded window
 *      reduces every padding mode to a linear convolution, as the FFT engines
 *      do, and the product is exact at any entry size.
 *
 *  The answer is a packed int64 array when every value is a machine word
 *  (and the packing rules ask for one), else Integers.  NULL: some leaf is not
 *  an integer, and the general engine takes the call.
 * ==================================================================== */

typedef struct {
    int64_t  n;
    int64_t* w;          /* the values, when every one fits a machine word */
    mpz_t*   z;          /* else as GMP integers */
    double   maxabs;     /* max |value|, for the overflow bound */
} IntOp;

static void intop_free(IntOp* o) {
    if (o->z) { for (int64_t i = 0; i < o->n; i++) mpz_clear(o->z[i]); free(o->z); }
    free(o->w);
    memset(o, 0, sizeof(*o));
}

/* Switch an operand from words to GMP (some later value did not fit). */
static void intop_widen(IntOp* o, int64_t filled) {
    o->z = malloc((size_t)(o->n ? o->n : 1) * sizeof(mpz_t));
    for (int64_t i = 0; i < o->n; i++) mpz_init(o->z[i]);
    for (int64_t i = 0; i < filled; i++) mth_mpz_set_i64(o->z[i], o->w[i]);
    free(o->w);
    o->w = NULL;
}

/* One operand (kernel, list or pad list) as integers.  false: a leaf is not
 * an integer, or a buffer is not int64. */
static bool intop_read(const ConvSpec* s, const Expr* arr, Expr** leaves, const LLLeaves* L,
                       int64_t n, IntOp* o) {
    memset(o, 0, sizeof(*o));
    o->n = n;
    if (arr) {
        if (arr->data.ndarray.dtype != NDT_INT64) return false;
        const int64_t* d = (const int64_t*)arr->data.ndarray.data;
        o->w = malloc((size_t)(n ? n : 1) * sizeof(int64_t));
        for (int64_t i = 0; i < n; i++) {
            o->w[i] = d[i];
            double a = fabs((double)d[i]);
            if (a > o->maxabs) o->maxabs = a;
        }
        return true;
    }
    o->w = malloc((size_t)(n ? n : 1) * sizeof(int64_t));
    for (int64_t i = 0; i < n; i++) {
        Expr* e = cv_get(s, leaves, L, i);
        bool ok = true;
        if (e->type == EXPR_INTEGER) {
            int64_t v = e->data.integer;
            if (o->w) o->w[i] = v; else mth_mpz_set_i64(o->z[i], v);
            double a = fabs((double)v);
            if (a > o->maxabs) o->maxabs = a;
        } else if (e->type == EXPR_BIGINT) {
            if (o->w) intop_widen(o, i);
            mpz_set(o->z[i], e->data.bigint);
            double a = fabs(mpz_get_d(e->data.bigint));
            if (a > o->maxabs) o->maxabs = a;
        } else {
            ok = false;
        }
        expr_free(e);
        if (!ok) { intop_free(o); return false; }
    }
    return true;
}

/* Where the list value at multi-index jvec comes from: 0 the list, 1 the pad
 * list, 2 the pad scalar, 3 nothing (empty padding drops the factor).  *flat
 * is the row-major index into the list or pad list.  Mirrors listval_leaf. */
static int int_resolve(const ConvSpec* s, const int64_t* jvec, int64_t* flat) {
    bool inrange = true;
    for (int ax = 0; ax < s->rank; ax++)
        if (jvec[ax] < 1 || jvec[ax] > s->ldims[ax]) { inrange = false; break; }
    *flat = 0;
    if (inrange) {
        for (int ax = 0; ax < s->rank; ax++) *flat += (jvec[ax] - 1) * s->lstride[ax];
        return 0;
    }
    if (s->pad_kind == PAD_EMPTY) return 3;
    if (s->pad_kind == PAD_CONST) return 2;
    for (int ax = 0; ax < s->rank; ax++) {
        int64_t P = s->pdims[ax], j = jvec[ax], n = s->ldims[ax], idx;
        if (s->cyclic_default || s->rank > 1) idx = floormod(j - 1, P);
        else idx = (j > n) ? floormod(j - n - 1, P) : floormod(j - 1, P);
        *flat += idx * s->pstride[ax];
    }
    return 1;
}

/* Integer results (words or GMP) as the answer: a buffer when they are words
 * and the packing rules want one, else nested Lists of Integers. */
static Expr* conv_int_result(const ConvSpec* s, int64_t* vals, mpz_t* zvals, int64_t Ltot) {
    if (vals && !s->out_ll) {
        Expr* node = NULL;
        if (s->want_packed) {
            const Expr* like = s->list_arr ? s->list_arr : s->ker_arr;
            int64_t* out = malloc((size_t)(Ltot ? Ltot : 1) * sizeof(int64_t));
            memcpy(out, vals, (size_t)Ltot * sizeof(int64_t));
            node = expr_new_ndarray_like(like, s->rank, s->Ldims, out, NDT_INT64);
        } else {
            void* buf = NULL;
            node = ndbuild_open(s->rank, s->Ldims, NDT_INT64, &buf);
            if (node) memcpy(buf, vals, (size_t)Ltot * sizeof(int64_t));
        }
        if (node) return node;
    }
    Expr** leaves = malloc((size_t)(Ltot ? Ltot : 1) * sizeof(Expr*));
    for (int64_t o = 0; o < Ltot; o++)
        leaves[o] = vals ? expr_new_integer(vals[o])
                         : expr_bigint_normalize(expr_new_bigint_from_mpz(zvals[o]));
    size_t idx = 0;
    Expr* r = conv_build(s, leaves, &idx);
    free(leaves);
    return r;
}

#ifdef USE_FLINT
static void intop_get_fmpz(fmpz_t f, const IntOp* o, int64_t i) {
    if (o->w) fmpz_set_si(f, (slong)o->w[i]);
    else fmpz_set_mpz(f, o->z[i]);
}

/* Rank 1 with padding: out[t] = C[t + m - 1] where C = K * A, A the padded
 * window from fft_window and K the kernel (reversed for correlate). */
static Expr* conv_int_flint(const ConvSpec* s, const IntOp* K, const IntOp* V,
                            const IntOp* P, const mpz_t pscal) {
    int64_t jmin[CONV_MAX_RANK], La[CONV_MAX_RANK], Pd[CONV_MAX_RANK];
    fft_window(s, jmin, La, Pd);
    int64_t m = s->kdims[0], L = s->Ldims[0];
    fmpz_poly_t k, a, c;
    fmpz_poly_init2(k, m);
    fmpz_poly_init2(a, La[0]);
    fmpz_poly_init(c);
    fmpz_t t;
    fmpz_init(t);
    /* Coefficients written in place (init2 zeroed them), then normalised:
     * set_coeff per entry re-checked the length every time. */
    for (int64_t i = 0; i < m; i++)
        intop_get_fmpz(k->coeffs + ((s->mode == CONV_MODE_CORRELATE) ? m - 1 - i : i), K, i);
    _fmpz_poly_set_length(k, m);
    _fmpz_poly_normalise(k);
    for (int64_t p = 0; p < La[0]; p++) {
        int64_t j = jmin[0] + p, flat;
        int src = int_resolve(s, &j, &flat);
        fmpz* dst = a->coeffs + p;
        if (src == 0) intop_get_fmpz(dst, V, flat);
        else if (src == 1) intop_get_fmpz(dst, P, flat);
        else fmpz_set_mpz(dst, pscal);
    }
    _fmpz_poly_set_length(a, La[0]);
    _fmpz_poly_normalise(a);
    fmpz_poly_mul(c, k, a);
    int64_t* vals = malloc((size_t)(L ? L : 1) * sizeof(int64_t));
    mpz_t* zv = NULL;
    slong clen = fmpz_poly_length(c);
    for (int64_t o = 0; o < L; o++) {
        slong ci = (slong)(o + m - 1);
        if (ci < clen) fmpz_set(t, c->coeffs + ci); else fmpz_zero(t);
        if (vals && fmpz_fits_si(t)) { vals[o] = (int64_t)fmpz_get_si(t); continue; }
        if (vals) {
            zv = malloc((size_t)L * sizeof(mpz_t));
            for (int64_t q = 0; q < L; q++) mpz_init(zv[q]);
            for (int64_t q = 0; q < o; q++) mth_mpz_set_i64(zv[q], vals[q]);
            free(vals);
            vals = NULL;
        }
        fmpz_get_mpz(zv[o], t);
    }
    fmpz_clear(t);
    fmpz_poly_clear(k); fmpz_poly_clear(a); fmpz_poly_clear(c);
    Expr* r = conv_int_result(s, vals, zv, L);
    free(vals);
    if (zv) { for (int64_t q = 0; q < L; q++) mpz_clear(zv[q]); free(zv); }
    return r;
}
#endif

static Expr* conv_exact_int(const ConvSpec* s) {
    int64_t Ltot = 1, mtot = 1, ltot = 1, ptot = 1;
    for (int ax = 0; ax < s->rank; ax++) {
        Ltot *= s->Ldims[ax]; mtot *= s->kdims[ax]; ltot *= s->ldims[ax]; ptot *= s->pdims[ax];
    }
    IntOp K, V, P;
    memset(&P, 0, sizeof(P));
    if (!intop_read(s, s->ker_arr, s->ker_leaves, &s->kL, mtot, &K)) return NULL;
    if (!intop_read(s, s->list_arr, s->list_leaves, &s->lL, ltot, &V)) { intop_free(&K); return NULL; }
    mpz_t pscal;
    mpz_init(pscal);
    double vmax = V.maxabs;
    if (s->pad_kind == PAD_LIST && !s->cyclic_default) {
        if (!intop_read(s, s->pad_arr, s->pad_leaves, &s->pL, ptot, &P)) {
            intop_free(&K); intop_free(&V); mpz_clear(pscal); return NULL;
        }
        if (P.maxabs > vmax) vmax = P.maxabs;
    } else if (s->pad_kind == PAD_CONST) {
        const Expr* e = s->pad_scalar;
        if (e->type == EXPR_INTEGER) mth_mpz_set_i64(pscal, e->data.integer);
        else if (e->type == EXPR_BIGINT) mpz_set(pscal, e->data.bigint);
        else { intop_free(&K); intop_free(&V); mpz_clear(pscal); return NULL; }
        double a = fabs(mpz_get_d(pscal));
        if (a > vmax) vmax = a;
    }
    /* The cyclic default pads with the list itself. */
    const IntOp* Pp = (s->pad_kind == PAD_LIST && s->cyclic_default) ? &V : &P;
    bool words = K.w && V.w && (s->pad_kind != PAD_LIST || Pp->w) &&
                 (s->pad_kind != PAD_CONST || mpz_fits_slong_p(pscal) ||
                  mpz_sizeinbase(pscal, 2) < 63);
    /* Every partial sum is bounded by |k|max |v|max m (empty padding adds a
     * bare kernel entry, which the same bound covers). */
    bool fits = words && (K.maxabs + 1.0) * (vmax + 1.0) * (double)(mtot + 1) < 4.0e18;

    Expr* result = NULL;
#ifdef USE_FLINT
    /* Large rank-1 products: subquadratic, at any entry size. */
    {
        /* FLINT's product costs ~ (n + m) log, the exact-double window n m:
         * measured, the window wins only for a short kernel (m <= 64 over a
         * 4096 list: 129 us against 144 us) and FLINT everywhere else (a
         * square n = 256 product: 31 us against 46 us).  Entries too large
         * for exact doubles go to FLINT from m = 48. */
        bool dbl_ok = fits && (K.maxabs + 1.0) * (vmax + 1.0) * (double)(mtot + 1) < 9.0e15;
        if (s->rank == 1 && s->pad_kind != PAD_EMPTY && Ltot >= 48 &&
            (dbl_ok ? mtot > 64 : mtot >= 48))
            result = conv_int_flint(s, &K, &V, Pp, pscal);
    }
#endif
    if (!result && fits && s->pad_kind != PAD_EMPTY) {
        /* The padded window, as the FFT engines build it: A[p] = listval(jmin
         * + p) over La = L + m - 1 per axis, resolved once.  Every output is
         * then a dot product over A with no boundary case -- in a full linear
         * product (m = n) nearly every output touches the padding, and
         * resolving it per multiply-add cost 15x.  Per axis, output oc and
         * kernel entry r read A at oc + r (correlate) or oc + m - 1 - r
         * (convolve). */
        int64_t jmin[CONV_MAX_RANK], La[CONV_MAX_RANK], Pd[CONV_MAX_RANK], Astr[CONV_MAX_RANK];
        fft_window(s, jmin, La, Pd);
        row_major_strides(La, s->rank, Astr);
        int64_t Atot = 1;
        for (int ax = 0; ax < s->rank; ax++) Atot *= La[ax];
        const bool dbl = (K.maxabs + 1.0) * (vmax + 1.0) * (double)(mtot + 1) < 9.0e15;
        double* Ad = dbl ? malloc((size_t)(Atot ? Atot : 1) * sizeof(double)) : NULL;
        int64_t* Aw = dbl ? NULL : malloc((size_t)(Atot ? Atot : 1) * sizeof(int64_t));
        const int64_t ps = (s->pad_kind == PAD_CONST) ? (int64_t)mpz_get_si(pscal) : 0;
        int64_t pvec[CONV_MAX_RANK];
        for (int ax = 0; ax < s->rank; ax++) pvec[ax] = 1;
        for (int64_t q = 0; q < Atot; q++) {
            /* Rank 1: the in-range stretch of the window is the list itself,
             * copied in one pass; only the overhang is resolved per element. */
            if (s->rank == 1 && jmin[0] + q >= 1 && jmin[0] + q <= s->ldims[0]) {
                int64_t f0 = jmin[0] + q - 1, cnt = s->ldims[0] - f0;
                if (cnt > Atot - q) cnt = Atot - q;
                if (dbl) for (int64_t i = 0; i < cnt; i++) Ad[q + i] = (double)V.w[f0 + i];
                else memcpy(Aw + q, V.w + f0, (size_t)cnt * sizeof(int64_t));
                q += cnt - 1;
                pvec[0] += cnt;
                continue;
            }
            int64_t jvec[CONV_MAX_RANK], flat;
            for (int ax = 0; ax < s->rank; ax++) jvec[ax] = jmin[ax] + pvec[ax] - 1;
            int src = int_resolve(s, jvec, &flat);
            int64_t v = src == 0 ? V.w[flat] : src == 1 ? Pp->w[flat] : ps;
            if (dbl) Ad[q] = (double)v; else Aw[q] = v;
            conv_odometer_next(pvec, La, s->rank);
        }
        const bool conv = s->mode == CONV_MODE_CONVOLVE;
        int64_t* koff = malloc((size_t)(mtot ? mtot : 1) * sizeof(int64_t));
        for (int64_t kf = 0; kf < mtot; kf++) {
            int64_t off = 0;
            for (int ax = 0; ax < s->rank; ax++) {
                int64_t r = (kf / s->kstride[ax]) % s->kdims[ax];
                off += (conv ? -r : r) * Astr[ax];
            }
            koff[kf] = off;
        }
        double *Kd = NULL, *Kr = NULL;
        if (dbl) {
            Kd = malloc((size_t)(mtot ? mtot : 1) * sizeof(double));
            Kr = malloc((size_t)(mtot ? mtot : 1) * sizeof(double));
            for (int64_t i = 0; i < mtot; i++) { Kd[i] = (double)K.w[i]; Kr[mtot - 1 - i] = Kd[i]; }
        }
        int64_t* vals = malloc((size_t)(Ltot ? Ltot : 1) * sizeof(int64_t));
        int64_t tvec[CONV_MAX_RANK];
        for (int ax = 0; ax < s->rank; ax++) tvec[ax] = 1;
        const bool r1 = s->rank == 1;
        for (int64_t o = 0; o < Ltot; o++) {
            int64_t base = 0;
            if (r1) base = o + (conv ? mtot - 1 : 0);   /* Astr[0] == 1 */
            else
                for (int ax = 0; ax < s->rank; ax++)
                    base += (tvec[ax] - 1 + (conv ? s->kdims[ax] - 1 : 0)) * Astr[ax];
            if (dbl && r1 && mtot < 16) {
                /* A short stencil: the unrolled body below would run only
                 * its tail; one straight accumulation is the whole cost. */
                const double* kk = conv ? Kr : Kd;
                const double* aa = Ad + base - (conv ? mtot - 1 : 0);
                double acc_s = 0.0;
                for (int64_t kf = 0; kf < mtot; kf++) acc_s += kk[kf] * aa[kf];
                vals[o] = (int64_t)acc_s;
                continue;
            }
            if (dbl) {
                double acc_d = 0.0;
                const double* a = Ad + base;
                if (r1) {
                    /* Every partial sum is an integer below 2^53, so the
                     * order of the additions cannot change the result: eight
                     * independent accumulators, which the compiler may
                     * vectorise without reassociating anything itself.  A
                     * convolve reads the window backwards; Kr is the kernel
                     * reversed so both read forwards. */
                    const double* kk = conv ? Kr : Kd;
                    const double* aa = conv ? a - (mtot - 1) : a;
                    double c8[8] = { 0, 0, 0, 0, 0, 0, 0, 0 };
                    int64_t kf = 0;
                    for (; kf + 8 <= mtot; kf += 8)
                        for (int u = 0; u < 8; u++) c8[u] += kk[kf + u] * aa[kf + u];
                    for (; kf < mtot; kf++) acc_d += kk[kf] * aa[kf];
                    acc_d += ((c8[0] + c8[1]) + (c8[2] + c8[3])) + ((c8[4] + c8[5]) + (c8[6] + c8[7]));
                } else {
                    for (int64_t kf = 0; kf < mtot; kf++) acc_d += Kd[kf] * a[koff[kf]];
                }
                vals[o] = (int64_t)acc_d;
            } else {
                int64_t sum = 0;
                const int64_t* a = Aw + base;
                for (int64_t kf = 0; kf < mtot; kf++) sum += K.w[kf] * a[koff[kf]];
                vals[o] = sum;
            }
            if (!r1) conv_odometer_next(tvec, s->Ldims, s->rank);
        }
        result = conv_int_result(s, vals, NULL, Ltot);
        free(vals); free(koff); free(Kd); free(Kr); free(Ad); free(Aw);
    }
    if (!result) {
        int64_t* rv = malloc((size_t)(mtot ? mtot : 1) * CONV_MAX_RANK * sizeof(int64_t));
        for (int64_t kf = 0; kf < mtot; kf++)
            for (int ax = 0; ax < s->rank; ax++)
                rv[kf * CONV_MAX_RANK + ax] = (kf / s->kstride[ax]) % s->kdims[ax] + 1;
        /* Interior outputs touch no padding: the list index for kernel entry
         * kf is flat_base + koff[kf], and in rank 1 koff is +/-kf -- a plain
         * dot product.  When every partial sum is below 2^53 it runs on exact
         * doubles, which vectorise (int64 multiplies do not, without AVX-512). */
        int64_t* koff = malloc((size_t)(mtot ? mtot : 1) * sizeof(int64_t));
        const int64_t jdir = (s->mode == CONV_MODE_CORRELATE) ? 1 : -1;
        for (int64_t kf = 0; kf < mtot; kf++) {
            int64_t off = 0;
            for (int ax = 0; ax < s->rank; ax++)
                off += jdir * (rv[kf * CONV_MAX_RANK + ax] - 1) * s->lstride[ax];
            koff[kf] = off;
        }
        const bool dbl = fits && (K.maxabs + 1.0) * (vmax + 1.0) * (double)(mtot + 1) < 9.0e15;
        double *Kd = NULL, *Vd = NULL;
        if (dbl) {
            Kd = malloc((size_t)(mtot ? mtot : 1) * sizeof(double));
            Vd = malloc((size_t)(ltot ? ltot : 1) * sizeof(double));
            for (int64_t i = 0; i < mtot; i++) Kd[i] = (double)K.w[i];
            for (int64_t i = 0; i < ltot; i++) Vd[i] = (double)V.w[i];
        }
        int64_t* vals = fits ? malloc((size_t)(Ltot ? Ltot : 1) * sizeof(int64_t)) : NULL;
        mpz_t* zv = NULL;
        mpz_t acc, tk, tv;
        mpz_inits(acc, tk, tv, (mpz_ptr)0);
        if (!fits) {
            zv = malloc((size_t)(Ltot ? Ltot : 1) * sizeof(mpz_t));
            for (int64_t o = 0; o < Ltot; o++) mpz_init(zv[o]);
        }
        const int64_t ps = (s->pad_kind == PAD_CONST && words) ? (int64_t)mpz_get_si(pscal) : 0;
        const bool step1 = s->rank == 1 && mtot > 0;
        int64_t tvec[CONV_MAX_RANK];
        for (int ax = 0; ax < s->rank; ax++) tvec[ax] = 1;
        for (int64_t o = 0; o < Ltot; o++) {
            bool interior = fits;
            int64_t flat_base = 0;
            for (int ax = 0; ax < s->rank && interior; ax++) {
                int64_t j1 = axis_j(s, ax, tvec[ax], 1);
                int64_t jm = axis_j(s, ax, tvec[ax], s->kdims[ax]);
                int64_t lo = j1 < jm ? j1 : jm, hi = j1 < jm ? jm : j1;
                if (lo < 1 || hi > s->ldims[ax]) interior = false;
                flat_base += (j1 - 1) * s->lstride[ax];
            }
            if (interior) {
                if (dbl) {
                    double acc_d = 0.0;
                    if (step1 && jdir > 0) {
                        const double* v = Vd + flat_base;
                        for (int64_t kf = 0; kf < mtot; kf++) acc_d += Kd[kf] * v[kf];
                    } else if (step1) {
                        const double* v = Vd + flat_base;
                        for (int64_t kf = 0; kf < mtot; kf++) acc_d += Kd[kf] * v[-kf];
                    } else {
                        for (int64_t kf = 0; kf < mtot; kf++) acc_d += Kd[kf] * Vd[flat_base + koff[kf]];
                    }
                    vals[o] = (int64_t)acc_d;
                } else {
                    int64_t sum = 0;
                    for (int64_t kf = 0; kf < mtot; kf++) sum += K.w[kf] * V.w[flat_base + koff[kf]];
                    vals[o] = sum;
                }
                conv_odometer_next(tvec, s->Ldims, s->rank);
                continue;
            }
            int64_t sum = 0;
            mpz_set_ui(acc, 0);
            for (int64_t kf = 0; kf < mtot; kf++) {
                int64_t jvec[CONV_MAX_RANK], flat;
                for (int ax = 0; ax < s->rank; ax++)
                    jvec[ax] = axis_j(s, ax, tvec[ax], rv[kf * CONV_MAX_RANK + ax]);
                int src = int_resolve(s, jvec, &flat);
                if (fits) {
                    int64_t kv = K.w[kf];
                    switch (src) {
                    case 0: sum += kv * V.w[flat]; break;
                    case 1: sum += kv * Pp->w[flat]; break;
                    case 2: sum += kv * ps; break;
                    default: sum += kv; break;          /* Times[k] = k */
                    }
                } else {
                    if (K.w) mth_mpz_set_i64(tk, K.w[kf]); else mpz_set(tk, K.z[kf]);
                    const IntOp* src_op = src == 0 ? &V : Pp;
                    if (src == 3) { mpz_add(acc, acc, tk); continue; }
                    if (src == 2) mpz_set(tv, pscal);
                    else if (src_op->w) mth_mpz_set_i64(tv, src_op->w[flat]);
                    else mpz_set(tv, src_op->z[flat]);
                    mpz_addmul(acc, tk, tv);
                }
            }
            if (fits) vals[o] = sum; else mpz_set(zv[o], acc);
            conv_odometer_next(tvec, s->Ldims, s->rank);
        }
        mpz_clears(acc, tk, tv, (mpz_ptr)0);
        free(rv); free(koff); free(Kd); free(Vd);
        result = conv_int_result(s, vals, zv, Ltot);
        free(vals);
        if (zv) { for (int64_t o = 0; o < Ltot; o++) mpz_clear(zv[o]); free(zv); }
    }
    intop_free(&K); intop_free(&V); intop_free(&P);
    mpz_clear(pscal);
    return result;
}

/* ==================================================================== *
 *  Classification + dispatch
 * ==================================================================== */

typedef enum { CLS_SYMBOLIC, CLS_EXACT, CLS_MACHINE, CLS_ARB } NumClass;

/* An inexact numeric leaf in the Mathematica sense (Real / MPFR, incl. inside
 * Complex[...]). Build-safe: MPFR is only referenced under USE_MPFR. */
static bool leaf_is_inexact(const Expr* e) {
    if (!e) return false;
    if (e->type == EXPR_REAL) return true;
#ifdef USE_MPFR
    if (e->type == EXPR_MPFR) return true;
#endif
    Expr *cr, *ci;
    if (is_complex((Expr*)e, &cr, &ci))
        return leaf_is_inexact(cr) || leaf_is_inexact(ci);
    return false;
}

static NumClass classify_leaves(const ConvSpec* s, Expr** a, int64_t na, Expr** b, int64_t nb,
                                bool* any_complex, long* arb_bits) {
    bool all_num = true, any_inexact = false;
    *any_complex = false;
    (void)arb_bits;
    Expr** arrs[2] = { a, b };
    const LLLeaves* Ls[2] = { &s->kL, &s->lL };
    int64_t counts[2] = { na, nb };
#ifdef USE_MPFR
    bool any_mpfr = false;
    long minb = 0;
#endif
    for (int k = 0; k < 2; k++) {
        for (int64_t i = 0; i < counts[k]; i++) {
            Expr* e = cv_get(s, arrs[k], Ls[k], i);
            if (!expr_is_numeric_like(e)) all_num = false;
            Expr *cr, *ci;
            if (is_complex(e, &cr, &ci)) *any_complex = true;
            if (leaf_is_inexact(e)) any_inexact = true;
#ifdef USE_MPFR
            if (numeric_expr_is_mpfr(e)) {
                any_mpfr = true;
                long ib = numeric_min_inexact_bits(e);
                if (ib > 0 && (minb == 0 || ib < minb)) minb = ib;
            }
#endif
            expr_free(e);
        }
    }
    if (!all_num) return CLS_SYMBOLIC;
#ifdef USE_MPFR
    if (any_mpfr) { if (minb < 53) minb = 53; *arb_bits = minb; return CLS_ARB; }
#endif
    if (any_inexact) return CLS_MACHINE;
    return CLS_EXACT;
}

/* ==================================================================== *
 *  Argument parsing
 * ==================================================================== */

static bool get_int(const Expr* e, int64_t* out) {
    if (!e) return false;
    if (e->type == EXPR_INTEGER) { *out = e->data.integer; return true; }
    if (e->type == EXPR_BIGINT) return expr_mpz_get_int64(e->data.bigint, out);
    return false;
}

/* Normalise kL,kR to a positive kernel index in 1..m. Returns 0 on invalid. */
static int64_t norm_k(int64_t k, int64_t m) {
    if (k > 0) return k;
    if (k < 0) return m + 1 + k;
    return 0;
}

/* Parse the klist argument into per-axis kL/kR (raw, pre-normalisation). */
static bool parse_klist(const Expr* kl, ConvMode mode, int rank,
                        int64_t* kLraw, int64_t* kRraw) {
    if (kl == NULL) {
        int64_t dL = (mode == CONV_MODE_CONVOLVE) ? -1 : 1;
        int64_t dR = (mode == CONV_MODE_CONVOLVE) ?  1 : -1;
        for (int ax = 0; ax < rank; ax++) { kLraw[ax] = dL; kRraw[ax] = dR; }
        return true;
    }
    int64_t k;
    if (get_int(kl, &k)) {
        for (int ax = 0; ax < rank; ax++) { kLraw[ax] = k; kRraw[ax] = k; }
        return true;
    }
    if (!head_is(kl, SYM_List) || kl->data.function.arg_count != 2) return false;
    Expr* e0 = kl->data.function.args[0];
    Expr* e1 = kl->data.function.args[1];
    int64_t a, b;
    if (get_int(e0, &a) && get_int(e1, &b)) {           /* {kL, kR} broadcast */
        for (int ax = 0; ax < rank; ax++) { kLraw[ax] = a; kRraw[ax] = b; }
        return true;
    }
    /* {{kL1,..},{kR1,..}} per axis */
    if (!head_is(e0, SYM_List) || !head_is(e1, SYM_List)) return false;
    if ((int)e0->data.function.arg_count != rank ||
        (int)e1->data.function.arg_count != rank) return false;
    for (int ax = 0; ax < rank; ax++) {
        if (!get_int(e0->data.function.args[ax], &kLraw[ax])) return false;
        if (!get_int(e1->data.function.args[ax], &kRraw[ax])) return false;
    }
    return true;
}

/* ==================================================================== *
 *  Engine entry point
 * ==================================================================== */

/* Frees the leaf arrays of `s`, and the leaves themselves where they were read
 * from a LinkedList (owned references). */
static void conv_free_leaves(ConvSpec* s, bool ker_ll, int64_t ktot, bool list_ll, int64_t ltot) {
    if (ker_ll && s->ker_leaves) for (int64_t i = 0; i < ktot; i++) expr_free(s->ker_leaves[i]);
    if (list_ll && s->list_leaves) for (int64_t i = 0; i < ltot; i++) expr_free(s->list_leaves[i]);
    free(s->ker_leaves);
    free(s->list_leaves);
    s->ker_leaves = s->list_leaves = NULL;
}

Expr* conv_engine(Expr* res, ConvMode mode) {
    const char* name = (mode == CONV_MODE_CONVOLVE) ? "ListConvolve" : "ListCorrelate";
    if (res->type != EXPR_FUNCTION) return NULL;
    size_t argc = res->data.function.arg_count;
    if (argc < 2 || argc > 7) return builtin_arg_error(name, argc, 2, 7);

    Expr* ker  = res->data.function.args[0];
    Expr* list = res->data.function.args[1];
    Expr* klist_arg = (argc >= 3) ? res->data.function.args[2] : NULL;
    Expr* pad_arg   = (argc >= 4) ? res->data.function.args[3] : NULL;
    Expr* g_arg     = (argc >= 5) ? res->data.function.args[4] : NULL;
    Expr* h_arg     = (argc >= 6) ? res->data.function.args[5] : NULL;
    Expr* lev_arg   = (argc >= 7) ? res->data.function.args[6] : NULL;

    ConvSpec s;
    memset(&s, 0, sizeof(s));
    s.mode = mode;
    s.g_head = g_arg;
    s.h_head = h_arg;

    /* The level argument lev: the kernel's rank, at which the list's parts
     * are its elements -- below lev they may be anything (sub-arrays combined
     * by g and h), so ListConvolve[{x, y}, {{a, b}, {c, d}, {e, f}}, {-1, 1},
     * 0, Times, Plus, 1] convolves the rows (audit ListConvolve#1: any lev
     * short of the list's own rank stayed unevaluated). */
    int64_t lev = 0;
    if (lev_arg && (!get_int(lev_arg, &lev) || lev < 1 || lev > CONV_MAX_RANK)) return NULL;

    /* Shapes. */
    int krank = 0, lrank = 0;
    if (!conv_operand_dims(ker, s.kdims, &krank)) return NULL;
    if (lev_arg && lev != krank) return NULL;
    if (lev_arg && head_is(list, SYM_List) && !ll_has_ll_level1(list)) {
        if (!nest_prefix_dims(list, (int)lev, s.ldims)) return NULL;
        lrank = (int)lev;
    } else if (!conv_operand_dims(list, s.ldims, &lrank)) {
        return NULL;
    }
    /* A packed operand keeps its buffer; only an unpacked one is flattened into
     * leaves below. Every value in a machine buffer is machine-numeric, so a
     * packed operand also settles the classification without a scan. */
    /* With a LinkedList anywhere every operand is read as leaves (a
     * LinkedList's from its slots), so one engine sees them all. */
    bool any_ll = ll_has_ll_level1(ker) || ll_has_ll_level1(list) ||
                  (pad_arg && ll_has_ll_level1(pad_arg));
    if (!any_ll && is_ndarray(ker))  { s.ker_arr = ker;   s.want_packed = true; }
    if (!any_ll && is_ndarray(list)) { s.list_arr = list; s.want_packed = true; }
    if (krank != lrank) return NULL;          /* differing ranks: unsupported */
    s.rank = krank;
    for (int ax = 0; ax < s.rank; ax++)
        if (s.kdims[ax] <= 0 || s.ldims[ax] <= 0) return NULL;


    /* Overhang parameters -> normalised positive kernel indices + output dims. */
    int64_t kLraw[CONV_MAX_RANK], kRraw[CONV_MAX_RANK];
    if (!parse_klist(klist_arg, mode, s.rank, kLraw, kRraw)) return NULL;
    for (int ax = 0; ax < s.rank; ax++) {
        s.KL[ax] = norm_k(kLraw[ax], s.kdims[ax]);
        s.KR[ax] = norm_k(kRraw[ax], s.kdims[ax]);
        if (s.KL[ax] == 0 || s.KR[ax] == 0) return NULL;
        /* An alignment past the kernel's own elements (k = 3 for a kernel of
         * length 2) names no kernel element: Head::klist, unevaluated. */
        if (s.KL[ax] < 1 || s.KL[ax] > s.kdims[ax] || s.KR[ax] < 1 || s.KR[ax] > s.kdims[ax]) {
            char* cs = expr_to_string(res);
            mth_message(name, "klist",
                        "The kernel alignment in %s lies outside the kernel, which has %lld "
                        "element%s along dimension %d.", cs ? cs : "?",
                        (long long)s.kdims[ax], s.kdims[ax] == 1 ? "" : "s", ax + 1);
            free(cs);
            return NULL;
        }
        s.Ldims[ax] = (mode == CONV_MODE_CORRELATE)
                        ? s.ldims[ax] + s.KL[ax] - s.KR[ax]
                        : s.ldims[ax] - s.KL[ax] + s.KR[ax];
        if (s.Ldims[ax] < 1) return NULL;     /* empty / invalid window */
    }
    row_major_strides(s.kdims, s.rank, s.kstride);
    row_major_strides(s.ldims, s.rank, s.lstride);

    /* Kernel + list leaves. */
    int64_t ktot = 1, ltot = 1;
    for (int ax = 0; ax < s.rank; ax++) { ktot *= s.kdims[ax]; ltot *= s.ldims[ax]; }
    /* With a LinkedList anywhere the leaves are read on demand from the
     * operands (ll_leaf, every operand alike); otherwise a List's leaves are
     * flattened into borrowed arrays. */
    bool ker_ll = false, list_ll = false;
    bool deep = false;                 /* a nest deeper than the kernel's rank */
    s.use_L = any_ll;
    /* the answer of a LinkedList list (or kernel) is a LinkedList */
    s.out_ll = list->type == EXPR_LINKEDLIST || ker->type == EXPR_LINKEDLIST;
    if (any_ll) {
        ll_leaves_nest(&s.kL, ker, s.rank, s.kdims);
        ll_leaves_nest(&s.lL, list, s.rank, s.ldims);
        for (int k = 0; k < 2 && !deep; k++) {
            const LLLeaves* L = k ? &s.lL : &s.kL;
            int64_t tot = k ? ltot : ktot;
            if (L->nest->type == EXPR_LINKEDLIST && ll_kind(L->nest->data.llist) != LL_BOXED)
                continue;                       /* numbers only */
            for (int64_t i = 0; i < tot && !deep; i++) {
                bool own;
                Expr* e = ll_leaf(L, i, &own);
                deep = ll_is_seq(e) || is_ndarray(e);
                ll_elem_done(e, own);
            }
        }
    } else {
        if (!s.ker_arr) {
            s.ker_leaves = malloc((size_t)ktot * sizeof(Expr*));
            size_t kidx = 0;
            nest_flatten(ker, 0, s.rank, s.ker_leaves, &kidx);
        }
        if (!s.list_arr) {
            s.list_leaves = malloc((size_t)ltot * sizeof(Expr*));
            size_t lidx = 0;
            nest_flatten(list, 0, s.rank, s.list_leaves, &lidx);
        }
    }

    /* Padding. */
    Expr** pad_leaves_owned = NULL;
    if (pad_arg == NULL) {
        s.pad_kind = PAD_LIST;
        s.cyclic_default = true;
        memcpy(s.pdims, s.ldims, sizeof(s.pdims));
        memcpy(s.pstride, s.lstride, sizeof(s.pstride));
        s.pad_leaves = s.list_leaves;
        s.pL = s.lL;
        s.pad_arr = s.list_arr;          /* cyclic default tiles the list itself */
    } else if (head_is(pad_arg, SYM_List) || pad_arg->type == EXPR_LINKEDLIST) {
        if (pad_arg->type == EXPR_LINKEDLIST ? ll_length(pad_arg->data.llist) == 0
                                             : pad_arg->data.function.arg_count == 0) {
            s.pad_kind = PAD_EMPTY;
        } else {
            int prank = 0;
            if (deep || !conv_operand_dims(pad_arg, s.pdims, &prank) || prank != s.rank) {
                conv_free_leaves(&s, ker_ll, ktot, list_ll, ltot);
                return NULL;
            }
            if (!any_ll && is_ndarray(pad_arg)) s.pad_arr = pad_arg;
            s.pad_kind = PAD_LIST;
            int64_t ptot = 1;
            for (int ax = 0; ax < s.rank; ax++) {
                if (s.pdims[ax] <= 0) { conv_free_leaves(&s, ker_ll, ktot, list_ll, ltot); return NULL; }
                ptot *= s.pdims[ax];
            }
            row_major_strides(s.pdims, s.rank, s.pstride);
            if (any_ll) {
                ll_leaves_nest(&s.pL, pad_arg, s.rank, s.pdims);
            } else if (!s.pad_arr) {
                pad_leaves_owned = malloc((size_t)ptot * sizeof(Expr*));
                size_t pidx = 0;
                nest_flatten(pad_arg, 0, s.rank, pad_leaves_owned, &pidx);
                s.pad_leaves = pad_leaves_owned;
            }
        }
    } else {
        s.pad_kind = PAD_CONST;
        s.pad_scalar = pad_arg;
    }
    if (deep) {
        conv_free_leaves(&s, ker_ll, ktot, list_ll, ltot);
        return NULL;
    }

    /* Decide numeric regime. FFT only for default Times/Plus, non-empty pad. */
    Expr* result = NULL;
    bool default_gh = (g_arg == NULL && h_arg == NULL);
    int64_t work = 1;
    for (int ax = 0; ax < s.rank; ax++) work *= s.Ldims[ax] * s.kdims[ax];

    if (default_gh) {
        bool any_complex = false;
        long arb_bits = 0;
        /* classify_leaves scans boxed leaves; a packed operand has none, and
         * needs none -- a machine buffer is machine-numeric by construction, and
         * its dtype already says whether it is complex. Pass only the unpacked
         * side, and fold the packed side's dtype in afterwards. */
        NumClass cls = classify_leaves(&s, s.ker_arr  ? NULL : s.ker_leaves,
                                       s.ker_arr  ? 0    : ktot,
                                       s.list_arr ? NULL : s.list_leaves,
                                       s.list_arr ? 0    : ltot,
                                       &any_complex, &arb_bits);
        if (s.ker_arr || s.list_arr) {
            /* A buffer contributes exactness, not symbols: an int64 buffer is
             * exact (so an all-exact call must keep the exact engine and its
             * Integer result), every other dtype is inexact. CLS_SYMBOLIC and
             * CLS_ARB come from the unpacked side and stand -- both walk leaves,
             * so a packed call carrying either degrades below. */
            bool packed_inexact = false;
            const Expr* pk[2] = { s.ker_arr, s.list_arr };
            for (int i = 0; i < 2; i++) {
                if (!pk[i]) continue;
                NDType dt = pk[i]->data.ndarray.dtype;
                if (dt != NDT_INT64) packed_inexact = true;
                if (ndt_is_complex(dt)) any_complex = true;
            }
            if (cls == CLS_EXACT && packed_inexact) cls = CLS_MACHINE;
        }
        bool big = (s.pad_kind != PAD_EMPTY && work >= CONV_FFT_MIN_WORK
                    && conv_prefer_fft(&s));
        if (cls == CLS_MACHINE) {
            /* FFT above the threshold, tight O(L*m) numeric loop below it;
             * either may return NULL (unrepresentable leaf) -> fall through. */
            if (!any_complex && !s.use_L) result = conv_fir_machine(&s);
            if (!result && !any_complex && !s.use_L) result = conv_fir2d_machine(&s);
            if (!result && big) result = conv_fft_machine(&s, any_complex);
            if (!result) result = conv_direct_machine(&s, any_complex);
        } else if (cls == CLS_ARB) {
#ifdef USE_MPFR
            if (big) result = conv_fft_mpfr(&s, any_complex, arb_bits);
            if (!result) result = conv_direct_mpfr(&s, any_complex, arb_bits);
#endif
        } else if (cls == CLS_EXACT && !any_complex) {
            /* All integers (rationals decline inside): exact sums without the
             * evaluator, packed when they fit. */
            result = conv_exact_int(&s);
        }
    }

    /* Symbolic, exact, custom g/h, or a numeric leaf the fast paths could not
     * represent: the general Expr-building engine (exact stays exact). It walks
     * leaves, which a packed operand does not have -- so a packed call that gets
     * this far degrades instead, re-running against materialised Lists. The
     * answer is then the List path's by construction, which is the contract the
     * rest of the ND layer keeps (ndstruct.h:14). */
    if (!result && (s.ker_arr || s.list_arr || s.pad_arr)) {
        free(s.ker_leaves);
        free(s.list_leaves);
        free(pad_leaves_owned);
        return ndarray_delist_and_reeval(res);
    }
    if (!result) result = conv_direct(&s);

    free(pad_leaves_owned);
    conv_free_leaves(&s, ker_ll, ktot, list_ll, ltot);
    return result;
}

Expr* builtin_list_convolve(Expr* res)  { return conv_engine(res, CONV_MODE_CONVOLVE); }
Expr* builtin_list_correlate(Expr* res) { return conv_engine(res, CONV_MODE_CORRELATE); }

void convolutions_init(void) {
    symtab_add_builtin("ListConvolve",  builtin_list_convolve);
    symtab_add_builtin("ListCorrelate", builtin_list_correlate);
    symtab_get_def("ListConvolve")->attributes  |= ATTR_PROTECTED;
    symtab_get_def("ListCorrelate")->attributes |= ATTR_PROTECTED;
}
