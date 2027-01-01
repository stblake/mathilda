/* NDArray — see ndarray.h for the design rationale. */

#include "ndarray.h"
#include <float.h>
#include "numeric.h"
#include "message.h"
#include "checked_int.h"   /* ci_*_i64 — exact int64 arithmetic, bail on overflow */
#include "ndarray_internal.h"
#include "sym_names.h"
#include "pack.h"     /* pack_force — pack a small List operand meeting a buffer */
#include "attr.h"
#include "symtab.h"
#include "common.h"
#include "arithmetic.h"   /* arith_warnings_muted() */
#include "eval.h"         /* eval_clock_get() — dedup warnings within one eval */
#include "term/term_progress.h"   /* worker count for the REPL spinner */
#include "mth_machine_pow.h"   /* the one machine Power, shared with the scalar builtin and the VM */
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <fenv.h>     /* nd_fp_take / nd_fp_give: worker exception flags */
#include "core.h"     /* tc_deadline_passed / tc_note_deadline: a stopped map */
#include "mtime.h"    /* mth_mono_seconds: the stop poll's block size */

bool is_ndarray(const Expr* e) {
    return e && e->type == EXPR_NDARRAY;
}

bool is_packed_list(const Expr* e) {
    return e && e->type == EXPR_NDARRAY &&
           e->data.ndarray.present_as == NDA_HEAD_LIST;
}

const Expr* nd_present_src2(const Expr* a, const Expr* b) {
    /* Visible dominates packed, so scan for a visible array first. */
    if (is_ndarray(a) && !is_packed_list(a)) return a;
    if (is_ndarray(b) && !is_packed_list(b)) return b;
    if (is_ndarray(a)) return a;
    if (is_ndarray(b)) return b;
    return NULL;
}

size_t ndarray_size(const Expr* a) {
    size_t n = 1;
    for (int i = 0; i < a->data.ndarray.rank; i++) {
        n *= (size_t)a->data.ndarray.dims[i];
    }
    return n;
}

/* ------------------------------- dtype helpers --------------------------- */

bool ndt_is_complex(NDType dt) {
    return dt == NDT_COMPLEX64 || dt == NDT_COMPLEX32;
}

int ndt_components(NDType dt) {
    return ndt_is_complex(dt) ? 2 : 1;
}

size_t ndt_comp_size(NDType dt) {
    if (dt == NDT_BOOL) return 1;               /* one uint8_t per element */
    if (dt == NDT_INT64) return sizeof(int64_t);
    return (dt == NDT_FLOAT64 || dt == NDT_COMPLEX64) ? sizeof(double)
                                                      : sizeof(float);
}

size_t ndt_elem_size(NDType dt) {
    return ndt_comp_size(dt) * (size_t)ndt_components(dt);
}

/* ---------------------------------------------------------------------------
 * int64 audit tripwire.
 *
 * ndt_get/ndt_set route through `double` and are therefore exact only to 2^53.
 * Historically that was safe because NDT_INT64 was reachable only from
 * Compile[], which uses the exact ndt_get_i/ndt_set_i pair. Packed lists infer
 * int64 from an all-Integer list (see pack.c), so integer buffers can now reach
 * code that was written when they could not, and every lossy site is a wrong
 * answer waiting for one -- silently, since the values below 2^53 look right.
 *
 * This makes the audit executable instead of by-inspection. Run the suite with
 * MATHILDA_PACK_DIAG=1: every lossy touch of an int64 buffer prints and, with
 * MATHILDA_PACK_DIAG=abort, aborts so a debugger shows the caller. Either way
 * `nd_int64_lossy_hit` is a stable breakpoint target -- `break
 * nd_int64_lossy_hit` catches them without any environment variable at all.
 *
 * Costs nothing for other dtypes: the check lives INSIDE the existing
 * `case NDT_INT64` arm, which the switch was already going to select.
 * -------------------------------------------------------------------------- */
unsigned long nd_int64_lossy_count = 0;

void nd_int64_lossy_hit(const char* what) {
    static int mode = -1;      /* -1 unread, 0 off, 1 warn, 2 abort */
    nd_int64_lossy_count++;
    if (mode < 0) {
        const char* v = getenv("MATHILDA_PACK_DIAG");
        mode = !v ? 0 : (strcmp(v, "abort") == 0 ? 2 : 1);
    }
    if (mode == 0) return;
    fprintf(stderr, "PACKDIAG: lossy %s on an NDT_INT64 buffer "
                    "(exact only to 2^53) -- hit #%lu\n", what, nd_int64_lossy_count);
    if (mode == 2) abort();
}

void ndt_get(const void* buf, size_t k, NDType dt, double* re, double* im) {
    switch (dt) {
        case NDT_FLOAT64:
            *re = ((const double*)buf)[k]; *im = 0.0; break;
        case NDT_FLOAT32:
            *re = (double)((const float*)buf)[k]; *im = 0.0; break;
        case NDT_COMPLEX64:
            *re = ((const double*)buf)[2 * k];
            *im = ((const double*)buf)[2 * k + 1]; break;
        case NDT_COMPLEX32:
            *re = (double)((const float*)buf)[2 * k];
            *im = (double)((const float*)buf)[2 * k + 1]; break;
        case NDT_INT64:
            /* Exact only to 2^53. Every read of an int64 array that must be
             * exact goes through ndt_get_i instead; this case exists so the
             * generic dtype-agnostic consumers stay total. */
            nd_int64_lossy_hit("read");
            *re = (double)((const int64_t*)buf)[k]; *im = 0.0; break;
        case NDT_BOOL:
            *re = ((const uint8_t*)buf)[k] ? 1.0 : 0.0; *im = 0.0; break;
        default:
            /* Unreachable for a valid dtype, but makes the switch total so the
             * compiler can prove re and im are always written — otherwise every
             * caller reading re and im warns under -O3 -Wmaybe-uninitialized. */
            *re = 0.0; *im = 0.0; break;
    }
}

void ndt_set(void* buf, size_t k, NDType dt, double re, double im) {
    switch (dt) {
        case NDT_FLOAT64:
            ((double*)buf)[k] = re; break;
        case NDT_FLOAT32:
            ((float*)buf)[k] = (float)re; break;
        case NDT_COMPLEX64:
            ((double*)buf)[2 * k] = re;
            ((double*)buf)[2 * k + 1] = im; break;
        case NDT_COMPLEX32:
            ((float*)buf)[2 * k] = (float)re;
            ((float*)buf)[2 * k + 1] = (float)im; break;
        case NDT_INT64:
            nd_int64_lossy_hit("write");
            ((int64_t*)buf)[k] = (int64_t)re; break;      /* see ndt_set_i */
        case NDT_BOOL:
            ((uint8_t*)buf)[k] = (re != 0.0) ? 1 : 0; break;
    }
}

/* EXACT int64 element access, the pair ndt_get/ndt_set cannot provide because
 * they route through `double` and so lose the top 11 bits of an int64. Anything
 * that reads or writes an NDT_INT64 buffer for real — the Compile[] boundary,
 * the VM's array opcodes — uses these. */
int64_t ndt_get_i(const void* buf, size_t k, NDType dt) {
    if (dt == NDT_INT64) return ((const int64_t*)buf)[k];
    if (dt == NDT_BOOL)  return ((const uint8_t*)buf)[k] ? 1 : 0;
    double re, im; ndt_get(buf, k, dt, &re, &im); (void)im;
    return (int64_t)re;
}

void ndt_set_i(void* buf, size_t k, NDType dt, int64_t v) {
    if (dt == NDT_INT64) { ((int64_t*)buf)[k] = v; return; }
    if (dt == NDT_BOOL)  { ((uint8_t*)buf)[k] = v ? 1 : 0; return; }
    ndt_set(buf, k, dt, (double)v, 0.0);
}

bool ndt_from_string(const char* s, NDType* out) {
    if (!s) return false;
    if (strcmp(s, "float64") == 0) { *out = NDT_FLOAT64; return true; }
    if (strcmp(s, "float32") == 0) { *out = NDT_FLOAT32; return true; }
    if (strcmp(s, "complex64") == 0) { *out = NDT_COMPLEX64; return true; }
    if (strcmp(s, "complex32") == 0) { *out = NDT_COMPLEX32; return true; }
    /* "int64" is accepted because ndt_to_string already EMITS it, so
     * DataType[x] must round-trip back through DataType -> ... . Packed lists
     * infer this dtype from an all-Integer list anyway (see pack.c), so the
     * option adds no reach the system did not already have. */
    if (strcmp(s, "int64") == 0) { *out = NDT_INT64; return true; }
    /* One byte per element, materialising as True/False. Both the lowercase
     * "bool" (which ndt_to_string emits, so DataType[x] round-trips) and the
     * WL-style "Boolean" are accepted. */
    if (strcmp(s, "bool") == 0 || strcmp(s, "Boolean") == 0) {
        *out = NDT_BOOL; return true;
    }
    return false;
}

const char* ndt_to_string(NDType dt) {
    switch (dt) {
        case NDT_FLOAT64:   return "float64";
        case NDT_FLOAT32:   return "float32";
        case NDT_COMPLEX64: return "complex64";
        case NDT_COMPLEX32: return "complex32";
        case NDT_INT64:     return "int64";
        case NDT_BOOL:      return "bool";
    }
    return "float64";
}

NDType ndt_promote(NDType a, NDType b) {
    /* bool is weaker than int64 and, like numpy, promotes to int64 the moment it
     * meets arithmetic. This is defensive only: a bool operand makes an arithmetic
     * head decline its fast path and delist to the symbolic List (True + True is
     * unevaluated in Mathematica), so bool rarely reaches here. Folding it to int64
     * keeps ndt_promote total and matches numpy for the paths that do (e.g. a bool
     * array meeting a float array through a listable numeric kernel). */
    if (a == NDT_BOOL) a = NDT_INT64;
    if (b == NDT_BOOL) b = NDT_INT64;
    /* int64 is the weakest numeric dtype: meeting any float type yields that float
     * type, and int64 with itself stays exact. */
    if (a == NDT_INT64 && b == NDT_INT64) return NDT_INT64;
    if (a == NDT_INT64) return b;
    if (b == NDT_INT64) return a;
    bool cplx = ndt_is_complex(a) || ndt_is_complex(b);
    bool wide = ndt_comp_size(a) == sizeof(double) ||
                ndt_comp_size(b) == sizeof(double);
    if (cplx) return wide ? NDT_COMPLEX64 : NDT_COMPLEX32;
    return wide ? NDT_FLOAT64 : NDT_FLOAT32;
}

/* Move a dtype onto the complex axis, preserving its component width: float32 ->
 * complex32, float64 -> complex64 (complex dtypes unchanged). Used when a
 * complex scalar or a real->complex escape must not widen the array's precision
 * (numpy value-based casting: a float32 array meeting a complex value stays at
 * float32 components, i.e. our complex32). */
NDType ndt_as_complex(NDType dt) {
    if (dt == NDT_INT64 || dt == NDT_BOOL) return NDT_COMPLEX64;
    return (ndt_comp_size(dt) == sizeof(double)) ? NDT_COMPLEX64 : NDT_COMPLEX32;
}

Expr* ndarray_buffer_element_to_expr(const void* buf, size_t k, NDType dt) {
    /* THE single decision of what head an element of dtype `dt` materialises
     * as. Every unpack path in the tree routes through here so none of them can
     * drift: an NDT_INT64 element is an exact Integer read through the exact
     * accessor (ndt_get/ndt_set are exact only to 2^53), everything else is a
     * Real or a Complex[Real, Real]. */
    if (dt == NDT_INT64)
        return expr_new_integer(ndt_get_i(buf, k, dt));
    if (dt == NDT_BOOL)
        return expr_new_symbol(((const uint8_t*)buf)[k] ? SYM_True : SYM_False);
    double re, im;
    ndt_get(buf, k, dt, &re, &im);
    if (ndt_is_complex(dt)) {
        Expr* args[2] = { expr_new_real(re), expr_new_real(im) };
        return expr_new_function(expr_new_symbol(SYM_Complex), args, 2);
    }
    return expr_new_real(re);
}

Expr* ndarray_element_to_expr(const Expr* a, size_t k) {
    return ndarray_buffer_element_to_expr(a->data.ndarray.data, k,
                                          a->data.ndarray.dtype);
}

/* Integer or Real scalar → double. Used for the components of a Complex[] leaf
 * as well as bare real leaves. */
static bool leaf_real(const Expr* e, double* out) {
    if (e->type == EXPR_INTEGER) { *out = (double)e->data.integer; return true; }
    if (e->type == EXPR_REAL) { *out = e->data.real; return true; }
    return false;
}

/* Machine-precision-packable leaf for dtype `dt`, decoded into a (re, im) pair.
 * Real dtypes accept Integer/Real only. Complex dtypes additionally accept a
 * Complex[re, im] literal (and a bare real, im=0). BigInt/Rational/MPFR/symbolic
 * all fail packing so the caller falls back to a nested List. */
/* An element of an NDT_INT64 buffer: an exact machine Integer and nothing else.
 *
 * Not `leaf_to_component`, which routes through a double — that would round
 * 9007199254740993 on the way in, and would silently accept 1.5 as an element of
 * an integer array.  A bigint leaf does not fit and is refused here, so the call
 * falls back to the interpreter, which has GMP. */
static bool leaf_to_int64(const Expr* e, int64_t* out) {
    if (!e || e->type != EXPR_INTEGER) return false;
    *out = e->data.integer;
    return true;
}

static bool leaf_to_component(const Expr* e, NDType dt, double* re, double* im) {
    if (dt == NDT_BOOL) {
        /* A bool buffer accepts the two symbols True/False and nothing else, so
         * `NDArray[{1, 0}, DataType -> "bool"]` declines to the interpreter rather
         * than silently reinterpreting integers as truth values. */
        if (e && e->type == EXPR_SYMBOL && e->data.symbol.name == SYM_True)  { *re = 1.0; *im = 0.0; return true; }
        if (e && e->type == EXPR_SYMBOL && e->data.symbol.name == SYM_False) { *re = 0.0; *im = 0.0; return true; }
        return false;
    }
    if (dt == NDT_INT64) {
        int64_t v;
        if (!leaf_to_int64(e, &v)) return false;
        *re = (double)v; *im = 0.0;      /* probe_dims only asks "is this legal" */
        return true;
    }
    *im = 0.0;
    if (leaf_real(e, re)) return true;
    if (ndt_is_complex(dt) && head_is(e, SYM_Complex) &&
        e->data.function.arg_count == 2) {
        return leaf_real(e->data.function.args[0], re) &&
               leaf_real(e->data.function.args[1], im);
    }
    return false;
}

/* Recursive rank/shape probe, mirroring linalg/util.c's get_tensor_dims but
 * over `int64_t dims[NDARRAY_MAX_RANK]` and rejecting leaves not packable at
 * dtype `dt` up front. Returns 0 for a non-List leaf, -1 for jagged/non-numeric,
 * else the rank. */
static int probe_dims(const Expr* e, int64_t* dims, NDType dt) {
    if (!head_is(e, SYM_List)) return 0;
    int64_t len = (int64_t)e->data.function.arg_count;
    dims[0] = len;
    if (len == 0) return -1; /* empty: nothing to pack, degrade to List */

    int sub_rank = probe_dims(e->data.function.args[0], dims + 1, dt);
    if (sub_rank == 0) {
        double r, im;
        if (!leaf_to_component(e->data.function.args[0], dt, &r, &im)) return -1;
    } else if (sub_rank < 0) {
        return -1;
    }
    for (int64_t i = 1; i < len; i++) {
        int64_t cur[NDARRAY_MAX_RANK];
        int cur_rank = probe_dims(e->data.function.args[i], cur, dt);
        if (cur_rank != sub_rank) return -1;
        if (cur_rank == 0) {
            double r, im;
            if (!leaf_to_component(e->data.function.args[i], dt, &r, &im)) return -1;
        }
        for (int j = 0; j < sub_rank; j++) {
            if (cur[j] != dims[j + 1]) return -1;
        }
    }
    return sub_rank + 1;
}

static void flatten_into(const Expr* e, void* flat, size_t* idx, NDType dt) {
    if (head_is(e, SYM_List)) {
        for (size_t i = 0; i < e->data.function.arg_count; i++) {
            flatten_into(e->data.function.args[i], flat, idx, dt);
        }
    } else if (dt == NDT_INT64) {
        int64_t v = 0;
        leaf_to_int64(e, &v);               /* already validated by probe_dims */
        ndt_set_i(flat, (*idx)++, dt, v);   /* EXACT: ndt_set would round */
    } else {
        double re = 0.0, im = 0.0;
        leaf_to_component(e, dt, &re, &im); /* already validated by probe_dims */
        ndt_set(flat, (*idx)++, dt, re, im);
    }
}

Expr* ndarray_from_nested_list(const Expr* list, NDType dtype) {
    if (!head_is(list, SYM_List)) return NULL;
    int64_t dims[NDARRAY_MAX_RANK];
    int rank = probe_dims(list, dims, dtype);
    if (rank <= 0 || rank >= NDARRAY_MAX_RANK) return NULL;

    size_t n = 1;
    for (int i = 0; i < rank; i++) n *= (size_t)dims[i];
    void* data = malloc(ndt_elem_size(dtype) * n);
    if (!data) return NULL;
    size_t idx = 0;
    flatten_into(list, data, &idx, dtype);

    return expr_new_ndarray_raw(rank, dims, data, dtype); /* takes ownership of data */
}

/* Recursive rebuild of one axis-level of the nested List tree, mirroring
 * linalg/dot.c's build_tensor but reading from a flat double* rather than
 * an Expr** buffer. `idx` is the running cursor into `data`. */
static Expr* rebuild_level(const int64_t* dims, int rank, int level,
                            const void* data, NDType dt, size_t* idx) {
    if (level == rank) {
        /* The element HEAD is decided in exactly one place so no rebuild path can
         * drift: an int64 buffer rebuilds as exact Integers (through the EXACT
         * accessor, since ndt_get loses anything above 2^53), a bool buffer as
         * True/False, everything else as a Real or Complex[re, im]. This is the
         * path a Compile[] array result comes back on. */
        return ndarray_buffer_element_to_expr(data, (*idx)++, dt);
    }
    int64_t len = dims[level];
    Expr** args = malloc(sizeof(Expr*) * (size_t)len);
    for (int64_t i = 0; i < len; i++) {
        args[i] = rebuild_level(dims, rank, level + 1, data, dt, idx);
    }
    Expr* result = expr_new_function(expr_new_symbol(SYM_List), args, (size_t)len);
    free(args);
    return result;
}

Expr* ndarray_from_nested_list_like(const Expr* src, const Expr* list, NDType dtype) {
    Expr* out = ndarray_from_nested_list(list, dtype);
    if (out && src && is_ndarray(src))
        out->data.ndarray.present_as = src->data.ndarray.present_as;
    return out;
}

Expr* ndarray_to_nested_list(const Expr* a) {
    size_t idx = 0;
    return rebuild_level(a->data.ndarray.dims, a->data.ndarray.rank, 0,
                          a->data.ndarray.data, a->data.ndarray.dtype, &idx);
}

Expr* ndarray_unpack_top_level(const Expr* a) {
    if (!is_ndarray(a) || a->data.ndarray.rank < 1) return NULL;
    int64_t n = a->data.ndarray.dims[0];
    Expr** rows = malloc(sizeof(Expr*) * (n > 0 ? (size_t)n : 1));
    if (!rows) return NULL;
    for (int64_t i = 0; i < n; i++) {
        /* a[[i+1]]: 1-based; a scalar leaf for rank 1, else a packed sub-array
         * inheriting `a`'s presentation (ndarray_part builds through
         * expr_new_ndarray_like). No non-integer subscript, so *degrade is only
         * ever set on an internal failure -- treated the same as NULL below. */
        Expr* idx = expr_new_integer(i + 1);
        bool degrade = false;
        Expr* row = ndarray_part(a, &idx, 1, &degrade);
        expr_free(idx);
        if (!row) {
            for (int64_t j = 0; j < i; j++) expr_free(rows[j]);
            free(rows);
            return NULL;
        }
        rows[i] = row;
    }
    Expr* list = expr_new_function(expr_new_symbol(SYM_List), rows, (size_t)(n > 0 ? n : 0));
    free(rows);
    return list;
}

/* Per-axis index selection for ndarray_part's general (sliced) path. `keep` is
 * false for an integer subscript (the axis is dropped from the result) and true
 * for All / Span / a List of positions (the axis survives with `n` selected
 * source positions listed 0-based in `pos`). `pos` is always heap-allocated
 * (length 1 for a dropped axis) so cleanup is uniform. */
typedef struct { int64_t* pos; int64_t n; bool keep; } NDAxisSel;

/* Status codes for build_axis_selector: OK, or leave the whole Part alone. */
#define NDPART_OK       0
#define NDPART_DEGRADE  1   /* spec is valid but not natively handled -> delist */
#define NDPART_INVALID  2   /* out-of-range subscript -> leave Part unevaluated */

/* Resolve a 1-based (possibly negative) subscript against axis length `len` to
 * a 0-based position, or return false if out of range. */
static bool nd_resolve_index(int64_t k, int64_t len, int64_t* pos0) {
    if (k < 0) k = len + k + 1;
    if (k < 1 || k > len) return false;
    *pos0 = k - 1;
    return true;
}

/* Fill `sel` for one axis of length `len` from `spec` (NULL means an implicit
 * trailing All). Mirrors the List-path Span/All/List semantics in part.c. */
static int build_axis_selector(const Expr* spec, int64_t len, NDAxisSel* sel) {
    sel->pos = NULL; sel->n = 0; sel->keep = false;

    /* Implicit trailing All, or an explicit All symbol: keep every position. */
    if (spec == NULL ||
        (spec->type == EXPR_SYMBOL && spec->data.symbol.name == SYM_All)) {
        sel->pos = malloc(sizeof(int64_t) * (size_t)(len > 0 ? len : 1));
        if (!sel->pos) return NDPART_DEGRADE;
        for (int64_t i = 0; i < len; i++) sel->pos[i] = i;
        sel->n = len; sel->keep = true;
        return NDPART_OK;
    }

    /* Integer subscript: drop the axis, fix a single position. */
    if (spec->type == EXPR_INTEGER) {
        int64_t p;
        if (!nd_resolve_index(spec->data.integer, len, &p)) return NDPART_INVALID;
        sel->pos = malloc(sizeof(int64_t));
        if (!sel->pos) return NDPART_DEGRADE;
        sel->pos[0] = p; sel->n = 1; sel->keep = false;
        return NDPART_OK;
    }

    if (spec->type == EXPR_FUNCTION && spec->data.function.head->type == EXPR_SYMBOL) {
        const char* h = spec->data.function.head->data.symbol.name;

        /* Span[start, end, step] with the same start/end/step resolution the
         * List path uses (Integer / All / UpTo per component). */
        if (h == SYM_Span) {
            int64_t start = 1, end = len, step = 1;
            size_t argc = spec->data.function.arg_count;
            const Expr* const* sa = (const Expr* const*)spec->data.function.args;
            for (size_t c = 0; c < argc && c < 3; c++) {
                const Expr* e = sa[c];
                bool is_all = (e->type == EXPR_SYMBOL && e->data.symbol.name == SYM_All);
                bool is_upto = (e->type == EXPR_FUNCTION &&
                                e->data.function.head->type == EXPR_SYMBOL &&
                                e->data.function.head->data.symbol.name == SYM_UpTo &&
                                e->data.function.arg_count == 1 &&
                                e->data.function.args[0]->type == EXPR_INTEGER);
                int64_t v = 0;
                if (e->type == EXPR_INTEGER) v = e->data.integer;
                else if (is_upto) v = e->data.function.args[0]->data.integer;
                else if (!is_all) return NDPART_DEGRADE;

                if (c == 0) {          /* start */
                    if (is_all) start = 1;
                    else { if (is_upto && v > len) v = len; start = v < 0 ? len + v + 1 : v; }
                } else if (c == 1) {   /* end */
                    if (is_all) end = len;
                    else { if (is_upto && v > len) v = len; end = v < 0 ? len + v + 1 : v; }
                } else {               /* step */
                    if (is_all) step = 1;
                    else if (is_upto) return NDPART_DEGRADE;
                    else step = v;
                    if (step == 0) return NDPART_INVALID;
                }
            }
            int64_t count = 0;
            if (step > 0) { if (start <= end && start >= 1 && end <= len) count = (end - start) / step + 1; }
            else          { if (start >= end && start <= len && end >= 1) count = (start - end) / (-step) + 1; }
            if (count <= 0) return NDPART_DEGRADE;   /* empty span -> exact List {} */
            sel->pos = malloc(sizeof(int64_t) * (size_t)count);
            if (!sel->pos) return NDPART_DEGRADE;
            int64_t cur = start;
            for (int64_t i = 0; i < count; i++) { sel->pos[i] = cur - 1; cur += step; }
            sel->n = count; sel->keep = true;
            return NDPART_OK;
        }

        /* A List of plain integer positions (fancy gather). Any non-integer
         * entry, or an empty list, degrades to the exact List-path result. */
        if (h == SYM_List) {
            size_t m = spec->data.function.arg_count;
            if (m == 0) return NDPART_DEGRADE;
            sel->pos = malloc(sizeof(int64_t) * m);
            if (!sel->pos) return NDPART_DEGRADE;
            for (size_t i = 0; i < m; i++) {
                const Expr* e = spec->data.function.args[i];
                int64_t p;
                if (e->type != EXPR_INTEGER || !nd_resolve_index(e->data.integer, len, &p)) {
                    free(sel->pos); sel->pos = NULL;
                    return (e->type == EXPR_INTEGER) ? NDPART_INVALID : NDPART_DEGRADE;
                }
                sel->pos[i] = p;
            }
            sel->n = (int64_t)m; sel->keep = true;
            return NDPART_OK;
        }
    }

    /* A PACKED list of positions -- the same fancy gather as the List arm
     * above, arriving in the representation the rest of the system now hands
     * back. Flatten, Range, RandomInteger, Ordering and every int64 kernel
     * produce a packed list, so without this arm `x[[idx]]` -- the operation
     * every sparse-matrix and graph kernel is built out of -- degraded the
     * whole Part and materialised BOTH arrays: a 1.6e6-index gather out of a
     * 100000-element vector cost 389 ms against 15.7 ms once the index buffer
     * is read directly, and a PageRank built on it 14.1 s against 486 ms.
     *
     * is_packed_list, not is_ndarray: a VISIBLE NDArray[...] is not a List and
     * the List path would not have accepted one, so the two surfaces must not
     * start disagreeing here. Rank 1 only, and int64 only -- a Real position is
     * Part::pkspec1 in Mathematica, and the List arm above rejects it too. */
    if (is_packed_list(spec) &&
        spec->data.ndarray.rank == 1 &&
        spec->data.ndarray.dtype == NDT_INT64) {
        int64_t m = spec->data.ndarray.dims[0];
        if (m <= 0) return NDPART_DEGRADE;          /* {} -> exact List path */
        sel->pos = malloc(sizeof(int64_t) * (size_t)m);
        if (!sel->pos) return NDPART_DEGRADE;
        const int64_t* src = (const int64_t*)spec->data.ndarray.data;
        for (int64_t i = 0; i < m; i++) {
            if (!nd_resolve_index(src[i], len, &sel->pos[i])) {
                free(sel->pos); sel->pos = NULL;
                return NDPART_INVALID;
            }
        }
        sel->n = m; sel->keep = true;
        return NDPART_OK;
    }

    return NDPART_DEGRADE;   /* unrecognised spec (Key, pattern, ...) */
}

Expr* ndarray_part(const Expr* a, Expr** indices, size_t nindices, bool* degrade) {
    *degrade = false;
    int rank = a->data.ndarray.rank;
    const int64_t* dims = a->data.ndarray.dims;
    NDType dt = a->data.ndarray.dtype;

    if (nindices == 0) return NULL;               /* caller supplies >= 1 index */
    if (nindices > (size_t)rank) return NULL;     /* too many subscripts: partw */

    /* Fast path: every subscript is a plain integer. Fixing the leading axes of
     * a row-major buffer selects a contiguous block, so this is O(1) for a
     * scalar leaf and a single memcpy for a sub-array. */
    bool all_int = true;
    for (size_t i = 0; i < nindices; i++)
        if (indices[i]->type != EXPR_INTEGER) { all_int = false; break; }

    if (all_int) {
        size_t offset = 0;
        for (size_t i = 0; i < nindices; i++) {
            int64_t p;
            if (!nd_resolve_index(indices[i]->data.integer, dims[i], &p)) return NULL;
            int64_t stride = 1;
            for (int j = (int)i + 1; j < rank; j++) stride *= dims[j];
            offset += (size_t)p * (size_t)stride;
        }
        if ((size_t)rank == nindices)             /* fully indexed -> scalar leaf */
            return ndarray_buffer_element_to_expr(a->data.ndarray.data, offset, dt);
        int subrank = rank - (int)nindices;
        int64_t subdims[NDARRAY_MAX_RANK];
        size_t subsize = 1;
        for (int j = 0; j < subrank; j++) {
            subdims[j] = dims[nindices + (size_t)j];
            subsize *= (size_t)subdims[j];
        }
        size_t esz = ndt_elem_size(dt);
        void* out = malloc(esz * subsize);
        if (!out) return NULL;
        memcpy(out, (const char*)a->data.ndarray.data + offset * esz, esz * subsize);
        return expr_new_ndarray_like(a, subrank, subdims, out, dt); /* takes ownership */
    }

    /* General path: a mix of Integer / All / Span / List subscripts (plus
     * implicit trailing All axes). Build a per-axis list of source positions,
     * then gather into a packed result via a mixed-radix walk over all axes
     * (dropped integer axes have radix 1, so they contribute a fixed digit and
     * do not appear in the output shape). */
    NDAxisSel sel[NDARRAY_MAX_RANK];
    for (int i = 0; i < rank; i++) { sel[i].pos = NULL; sel[i].n = 0; sel[i].keep = false; }

    int status = NDPART_OK;
    for (int i = 0; i < rank; i++) {
        const Expr* spec = ((size_t)i < nindices) ? indices[i] : NULL;
        status = build_axis_selector(spec, dims[i], &sel[i]);
        if (status != NDPART_OK) break;
    }
    if (status != NDPART_OK) {
        for (int i = 0; i < rank; i++) free(sel[i].pos);
        if (status == NDPART_DEGRADE) *degrade = true;
        return NULL;   /* INVALID -> leave unevaluated; DEGRADE -> caller delists */
    }

    int subrank = 0;
    int64_t subdims[NDARRAY_MAX_RANK];
    size_t total = 1;
    for (int i = 0; i < rank; i++) {
        if (sel[i].keep) subdims[subrank++] = sel[i].n;
        total *= (size_t)sel[i].n;
    }

    int64_t stride[NDARRAY_MAX_RANK];
    { int64_t s = 1; for (int i = rank - 1; i >= 0; i--) { stride[i] = s; s *= dims[i]; } }

    size_t esz = ndt_elem_size(dt);
    void* out = malloc(esz * (total ? total : 1));
    if (!out) { for (int i = 0; i < rank; i++) free(sel[i].pos); return NULL; }

    /* A selector that is a CONTIGUOUS unit-step run on every axis is a block
     * copy, not a gather. The general walk below costs a modulo and a division
     * PER AXIS PER ELEMENT plus an indirect position lookup, which is what made
     * v[[2 ;; -1]] cost 14 ms where the identical Drop[v, 1] cost 0.9 --
     * a plain memcpy of the same bytes. Spans are how array code names a
     * sub-range, so this is the common shape, not a corner. */
    bool contig = (total > 0);
    for (int i = 0; i < rank && contig; i++)
        for (int64_t k = 1; k < sel[i].n; k++)
            if (sel[i].pos[k] != sel[i].pos[k - 1] + 1) { contig = false; break; }
    if (contig) {
        /* Innermost axis supplies the contiguous run; the outer axes index which
         * run, so there are total/run copies, not total. */
        size_t run = (size_t)sel[rank - 1].n;
        size_t nrows = total / run;
        for (size_t ri = 0; ri < nrows; ri++) {
            size_t rem = ri, src = (size_t)sel[rank - 1].pos[0] * (size_t)stride[rank - 1];
            for (int i = rank - 2; i >= 0; i--) {
                int64_t d = sel[i].n;
                src += (size_t)sel[i].pos[rem % (size_t)d] * (size_t)stride[i];
                rem /= (size_t)d;
            }
            memcpy((char*)out + ri * run * esz,
                   (const char*)a->data.ndarray.data + src * esz, run * esz);
        }
        for (int i = 0; i < rank; i++) free(sel[i].pos);
        return expr_new_ndarray_like(a, subrank, subdims, out, dt);
    }

    for (size_t oi = 0; oi < total; oi++) {
        size_t rem = oi, src = 0;
        for (int i = rank - 1; i >= 0; i--) {
            int64_t d = sel[i].n;                 /* radix (>=1) */
            int64_t digit = (int64_t)(rem % (size_t)d);
            rem /= (size_t)d;
            src += (size_t)sel[i].pos[digit] * (size_t)stride[i];
        }
        /* Source and destination share `dt`, so this is a copy, not a
         * conversion -- move the bytes rather than round-tripping through the
         * (double, double) pair, which is both slower and inexact above 2^53
         * for an int64 buffer. */
        memcpy((char*)out + oi * esz,
               (const char*)a->data.ndarray.data + src * esz, esz);
    }

    for (int i = 0; i < rank; i++) free(sel[i].pos);

    if (subrank == 0) {                           /* all axes dropped -> scalar */
        Expr* leaf = ndarray_buffer_element_to_expr(out, 0, dt);
        free(out);
        return leaf;
    }
    return expr_new_ndarray_like(a, subrank, subdims, out, dt); /* takes ownership */
}

/* ---------------------------------------------------------------------------
 * Part assignment, IN PLACE.
 *
 * `a[[spec...]] = rhs` writes the selected positions of `a`'s buffer directly
 * instead of rebuilding the array. Mutating in place is only sound because the
 * one caller — compiled bytecode — emits this exclusively for arrays the
 * running program OWNS (a Module local or a temporary). An argument array is
 * borrowed and is rejected at emit time.
 *
 * The positions come from the SAME build_axis_selector and mixed-radix walk
 * that ndarray_part gathers through, so a read and a write of one spec can
 * never disagree about which elements that spec names.
 *
 * `rhs` is either a single number, broadcast to every selected position, or an
 * NDArray whose SHAPE equals the selection's (the dims of the kept axes, in
 * order), assigned element-wise. Returns false for anything else — an
 * unsupported spec, an out-of-range subscript, a shape mismatch, or a complex
 * value into a real buffer — having written nothing, so the compiled call fails
 * cleanly and the interpreter re-runs the whole body.
 *
 * The shape test is exact, not an element count. WL distributes a list
 * right-hand side level by level and broadcasts it whole wherever its length
 * differs from the number of positions selected at that level: on a 4x4 `m`,
 * `m[[{1, 2}]] = Range[8]` stores the 8-vector into BOTH rows. A count-only
 * check saw 8 == 2*4 and filled the rows element-wise -- a different answer.
 * Every other shape is left to the List path (src/part.c), which implements
 * the level-wise rule.
 * ------------------------------------------------------------------------ */
bool ndarray_part_set(Expr* a, Expr* const* indices, size_t nindices,
                      const Expr* rhs) {
    if (!a || a->type != EXPR_NDARRAY || !rhs) return false;
    int rank = a->data.ndarray.rank;
    const int64_t* dims = a->data.ndarray.dims;
    NDType dt = a->data.ndarray.dtype;
    if (nindices == 0 || nindices > (size_t)rank) return false;

    NDAxisSel sel[NDARRAY_MAX_RANK];
    for (int i = 0; i < rank; i++) { sel[i].pos = NULL; sel[i].n = 0; sel[i].keep = false; }

    int status = NDPART_OK;
    for (int i = 0; i < rank; i++) {
        const Expr* spec = ((size_t)i < nindices) ? indices[i] : NULL;
        status = build_axis_selector(spec, dims[i], &sel[i]);
        if (status != NDPART_OK) break;
    }
    if (status != NDPART_OK) {
        for (int i = 0; i < rank; i++) free(sel[i].pos);
        return false;
    }

    size_t total = 1;
    for (int i = 0; i < rank; i++) total *= (size_t)sel[i].n;

    /* Validate the whole right-hand side BEFORE the first store, so a rejected
     * assignment leaves the buffer exactly as it was. */
    bool rhs_is_arr = (rhs->type == EXPR_NDARRAY);
    double sre = 0.0, sim = 0.0;
    if (rhs_is_arr) {
        int kept = 0;
        bool shape_ok = true;
        for (int i = 0; i < rank && shape_ok; i++) {
            if (!sel[i].keep) continue;
            shape_ok = kept < rhs->data.ndarray.rank &&
                       rhs->data.ndarray.dims[kept] == sel[i].n;
            kept++;
        }
        if (!shape_ok || kept != rhs->data.ndarray.rank) {
            for (int i = 0; i < rank; i++) free(sel[i].pos);
            return false;
        }
        if (ndt_is_complex(rhs->data.ndarray.dtype) && !ndt_is_complex(dt)) {
            for (int i = 0; i < rank; i++) free(sel[i].pos);
            return false;
        }
    } else if (!leaf_to_component(rhs, dt, &sre, &sim)) {
        /* Same packability rule a List uses to become a buffer of this dtype,
         * so it also rejects a complex value into a real array. */
        for (int i = 0; i < rank; i++) free(sel[i].pos);
        return false;
    }

    int64_t stride[NDARRAY_MAX_RANK];
    { int64_t s = 1; for (int i = rank - 1; i >= 0; i--) { stride[i] = s; s *= dims[i]; } }

    for (size_t oi = 0; oi < total; oi++) {
        size_t rem = oi, dstpos = 0;
        for (int i = rank - 1; i >= 0; i--) {
            int64_t d = sel[i].n;                 /* radix (>=1) */
            int64_t digit = (int64_t)(rem % (size_t)d);
            rem /= (size_t)d;
            dstpos += (size_t)sel[i].pos[digit] * (size_t)stride[i];
        }
        double re = sre, im = sim;
        if (rhs_is_arr) ndt_get(rhs->data.ndarray.data, oi, rhs->data.ndarray.dtype, &re, &im);
        ndt_set(a->data.ndarray.data, dstpos, dt, re, im);
    }

    for (int i = 0; i < rank; i++) free(sel[i].pos);
    return true;
}

/* |x| as an unsigned word, branch-free (INT64_MIN gives 2^63). OR-ing these
 * over a buffer gives an upper bound on its largest magnitude that is under
 * twice the true one -- enough for a bound, and the loop vectorises where a
 * running max with a compare does not. */
static inline uint64_t nd_mag_u64(int64_t x) {
    uint64_t m = (uint64_t)0 - ((uint64_t)x >> 63);  /* all ones when negative */
    return ((uint64_t)x ^ m) - m;
}

void* nd_dot2_buf(const void* pa, NDType dta, int rankA, const int64_t* dimsA,
                  const void* pb, NDType dtb, int rankB, const int64_t* dimsB,
                  NDType* dtc_out, bool* shape_error) {
    if (rankA < 1 || rankA > 2 || rankB < 1 || rankB > 2) return NULL;
    int64_t K = dimsA[rankA - 1];
    if (K != dimsB[0]) { *shape_error = true; return NULL; }

    int64_t Ra = (rankA == 2) ? dimsA[0] : 1;
    int64_t Sb = (rankB == 2) ? dimsB[1] : 1;

    if (dta == NDT_BOOL || dtb == NDT_BOOL) return NULL;  /* not numeric; see ndarray_map_unary */
    NDType dtc = ndt_promote(dta, dtb);
    *dtc_out = dtc;
    size_t count = (size_t)(Ra * Sb);
    void* out = malloc(ndt_elem_size(dtc) * (count ? count : 1));

    if (dta == NDT_INT64 || dtb == NDT_INT64) {
        /* Range[10^6] . Range[10^6] is about 3.3e17 -- well past 2^53, so the
         * double path would answer with a rounded Real. Accumulate exactly, and
         * abandon on the first overflow so the List path gives the bigint. Mixed
         * int/float is left to the promoted double path below, where inexactness
         * is already the right answer. */
        if (dta == NDT_INT64 && dtb == NDT_INT64) {
            /* Bound every partial sum up front, |a|max |b|max K (each max
             * taken as an OR of magnitudes, at most 2x the true one), and pick the
             * cheapest loop that is exact for it (an LWE R.A, entries < 2^12
             * and K = 512, went from 102 ms on the checked loop to BLAS speed):
             *   < 2^48  BLAS on doubles. Every partial sum is an integer below
             *           2^53 whatever order BLAS adds in, so the double result
             *           is the exact one; the margin under 2^53 covers a BLAS
             *           that forms sums of operands before multiplying.
             *   < 2^63  an unchecked int64 loop, in row-streaming i-k-j order.
             *   else    the checked loop, abandoning on the first overflow so
             *           the List path answers with GMP. */
            const int64_t* A = (const int64_t*)pa;
            const int64_t* B = (const int64_t*)pb;
            int64_t* od = (int64_t*)out;
            uint64_t ma = 0, mb = 0;
            for (size_t i = 0, n = (size_t)(K * Sb); i < n; i++) mb |= nd_mag_u64(B[i]);
            if (Sb == 1) {
                /* Rows of A against one vector. Each row is bounded on its own
                 * while it sits in L1 -- a separate pass over the whole of A
                 * cost as much as the product (Mod[A . s + e, q], 512^2) -- and
                 * runs unchecked on four accumulators (each a subset sum, so
                 * within the row's bound), or checked when the bound is past
                 * 2^63. */
                for (int64_t r = 0; r < Ra; r++) {
                    const int64_t* ar = A + r * K;
                    uint64_t mr = 0;
                    for (int64_t k = 0; k < K; k++) mr |= nd_mag_u64(ar[k]);
                    if ((double)mr * (double)mb * (double)K < 9.0e18) {
                        int64_t s0 = 0, s1 = 0, s2 = 0, s3 = 0, k = 0;
                        for (; k + 4 <= K; k += 4) {
                            s0 += ar[k] * B[k];         s1 += ar[k + 1] * B[k + 1];
                            s2 += ar[k + 2] * B[k + 2]; s3 += ar[k + 3] * B[k + 3];
                        }
                        for (; k < K; k++) s0 += ar[k] * B[k];
                        od[r] = s0 + s1 + s2 + s3;
                    } else {
                        int64_t sum = 0;
                        for (int64_t k = 0; k < K; k++) {
                            int64_t t;
                            if (ci_mul_i64(ar[k], B[k], &t) || ci_add_i64(sum, t, &sum)) {
                                free(out); return NULL;
                            }
                        }
                        od[r] = sum;
                    }
                }
                goto dot_done;
            }
            for (size_t i = 0, n = (size_t)(Ra * K); i < n; i++) ma |= nd_mag_u64(A[i]);
            double bound = (double)ma * (double)mb * (double)K;
            /* BLAS only for matrix . matrix: there each converted element is
             * used Sb (or Ra) times. A matrix . vector touches each element of
             * A once, so the int -> double copy costs as much as the product:
             * Mod[A . s + e, q] at 512^2 went 165 -> 355 us through dgemv. */
            if (bound < 2.8e14 && rankA == 2 && rankB == 2 &&
                nd_dot_i64_via_f64(A, rankA, dimsA, B, rankB, dimsB, od))
                goto dot_done;
            if (bound < 9.0e18) {
                memset(od, 0, sizeof(int64_t) * count);
                for (int64_t r = 0; r < Ra; r++) {
                    int64_t* orow = od + r * Sb;
                    for (int64_t k = 0; k < K; k++) {
                        int64_t av = A[r * K + k];
                        if (av == 0) continue;
                        const int64_t* brow = B + k * Sb;
                        for (int64_t s = 0; s < Sb; s++) orow[s] += av * brow[s];
                    }
                }
                goto dot_done;
            }
            for (int64_t r = 0; r < Ra; r++)
                for (int64_t s = 0; s < Sb; s++) {
                    int64_t sum = 0;
                    for (int64_t k = 0; k < K; k++) {
                        int64_t t;
                        if (ci_mul_i64(((const int64_t*)pa)[r * K + k],
                                       ((const int64_t*)pb)[k * Sb + s], &t) ||
                            ci_add_i64(sum, t, &sum)) { free(out); return NULL; }
                    }
                    od[r * Sb + s] = sum;
                }
            goto dot_done;
        }
    }
    if (dta == NDT_FLOAT64 && dtb == NDT_FLOAT64) {
        /* Preserved hot path: real double triple loop, no per-element widening. */
        double* od = (double*)out;
        for (int64_t r = 0; r < Ra; r++)
            for (int64_t s = 0; s < Sb; s++) {
                double sum = 0.0;
                for (int64_t k = 0; k < K; k++)
                    sum += ((const double*)pa)[r * K + k] *
                           ((const double*)pb)[k * Sb + s];
                od[r * Sb + s] = sum;
            }
    } else {
        for (int64_t r = 0; r < Ra; r++)
            for (int64_t s = 0; s < Sb; s++) {
                double sre = 0.0, sim = 0.0;
                for (int64_t k = 0; k < K; k++) {
                    double ar, ai, br, bi;
                    ndt_get(pa, (size_t)(r * K + k), dta, &ar, &ai);
                    ndt_get(pb, (size_t)(k * Sb + s), dtb, &br, &bi);
                    sre += ar * br - ai * bi;
                    sim += ar * bi + ai * br;
                }
                ndt_set(out, (size_t)(r * Sb + s), dtc, sre, sim);
            }
    }

dot_done:;
    return out;
}

Expr* ndarray_dot2(const Expr* a, const Expr* b, bool* shape_error) {
    int rankA = a->data.ndarray.rank;
    int rankB = b->data.ndarray.rank;
    const int64_t* dimsA = a->data.ndarray.dims;
    const int64_t* dimsB = b->data.ndarray.dims;
    NDType dtc = NDT_FLOAT64;
    void* out = nd_dot2_buf(a->data.ndarray.data, a->data.ndarray.dtype, rankA, dimsA,
                            b->data.ndarray.data, b->data.ndarray.dtype, rankB, dimsB,
                            &dtc, shape_error);
    if (!out) return NULL;
    int64_t Ra = (rankA == 2) ? dimsA[0] : 1;
    int64_t Sb = (rankB == 2) ? dimsB[1] : 1;
    int rankC = rankA + rankB - 2;
    if (rankC == 0) {
        Expr* leaf = ndarray_buffer_element_to_expr(out, 0, dtc);
        free(out);
        return leaf;
    }
    int64_t dimsC[2];
    if (rankC == 1) dimsC[0] = (rankA == 2) ? Ra : Sb;
    else { dimsC[0] = Ra; dimsC[1] = Sb; }
    return expr_new_ndarray_like(nd_present_src2(a, b), rankC, dimsC, out, dtc); /* takes ownership of out */
}

static bool same_shape(const Expr* a, const Expr* b) {
    if (a->data.ndarray.rank != b->data.ndarray.rank) return false;
    for (int i = 0; i < a->data.ndarray.rank; i++) {
        if (a->data.ndarray.dims[i] != b->data.ndarray.dims[i]) return false;
    }
    return true;
}

/* Decode a numeric scalar operand (Integer / Real / Complex[re,im]) into a
 * (re, im) pair. Returns false for a symbolic or non-machine scalar, so a Plus /
 * Times containing such a term falls through to the generic symbolic path. */
/* A real numeric scalar (Integer / Real / BigInt / MPFR / Rational) at its
 * machine value.  An NDArray is a machine-float buffer, so a Rational / BigInt /
 * MPFR scalar broadcasts at its machine value (no exactness to preserve). This
 * is what folds 1/2 NDArray[...] (= Times[1/2, NDArray]) and Mod[NDArray, 1/2]
 * instead of leaving them symbolic. Note leaf_real (used for List->buffer
 * packing) deliberately stays Integer/Real-only. */
static bool real_scalar_value(const Expr* e, double* re) {
    if (leaf_real(e, re)) return true;
    /* A BigInt, a Rational of any width, or an MPFR, read correctly rounded
     * (numeric_machine_value; mpz_get_d truncated). A value a double cannot
     * hold -- past DBL_MAX, or a nonzero value below DBL_MIN -- declines: the
     * buffer kernels would turn it into inf / a flushed zero, where the
     * element path keeps it at machine precision in MPFR ({1., 2.} 10^400
     * was {inf.0, inf.0}). */
    double v;
    bool ok = numeric_machine_value(e, &v);
#ifdef USE_MPFR
    if (!ok && e->type == EXPR_MPFR && mpfr_number_p(e->data.mpfr)) {
        v = mpfr_get_d(e->data.mpfr, MPFR_RNDN);
        ok = !(v == 0.0 && !mpfr_zero_p(e->data.mpfr));
    }
#endif
    if (!ok || !isfinite(v) || numeric_machine_subnormal(v)) return false;
    if (v == 0.0 && expr_numeric_sign((Expr*)e) != 0) return false;   /* underflowed */
    *re = v;
    return true;
}

static bool scalar_value(const Expr* e, double* re, double* im, bool* is_cplx) {
    *im = 0.0; *is_cplx = false;
    if (real_scalar_value(e, re)) return true;
    /* An exact numeric constant -- Pi, E, Sqrt[2], 100 Pi -- at its machine
     * value. Against a machine buffer it is what the element path computes
     * anyway (Pi 0.001 is a machine Real), so Sin[2 Pi 50 t] stays on the
     * buffer: before, the symbolic factor sent the product down the List
     * path, 1.06 s instead of 3.3 ms for 10^6 samples. An int64 buffer is
     * unaffected: nd_op_elementwise sends any non-Integer, non-Real scalar
     * beside exact integers to the List path, so Pi Range[3] stays exact. */
    if (e && e->type != EXPR_REAL && expr_is_numeric_quantity(e)) {
        Expr* v = numericalize_machine_unplanned(e);
        bool ok = false;
        if (v && v->type == EXPR_REAL && isfinite(v->data.real) && !numeric_machine_subnormal(v->data.real)) {
            *re = v->data.real; ok = true;
        } else if (v && head_is(v, SYM_Complex) && v->data.function.arg_count == 2 &&
                   v->data.function.args[0]->type == EXPR_REAL && v->data.function.args[1]->type == EXPR_REAL &&
                   isfinite(v->data.function.args[0]->data.real) && isfinite(v->data.function.args[1]->data.real)) {
            *re = v->data.function.args[0]->data.real; *im = v->data.function.args[1]->data.real;
            *is_cplx = true; ok = true;
        }
        expr_free(v);
        if (ok) return true;
    }
    /* Complex parts decode the same way: Complex[0, 1/2] (I/2) is as numeric
     * as Complex[0, 1].  Accepting only Integer/Real parts left
     * (I/2) * packedMatrix unevaluated -- neither broadcast here nor delisted
     * by the symbolic retry, which counts an exact complex as numeric. */
    if (head_is(e, SYM_Complex) && e->data.function.arg_count == 2 &&
        real_scalar_value(e->data.function.args[0], re) &&
        real_scalar_value(e->data.function.args[1], im)) {
        *is_cplx = true;
        return true;
    }
    return false;
}

/* Elementwise Plus (is_plus) / Times over a mix of NDArray and numeric-scalar
 * operands. numpy-style scalar broadcasting: a scalar operand (Integer / Real /
 * Complex) applies to every element; at least one operand must be an NDArray and
 * all NDArray operands must share a shape. A symbolic operand, or no NDArray at
 * all, returns NULL so the caller uses the generic symbolic path. Scalars are
 * "weak": they set the complex axis (a Complex scalar promotes the result to
 * complex) but do not widen the float precision, which is taken from the NDArray
 * operands (float32 array + 1 stays float32; float32 array + I -> complex32). */
/* Chunk context: the NDArray operands (ndops[0..mnd)), the once-folded scalar
 * constant (sc_re, sc_im — the sum of the scalar operands for Plus, their
 * product for Times), and the output. Pre-folding the scalars means the hot
 * loop only touches array buffers, so `c * arr` / `arr + c` vectorize. */
typedef struct {
    const NDOperand** ndops; size_t mnd; double sc_re, sc_im;
    bool is_plus, all_f64; void* out; NDType dtc;
} nd_ew_ctx;

/* True when a machine result is not a machine number under the boundary
 * policy (docs/design/numeric_tower_review.md): non-finite, a nonzero value
 * below DBL_MIN, or -- for a product -- a zero from nonzero factors (an
 * underflow). The element path keeps such a value at machine precision in
 * MPFR; the buffer cannot, so the kernel declines. Branch-free, so the f64
 * loop still vectorises. */
static inline int nd_ew_degenerate(double r, int nonzero_factors) {
    double m = fabs(r);
    return (int)!(m <= DBL_MAX) | ((m < DBL_MIN) & ((r != 0.0) | nonzero_factors));
}

/* The float64 lanes of nd_ew_chunk, fast.  One generic loop -- the
 * Plus/Times choice inside the innermost loop, every operand's data pointer
 * re-read through x->ndops[j] for every element, and the output possibly
 * aliasing them -- could not be vectorised, and the v0.6612 lane check (the
 * nonzero-factor tracking and the degeneracy reduction) then made it ~1.6x
 * slower still (Nest of a 4-term RotateLeft stencil, Accumulate's callers).
 * Here the pointers are hoisted into restrict locals and Plus/Times are
 * separate loops; one or two operands are a single fused pass, more are
 * folded two per pass.  The association is unchanged -- ((sc op a) op b) op
 * ... -- so every lane is bit-for-bit the generic loop's.  Times' "zero from
 * nonzero factors" (an underflow) re-reads the operands only for a lane that
 * came out exactly 0.  Returns false (a degenerate lane), true otherwise; -1
 * when the operand count is beyond the hoisting limit (the caller then uses
 * the generic loop). */
#define ND_EW_FAST_MAX 16
static int nd_ew_chunk_f64(const nd_ew_ctx* x, size_t lo, size_t hi) {
    size_t m = x->mnd;
    if (m == 0 || m > ND_EW_FAST_MAX) return -1;
    const double* src[ND_EW_FAST_MAX];
    for (size_t j = 0; j < m; j++) src[j] = (const double*)x->ndops[j]->data;
    double* restrict od = (double*)x->out;
    const double sc = x->sc_re;
    int bad = 0;
    /* first pass: operands 0 and (if present) 1 */
    {
        const double* restrict a = src[0];
        if (m == 1) {
            if (x->is_plus) for (size_t k = lo; k < hi; k++) od[k] = sc + a[k];
            else            for (size_t k = lo; k < hi; k++) od[k] = sc * a[k];
        } else {
            const double* restrict b = src[1];
            if (x->is_plus) for (size_t k = lo; k < hi; k++) od[k] = (sc + a[k]) + b[k];
            else            for (size_t k = lo; k < hi; k++) od[k] = (sc * a[k]) * b[k];
        }
    }
    /* further passes: two operands each, in order */
    for (size_t j = 2; j < m; j += 2) {
        const double* restrict a = src[j];
        if (j + 1 < m) {
            const double* restrict b = src[j + 1];
            if (x->is_plus) for (size_t k = lo; k < hi; k++) od[k] = (od[k] + a[k]) + b[k];
            else            for (size_t k = lo; k < hi; k++) od[k] = (od[k] * a[k]) * b[k];
        } else {
            if (x->is_plus) for (size_t k = lo; k < hi; k++) od[k] = od[k] + a[k];
            else            for (size_t k = lo; k < hi; k++) od[k] = od[k] * a[k];
        }
    }
    /* the lane check: non-finite or nonzero-subnormal (branch-free) ... */
    for (size_t k = lo; k < hi; k++) bad |= nd_ew_degenerate(od[k], 0);
    /* ... and, for a product, an exact 0 from nonzero factors */
    if (!x->is_plus && sc != 0.0 && !bad) {
        for (size_t k = lo; k < hi; k++) {
            if (od[k] != 0.0) continue;
            int nz = 1;
            for (size_t j = 0; j < m; j++) nz &= (src[j][k] != 0.0);
            if (nz) { bad = 1; break; }
        }
    }
    return !bad;
}

static bool nd_ew_chunk(void* c, size_t lo, size_t hi) {
    const nd_ew_ctx* x = (const nd_ew_ctx*)c;
    int bad = 0;
    if (x->all_f64) {
        int fast = nd_ew_chunk_f64(x, lo, hi);
        if (fast >= 0) return fast != 0;
        double* od = (double*)x->out;
        for (size_t k = lo; k < hi; k++) {
            double acc = x->sc_re;
            int nz = (acc != 0.0);
            for (size_t j = 0; j < x->mnd; j++) {
                double v = ((const double*)x->ndops[j]->data)[k];
                acc = x->is_plus ? acc + v : acc * v;
                nz &= (v != 0.0);
            }
            od[k] = acc;
            bad |= nd_ew_degenerate(acc, (!x->is_plus) & nz);
        }
    } else {
        for (size_t k = lo; k < hi; k++) {
            double are = x->sc_re, aim = x->sc_im;
            int nz = (are != 0.0) | (aim != 0.0);
            for (size_t j = 0; j < x->mnd; j++) {
                double vre, vim;
                ndt_get(x->ndops[j]->data, k, x->ndops[j]->dt, &vre, &vim);
                if (x->is_plus) { are += vre; aim += vim; }
                else {
                    double nre = are * vre - aim * vim;
                    double nim = are * vim + aim * vre;
                    are = nre; aim = nim;
                }
                nz &= (vre != 0.0) | (vim != 0.0);
            }
            ndt_set(x->out, k, x->dtc, are, aim);
            /* A complex product's parts can cancel to an exact zero, so only
             * the non-finite and nonzero-subnormal parts are degenerate here;
             * a whole product flushed to zero is caught by |z| below. */
            bad |= nd_ew_degenerate(are, 0) | nd_ew_degenerate(aim, 0);
            if (!x->is_plus && nz) bad |= (are == 0.0) & (aim == 0.0);
        }
    }
    return !bad;
}

/* Repeat each element of `small` across the trailing axes to fill `dims`.
 * `small`'s dims must already be a prefix of `dims` (the caller checks). */
static Expr* nd_broadcast_to(const Expr* small, const int64_t* dims, int rank) {
    int r = small->data.ndarray.rank;
    NDType dt = small->data.ndarray.dtype;
    size_t esz = ndt_elem_size(dt);
    size_t nsmall = ndarray_size(small);
    size_t inner = 1;
    for (int i = r; i < rank; i++) inner *= (size_t)dims[i];
    size_t total = nsmall * inner;
    void* out = malloc(esz * (total ? total : 1));
    if (!out) return NULL;
    if (esz == sizeof(uint64_t)) {           /* float64 and int64: the common case */
        const uint64_t* s = (const uint64_t*)small->data.ndarray.data;
        uint64_t* d = (uint64_t*)out;
        for (size_t i = 0; i < nsmall; i++) {
            uint64_t v = s[i];
            uint64_t* row = d + i * inner;
            for (size_t j = 0; j < inner; j++) row[j] = v;
        }
    } else {
        const char* s = (const char*)small->data.ndarray.data;
        char* d = (char*)out;
        for (size_t i = 0; i < nsmall; i++)
            for (size_t j = 0; j < inner; j++)
                memcpy(d + (i * inner + j) * esz, s + i * esz, esz);
    }
    return expr_new_ndarray_like(small, rank, dims, out, dt);
}

Expr* ndarray_elementwise(Expr** args, size_t n, bool is_plus, bool* degenerate) {
    if (degenerate) *degenerate = false;
    if (n == 0) return NULL;

    /* A bool array is not a numeric operand: {True, False} + {True, True} threads
     * to a List of unevaluated Plus[...] in Mathematica, it does not add as 1/0.
     * Decline so the arithmetic head's ndarray_int64_delist_retry (which also
     * covers bool) delists the operands and the List path reproduces that. */
    for (size_t i = 0; i < n; i++)
        if (args[i]->type == EXPR_NDARRAY &&
            args[i]->data.ndarray.dtype == NDT_BOOL) return NULL;

    /* A plain numeric List meeting a buffer: pack it first.
     *
     * The same trap Dot fell into (see dot_pack_operand in src/linalg/dot.c).
     * PACK_MIN_ELEMENTS judges each value on its own size, which is right for
     * blast radius and wrong for a binary operation, because the work is set by
     * the LARGEST operand. `RandomReal[{0,1},{8,100000}] - ConstantArray[0.3,8]`
     * has an 8-element right-hand side that is entirely correct to leave
     * unpacked, and that one decision put 800,000 elements back on the symbolic
     * path. Packing 8 doubles to avoid it is never a bad trade. */
    if (pack_any_created()) {
        bool have_nd = false, have_list = false;
        for (size_t i = 0; i < n; i++) {
            if (args[i]->type == EXPR_NDARRAY) have_nd = true;
            else if (head_is(args[i], SYM_List)) have_list = true;
        }
        if (have_nd && have_list) {
            Expr** packed = calloc(n, sizeof(Expr*));
            if (!packed) return NULL;
            bool changed = false;
            for (size_t i = 0; i < n; i++) {
                if (head_is(args[i], SYM_List)) {
                    packed[i] = pack_force(expr_copy(args[i]), false, NDT_FLOAT64);
                    if (packed[i] && packed[i]->type == EXPR_NDARRAY) changed = true;
                } else {
                    packed[i] = expr_copy(args[i]);
                }
            }
            /* `changed` also guards the recursion: without it a List that cannot
             * pack (symbolic elements) would re-enter here forever. */
            Expr* r = changed ? ndarray_elementwise(packed, n, is_plus, degenerate) : NULL;
            for (size_t i = 0; i < n; i++) expr_free(packed[i]);
            free(packed);
            if (changed) return r;      /* NULL here means genuinely not ours */
        }
    }

    /* Leading-axis broadcast, i.e. Listable threading across levels: a rank-2
     * operand and a rank-1 one pair element i of the vector with ROW i of the
     * matrix, so {{1,2,3},{4,5,6}} + {10,20} is {{11,12,13},{24,25,26}}. This is
     * NOT numpy broadcasting -- the smaller operand's dims must be a PREFIX of
     * the larger's, and a length mismatch is an error in both this language and
     * Wolfram's -- but it is the same buffer job, and it had no buffer path at
     * all: `RandomReal[{0,1},{8,100000}] - ConstantArray[0.3,8]` measured 322 ms
     * for 800,000 elements, ~357 ns each, because it fell through to generic
     * symbolic threading. Subtracting a row vector from a matrix is about as
     * common as array code gets (centroid distances, mean removal, per-column
     * scaling).
     *
     * Done by expanding the smaller operand and reusing the same-shape kernel
     * below, rather than by giving that kernel a per-operand stride: Plus and
     * Times are on nearly every evaluation in the system and their inner loop is
     * not worth complicating for this. The cost is one extra pass over the
     * result -- roughly 2x the ideal -- against the ~80x this removes. */
    {
        const Expr* big = NULL;
        bool ranks_differ = false;
        for (size_t i = 0; i < n; i++) {
            if (args[i]->type != EXPR_NDARRAY) continue;
            if (!big) { big = args[i]; continue; }
            int rb = big->data.ndarray.rank, ri = args[i]->data.ndarray.rank;
            if (ri != rb) ranks_differ = true;
            if (ri > rb) big = args[i];
        }
        if (ranks_differ) {
            int rank = big->data.ndarray.rank;
            const int64_t* dims = big->data.ndarray.dims;
            /* Every array operand's shape must be a prefix of the widest one.
             * Anything else is a genuine shape error, which the generic path
             * reports; silently broadcasting it would invent a value. */
            for (size_t i = 0; i < n; i++) {
                if (args[i]->type != EXPR_NDARRAY) continue;
                int ri = args[i]->data.ndarray.rank;
                if (ri > rank) return NULL;
                for (int k = 0; k < ri; k++)
                    if (args[i]->data.ndarray.dims[k] != dims[k]) return NULL;
            }
            Expr** wide = calloc(n, sizeof(Expr*));   /* calloc: the cleanup below
                                                       * frees every non-NULL slot,
                                                       * including on a partial fill */
            if (!wide) return NULL;
            bool ok = true;
            for (size_t i = 0; i < n; i++) {
                if (args[i]->type == EXPR_NDARRAY &&
                    args[i]->data.ndarray.rank < rank) {
                    wide[i] = nd_broadcast_to(args[i], dims, rank);
                    if (!wide[i]) { ok = false; break; }
                } else {
                    wide[i] = expr_copy(args[i]);
                }
            }
            Expr* r = ok ? ndarray_elementwise(wide, n, is_plus, degenerate) : NULL;
            for (size_t i = 0; i < n; i++) expr_free(wide[i]);
            free(wide);
            return r;
        }
    }

    /* Same-shape operands from here on: the container-free core answers. */
    const Expr* first_nd = NULL;
    /* Presentation of the result, joined over every array operand: a visible
     * NDArray on any side dominates a packed List (see nd_present_src2).
     * Distinct from first_nd, which is the SHAPE reference. */
    const Expr* present_src = NULL;
    NDOperand* ops = malloc((n ? n : 1) * sizeof(NDOperand));
    if (!ops) return NULL;
    for (size_t i = 0; i < n; i++) {
        ops[i] = nd_operand_of(args[i]);
        if (args[i]->type == EXPR_NDARRAY) {
            if (!first_nd) first_nd = args[i];
            else if (!same_shape(first_nd, args[i])) { free(ops); return NULL; }
            present_src = nd_present_src2(present_src, args[i]);
        }
    }
    if (!first_nd) { free(ops); return NULL; }  /* no array operand — not ours */
    void* out; NDType dto;
    bool ok = nd_op_elementwise(ops, n, is_plus, degenerate, &out, &dto);
    free(ops);
    if (!ok) return NULL;
    /* takes ownership of out */
    return expr_new_ndarray_like(present_src, first_nd->data.ndarray.rank,
                            first_nd->data.ndarray.dims, out, dto);
}

/* The container-free core of ndarray_elementwise (ndarray.h, NDOperand):
 * buffer operands of one length and broadcast scalars, after the pack and
 * leading-axis-broadcast pre-passes. Scalars are folded once, an all-int64
 * sum or product is exact (the first overflow abandons it), and a lane outside
 * the machine range declines with *degenerate set. */
bool nd_op_elementwise(const NDOperand* args, size_t n, bool is_plus, bool* degenerate,
                       void** out_buf, NDType* out_dt) {
    if (degenerate) *degenerate = false;
    const NDOperand* first_nd = NULL;
    NDType dtc = NDT_FLOAT64;
    bool have_dt = false, scalar_complex = false, all_nd_f64 = true;
    /* Exactness bookkeeping for an int64 result. `all_nd_int` == every array
     * operand is an integer buffer; the two scalar flags say whether the folded
     * scalar keeps the result exact (all operands exact Integers) or at least
     * machine-representable (a plain Real, which widens the result to float64).
     * Anything else -- Rational, BigInt, MPFR, Complex -- has no place in a
     * machine buffer alongside exact integers, because Range[10]/2 is a list of
     * Rationals and Range[10] + I a list of exact Complex; those go to the List
     * path where the interpreter builds them. */
    bool all_nd_int = true, sc_all_exact_int = true, sc_all_machine = true;
    int64_t sc_i = is_plus ? 0 : 1;
    /* Separate array operands from scalars; fold the scalars into one constant. */
    const NDOperand** ndops = malloc((n ? n : 1) * sizeof(NDOperand*));
    if (!ndops) return false;
    size_t mnd = 0;
    double sc_re = is_plus ? 0.0 : 1.0, sc_im = 0.0;
    for (size_t i = 0; i < n; i++) {
        if (args[i].data) {
            if (!first_nd) first_nd = &args[i];
            else if (first_nd->sz != args[i].sz) { free(ndops); return false; }
            NDType d = args[i].dt;
            if (d != NDT_FLOAT64) all_nd_f64 = false;
            if (d != NDT_INT64)   all_nd_int = false;
            dtc = have_dt ? ndt_promote(dtc, d) : d;
            have_dt = true;
            ndops[mnd++] = &args[i];
        } else {
            double re, im; bool isc;
            const Expr* sc = args[i].scalar;
            if (!sc) { free(ndops); return false; }
            if (sc->type == EXPR_INTEGER) {
                int64_t v = sc->data.integer;
                if (is_plus ? ci_add_i64(sc_i, v, &sc_i) : ci_mul_i64(sc_i, v, &sc_i))
                    sc_all_exact_int = false;      /* folded past int64 */
            } else {
                sc_all_exact_int = false;
                if (sc->type != EXPR_REAL) sc_all_machine = false;
            }
            if (!scalar_value(sc, &re, &im, &isc)) {
                /* A number a double cannot hold (10^400, N[10^400, 30]) is a
                 * degenerate scalar, not a symbolic one: the caller delists. */
                if (degenerate && expr_is_numeric_like(sc)) *degenerate = true;
                free(ndops);
                return false;
            }
            if (isc) scalar_complex = true;
            if (is_plus) { sc_re += re; sc_im += im; }
            else {
                double nr = sc_re * re - sc_im * im;
                double ni = sc_re * im + sc_im * re;
                sc_re = nr; sc_im = ni;
            }
        }
    }
    if (!first_nd) { free(ndops); return false; }  /* no buffer operand — not ours */

    if (all_nd_int) {
        if (sc_all_exact_int) {
            /* Exact: Total[Range[10^6]^3] must promote to a BigInt rather than
             * wrap, so the first overflow abandons the whole result and the List
             * path recomputes it under GMP. */
            size_t szi = first_nd->sz;
            int64_t* o = malloc(sizeof(int64_t) * (szi ? szi : 1));
            if (!o) { free(ndops); return false; }
            for (size_t k = 0; k < szi; k++) {
                int64_t acc = sc_i;
                for (size_t j = 0; j < mnd; j++) {
                    int64_t v = ((const int64_t*)ndops[j]->data)[k];
                    if (is_plus ? ci_add_i64(acc, v, &acc) : ci_mul_i64(acc, v, &acc)) {
                        free(o); free(ndops); return false;
                    }
                }
                o[k] = acc;
            }
            free(ndops);
            *out_buf = o; *out_dt = NDT_INT64;
            return true;
        }
        if (!sc_all_machine || scalar_complex) { free(ndops); return false; }
        /* A Real scalar makes every element inexact, so the buffer widens. Without
         * this the result kept dtype int64 and ndt_set TRUNCATED: Range[10] * 2.5
         * came out as {2, 5, 7, ...}. */
        dtc = NDT_FLOAT64;
        all_nd_f64 = false;
    }
    if (scalar_complex && !ndt_is_complex(dtc)) dtc = ndt_as_complex(dtc);

    size_t sz = first_nd->sz;
    void* out = malloc(ndt_elem_size(dtc) * sz);
    nd_ew_ctx ctx = { ndops, mnd, sc_re, sc_im, is_plus,
                      (all_nd_f64 && dtc == NDT_FLOAT64), out, dtc };
    bool lanes_ok = nd_parallel_for(sz, nd_ew_chunk, &ctx);
    free(ndops);
    if (!lanes_ok) {
        /* A lane overflowed or underflowed: decline with *degenerate set, and
         * the caller's delisted element path answers it at machine precision
         * in MPFR (C3: {1.*^308} 10 was {inf.0}, a flushed underflow 0.). */
        free(out);
        if (degenerate) *degenerate = true;
        return false;
    }
    *out_buf = out; *out_dt = dtc;
    return true;
}

static inline int nd_lane_bad(double y, double x, int zr);   /* below */

/* One operand of ndarray_divide: a float64 / int64 / complex64 buffer, or a
 * machine Real, an Integer a double holds exactly (|n| <= 2^53: the contagion
 * conversion, no rounding) or a Complex of machine Reals. `inexact` says
 * whether the operand is machine (int64 / int64 is an exact Rational). */
typedef struct { const Expr* nd; NDType dt; double re, im; bool inexact, cplx; } NdDivOp;

static bool nd_div_operand(const Expr* e, NdDivOp* o) {
    o->nd = NULL; o->re = o->im = 0.0; o->cplx = false;
    if (e->type == EXPR_NDARRAY) {
        NDType d = e->data.ndarray.dtype;
        if (d != NDT_FLOAT64 && d != NDT_INT64 && d != NDT_COMPLEX64) return false;
        o->nd = e; o->dt = d;
        o->inexact = d != NDT_INT64; o->cplx = d == NDT_COMPLEX64;
        return true;
    }
    if (e->type == EXPR_REAL) { o->re = e->data.real; o->inexact = true; return isfinite(o->re); }
    if (e->type == EXPR_INTEGER && e->data.integer >= -(INT64_C(1) << 53) &&
        e->data.integer <= (INT64_C(1) << 53)) {
        o->re = (double)e->data.integer; o->inexact = false; return true;
    }
    if (head_is(e, SYM_Complex) && e->data.function.arg_count == 2 &&
        e->data.function.args[0]->type == EXPR_REAL &&
        e->data.function.args[1]->type == EXPR_REAL) {
        o->re = e->data.function.args[0]->data.real;
        o->im = e->data.function.args[1]->data.real;
        o->inexact = o->cplx = true;
        return isfinite(o->re) && isfinite(o->im);
    }
    return false;
}

static inline void nd_div_at(const NdDivOp* o, size_t k, double* re, double* im) {
    if (!o->nd) { *re = o->re; *im = o->im; return; }
    ndt_get(o->nd->data.ndarray.data, k, o->dt, re, im);
}

/* Chunk context for ndarray_divide: real f64 lanes read from a buffer (stride
 * 1) or a broadcast scalar (stride 0), so one branch-free loop serves
 * buffer/buffer, buffer/scalar and scalar/buffer and vectorises; anything
 * else (int64 or complex lanes) takes the general ndt_get loop. */
typedef struct {
    const NdDivOp *n, *d;
    const double *nb, *db; size_t ns, ds;   /* f64 fast loop: base + stride */
    bool fast, cplx; double* out;
} nd_div_ctx;

static bool nd_div_chunk(void* c, size_t lo, size_t hi) {
    const nd_div_ctx* x = (const nd_div_ctx*)c;
    int bad = 0;
    if (x->fast) {
        const double *nb = x->nb, *db = x->db;
        double* out = x->out;
        /* one loop per stride pattern, so each is a plain vectorisable loop */
        if (x->ns && x->ds) {
            for (size_t k = lo; k < hi; k++) {
                double q = nb[k] / db[k];
                out[k] = q;
                bad |= nd_lane_bad(q, nb[k], 1);
            }
        } else if (x->ns) {
            const double b = db[0];
            for (size_t k = lo; k < hi; k++) {
                double q = nb[k] / b;
                out[k] = q;
                bad |= nd_lane_bad(q, nb[k], 1);
            }
        } else {
            const double a = nb[0];
            for (size_t k = lo; k < hi; k++) {
                double q = a / db[k];
                out[k] = q;
                bad |= nd_lane_bad(q, a, 1);
            }
        }
    } else if (!x->cplx) {
        for (size_t k = lo; k < hi; k++) {
            double xr, xi, yr, yi;
            nd_div_at(x->n, k, &xr, &xi);
            nd_div_at(x->d, k, &yr, &yi);
            double q = xr / yr;
            x->out[k] = q;
            bad |= nd_lane_bad(q, xr, 1);
        }
    } else {
        for (size_t k = lo; k < hi && !bad; k++) {
            double xr, xi, yr, yi, qr, qi;
            nd_div_at(x->n, k, &xr, &xi);
            nd_div_at(x->d, k, &yr, &yi);
            mth_cdiv_machine(xr, xi, yr, yi, &qr, &qi);
            x->out[2 * k] = qr; x->out[2 * k + 1] = qi;
            /* parts may cancel to an exact zero; a whole quotient of zero
             * from a nonzero numerator is an underflow */
            bad |= nd_lane_bad(qr, 0.0, 0) | nd_lane_bad(qi, 0.0, 0) |
                   ((qr == 0.0) & (qi == 0.0) & ((xr != 0.0) | (xi != 0.0)));
        }
    }
    return !bad;
}

/* Elementwise machine division num / den, ONE rounding per element (numeric-
 * tower review K1: a * (1/b) rounds twice, so -0.3/0.1 was -3.0 and x/x was not
 * 1). Operands: a float64 / int64 / complex64 buffer, or a machine scalar (Real,
 * exact-in-double Integer, Complex of Reals); at least one is a buffer, at
 * least one is inexact (int64 / int64 is an exact Rational), and two buffers
 * share a shape. A complex lane divides by mth_cdiv_machine, the scalar
 * Divide's and Compile's operation. NULL otherwise -- a float32 buffer, a
 * broadcast, an exact pair -- and the caller takes the Times/Power path. A lane
 * that is not a machine number (division by zero, 0/0, overflow, a subnormal or
 * a zero from a nonzero numerator) declines with *degenerate set: the delisted
 * element path answers it (ComplexInfinity with its message, or the value at
 * machine precision in MPFR). Chunked over nd_parallel_for like Plus/Times. */
Expr* ndarray_divide(const Expr* num, const Expr* den, bool* degenerate) {
    if (degenerate) *degenerate = false;
    NdDivOp n, d;
    if (!nd_div_operand(num, &n) || !nd_div_operand(den, &d)) return NULL;
    if (!n.nd && !d.nd) return NULL;             /* no buffer: the scalar path */
    if (!n.inexact && !d.inexact) return NULL;   /* exact / exact: Rationals */
    if (n.nd && d.nd && !same_shape(num, den)) return NULL;
    const Expr* shape = n.nd ? num : den;
    const Expr* present = (n.nd && d.nd) ? nd_present_src2(num, den) : shape;
    size_t sz = ndarray_size(shape);
    nd_div_ctx ctx;
    ctx.n = &n; ctx.d = &d;
    ctx.cplx = n.cplx || d.cplx;
    /* f64 lanes on both sides: a float64 buffer, or a real scalar (stride 0;
     * an Integer scalar is already its exact double) */
    ctx.fast = !ctx.cplx && (!n.nd || n.dt == NDT_FLOAT64) && (!d.nd || d.dt == NDT_FLOAT64);
    ctx.nb = n.nd ? (const double*)num->data.ndarray.data : &n.re; ctx.ns = n.nd ? 1 : 0;
    ctx.db = d.nd ? (const double*)den->data.ndarray.data : &d.re; ctx.ds = d.nd ? 1 : 0;
    ctx.out = malloc(sizeof(double) * (ctx.cplx ? 2 : 1) * (sz ? sz : 1));
    if (!ctx.out) return NULL;
    if (!nd_parallel_for(sz, nd_div_chunk, &ctx)) {
        free(ctx.out);
        if (degenerate) *degenerate = true;
        return NULL;
    }
    return expr_new_ndarray_like(present, shape->data.ndarray.rank,
                                 shape->data.ndarray.dims, ctx.out,
                                 ctx.cplx ? NDT_COMPLEX64 : NDT_FLOAT64);
}

/* The machine-boundary lane test (docs/design/numeric_tower_review.md, S4/S5),
 * fused into the kernel loops so it costs a couple of compares on a value
 * already in a register: a non-finite result, a nonzero one below DBL_MIN, or
 * -- `zr`, for a head whose scalar path promotes an underflow, and always for
 * Power -- a 0 from a nonzero input. Such a lane is not a machine number; the
 * kernel declines and the element path keeps it at machine precision in MPFR. */
static inline int nd_lane_bad(double y, double x, int zr) {
    double m = fabs(y);
    return (int)!(m <= DBL_MAX) | ((m < DBL_MIN) & (y != 0.0)) | (zr & (y == 0.0) & (x != 0.0));
}

/* Set when a buffer kernel declined because of such a lane (any thread may set
 * it; all write 1). Power reads it to delist rather than leave a visible
 * NDArray unevaluated: ndarray_take_degenerate(). */
static volatile int g_nd_degenerate = 0;
bool ndarray_take_degenerate(void) {
    bool d = g_nd_degenerate != 0;
    g_nd_degenerate = 0;
    return d;
}

/* --------------------------- elementwise Power --------------------------- */

/* Complex power (br+bi i) = (ar+ai i)^(er+ei i) via polar form, avoiding
 * <complex.h>. Real, non-negative real base with integer/real exponent stays
 * on the real axis; a negative real base with a non-integer exponent yields a
 * genuinely complex value (caller promotes the result dtype accordingly). */
static void cpow_pair(double ar, double ai, double er, double ei,
                      double* outr, double* outi) {
    if (ai == 0.0 && ei == 0.0 && (ar >= 0.0 || er == floor(er))) {
        /* Stays real: the shared machine Power (src/mth_machine_pow.h), so a
         * buffer element is the scalar builtin's answer bit for bit. */
        *outr = mth_pow_machine(ar, er); *outi = 0.0; return;
    }
    /* Complex base with an integer exponent: the shared binary powering, exact
     * for Gaussian-integer powers (I^2 == -1 + 0 I) without polar round-off. */
    if (ei == 0.0 && er == floor(er) && fabs(er) <= 0x1p62) {
        mth_powi_machine_c(ar, ai, (int64_t)er, outr, outi);
        return;
    }
    /* z^(1/2): the shared csqrt, as the scalar builtin and Compile (K2). */
    if (ei == 0.0 && er == 0.5 && ai != 0.0) {
        mth_csqrt_machine(ar, ai, outr, outi);
        return;
    }
    /* Negative real base, real non-integer exponent: the scalar builtin's
     * formula (mth_machine_pow.h), so a buffer element matches it bit for
     * bit -- polar form below left Sqrt[-1.] at 6.1e-17 + 1. I. */
    if (ai == 0.0 && ei == 0.0 && ar < 0.0) {
        mth_neg_base_pow_machine(ar, er, outr, outi);
        return;
    }
    if (ar == 0.0 && ai == 0.0) { *outr = 0.0; *outi = 0.0; return; }
    double logr = 0.5 * log(ar * ar + ai * ai);   /* log|a|            */
    double th = atan2(ai, ar);                     /* arg(a)            */
    /* log(a) = logr + i th ; (er+ei i)*log(a) = p + i q */
    double p = er * logr - ei * th;
    double q = er * th + ei * logr;
    double mag = exp(p);
    *outr = mag * cos(q);
    *outi = mag * sin(q);
}

/* True when raising a real-dtype array (base) to `(er,ei)` can leave the real
 * axis: a complex exponent, or a non-integer exponent applied to a possibly
 * negative base. Used to decide whether the result must promote to complex. */
static bool real_power_escapes(const NDOperand* base, double er, double ei) {
    if (ei != 0.0) return true;
    if (er == floor(er)) return false;             /* integer power stays real */
    size_t sz = base->sz;
    NDType dt = base->dt;
    if (dt == NDT_FLOAT64) {
        /* the common buffer, read directly: a branch-free scan the compiler
         * vectorises, instead of a dtype switch per element */
        const double* p = (const double*)base->data;
        int neg = 0;
        for (size_t k = 0; k < sz; k++) neg |= p[k] < 0.0;
        return neg != 0;
    }
    for (size_t k = 0; k < sz; k++) {
        double re, im;
        ndt_get(base->data, k, dt, &re, &im);
        if (re < 0.0) return true;
    }
    return false;
}

/* sqrt over a float64 range: libm's sqrt is correctly rounded, so this is
 * cpow_pair's x^0.5 arm exactly; split across threads because errno-setting
 * sqrt does not vectorise. */
typedef struct { const double* in; double* out; } nd_sqrt_ctx;
static bool nd_sqrt_chunk(void* c, size_t lo, size_t hi) {
    const nd_sqrt_ctx* x = (const nd_sqrt_ctx*)c;
    for (size_t k = lo; k < hi; k++) x->out[k] = sqrt(x->in[k]);
    return true;
}

/* x^n over a float64 range, n an integer: the shared machine Power's buffer
 * form, split across threads. */
typedef struct { const double* in; double* out; int64_t n; } nd_powi_ctx;
static bool nd_powi_chunk(void* c, size_t lo, size_t hi) {
    const nd_powi_ctx* x = (const nd_powi_ctx*)c;
    /* Blocked so the boundary check reads each block while it is still in L1
     * (the vectorised power loop cannot take the check inline). */
    enum { BLK = 2048 };
    int bad = 0;
    for (size_t b = lo; b < hi; b += BLK) {
        size_t e = (b + BLK < hi) ? b + BLK : hi;
        mth_powi_machine_array(x->in + b, x->out + b, e - b, x->n);
        for (size_t k = b; k < e; k++) bad |= nd_lane_bad(x->out[k], x->in[k], 1);
        if (bad) { g_nd_degenerate = 1; return false; }
    }
    return true;
}

/* Threaded power over one output element per index. Either operand may be an
 * NDArray (buf non-NULL, dtype dt) or a broadcast scalar (buf NULL, use the
 * s* value). cpow_pair is the pure per-element kernel. */
typedef struct {
    const void* abuf; NDType adt; double sar, sai;   /* base:  buf or scalar */
    const void* bbuf; NDType bdt; double sbr, sbi;   /* exp:   buf or scalar */
    void* out; NDType dtc;
} nd_pow_ctx;
static bool nd_pow_chunk(void* c, size_t lo, size_t hi) {
    const nd_pow_ctx* x = (const nd_pow_ctx*)c;
    for (size_t k = lo; k < hi; k++) {
        double ar, ai, er, ei, rr, ri;
        if (x->abuf) ndt_get(x->abuf, k, x->adt, &ar, &ai); else { ar = x->sar; ai = x->sai; }
        if (x->bbuf) ndt_get(x->bbuf, k, x->bdt, &er, &ei); else { er = x->sbr; ei = x->sbi; }
        /* 0^0 is Indeterminate (with Power::indet), which no buffer holds:
         * decline, so the List path answers and reports it. */
        if (ar == 0.0 && ai == 0.0 && er == 0.0 && ei == 0.0) return false;
        cpow_pair(ar, ai, er, ei, &rr, &ri);
        ndt_set(x->out, k, x->dtc, rr, ri);
        /* zero-from-nonzero-base is always an underflow for Power */
        if (nd_lane_bad(rr, 1.0, 0) | nd_lane_bad(ri, 1.0, 0)
            | ((rr == 0.0) & (ri == 0.0) & ((ar != 0.0) | (ai != 0.0)))) {
            g_nd_degenerate = 1;
            return false;
        }
    }
    return true;
}

bool nd_op_elementwise_power(const NDOperand* a, const NDOperand* b, void** out_buf, NDType* out_dt) {
    if (!a->data || !b->data || a->sz != b->sz) return false;
    NDType dta = a->dt, dtb = b->dt;
    if (dta == NDT_BOOL || dtb == NDT_BOOL) return false;  /* not numeric; see ndarray_map_unary */
    size_t sz = a->sz;

    if (dta == NDT_INT64 || dtb == NDT_INT64) {
        /* Exact only when BOTH sides are integer buffers and every exponent is
         * non-negative; a mixed int/float pair or any negative exponent has an
         * exact answer the buffer cannot express. */
        if (dta != NDT_INT64 || dtb != NDT_INT64) return false;
        const int64_t* pa = (const int64_t*)a->data;
        const int64_t* pb = (const int64_t*)b->data;
        for (size_t k = 0; k < sz; k++)
            if (pb[k] < 0 || (pb[k] == 0 && pa[k] == 0)) return false;   /* 0^0: see nd_pow_chunk */
        int64_t* o = malloc(sizeof(int64_t) * (sz ? sz : 1));
        if (!o) return false;
        for (size_t k = 0; k < sz; k++)
            if (ci_powi_i64(pa[k], pb[k], &o[k])) { free(o); return false; }
        { *out_buf = o; *out_dt = NDT_INT64; return true; }
    }

    /* Result promotes to complex if either operand is complex, or a real base
     * escapes the real axis at any element. */
    NDType dtc = ndt_promote(dta, dtb);
    if (!ndt_is_complex(dtc)) {
        for (size_t k = 0; k < sz; k++) {
            double ar, ai, er, ei;
            ndt_get(a->data, k, dta, &ar, &ai);
            ndt_get(b->data, k, dtb, &er, &ei);
            if (er != floor(er) && ar < 0.0) { dtc = ndt_as_complex(dtc); break; }
        }
    }

    void* out = malloc(ndt_elem_size(dtc) * sz);
    nd_pow_ctx c = { a->data, dta, 0, 0,
                     b->data, dtb, 0, 0, out, dtc };
    if (!nd_parallel_for(sz, nd_pow_chunk, &c)) { free(out); return false; }
    { *out_buf = out; *out_dt = dtc; return true; }
}

bool nd_op_base_scalar_power(double br, double bi, const NDOperand* exp_arr, void** out_buf, NDType* out_dt) {
    if (!exp_arr->data) return false;
    NDType dte = exp_arr->dt;
    if (dte == NDT_BOOL) return false;      /* not numeric; see ndarray_map_unary */
    size_t sz = exp_arr->sz;

    /* 2^Range[300] is a list of exact Integers, but the base arrives here already
     * flattened to a double, so this routine cannot tell an Integer base from a
     * Real one. Rather than guess, hand an integer exponent buffer to the List
     * path -- rare shape, exact answer. */
    if (dte == NDT_INT64) return false;

    /* Result is complex if the base is complex, the exponent array is complex,
     * or a negative real base is raised to a non-integer exponent anywhere. */
    NDType dtc = dte;
    if (bi != 0.0) dtc = ndt_as_complex(dtc);
    else if (!ndt_is_complex(dte) && br < 0.0) {
        for (size_t k = 0; k < sz; k++) {
            double er, ei;
            ndt_get(exp_arr->data, k, dte, &er, &ei);
            if (er != floor(er)) { dtc = ndt_as_complex(dtc); break; }
        }
    }

    void* out = malloc(ndt_elem_size(dtc) * sz);
    nd_pow_ctx c = { NULL, dte, br, bi,             /* scalar base */
                     exp_arr->data, dte, 0, 0, out, dtc };
    if (!nd_parallel_for(sz, nd_pow_chunk, &c)) { free(out); return false; }
    *out_buf = out; *out_dt = dtc;
    return true;
}

bool nd_op_scalar_power(const NDOperand* a, double er, double ei, void** out_buf, NDType* out_dt) {
    if (!a->data) return false;
    NDType dta = a->dt;
    if (dta == NDT_BOOL) return false;      /* not numeric; see ndarray_map_unary */
    size_t sz = a->sz;

    if (dta == NDT_INT64) {
        /* Range[300]^2 must stay a list of Integers. Only a NON-NEGATIVE integer
         * exponent keeps an integer result: a negative one gives Rationals and a
         * fractional one gives radicals, neither of which a buffer can hold, so
         * both go to the List path. ci_powi_i64 abandons on overflow the same
         * way, so Total[Range[10^6]^3] still reaches GMP and answers exactly. */
        if (ei != 0.0 || er != floor(er) || er < 0.0) return false;
        const int64_t* p = (const int64_t*)a->data;
        /* 0^0: see nd_pow_chunk.  Flagged degenerate so a visible NDArray is
         * delisted and answers {Indeterminate, ...} as 1/NDArray[{0., ...}]
         * answers ComplexInfinity, rather than falling to the symbolic
         * x^0 -> 1 identity, which took the whole buffer for x. */
        if (er == 0.0)
            for (size_t k = 0; k < sz; k++) if (p[k] == 0) { g_nd_degenerate = 1; return false; }
        int64_t* o = malloc(sizeof(int64_t) * (sz ? sz : 1));
        if (!o) return false;
        for (size_t k = 0; k < sz; k++)
            if (ci_powi_i64(p[k], (int64_t)er, &o[k])) { free(o); return false; }
        { *out_buf = o; *out_dt = NDT_INT64; return true; }
    }

    NDType dtc = dta;
    if (ei != 0.0) dtc = ndt_as_complex(dtc);
    else if (!ndt_is_complex(dta) && real_power_escapes(a, er, ei))
        dtc = ndt_as_complex(dtc);

    void* out = malloc(ndt_elem_size(dtc) * sz);
    if (dta == NDT_FLOAT64 && dtc == NDT_FLOAT64 && ei == 0.0 &&
        (er == 0.5 || (er == floor(er) && fabs(er) <= 0x1p62))) {
        /* A real buffer that stays on the real axis under x^0.5 or an integer
         * power: cpow_pair's formula (mth_pow_machine) hoisted out of the
         * element loop -- no per-element dtype switches, and
         * mth_powi_machine_array's blocks vectorise -- so the result is bit
         * identical to the scalar builtin and to Compile[]. */
        const double* p = (const double*)a->data;
        double* o = (double*)out;
        if (er == 0.0)                           /* 0^0: as the int64 arm above */
            for (size_t k = 0; k < sz; k++) if (p[k] == 0.0) { g_nd_degenerate = 1; free(out); return false; }
        if (er == 0.5) { nd_sqrt_ctx sc = { p, o }; nd_parallel_for(sz, nd_sqrt_chunk, &sc); }
        else {
            nd_powi_ctx pc = { p, o, (int64_t)er };
            if (!nd_parallel_for(sz, nd_powi_chunk, &pc)) { free(out); return false; }
        }
        { *out_buf = out; *out_dt = dtc; return true; }
    }
    nd_pow_ctx c = { a->data, dta, 0, 0,
                     NULL, dta, er, ei, out, dtc };   /* scalar exponent */
    if (!nd_parallel_for(sz, nd_pow_chunk, &c)) { free(out); return false; }
    { *out_buf = out; *out_dt = dtc; return true; }
}

Expr* ndarray_elementwise_power(const Expr* a, const Expr* b) {
    if (!is_ndarray(a) || !is_ndarray(b) || !same_shape(a, b)) return NULL;
    NDOperand oa = nd_operand_of(a), ob = nd_operand_of(b);
    void* out; NDType dto;
    if (!nd_op_elementwise_power(&oa, &ob, &out, &dto)) return NULL;
    return expr_new_ndarray_like(a, a->data.ndarray.rank, a->data.ndarray.dims, out, dto);
}

Expr* ndarray_base_scalar_power(double br, double bi, const Expr* exp_arr) {
    if (!is_ndarray(exp_arr)) return NULL;
    NDOperand oe = nd_operand_of(exp_arr);
    void* out; NDType dto;
    if (!nd_op_base_scalar_power(br, bi, &oe, &out, &dto)) return NULL;
    return expr_new_ndarray_like(exp_arr, exp_arr->data.ndarray.rank,
                                 exp_arr->data.ndarray.dims, out, dto);
}

Expr* ndarray_scalar_power(const Expr* a, double er, double ei) {
    if (!is_ndarray(a)) return NULL;
    NDOperand oa = nd_operand_of(a);
    void* out; NDType dto;
    if (!nd_op_scalar_power(&oa, er, ei, &out, &dto)) return NULL;
    return expr_new_ndarray_like(a, a->data.ndarray.rank, a->data.ndarray.dims, out, dto);
}

/* -------------------- parallel element-wise map ------------------------- */
/* The element-wise kernel loops below are embarrassingly parallel: each output
 * element depends only on the same-index input element, and every kernel is a
 * pure function (libm / arithmetic, thread-safe). For large arrays we split the
 * flat index range across worker threads, which is where the wall-clock cost of
 * e.g. Erf[NDArray[...]] over millions of elements actually lives. Guarded by
 * MATHILDA_THREADS (set by the makefile with -pthread); without it every map
 * runs serially, so the CMake test build and any thread-less platform are
 * unaffected. */

/* A chunk callback processes the half-open flat range [lo, hi). It returns false
 * to signal that the kernel declined an element (out-of-fast-domain); the caller
 * then frees its buffer and degrades to the exact per-element List path, exactly
 * as the serial loops did on a false kernel return. (nd_chunk_fn and
 * NDARRAY_MAX_THREADS are declared in ndarray_internal.h.) */

#ifdef MATHILDA_THREADS
#include <pthread.h>
#include <unistd.h>
#include "core.h"                 /* tc_async_defer_push / pop */
#include "linalg/mp_parallel.h"   /* mth_thread_create_masked */

/* Arrays smaller than this run serially: below it the thread spawn/join cost
 * dominates the actual kernel work. */
typedef struct { nd_chunk_fn fn; void* ctx; size_t lo, hi; bool ok; int fpx;
                 volatile int* stop; } nd_thread_job;
static bool nd_run_blocks(nd_chunk_fn fn, void* ctx, size_t lo, size_t hi, volatile int* stop);

/* IEEE exception flags are per thread, so a worker's divide-by-zero, invalid,
 * overflow or underflow would vanish at the join -- and the compiled paths
 * read exactly those flags to hand a run back to the interpreter
 * (compile/compile_underflow.h): a buffer large enough to be split across
 * workers escaped that check.  Each worker reports what it raised and the
 * joining thread re-raises it, so a threaded kernel leaves the caller's flags
 * as the serial loop would have.  (A new thread starts with clear flags.) */
#if defined(FE_DIVBYZERO) && defined(FE_INVALID) && defined(FE_OVERFLOW) && defined(FE_UNDERFLOW)
#define ND_FP_FLAGS (FE_DIVBYZERO | FE_INVALID | FE_OVERFLOW | FE_UNDERFLOW)
#endif
static int nd_fp_take(void) {
#ifdef ND_FP_FLAGS
    return fetestexcept(ND_FP_FLAGS);
#else
    return 0;
#endif
}
static void nd_fp_give(int fpx) {
#ifdef ND_FP_FLAGS
    if (fpx) feraiseexcept(fpx);
#else
    (void)fpx;
#endif
}

static void* nd_thread_run(void* p) {
    nd_thread_job* j = (nd_thread_job*)p;
    j->ok = j->stop ? nd_run_blocks(j->fn, j->ctx, j->lo, j->hi, j->stop)
                    : j->fn(j->ctx, j->lo, j->hi);
    j->fpx = nd_fp_take();
    return NULL;
}

/* Threads to use for `n` elements: 1 for small arrays, else one per online CPU
 * (capped), and never so many that a chunk falls below the threshold. */
static int nd_thread_count(size_t n) {
    if (n < NDARRAY_THREAD_THRESHOLD) return 1;
    long ncpu = sysconf(_SC_NPROCESSORS_ONLN);
    if (ncpu < 1) ncpu = 1;
    if (ncpu > NDARRAY_MAX_THREADS) ncpu = NDARRAY_MAX_THREADS;
    size_t by_work = n / NDARRAY_THREAD_THRESHOLD;
    if (by_work < 1) by_work = 1;
    if ((size_t)ncpu > by_work) ncpu = (long)by_work;
    return (int)ncpu;
}
#endif /* MATHILDA_THREADS */

/* Run `fn` over [0, n) on `nt` threads (nt <= 1: inline); `poll`: the
 * stoppable form (see below). */
static bool nd_parallel_run(size_t n, int nt, nd_chunk_fn fn, void* ctx, bool poll);

/* ---- Stopping a map at a deadline ---------------------------------------
 *
 * A kernel map is one C loop over the buffer: 3*10^7 BesselJ lanes are ~1.4 s
 * of work in which the evaluator never steps, so TimeConstrained[BesselJ[0.3,
 * v], 0.2] returned after the whole map (and a compiled function over the same
 * array likewise).  The stoppable forms below (nd_parallel_for_stop /
 * nd_parallel_for_grain_stop) run each thread's range in blocks and ask
 * tc_deadline_passed() -- a TimeConstrained deadline, a MemoryConstrained trip
 * or a Ctrl-C -- before each block; a worker reads it (only the main thread
 * may record anything) and raises a flag the other workers see at their next
 * block boundary.  The block size adapts so that a poll falls about every
 * ND_POLL_TARGET_S of a thread's own work: 65536 lanes of a cheap kernel
 * (one clock read per 65536 lanes), down to one lane of a millisecond one.
 *
 * A stopped map returns false -- as a declined one does -- and leaves
 * nd_parallel_stop_take() true; the caller frees its buffers and, instead of
 * degrading to the per-element List path (which would box every element,
 * unpolled), ends with the abort (nd_stop_result).  Only callers that do
 * that use the stoppable forms: the kernel maps behind
 * ndarray_map_kernel_call / ndarray_map_unary / _binary / _nary, the LinkedList
 * map, and the Compile[] VM's parallel loop.  The cheap arithmetic maps (Plus,
 * Power, ...; tens of milliseconds over 10^7 lanes) keep the plain form, whose
 * false still means "degrade". */
#define ND_POLL_TARGET_S 5e-4
#define ND_BLOCK_FIRST   256u
#define ND_BLOCK_MAX     65536u
/* Below this many elements the stoppable forms run unblocked: 1024 lanes of
 * a 10 us kernel are 10 ms, well inside TimeConstrained's 50 ms grace. */
#define ND_POLL_MIN_N    1024u
static int g_nd_stop = 0;               /* main thread only */

bool nd_parallel_stop_take(void) {
    bool st = g_nd_stop != 0;
    g_nd_stop = 0;
    return st;
}

/* The end of a stopped map, for a caller that answers an Expr: the timeout
 * recorded (no jump) and the in-flight Abort[] returned, as
 * autocompile_stop_result does for a stopped compiled loop. */
static Expr* nd_stop_result(void) {
    tc_note_deadline();
    Expr* ab = expr_new_function(expr_new_symbol(SYM_Abort), NULL, 0);
    Expr* r = evaluate(ab);
    expr_free(ab);
    return r;
}

/* fn over [lo, hi) in polled blocks.  true unless a block declined (a
 * stopped range returns true: the caller reads *stop). */
static bool nd_run_blocks(nd_chunk_fn fn, void* ctx, size_t lo, size_t hi, volatile int* stop) {
    size_t b = ND_BLOCK_FIRST;
    double last = mth_mono_seconds();
    for (size_t i = lo; i < hi; ) {
        if (*stop) return true;
        if (tc_deadline_passed()) { *stop = 1; return true; }
        size_t e = hi - i > b ? i + b : hi;
        if (!fn(ctx, i, e)) return false;
        i = e;
        double now = mth_mono_seconds(), dt = now - last;
        last = now;
        if (dt < 0.5 * ND_POLL_TARGET_S) { if (b < ND_BLOCK_MAX) b *= 2; }
        else if (dt > 2.0 * ND_POLL_TARGET_S && b > 1) b /= 2;
    }
    return true;
}

/* Run `fn` over [0, n), in parallel for large arrays when threads are available,
 * serially otherwise. Returns true iff every chunk returned true. */
static int nd_threads_for(size_t n) {
#ifdef MATHILDA_THREADS
    return nd_thread_count(n);
#else
    (void)n;
    return 1;
#endif
}
bool nd_parallel_for(size_t n, nd_chunk_fn fn, void* ctx) {
    return nd_parallel_run(n, nd_threads_for(n), fn, ctx, false);
}
bool nd_parallel_for_stop(size_t n, nd_chunk_fn fn, void* ctx) {
    return nd_parallel_run(n, nd_threads_for(n), fn, ctx, true);
}

static int nd_threads_for_grain(size_t n, size_t grain) {
    int nt = 1;
#ifdef MATHILDA_THREADS
    if (grain < 1) grain = 1;
    long ncpu = sysconf(_SC_NPROCESSORS_ONLN);
    if (ncpu < 1) ncpu = 1;
    if (ncpu > NDARRAY_MAX_THREADS) ncpu = NDARRAY_MAX_THREADS;
    size_t by_work = n / grain;
    if (by_work < 1) by_work = 1;
    if ((size_t)ncpu > by_work) ncpu = (long)by_work;
    nt = (int)ncpu;
#else
    (void)n; (void)grain;
#endif
    return nt;
}
bool nd_parallel_for_grain(size_t n, size_t grain, nd_chunk_fn fn, void* ctx) {
    return nd_parallel_run(n, nd_threads_for_grain(n, grain), fn, ctx, false);
}
bool nd_parallel_for_grain_stop(size_t n, size_t grain, nd_chunk_fn fn, void* ctx) {
    return nd_parallel_run(n, nd_threads_for_grain(n, grain), fn, ctx, true);
}

static bool nd_parallel_run(size_t n, int nt, nd_chunk_fn fn, void* ctx, bool poll) {
    volatile int stop = 0;
    if (poll && n < ND_POLL_MIN_N) poll = false;
#ifndef MATHILDA_THREADS
    (void)nt;
#else
    if (nt > 1) {
        pthread_t th[NDARRAY_MAX_THREADS];
        nd_thread_job jb[NDARRAY_MAX_THREADS];
        bool threaded[NDARRAY_MAX_THREADS];
        size_t chunk = (n + (size_t)nt - 1) / (size_t)nt;
        int nc = 0;
        /* Workers start with every signal blocked, and no TimeConstrained
         * unwinds this thread while they still read its stack (ctx, jb):
         * the discipline of mp_parallel_for (src/linalg/mp_parallel.h). */
        tc_async_defer_push();
        for (int t = 0; t < nt; t++) {
            size_t lo = (size_t)t * chunk;
            if (lo >= n) break;
            size_t hi = lo + chunk;
            if (hi > n) hi = n;
            jb[nc].fn = fn; jb[nc].ctx = ctx; jb[nc].lo = lo; jb[nc].hi = hi;
            jb[nc].ok = true; jb[nc].fpx = 0; jb[nc].stop = poll ? &stop : NULL;
            threaded[nc] = (mth_thread_create_masked(&th[nc], nd_thread_run, &jb[nc]) == 0);
            if (threaded[nc]) mth_progress_workers_add(1);
            if (!threaded[nc])                              /* spawn failed: inline */
                jb[nc].ok = poll ? nd_run_blocks(fn, ctx, lo, hi, &stop) : fn(ctx, lo, hi);
            nc++;
        }
        bool all = true;
        for (int t = 0; t < nc; t++) {
            if (threaded[t]) { pthread_join(th[t], NULL); mth_progress_workers_add(-1); }
            all = all && jb[t].ok;
            if (threaded[t]) nd_fp_give(jb[t].fpx);
        }
        tc_async_defer_pop();
        if (stop) { g_nd_stop = 1; return false; }
        return all;
    }
#endif
    if (!poll) return fn(ctx, 0, n);
    bool ok = nd_run_blocks(fn, ctx, 0, n, &stop);
    if (stop) { g_nd_stop = 1; return false; }
    return ok;
}

/* Parallel reduction — each chunk folds its range into a private slot; the
 * caller combines the returned slots. See ndarray_internal.h. */
#ifdef MATHILDA_THREADS
typedef struct {
    nd_reduce_chunk_fn fn; void* ctx; size_t lo, hi; double* slot; int fpx;
} nd_reduce_job;
static void* nd_reduce_run(void* p) {
    nd_reduce_job* j = (nd_reduce_job*)p;
    j->fn(j->ctx, j->lo, j->hi, j->slot);
    j->fpx = nd_fp_take();      /* handed back at the join, as nd_thread_run */
    return NULL;
}
#endif

int nd_parallel_reduce(size_t n, nd_reduce_chunk_fn fn, void* ctx,
                       int ncomp, double* slots) {
    (void)ncomp;
#ifdef MATHILDA_THREADS
    int nt = nd_thread_count(n);
    if (nt > 1) {
        pthread_t th[NDARRAY_MAX_THREADS];
        nd_reduce_job jb[NDARRAY_MAX_THREADS];
        bool threaded[NDARRAY_MAX_THREADS];
        size_t chunk = (n + (size_t)nt - 1) / (size_t)nt;
        int nc = 0;
        /* Workers start with every signal blocked, and no TimeConstrained
         * unwinds this thread while they still read its stack (ctx, jb):
         * the discipline of mp_parallel_for (src/linalg/mp_parallel.h). */
        tc_async_defer_push();
        for (int t = 0; t < nt; t++) {
            size_t lo = (size_t)t * chunk;
            if (lo >= n) break;
            size_t hi = lo + chunk;
            if (hi > n) hi = n;
            jb[nc].fn = fn; jb[nc].ctx = ctx; jb[nc].lo = lo; jb[nc].hi = hi;
            jb[nc].slot = slots + (size_t)nc * (size_t)ncomp; jb[nc].fpx = 0;
            threaded[nc] = (mth_thread_create_masked(&th[nc], nd_reduce_run, &jb[nc]) == 0);
            if (threaded[nc]) mth_progress_workers_add(1);
            if (!threaded[nc]) fn(ctx, lo, hi, jb[nc].slot); /* spawn failed: inline */
            nc++;
        }
        for (int t = 0; t < nc; t++)
            if (threaded[t]) {
                pthread_join(th[t], NULL); mth_progress_workers_add(-1);
                nd_fp_give(jb[t].fpx);
            }
        tc_async_defer_pop();
        return nc;
    }
#endif
    fn(ctx, 0, n, slots);
    return 1;
}

/* ---- Per-lane decline masks ---------------------------------------------
 *
 * Every chunk callback below used to answer a declined lane (the kernel said
 * no, or the lane check found a result the scalar net would recompute) by
 * returning false, which abandoned the WHOLE buffer: one -1. appended to 8e5
 * StruveL arguments sent all 8e5 through the serial List path (0.020 s ->
 * 0.478 s).
 *
 * A context may now carry a decline mask `bad` (one byte per element, zeroed
 * by the caller) and a flag `any_bad`. With a mask, a declined lane is recorded
 * instead -- its output slot zeroed, so the real/complex scans that follow see
 * a neutral value -- and the chunk carries on; ndarray_map_kernel_call then
 * answers just those lanes through the evaluator, on the calling thread. With
 * `bad == NULL` a decline abandons the chunk exactly as before, which is what
 * the LinkedList surface and the exact (all-or-nothing) arms keep.
 *
 * Distinct lanes write distinct bytes, and `*any_bad` is a monotonic 0 -> 1
 * flag written once per chunk (the same benign pattern as ndu_esc_ctx's
 * any_imag), read only after every chunk has joined. */
#define ND_DECLINE_LANE(x, j, flag) do {                                    \
        if (!(x)->bad) return false;                                        \
        (x)->bad[j] = 1; (flag) = 1;                                        \
    } while (0)
#define ND_DECLINE_FLUSH(x, flag) do { if (flag) *(x)->any_bad = 1; } while (0)

/* Chunk contexts + callbacks for the straight (index-preserving) maps. */
typedef struct { const double* id; double* od; const NDUnaryKernel* k;
                 uint8_t* bad; int* any_bad; } ndu_hot_ctx;
static bool ndu_hot_chunk(void* c, size_t lo, size_t hi) {
    const ndu_hot_ctx* x = (const ndu_hot_ctx*)c;
    /* A head proven unable to leave the machine range (ND_LANE_NONE: Sin, Log,
     * ...) keeps the unchecked loop -- the check cost ~20% on Sin over 10^7
     * elements. Every other head declines a lane the scalar net would have
     * recomputed (ndarray.h, "Lane checks"). */
    int mode = ndk_unary_lane_mode(x->k);
    int ab = 0;
    if (mode == ND_LANE_NONE) {
        for (size_t j = lo; j < hi; j++)
            if (!x->k->real(x->id[j], &x->od[j])) { ND_DECLINE_LANE(x, j, ab); x->od[j] = 0.0; }
        ND_DECLINE_FLUSH(x, ab);
        return true;
    }
    for (size_t j = lo; j < hi; j++) {
        if (!x->k->real(x->id[j], &x->od[j])) { ND_DECLINE_LANE(x, j, ab); x->od[j] = 0.0; continue; }
        /* One well-predicted compare per element filters the normal lanes. */
        double y = x->od[j], m = fabs(y);
        if (!(m >= DBL_MIN && m <= DBL_MAX)
            && nd_lane_degenerate1(mode, x->id[j], 0.0, y, 0.0)) { ND_DECLINE_LANE(x, j, ab); x->od[j] = 0.0; }
    }
    ND_DECLINE_FLUSH(x, ab);
    return true;
}

/* `mode` is the lane check (ndarray.h): ndk_unary_lane_mode, raised to at least
 * ND_LANE_RANGE for complex input -- a complex part can underflow even for a
 * head whose real values cannot (the imaginary part of Sin[x + 1.*^-300 I]). */
typedef struct { const void* in; void* out; NDType dt; const NDUnaryKernel* k; int mode;
                 uint8_t* bad; int* any_bad; } ndu_map_ctx;
static bool ndu_cplx_chunk(void* c, size_t lo, size_t hi) {
    const ndu_map_ctx* x = (const ndu_map_ctx*)c;
    int ab = 0;
    for (size_t j = lo; j < hi; j++) {
        double re, im, orr, oii;
        ndt_get(x->in, j, x->dt, &re, &im);
        if (!x->k->cplx(re, im, &orr, &oii) || nd_lane_degenerate1(x->mode, re, im, orr, oii)) {
            ND_DECLINE_LANE(x, j, ab); orr = oii = 0.0;
        }
        ndt_set(x->out, j, x->dt, orr, oii);
    }
    ND_DECLINE_FLUSH(x, ab);
    return true;
}
static bool ndu_realgen_chunk(void* c, size_t lo, size_t hi) {
    const ndu_map_ctx* x = (const ndu_map_ctx*)c;
    int ab = 0;
    for (size_t j = lo; j < hi; j++) {
        double re, im, orr, oii = 0.0;
        ndt_get(x->in, j, x->dt, &re, &im);
        bool ok;
        if (x->k->real) ok = x->k->real(re, &orr);
        else ok = x->k->cplx && x->k->cplx(re, 0.0, &orr, &oii);
        if (!ok || nd_lane_degenerate1(x->mode, re, 0.0, orr, oii)) {
            ND_DECLINE_LANE(x, j, ab); orr = oii = 0.0;
        }
        ndt_set(x->out, j, x->dt, orr, oii);
    }
    ND_DECLINE_FLUSH(x, ab);
    return true;
}

typedef struct { const void* in; void* out; NDType dti, dto; const NDUnaryKernel* k;
                 uint8_t* bad; int* any_bad; } ndu_proj_ctx;
static bool ndu_proj_chunk(void* c, size_t lo, size_t hi) {
    const ndu_proj_ctx* x = (const ndu_proj_ctx*)c;
    int ab = 0;
    for (size_t j = lo; j < hi; j++) {
        double re, im, orr, oii;
        ndt_get(x->in, j, x->dti, &re, &im);
        if (!x->k->cplx(re, im, &orr, &oii)) { ND_DECLINE_LANE(x, j, ab); orr = 0.0; }
        ndt_set(x->out, j, x->dto, orr, 0.0);
    }
    ND_DECLINE_FLUSH(x, ab);
    return true;
}

typedef struct {
    const void* in; void* out; NDType dti, dto; const NDBinaryKernel* k;
    double sre, sim; bool arr_first;
    int mode;                                   /* lane check (ndarray.h) */
    uint8_t* bad; int* any_bad;                 /* decline mask (see above) */
} ndb_ctx;
static bool ndb_map_chunk(void* c, size_t lo, size_t hi) {
    const ndb_ctx* x = (const ndb_ctx*)c;
    /* float64 in and out: raw doubles, no ndt_get/ndt_set indirection. Same
     * lane as ndb2_map_chunk below -- see the note there. Reached whenever the
     * result is real, i.e. the real_closed branch; the complex branch has a
     * complex `dto` and falls to the generic loop. */
    if (x->dti == NDT_FLOAT64 && x->dto == NDT_FLOAT64) {
        const double* in = (const double*)x->in;
        double* o = (double*)x->out;
        double s = x->sre;
        int ab = 0;
        for (size_t j = lo; j < hi; j++) {
            double orr, oii;
            bool ok = x->arr_first ? x->k->cplx(in[j], 0.0, s, 0.0, &orr, &oii)
                                   : x->k->cplx(s, 0.0, in[j], 0.0, &orr, &oii);
            if (!ok) { ND_DECLINE_LANE(x, j, ab); o[j] = 0.0; continue; }
            o[j] = orr;
            double m = fabs(orr);
            if (!(m >= DBL_MIN && m <= DBL_MAX)
                && nd_lane_degenerate2(x->mode, in[j], 0.0, s, 0.0, orr, 0.0)) { ND_DECLINE_LANE(x, j, ab); o[j] = 0.0; }
        }
        ND_DECLINE_FLUSH(x, ab);
        return true;
    }
    int ab = 0;
    for (size_t j = lo; j < hi; j++) {
        double re, im, orr, oii;
        ndt_get(x->in, j, x->dti, &re, &im);
        bool ok = x->arr_first ? x->k->cplx(re, im, x->sre, x->sim, &orr, &oii)
                               : x->k->cplx(x->sre, x->sim, re, im, &orr, &oii);
        if (!ok || nd_lane_degenerate2(x->mode, re, im, x->sre, x->sim, orr, oii)) {
            ND_DECLINE_LANE(x, j, ab); orr = oii = 0.0;
        }
        ndt_set(x->out, j, x->dto, orr, oii);
    }
    ND_DECLINE_FLUSH(x, ab);
    return true;
}

/* The same map with TWO array operands rather than one array and a broadcast
 * scalar: element j of the result comes from element j of each input. */
typedef struct {
    const void* in0; const void* in1; void* out;
    NDType dt0, dt1, dto; const NDBinaryKernel* k;
    int mode;                                   /* lane check (ndarray.h) */
    uint8_t* bad; int* any_bad;                 /* decline mask (see above) */
} ndb2_ctx;
static bool ndb2_map_chunk(void* c, size_t lo, size_t hi) {
    const ndb2_ctx* x = (const ndb2_ctx*)c;
    /* float64 throughout: read and write the raw doubles, the binary twin of
     * ndu_hot_chunk. ndt_get/ndt_set are the right default -- they are the one
     * place that knows every dtype -- but they are indirect calls the compiler
     * cannot inline through, and there are three of them per element here
     * against the kernel's one.
     *
     * Measured by building the tree with and without it, 10^6 elements:
     * ArcTan[v, w] 3.26 ms -> 2.49 ms (23%) and Beta[p, p] 5.27 ms -> 4.94 ms
     * (6%). Beta gains less because three lgammas per element dominate what the
     * marshalling costs, where atan2 does not -- so the lane is worth most
     * exactly where the kernel is cheapest, which is the same reason it is most
     * of the win for the unary elementary set (ndu_hot_chunk). */
    if (x->dt0 == NDT_FLOAT64 && x->dt1 == NDT_FLOAT64 && x->dto == NDT_FLOAT64) {
        const double* a = (const double*)x->in0;
        const double* b = (const double*)x->in1;
        double* o = (double*)x->out;
        int ab = 0;
        for (size_t j = lo; j < hi; j++) {
            double orr, oii;
            if (!x->k->cplx(a[j], 0.0, b[j], 0.0, &orr, &oii)) { ND_DECLINE_LANE(x, j, ab); o[j] = 0.0; continue; }
            o[j] = orr;
            double m = fabs(orr);
            if (!(m >= DBL_MIN && m <= DBL_MAX)
                && nd_lane_degenerate2(x->mode, a[j], 0.0, b[j], 0.0, orr, 0.0)) { ND_DECLINE_LANE(x, j, ab); o[j] = 0.0; }
        }
        ND_DECLINE_FLUSH(x, ab);
        return true;
    }
    int ab = 0;
    for (size_t j = lo; j < hi; j++) {
        double are, aim, bre, bim, orr, oii;
        ndt_get(x->in0, j, x->dt0, &are, &aim);
        ndt_get(x->in1, j, x->dt1, &bre, &bim);
        if (!x->k->cplx(are, aim, bre, bim, &orr, &oii) ||
            nd_lane_degenerate2(x->mode, are, aim, bre, bim, orr, oii)) {
            ND_DECLINE_LANE(x, j, ab); orr = oii = 0.0;
        }
        ndt_set(x->out, j, x->dto, orr, oii);
    }
    ND_DECLINE_FLUSH(x, ab);
    return true;
}

/* -------------------- element-wise scalar-function map ------------------- */

/* Escaping-real-input tail: compute the complex kernel into `tmp`, flag whether
 * any element left the real axis. Returns false if the kernel declines (caller
 * degrades). Each chunk sets *any_imag at most once (monotonic 0->1 flag); the
 * concurrent same-value writes are benign and only read after all chunks join. */
typedef struct {
    const void* in; NDType dti; void* tmp; NDType dtc; const NDUnaryKernel* k; int* any_imag;
    int mode;                                   /* lane check (ndarray.h) */
    uint8_t* bad; int* any_bad;                 /* decline mask (see above) */
} ndu_esc_ctx;
static bool ndu_esc_chunk(void* c, size_t lo, size_t hi) {
    const ndu_esc_ctx* x = (const ndu_esc_ctx*)c;
    int ai = 0, ab = 0;
    for (size_t j = lo; j < hi; j++) {
        double re, im, orr, oii;
        ndt_get(x->in, j, x->dti, &re, &im);
        if (!x->k->cplx(re, 0.0, &orr, &oii) || nd_lane_degenerate1(x->mode, re, 0.0, orr, oii)) {
            ND_DECLINE_LANE(x, j, ab); orr = oii = 0.0;
        }
        if (oii != 0.0) ai = 1;
        ndt_set(x->tmp, j, x->dtc, orr, oii);
    }
    if (ai) *x->any_imag = 1;
    ND_DECLINE_FLUSH(x, ab);
    return true;
}
/* Narrow a complex buffer back to a real dtype (drop the zero imaginary parts). */
typedef struct { const void* tmp; NDType dtc; void* out; NDType dto; } ndu_narrow_ctx;
static bool ndu_narrow_chunk(void* c, size_t lo, size_t hi) {
    const ndu_narrow_ctx* x = (const ndu_narrow_ctx*)c;
    for (size_t j = lo; j < hi; j++) {
        double re, im;
        ndt_get(x->tmp, j, x->dtc, &re, &im);
        ndt_set(x->out, j, x->dto, re, im);
    }
    return true;
}

/* The container-free core of ndarray_map_unary (ndarray.h, NDOperand): every
 * category decision and loop below reads only the operand's buffer, dtype and
 * size, so an NDArray and a LinkedList (src/linkedlist_ops.c) get the same
 * answer to the bit. On success *out is a malloc'd buffer of a->sz elements of
 * *dto, owned by the caller; false declines (the caller's List path answers). */
static bool nd_op_map_unary_m(const NDOperand* a, const NDUnaryKernel* k, void** out_buf,
                              NDType* out_dt, uint8_t* bad, int* any_bad) {
    if (!a->data || !k) return false;
    NDType dta = a->dt;
    /* A bool array is not a numeric one: Sin[True], Floor[False] and the rest are
     * left unevaluated by Mathematica, not folded to a number. Decline the whole
     * map (including the to_int narrowing arm below) so the caller degrades to
     * ndarray_delist_and_reeval, whose answer is exactly Sin[{True, False}] --
     * i.e. the symbolic List. Every numeric engine in this file takes the same
     * stance; see the NDT_BOOL guards in ndarray_elementwise / _power / _dot. */
    if (dta == NDT_BOOL) return false;
    const void* in = a->data;
    size_t sz = a->sz;

    /* Narrowing (Floor/Ceiling/Round/IntegerPart/Sign/UnitStep): a real or
     * exact-integer input gives an EXACT INTEGER, so the result is NDT_INT64.
     *
     * Deliberately serial and all-or-nothing rather than threaded: a single
     * element that is not representable as an int64 (non-finite, or past the
     * range) abandons the WHOLE array so the ordinary List path can answer with
     * a bignum, and that early exit is worth more than the threading. It is also
     * the same contract the compile engine and Total's int64 accumulate use --
     * abandon, never wrap, never round.
     *
     * Complex input has no integer answer here (Sign[z] is z/|z|), so it falls
     * through to the categories below, which decline for these kernels. */
    if (k->to_int && !ndt_is_complex(dta)) {
        bool from_int = (dta == NDT_INT64);
        if (from_int ? (k->to_int_i != NULL) : (k->to_int_r != NULL)) {
            int64_t* out = (int64_t*)malloc(sizeof(int64_t) * (sz ? sz : 1));
            if (!out) return false;
            bool ok = true;
            if (from_int && k->whole_i && k->whole_i((const int64_t*)in, sz, out)) {
                /* a whole-buffer arm (a sieve) answered; see NDUnaryKernel */
            } else if (from_int) {
                const int64_t* src = (const int64_t*)in;
                for (size_t i = 0; i < sz && ok; i++)
                    ok = k->to_int_i(src[i], &out[i]);
            } else if (dta == NDT_FLOAT64) {
                const double* src = (const double*)in;
                for (size_t i = 0; i < sz && ok; i++)
                    ok = k->to_int_r(src[i], &out[i]);
            } else {
                for (size_t i = 0; i < sz && ok; i++) {
                    double re, im;
                    ndt_get(in, i, dta, &re, &im);
                    ok = k->to_int_r(re, &out[i]);
                }
            }
            if (!ok) { free(out); return false; }   /* degrade to the List path */
            { *out_buf = out; *out_dt = NDT_INT64; return true; }
        }
        /* No arm for THIS dtype: fall through to the categories below rather
         * than declining the whole call. `to_int` means "prefer the exact
         * integer answer where one exists", not "only integers" -- Abs is
         * exactly that shape: |x| is an exact Integer on an int64 buffer and a
         * projection (to_real) on a Real or complex one, and before this it had
         * to choose one of the two. The six narrowing kernels supply both arms,
         * so nothing they do changes. */
    }

    /* AN int64 BUFFER WITH NO EXACT ARM HAS NO HONEST ANSWER BELOW.
     *
     * Every remaining branch sizes its output buffer from the INPUT dtype and
     * writes through ndt_set, whose NDT_INT64 case is `(int64_t)re` -- so a
     * double result lands in an integer slot and is TRUNCATED. Measured, before
     * this guard:
     *
     *     Sin[NDArray[{1, 2, 3}, DataType -> "int64"]]  ->  {0, 0, 0}
     *     Exp[NDArray[{1, 2, 3}, DataType -> "int64"]]  ->  {2, 7, 20}
     *     Erf, Tanh, Cos, BesselJ, Log[2, .]            ->  likewise
     *
     * silently, for every real_closed kernel without an exact arm -- 56 of the
     * 85 registered. The to_real projections were wrong here too, differently:
     * Re/Im/Arg wrote a FLOAT64 result from an integer buffer, so Re[intArray]
     * gave {1., 2., 3.} where the List gives the exact {1, 2, 3}. That is why
     * Im sits on pack.c's NOT_AWARE list; this guard covers the visible surface
     * the same way.
     *
     * A PACKED list never reached this: src/eval.c's transparency gate
     * materialises an int64 buffer for any head that has not claimed
     * packed_int64_ok, so the List path answered. The VISIBLE NDArray surface
     * has no such gate (`is_packed_list` is false for it, by design), and
     * nothing else stood between an integer buffer and a double kernel.
     *
     * Declining is the same rule the gate applies, for the same reason:
     * materialising is always an option, being wrong is not. The caller
     * degrades to ndarray_delist_and_reeval and the answer is exactly what
     * Sin[{1, 2, 3}] gives, so all three representations now agree.
     *
     * This does not touch the exact arms: Floor/Ceiling/Round/IntegerPart/
     * Sign/UnitStep/Abs (and Mod/Quotient below) return above via to_int_i and
     * keep their integer fast path. */
    if (dta == NDT_INT64) return false;

    /* Projection (Abs/Re/Im/Arg): always a real output, even for complex input.
     * The real dtype keeps the input's component width. */
    if (k->to_real) {
        if (!k->cplx) return false;   /* degrade */
        NDType dtr = (ndt_comp_size(dta) == sizeof(double)) ? NDT_FLOAT64
                                                            : NDT_FLOAT32;
        void* out = malloc(ndt_elem_size(dtr) * sz);
        ndu_proj_ctx ctx = { in, out, dta, dtr, k, bad, any_bad };
        if (!nd_parallel_for_stop(sz, ndu_proj_chunk, &ctx)) { free(out); return false; }
        { *out_buf = out; *out_dt = dtr; return true; }
    }

    /* Complex input: complex output, straight map. A real-only kernel (no cplx)
     * declines here, degrading a complex NDArray to the List path. */
    if (ndt_is_complex(dta)) {
        if (!k->cplx) return false;
        void* out = malloc(ndt_elem_size(dta) * sz);
        ndu_map_ctx ctx = { in, out, dta, k, ndk_unary_lane_mode(k) > ND_LANE_RANGE ? ND_LANE_FULL : ND_LANE_RANGE,
                            bad, any_bad };
        if (!nd_parallel_for_stop(sz, ndu_cplx_chunk, &ctx)) { free(out); return false; }
        { *out_buf = out; *out_dt = dta; return true; }
    }

    /* Real input, function stays on the real axis: real output. */
    if (k->real_closed) {
        void* out = malloc(ndt_elem_size(dta) * sz);
        if (dta == NDT_FLOAT64 && k->real) {
            /* Hot path: raw double buffers, no widening. */
            ndu_hot_ctx ctx = { (const double*)in, (double*)out, k, bad, any_bad };
            if (!nd_parallel_for_stop(sz, ndu_hot_chunk, &ctx)) { free(out); return false; }
        } else {
            ndu_map_ctx ctx = { in, out, dta, k, ndk_unary_lane_mode(k), bad, any_bad };
            if (!nd_parallel_for_stop(sz, ndu_realgen_chunk, &ctx)) { free(out); return false; }
        }
        { *out_buf = out; *out_dt = dta; return true; }
    }

    /* An escaping kernel whose real arm marks its own domain: try it first. */
    if (k->real && dta == NDT_FLOAT64) {
        void* out = malloc(ndt_elem_size(dta) * sz);
        /* No mask: a decline here means "take the complex arm below", not
         * "ask the evaluator" -- the complex arm is where lanes are masked. */
        ndu_hot_ctx ctx = { (const double*)in, (double*)out, k, NULL, NULL };
        if (out && nd_parallel_for_stop(sz, ndu_hot_chunk, &ctx))
            { *out_buf = out; *out_dt = dta; return true; }
        free(out);
        if (g_nd_stop) return false;                    /* stopped, not declined */
    }

    /* Real input, function may leave the real axis (Sqrt/Log/ArcSin/...):
     * compute complex, then narrow to real dtype iff every element is real,
     * else promote (mirrors real_power_escapes in ndarray_scalar_power). */
    if (!k->cplx) return false;   /* degrade (sentinel / real-only kernel) */
    NDType dtcplx = ndt_as_complex(dta);
    void* tmp = malloc(ndt_elem_size(dtcplx) * sz);
    int any_imag = 0;
    ndu_esc_ctx ectx = { in, dta, tmp, dtcplx, k, &any_imag, ndk_unary_lane_mode(k), bad, any_bad };
    if (!nd_parallel_for_stop(sz, ndu_esc_chunk, &ectx)) { free(tmp); return false; }
    if (any_imag) { *out_buf = tmp; *out_dt = dtcplx; return true; }
    /* Narrow back to the original real dtype. */
    void* out = malloc(ndt_elem_size(dta) * sz);
    ndu_narrow_ctx nctx = { tmp, dtcplx, out, dta };
    nd_parallel_for(sz, ndu_narrow_chunk, &nctx);
    free(tmp);
    { *out_buf = out; *out_dt = dta; return true; }
}


bool nd_op_map_unary(const NDOperand* a, const NDUnaryKernel* k, void** out_buf, NDType* out_dt) {
    return nd_op_map_unary_m(a, k, out_buf, out_dt, NULL, NULL);
}

Expr* ndarray_map_unary(const Expr* a, const NDUnaryKernel* k) {
    if (!is_ndarray(a) || !k) return NULL;
    NDOperand op = nd_operand_of(a);
    void* out; NDType dto;
    if (!nd_op_map_unary(&op, k, &out, &dto)) return NULL;
    return expr_new_ndarray_like(a, a->data.ndarray.rank, a->data.ndarray.dims, out, dto);
}

static bool nd_op_map_binary_scalar(const NDOperand* a0, const NDOperand* a1,
                                    const NDBinaryKernel* k, void** out_buf, NDType* out_dt,
                                    uint8_t* bad, int* any_bad) {
    /* A kernel with no `cplx` is not necessarily a sentinel any more: GCD, LCM
     * and DivisorSigma are defined on the integers and have `to_int_i` only.
     * The test therefore moved down to each branch that actually calls `cplx`,
     * where a sentinel still declines and the caller still degrades to the List
     * path -- unchanged behaviour for every kernel that has one. */
    if (!k) return false;
    /* Exactly one operand is a buffer; the other is a broadcast scalar. */
    const NDOperand* arr; const Expr* scal; bool arr_first;
    if (a0->data && !a1->data)      { arr = a0; scal = a1->scalar; arr_first = true; }
    else if (a1->data && !a0->data) { arr = a1; scal = a0->scalar; arr_first = false; }
    else return false;
    if (!scal) return false;
    /* an exact-Integer first slot (see NDBinaryKernel.a0_exact_int) */
    if (k->a0_exact_int && (arr_first || scal->type != EXPR_INTEGER)) return false;

    double sre, sim; bool s_cplx;
    if (!scalar_value(scal, &sre, &sim, &s_cplx)) return false;

    NDType dta = arr->dt;
    if (dta == NDT_BOOL) return false;     /* not numeric; see ndarray_map_unary */
    const void* in = arr->data;
    size_t sz = arr->sz;

    /* EXACT INTEGER arms (Mod, Quotient) -- the binary twin of the narrowing
     * branch in ndarray_map_unary, and it comes FIRST for the same reason: an
     * exact answer that exists must not be computed in double and rounded back.
     *
     * Serial and all-or-nothing on purpose: one element that has no exact int64
     * answer (a zero divisor, an INT64_MIN / -1 overflow, a real too large to
     * narrow) abandons the whole array so the List path answers with GMP.
     * Abandon, never wrap. */
    if (k->to_int && !ndt_is_complex(dta) && !s_cplx) {
        int64_t nsi = 0;
        bool scal_exact_int = (scal->type == EXPR_INTEGER);
        if (scal_exact_int) nsi = scal->data.integer;

        bool use_i = (dta == NDT_INT64) && scal_exact_int && k->to_int_i;
        /* The real arm reads elements through ndt_get, which routes an int64
         * through `double` and is exact only to 2^53. That is faithful for a
         * buffer whose elements are ALREADY inexact and a wrong answer for one
         * whose elements are not: Quotient[{10^17, ...}, 1/2] would divide a
         * rounded element where the List path divides in mpq. So an int64
         * buffer takes the exact arm or nothing, and "nothing" means the
         * NDT_INT64 guard below declines and the List path answers. */
        bool use_r = !use_i && k->to_int_r && dta != NDT_INT64;
        if (use_i || use_r) {
            int64_t* out = (int64_t*)malloc(sizeof(int64_t) * (sz ? sz : 1));
            if (!out) return false;
            /* A whole-buffer arm (a sieve, say) gets first refusal; declining
             * leaves the per-element loop below to answer as it always did. */
            if (use_i && k->whole_i &&
                k->whole_i((const int64_t*)in, sz, nsi, arr_first, out))
                { *out_buf = out; *out_dt = NDT_INT64; return true; }
            bool ok = true;
            for (size_t i = 0; i < sz && ok; i++) {
                if (use_i) {
                    int64_t e = ndt_get_i(in, i, dta);
                    ok = arr_first ? k->to_int_i(e, nsi, &out[i])
                                   : k->to_int_i(nsi, e, &out[i]);
                } else {
                    double re, im;
                    ndt_get(in, i, dta, &re, &im);
                    ok = arr_first ? k->to_int_r(re, sre, &out[i])
                                   : k->to_int_r(sre, re, &out[i]);
                }
            }
            if (!ok) { free(out); return false; }   /* degrade to the List path */
            { *out_buf = out; *out_dt = NDT_INT64; return true; }
        }
        /* No arm for THIS dtype/scalar pair -- an int64 buffer with a Real
         * scalar, which is Mod[{1,2,3}, 2.] = {1., 0., 1.}. Falls through to
         * the guard below, which declines so the List path answers with the
         * Real elements the buffer could not have held. */
    }

    /* An int64 buffer with no exact arm above: see the same guard in
     * ndarray_map_unary. Every branch below sizes its output from the INPUT
     * dtype and writes through ndt_set, so a double result would be truncated
     * into an integer slot. Decline instead, and the caller's
     * ndarray_delist_and_reeval answers exactly as the List does. */
    if (dta == NDT_INT64) return false;

    if (!k->cplx) return false;   /* integer-only kernel, or sentinel: degrade */

    /* Genuinely-complex output: complex input or complex scalar. Map directly. */
    if (ndt_is_complex(dta) || s_cplx) {
        NDType dtc = ndt_as_complex(dta);
        void* out = malloc(ndt_elem_size(dtc) * sz);
        ndb_ctx ctx = { in, out, dta, dtc, k, sre, sim, arr_first,
                         ndk_binary_lane_mode(k) > ND_LANE_RANGE ? ND_LANE_FULL : ND_LANE_RANGE,
                         bad, any_bad };
        if (!nd_parallel_for_grain_stop(sz, k->grain ? k->grain : NDARRAY_THREAD_THRESHOLD, ndb_map_chunk, &ctx)) { free(out); return false; }
        { *out_buf = out; *out_dt = dtc; return true; }
    }

    /* Real inputs, real-closed function: real output. */
    if (k->real_closed) {
        void* out = malloc(ndt_elem_size(dta) * sz);
        ndb_ctx ctx = { in, out, dta, dta, k, sre, 0.0, arr_first, ndk_binary_lane_mode(k), bad, any_bad };
        if (!nd_parallel_for_grain_stop(sz, k->grain ? k->grain : NDARRAY_THREAD_THRESHOLD, ndb_map_chunk, &ctx)) { free(out); return false; }
        { *out_buf = out; *out_dt = dta; return true; }
    }

    /* Real inputs, may escape (Log[b, x] on negatives): compute complex, narrow
     * to real dtype iff every element is real, else promote. */
    NDType dtcplx = ndt_as_complex(dta);
    void* tmp = malloc(ndt_elem_size(dtcplx) * sz);
    if (!tmp) return false;
    /* the same chunked (threaded) map as the complex branch above, then one
     * scan for an imaginary part: an expensive kernel (HankelH1 over 10^6 reals)
     * otherwise ran on one core here */
    {
        ndb_ctx ctx = { in, tmp, dta, dtcplx, k, sre, 0.0, arr_first, ndk_binary_lane_mode(k), bad, any_bad };
        if (!nd_parallel_for_grain_stop(sz, k->grain ? k->grain : NDARRAY_THREAD_THRESHOLD, ndb_map_chunk, &ctx)) { free(tmp); return false; }
    }
    bool any_imag = false;
    for (size_t j = 0; j < sz && !any_imag; j++) {
        double re, im;
        ndt_get(tmp, j, dtcplx, &re, &im);
        if (im != 0.0) any_imag = true;
    }
    if (any_imag) { *out_buf = tmp; *out_dt = dtcplx; return true; }
    void* out = malloc(ndt_elem_size(dta) * sz);
    for (size_t j = 0; j < sz; j++) {
        double re, im;
        ndt_get(tmp, j, dtcplx, &re, &im);
        ndt_set(out, j, dta, re, im);
    }
    free(tmp);
    { *out_buf = out; *out_dt = dta; return true; }
}

/* Both operands are arrays. Same branch structure as the scalar-broadcast form
 * above, and deliberately so: the two must agree element for element, since a
 * user can write either and a packed pipeline chooses between them without
 * being asked. The only differences are that the second operand is read through
 * ndt_get at the same index instead of being hoisted out of the loop, and that
 * the result dtype is the PROMOTION of the two inputs rather than the one
 * input's.
 *
 * `ndarray_map_binary` declined this shape outright -- it required exactly one
 * array -- and so did eval.c's dispatch, with the consequence that a
 * two-argument kernel was reachable only when one argument happened to be a
 * scalar. `ArcTan[v, w]`, the numpy `arctan2` of two vectors, and `Beta[p, p]`
 * both fell straight through to the unevaluated call on the visible surface and
 * to one Expr per element on the packed one, despite NDKB_ArcTan and NDKB_Beta
 * having existed all along. Fifteen registered kernels were in the same
 * position, so this is the engine gap rather than fifteen head-level ones. */
static bool nd_op_map_binary2(const NDOperand* a0, const NDOperand* a1,
                              const NDBinaryKernel* k, void** out_buf, NDType* out_dt,
                              uint8_t* bad, int* any_bad) {
    if (k && k->a0_exact_int) return false;   /* a buffer in the exact-Integer slot */
    if (!k) return false;              /* `cplx` is tested per branch, as above */
    if (a0->sz != a1->sz) return false;  /* the caller checked the shapes */

    NDType dt0 = a0->dt, dt1 = a1->dt;
    if (dt0 == NDT_BOOL || dt1 == NDT_BOOL) return false;  /* not numeric; see ndarray_map_unary */
    const void* in0 = a0->data;
    const void* in1 = a1->data;
    size_t sz = a0->sz;

    /* EXACT INTEGER arm, as in the scalar form: an exact answer that exists must
     * not be computed in double and rounded back. Both operands have to be
     * int64 for it; a mixed int64/real pair has an inexact answer and falls to
     * the guard below. Serial and all-or-nothing -- one element with no exact
     * int64 answer abandons the whole array so the List path answers in GMP. */
    if (k->to_int && dt0 == NDT_INT64 && dt1 == NDT_INT64 && k->to_int_i) {
        int64_t* out = (int64_t*)malloc(sizeof(int64_t) * (sz ? sz : 1));
        if (!out) return false;
        /* Whole-buffer arm first: a pure performance choice, bit-identical to
         * the loop below, which still runs if the arm declines. */
        if (k->whole_ii && k->whole_ii((const int64_t*)in0, (const int64_t*)in1, sz, out))
            { *out_buf = out; *out_dt = NDT_INT64; return true; }
        bool ok = true;
        for (size_t i = 0; i < sz && ok; i++)
            ok = k->to_int_i(ndt_get_i(in0, i, dt0), ndt_get_i(in1, i, dt1), &out[i]);
        if (!ok) { free(out); return false; }
        { *out_buf = out; *out_dt = NDT_INT64; return true; }
    }

    /* An int64 operand with no exact arm: every branch below reads through
     * ndt_get, which routes an int64 through `double` and is exact only to
     * 2^53. Decline, and ndarray_delist_and_reeval answers as the List does. */
    if (dt0 == NDT_INT64 || dt1 == NDT_INT64) return false;

    if (!k->cplx) return false;   /* integer-only kernel, or sentinel: degrade */

    NDType dtp = ndt_promote(dt0, dt1);

    /* Genuinely-complex output: either operand complex. */
    if (ndt_is_complex(dtp)) {
        void* out = malloc(ndt_elem_size(dtp) * (sz ? sz : 1));
        if (!out) return false;
        ndb2_ctx ctx = { in0, in1, out, dt0, dt1, dtp, k, ndk_binary_lane_mode(k) > ND_LANE_RANGE ? ND_LANE_FULL : ND_LANE_RANGE,
                         bad, any_bad };
        if (!nd_parallel_for_grain_stop(sz, k->grain ? k->grain : NDARRAY_THREAD_THRESHOLD, ndb2_map_chunk, &ctx)) { free(out); return false; }
        { *out_buf = out; *out_dt = dtp; return true; }
    }

    /* Real inputs, real-closed function: real output. */
    if (k->real_closed) {
        void* out = malloc(ndt_elem_size(dtp) * (sz ? sz : 1));
        if (!out) return false;
        ndb2_ctx ctx = { in0, in1, out, dt0, dt1, dtp, k, ndk_binary_lane_mode(k), bad, any_bad };
        if (!nd_parallel_for_grain_stop(sz, k->grain ? k->grain : NDARRAY_THREAD_THRESHOLD, ndb2_map_chunk, &ctx)) { free(out); return false; }
        { *out_buf = out; *out_dt = dtp; return true; }
    }

    /* Real inputs, may escape the real axis (Log[b, x] on a negative x):
     * compute complex, narrow back iff every element came out real. */
    NDType dtcplx = ndt_as_complex(dtp);
    void* tmp = malloc(ndt_elem_size(dtcplx) * (sz ? sz : 1));
    if (!tmp) return false;
    bool any_imag = false;
    for (size_t j = 0; j < sz; j++) {
        double are, bre, im, orr, oii;
        ndt_get(in0, j, dt0, &are, &im);
        ndt_get(in1, j, dt1, &bre, &im);
        if (!k->cplx(are, 0.0, bre, 0.0, &orr, &oii)) {
            if (!bad) { free(tmp); return false; }
            bad[j] = 1; *any_bad = 1; orr = oii = 0.0;   /* see "decline masks" */
        }
        if (oii != 0.0) any_imag = true;
        ndt_set(tmp, j, dtcplx, orr, oii);
    }
    if (any_imag) { *out_buf = tmp; *out_dt = dtcplx; return true; }
    void* out = malloc(ndt_elem_size(dtp) * (sz ? sz : 1));
    if (!out) { free(tmp); return false; }
    for (size_t j = 0; j < sz; j++) {
        double re, im;
        ndt_get(tmp, j, dtcplx, &re, &im);
        ndt_set(out, j, dtp, re, im);
    }
    free(tmp);
    { *out_buf = out; *out_dt = dtp; return true; }
}

bool nd_op_map_binary(const NDOperand* a0, const NDOperand* a1, const NDBinaryKernel* k,
                      void** out_buf, NDType* out_dt) {
    if (a0->data && a1->data) return nd_op_map_binary2(a0, a1, k, out_buf, out_dt, NULL, NULL);
    return nd_op_map_binary_scalar(a0, a1, k, out_buf, out_dt, NULL, NULL);
}

Expr* ndarray_map_binary(const Expr* a0, const Expr* a1, const NDBinaryKernel* k) {
    if (!k) return NULL;
    /* Exactly one operand is an NDArray; the other is a broadcast scalar. */
    if (is_ndarray(a0) == is_ndarray(a1)) return NULL;
    const Expr* arr = is_ndarray(a0) ? a0 : a1;
    NDOperand o0 = nd_operand_of(a0), o1 = nd_operand_of(a1);
    void* out; NDType dto;
    if (!nd_op_map_binary_scalar(&o0, &o1, k, &out, &dto, NULL, NULL)) return NULL;
    return expr_new_ndarray_like(arr, arr->data.ndarray.rank, arr->data.ndarray.dims, out, dto);
}

Expr* ndarray_map_binary2(const Expr* a0, const Expr* a1, const NDBinaryKernel* k) {
    if (!k) return NULL;
    if (!is_ndarray(a0) || !is_ndarray(a1)) return NULL;
    int rank = a0->data.ndarray.rank;
    if (a1->data.ndarray.rank != rank) return NULL;
    const int64_t* dims = a0->data.ndarray.dims;
    for (int d = 0; d < rank; d++)
        if (a1->data.ndarray.dims[d] != dims[d]) return NULL;
    /* A visible NDArray on either side wins the presentation, which is what
     * nd_present_src2 encodes -- Beta[packed, visible] is a visible answer. */
    const Expr* psrc = nd_present_src2(a0, a1);
    NDOperand o0 = nd_operand_of(a0), o1 = nd_operand_of(a1);
    void* out; NDType dto;
    if (!nd_op_map_binary2(&o0, &o1, k, &out, &dto, NULL, NULL)) return NULL;
    return expr_new_ndarray_like(psrc, rank, dims, out, dto);
}

Expr* ndarray_delist_and_reeval(const Expr* call) {
    if (!call || call->type != EXPR_FUNCTION) return NULL;
    size_t n = call->data.function.arg_count;
    Expr** args = malloc(sizeof(Expr*) * n);
    for (size_t i = 0; i < n; i++) {
        Expr* a = call->data.function.args[i];
        args[i] = is_ndarray(a) ? ndarray_to_nested_list(a) : expr_copy(a);
    }
    Expr* rebuilt = expr_new_function(expr_copy(call->data.function.head), args, n);
    free(args);
    return eval_and_free(rebuilt);
}

/* See ndarray.h. `src` is the first array met, whose presentation the repack
 * inherits. */
static Expr* nd_delist_one(const Expr* e, const Expr** src) {
    if (!*src) *src = e;
    return ndarray_to_nested_list(e);
}

Expr* ndarray_visible_delist_retry(const Expr* call, size_t argi, bool inner) {
    if (!call || call->type != EXPR_FUNCTION || argi >= call->data.function.arg_count)
        return NULL;
    const Expr* target = call->data.function.args[argi];
    const Expr* src = NULL;
    Expr* replaced = NULL;

    if (is_ndarray(target)) {
        replaced = nd_delist_one(target, &src);
    } else if (inner && target->type == EXPR_FUNCTION) {
        size_t m = target->data.function.arg_count;
        bool any = false;
        for (size_t j = 0; j < m && !any; j++)
            any = is_ndarray(target->data.function.args[j]);
        if (!any) return NULL;
        Expr** targs = malloc(sizeof(Expr*) * m);
        if (!targs) return NULL;
        for (size_t j = 0; j < m; j++) {
            const Expr* a = target->data.function.args[j];
            targs[j] = is_ndarray(a) ? nd_delist_one(a, &src) : expr_copy((Expr*)a);
        }
        replaced = expr_new_function(expr_copy(target->data.function.head), targs, m);
        free(targs);
    } else {
        return NULL;
    }
    if (!replaced) return NULL;

    size_t n = call->data.function.arg_count;
    Expr** args = malloc(sizeof(Expr*) * n);
    if (!args) { expr_free(replaced); return NULL; }
    for (size_t i = 0; i < n; i++)
        args[i] = (i == argi) ? replaced : expr_copy(call->data.function.args[i]);
    Expr* rebuilt = expr_new_function(expr_copy(call->data.function.head), args, n);
    free(args);
    Expr* out = eval_and_free(rebuilt);

    /* Visible in, visible out -- but only for a result that IS a machine
     * array; pack_force sniffs its dtype and declines anything else. */
    if (out && out->type == EXPR_FUNCTION && out->data.function.head->type == EXPR_SYMBOL &&
        out->data.function.head->data.symbol.name == SYM_List && out->data.function.arg_count > 0) {
        out = pack_force(out, false, NDT_FLOAT64);
        if (is_ndarray(out) && out->refcount == 1)
            out->data.ndarray.present_as = src->data.ndarray.present_as;
    }
    return out;
}

/* An operand whose true answer no machine float buffer can hold: 5/2 *
 * Range[300] is a list of Rationals, Range[300]^(1/2) a list of radicals,
 * Range[300] + I a list of exact Complex, and {True, False} + {True, True} a
 * list of unevaluated Plus[...]. The elementwise fast paths decline those by
 * returning NULL -- and the arithmetic heads' usual degrade for a NULL ("warn
 * that an array met a symbolic operand, leave the call unevaluated") is exactly
 * wrong here, because the List path computes the answer perfectly well.
 *
 * Returns the re-evaluated call when some operand is an int64 OR bool buffer
 * (neither is a machine float, so both must go to the List path), else NULL so
 * the caller keeps its existing degrade. Borrows `call`. */
Expr* ndarray_int64_delist_retry(const Expr* call) {
    if (!call || call->type != EXPR_FUNCTION) return NULL;
    bool any = false;
    for (size_t i = 0; i < call->data.function.arg_count; i++) {
        const Expr* a = call->data.function.args[i];
        if (a && a->type == EXPR_NDARRAY &&
            (a->data.ndarray.dtype == NDT_INT64 ||
             a->data.ndarray.dtype == NDT_BOOL)) {
            any = true;
            break;
        }
    }
    return any ? ndarray_delist_and_reeval(call) : NULL;
}

/* A symbolic operand beside an INVISIBLE packed array: materialise and re-run.
 *
 * `NDArray[{1., 2.}] + x` warning and staying unevaluated is defensible — the
 * user named a purely numeric object. `{1., 2., 3.} + x` doing it is not: that
 * is an ordinary List, the List path threads it to `{1. + x, 2. + x, 3. + x}`,
 * and whether the value happens to be packed is supposed to be invisible.
 * Packing keys on LENGTH, so the same expression answered differently either
 * side of the threshold:
 *
 *     Range[1., 3.]   + x  ->  {1. + x, 2. + x, 3. + x}
 *     Range[1., 300.] + x  ->  unevaluated, with NDArray::sym
 *
 * This is the same shape as ndarray_int64_delist_retry above and sits beside
 * it at each call site: return the re-evaluated call when some argument is a
 * packed LIST (not a visible NDArray) and another is symbolic, else NULL so
 * the caller warns and declines exactly as before.
 *
 * Found on 2026-08-02 by the packed-vs-plain differential, while checking
 * whether Subtract and Divide could be marked packed-aware — they inherit
 * Plus/Times/Power's behaviour here, so the bug had to be fixed at the source
 * rather than propagated to two more heads. */
/* An infinite or indeterminate quantity: Infinity, ComplexInfinity,
 * Indeterminate, DirectedInfinity[..], or a numeric multiple of one
 * (-Infinity is Times[-1, Infinity]).  Not a symbol to an array operation but
 * a value the machine lanes cannot hold. */
static bool nd_is_infinite_quantity(const Expr* a) {
    if (a->type == EXPR_SYMBOL)
        return a->data.symbol.name == SYM_Infinity || a->data.symbol.name == SYM_ComplexInfinity
            || a->data.symbol.name == SYM_Indeterminate;
    if (a->type != EXPR_FUNCTION || a->data.function.head->type != EXPR_SYMBOL) return false;
    const char* h = a->data.function.head->data.symbol.name;
    if (h == SYM_DirectedInfinity) return true;
    if (h != SYM_Times) return false;
    bool inf = false;
    for (size_t i = 0; i < a->data.function.arg_count; i++) {
        const Expr* f = a->data.function.args[i];
        if (nd_is_infinite_quantity(f)) inf = true;
        else if (!expr_is_numeric_like((Expr*)f)) return false;
    }
    return inf;
}

Expr* ndarray_symbolic_delist_retry(const Expr* call) {
    if (!call || call->type != EXPR_FUNCTION) return NULL;
    bool packed = false, sym = false, visible = false, inf = false;
    for (size_t i = 0; i < call->data.function.arg_count; i++) {
        const Expr* a = call->data.function.args[i];
        if (!a) continue;
        if (a->type == EXPR_NDARRAY) {
            if (is_packed_list(a)) packed = true;
            else                   visible = true;
        } else if (nd_is_infinite_quantity(a)) {
            inf = true;
        } else if (!expr_is_numeric_like((Expr*)a)) {
            sym = true;
        }
    }
    /* An array combined only with infinite quantities is numeric, element by
     * element: NDArray[{1., 2.}] + Infinity is {Infinity, Infinity} by the
     * List path (the lanes cannot hold the entries), as a pole of Gamma
     * degrades.  Before, the call warned NDArray::sym and Plus's Infinity rule
     * then dropped the array, answering a bare Infinity (audit NDArray#1). */
    if (inf && !sym && (packed || visible)) return ndarray_delist_and_reeval(call);
    /* One VISIBLE NDArray anywhere in the call vetoes the retry, even when a
     * packed List is also present.  The alternative was tried and is worse:
     * `NDArray[{1., 2., 3.}] + packedList + x` would then evaluate while
     * `NDArray[{1., 2., 3.}] + plainList + x` still declined, which is the
     * very divergence this function exists to remove, moved rather than
     * fixed.  A visible NDArray dominates a packed one everywhere else
     * (ndarray_result_presentation); it dominates here too. */
    return (packed && sym && !visible) ? ndarray_delist_and_reeval(call) : NULL;
}

/* Format an NDArray's shape as "{d0, d1, ...}" into buf. */
static void format_shape(const Expr* a, char* buf, size_t buflen) {
    size_t off = 0;
    int written = snprintf(buf + off, buflen - off, "{");
    if (written > 0) off += (size_t)written;
    for (int i = 0; i < a->data.ndarray.rank && off < buflen; i++) {
        written = snprintf(buf + off, buflen - off, "%s%lld",
                           i ? ", " : "", (long long)a->data.ndarray.dims[i]);
        if (written > 0) off += (size_t)written;
    }
    if (off < buflen) snprintf(buf + off, buflen - off, "}");
}

/* Emit `msg` to stderr at most once per evaluation. The fixed-point evaluator
 * visits the same node more than once per evaluate(), so dedup on the eval
 * clock (constant within one evaluate(), bumped between REPL inputs) plus a
 * hash of the message: an identical warning prints once per evaluation but
 * still fires on a later input. Respects the arithmetic-warning mute. */
void ndarray_warn_once(const char* msg) {
    /* Only the internal-probe mute drops it here; Quiet / Off / Check are the
     * funnel's business (mth_message_line below). */
    if (g_arith_warnings_muted) return;
    static uint64_t last_clock = 0;
    static uint64_t last_key = 0;
    uint64_t key = 1469598103934665603ULL; /* FNV-1a over the text */
    for (const char* c = msg; *c; c++)
        key = (key ^ (unsigned char)*c) * 1099511628211ULL;
    uint64_t clock = eval_clock_get();
    if (clock == last_clock && key == last_key) return;
    mth_message_line(0, msg);
    last_clock = clock;
    last_key = key;
}

bool ndarray_warn_shape_mismatch(Expr** args, size_t n, const char* verb) {
    if (n < 2) return false;
    for (size_t i = 0; i < n; i++) {
        if (args[i]->type != EXPR_NDARRAY) return false; /* not a pure-NDArray op */
    }
    for (size_t i = 1; i < n; i++) {
        if (!same_shape(args[0], args[i])) {
            char s0[256], si[256], msg[600];
            format_shape(args[0], s0, sizeof s0);
            format_shape(args[i], si, sizeof si);
            snprintf(msg, sizeof msg,
                "NDArray::shape: NDArray objects of shapes %s and %s cannot "
                "be %s elementwise.\n", s0, si, verb);
            ndarray_warn_once(msg);
            return true;
        }
    }
    return false;
}

Expr* ndarray_numeric_constant_retry(const Expr* call) {
    if (!call || call->type != EXPR_FUNCTION) return NULL;
    size_t n = call->data.function.arg_count;
    bool has_nd = false, need = false;
    for (size_t i = 0; i < n; i++) {
        const Expr* a = call->data.function.args[i];
        if (a->type == EXPR_NDARRAY) { has_nd = true; continue; }
        if (expr_is_numeric_like(a)) continue;
        if (!expr_is_numeric_quantity(a)) return NULL;   /* a real symbol */
        need = true;
    }
    if (!has_nd || !need) return NULL;
    Expr** na = malloc(sizeof(Expr*) * n);
    if (!na) return NULL;
    for (size_t i = 0; i < n; i++) {
        Expr* a = call->data.function.args[i];
        Expr* v = NULL;
        if (a->type != EXPR_NDARRAY && !expr_is_numeric_like(a)) {
            v = numericalize_machine_unplanned(a);
            if (v && !expr_is_numeric_like(v)) { expr_free(v); v = NULL; }
            if (!v) {
                for (size_t j = 0; j < i; j++) expr_free(na[j]);
                free(na);
                return NULL;
            }
        }
        na[i] = v ? v : expr_copy(a);
    }
    Expr* out = expr_new_function(expr_copy(call->data.function.head), na, n);
    free(na);
    return out;
}

bool ndarray_warn_symbolic(Expr** args, size_t n, const char* verb) {
    bool has_nd = false, has_sym = false;
    for (size_t i = 0; i < n; i++) {
        if (args[i]->type == EXPR_NDARRAY) has_nd = true;
        else if (!expr_is_numeric_like(args[i])) has_sym = true;
    }
    if (!has_nd || !has_sym) return false;
    char msg[300];
    snprintf(msg, sizeof msg,
        "NDArray::sym: NDArray objects are purely numeric and cannot be %s "
        "with a symbolic expression; the expression is left unevaluated.\n",
        verb);
    ndarray_warn_once(msg);
    return true;
}

/* Structural shape probe independent of leaf numeric-ness: returns the depth
 * of `e` treating any non-List as a depth-0 leaf, writing the shape into dims,
 * or -1 if `e` is internally ragged (siblings of differing shape, or a mix of
 * List and non-List siblings). A bare non-List returns 0. Unlike probe_dims,
 * this does NOT reject symbolic leaves — so NDArray[{1, x}] (rectangular but
 * symbolic) is not ragged, while NDArray[{1, {2}}] is. */
static int shape_probe(const Expr* e, int64_t* dims, int max) {
    if (!head_is(e, SYM_List)) return 0;   /* leaf (any non-List) */
    if (max <= 0) return 0;                /* too deep to record; stop */
    int64_t len = (int64_t)e->data.function.arg_count;
    dims[0] = len;
    if (len == 0) return 1;                /* empty list: shape {0}, not ragged */

    int64_t sub[NDARRAY_MAX_RANK];
    int sub_rank = shape_probe(e->data.function.args[0], sub, max - 1);
    if (sub_rank < 0) return -1;           /* first child already ragged */
    for (int64_t i = 1; i < len; i++) {
        int64_t cur[NDARRAY_MAX_RANK];
        int cur_rank = shape_probe(e->data.function.args[i], cur, max - 1);
        if (cur_rank != sub_rank) return -1;               /* mixed depth */
        for (int j = 0; j < sub_rank; j++)
            if (cur[j] != sub[j]) return -1;               /* unequal dims */
    }
    for (int j = 0; j < sub_rank; j++) dims[j + 1] = sub[j];
    return sub_rank + 1;
}

/* True iff `list` is a List that is internally ragged (non-rectangular). */
static bool ndarray_is_ragged(const Expr* list) {
    if (!head_is(list, SYM_List)) return false;
    int64_t dims[NDARRAY_MAX_RANK];
    return shape_probe(list, dims, NDARRAY_MAX_RANK) < 0;
}

/* Recursively test whether a nested List contains any Complex[...] leaf, so the
 * default (unspecified) dtype can be inferred as complex rather than defaulting
 * to float64 and failing to pack. Recurses through Lists; any non-List node with
 * head Complex counts. */
static bool nested_list_has_complex(const Expr* e) {
    if (head_is(e, SYM_List)) {
        for (size_t i = 0; i < e->data.function.arg_count; i++)
            if (nested_list_has_complex(e->data.function.args[i])) return true;
        return false;
    }
    return head_is(e, SYM_Complex);
}

/* Strip a trailing `DataType -> "..."` option from res's args (rightmost wins),
 * modelled on options.c's extract_extension_option_full. Sets *dtype (default
 * float64), decrements *argc to the count of non-option args, and returns true
 * unless an explicit DataType option carried an unknown string (in which case
 * *bad is set true and the caller leaves the expression unevaluated). When no
 * DataType option is present, *explicit is set false so the caller can infer the
 * dtype from the data (e.g. complex leaves -> complex64). */
static bool extract_datatype_option(const Expr* res, size_t* argc,
                                    NDType* dtype, bool* bad, bool* explicit_dt) {
    *dtype = NDT_FLOAT64;
    *bad = false;
    size_t n = res->data.function.arg_count;
    bool seen = false;
    while (n > 0) {
        const Expr* opt = res->data.function.args[n - 1];
        if (opt && opt->type == EXPR_FUNCTION && opt->data.function.head
            && opt->data.function.head->type == EXPR_SYMBOL
            && (opt->data.function.head->data.symbol.name == SYM_Rule
                || opt->data.function.head->data.symbol.name == SYM_RuleDelayed)
            && opt->data.function.arg_count == 2) {
            const Expr* lhs = opt->data.function.args[0];
            const Expr* rhs = opt->data.function.args[1];
            if (lhs && lhs->type == EXPR_SYMBOL
                && lhs->data.symbol.name == SYM_DataType) {
                if (!seen) {
                    if (rhs && rhs->type == EXPR_STRING
                        && ndt_from_string(rhs->data.string, dtype)) {
                        /* ok */
                    } else {
                        *bad = true;
                    }
                    seen = true;
                }
                n--;
                continue;
            }
        }
        break;
    }
    *argc = n;
    *explicit_dt = seen;
    return true;
}

Expr* builtin_ndarray(Expr* res) {
    size_t argc;
    NDType dtype;
    bool bad, explicit_dt;
    extract_datatype_option(res, &argc, &dtype, &bad, &explicit_dt);
    if (bad) {
        ndarray_warn_once("NDArray::dtype: Unknown DataType; expected one of "
                          "\"float64\", \"float32\", \"complex64\", "
                          "\"complex32\", \"bool\".\n");
        return NULL;
    }
    if (argc != 1) return NULL;
    Expr* arg = res->data.function.args[0];
    /* Idempotent on an NDArray argument: NDArray[array] is the array itself,
     * presented visibly (a transparent packed-list becomes a visible
     * NDArray[...]).  Without this branch ndarray_from_nested_list below returns
     * NULL for an EXPR_NDARRAY (head_is requires a List), so NDArray[NDArray[m]]
     * stayed unevaluated as a malformed rank-1 value.  Mirrors builtin_tondarray
     * (src/pack.c).  A round-trip through the List form is used only for an
     * explicit DataType re-cast. */
    if (is_ndarray(arg)) {
        bool same_dtype = !explicit_dt || arg->data.ndarray.dtype == dtype;
        if (same_dtype) {
            res->data.function.args[0] = NULL;   /* steal arg; evaluator frees res */
            arg = expr_unshare(arg);             /* private (refcount==1) before mutating */
            arg->data.ndarray.present_as = NDA_HEAD_NDARRAY;
            return arg;
        }
        Expr* list = ndarray_to_nested_list(arg);
        Expr* recast = ndarray_from_nested_list(list, dtype);
        expr_free(list);
        if (recast) recast->data.ndarray.present_as = NDA_HEAD_NDARRAY;
        return recast;   /* NULL leaves the call unevaluated */
    }
    /* No explicit DataType: infer complex64 when the data carries complex
     * leaves, else keep the float64 default. float32/complex32 require an
     * explicit option. */
    if (!explicit_dt && nested_list_has_complex(arg)) dtype = NDT_COMPLEX64;
    Expr* packed = ndarray_from_nested_list(arg, dtype);
    if (packed) return packed;
    /* A rectangular list with a zero-length axis -- {}, {{}, {}} -- is an
     * empty array of that shape: NDArray[{}] has Dimensions {0}. Only this
     * explicit constructor builds one. ndarray_from_nested_list (and so every
     * automatic pack and repack) still declines an empty list on purpose: an
     * empty buffer buys nothing there, so an empty result stays an ordinary
     * List. With no elements there are no leaves to check, so the dtype is the
     * requested one (float64 by default). */
    {
        int64_t dims[NDARRAY_MAX_RANK];
        int rank = shape_probe(arg, dims, NDARRAY_MAX_RANK);
        bool empty = false;
        for (int i = 0; i < rank; i++) empty = empty || dims[i] == 0;
        if (rank >= 1 && rank < NDARRAY_MAX_RANK && empty) {
            void* data = malloc(1);   /* never read; a live pointer for free() */
            if (!data) return NULL;
            Expr* e = expr_new_ndarray_raw(rank, dims, data, dtype);
            if (!e) free(data);
            return e;
        }
    }
    /* A ragged (non-rectangular) list can never form an array, so reject it
     * with a warning rather than leaving a valid-looking NDArray[...] around.
     * A non-ragged but non-machine-precision list (e.g. a symbolic entry)
     * stays unevaluated silently — it may become packable after evaluation. */
    if (ndarray_is_ragged(arg)) {
        ndarray_warn_once("NDArray::ragged: The list is not rectangular "
                          "(ragged) and cannot form an NDArray.\n");
    }
    return NULL; /* leave unevaluated */
}

Expr* builtin_datatype(Expr* res) {
    if (res->data.function.arg_count != 1) return NULL;
    const Expr* arg = res->data.function.args[0];
    if (!is_ndarray(arg)) return NULL;  /* stays symbolic on non-arrays */
    return expr_new_string(ndt_to_string(arg->data.ndarray.dtype));
}

Expr* builtin_ndarrayq(Expr* res) {
    if (res->data.function.arg_count != 1) return NULL;
    return expr_new_symbol(is_ndarray(res->data.function.args[0]) ? SYM_True : SYM_False);
}

/* PackedArrayQ tests the packed-List surface only (is_packed_list), so a visible
 * NDArray[...] gives False -- unlike NDArrayQ, which is True for both surfaces.
 * The head must be packed-aware (AWARE + INT64_OK in src/pack.c) or the gate
 * would materialise a packed argument into a plain List before this runs, making
 * it wrongly answer False. */
Expr* builtin_packedarrayq(Expr* res) {
    size_t argc = res->data.function.arg_count;
    if (argc < 1 || argc > 3) return NULL;
    const Expr* a = res->data.function.args[0];
    if (argc == 1 || !is_packed_list(a))
        return expr_new_symbol(is_packed_list(a) ? SYM_True : SYM_False);
    /* PackedArrayQ[expr, type (, rank)]: a packed array whose elements are of
     * that type -- Integer, Real or Complex -- and, when given, of that rank
     * (audit PackedArrayQ#1). */
    const Expr* t = res->data.function.args[1];
    if (t->type != EXPR_SYMBOL) return NULL;
    NDType dt = a->data.ndarray.dtype;
    bool ok;
    if (t->data.symbol.name == SYM_Integer) ok = dt == NDT_INT64;
    else if (t->data.symbol.name == SYM_Real) ok = dt == NDT_FLOAT64 || dt == NDT_FLOAT32;
    else if (t->data.symbol.name == SYM_Complex) ok = dt == NDT_COMPLEX64 || dt == NDT_COMPLEX32;
    else return NULL;
    if (argc == 3) {
        const Expr* r = res->data.function.args[2];
        if (r->type != EXPR_INTEGER) return NULL;
        ok = ok && (int64_t)a->data.ndarray.rank == r->data.integer;
    }
    return expr_new_symbol(ok ? SYM_True : SYM_False);
}

static Expr* builtin_nd_lane_stats(Expr* res);

void ndarray_init(void) {
    symtab_add_builtin("Internal`NDLaneFallbackStats", builtin_nd_lane_stats);
    symtab_get_def("Internal`NDLaneFallbackStats")->attributes |= ATTR_PROTECTED;
    symtab_set_docstring("Internal`NDLaneFallbackStats",
        "Internal`NDLaneFallbackStats[] gives counters since startup for the\n"
        "\tevaluator's element-wise kernel map over packed / NDArray operands:\n"
        "\t\"PartialMaps\" (maps the kernel answered except for some lanes),\n"
        "\t\"DeclinedLanes\" (lanes those maps answered through the evaluator)\n"
        "\tand \"WholeFallbacks\" (maps that went element by element through the\n"
        "\tList path in full).");
    symtab_add_builtin("NDArrayQ", builtin_ndarrayq);
    symtab_get_def("NDArrayQ")->attributes |= ATTR_PROTECTED;
    symtab_set_docstring("NDArrayQ",
        "NDArrayQ[expr]\n"
        "\tgives True if expr is held in a dense machine buffer: a visible\n"
        "\tNDArray[...] object or a packed List (ToNDArray[{1., 2.}] is a List for\n"
        "\tHead, and NDArrayQ of it is True); False otherwise.");

    symtab_add_builtin("PackedArrayQ", builtin_packedarrayq);
    symtab_get_def("PackedArrayQ")->attributes |= ATTR_PROTECTED;
    symtab_set_docstring("PackedArrayQ",
        "PackedArrayQ[expr]\n"
        "\tGives True if expr is a packed array -- a List stored as a dense\n"
        "\tmachine-precision buffer -- else False. Provided under Mathematica's\n"
        "\tname; unlike NDArrayQ, a visible NDArray[...] object gives False.");

    symtab_add_builtin("NDArray", builtin_ndarray);
    symtab_get_def("NDArray")->attributes |= ATTR_PROTECTED;
    symtab_set_docstring("NDArray",
        "NDArray[nested_list]\n"
        "\tPacks a rectangular, machine-precision (Integer/Real) nested\n"
        "\tlist into a dense N-dimensional array (numpy ndarray style).\n"
        "\tVisibly distinct from List: Head, ListQ, and printing never\n"
        "\ttreat an NDArray as a List. Dimensions gives its shape,\n"
        "\tArrayDepth its rank, Length its leading-axis length. Builtins\n"
        "\tthat recognize NDArray (Dot, Plus, Times) use a fast C-level\n"
        "\tpath; results that would need a non-machine-precision entry\n"
        "\tauto-degrade to an ordinary nested List.\n"
        "NDArray[nested_list, DataType -> \"float32\"]\n"
        "\tPacks at the given element type: \"float64\" (default), \"float32\",\n"
        "\t\"complex64\", \"complex32\", or \"bool\" (a list of True/False;\n"
        "\t\"Boolean\" is accepted too). DataType[a] gives an array's type.\n"
        "\tA ragged (non-rectangular) list is rejected with an\n"
        "\tNDArray::ragged warning; an empty or non-machine-precision\n"
        "\tlist stays unevaluated.");
    /* Default option surfaced by Options[NDArray]. */
    {
        Expr* rule_args[2] = { expr_new_symbol(SYM_DataType),
                               expr_new_string("float64") };
        Expr* rule = expr_new_function(expr_new_symbol(SYM_Rule), rule_args, 2);
        Expr* opts_args[1] = { rule };
        Expr* opts = expr_new_function(expr_new_symbol(SYM_List), opts_args, 1);
        symtab_set_options("NDArray", opts);  /* takes ownership */
    }

    symtab_add_builtin("DataType", builtin_datatype);
    symtab_get_def("DataType")->attributes |= ATTR_PROTECTED;
    /* Docstring lives in info.c (centralized convention). */
}

/* ------------------------------------------------------------------ */
/* N-ary kernels over arrays                                           */
/* ------------------------------------------------------------------ */

/* The most operands an n-ary map carries (the widest registered kernel, the
 * MeijerG flat run, never reaches the evaluator in that form). */

typedef struct {
    const NDNaryKernel* k;
    size_t n;
    const void* in[NDN_MAX_ARGS];   /* NULL for a broadcast scalar */
    NDType dt[NDN_MAX_ARGS];
    double sre[NDN_MAX_ARGS], sim[NDN_MAX_ARGS];
    double* ore; double* oim;
    uint8_t* bad; int* any_bad;     /* decline mask (see "decline masks") */
} ndn_ctx;

static bool ndn_map_chunk(void* c, size_t lo, size_t hi) {
    const ndn_ctx* x = (const ndn_ctx*)c;
    double re[NDN_MAX_ARGS], im[NDN_MAX_ARGS];
    int ab = 0;
    for (size_t i = 0; i < x->n; i++) { re[i] = x->sre[i]; im[i] = x->sim[i]; }
    for (size_t j = lo; j < hi; j++) {
        for (size_t i = 0; i < x->n; i++)
            if (x->in[i]) ndt_get(x->in[i], j, x->dt[i], &re[i], &im[i]);
        if (!x->k->cplx(re, im, x->n, &x->ore[j], &x->oim[j])) {
            ND_DECLINE_LANE(x, j, ab); x->ore[j] = x->oim[j] = 0.0;
        }
    }
    ND_DECLINE_FLUSH(x, ab);
    return true;
}

static bool nd_op_map_nary_m(const NDOperand* ops, size_t n, const NDNaryKernel* k,
                             void** out_buf, NDType* out_dt, uint8_t* bad, int* any_bad) {
    if (!k || !k->cplx || (n != k->nargs && (k->nargs_alt == 0 || n != k->nargs_alt)) ||
        n > NDN_MAX_ARGS) return false;
    ndn_ctx x;
    memset(&x, 0, sizeof x);
    x.k = k; x.n = n;
    x.bad = bad; x.any_bad = any_bad;
    const NDOperand* first = NULL;
    bool any_cplx = false;
    for (size_t i = 0; i < n; i++) {
        const NDOperand* a = &ops[i];
        if (a->data) {
            NDType dt = a->dt;
            /* Only the machine float buffers: an int64 one holds exact values
             * the List path keeps exact, and a float32 one would widen. */
            if (dt != NDT_FLOAT64 && dt != NDT_COMPLEX64) return false;
            if (!first) first = a;
            else if (first->sz != a->sz) return false;
            x.in[i] = a->data;
            x.dt[i] = dt;
            if (dt == NDT_COMPLEX64) any_cplx = true;
        } else {
            bool c;
            if (!a->scalar || !scalar_value(a->scalar, &x.sre[i], &x.sim[i], &c)) return false;
            if (c) any_cplx = true;
        }
    }
    if (!first) return false;
    size_t sz = first->sz;
    x.ore = (double*)malloc(sizeof(double) * (sz ? sz : 1));
    x.oim = (double*)malloc(sizeof(double) * (sz ? sz : 1));
    if (!x.ore || !x.oim || !nd_parallel_for_grain_stop(sz, k->grain ? k->grain : NDARRAY_THREAD_THRESHOLD, ndn_map_chunk, &x)) {
        free(x.ore); free(x.oim);
        return false;  /* an element the kernel declines: the List path answers */
    }
    bool any_imag = any_cplx;
    for (size_t j = 0; j < sz && !any_imag; j++) if (x.oim[j] != 0.0) any_imag = true;
    if (!any_imag) {
        free(x.oim);
        *out_buf = x.ore; *out_dt = NDT_FLOAT64;
        return true;
    }
    double* out = (double*)malloc(sizeof(double) * 2 * (sz ? sz : 1));
    if (!out) { free(x.ore); free(x.oim); return false; }
    for (size_t j = 0; j < sz; j++) { out[2 * j] = x.ore[j]; out[2 * j + 1] = x.oim[j]; }
    free(x.ore); free(x.oim);
    *out_buf = out; *out_dt = NDT_COMPLEX64;
    return true;
}

bool nd_op_map_nary(const NDOperand* ops, size_t n, const NDNaryKernel* k,
                    void** out_buf, NDType* out_dt) {
    return nd_op_map_nary_m(ops, n, k, out_buf, out_dt, NULL, NULL);
}

Expr* ndarray_map_nary(Expr* const* args, size_t n, const NDNaryKernel* k) {
    if (!k || n > NDN_MAX_ARGS) return NULL;
    NDOperand ops[NDN_MAX_ARGS];
    const Expr* first = NULL;
    const Expr* psrc = NULL;
    for (size_t i = 0; i < n; i++) {
        const Expr* a = args[i];
        ops[i] = nd_operand_of(a);
        if (is_ndarray(a)) {
            if (!first) first = a;
            else if (!same_shape(first, a)) return NULL;
            if (!psrc || (is_packed_list(psrc) && !is_packed_list(a))) psrc = a;
        }
    }
    if (!first) return NULL;
    void* out; NDType dto;
    if (!nd_op_map_nary(ops, n, k, &out, &dto)) return NULL;
    return expr_new_ndarray_like(psrc, first->data.ndarray.rank, first->data.ndarray.dims, out, dto);
}

/* ------------------------------------------------------------------ */
/* The evaluator's kernel map, with per-lane fallback                  */
/* ------------------------------------------------------------------ */

/* f[...] at flat lane j: each array operand replaced by its element j, boxed
 * exactly as ndarray_to_nested_list boxes it (so the call is the one the List
 * path's Listable threading would make), every other operand copied. */
static Expr* nd_lane_call(const Expr* call, size_t j) {
    size_t n = call->data.function.arg_count;
    Expr* a[NDN_MAX_ARGS];
    for (size_t i = 0; i < n; i++) {
        const Expr* x = call->data.function.args[i];
        a[i] = is_ndarray(x) ? ndarray_buffer_element_to_expr(x->data.ndarray.data, j, x->data.ndarray.dtype)
                             : expr_copy((Expr*)x);
    }
    return expr_new_function(expr_copy(call->data.function.head), a, n);
}

/* 1: a finite machine Real; 2: Complex[Real, Real] with finite parts; 0: any
 * other value (an MPFR number, an exact number, DirectedInfinity, an
 * unevaluated call, ...). Conservative by design: a 0 routes the whole result
 * through the exact List-path assembly below, which is always faithful. */
static int nd_machine_number(const Expr* e, double* re, double* im) {
    if (!e) return 0;
    if (e->type == EXPR_REAL) {
        if (!isfinite(e->data.real)) return 0;
        *re = e->data.real; *im = 0.0;
        return 1;
    }
    if (head_is(e, SYM_Complex) && e->data.function.arg_count == 2 &&
        e->data.function.args[0]->type == EXPR_REAL && e->data.function.args[1]->type == EXPR_REAL &&
        isfinite(e->data.function.args[0]->data.real) && isfinite(e->data.function.args[1]->data.real)) {
        *re = e->data.function.args[0]->data.real; *im = e->data.function.args[1]->data.real;
        return 2;
    }
    return 0;
}

/* Rebuild the nested List of `flat` (row-major, consumed) over `dims`. */
static Expr* nd_nest_exprs(const int64_t* dims, int rank, int level, Expr** flat, size_t* idx) {
    if (level == rank) return flat[(*idx)++];
    int64_t len = dims[level];
    Expr** args = malloc(sizeof(Expr*) * (size_t)(len > 0 ? len : 1));
    for (int64_t i = 0; i < len; i++) args[i] = nd_nest_exprs(dims, rank, level + 1, flat, idx);
    Expr* r = expr_new_function(expr_new_symbol(SYM_List), args, (size_t)len);
    free(args);
    return r;
}

/* Diagnostic counters, read by NDArray`LaneFallbackStats[] (see below). */
static uint64_t g_nd_lane_partial_maps;    /* maps completed lane by lane      */
static uint64_t g_nd_lane_declined;        /* lanes answered by the evaluator  */
static uint64_t g_nd_lane_whole_fallbacks; /* maps that took the whole-List path */

/* The kernel answered every lane except those marked in `bad`: answer just
 * those through the evaluator, on this (the calling) thread, in ascending lane
 * order -- the order in which the List path's threading evaluates them, so
 * messages are emitted once per lane, in the same order, and Quiet / Check see
 * the same stream. Takes ownership of `out` and `bad`. `shape` supplies the
 * rank and dims, `psrc` the presentation; `cplx_in` says an operand was
 * complex.
 *
 * REPRESENTATION. Each lane's value has a head: a kernel lane is a Real when
 * the buffer is real, a Complex when the buffer is complex and an operand was,
 * and, for a real-input map that escaped to a complex buffer (Log, Sqrt,
 * ArcSin on some negative lane), a Real exactly when its imaginary part is 0
 * -- the element the scalar path returns for that lane. A declined lane's head
 * is whatever the evaluator returned. If every lane is a machine Real, or
 * every lane a machine Complex, the buffer is kept (in the no-decline
 * answer's presentation): unpacking it gives the same elements, head for head.
 * Otherwise -- a Real beside a Complex, or any non-machine value -- packing
 * would change an element (a Real would come back as Complex[x, 0.]), so the
 * answer is the plain List the List path builds, with the same elements. */
static Expr* nd_finish_declined(const Expr* call, const Expr* shape, const Expr* psrc,
                                void* out, NDType dto, uint8_t* bad, size_t sz, bool cplx_in) {
    size_t ndecl = 0;
    for (size_t j = 0; j < sz; j++) ndecl += bad[j];
    if (ndecl == sz) {
        /* Every lane declined: nothing of the kernel's is worth keeping, and
         * the whole-List path is exactly the old behaviour. */
        free(out); free(bad);
        g_nd_lane_whole_fallbacks++;
        return ndarray_delist_and_reeval(call);
    }
    size_t* lanes = malloc(sizeof(size_t) * ndecl);
    Expr** rv = malloc(sizeof(Expr*) * ndecl);
    int* kinds = malloc(sizeof(int) * ndecl);
    double* vre = malloc(sizeof(double) * ndecl);
    double* vim = malloc(sizeof(double) * ndecl);
    if (!lanes || !rv || !kinds || !vre || !vim) {
        free(lanes); free(rv); free(kinds); free(vre); free(vim); free(out); free(bad);
        g_nd_lane_whole_fallbacks++;
        return ndarray_delist_and_reeval(call);
    }
    for (size_t j = 0, t = 0; j < sz; j++) if (bad[j]) lanes[t++] = j;
    free(bad);

    /* The declined lanes, through the evaluator, in lane order. */
    bool any_other = false, d_real = false, d_cplx = false;
    for (size_t t = 0; t < ndecl; t++) {
        Expr* r = eval_and_free(nd_lane_call(call, lanes[t]));
        if (eval_is_inflight_unwind(r)) {
            /* An Abort / TimeConstrained trip / Throw: the List path's
             * argument loop passes it straight up. So do we, having released
             * everything built so far. */
            for (size_t u = 0; u < t; u++) expr_free(rv[u]);
            free(lanes); free(rv); free(kinds); free(vre); free(vim); free(out);
            return r;
        }
        rv[t] = r;
        kinds[t] = nd_machine_number(r, &vre[t], &vim[t]);
        if (kinds[t] == 0) any_other = true;
        else if (kinds[t] == 1) d_real = true;
        else d_cplx = true;
    }
    g_nd_lane_partial_maps++;
    g_nd_lane_declined += ndecl;

    /* The kernel lanes' heads (see REPRESENTATION). `k_mixed` is a real-input
     * map whose complex buffer holds both real and non-real kernel lanes. */
    bool dto_c = ndt_is_complex(dto);
    bool k_real = false, k_cplx = false;
    if (!dto_c) k_real = true;
    else if (cplx_in) k_cplx = true;
    else {
        size_t t = 0;
        for (size_t j = 0; j < sz && !(k_real && k_cplx); j++) {
            if (t < ndecl && lanes[t] == j) { t++; continue; }
            double re, im;
            ndt_get(out, j, dto, &re, &im);
            if (im == 0.0) k_real = true; else k_cplx = true;
        }
    }

    int rank = shape->data.ndarray.rank;
    const int64_t* dims = shape->data.ndarray.dims;
    Expr* result;
    bool all_real = !any_other && !k_cplx && !d_cplx;
    bool all_cplx = !any_other && !k_real && !d_real;
    if (all_real || all_cplx) {
        NDType dfin = all_real ? NDT_FLOAT64 : NDT_COMPLEX64;
        void* buf = out;
        if (dfin != dto) {
            /* Defensive: a real buffer always meets all_real and a complex
             * one all_cplx (a real-input map whose kernel lanes are all real
             * was narrowed before it got here), but convert if not. */
            buf = malloc(ndt_elem_size(dfin) * sz);
            if (buf) for (size_t j = 0; j < sz; j++) {
                double re, im;
                ndt_get(out, j, dto, &re, &im);
                ndt_set(buf, j, dfin, re, im);
            }
            free(out);
            if (!buf) {
                for (size_t u = 0; u < ndecl; u++) expr_free(rv[u]);
                free(lanes); free(rv); free(kinds); free(vre); free(vim);
                g_nd_lane_whole_fallbacks++;
                return ndarray_delist_and_reeval(call);
            }
        }
        for (size_t t = 0; t < ndecl; t++) ndt_set(buf, lanes[t], dfin, vre[t], vim[t]);
        result = expr_new_ndarray_like(psrc, rank, dims, buf, dfin);
        for (size_t u = 0; u < ndecl; u++) expr_free(rv[u]);
    } else {
        Expr** flat = malloc(sizeof(Expr*) * sz);
        for (size_t j = 0, t = 0; j < sz; j++) {
            if (t < ndecl && lanes[t] == j) { flat[j] = rv[t++]; continue; }
            double re, im;
            ndt_get(out, j, dto, &re, &im);
            if (!dto_c || (!cplx_in && im == 0.0)) flat[j] = expr_new_real(re);
            else {
                Expr* ca[2] = { expr_new_real(re), expr_new_real(im) };
                flat[j] = expr_new_function(expr_new_symbol(SYM_Complex), ca, 2);
            }
        }
        free(out);
        size_t idx = 0;
        result = nd_nest_exprs(dims, rank, 0, flat, &idx);
        free(flat);
    }
    free(lanes); free(rv); free(kinds); free(vre); free(vim);
    return result;
}

Expr* ndarray_map_kernel_call(const Expr* call, NDMapKind kind, const void* kern) {
    if (!call || call->type != EXPR_FUNCTION || !kern) return NULL;
    size_t n = call->data.function.arg_count;
    Expr* const* args = call->data.function.args;
    if (n < 1 || n > NDN_MAX_ARGS) return ndarray_delist_and_reeval(call);

    /* Shapes and presentation, exactly as ndarray_map_unary / _binary /
     * _binary2 / _nary decide them; anything they refuse delists as before. */
    const Expr* first = NULL;
    const Expr* psrc = NULL;
    NDOperand ops[NDN_MAX_ARGS];
    bool maskable = true;
    for (size_t i = 0; i < n; i++) {
        const Expr* a = args[i];
        ops[i] = nd_operand_of(a);
        if (!is_ndarray(a)) continue;
        if (!first) first = a;
        else if (!same_shape(first, a)) return ndarray_delist_and_reeval(call);
        /* Lane-by-lane completion only over the machine double buffers: a
         * float32 / complex32 buffer's List path widens, and an int64 or bool
         * one never reaches a kernel lane anyway. */
        NDType dt = a->data.ndarray.dtype;
        if (dt != NDT_FLOAT64 && dt != NDT_COMPLEX64) maskable = false;
    }
    if (!first) return NULL;
    if (kind == ND_MAPK_UNARY) {
        if (n != 1) return NULL;
        psrc = first;
    } else if (kind == ND_MAPK_BINARY) {
        if (n != 2) return NULL;
        psrc = (is_ndarray(args[0]) && is_ndarray(args[1])) ? nd_present_src2(args[0], args[1]) : first;
    } else {
        for (size_t i = 0; i < n; i++)
            if (is_ndarray(args[i]) && (!psrc || (is_packed_list(psrc) && !is_packed_list(args[i]))))
                psrc = args[i];
    }

    size_t sz = ndarray_size(first);
    uint8_t* bad = (maskable && sz > 0) ? (uint8_t*)calloc(sz, 1) : NULL;
    int any_bad = 0;
    void* out = NULL; NDType dto = NDT_FLOAT64;
    bool ok;
    (void)nd_parallel_stop_take();       /* a stale flag is not this map's */
    if (kind == ND_MAPK_UNARY)
        ok = nd_op_map_unary_m(&ops[0], (const NDUnaryKernel*)kern, &out, &dto, bad, &any_bad);
    else if (kind == ND_MAPK_BINARY)
        ok = (ops[0].data && ops[1].data)
           ? nd_op_map_binary2(&ops[0], &ops[1], (const NDBinaryKernel*)kern, &out, &dto, bad, &any_bad)
           : nd_op_map_binary_scalar(&ops[0], &ops[1], (const NDBinaryKernel*)kern, &out, &dto, bad, &any_bad);
    else
        ok = nd_op_map_nary_m(ops, n, (const NDNaryKernel*)kern, &out, &dto, bad, &any_bad);

    if (nd_parallel_stop_take()) {
        /* Stopped at a deadline (see nd_parallel_for_stop): every buffer is
         * freed, nothing is boxed, the call answers the abort. */
        if (ok) free(out);
        free(bad);
        return nd_stop_result();
    }
    if (!ok) {
        free(bad);
        g_nd_lane_whole_fallbacks++;
        return ndarray_delist_and_reeval(call);
    }
    if (!any_bad) {
        free(bad);
        return expr_new_ndarray_like(psrc, first->data.ndarray.rank, first->data.ndarray.dims, out, dto);
    }
    bool cplx_in = false;
    for (size_t i = 0; i < n && !cplx_in; i++) {
        if (ops[i].data) cplx_in = ndt_is_complex(ops[i].dt);
        else { double re, im; bool c = false; if (scalar_value(args[i], &re, &im, &c)) cplx_in = c; }
    }
    return nd_finish_declined(call, first, psrc, out, dto, bad, sz, cplx_in);
}

/* Internal`NDLaneFallbackStats[] -- the counters above, since startup. A
 * speed-independent witness that only the declined lanes of a map went the
 * slow way (tests/test_nd_lane_fallback.c). */
static Expr* nd_stat_rule(const char* k, uint64_t v) {
    Expr* a[2] = { expr_new_string(k), expr_new_integer((int64_t)v) };
    return expr_new_function(expr_new_symbol(SYM_Rule), a, 2);
}
static Expr* builtin_nd_lane_stats(Expr* res) {
    if (res->data.function.arg_count != 0) return NULL;
    Expr* r[3] = {
        nd_stat_rule("PartialMaps", g_nd_lane_partial_maps),
        nd_stat_rule("DeclinedLanes", g_nd_lane_declined),
        nd_stat_rule("WholeFallbacks", g_nd_lane_whole_fallbacks),
    };
    return expr_new_function(expr_new_symbol(SYM_List), r, 3);
}
