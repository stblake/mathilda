#ifndef MATHILDA_NDARRAY_H
#define MATHILDA_NDARRAY_H

/* ---------------------------------------------------------------------------
 * NDArray — a first-class, visibly-distinct dense machine-precision ndarray.
 *
 * Modelled on numpy's ndarray: an N-dimensional (rank 1..NDARRAY_MAX_RANK),
 * rectangular, C-order (row-major) dense array of machine-precision values.
 * Unlike Mathematica's packed arrays, which are an invisible internal
 * optimization a list may or may not have, `NDArray[...]` is always what it
 * says it is: `Head[NDArray[{{1,2},{3,4}}]]` is `NDArray`, never `List`, and
 * `ArrayQ`/`ListQ` never disagree with each other about which one a value is.
 * It is a real `EXPR_NDARRAY` node (see expr.h's `NDArrayData`), storing a
 * flat row-major `double*` buffer plus rank/dims directly in the `Expr` —
 * not a nested `List[List[...]]` tree — so builtins that recognize it can
 * operate on the buffer directly instead of paying the flatten/rebuild cost
 * every List-based tensor operation pays today (see src/linalg/dot.c).
 *
 * numpy correspondence: `Dimensions` is `shape`, `ArrayDepth` is `ndim`,
 * `Length` is `len` (= shape[0]). Rank is unbounded up to NDARRAY_MAX_RANK.
 *
 * Machine precision only. Any operation that would need to store a
 * non-double entry (a symbol, an exact/rational number, a BigInt, an MPFR
 * value) degrades to an ordinary nested List instead of forcing a lossy
 * conversion — see ndarray_from_nested_list.
 * -------------------------------------------------------------------------- */

#include "expr.h"
#include <stdbool.h>
#include <stddef.h>
#include <stdint.h>

/* Maximum supported rank (number of axes). */
#define NDARRAY_MAX_RANK 64

/* ---------------------------------------------------------------------------
 * dtype helpers. `NDType` itself lives in expr.h (NDArrayData needs it, and
 * expr.h cannot include ndarray.h). These operate on it. Complex dtypes store
 * elements as interleaved (re, im) pairs; the ndt_get/ndt_set pair is the
 * single choke point that widens/narrows between the stored representation and
 * a machine-precision (double re, double im) pair, so every generic consumer
 * (packing, arithmetic, sort, precision, predicates) stays dtype-agnostic.
 * -------------------------------------------------------------------------- */

/* Bytes per element: 8 (float64), 4 (float32), 16 (complex64), 8 (complex32). */
size_t ndt_elem_size(NDType dt);
/* 1 for real dtypes, 2 for complex. */
int ndt_components(NDType dt);
/* True for NDT_COMPLEX64 / NDT_COMPLEX32. */
bool ndt_is_complex(NDType dt);
/* Bytes per scalar component: 8 (float64/complex64) or 4 (float32/complex32). */
size_t ndt_comp_size(NDType dt);
/* Read element k of `buf` (dtype dt) as a (re, im) pair; *im is 0 for reals. */
void ndt_get(const void* buf, size_t k, NDType dt, double* re, double* im);
/* Write (re, im) into element k of `buf` (dtype dt), narrowing to the stored
 * component type; im is ignored for real dtypes. */
void ndt_set(void* buf, size_t k, NDType dt, double re, double im);
/* int64 audit tripwire -- see the comment at the definition in ndarray.c.
 * Called from the NDT_INT64 arm of ndt_get/ndt_set, i.e. exactly where a
 * value that must stay exact is being routed through `double`. A stable
 * breakpoint target: `break nd_int64_lossy_hit`. MATHILDA_PACK_DIAG=1 warns,
 * =abort aborts. `nd_int64_lossy_count` is the running total. */
void nd_int64_lossy_hit(const char* what);
extern unsigned long nd_int64_lossy_count;

/* EXACT int64 element access. The pair above routes through `double` and is
 * therefore exact only to 2^53, so every read or write of an NDT_INT64 buffer
 * that must be faithful goes through these two instead. */
int64_t ndt_get_i(const void* buf, size_t k, NDType dt);
void    ndt_set_i(void* buf, size_t k, NDType dt, int64_t v);
/* Map an option string ("float64"/"float32"/"complex64"/"complex32") to a
 * dtype. Returns true and sets *out on success; false on an unknown name. */
bool ndt_from_string(const char* s, NDType* out);
/* Canonical option-string name for a dtype (never NULL). */
const char* ndt_to_string(NDType dt);
/* Result dtype of a binary op on operands of dtypes a and b. Promotion lattice:
 * complex dominates real, 64-bit component dominates 32-bit. */
NDType ndt_promote(NDType a, NDType b);
/* Move a dtype onto the complex axis preserving component width (float32 ->
 * complex32, float64 -> complex64). */
NDType ndt_as_complex(NDType dt);
/* Build the Expr leaf for element k of a raw `dt` buffer: an exact Integer for
 * NDT_INT64 (read through ndt_get_i, since ndt_get is exact only to 2^53),
 * expr_new_real for real dtypes, Complex[re, im] for complex dtypes. Caller owns
 * the result.
 *
 * This is the ONE place that decides what head an element materialises as. Every
 * unpack path routes through it -- ndarray_element_to_expr, rebuild_level,
 * ndarray_part's two scalar leaves, ndarray_dot2's rank-0 result -- so none of
 * them can drift from the others (an Integer silently becoming a Real is the
 * exact bug class this centralisation exists to prevent). */
Expr* ndarray_buffer_element_to_expr(const void* buf, size_t k, NDType dt);

/* Build the Expr leaf for element k of NDArray `a`. Thin wrapper over
 * ndarray_buffer_element_to_expr with `a`'s buffer and dtype. */
Expr* ndarray_element_to_expr(const Expr* a, size_t k);

/* True when `e` is an EXPR_NDARRAY node -- EITHER surface, a visible
 * `NDArray[...]` or a packed List. Every existing fast path wants this, because
 * a fast path cares about the buffer, not how the value prints. */
bool is_ndarray(const Expr* e);

/* True when `e` is an EXPR_NDARRAY presenting as a packed List (present_as ==
 * NDA_HEAD_LIST): a value the user sees as an ordinary List. This is the
 * predicate for the handful of places that must tell the two surfaces apart --
 * Head, AtomQ, ListQ, printing, and the Part-assignment exactness rule. */
bool is_packed_list(const Expr* e);

/* Which of two array operands decides a binary result's presentation.
 *
 * A VISIBLE NDArray[...] dominates a packed List: if the user wrote NDArray on
 * either side of a Dot or a Plus they asked for an NDArray, and they get one
 * back. Two packed Lists give a packed List; two visible arrays give a visible
 * array. Either argument may be NULL or a non-array scalar (a broadcast
 * operand contributes nothing). Returns NULL when neither is an array, which
 * expr_new_ndarray_like treats as "raw". */
const Expr* nd_present_src2(const Expr* a, const Expr* b);

/* Total element count (product of dims). */
size_t ndarray_size(const Expr* a);

/* One operand of a machine element-wise engine, independent of the container
 * that holds it: `sz` elements of dtype `dt` at `data`, or -- data == NULL --
 * the broadcast scalar `scalar`. The engines below read nothing else, so an
 * NDArray (nd_operand_of) and a LinkedList's typed chunks (src/linkedlist_ops.c)
 * reach the same category decisions, lane checks and loops, and agree to the
 * bit. Every nd_op_* returns true with a malloc'd buffer of the result (the
 * operands' length, dtype *out_dt) that the caller owns, or false to decline:
 * the caller's element-by-element path then answers, as an NDArray's List
 * path does. Rank and presentation are the caller's (the NDArray wrappers
 * ndarray_map_unary, ndarray_elementwise, ... reattach them). */
typedef struct {
    const void* data;      /* NULL: a broadcast scalar                      */
    NDType      dt;
    size_t      sz;
    const Expr* scalar;    /* the scalar operand (borrowed), when data is NULL */
} NDOperand;

static inline NDOperand nd_operand_of(const Expr* e) {
    NDOperand o;
    o.data = NULL; o.dt = NDT_FLOAT64; o.sz = 0; o.scalar = NULL;
    if (is_ndarray(e)) {
        o.data = e->data.ndarray.data;
        o.dt = e->data.ndarray.dtype;
        o.sz = ndarray_size(e);
    } else {
        o.scalar = e;
    }
    return o;
}


/* Probe a nested List for machine-precision-packable shape: rejects jagged
 * lists and any leaf that isn't EXPR_INTEGER/EXPR_REAL. On success returns
 * a newly built NDArray[...] (caller owns it); on failure (jagged, empty,
 * non-machine-precision leaf, or not a List at all) returns NULL and the
 * caller keeps the original list unevaluated. `dtype` selects the packed
 * element type; for real dtypes leaves must be Integer/Real, for complex dtypes
 * Integer/Real/Complex are all accepted. */
Expr* ndarray_from_nested_list(const Expr* list, NDType dtype);

/* ndarray_from_nested_list, but inheriting `src`'s presentation (visible
 * NDArray[...] vs packed List). Use this for a REPACK: whenever the List being
 * packed came from materialising an existing array, because a builtin took the
 * materialise-reuse-repack detour. Packing it raw instead turns a packed list
 * into a visible NDArray at the first such builtin -- which is a user-visible
 * wrong answer with no crash to find it by. `src` may be NULL (treated as raw).
 *
 * Same relationship as expr_new_ndarray_like to expr_new_ndarray_raw. */
Expr* ndarray_from_nested_list_like(const Expr* src, const Expr* list, NDType dtype);

/* Inverse of ndarray_from_nested_list: rebuilds the equivalent nested
 * List[...] tree from an NDArray's flat buffer. Caller owns the result. */
Expr* ndarray_to_nested_list(const Expr* a);

/* One-level unpack: `List[a[[1]], a[[2]], ..., a[[dims[0]]]]`. Unlike
 * ndarray_to_nested_list, which fully materialises to a nested List of boxed
 * scalars, this keeps each top-level slice PACKED: a rank-1 source yields exact
 * scalar leaves (Integer / Real / Complex / True|False), a rank>=2 source
 * yields packed sub-arrays inheriting `a`'s presentation. This is what lets
 * list destructuring ({x, y} = <rank-2 buffer>) bind packed vectors instead of
 * exploding a buffer into one Expr per element. Returns NULL if `a` is not an
 * ndarray or on allocation failure. Caller owns the result. */
Expr* ndarray_unpack_top_level(const Expr* a);

/* Native Part[a, i1, ..., iN] over a leading run of plain-integer subscripts,
 * operating directly on the flat buffer (no full materialization). N == rank
 * yields a scalar leaf (Real or Complex[re,im]); N < rank yields a contiguous
 * rank-(rank-N) sub-NDArray. Subscripts are 1-based, negatives count from the
 * end. A non-integer subscript (Span/All/List/...) sets *degrade true and
 * returns NULL, so the caller can fall back to ndarray_delist_and_reeval; an
 * out-of-range subscript or too many subscripts returns NULL with *degrade
 * false (leave the Part unevaluated). Caller owns any returned Expr. */
Expr* ndarray_part(const Expr* a, Expr** indices, size_t nindices, bool* degrade);

/* Part[a, i1, ..., iN] = rhs, written straight into `a`'s buffer. The positions
 * come from the same per-axis selector ndarray_part gathers through, so the
 * full spec vocabulary (Integer / negative / All / Span / List of positions /
 * implicit trailing axes) names the same elements for a write as for a read.
 * `rhs` is one number broadcast to every selected position, or an NDArray with
 * a matching element count. Returns false — having written NOTHING — for an
 * unsupported spec, an out-of-range subscript, a count mismatch, or a complex
 * value into a real buffer.
 *
 * IN PLACE: only sound for an array the caller owns outright. Compiled bytecode
 * is the intended caller and checks that at emit time; the interpreter's Part
 * assignment is value semantics and rebuilds the array instead. */
bool ndarray_part_set(Expr* a, Expr* const* indices, size_t nindices,
                      const Expr* rhs);

/* NDArray[nested_list] constructor builtin: packs `res`'s sole argument, or
 * returns NULL (leave unevaluated) if it can't be packed. */
Expr* builtin_ndarray(Expr* res);

/* NDArrayQ[expr] builtin: True iff expr is an NDArray value, else False. */
Expr* builtin_ndarrayq(Expr* res);

/* PackedArrayQ[expr] builtin: True iff expr is a packed List (present_as ==
 * NDA_HEAD_LIST), else False. Unlike NDArrayQ, a visible NDArray[...] gives
 * False -- Mathematica's Developer`PackedArrayQ semantics. */
Expr* builtin_packedarrayq(Expr* res);

/* DataType[ndarray] builtin: the dtype option string ("float64" etc.) of an
 * NDArray; returns NULL (stays symbolic) for any non-NDArray argument. */
Expr* builtin_datatype(Expr* res);

/* Fast C-level Dot for two NDArray operands of rank 1 or 2: contracts the
 * trailing axis of `a` with the leading axis of `b` using raw double loops
 * (no symbolic Times/Plus). Returns a new EXPR_NDARRAY (rank 1 or 2), or a
 * bare EXPR_REAL for a vector.vector contraction (rank 0). Returns NULL if
 * either rank is > 2 (caller should fall back to the generic tensor path);
 * sets *shape_error and returns NULL if the contracted dimensions disagree. */
Expr* ndarray_dot2(const Expr* a, const Expr* b, bool* shape_error);
/* ndarray_dot2's kernel over raw row-major buffers (rank 1 or 2 each): a new
 * buffer of the Ra x Sb result in *dtc_out, or NULL (a shape mismatch sets
 * *shape_error; an int64 overflow or a bool operand declines). The packed
 * path and the LinkedList arm of Dot share it. */
void* nd_dot2_buf(const void* pa, NDType dta, int rankA, const int64_t* dimsA,
                  const void* pb, NDType dtb, int rankB, const int64_t* dimsB,
                  NDType* dtc_out, bool* shape_error);

/* The int64 x int64 contraction as BLAS on exact doubles, for operands whose
 * every partial sum the caller has bounded well inside 2^53 (src/linalg/dot.c;
 * false without USE_LAPACK or on allocation failure, and nd_dot2_buf then
 * runs its integer loop). Writes the Ra x Sb result into `out` as int64. */
bool nd_dot_i64_via_f64(const int64_t* A, int rankA, const int64_t* dimsA,
                        const int64_t* B, int rankB, const int64_t* dimsB,
                        int64_t* out);

/* Fast C-level elementwise Plus (is_plus=true) or Times (is_plus=false) over
 * n NDArray operands: loops over the flat double buffers directly, no
 * symbolic Times/Plus per element. Returns a new EXPR_NDARRAY with the same
 * shape, or NULL if any operand isn't EXPR_NDARRAY or the shapes disagree
 * (caller falls back to the generic symbolic path, which treats mismatched
 * NDArray operands as opaque non-numeric terms). Broadcasting (numpy-style
 * shape compatibility) is intentionally not yet handled here.
 *
 * `degenerate` (nullable) is set when the decline is because a value lies
 * outside the machine range -- a result lane that overflowed or underflowed,
 * or a scalar a double cannot hold (10^400). The caller then delists
 * (ndarray_delist_and_reeval): the element path keeps such a value at machine
 * precision in MPFR (docs/design/numeric_tower_review.md, C3). */
Expr* ndarray_elementwise(Expr** args, size_t n, bool is_plus, bool* degenerate);

/* Elementwise machine division num / den with ONE rounding per element (a
 * float64/int64 buffer or a machine-real scalar on each side, at least one
 * buffer). NULL: not this case, or (*degenerate set) a lane that is not a
 * machine number -- the caller delists. See ndarray.c. */
Expr* ndarray_divide(const Expr* num, const Expr* den, bool* degenerate);

/* Fast C-level elementwise Power over two same-shape NDArray operands (a^b,
 * element by element). Promotes the result dtype to complex when either operand
 * is complex or a real base with a non-integer exponent leaves the real axis
 * (e.g. (-1.0)^0.5). Returns NULL if either operand isn't an NDArray or the
 * shapes disagree. */
Expr* ndarray_elementwise_power(const Expr* a, const Expr* b);

/* Fast C-level NDArray raised to a scalar exponent (er + ei*I): the common
 * A^2 / A^0.5 case. Same complex-promotion rule as ndarray_elementwise_power.
 * Returns NULL if `a` isn't an NDArray. */
Expr* ndarray_scalar_power(const Expr* a, double er, double ei);

/* Fast C-level scalar base (br + bi*I) raised to an NDArray exponent, elementwise
 * (numpy `2 ** arr`). Promotes to complex on a complex base/exponent or a
 * negative real base with a non-integer exponent. NULL if `exp_arr` isn't an
 * NDArray. */
Expr* ndarray_base_scalar_power(double br, double bi, const Expr* exp_arr);

/* ---------------------------------------------------------------------------
 * Element-wise scalar-function acceleration.
 *
 * Every elementary/special function is Listable, but Listable threading only
 * sees List-headed args, not NDArrays. These descriptors let a function head
 * register a machine-precision scalar kernel that the evaluator maps directly
 * over an NDArray's flat buffer (no per-element Expr / evaluator round-trip),
 * exactly as Plus/Times/Power do. A kernel writes its result through the
 * (double re, double im) choke point, so one kernel serves all four dtypes.
 * A kernel returns false for an element it cannot compute at machine precision
 * (non-finite / pole); the caller then degrades to the faithful List path.
 * -------------------------------------------------------------------------- */

/* Unary kernel: f[array]. `cplx` is always valid. `real` is an optional faster
 * path used only when the input dtype is real AND `real_closed` is true (a real
 * input is guaranteed a real output); NULL means "use cplx and take the real
 * part". When `real_closed` is false (Sqrt/Log/ArcSin/... which can leave the
 * real axis on real input) the engine computes via `cplx` and promotes the
 * result dtype to complex iff any element came out non-real. An escaping kernel
 * MAY still set `real`, provided it declines exactly where the value leaves
 * the real axis (Log2 and Log10 decline x <= 0): a float64 buffer then tries
 * `real` over the whole buffer first and keeps that result if no element
 * declined -- bit-identical, since `cplx` uses the same formula on the
 * positive axis, and 2.5x faster than computing every element complex and
 * narrowing back. */
typedef struct {
    bool (*cplx)(double ire, double iim, double* ore, double* oim);
    bool (*real)(double in, double* out);
    bool real_closed;
    /* Projection functions (Abs/Re/Im/Arg): the result is always real even for
     * complex input. The engine writes a real-dtype array, taking `ore` from
     * `cplx` as the value (`oim` ignored). Overrides real_closed. */
    bool to_real;

    /* ---------------------------------------------------------------- *
     *  NARROWING: real in, EXACT INTEGER out.
     * ---------------------------------------------------------------- *
     * Floor, Ceiling, Round, IntegerPart, Sign and UnitStep all answer with an
     * exact Integer -- Floor[{0.25, 0.5, 1.0}] is {0, 0, 1}, not {0., 0., 1.}.
     * The two categories above cannot express that: real_closed keeps the input
     * dtype and would write 1.0 where the List gives the exact 1, and to_real
     * likewise. That is why all six sat on pack.c's NOT_AWARE list, materialising
     * rather than computing -- and why UnitStep, which has no other sensible
     * category at all, had no kernel whatsoever and cost ~500 ns/element.
     *
     * When `to_int` is set the engine writes an NDT_INT64 array:
     *   to_int_r   from a real element; false = not representable as an exact
     *              int64 (non-finite, or beyond the range), which ABANDONS the
     *              whole array so the List path answers with a bignum.
     *   to_int_i   from an exact int64 element; NULL declines, leaving int64
     *              input to materialise as before.
     *
     * These are additive: `cplx`, `real` and `real_closed` keep whatever they
     * already said, so the Compile VM and every other kernel consumer are
     * unaffected -- only ndarray_map_unary prefers this path. */
    bool (*to_int_r)(double x, int64_t* out);
    bool (*to_int_i)(int64_t x, int64_t* out);
    bool to_int;

    /* Optional WHOLE-BUFFER twin of `to_int_i` -- the unary counterpart of
     * NDBinaryKernel.whole_i (see there). EulerPhi and MoebiusMu over
     * Range[10^7] want one smallest-prime-factor sieve, not 10^7 trial
     * divisions. Fills out[0..sz) and returns true, or declines (false) and
     * the per-element `to_int_i` loop runs as before; its answers must be
     * bit-identical to `to_int_i`'s. NULL means "no such arm". */
    bool (*whole_i)(const int64_t* in, size_t sz, int64_t* out);
} NDUnaryKernel;


/* True (and reset) when the last buffer Power declined because a lane left the
 * machine range; the caller then delists (numeric-tower review S4). */
bool ndarray_take_degenerate(void);

/* Binary scalar-index kernel: f[scalar, array] or f[array, scalar] — one
 * operand is an NDArray, the other a broadcast numeric scalar (BesselJ[n, arr],
 * Log[b, arr], ArcTan[arr, y], ...). `real_closed` as above.
 *
 * Initialise one with C99 DESIGNATED initialisers naming only the fields that
 * differ from zero -- `{ .cplx = f, .real_closed = true }` -- never positionally:
 * every optional field below defaults to NULL/false, so a field added later
 * (as `whole_ii` and `a0_exact_int` were) changes no existing kernel and does
 * not trip -Wmissing-field-initializers in the ~60 that predate it. */
typedef struct {
    bool (*cplx)(double are, double aim, double bre, double bim,
                 double* ore, double* oim);
    bool real_closed;

    /* ---------------------------------------------------------------- *
     *  EXACT INTEGER arms, the binary twin of NDUnaryKernel's `to_int`.
     * ---------------------------------------------------------------- *
     * Five heads need this and they need different halves of it:
     *
     *   Mod       exactness FOLLOWS the argument. Mod[{1,2,3}, 2] is the exact
     *             {1, 0, 1}; Mod[{1.,2.,3.}, 2.] is {1., 0., 1.}. So Mod has
     *             `to_int_i` (int64 in, int64 out) and NO `to_int_r` -- a real
     *             element must stay real, which `real_closed` already handles.
     *   Quotient  NARROWING: the answer is an exact Integer whatever it is
     *             given, matching builtin_quotient, which ends in
     *             expr_new_integer on every branch. So Quotient has both arms.
     *   GCD, LCM, DivisorSigma (src/ndinteger.c)
     *             INTEGER-ONLY: defined on Z, with no `cplx` at all. They have
     *             `to_int_i` and nothing else, so a real buffer declines and
     *             the List path answers -- GCD[2.5, 5.] is a Rational question,
     *             not a machine one. This is why the `!k->cplx` test at the top
     *             of both map functions had to move down to the branches that
     *             actually call `cplx`: as a top-level guard it meant "sentinel,
     *             degrade" and made an integer-only kernel inexpressible.
     *
     * Both arms take the operands in CALL order (m, n): ndarray_map_binary
     * composes (element, scalar) or (scalar, element) from `arr_first` and
     * ndarray_map_binary2 composes (element_a, element_b), so a kernel never
     * has to know which side the buffer was on -- or that there were two.
     *
     * `to_int_i` additionally requires the broadcast scalar to be an exact
     * Integer; a Real scalar is not an int64 operand and falls to `to_int_r`,
     * or declines when there is none. Returning false ABANDONS the whole array
     * so the List path answers exactly -- the same never-wrap contract as
     * ci_*_i64 and the unary narrowing arms.
     *
     * Additive: `cplx` and `real_closed` keep whatever they already said, so
     * the Compile VM and every other kernel consumer are unaffected. */
    bool (*to_int_r)(double m, double n, int64_t* out);
    bool (*to_int_i)(int64_t m, int64_t n, int64_t* out);
    bool to_int;

    /* Optional WHOLE-BUFFER twin of `to_int_i`, for a head whose best
     * algorithm over an array is not its per-element one -- DivisorSigma over
     * Range[10^7] wants one smallest-prime-factor sieve, not 10^7 trial
     * divisions. Called by ndarray_map_binary in place of the `to_int_i` loop
     * when the buffer is int64 and the broadcast scalar an exact Integer, with
     * the same CALL-order convention (`arr_first` says which side the buffer
     * was on). Fills out[0..sz) and returns true, or returns false to DECLINE,
     * in which case the per-element `to_int_i` loop runs exactly as before --
     * so a whole-buffer arm is purely a performance choice, never a semantic
     * one, and its answers must be bit-identical to `to_int_i`'s. NULL (the
     * default for every initialiser that omits it) means "no such arm". */
    bool (*whole_i)(const int64_t* in, size_t sz, int64_t scal, bool arr_first,
                    int64_t* out);

    /* Optional WHOLE-BUFFER twin of `to_int_i` for TWO int64 arrays of the
     * same shape -- the ndarray_map_binary2 counterpart of `whole_i`. Without
     * it the two-array map calls `to_int_i` once per element through a
     * function pointer (with a dtype-dispatching read per operand), which is
     * what made BitXor[v, w] ~3.5x a plain loop on cache-resident data. Same
     * contract as `whole_i`: fill out[0..sz) and return true, or return false
     * to DECLINE, in which case the per-element loop runs exactly as before;
     * its answers must be bit-identical to `to_int_i`'s. NULL (the default
     * for every initialiser that omits it) means "no such arm". */
    bool (*whole_ii)(const int64_t* a, const int64_t* b, size_t sz, int64_t* out);

    /* The FIRST operand must be an exact Integer: a head whose index slot the
     * scalar builtin refuses as a Real (StieltjesGamma[1., a] is
     * StieltjesGamma::intnm and unevaluated) cannot let a double kernel answer
     * it.  The maps then run only with an exact Integer broadcast scalar in
     * that slot (any buffer there declines to the List path), and Compile[]
     * lowers only a CT_INT scalar there.  false (the default for every
     * initialiser that omits it): no such constraint. */
    bool a0_exact_int;

    /* An EXPENSIVE kernel (a special function costing microseconds an
     * element, e.g. the hypergeometric family): the map threads once each
     * worker gets `grain` elements, instead of at the cheap-map threshold
     * (NDARRAY_THREAD_THRESHOLD, 10^5), which ran 10^5 such elements -- a
     * fraction of a second -- on one core. 0 (the default for every
     * initialiser that omits it): the cheap-map threshold. */
    size_t grain;
} NDBinaryKernel;

/* ---- Lane checks: the buffer twin of the evaluator's degenerate-result net --
 *
 * The machine/MPFR boundary policy (docs/design/numeric_tower_review.md): a
 * machine number is finite and zero or normal. The scalar path enforces it
 * after the fact (numeric_promote_result_if_degenerate recomputes a
 * non-finite, subnormal, or zero-from-a-nonzero-argument result in MPFR), so a
 * buffer lane the scalar would have recomputed must DECLINE, sending the
 * buffer to the List path -- or packed and scalar disagree. Compile's kernel
 * opcodes read the same mode from the instruction and raise FE_UNDERFLOW, so a
 * CompiledFunction call falls back (compile_underflow.h).
 *
 * The check used to be opt-in (a list of "decaying" heads), so every head
 * nobody listed flushed silently: FresnelS[{-1.*^-200}] was {0.}, packed
 * ArcTanh[{1.*^308}] leaked a subnormal real part, and no binary kernel was
 * checked at all (numeric-tower review G5, G6). It is now the DEFAULT; a head
 * opts out only where the opt-out is a proof (ND_LANE_NONE) or an exact zero is
 * a genuine value (ND_LANE_RANGE). A wrong opt-out is a wrong answer; a
 * missing one only costs speed.
 *
 *   ND_LANE_NONE   no check: a machine-number input provably gives a normal or
 *                  an exactly-zero-at-a-special-point output (Sin, Log, Abs).
 *   ND_LANE_RANGE  non-finite or subnormal output parts are degenerate; an
 *                  exact zero is a value (Mod, Log[b, 1.], LogGamma[1.]).
 *   ND_LANE_FULL   also a zero result (both parts) from inputs that are all
 *                  nonzero -- the underflow the scalar net recomputes. */
enum { ND_LANE_NONE = 0, ND_LANE_RANGE = 1, ND_LANE_FULL = 2 };
int ndk_unary_lane_mode(const NDUnaryKernel* k);     /* ndkernels.c */
int ndk_binary_lane_mode(const NDBinaryKernel* k);
/* Declare that a kernel registered OUTSIDE ndkernels.c (which cannot join that
 * file's static tables) answers an exact zero as a genuine VALUE: its lane
 * check becomes ND_LANE_RANGE. A window function is exactly 0 outside its
 * support (TukeyWindow[0.7, 0.5]); under the default ND_LANE_FULL that zero
 * from a nonzero argument reads as underflow, so every buffer holding one
 * declined to the List path and every compiled call fell back. `kernel` is
 * an NDUnaryKernel* or NDBinaryKernel*, compared by address. */
void ndk_declare_zero_is_value(const void* kernel);

static inline bool nd_part_bad(double v) {
    double m = v < 0.0 ? -v : v;
    return !(m <= 1.7976931348623157e308) || (m < 2.2250738585072014e-308 && v != 0.0);
}
/* Unary lane x -> y (parts). True when the lane must decline. */
static inline bool nd_lane_degenerate1(int mode, double xr, double xi, double yr, double yi) {
    if (mode == ND_LANE_NONE) return false;
    if (nd_part_bad(yr) || nd_part_bad(yi)) return true;
    return mode == ND_LANE_FULL && yr == 0.0 && yi == 0.0 && (xr != 0.0 || xi != 0.0);
}
/* Binary lane (a, b) -> y. A zero from a zero operand is a value
 * (BesselJ[1, 0.], HermiteH[3, 0.]), so FULL needs BOTH operands nonzero. */
static inline bool nd_lane_degenerate2(int mode, double ar, double ai, double br, double bi,
                                       double yr, double yi) {
    if (mode == ND_LANE_NONE) return false;
    if (nd_part_bad(yr) || nd_part_bad(yi)) return true;
    return mode == ND_LANE_FULL && yr == 0.0 && yi == 0.0
        && (ar != 0.0 || ai != 0.0) && (br != 0.0 || bi != 0.0);
}

/* N-ary scalar kernel: f[a1, ..., an] for n >= 3 (LerchPhi, Hypergeometric1F1,
 * Hypergeometric2F1, PolyLog[n, p, z], ...).  The unary/binary descriptors
 * above cannot express these. Consumers: the Compile[] VM (KERNN / VKERNN, an
 * array operand in any one position) and, for a Listable head, the evaluator's
 * NDArray / packed map (ndarray_map_nary, one or more array operands with the
 * rest broadcast).  Arguments arrive as parallel (re, im) arrays of length n,
 * the same choke point the other kernels use. */
typedef struct {
    bool (*cplx)(const double* re, const double* im, size_t n,
                 double* ore, double* oim);
    size_t nargs;            /* exact arity this kernel accepts */
    bool real_closed;
    size_t nargs_alt;        /* a second accepted arity (0: none) -- BetaRegularized 3 / 4 */
    size_t grain;            /* as NDBinaryKernel.grain (0: the cheap-map threshold) */
} NDNaryKernel;

/* Map unary kernel `k` over NDArray `a`, returning a new EXPR_NDARRAY of the
 * same shape (dtype narrowed/promoted per the kernel's real-closedness). Returns
 * NULL if `a` isn't an NDArray or any element's kernel reports failure (caller
 * degrades to ndarray_delist_and_reeval). */
Expr* ndarray_map_unary(const Expr* a, const NDUnaryKernel* k);

/* Map binary kernel `k` over exactly one NDArray operand (`a0` or `a1`) and one
 * broadcast numeric scalar. Returns NULL if the operands aren't that shape or
 * any element's kernel reports failure. */
Expr* ndarray_map_binary(const Expr* a0, const Expr* a1, const NDBinaryKernel* k);

/* Map binary kernel `k` over TWO same-shape NDArray operands, elementwise (the
 * numpy `arctan2(v, w)` shape). Result dtype is the promotion of the two inputs;
 * presentation follows nd_present_src2, so a visible NDArray on either side
 * gives a visible answer. Returns NULL if either operand isn't an NDArray, the
 * shapes disagree, or any element's kernel reports failure -- in every case the
 * caller degrades through ndarray_delist_and_reeval. */
Expr* ndarray_map_binary2(const Expr* a0, const Expr* a1, const NDBinaryKernel* k);

/* Map n-ary kernel `k` (n == k->nargs) element-wise over the NDArray operands
 * among `args` (one or more, all the same shape; float64 or complex buffers)
 * with the other operands broadcast as numeric scalars: LerchPhi[z, s, v],
 * Hypergeometric2F1[a, b, c, v], PolyLog[n, p, v], ... in one pass over the
 * buffer instead of one Expr per element. The result is real when every value
 * came out real and no operand is complex, otherwise complex; it presents as a
 * visible NDArray when any operand does. NULL -- the caller degrades to the
 * List path -- for an int64 / float32 / bool buffer, mismatched shapes, a
 * non-numeric operand, or any element the kernel declines (all-or-nothing, as
 * the unary and binary maps). */
Expr* ndarray_map_nary(Expr* const* args, size_t n, const NDNaryKernel* k);

/* Most operands an n-ary kernel map takes. */
#define NDN_MAX_ARGS 8

/* The container-free cores of the maps and arithmetic above (see NDOperand). */
bool nd_op_map_unary(const NDOperand* a, const NDUnaryKernel* k, void** out_buf, NDType* out_dt);
/* Either operand may be a buffer; both buffers need one length. */
bool nd_op_map_binary(const NDOperand* a0, const NDOperand* a1, const NDBinaryKernel* k,
                      void** out_buf, NDType* out_dt);
bool nd_op_map_nary(const NDOperand* ops, size_t n, const NDNaryKernel* k,
                    void** out_buf, NDType* out_dt);
/* Plus (is_plus) or Times over buffers of one length and scalars. */
bool nd_op_elementwise(const NDOperand* ops, size_t n, bool is_plus, bool* degenerate,
                       void** out_buf, NDType* out_dt);
bool nd_op_elementwise_power(const NDOperand* a, const NDOperand* b, void** out_buf, NDType* out_dt);
bool nd_op_scalar_power(const NDOperand* a, double er, double ei, void** out_buf, NDType* out_dt);
bool nd_op_base_scalar_power(double br, double bi, const NDOperand* exp_arr,
                             void** out_buf, NDType* out_dt);

/* Faithful degrade path: rebuild `call` with every NDArray arg replaced by its
 * equivalent nested List and re-evaluate, so the result matches f[{...}] exactly
 * (Listable threads element-wise, poles yield ComplexInfinity, etc.). Borrows
 * `call` (never frees it); caller owns the returned Expr. */
Expr* ndarray_delist_and_reeval(const Expr* call);

/* The evaluator's element-wise kernel map (eval.c, dispatch step 4b): `call`
 * is f[...] with at least one NDArray / packed operand and `kern` the head's
 * NDUnaryKernel (ND_MAPK_UNARY), NDBinaryKernel (ND_MAPK_BINARY) or
 * NDNaryKernel (ND_MAPK_NARY). Maps the kernel over the buffers (threaded),
 * and when the kernel declines SOME lanes -- a negative argument with a
 * complex value, a point outside its machine domain, a result the lane check
 * sends to MPFR -- answers only those lanes through the evaluator, on the
 * calling thread, in lane order, keeping every other lane's kernel value.
 * The answer is the one f[{...}] gives, value for value and in the same
 * representation: a buffer when every lane is a machine number (promoted to
 * complex if a declined lane is), else the plain List. A map the kernel cannot
 * start at all, or in which every lane declines, delists whole
 * (ndarray_delist_and_reeval), exactly as before. Borrows `call`; the caller
 * owns the result. NULL: no array operand (not this dispatch). */
typedef enum { ND_MAPK_UNARY = 1, ND_MAPK_BINARY = 2, ND_MAPK_NARY = 3 } NDMapKind;
Expr* ndarray_map_kernel_call(const Expr* call, NDMapKind kind, const void* kern);

/* A VISIBLE NDArray[...] reaching a head that walks `data.function.args`.
 *
 * An EXPR_NDARRAY has no args, so a head written for Lists sees an atom with
 * no elements and either declines or -- worse -- answers confidently:
 * SortBy[nd, f] returned nd unsorted, Apply[Times, nd] returned nd,
 * Level[nd, {2}] was {}. The PACKED representation never gets here for heads
 * off pack.c's AWARE list (the transparency gate materialises it first); the
 * visible one is never touched by the gate, so it must be handled where it
 * arrives. Same shape as patterns_delist_visible in src/patterns.c.
 *
 * If `call`'s args[argi] is an ndarray -- or, with `inner`, args[argi] is an
 * expression one of whose own arguments is (Thread[f[nd]],
 * Distribute[f[nd1, nd2], List]) -- rebuilds the call with each such array
 * replaced by its nested List, evaluates it, and repacks a rectangular numeric
 * List result with the source array's presentation (visible in, visible out,
 * as Map and Select keep). The repack sniffs the result's own dtype, so it is
 * lossless: a mixed or non-machine result stays an ordinary List. Returns
 * NULL, touching nothing, when there is no array in that position. Borrows
 * `call`; the caller owns the result. */
Expr* ndarray_visible_delist_retry(const Expr* call, size_t argi, bool inner);

/* Degrade path for an exact-integer buffer whose answer is not machine
 * representable (Rational, radical, exact Complex). Returns the re-evaluated
 * call on a List, or NULL when no operand is an int64 buffer. See the
 * definition. */
Expr* ndarray_int64_delist_retry(const Expr* call);

/* When every operand in args[0..n) is an NDArray but they are not all the same
 * shape, print a one-line `NDArray::shape` warning naming the two offending
 * shapes (verb is the operation, e.g. "added"/"multiplied") and return true.
 * Returns false when the operands are not all NDArrays or the shapes are
 * uniform (nothing to warn about). Respects the arithmetic-warning mute so it
 * stays quiet inside internal computations. */
bool ndarray_warn_shape_mismatch(Expr** args, size_t n, const char* verb);

/* When at least one operand in args[0..n) is an NDArray and at least one other
 * operand is symbolic (not itself an NDArray and not numeric per
 * expr_is_numeric_like — e.g. a bare symbol, or any non-numeric expression),
 * print a one-line `NDArray::sym` warning (verb is the operation, e.g.
 * "added"/"multiplied"/"raised to a power") and return true. NDArray objects
 * are purely numeric, so such a combination can never be carried out
 * elementwise; the caller leaves the expression unevaluated. Returns false
 * (nothing to warn about) when there is no NDArray operand, or every non-array
 * operand is a numeric scalar that broadcasts. Respects the arithmetic-warning
 * mute so it stays quiet inside internal computations. */
bool ndarray_warn_symbolic(Expr** args, size_t n, const char* verb);

/* Emit `msg` to stderr at most once per evaluation. The name is historical --
 * this is the system's general once-per-evaluation message primitive, and it
 * lives here because it keys on the eval clock. Any head that declines and
 * returns NULL wants it: the fixed-point evaluator revisits the unevaluated
 * node, so a bare fprintf prints the same warning three to five times. */
void ndarray_warn_once(const char* msg);

/* A symbolic operand beside an INVISIBLE packed array: materialise and re-run,
 * so `{1., 2., 3.} + x` threads exactly as an unpacked List does. Returns NULL
 * when there is nothing to do (no packed List, or no symbolic operand), and the
 * caller then warns and declines as before -- which is still the right answer
 * for a VISIBLE NDArray[...], a deliberately numeric-only object. See the note
 * at the definition. */
Expr* ndarray_symbolic_delist_retry(const Expr* call);

/* An NDArray beside an exact numeric CONSTANT (NDArray[{1., 2.}] + Pi): the
 * constant is a number, not a symbol, so it is numericized at machine
 * precision and the call re-run -- a new call, or NULL when some non-array
 * operand is genuinely symbolic (or none needs numericizing). */
Expr* ndarray_numeric_constant_retry(const Expr* call);

/* Register NDArray's builtins, attributes, and docstring. */
void ndarray_init(void);

/* Register the elementary-function NDArray element-wise kernels (ndkernels.c)
 * on their function heads (Sin, Cos, Exp, Log, ArcTan, Abs, ...). Special
 * functions register their own kernels from their own modules. */
void ndkernels_init(void);

#endif /* MATHILDA_NDARRAY_H */
