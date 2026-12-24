#ifndef MATHILDA_PACK_H
#define MATHILDA_PACK_H

/* ---------------------------------------------------------------------------
 * Automatic packed arrays.
 *
 * A PACKED LIST is an ordinary List stored as a dense machine-precision buffer
 * (an EXPR_NDARRAY with present_as == NDA_HEAD_LIST) instead of one Expr node
 * per element. It is invisible: Head is List, it prints as {1., 2., 3.},
 * ListQ/VectorQ/MatrixQ are True, AtomQ is False, patterns match, and
 * expr_eq/expr_hash/expr_compare agree with the plain List element for element.
 * Only NDArrayQ[] tells the two apart.
 *
 * WHY. On a 10^6-element List of Reals, `Length[x]` costs ~30 ms and `x[[7]]`
 * ~32 ms -- not because either is doing work, but because evaluate_step sweeps
 * every argument on every pass (src/eval.c, the per-argument loop), mallocs two
 * 8 MB args arrays, and rebuilds the node. That is ~30 ns per element per
 * evaluation pass, charged every time the list is an argument to anything.
 * Packed, the same operations are 2 us and 82 us. Packing is not an
 * optimisation of list operations; it is the removal of a standing tax on
 * holding a list at all.
 *
 * THE CONTRACT. Packing changes representation and NOTHING else. Not a value,
 * not an element's head, not a printed form, not an ordering. `Range[300]`
 * packed must still answer `Integer` to `Head[Range[300][[1]]]` and
 * `500000500000` (an Integer, promoting past int64 when it has to) to
 * `Total[Range[10^6]]`. Where a packed representation cannot express the exact
 * answer -- an overflow, a Rational, a symbolic result -- the operation
 * abandons and the interpreter re-runs it on the materialised List, which is
 * always right. Slower on that path, never wrong. This is the same rule the
 * Compile[] engine lives under (src/compile/compile_internal.h) and the same
 * one src/numloop.h states for exactness.
 *
 * WHERE THE PIECES LIVE.
 *   expr.h            NDPresentation, and expr_new_ndarray_like vs _raw
 *   expr.c / sort.c   the identity trio: expr_eq, expr_hash, expr_compare
 *   print.c           streaming {...} rendering
 *   eval.c            the transparency gate (a packed list never reaches a head
 *                     that has not opted in)
 *   this file         the packing decision, the producer API, and the builtins
 *
 * See docs/design/packed_arrays.md.
 * ------------------------------------------------------------------------- */

#include "expr.h"
#include <stdbool.h>
#include <stddef.h>
#include <stdint.h>

/* Minimum TOTAL element count (product of dims, not the leading dimension) for
 * automatic packing.
 *
 * 4 = a 2x2 matrix, the smallest thing anyone does linear algebra on, so the
 * rule this encodes is "any matrix packs". Counting total elements rather than
 * length is what makes that expressible, and is deliberate for the other end of
 * the range too: a 3 x 100000 matrix is the single best-value shape in the space
 * and a length test would refuse it.
 *
 * IT WAS 250 -- Mathematica's $MinPackedArrayLength default -- and the reason
 * given was BLAST RADIUS, not cost: below it lives essentially all symbolic and
 * pattern-matching code, where a 300 ns saving is not worth routing a value
 * through a second representation. The break-even was already known to be around
 * n = 2 (packing costs ~26 ns/element and saves ~30 ns/element on the very next
 * pass), so this was a deliberate margin, not a measurement.
 *
 * What that margin actually cost, measured 2026-08-02 on `Table[..., {200}]`
 * over a 6x6 (36 elements, so it never packed):
 *
 *     Det[A6]            102.8 ms  ->  0.189 ms      544x
 *     Inverse[A6]        120.8 ms  ->  0.473 ms      255x
 *     LinearSolve[A6,b6] 134.2 ms  ->  0.397 ms      338x
 *     A6 . A6             12.9 ms  ->  0.108 ms      120x
 *
 * A 6x6 never reaching LAPACK is not a 300 ns question. The threshold was
 * hiding a complete fast path behind a margin chosen for safety, and the safety
 * was never measured either -- so it was swept: 250, 64, 36, 16, 8, 4, 2 against
 * pattern matching, rule application, Cases/MatchQ, Table, Expand, Solve, D,
 * Integrate, Sort, Join, Nest and Simplify. Down to 4 there is NO regression on
 * any of them (`Table[Table[i j, {i,8},{j,8}], {5000}]` gets 19% faster, since
 * 64 elements now packs). At 2 the linalg numbers stop improving and Integrate
 * gives back 7%, which is why the boundary sits at a matrix and not a pair.
 *
 * MATHILDA_PACK_MIN overrides this per session; see pack_min_elements(). */
#define PACK_MIN_ELEMENTS ((size_t)4)

/* Master switch. Off when MATHILDA_NO_PACK is set in the environment (read
 * once, lazily), or when pack_set_enabled(false) has been called. The
 * differential test drives the C setter to prove that packing on and packing
 * off give bit-identical answers across the corpus. */
bool pack_enabled(void);
void pack_set_enabled(bool on);

/* Set the first time a packed list is built, and never cleared -- a packed list
 * can still be reachable from a symbol long after packing is switched off.
 *
 * The transparency gate in evaluate_step runs on every function node in the
 * system, so it is guarded by this rather than by pack_enabled(): a session
 * that never packs anything pays one predictable load per node instead of an
 * arg scan. Read through pack_any_created(), which inlines to that load.
 * Written only by pack.c. */
extern bool pack_g_any_created;
static inline bool pack_any_created(void) { return pack_g_any_created; }

/* Test-only threshold override; PACK_MIN_ELEMENTS is restored by passing 0.
 * Lets the differential suite exercise packing on small, inspectable values,
 * and check that the threshold itself is not observable (n = 249/250/251 must
 * agree after length normalisation). */
void   pack_set_min_elements(size_t n);
size_t pack_min_elements(void);

/* ---------------------------------------------------------------------------
 * The general path: offer an already-built List for packing.
 *
 * Consumes `list` (owned) and returns either a packed list -- freeing the
 * input -- or `list` unchanged. Never changes a value, so a caller can wrap any
 * List return in it without reasoning about the contents.
 *
 * Declining is cheap: the shape/type probe allocates nothing and bails at the
 * FIRST element that cannot be packed, so a list of symbols costs O(1) and a
 * list with one bad element at the end costs one pointer walk.
 *
 * Deliberately NOT hooked into expr_new_function: that is a constructor called
 * with NULL slots for callers that fill them afterwards, it runs again on every
 * evaluation pass (so a list that fails to pack would pay the probe forever),
 * and it sits on every function node in the system including Plus[a,b]. Like
 * autocompile_new, this is called by the producers that want it.
 * ------------------------------------------------------------------------- */
Expr* pack_offer(Expr* list);

/* pack_offer ignoring the threshold and the master switch: what ToNDArray[]
 * does. Returns `list` unchanged if it is not packable at all. */
Expr* pack_force(Expr* list, bool have_dtype, NDType dtype);

/* The linear-algebra contagion pack: a numeric array holding at least one
 * machine Real (or machine Complex) packs to a float64 (complex64) buffer, the
 * exact integers in it widened -- the answer of Det / Inverse / LinearSolve of
 * such a matrix is a machine number either way, which is what makes the
 * widening invisible here although automatic packing must never make it. An
 * all-integer, boolean or non-numeric list is returned unchanged. Consumes
 * `list` like pack_force. */
Expr* pack_force_machine(Expr* list);

/* Re-pack an operation's List output back into a buffer, for an operation whose
 * INPUT was a packed list (`src`). Consumes `list`; returns it unchanged when it
 * cannot pack.
 *
 * The dtype is SNIFFED from `list`, not taken from `src`, and that is the whole
 * point. Repacking at the source's dtype silently coerced any element the
 * operation introduced: Join[Range[1., 300.], {1}] came back with 1. in the last
 * slot instead of the exact Integer 1, and Riffle[Range[1., 300.], 1] turned
 * every interleaved 1 into 1.. A mixed exact/inexact result now declines and
 * stays an ordinary List, which is the correct value.
 *
 * Only for a PACKED source. A visible NDArray[...] keeps its documented
 * machine-buffer semantics, where coercing an appended exact value is what the
 * user asked for by naming the head. */
Expr* pack_repack_like(const Expr* src, Expr* list);

/* Materialise a packed list (or a visible NDArray) to a nested List. Returns
 * NULL if `e` is not an ndarray at all. Caller owns the result. */
/* Pack every plain numeric List argument of a Listable call up to a buffer, so
 * the head's own NDArray kernel takes the call instead of the buffer being
 * materialised to meet the List. Rewrites `call`'s args in place and sets
 * *changed when it does. All or nothing; see the definition for the four
 * conditions under which it declines and leaves the call to thread.
 *
 * `broadcast_ok` and `int64_ok` are the head's SymbolDef claims. */
void pack_lift_listable_args(Expr* call, bool broadcast_ok, bool int64_ok,
                             bool* changed);

Expr* pack_unpack(const Expr* e);

/* evaluate(), then materialise a packed result. Borrows `e`, exactly like
 * evaluate().
 *
 * THE ONE GAP THE GATE DOES NOT COVER. The gate protects a builtin's ARGUMENTS,
 * because the evaluator puts them there. Nothing protects the value a builtin
 * gets back from its own internal evaluate() call: Median builds Sort[data],
 * evaluates it, and then indexes the result's args -- and once Sort packs, that
 * result is a buffer. The union overlay makes such a site fail loudly (the code
 * tests EXPR_FUNCTION and takes the else branch, so Median[Range[300]] came back
 * UNEVALUATED rather than wrong), but loud is still broken.
 *
 * Use this at any internal evaluate() whose result is then walked structurally.
 * The surface is small and greppable: only a head that can now produce a packed
 * list matters -- Range, Table, ConstantArray, Array, RandomReal, RandomInteger,
 * Sort, Select, NestList, FoldList, Map, and since 2026-08-01 RowReduce,
 * HankelMatrix, ToeplitzMatrix, VandermondeMatrix, DiagonalMatrix,
 * IdentityMatrix, UnitVector, Subdivide and MatrixPower.
 *
 * THE LIST GOES STALE THE MOMENT A NEW HEAD PACKS, which is how RowReduce broke
 * six callers at once: NullSpace, MatrixRank, Inverse's mat_rref, parfrac and
 * the eigen solver all took its result and walked it with get_tensor_dims or
 * flatten_tensor, and get_tensor_dims answers 0 for an EXPR_NDARRAY -- so
 * NullSpace of a machine matrix came back UNEVALUATED at 16x16 and worked at
 * 14x14. Before giving a head a pack_offer, grep its SYM_ name across src/ and
 * convert every internal caller in the same change. */
Expr* pack_eval_plain(Expr* e);

/* ---------------------------------------------------------------------------
 * The direct path: build the buffer, never the Expr nodes.
 *
 * Packing `Range[1., 10^6]` after building 10^6 Expr nodes costs 340 ms + 52 ms;
 * writing 10^6 doubles into a buffer costs under 1 ms. A producer that already
 * knows its shape and dtype must not build the List at all. This is
 * docs/design/compile_state.md's finding in another setting: array speed comes
 * from removing intermediate buffers, not from removing interpretation.
 *
 * Open/fill rather than a per-element callback, because the producers have
 * different loop shapes (Range advances a double, Table runs an AutoCompiled,
 * RandomReal calls an RNG) and a callback would reintroduce one indirect call
 * per element -- exactly the cost being removed.
 *
 * NULL means "not packing" -- disabled, under threshold, or out of memory --
 * and the caller then builds its List exactly as before, so every call site
 * keeps its existing path intact underneath. On success the caller MUST write
 * every element before the node escapes.
 * ------------------------------------------------------------------------- */
Expr* ndbuild_open(int rank, const int64_t* dims, NDType dtype, void** buf_out);
/* As ndbuild_open, with the buffer already zero-filled (calloc), for a
 * producer that writes only its nonzero elements -- a scatter into a zero
 * array, where the OS supplies the zero pages instead of a fill pass. */
Expr* ndbuild_open_zeroed(int rank, const int64_t* dims, NDType dtype, void** buf_out);

/* Open a buffer for an array DERIVED from `src`, inheriting its presentation and
 * ignoring both the size threshold and pack_enabled().
 *
 * A derived array is not a producer, and the two obey different rules. The
 * interpreter's own array ops derive through expr_new_ndarray_like, so
 * Sin[packedList] is packed at ANY length -- no threshold is re-applied to
 * something that is already a buffer. Applying the producer rule here made
 * Map[#^2 &, ToNDArray[{1., 2., 3., 4.}]] come back as a plain List because four
 * elements are under the threshold, while Sin on the same value stayed packed.
 * pack_enabled() is not consulted for the same reason: the input is already a
 * buffer, so materialising the output would be a downgrade rather than a
 * decline. */
Expr* ndbuild_open_like(const Expr* src, int rank, const int64_t* dims,
                        NDType dtype, void** buf_out);
Expr* ndbuild_open_f64(int64_t n, double** buf_out);
Expr* ndbuild_open_i64(int64_t n, int64_t** buf_out);

/* Abandon a partially-filled buffer: convert the `written` elements already in
 * it to freshly-owned Exprs in `args_out` (caller-allocated, capacity >=
 * `written`) and free the node. Lets a producer start optimistically and still
 * finish on the List path when element k turns out not to be representable. */
void ndbuild_abandon(Expr* node, size_t written, Expr** args_out);

/* Record that the transparency gate is about to materialise `arg` (a packed
 * list) because `head` has not opted in. A no-op unless MATHILDA_PACK_DIAG
 * contains "gate" or "all", in which case an exit summary lists every such head
 * ordered by elements -- a work list of fast paths not taken.
 *
 * Complements tools/check_packed_aware.py, which catches the opposite case: a
 * head that HAS a fast path and is missing from the AWARE list. This one catches
 * a head with NO fast path that real workloads keep feeding buffers to, which no
 * static check can see. */
void pack_gate_report(const Expr* head, const Expr* arg);

/* ---- Packed buffers nested in expression trees (D3 lifted) -------------
 *
 * A packed list may sit inside a List, a Rule or an Association: {m, v} of a
 * packed matrix and a vector keeps the matrix a buffer, as the reference does.
 * Every head that is not nested-aware (SymbolDef.packed_nested_ok) still sees
 * no such buffer -- the gate materialises them in its arguments and evaluate()
 * in what a builtin evaluates from C -- so code that reads a List's children
 * as Lists keeps the old guarantee. docs/design/packed_arrays.md, D3. */
enum { PKB_UNKNOWN = 0, PKB_NONE = 1, PKB_SOME = 2 };

/* Set the first time a container (packed_nested_ok == 2) keeps a packed
 * argument. Until then no buffer can be nested in a tree the evaluator built,
 * so the status fold, the nested gate and evaluate()'s boundary check are all
 * skipped: a session that never nests pays one global test. Statuses of nodes
 * built before it flips are PKB_UNKNOWN and are computed when first read. */
extern bool g_pack_nested_seen;
static inline bool pack_nested_seen(void) { return g_pack_nested_seen; }

/* Whether a packed list sits below `e` through CONTAINERS only -- `e` a
 * List, Rule, RuleDelayed or Association, and every node on the way down one
 * too. That is exactly the nesting the lift made possible; an object a
 * builtin built with buffers inside (an InterpolatingFunction's tables, a
 * mesh) was always allowed and is neither inspected nor rewritten. O(1) once
 * known: cached in the `pk` byte of every container the walk visits.
 * Iterative, so a chain-shaped tree costs no C stack. False for anything but
 * a container.
 * With MATHILDA_PACK_VERIFY set, every cached answer is recomputed and a
 * stale one aborts, the way MATHILDA_HASH_VERIFY checks hash_cache. */
bool expr_has_packed_below(Expr* e);

/* The fold the evaluator writes at a fixed-point exit: the status of `e` from
 * its children's, walking only children whose status is unknown. */
void pack_note_status(Expr* e);

/* `e` with every packed list below it (through containers) materialised to
 * the plain nested List it stands for; untouched subtrees -- and every
 * non-container subtree -- are shared, not copied. The
 * caller keeps `e`; the result is a fresh reference (`e` itself, copied, when
 * nothing is below). The rebuilt nodes are unevaluated: a materialised element
 * need not be canonical (Complex[x, 0.]), so the caller evaluates the result
 * again, as the gate's re-step and evaluate()'s boundary both do. */
Expr* pack_materialize_nested(Expr* e);

/* Register ToNDArray / FromNDArray. Called from core_init. */
void pack_init(void);

#endif /* MATHILDA_PACK_H */
