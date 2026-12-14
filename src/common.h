/* Mathilda — common preprocessing helpers.
 *
 * Several exact-symbolic builtins (Integrate, Solve, ...) need the same
 * "if the input has inexact (Real / MPFR) numbers, rationalise them so
 * the exact-arithmetic core can run, then numericalise the result so
 * the caller observes inexact-in / inexact-out semantics" preprocessing
 * step.  Rather than each routine re-implementing the detection +
 * rationalisation + post-numericalisation dance, this module exposes a
 * small shared API:
 *
 *   common_scan_inexact          - one pass; reports presence and the
 *                                  minimum precision (in bits) across
 *                                  every inexact leaf
 *   common_rationalize_input     - force-rationalise every inexact leaf
 *                                  at the given precision
 *   common_numericalize_result   - post-process an exact result back to
 *                                  that same precision
 *
 * The minimum-precision policy means a mixed input (say a machine-
 * precision Real `1.5` plus an MPFR value at 100 bits) propagates the
 * *lower* precision through to the answer: the answer is no more
 * precise than the least-precise input, which is the standard
 * inexact-arithmetic contract.  Pure-Real inputs get 53 bits (IEEE
 * double); pure-MPFR inputs get their explicit precision.
 *
 * The implementation delegates to `internal_force_rationalize_bits`
 * (rationalize.c) for leaf-level rationalisation and to `numericalize`
 * (numeric.c) for the post-processing.  Keeping the API here means
 * future callers (`NSolve`, `DSolve`, ...) plug in the same way.
 */
#ifndef COMMON_H
#define COMMON_H

#include "expr.h"
#include "numeric.h"   /* NumericSpec */
#include <stdbool.h>
#include <stddef.h>

/* True iff `e` is a function call whose head symbol equals `sym`.
 *
 * NULL-safe: returns false if `e` or `sym` is NULL or if `e` is not a
 * function with a symbol head.
 *
 * The comparison is *pointer equality* against the global symbol-name
 * intern table.  Every `EXPR_SYMBOL` carries a name pointer produced by
 * `intern_symbol`, so two heads are equal iff their pointers match.
 * Callers should pass one of the cached `SYM_*` constants from
 * `sym_names.h`; for runtime-supplied names, intern once with
 * `intern_symbol(name)` and pass the result.
 *
 * This is the single canonical head-check used throughout the system --
 * do not reintroduce strcmp-based head comparisons. */
bool head_is(const Expr* e, const char* sym);

/* Emit the reference's argument-count diagnostic for a builtin `head` that
 * was called with `got` arguments but expects an argument count in the
 * inclusive range [min, max].
 *
 *   - min == max            -> fixed arity   ("Sin::argx" / "Head::argrx";
 *                                             "Head::argr" when got == 1)
 *   - max == SIZE_MAX       -> min-or-more   ("Head::argm";
 *                                             "Head::argmu" when got == 1)
 *   - max == min + 1        -> two choices   ("Head::argt": "1 or 2 ...";
 *                                             "Head::argtu" when got == 1)
 *   - otherwise             -> a range       ("Head::argb": "between m and n";
 *                                             "Head::argbu" when got == 1)
 *
 * The message text mirrors the reference exactly, e.g.
 *   Sin::argx: Sin called with 3 arguments; 1 argument is expected.
 *
 * Always returns NULL so an arity guard reads as a single statement:
 *   if (argc != 1)
 *       return builtin_arg_error("Sin", argc, 1, 1);
 * Leaving the call unevaluated (NULL) matches Mathematica, which prints the
 * message and returns the expression unchanged. */
Expr* builtin_arg_error(const char* head, size_t got, size_t min, size_t max);

/* Emit Head::normal ("Nonatomic expression expected at position `pos` in
 * call.") for an atom where a builtin needs an expression with parts, and
 * return NULL so the call stays unevaluated -- the reference behaviour of
 * Sort[x], Union[x], Split[x], .... Borrows `call`. */
Expr* builtin_normal_error(const char* head, const Expr* call, int pos);

/* True for a Rational[p, q] or Complex[a, b] number. Both are stored as
 * two-argument EXPR_FUNCTION nodes but are ATOMS (AtomQ is True): a
 * structural builtin must not reach inside one -- Length[3/4] is 0,
 * Apply[g, 3/4] and ReplacePart[3/4, 1 -> 5] are 3/4, Take/Append/Sort/...
 * print ::normal and stay unevaluated. (Pattern matching is different:
 * MatchQ[1/2, h_[___]] is True in the reference too, and the matcher keeps
 * that.) */
bool expr_is_number_atom(const Expr* e);

/* True for an atom in the language's sense that is not a payload object: an
 * Integer, Real (machine or MPFR), String, Symbol, or a Rational / Complex
 * number.  False for compound expressions and for the payload kinds
 * (packed arrays, SparseArray, LinkedList, ...), which have parts or a gate
 * of their own.  For the ::normal checks of the structural builtins. */
bool expr_is_plain_atom(const Expr* e);

/* The heads the algebraic transformations (Factor, Expand, Cancel, Apart,
 * Together, ...) thread over, as the reference does: a Rule, the relations
 * (Equal, Less, ..., Inequality) and the logical connectives (And, Or, Not,
 * Xor, Implies).  RuleDelayed is not among them. */
bool alg_thread_head(const Expr* e);

/* For res = F[e, rest...] with e headed by one of those: head[F[e1, rest...],
 * F[e2, rest...], ...], evaluated (Inequality's operator slots are copied
 * through).  NULL when e is not threadable. */
Expr* alg_thread_call(const Expr* res);

/* A same-operator comparison chain with three or more members -- Less[a, b, c]
 * (what `a < b < c` parses to), LessEqual, Greater, GreaterEqual or Equal --
 * spelled as the equivalent Inequality[a, Less, b, Less, c].  For consumers
 * whose chained-comparison logic is written against Inequality.  NULL (no
 * allocation) for anything else, a binary comparison included.  Owned. */
Expr* comparison_chain_as_inequality(const Expr* e);

/* Does `e` hold such a chain, at its top or under the condition-bearing heads
 * (the logical connectives, List, ForAll, Exists)? */
bool expr_has_comparison_chain(const Expr* e);

/* `e` with every such chain under those heads rewritten by
 * comparison_chain_as_inequality; other subtrees are shared (copied by
 * reference).  Always returns an owned expression. */
Expr* comparison_chains_as_inequalities(const Expr* e);

/* For a builtin whose condition-processing is written against Inequality
 * (Solve, Reduce, NSolve, FindInstance, Minimize, ...): `res` with argument
 * `argi` rewritten as above, to return for re-evaluation -- or NULL when that
 * argument has no chain (so the rewrite never loops).  Owned. */
Expr* comparison_chains_call(const Expr* res, size_t argi);

/* The same for an `Assumptions -> cond` option among res's arguments (one
 * rewritten per call; the evaluator re-runs the call).  NULL when no
 * Assumptions value holds a chain.  Owned. */
Expr* comparison_chains_assumptions_call(const Expr* res);

/* Equations between lists (issue #161).  Does `e` hold an Equal (or binary
 * Unequal) with a List member, at its top or under the condition-bearing
 * heads (logical connectives, List, ForAll, Exists)?  With `bc` false only a
 * comparison whose members are ALL lists counts: the readers of DSolve,
 * NDSolve, FindRoot and NMinimize, where `x[0] == {0, 1}` is one equation in
 * a vector-valued unknown, never broadcast a non-list member. */
bool expr_has_list_equation(const Expr* e, bool bc);

/* `e` with each such comparison threaded over its lists: `{a, b} == {c, d}`
 * is `a == c && b == d` (recursively for nested lists; a non-list member is
 * broadcast when `bc`; lists of different lengths give False), `{a, b} != {c, d}` is
 * `a != c || b != d` (True for different lengths).  Conjunctions splice into
 * an enclosing And or List, and a threaded top-level Equal comes back as a
 * List of equations.  Owned. */
Expr* expr_thread_list_equations(const Expr* e, bool bc);

/* The equation reader every solver calls first (Solve, Reduce, Resolve,
 * NSolve, FindInstance, Minimize/Maximize, Eliminate, GroebnerBasis, DSolve,
 * NDSolve, FindRoot, NMinimize/NMaximize, SolveAlways): `res` with argument
 * `argi` threaded as above, to return for re-evaluation -- or NULL when that
 * argument holds no list equation (so the rewrite never loops).  Equal's own
 * evaluation never threads; only a solver reading its equations does.  Owned. */
Expr* equation_lists_call(const Expr* res, size_t argi, bool bc);

/* equation_lists_call (broadcasting), else comparison_chains_call: for the solvers whose
 * condition logic is also written against Inequality.  Owned or NULL. */
Expr* solver_equations_call(const Expr* res, size_t argi);

/* Result of common_scan_inexact.
 *
 *   has_inexact: true iff `e` contains any inexact numeric leaf
 *                (EXPR_REAL, or EXPR_MPFR when compiled with USE_MPFR).
 *   min_bits:    minimum bit-precision across all inexact leaves.
 *                Real leaves contribute 53 (IEEE 754 double);
 *                MPFR leaves contribute their mpfr_get_prec().
 *                Undefined (zero) when has_inexact is false. */
typedef struct {
    bool has_inexact;
    long min_bits;
} CommonInexactInfo;

/* One-pass scan: walks heads and arguments of compound expressions,
 * collecting both the presence flag and the minimum bit-precision
 * across all inexact leaves.  NULL-safe (returns {false, 0}). */
CommonInexactInfo common_scan_inexact(const Expr* e);

/* Return a freshly allocated copy of `e` with every inexact numeric
 * leaf replaced by an exact rational at the given precision.  `bits`
 * is the precision in bits (typically the `min_bits` reported by
 * common_scan_inexact); the rationalisation uses a tolerance of
 * 2^(-bits), so the result is no more precise than the input.
 * Symbolic constants (Pi, E, ...) and Hold-forms pass through
 * unchanged.  Caller owns the returned Expr*. */
Expr* common_rationalize_input(const Expr* e, long bits);

/* Round-trip an exact result back to floating-point at the given
 * precision.  Used as the inverse of common_rationalize_input after a
 * routine such as Solve / Integrate has produced an exact symbolic
 * answer from a rationalised input, so the user sees inexact-in /
 * inexact-out semantics.
 *
 *   bits <= 53        →  IEEE 754 double (EXPR_REAL).
 *   bits >  53        →  MPFR at exactly `bits` bits (when USE_MPFR is
 *                        defined; falls back to machine otherwise).
 *
 * The traversal is structural: lists, rules, and other compound
 * expressions are recursed into so e.g. `{{x -> 1/2}}` numericalises
 * to `{{x -> 0.5}}` while leaving unknown symbols alone.
 *
 * Caller owns the returned Expr*. */
Expr* common_numericalize_result(const Expr* e, long bits);

/* numericalize(e, spec) with every E^u, u not numeric, keeping its base: an
 * approximate answer numericalises the numbers, not the exponential function
 * (E^(0.5 x), not 2.71828^(0.5 x)).  common_numericalize_result uses it. */
Expr* common_numericalize_keep_exp(const Expr* e, NumericSpec spec);

/* ---------------------------------------------------------------------- *
 * Machine-real contagion, for the array producers                         *
 * ---------------------------------------------------------------------- *
 *
 * A machine `Real` anywhere in a producer's input makes its WHOLE result
 * machine-real -- the zeros it invents included, and the exact entries it was
 * given too:
 *
 *     DiagonalMatrix[{1, 2, 3.}]  is  {{1., 0., 0.}, {0., 2., 0.}, {0., 0., 3.}}
 *     Subdivide[0, 1., 4]         is  {0., 0.25, 0.5, 0.75, 1.}
 *
 * both in Mathematica and, since 2026-08-01, here. Only MACHINE Real is
 * contagious: an MPFR leaf keeps the exact zeros
 * (`DiagonalMatrix[{1.\`30, 2}]` is `{{1.\`30, 0}, {0, 2.\`30}}`), and a
 * symbolic leaf stays symbolic while the zeros around it still turn Real
 * (`DiagonalMatrix[{a, 1.}]` is `{{a, 0.}, {0., 1.}}`).
 *
 * That matters for more than fidelity: it is what makes the result ONE dtype,
 * so the producer can write a buffer instead of 10^6 Expr nodes. The exact
 * zeros cost `DiagonalMatrix` of a Real diagonal 320x against NumPy.
 *
 * Reads one leaf as that machine double. True for EXPR_REAL, EXPR_INTEGER,
 * EXPR_BIGINT and `Rational[p, q]`; false for MPFR, Complex, symbols and
 * everything else -- so a caller can tell "carry this into the buffer" from
 * "leave this element alone". */
bool common_machine_real_value(const Expr* e, double* out);

/* Does `e` contain a MACHINE Real anywhere? The trigger half of the same rule:
 * a producer asks this of its input to decide whether the elements it invents
 * -- a pad zero, an identity's 1, a free variable's 1 -- are `0`/`1` or
 * `0.`/`1.`.
 *
 * Recursive through Lists, and true for a float64 NDArray. Deliberately NOT
 * common_scan_inexact, which also reports true for MPFR: MPFR does not trigger
 * the contagion, so `HankelMatrix[{1.`30, 2}]` keeps its exact pad zeros. */
bool common_has_machine_real(const Expr* e);

/* ---------------------------------------------------------------------- *
 * Per-method head aliases                                                 *
 *                                                                         *
 * A builtin that runs a cascade of strategies behind `Method -> m` also   *
 * exposes each setting as a head of its own -- Limit`Series[f, x -> a] is *
 * exactly Limit[f, x -> a, Method -> "Series"], NLimit`EulerSum[...] is   *
 * NLimit[..., Method -> "EulerSum"], and so on.  This is the shared       *
 * plumbing behind those heads.                                            *
 *                                                                         *
 * `res` is rebuilt as head[args..., Method -> method] and handed to       *
 * `impl`, the standard builtin for `head`.  Any Method option the caller  *
 * supplied among the trailing options (everything past `n_positional`) is *
 * dropped: the head already names the method, and honouring a second,     *
 * possibly conflicting, setting would make                                *
 * Limit`Series[f, s, Method -> "Gruntz"] ambiguous.  Every other option   *
 * (Direction, WorkingPrecision, ...) is forwarded untouched.              *
 *                                                                         *
 * `impl` is called directly rather than through the evaluator, so the     *
 * builtin ownership contract puts this function in the evaluator's seat:  *
 * the constructed call is freed here, and the caller receives either a    *
 * fresh result it owns or NULL (leaving the alias call unevaluated, which *
 * is the same "this method does not apply" answer the Method option       *
 * gives).  `res` itself is never freed.                                   *
 * ---------------------------------------------------------------------- */
Expr* common_method_alias(Expr* res, const char* head, size_t n_positional,
                          const char* method, Expr* (*impl)(Expr*));

#endif /* COMMON_H */
