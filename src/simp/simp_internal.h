#ifndef MATHILDA_SIMP_INTERNAL_H
#define MATHILDA_SIMP_INTERNAL_H

/*
 * simp_internal.h -- cross-module surface for the simp.c split.
 *
 * Every function declared here is defined in one of the simp_*.c sibling
 * translation units and is referenced from at least one other simp_*.c
 * unit. Functions used only within their own file remain file-static and
 * do NOT appear here. See simp.c for the file-by-file map.
 */

#include "expr.h"
#include "simp.h"

#include <stdbool.h>
#include <stddef.h>
#include <stdint.h>
#include <time.h>

/* ------------------------------------------------------------------ */
/* Shared types                                                       */
/* ------------------------------------------------------------------ */

/* Candidate set used by the heuristic search loop. Lives in simp_util.c
 * (cs_* helpers) and is consumed by simp_search.c. */
#define SIMP_CAND_CAP 12
#define SIMP_ROUNDS   2

typedef struct {
    Expr** items;
    size_t count;
    size_t capacity;
} CandSet;

/* Per-Simplify memoisation table for the bottom-up driver. Defined and
 * managed in simp_bottomup.c; instantiated as a local in builtin_simplify
 * (simp_builtins.c) and passed by pointer through the bottom-up call
 * chain. */
#define SIMP_MEMO_BUCKETS 256

typedef struct SimpMemoEntry {
    Expr* key;
    Expr* value;
    struct SimpMemoEntry* next;
} SimpMemoEntry;

typedef struct {
    SimpMemoEntry* buckets[SIMP_MEMO_BUCKETS];
} SimpMemo;

/* ------------------------------------------------------------------ */
/* simp_util.c                                                        */
/* ------------------------------------------------------------------ */

Expr* call_unary_owned(const char* head_name, Expr* arg);
Expr* call_unary_copy(const char* head_name, const Expr* arg);
Expr* traced_call_unary(const char* xform, const Expr* in);

bool   simp_debug_enabled(void);
double simp_debug_elapsed_ms(clock_t t0);
void   simp_debug_log(const char* xform, const Expr* in,
                      const Expr* out, double elapsed_ms);

void cs_init(CandSet* cs);
void cs_free(CandSet* cs);
bool cs_contains(const CandSet* cs, const Expr* e);
void cs_add_or_free(CandSet* cs, Expr* e);

size_t score_with_func(const Expr* e, const Expr* complexity_func);

bool is_rule_with_lhs(const Expr* e, const char* lhs_symbol);
bool head_threads_over(const char* h);

/* The Simplify TimeConstraint clock: process CPU seconds (mth_cpu_seconds). */
double simp_budget_seconds(void);

/* Per-Simplify-call time budget in seconds (HUGE_VAL = no limit): the
 * per-subexpression TimeConstraint. Managed by save/set/restore in
 * builtin_simplify (a dynamically-scoped value -- re-entrancy-safe, nested
 * Simplify calls stack), and read at simp_search entry to arm a LOCAL
 * deadline. Defined in simp_search.c. */
double simp_current_time_budget(void);
void   simp_set_time_budget(double seconds);

/* Whole-call absolute TimeConstraint deadline (monotonic seconds; HUGE_VAL =
 * no limit). Armed once by builtin_simplify and honoured on every heavy path
 * (simp_dispatch, the pipelines, the bottom-up descent, the seed phase and the
 * round loop), so a user-set budget bounds the ENTIRE call -- not just the
 * round loop -- and the SHAPE_RATIONAL input that routes straight to
 * simp_dispatch is covered too. simp_arm_call_deadline takes a relative budget
 * and never relaxes an outer deadline; simp_set_call_deadline is the plain
 * setter used for save/restore. Defined in simp_search.c. */
double simp_call_deadline(void);
void   simp_set_call_deadline(double abs_deadline);
void   simp_arm_call_deadline(double seconds);
bool   simp_deadline_expired(void);

/* ------------------------------------------------------------------ */
/* simp_assume.c -- cross-module helpers used by several rewriters     */
/* ------------------------------------------------------------------ */

int  numeric_sign(const Expr* e);
bool fact_is_function(const Expr* f, const char* head, size_t arity);
bool fact_in_domain(const Expr* f, const Expr* x, const char* dom);
bool is_positive_constant_symbol(const char* s);
bool is_real_constant_symbol(const char* s);

/* Reduce/CAD-backed assumption entailment (defined in simp_assume.c): the
 * general prover that shifts bounds (x-1>=0 from x>1) and reasons about
 * nonlinear coupling (x y<1 on a box), which the prov_* family cannot. Budgeted
 * (variable cap) and used only on the decline branch of the cheap provers. */
int assume_reduce_entails(const AssumeCtx* ctx, const Expr* pred);
int assume_reduce_nonneg(const AssumeCtx* ctx, const Expr* e);

/* Deep sign oracle for an ARBITRARY expression g (not just a bare symbol):
 * 1 iff the assumptions prove g >= 0 (resp. g <= 0). Layers the cheap prov_*
 * provers, a structural decomposition of the pole-bearing trig family
 * (sign(Tan)=sign(Sin)*sign(Cos), sign(Sec)=sign(Cos), ...), and the
 * Reduce/CAD bridge as the base case. Gated to bounded variables and
 * depth-guarded so the bridge's inner Reduce cannot re-enter it. Used on the
 * Abs/Sqrt sign path only. SOUND (a Reduce False is a proof, never a sample). */
bool assume_sign_nonneg_deep(const AssumeCtx* ctx, const Expr* g);
bool assume_sign_nonpos_deep(const AssumeCtx* ctx, const Expr* g);

bool prov_pos (const AssumeCtx* ctx, const Expr* x);
bool prov_nn  (const AssumeCtx* ctx, const Expr* x);
bool prov_neg (const AssumeCtx* ctx, const Expr* x);
bool prov_np  (const AssumeCtx* ctx, const Expr* x);
bool prov_int (const AssumeCtx* ctx, const Expr* x);
bool prov_re  (const AssumeCtx* ctx, const Expr* x);
bool prov_even(const AssumeCtx* ctx, const Expr* x);

/* ------------------------------------------------------------------ */
/* simp_assume_rewrite.c                                              */
/* ------------------------------------------------------------------ */

Expr* apply_assumption_rules(const Expr* input, const AssumeCtx* ctx);

/* simp_sf_gamma_cond.c: the Gamma family's conditional relation table.  An
 * owned, evaluated replacement for `node` when one of its rows applies and
 * its condition is proved under ctx (ctx may be NULL), else NULL. */
Expr* gamma_cond_rewrite(const Expr* node, const AssumeCtx* ctx);
/* The table's pre-order rows (Abs[f[w]]^2), tried before the children of
 * `node` are rewritten; same contract as gamma_cond_rewrite. */
Expr* gamma_cond_rewrite_pre(const Expr* node, const AssumeCtx* ctx);
/* Could some row of that table rewrite this call (head test only)? */
bool  gamma_cond_relevant(const Expr* node);
/* Is x provably > 0 (cheap prover, then the Reduce/CAD bridge)? */
bool  gamma_cond_pos(const AssumeCtx* ctx, const Expr* x);

/* ------------------------------------------------------------------ */
/* simp_trig_roundtrip.c                                              */
/* ------------------------------------------------------------------ */

Expr* transform_trig_roundtrip(const Expr* e);
void  simp_install_roots_of_unity_helpers(void);
Expr* simp_roots_of_unity(const Expr* e);

/* PythagSquareComplete and HalfAngle are defined alongside the
 * trig/exp roundtrip code (they share the memoised seed pattern). */
Expr* transform_pythag_square_complete(const Expr* e);
Expr* transform_halfangle(const Expr* e);

/* ------------------------------------------------------------------ */
/* simp_denest.c                                                      */
/* ------------------------------------------------------------------ */

Expr* simp_radicals(const Expr* e);
Expr* simp_denest_sqrt(const Expr* e, const AssumeCtx* ctx);
/* The denesting depth budget, a TimeConstrained unwind counter (simp_init). */
int* simp_denest_budget_counter(void);

/* Assumption-gated radical-product combine: Sqrt[a] Sqrt[b] -> Sqrt[a b] (and
 * a^(p/q) b^(p/q) -> (a b)^(p/q)) when every base is provably non-negative. */
Expr* simp_radical_combine_assuming(const Expr* e, const AssumeCtx* ctx);

/* Defined in simp_denest.c; used cross-module by simp_cuberoot.c. */
bool is_sqrt(const Expr* e);

/* ------------------------------------------------------------------ */
/* simp_cuberoot.c                                                    */
/* ------------------------------------------------------------------ */

Expr* simp_cuberoot(const Expr* e, const AssumeCtx* ctx);
/* simp_kummer.c: denest radicals r^(1/n) over the Kummer field of r's
 * radicals (r^(1/n) = c^(1/n) u, proved exactly), and solve Root objects of
 * composed binomials/quadratics in radicals.  NULL when nothing applies. */
Expr* simp_kummer_denest(const Expr* e);
Expr* simp_root_to_radicals(const Expr* e);
int   simp_kummer_depth(const Expr* e);   /* max radical nesting depth */

/* ------------------------------------------------------------------ */
/* simp_rationalize.c                                                 */
/* ------------------------------------------------------------------ */

Expr* simp_rationalize_denom(const Expr* e, const AssumeCtx* ctx);

/* ------------------------------------------------------------------ */
/* simp_algebraic.c                                                   */
/* ------------------------------------------------------------------ */

Expr* simp_algebraic(const Expr* e);

/* Used cross-module by simp_builtins.c. */
bool contains_explicit_complex(const Expr* e);

/* ------------------------------------------------------------------ */
/* simp_canon.c                                                       */
/* ------------------------------------------------------------------ */

Expr* simp_lift_common_factor(const Expr* e);
/* Nonzero while Simplify runs its approximate-number round trip: the lift
 * then needs a shared algebraic factor, never a numeric content alone, as
 * the reference leaves 2. + 2. x as it is.  A depth, registered with the
 * TimeConstrained unwind. */
extern int g_simp_inexact_depth;
Expr* canon_negate_pairs(const Expr* e);

/* Memoised wrapper used by transforms in many files. Defined in
 * simp_canon.c (the central definition; the forward declaration in
 * simp_denest.c was a duplicate). */
Expr* simp_memo_wrap(const Expr* e, const char* pseudo_head,
                     Expr* (*impl)(const Expr*));

/* ------------------------------------------------------------------ */
/* simp_trig_pi.c                                                     */
/* ------------------------------------------------------------------ */

Expr* simp_trig_pi_canon(const Expr* e);
Expr* transform_pythag_reduce(const Expr* e);
Expr* transform_pythag_canon(const Expr* e);
Expr* transform_trig_log_canon(const Expr* e, const AssumeCtx* ctx);

/* Used by simp_search.c (and the trig_roundtrip Pythag transforms in
 * simp_trig_roundtrip.c) to gate Pythag rewrites. Defined alongside
 * the rest of the Pythag transforms in simp_trig_pi.c. */
bool has_pythag_head(const Expr* e);

/* ------------------------------------------------------------------ */
/* simp_power.c                                                       */
/* ------------------------------------------------------------------ */

Expr* transform_prime_rebase(const Expr* e);
Expr* transform_power_oneify(const Expr* e);
Expr* transform_power_distribute(const Expr* e, const AssumeCtx* ctx);
Expr* transform_power_content(const Expr* e);
Expr* transform_negative_base_power(const Expr* e);
Expr* transform_radical_canon(const Expr* e);

/* Assumption-gated power->exp normalization: Power[base, exp] -> Exp[exp Log[base]]
 * when base > 0 and every single-arg Log[a] in exp has a > 0 (two-sided gate).
 * Exposes the log-power symmetry x^Log[y] = y^Log[x] so it cancels. */
Expr* transform_powbase_to_exp_assuming(const Expr* e, const AssumeCtx* ctx);

/* ------------------------------------------------------------------ */
/* simp_tan_add.c                                                     */
/* ------------------------------------------------------------------ */

Expr* transform_tan_addition(const Expr* e);

/* The complementary-angle inverse-trig identities ArcSin[u]+ArcCos[u],
 * ArcTan[u]+ArcCot[u], ArcSec[u]+ArcCsc[u] -> Pi/2. */
Expr* transform_invtrig_complement(const Expr* e);

/* ------------------------------------------------------------------ */
/* simp_logexp_abs.c                                                  */
/* ------------------------------------------------------------------ */

Expr* apply_logexp_rules(const Expr* input, const AssumeCtx* ctx);
Expr* apply_abs_rules(const Expr* input, const AssumeCtx* ctx);
Expr* apply_sqrt_of_square_rules(const Expr* input, const AssumeCtx* ctx);

/* Tree-shape probes used by the simp_search shape classifier. */
bool   contains_abs(const Expr* e);
bool   contains_log(const Expr* e);
bool   contains_power(const Expr* e);
bool   contains_plus_or_times(const Expr* e);
bool   contains_variable(const Expr* e);
bool   contains_trig_or_hyperbolic(const Expr* e);
bool   contains_exp_form(const Expr* e);
bool   contains_sqrt_of_square(const Expr* e);
size_t expr_variables_count_capped(const Expr* e, size_t cap);
bool   ctx_has_facts(const AssumeCtx* ctx);

/* ------------------------------------------------------------------ */
/* simp_search.c                                                      */
/* ------------------------------------------------------------------ */

/* Coarse shape classifier output. Used by builtin_simplify (which takes
 * a SIMP_SHAPE_RATIONAL fast-path through simp_dispatch) and by the
 * specialised pipelines inside simp_search.c. */
typedef enum {
    SIMP_SHAPE_POLYNOMIAL,
    SIMP_SHAPE_RATIONAL,
    SIMP_SHAPE_TRIG,
    SIMP_SHAPE_LOGEXP,
    SIMP_SHAPE_GENERAL
} SimpShape;

SimpShape simp_classify(const Expr* e);

Expr* simp_search(const Expr* original_input, const AssumeCtx* ctx,
                  const Expr* complexity_func);
Expr* simp_dispatch(const Expr* input, const AssumeCtx* ctx,
                    const Expr* complexity_func);

/* simp_sf_engine.c: table-driven special-function pass.  Rewrites families
 * of special functions whose shift arguments differ by integers onto a
 * basis via their recurrences, applies canonical generators, reflections
 * and pair (Wronskian) relations.  Returns NULL unless the result strictly
 * lowers the score.  Descriptor tables live in simp_bessel.c and the
 * simp_sf_*.c files; see simp_sf_engine.h. */
Expr* simp_special_functions(const Expr* input, const AssumeCtx* ctx,
                             const Expr* complexity_func);

/* Used by simp_search.c gating logic; also called from simp_bottomup.c. */
bool has_non_integer_power(const Expr* e);

/* True iff a `Power[X, Rational[p, q]]` (q >= 2) appears anywhere in e -- a
 * genuine radical, as opposed to a symbolic-exponent (a^x) or real-exponent
 * (x^1.5) power. The precise gate for the algebraic-top Together fast path. */
bool simp_has_rational_root(const Expr* e);

/* True iff a Root[...] head appears anywhere in e. A Root object is a constant
 * algebraic number that the multivariate poly engine mis-treats as a generator,
 * so the algebraic Factor/Together fast paths decline on Root-bearing inputs to
 * avoid the exponential pseudo-remainder blow-up. Defined in simp_search.c. */
bool simp_contains_root_head(const Expr* e);

/* transform_can_fire is the per-input gate used by both the heuristic
 * search and the bottom-up driver. */
bool transform_can_fire(const char* name, const Expr* e,
                        const AssumeCtx* ctx);

/* ------------------------------------------------------------------ */
/* simp_factorial.c                                                   */
/* ------------------------------------------------------------------ */

Expr* simp_factorial(const Expr* e, const AssumeCtx* ctx);
bool  contains_factorial(const Expr* e);
bool  contains_factorial_like(const Expr* e);  /* Factorial|Gamma|Pochhammer|Binomial */

/* ------------------------------------------------------------------ */
/* simp_bottomup.c                                                    */
/* ------------------------------------------------------------------ */

void        simp_memo_init(SimpMemo* m);
void        simp_memo_free(SimpMemo* m);
const Expr* simp_memo_get(SimpMemo* m, const Expr* key);
void        simp_memo_put(SimpMemo* m, const Expr* key, const Expr* value);

Expr* simp_bottomup(const Expr* input, const AssumeCtx* ctx,
                    const Expr* complexity_func, SimpMemo* memo,
                    int depth);

/* ------------------------------------------------------------------ */
/* simp_transform.c                                                   */
/* ------------------------------------------------------------------ */

/* Apply the user-supplied TransformationFunctions option's functions to
 * `expr`, returning the lowest-complexity result (scored via
 * score_with_func). `funcs` are borrowed; the result is caller-owned and
 * never NULL (worst case a copy of `expr`). */
Expr* simp_apply_transformations(const Expr* expr, Expr* const* funcs,
                                 size_t nfuncs, const Expr* complexity_func);

/* ------------------------------------------------------------------ */
/* simp_builtins.c                                                    */
/* ------------------------------------------------------------------ */

/* simp_eq_head_sym is defined here but used cross-module by
 * simp_search.c. */
bool simp_eq_head_sym(const Expr* e, const char* name);

/* is_rational_literal lives in simp_builtins.c and is consumed by many
 * of the rewriters (simp_denest.c, simp_cuberoot.c, simp_rationalize.c,
 * simp_canon.c, simp_search.c). */
bool is_rational_literal(const Expr* e);

/* Public builtins: registered from simp_init. */
Expr* builtin_simplify(Expr* res);
/* Simplify#4 univariate-inequality re-entry depth (TimeConstrained unwind). */
int* simp_ui_depth_counter(void);
int* simp_zero_factor_depth_counter(void);
int* simp_shift_depth_counter(void);
/* simp_search's exponential-form gate, restored after a TimeConstrained unwind. */
int* simp_exp_gate_slot(void);
/* Set the exponential-form gate from a Simplify call's whole input (never
 * stricter than an enclosing call's); returns the value to restore with
 * simp_exp_gate_leave.  See simp_search.c. */
int  simp_exp_gate_enter(const Expr* input);
void simp_exp_gate_leave(int saved);
int* simp_sign_bridge_depth_counter(void);   /* simp_assume.c */
Expr* builtin_simplify_count(Expr* res);
Expr* builtin_assuming(Expr* res);
Expr* builtin_element(Expr* res);

/* Element[x, dom] decision: 1 = True, 0 = False, -1 = undetermined. Defined in
 * simp_builtins.c; used cross-module by Refine (src/refine.c). */
int element_decide(const Expr* x, const char* dom, const AssumeCtx* ctx);

#endif /* MATHILDA_SIMP_INTERNAL_H */
