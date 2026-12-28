/* simp_stats.h -- per-stage counters and CPU time for Simplify (diagnostics only).
 *
 * Simplify is a first-winner chain of stages (builtin_simplify_core) over a bottom-up
 * descent whose every node runs simp_dispatch's own chain.  When a call is slow or
 * misses a zero, the question is WHICH stage spent the time and WHICH produced the
 * answer; $SimplifyDebug's per-transform trace cannot answer it at scale.  These
 * counters can: the Simplify testbed (tools/simplify_testbed/) reads them after every
 * case through Internal`SimplifyStats[].
 *
 * Off by default.  They are switched on by the environment variable
 * MATHILDA_SIMP_STATS=1 (read once at init) or Internal`SimplifyStatsReset[True].
 * When off, every hook is one predictable branch on a global flag: no clock read.
 *
 * CPU times are INCLUSIVE: a stage that recurses into simp_dispatch (the algebraic
 * field re-dispatching its result, the bottom-up descent) is charged for the work
 * done beneath it, so the times of nested stages do not add up to the total.
 * "calls" counts entries and "wins" the entries that returned a result.  The top-level
 * winner is the core-chain stage whose result the outermost Simplify returned, and
 * "post" marks a post-pass that turned a non-zero chain result into 0.  Entries
 * still open when the counters are read -- the stages an abort (TimeConstrained)
 * unwound out of -- are listed under "Open", outermost first, with their CPU so
 * far: for a timeout, they name the stage that ran out the clock. */
#ifndef MATHILDA_SIMP_STATS_H
#define MATHILDA_SIMP_STATS_H

#include <stdbool.h>
#include <stdint.h>

/* X(name, label): the stages, in the order they are reported. */
#define SIMP_STAGES(X)                                         \
    X(SS_CORE,            "Core")                              \
    X(SS_CONSTFIELD_PRE,  "ConstantFieldPre")                  \
    X(SS_CONSTFIELD_TRIG, "ConstantFieldTrig")                 \
    X(SS_TRIG_MULTIANGLE, "TrigMultipleAngle")                 \
    X(SS_INNER_RADICAL,   "InnerRadical")                      \
    X(SS_RATIONAL_TOP,    "RationalTop")                       \
    X(SS_TRIGEXP_VANISH,  "TrigExpVanish")                     \
    X(SS_NESTED_CF,       "NestedConstantField")               \
    X(SS_ALGFIELD_TOP,    "AlgebraicFieldTop")                 \
    X(SS_TOGETHER_EXT,    "TogetherExtension")                 \
    X(SS_TRIG_RATIONAL,   "TrigRationalTop")                   \
    X(SS_TRIG_SHIFTED,    "TrigRationalShifted")               \
    X(SS_ATOMS_ZERO,      "AlgebraicAtomsZero")                \
    X(SS_BOTTOMUP_TOP,    "BottomUpTop")                       \
    X(SS_ZERO_FACTOR,     "ZeroFactor")                        \
    X(SS_POST,            "PostPasses")                        \
    X(SS_DISPATCH,        "Dispatch")                          \
    X(SS_D_SPLIT,         "DispatchSplit")                     \
    X(SS_D_ALGFIELD,      "DispatchAlgebraicField")            \
    X(SS_D_RADRAT,        "DispatchRadicalRational")           \
    X(SS_D_SFENGINE,      "DispatchSpecialFunctions")          \
    X(SS_P_POLYNOMIAL,    "PipelinePolynomial")                \
    X(SS_P_RATIONAL,      "PipelineRational")                  \
    X(SS_P_LOGEXP,        "PipelineLogExp")                    \
    X(SS_P_TRIG,          "PipelineTrig")                      \
    X(SS_P_GENERAL,       "PipelineGeneral")

#define SIMP_STAGE_ENUM(id, label) id,
typedef enum { SIMP_STAGES(SIMP_STAGE_ENUM) SS_COUNT } SimpStage;
#undef SIMP_STAGE_ENUM

extern bool g_simp_stats_on;

/* Begin an entry of stage `s`: the CPU clock when stats are on, else 0 (no clock
 * read).  The entry stays OPEN until simp_stats_note closes it, so a stage a
 * TimeConstrained abort unwinds out of is still reported ("Open"). */
double simp_stats_t0(SimpStage s);
/* Close the entry of `s` begun at t0 and charge it; won = it returned a result. */
void simp_stats_note(SimpStage s, double t0, bool won);
/* The outermost Simplify's winning chain stage, and whether a post-pass made it 0. */
void simp_stats_winner(SimpStage s, bool post_made_zero);
/* Depth of builtin_simplify_core, so only the outermost call records a winner. */
int* simp_stats_depth_counter(void);

void simp_stats_init(void);

/* SS_TIMED(stage, var, call): var = call, charged to `stage`; the value is var.  An
 * expression, so it can stand in an if / else-if condition.  Needs a local
 * `double ss_t;` (a local, not a static: `call` may recurse into another stage). */
#define SS_TIMED(stage, var, call) \
    (ss_t = simp_stats_t0(stage), (var) = (call), simp_stats_note((stage), ss_t, (var) != NULL), (var))
/* SS_RUN: the same, as a statement. */
#define SS_RUN(stage, var, call) \
    do { ss_t = simp_stats_t0(stage); (var) = (call); simp_stats_note((stage), ss_t, (var) != NULL); } while (0)

#endif
