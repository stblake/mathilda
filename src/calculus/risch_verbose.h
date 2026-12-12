/* risch_verbose.h -- the stage trace of the transcendental Risch algorithm,
 * Risch`$VerboseLevel.
 *
 * The C counterpart of Trager`$VerboseLevel (src/internal/trager/Common.m):
 *   False or 0 (the default)  nothing is printed and nothing is computed;
 *   True or 1                 one header per stage (the tower, the canonical
 *                             representation, Hermite reduction, the log part,
 *                             each Risch DE with its degree bound and case, the
 *                             certificate, the answer), with the CPU seconds
 *                             since the previous line;
 *   2                         also the intermediate objects (declining cascade
 *                             stages, weak normalisation, SPDE, the uncertain
 *                             steps of a certification scope), every value in
 *                             full.
 * A value longer than 240 characters is cut to its first 200 and its leaf count
 * below level 2.  Output is Print-style text on stdout (an opt-in trace, not a
 * message: Quiet does not silence it), indented by the trace depth of an
 * enclosing Trager/Bronstein trace, the Risch nesting depth and the tower level.
 *
 * Cost.  The level is read ONCE per entry into the algorithm (rv_enter, at the
 * builtins Integrate`RischTranscendental, Risch`ElementaryIntegralQ and
 * Risch`RischDECertified) into the global g_rv_level; every trace site is
 * guarded by RV_ON(level), a single integer comparison, and nothing is
 * formatted or allocated while it is off.  No site changes a value the
 * algorithm computes.  Both globals are registered with the TimeConstrained
 * unwind registry (a timeout that longjmps out mid-trace restores them).
 */
#ifndef MATHILDA_RISCH_VERBOSE_H
#define MATHILDA_RISCH_VERBOSE_H

#include <stdbool.h>
#include "expr.h"

extern int g_rv_level;   /* the active trace level; 0 = off */

/* The one test a trace site pays while the trace is off. */
#define RV_ON(l) (g_rv_level >= (l))

/* One entry into the algorithm: saves the outer state, reads Risch`$VerboseLevel
 * and, when on, prints the entry header with its items (label/value pairs, as
 * rv_stage).  Pair it with rv_leave on every exit. */
typedef struct { int level; int pushed; double t0; } RvFrame;
RvFrame rv_enter(const char* entry, ...);
/* The exit: prints "<entry> returns" with the value (NULL: "no answer") and,
 * at the outermost level, the total CPU seconds; restores the outer state. */
void rv_leave(RvFrame saved, const char* entry, const Expr* value);

/* One trace stage: the header "Risch: <stage>   [dt s]" indented by `extra`
 * further steps, then one line per item.  Items are (const char* label,
 * const Expr* value) pairs ended by a NULL label; a NULL value prints the
 * label alone (a text line).  Call it only under RV_ON. */
void rv_stage(int extra, const char* stage, ...);
/* The two terminators, typed for varargs: RV_TEXT as the value of a text line,
 * RV_END after the last pair. */
#define RV_TEXT ((const Expr*)0)
#define RV_END  ((const char*)0)
/* A stage whose one item is printf-formatted text. */
void rv_note(int extra, const char* stage, const char* fmt, ...);

/* Indentation for nested work inside one entry (the field integrator's
 * recursion down the tower, a Risch DE inside it): rv_push/rv_pop bracket it,
 * both no-ops while the trace is off. */
void rv_push(void);
void rv_pop(void);

/* One cascade stage (RT_STAGE): its contents indented beneath it.  At level 1
 * its header is printed only when something inside prints (a stage that
 * declines silently leaves no line), and its answer always; at level 2 every
 * stage tried and declined is printed. */
typedef struct { unsigned long lines; const char* pending; int pending_depth; int pushed; } RvStageMark;
RvStageMark rv_stage_begin(const char* fn);
void rv_stage_end(RvStageMark m, const char* fn, const Expr* r);

/* The certificate of non-elementarity a run raised, recorded where it is
 * raised (rt_dec_nonelem_why) so the verdict can name it; NULL if none. */
void rv_cert(const char* reason);
const char* rv_cert_reason(void);

/* The differential tower (risch_tower.h): every monomial t_i with its kind,
 * kernel and derivative, the eliminated members, and the structure theorem's
 * verdict on their independence.  T is a const RtTower*. */
void rv_tower(const void* T, const Expr* x, const char* what);

/* The human name of a cascade stage function (RT_STAGE), or the name itself. */
const char* rv_stage_name(const char* fn);

void risch_verbose_init(void);

#endif /* MATHILDA_RISCH_VERBOSE_H */
