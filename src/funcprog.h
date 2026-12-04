
#ifndef FUNCPROG_H
#define FUNCPROG_H

#include "expr.h"

Expr* builtin_apply(Expr* res);
Expr* builtin_map(Expr* res);
Expr* builtin_mapindexed(Expr* res);
Expr* builtin_mapthread(Expr* res);
Expr* builtin_map_all(Expr* res);
Expr* builtin_map_at(Expr* res);
Expr* builtin_nest(Expr* res);
Expr* builtin_nestlist(Expr* res);
Expr* builtin_nestwhile(Expr* res);
Expr* builtin_nestwhilelist(Expr* res);
Expr* builtin_fixedpointlist(Expr* res);
Expr* builtin_fixedpoint(Expr* res);
Expr* builtin_fold(Expr* res);
Expr* builtin_foldlist(Expr* res);
Expr* builtin_select(Expr* res);
Expr* builtin_select_first(Expr* res);
Expr* builtin_takewhile(Expr* res);
Expr* builtin_lengthwhile(Expr* res);
Expr* builtin_scan(Expr* res);
Expr* builtin_catch(Expr* res);
Expr* builtin_throw(Expr* res);
Expr* builtin_abort(Expr* res);
Expr* builtin_checkabort(Expr* res);
Expr* builtin_abortprotect(Expr* res);
void abort_init(void);
/* Current AbortProtect nesting depth (0 outside every AbortProtect). */
int abort_protect_depth(void);
/* An AbortProtect region for a C kernel that runs NO evaluator code and polls
 * tc_deadline_passed itself: TimeConstrained's asynchronous backstop then never
 * unwinds through its frames (which would leak every allocation it holds; a
 * FLINT polynomial product can outlast the 50 ms grace), and the timeout is
 * taken cooperatively when the kernel returns.  Pair every push with a pop;
 * the depth is on the unwind-counter registry. */
void abort_protect_push(void);
void abort_protect_pop(void);
Expr* builtin_goto(Expr* res);
Expr* builtin_label(Expr* res);
Expr* builtin_all_true(Expr* res);
Expr* builtin_any_true(Expr* res);
Expr* builtin_none_true(Expr* res);
Expr* builtin_through(Expr* res);
Expr* builtin_thread(Expr* res);
Expr* builtin_freeq(Expr* res);
Expr* builtin_distribute(Expr* res);

#include <stdbool.h>
#include <stdint.h>
/* The shared level-specification parser (n, Infinity, All, {n}, {n1, n2};
 * each bound an integer -- int64 or BigInt -- or +/-Infinity, stored clamped
 * to +/-MTH_LEVEL_INF): true and the bounds set, or false for anything else.
 * A bound >= 0 is a level, a bound < 0 a depth.  mth_level_spec_message
 * emits Head::level for a spec it rejected. */
#define MTH_LEVEL_INF 1000000
bool mth_level_spec_parse(const Expr* ls, int64_t* min, int64_t* max);
void mth_level_spec_message(const char* head, const Expr* ls);

#endif

Expr* builtin_inner(Expr* res);
Expr* builtin_outer(Expr* res);
Expr* builtin_tuples(Expr* res);
Expr* builtin_permutations(Expr* res);
Expr* builtin_permute(Expr* res);
Expr* builtin_signature(Expr* res);
