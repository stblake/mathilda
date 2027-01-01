#ifndef CORE_H
#define CORE_H

#include "expr.h"

// Core programming routines
Expr* builtin_length(Expr* res);

/* LeafCount-style recursive node count.  `heads = true` includes
 * function heads in the count (matching the Mathilda LeafCount[expr,
 * True] semantics); `heads = false` counts only argument leaves. */
int64_t leaf_count_internal(Expr* e, bool heads);
Expr* builtin_dimensions(Expr* res);
/* The rectangular prefix dimensions of e under head h (at most max_depth
 * levels), with no depth cap: the depth, with *dims_out a malloc'd array of
 * that many lengths (NULL for depth 0; the caller frees it) and *full whether
 * no part at the last level is itself an h-expression (e is a full array).
 * -1 when a LinkedList, NDArray or SparseArray sits inside the nest: the
 * caller's own walker handles those. */
int64_t core_nest_dims(const Expr* e, const char* h, int64_t max_depth,
                       int64_t** dims_out, bool* full);
Expr* builtin_clear(Expr* res);
Expr* builtin_unset(Expr* res);
Expr* builtin_clear_all(Expr* res);
Expr* builtin_remove(Expr* res);
Expr* builtin_protect(Expr* res);
Expr* builtin_unprotect(Expr* res);
Expr* builtin_append(Expr* res);
Expr* builtin_prepend(Expr* res);
Expr* builtin_append_to(Expr* res);
Expr* builtin_prepend_to(Expr* res);
Expr* builtin_own_values(Expr* res);
Expr* builtin_down_values(Expr* res);
Expr* builtin_sub_values(Expr* res);
#if UP_VALUES
Expr* builtin_up_values(Expr* res);
Expr* builtin_format_values(Expr* res);
Expr* builtin_n_values(Expr* res);
Expr* builtin_default_values(Expr* res);
#endif
Expr* builtin_out(Expr* res);
Expr* builtin_compoundexpression(Expr* res);
Expr* builtin_atomq(Expr* res);
Expr* builtin_identity(Expr* res);
Expr* builtin_composition(Expr* res);
Expr* builtin_right_composition(Expr* res);
Expr* builtin_inverse_function(Expr* res);
/* InverseFunction[f][y], y an inexact number: the numeric root of f[x] == y
 * (a new expression), or NULL. Borrows res. */
Expr* invfn_apply_numeric(const Expr* res);
Expr* builtin_compose_list(Expr* res);
Expr* builtin_numberq(Expr* res);
Expr* builtin_numericq(Expr* res);
/* Certified real sign of a numeric quantity: 1 with *sign in {-1, 0, 1}
 * when arg is real and its sign is proven (an exact closed form is never
 * signed from a rounded value), 0 when arg is a non-real number, -1 when
 * undecided or not a numeric quantity.  Shared by Positive / Negative /
 * NonNegative / NonPositive and UnitStep. */
int numeric_certified_real_sign(Expr* arg, int* sign);
Expr* builtin_stringq(Expr* res);
Expr* builtin_positive(Expr* res);
Expr* builtin_negative(Expr* res);
Expr* builtin_nonnegative(Expr* res);
Expr* builtin_nonpositive(Expr* res);
Expr* builtin_integerq(Expr* res);
Expr* builtin_machineintegerq(Expr* res);
Expr* builtin_rationalq(Expr* res);
Expr* builtin_complexq(Expr* res);
Expr* builtin_exactnumberq(Expr* res);
Expr* builtin_inexactnumberq(Expr* res);
Expr* builtin_valueq(Expr* res);
Expr* builtin_booleanq(Expr* res);
Expr* builtin_symbolname(Expr* res);
Expr* builtin_evenq(Expr* res);
Expr* builtin_oddq(Expr* res);
Expr* builtin_mod(Expr* res);
Expr* builtin_quotient(Expr* res);
Expr* builtin_quotientremainder(Expr* res);
Expr* builtin_level(Expr* res);
Expr* builtin_depth(Expr* res);
Expr* builtin_leafcount(Expr* res);
Expr* builtin_bytecount(Expr* res);
Expr* builtin_hash(Expr* res);
Expr* builtin_information(Expr* res);
Expr* builtin_evaluate(Expr* res);
Expr* builtin_chop(Expr* res);
Expr* builtin_clip(Expr* res);
Expr* builtin_releasehold(Expr* res);
Expr* builtin_activate(Expr* res);
Expr* builtin_tostring(Expr* res);
Expr* builtin_toexpression(Expr* res);
Expr* builtin_syntaxq(Expr* res);
Expr* builtin_symbol(Expr* res);
/* Is `name` a valid (optionally context-qualified) symbol name?  Symbol[]
 * and Unique["str"] accept only such names. */
bool symbol_name_is_valid(const char* name);
Expr* builtin_increment(Expr* res);
Expr* builtin_decrement(Expr* res);
Expr* builtin_preincrement(Expr* res);
Expr* builtin_predecrement(Expr* res);
Expr* builtin_addto(Expr* res);
Expr* builtin_subtractfrom(Expr* res);
Expr* builtin_timesby(Expr* res);
Expr* builtin_divideby(Expr* res);
Expr* builtin_time_constrained(Expr* res);
/* Internal`CPUTimeConstrained: TimeConstrained on the process-CPU clock
 * (mth_cpu_seconds), for internal budgets whose expiry decides an answer. */
Expr* builtin_cpu_time_constrained(Expr* res);

/* Cooperative wall-clock deadline check used by TimeConstrained.
 *
 * Called by evaluate()'s fixed-point loop once per rewrite iteration.
 * No-op outside any TimeConstrained call. When the effective wall-clock
 * deadline has passed, it RECORDS the timeout -- trips the outermost expired
 * TIME frame (memacct.h) -- and returns.  (It jumps only as the backstop, once a
 * recorded timeout has been ignored for a grace period.)  The evaluator's poll
 * then turns the trip into the ordinary Abort[] sentinel, which every frame
 * leaves through its own cleanup, and the TimeConstrained that owns the frame
 * consumes it.  A caller outside the evaluator (Pause, a declining C kernel)
 * just returns afterwards.  The budget is elapsed time; the SIGPROF/ITIMER_PROF
 * layer is only a CPU-time wake-up that re-checks this same deadline. This
 * check catches a budget spent idle (no CPU accrues, so no SIGPROF) and is
 * the backstop for hosts whose ITIMER_PROF is unreliable (notably WSL 1,
 * which under-counts CPU time and delivers SIGPROF many times late).
 *
 * Granularity: limited to between rewrite steps -- a single long-running
 * C builtin (e.g. FactorInteger on a large composite) cannot be aborted
 * cooperatively.  For that, SIGPROF is the backstop: TC_ASYNC_GRACE_US of CPU
 * after the deadline with the timeout still in force (and no AbortProtect
 * inside the body running), it siglongjmp's -- the one path that skips, and
 * so may leak, the C frames between it and the TimeConstrained. */
void tc_check_deadline(void);

/* CheckAbort absorbed a timeout (PropagateAborts -> False): the TIME frame is
 * spent -- it never fires again -- and the deadline is re-derived from the
 * remaining frames. */
void tc_frame_spent(int frame);

/* Register a subsystem's nesting counter (a recursion depth or a re-entry guard,
 * incremented on entry and decremented on exit) so a TimeConstrained timeout
 * restores it.  The timeout siglongjmp skips every decrement between the jump and
 * the TimeConstrained frame, which would otherwise leave the counter raised for
 * the rest of the session -- e.g. g_dsolve_depth stuck at 2, silently disabling
 * every top-level-only DSolve method in later calls.  Call once at init. */
void tc_register_unwind_counter(int* counter);

/* True on the thread that runs the evaluator (the one that installed the
 * allocation guard), and always when no guard is installed or threads are
 * off.  TimeConstrained's backstop jump, the protection depth and the TIME
 * frame are main-thread state: code that the ND maps also run on worker
 * threads (the *_d special-function ladders) asks this before it protects
 * itself or records a timeout. */
int tc_on_main_thread(void);

/* Non-jumping deadline query: true iff an active TimeConstrained deadline has
 * already passed.  Unlike tc_check_deadline it never sets tc_timed_out and never
 * siglongjmp's, so a heavy C routine can poll it and clean-return (freeing its
 * locals) instead of being unwound mid-frame.  Always false outside a
 * TimeConstrained scope. */
bool tc_deadline_passed(void);

/* Record a passed deadline (trip the TIME frame: the evaluator raises Abort[]
 * at its next poll) and return -- tc_check_deadline without its backstop
 * jump.  For C code below a builtin that noticed the deadline with
 * tc_deadline_passed and is cleaning up on the way out: a jump from there
 * skips the callers' frees. */
void tc_note_deadline(void);

/* Seconds left before the innermost active TimeConstrained deadline (0 once
 * it has passed); negative when no TimeConstrained is active.  The budget is
 * elapsed (wall-clock) time, so a blocking builtin such as Pause waits no
 * longer than this and then calls tc_check_deadline (which records it). */
double tc_deadline_remaining(void);
/* Async-jump defer for a heavy, malloc-bound method run inside TimeConstrained:
 * bracket the work with push/pop so a timeout is taken at a safe point, not
 * mid-malloc.  tc_async_region_active is a re-entry guard (see core.c). */
void tc_async_defer_push(void);
void tc_async_defer_pop(void);
int  tc_async_region_active(void);

/* Install GMP/MPFR memory functions guarded so the TimeConstrained SIGPROF
 * siglongjmp is never taken while libmalloc holds a zone lock (which would
 * leak the lock and trap the next allocation). Call once, before any GMP use;
 * core_init() does this first. */
void tc_install_alloc_guard(void);
/* Evaluate `body` (borrowed) under a recovery point with no timer: a FLINT
 * exception raised inside returns NULL with *faulted = true (and FLINT::exc
 * reported) instead of aborting the process.  Transparent to the timeout of an
 * enclosing TimeConstrained. */
Expr* tc_evaluate_fault_guarded(Expr* body, bool* faulted);
/* evaluate(body) (borrowed) under a fault recovery point, the fault turned
 * into the in-flight value it stands for once reported: General::nomem into
 * the system-exception Throw (mth_nomem_exception), General::stack and
 * FLINT::exc into the Abort[] sentinel.  For the constructs that must see a
 * fault raised anywhere inside their body -- the top level, CheckAbort, and a
 * Catch whose form matches SystemException[...] -- since the jump would
 * otherwise carry it straight past them to the innermost enclosing frame. */
Expr* tc_evaluate_unwinding_faults(Expr* body);
/* The stack-overflow backstop (stack_guard.h) owns SIGSEGV and SIGBUS.  A
 * module that wants to run on a fatal one of those (the status line restoring
 * the terminal) registers `fatal` here instead of installing its own handler,
 * which would take the signal from the backstop: it is called, with the prior
 * disposition already restored, for every fault the backstop does not
 * recover.  False when the backstop is not installed for `sig` (install a
 * handler as usual). */
bool tc_stack_backstop_chain(int sig, void (*fatal)(int));

// Initialize core builtins
void core_init(void);

/* MATHILDA_TC_SCALE: the multiplier of every time budget (core.c). */
double mth_tc_scale(void);

#endif // CORE_H
