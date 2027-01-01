/* Mathilda — autocompile: a thin adapter that lets numeric builtins (Plot,
 * NIntegrate, FindRoot, Table, ...) transparently compile a held body once and
 * evaluate it at many machine-number sample points via the bytecode VM instead
 * of running the full symbolic evaluator per point.
 *
 * Contract: `autocompile_new` returns NULL when the body is outside the
 * compilable subset — the caller then keeps using its interpreter path.  When
 * it succeeds, the compiled result agrees with the interpreter to machine
 * precision at every point where the compiled program returns a finite value.
 * A compiled REAL program returns `false` (non-finite) exactly where the
 * interpreter would instead produce a complex or singular value; callers that
 * need that contribution (integrals, roots) fall back to the interpreter at that
 * point, while callers that exclude non-real points (Plot) simply drop it.
 *
 * All inputs are real doubles.  A body that is genuinely complex-valued for real
 * inputs (e.g. contains an explicit I) compiles to a complex program and is read
 * via autocompiled_eval_complex.
 */
#ifndef MATHILDA_AUTOCOMPILE_H
#define MATHILDA_AUTOCOMPILE_H

#include <stdbool.h>
#include <stddef.h>
#include "../expr.h"
/* Deliberately does NOT include <complex.h> or compile.h: `double _Complex` is a
 * built-in C99 type needing no header, so including this file does not leak the
 * <complex.h> `I` macro into callers (which would clash with any identifier
 * named `I`, e.g. in plot3d.c). */

typedef struct AutoCompiled AutoCompiled;

/* Master switch, mirroring the user-visible $AutoCompilation. Defaults on; off
 * when the environment sets MATHILDA_NO_AUTOCOMPILE (read once, lazily) or the
 * user assigns $AutoCompilation = False.
 *
 * Auto-compilation is invisible by construction -- Plot, Table, NIntegrate and
 * friends compile behind the caller's back purely as an optimisation, and the
 * compiled answer is contracted to agree with the interpreter's. So the switch
 * is not there to change behaviour but to make the two paths comparable: a
 * differential run flips it and diffs, and a user who suspects the compiled path
 * has it wrong can turn it off and confirm in one line. */
bool autocompile_enabled(void);
void autocompile_set_enabled(bool on);

/* Compile `body` (borrowed) as a function of `nvars` variable symbols (borrowed
 * EXPR_SYMBOL nodes — e.g. the plot / integration / iteration variable).  All
 * inputs are typed CT_REAL.  Returns NULL if the body does not compile or any
 * var is not a symbol. */
AutoCompiled* autocompile_new(const Expr* body, const Expr* const* vars, size_t nvars);

/* autocompile_new for values handed back as they are (Table elements, Outer
 * cells): branches of different types and the heads whose interpreter answer
 * can be an exact Integer for a Real argument refuse (COMPILE_STRICT_JOIN). */
AutoCompiled* autocompile_new_exact(const Expr* body, const Expr* const* vars, size_t nvars);

/* As autocompile_new, but the variables are declared CT_COMPLEX — the program
 * takes complex INPUTS, not merely a complex result.  For samplers whose
 * variable ranges over a region of the plane rather than an interval
 * (ComplexPlot), where binding a real and hoping for a complex answer would be
 * the wrong function.
 *
 * Compiles a strictly smaller set of bodies than the real version: a head needs
 * a complex kernel, not just a real one, and many special functions have only
 * the latter (see NUMERIC_FUNCTION_MISSING.md).  Read it back with
 * autocompiled_eval_z. */
AutoCompiled* autocompile_new_z(const Expr* body, const Expr* const* vars, size_t nvars);

/* As autocompile_new, but compiles the body in MPFR at `prec_bits` bits (real
 * inputs), for a sampler running at a high WorkingPrecision.  The compilable
 * subset is the arbitrary-precision one (straight-line arithmetic + elementary
 * functions; see docs/design/compile-arbitrary-precision.md).  Returns NULL for
 * prec_bits <= 0 (use autocompile_new for the machine path) or a non-compilable
 * body.  Read back with autocompiled_eval_mpfr. */
AutoCompiled* autocompile_new_prec(const Expr* body, const Expr* const* vars,
                                   size_t nvars, long prec_bits);

/* As autocompile_new_prec, but the variables are declared COMPLEX (MPFR): the
 * program takes complex INPUTS at `prec_bits` bits.  For a sampler that evaluates
 * the body on a contour in the plane at high precision (e.g. NSum's
 * Euler–Maclaurin derivative-by-Cauchy step).  Compiles a strictly smaller set of
 * bodies than the real version (a head needs a complex ncpx kernel).  Read back
 * with autocompiled_eval_mpfr, passing Complex[MPFR,MPFR] / real sample points. */
AutoCompiled* autocompile_new_prec_z(const Expr* body, const Expr* const* vars,
                                     size_t nvars, long prec_bits);

/* Evaluate a program built by autocompile_new_prec at the numeric sample points
 * `xs[nvars]` (each an EXPR_MPFR / Integer / Real / Rational, borrowed).  Returns
 * a freshly allocated result Expr (EXPR_MPFR, or Complex[MPFR,MPFR]) the caller
 * owns, or NULL when the caller should interpret this point (non-finite result,
 * or a non-managed program). */
Expr* autocompiled_eval_mpfr(const AutoCompiled* ac, const Expr* const* xs);

size_t autocompiled_num_vars(const AutoCompiled* ac);

/* True when the program has an all-real SIGNATURE and a CT_REAL result type, so
 * every value it produces is a machine real and autocompiled_eval_boxed can only
 * ever return expr_new_real(...) or NULL.
 *
 * The gate a collection builtin needs before filling a float64 buffer directly:
 * without it a body like If[p, 1, 2] or a complex-valued one would have its
 * element HEADS changed by the buffer (Integer or Complex becoming Real), which
 * is user-visible. A `false` result still means "fall back for this element",
 * so a producer using this must handle abandonment, not assume success. */
bool autocompiled_result_is_real(const AutoCompiled* ac);

/* Evaluate at real inputs xs[nvars].  Writes a real *out and returns true, or
 * returns false when the result is non-finite OR not real-valued (a complex
 * result with nonzero imaginary part).  Callers that only handle reals treat
 * false as "no usable value at this point". */
bool autocompiled_eval_real(const AutoCompiled* ac, const double* xs, double* out);

/* Evaluate at real inputs xs[nvars] → complex *out (a real/integer result is
 * returned with zero imaginary part).  Returns false only on a non-finite
 * result. */
bool autocompiled_eval_complex(const AutoCompiled* ac, const double* xs, double _Complex* out);

/* Evaluate at real inputs xs[nvars] → a freshly allocated Expr of the result's
 * own type, or NULL when the caller should fall back to the interpreter for this
 * point.  Unlike autocompiled_eval_real this does NOT flatten an integer result
 * to a double: a body like If[p, 1, 2] yields Integer 1, matching the
 * interpreter exactly.  For collection builtins (Table) where the element type
 * is user-visible, prefer this over autocompiled_eval_real. */
Expr* autocompiled_eval_boxed(const AutoCompiled* ac, const double* xs);

/* Integer-argument programs, for exact (machine Integer) iterators.  Compiled
 * under the DownValue JIT's exactness rules (COMPILE_EXACT_INTS |
 * COMPILE_STRICT_JOIN), so a body that compiles answers exactly as the
 * interpreter does at Integer inputs: Sin[i] and i/2 refuse, Sin[0.001 i] and
 * i^2 compile.  NULL when the body does not compile.
 *   autocompiled_eval_boxed_i: an Expr of the result's own type, or NULL to
 *     interpret this point (overflow, non-finite, Boolean result, ...).
 *   autocompiled_eval_real_i: a finite Real result only (packed buffers).
 *   autocompiled_int_result_is_real: the program's result type is Real, so
 *     every element it answers is a machine Real (a packed buffer can hold it). */
AutoCompiled* autocompile_new_int(const Expr* body, const Expr* const* vars, size_t nvars);
Expr* autocompiled_eval_boxed_i(const AutoCompiled* ac, const int64_t* xs);
bool  autocompiled_eval_real_i(const AutoCompiled* ac, const int64_t* xs, double* out);
bool  autocompiled_int_result_is_real(const AutoCompiled* ac);
/* An Integer result straight into an int64 (an Integer-typed program); false
 * on a decline (overflow, a domain the interpreter answers otherwise). */
bool  autocompiled_eval_int_i(const AutoCompiled* ac, const int64_t* xs, int64_t* out);
bool  autocompiled_int_result_is_int(const AutoCompiled* ac);

/* Evaluate a program built by autocompile_new_z at complex inputs zs[nvars].
 * Returns false on a non-finite result, or if `ac` is a real-argument program.
 * (Contrast autocompiled_eval_complex, whose INPUTS are real and only whose
 * result may be complex.) */
bool autocompiled_eval_z(const AutoCompiled* ac, const double _Complex* zs,
                         double _Complex* out);

/* Compile a CLOSED (zero-variable) scalar expression, evaluate it once, and
 * return the boxed machine-number result — the one-shot cousin of
 * autocompiled_eval_boxed, with no AutoCompiled handle to keep or free.
 *
 * Used by the finite Sum[]/Product[] builtins: a whole
 * Sum[body, {i, lo, hi}] with integer bounds has no free variable, so the
 * compiler lowers it to a single machine-accumulation loop returning the scalar
 * total (compile_emit_ctrl.c) — far cheaper than the interpreter's
 * evaluate()-per-term enumeration.
 *
 * Returns NULL when auto-compilation is off, the expression is outside the
 * compilable subset, or the result is non-finite.  It ALSO returns NULL unless
 * the result type is CT_REAL or CT_COMPLEX: an exact CT_INT total (e.g. a sum of
 * integers) must stay on the interpreter to remain exact bignum, never a wrapped
 * machine int.  The caller keeps its existing (exact / enumerated / held) path
 * on NULL. */
Expr* autocompile_eval_closed(const Expr* expr);

/* Run a whole Do / While / For loop compiled when its body works on a GLOBAL
 * LinkedList (`ll = LinkedList[]; Do[AppendTo[ll, N[i]], {i, 10^6}]`).
 *
 * The numeric loop path (numloop) declines such a body: it is not a block of
 * numeric assignments. The general compiler lowers it, but only as ONE program
 * that runs the loop to the end -- that is the condition under which mutating a
 * folded global list is sound (COMPILE_LL_MUTATE_GLOBALS; compile_llist.c): if
 * the run fails, the undo frame puts every list back and the interpreter runs
 * the loop instead, so the loop's effect happens exactly once either way.
 *
 * `loop` is the loop call itself (borrowed). Returns Null after a compiled run,
 * NULL when the body names no global list, does not compile, or the run fails
 * (the caller then interprets). A global list that is still empty has no
 * element type yet: Real, Integer and Complex are tried in turn. */
Expr* autocompile_run_closed_stmt(const Expr* loop);
/* Loops autocompile_run_closed_stmt has run compiled since startup (tests). */
long  autocompile_closed_stmt_runs(void);

void autocompiled_free(AutoCompiled* ac);

/* Stopping a loop that runs a compiled program once per element.
 *
 * Each autocompiled_eval_* call is a separate VM run with no back edge, so the
 * VM's own poll never fires, and the loop around it (Table's fill, Map over a
 * packed buffer) reaches no evaluator step either.  A TimeConstrained deadline,
 * a MemoryConstrained trip or a Ctrl-C would then be ignored until the
 * asynchronous backstop unwinds the whole builtin by siglongjmp, 50 ms of CPU
 * later -- leaking its packed result buffer, the compiled program and every
 * element built so far (Table[BesselJ[0.3 + 0.1 k, 1.5 + k], {k, 10^7}] lost
 * 80 MB per timeout).  Such a loop asks AUTOCOMPILE_STOP_DUE() once per
 * element, and when it answers true frees everything it holds and returns
 * autocompile_stop_result() -- never NULL, which would start the interpreter
 * on the same work, and never another route.
 *
 * The poll is a countdown: one decrement per element, and a real poll
 * (autocompile_poll) only when it reaches zero.  The stride adapts to the
 * element cost so a poll falls about every millisecond: up to 256 elements of
 * a cheap body (k^2: a clock read per ~2 us of work), down to every element
 * of one that costs a millisecond (a large-order Bessel function).  A fixed
 * stride of 256 let 256 such elements run 50 ms past the deadline, and the
 * backstop fired anyway.  Main thread only. */
extern unsigned g_autocompile_poll_countdown;
#define AUTOCOMPILE_STOP_DUE() (--g_autocompile_poll_countdown == 0u && autocompile_poll())
/* The countdown's slow half: re-arm it for the measured element cost, then
 * answer autocompile_stop_requested(). */
bool  autocompile_poll(void);
/* tc_deadline_passed(): a timeout, a MemoryConstrained trip or an interrupt is
 * pending. */
bool  autocompile_stop_requested(void);
/* Record the timeout (so the TIME frame is tripped, without the backstop jump)
 * and return the in-flight Abort[] sentinel for the builtin to hand back. */
Expr* autocompile_stop_result(void);

/* Diagnostic counters since startup, for tests and the coverage audit: bodies
 * whose arbitrary-precision (autocompile_new_prec / _prec_z) compilation bailed
 * to the interpreter, and autocompiled_eval_mpfr calls that declined a point
 * (so the caller interpreted it).  Plain globals: diagnostic only. */
void autocompile_prec_stats(long* compile_bails, long* eval_declines);

/* Entry points evaluated as their Table/Do definition (autocompile.c). */
const char* autocompile_iter_name(int k);            /* fresh iterator k = 1, 2, 3 */
bool autocompile_fn_head_ok(const Expr* f);          /* a head that does not hold */
bool autocompile_machine_vector(const Expr* e, size_t* n);
bool autocompile_machine_matrix(const Expr* e, size_t* n1, size_t* n2);
/* Table[body, {k1, n1}, ...] (Do when as_do), evaluated; takes body; NULL
 * when there are too few elements to bother. */
Expr* autocompile_eval_table(Expr* body, int nd, const size_t* n, bool as_do);

/* A closed expression compiled under the exactness rules and run once; its
 * machine value (number or packed array), or NULL for the interpreter. */
Expr* autocompile_eval_closed_exact(const Expr* expr);

/* autocompiled_eval_real for a field sample: an absorbed infinity is kept. */
bool autocompiled_eval_real_sample(const AutoCompiled* ac, const double* xs, double* out);

#endif /* MATHILDA_AUTOCOMPILE_H */
