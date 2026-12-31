/* Mathilda — Compile[]: numeric compiler engine (scalar core).
 *
 * Compiles a numeric Expr body, as a function of declared-typed argument
 * symbols, into a typed register-machine program that evaluates over raw machine
 * numbers with NO Expr allocation and NO runtime type dispatch (the opcode
 * carries the type; a Real add is one instruction).  Any construct outside the
 * compilable subset makes compilation bail (returns NULL); the caller keeps
 * using the symbolic interpreter.  This is the reusable substrate for NDSolve,
 * Plot, NIntegrate, a user-facing Compile[], etc.  See docs/design/compile.md.
 *
 * Scope of this module: scalar lattice Bool/Int/Real/Complex with arithmetic,
 * comparisons, boolean logic, elementary + special-function kernels, control
 * flow and procedural constructs (M0–M2), plus rank-1 machine arrays delegating
 * to the NDArray subsystem (M3a).  Rank >= 2, Dot/Part, and array locals are
 * later milestones.
 */
#ifndef MATHILDA_COMPILE_H
#define MATHILDA_COMPILE_H

#include <stdbool.h>
#include <stddef.h>
#include <complex.h>
#include "../expr.h"

/* Type lattice.
 *
 * Scalars occupy 0..3, ordered by widening (Bool is not numeric).  Array types
 * (M3) are packed into the same integer above CT_ARR as
 * `CT_ARR + 4*(rank-1) + elem`, so every field that already carries a
 * CompileType — infer_type's result, a register's static type, the declared
 * argument types — carries array types with no parallel plumbing, and the
 * scalar comparisons `t == CT_REAL` / `t < CT_REAL` keep their meanings.
 *
 * CT_ERR is the "no common type" sentinel.  Keeping it in the enum forces a
 * signed underlying type, so both the `(int)t < 0` error checks and the
 * `(int)t >= CT_ARR` array test are well defined. */
typedef enum {
    CT_ERR     = -1,
    CT_BOOL    = 0,
    CT_INT     = 1,
    CT_REAL    = 2,
    CT_COMPLEX = 3,
    CT_ARR     = 4       /* == CT_ARRAY(CT_BOOL, 1); first array encoding */
} CompileType;

/* Highest rank the packed encoding supports (M3a implements rank 1 only). */
#define CT_MAX_RANK 8
#define CT_ARRAY(elem, rank) ((CompileType)((int)CT_ARR + 4 * ((rank) - 1) + (int)(elem)))
/* Array encodings occupy [CT_ARR, CT_ASSOC); the tightened test keeps CT_ASSOC
 * (a read-only Association parameter bag, B1) from being mis-read as an array. */
#define CT_IS_ARRAY(t)       ((int)(t) >= (int)CT_ARR && (int)(t) < (int)CT_ASSOC)
#define CT_ELEM(t)           ((CompileType)(((int)(t) - (int)CT_ARR) & 3))
#define CT_RANK(t)           ((((int)(t) - (int)CT_ARR) >> 2) + 1)

/* Read-only Association parameter bag (Compile[] B1). Encoded ABOVE every array
 * rank as `CT_ASSOC + value_elem` (value element type in the low 2 bits), so the
 * scalar comparisons and the array test above stay well defined and an
 * association never aliases an array encoding. The bag is a BORROWED handle: the
 * program reads it (Lookup/KeyExistsQ/Length/Values) and never frees it, exactly
 * like a borrowed argument array. */
#define CT_ASSOC             ((CompileType)((int)CT_ARR + 4 * CT_MAX_RANK))   /* = 36 */
#define CT_ASSOC_TYPE(elem)  ((CompileType)((int)CT_ASSOC + (int)(elem)))
#define CT_IS_ASSOC(t)       ((int)(t) >= (int)CT_ASSOC && (int)(t) < (int)CT_ASSOC + 4)
#define CT_ASSOC_VALTYPE(t)  ((CompileType)(((int)(t) - (int)CT_ASSOC) & 3))

/* Arbitrary-precision SCALAR types (opt-in; see docs/design/compile-arbitrary-precision.md).
 *
 * Placed ABOVE the whole array/assoc encoding window [4,40) so array/assoc math
 * is untouched, and — critically — so every existing machine scalar gate
 * (`t == CT_REAL`, `t < CT_REAL`, `t <= CT_COMPLEX`, CT_IS_ARRAY, CT_IS_ASSOC)
 * already REJECTS a managed type: each machine fast path bails on one until
 * explicitly taught, so managed handling is purely additive and the machine path
 * never changes meaning.  A managed register's value is not a machine number in a
 * Slot but an INDEX into the per-call managed container arena (mpz_t / mpfr_t /
 * ncpx); see compile.c. */
#define CT_BIGINT            ((CompileType)40)   /* GMP mpz_t                */
#define CT_BIGREAL           ((CompileType)41)   /* MPFR mpfr_t             */
#define CT_BIGCOMPLEX        ((CompileType)42)   /* ncpx = { mpfr_t re,im } */
#define CT_IS_MANAGED(t)     ((int)(t) >= (int)CT_BIGINT && (int)(t) <= (int)CT_BIGCOMPLEX)

/* A LinkedList handle (src/linkedlist.h) whose elements are machine numbers of
 * one kind: `CT_LLIST + elem` with elem CT_INT, CT_REAL or CT_COMPLEX in the low
 * two bits (elem CT_BOOL, 44, is the parser's "element type not given yet"
 * marker and never reaches the emitter).  Above the managed window, so every
 * scalar, array, association and managed gate already rejects it.
 *
 * The register holds the EXPR_LINKEDLIST node in `.arr`: OWNED in the array
 * bank (a list the body created, a Module local, a retained reference to an
 * argument or a folded global), BORROWED in an argument register.  The list has
 * REFERENCE semantics in the interpreter, and the compiled code keeps them:
 * `b = a` retains the same list, mutation is in place, and a list passed in is
 * the caller's own object.  See compile_llist.c. */
#define CT_LLIST             ((CompileType)44)
#define CT_LLIST_TYPE(elem)  ((CompileType)((int)CT_LLIST + (int)(elem)))
#define CT_IS_LLIST(t)       ((int)(t) >= (int)CT_LLIST && (int)(t) < (int)CT_LLIST + 4)
#define CT_LLIST_ELEM(t)     ((CompileType)(((int)(t) - (int)CT_LLIST) & 3))
/* A PVector (src/pvec.h): a persistent, immutable VALUE vector of machine
 * Integers or Reals (one kind per vector).  `CT_PVEC + elem` with elem CT_INT or
 * CT_REAL in the low two bits (elem CT_BOOL, 48, is the parser's "element type
 * not given yet" marker and never reaches the emitter).  Like a LinkedList the
 * register holds an EXPR_PVEC node in `.arr` (OWNED in the array bank, BORROWED
 * in an argument register), but with VALUE semantics: an update yields a new
 * vector and every other holder of the old one keeps it, so there is no undo
 * log and no aliasing hazard.  See compile_pvec.c. */
#define CT_PVEC              ((CompileType)48)
#define CT_PVEC_TYPE(elem)   ((CompileType)((int)CT_PVEC + (int)(elem)))
#define CT_IS_PVEC(t)        ((int)(t) >= (int)CT_PVEC && (int)(t) < (int)CT_PVEC + 4)
#define CT_PVEC_ELEM(t)      ((CompileType)(((int)(t) - (int)CT_PVEC) & 3))
/* A value held through a handle in `.arr` rather than in the Slot itself. */
#define CT_NOT_SCALAR(t)     (CT_IS_ARRAY(t) || CT_IS_PVEC(t))
/* Every handle kind is one row of the CompileHandleOps registry
 * (handle_ops.h), which also answers the per-kind questions the shared sites
 * used to ask by hand; the CT_IS_* windows above remain the encoding itself. */
struct CompileHandleOps;
const struct CompileHandleOps* ct_handle_ops(CompileType t);
#define CT_IS_HANDLE(t)      (ct_handle_ops(t) != NULL)

/* A boxed value (compile-time-known type).  For an array type `a` holds an
 * EXPR_NDARRAY node: BORROWED when passed in as an argument (the program never
 * frees an argument array), OWNED by the caller when returned as a result. */
typedef struct {
    CompileType type;
    union { long long i; double r; double _Complex z; unsigned char b; Expr* a; } v;
} CompileValue;

typedef struct CompiledProgram CompiledProgram;

/* Compile `body` (borrowed) as a function of `nargs` argument symbols with the
 * given interned names and declared types.  Returns NULL if any construct is not
 * compilable (caller falls back to the interpreter) -- or when automatic
 * compilation is off: compile_expr / compile_expr_ex are the entry points for
 * builtins that compile on their own initiative, and honour $AutoCompilation /
 * MATHILDA_NO_AUTOCOMPILE; compile_expr_prec is not gated.  The result is independent
 * of `body` and must be freed with compiled_free.  An argument may be declared
 * `CT_ARRAY(elem, 1)` — a rank-1 machine vector supplied as an EXPR_NDARRAY. */
CompiledProgram* compile_expr(const Expr* body,
                              const char* const* arg_names,
                              const CompileType* arg_types, size_t nargs);

/* Compile-time folding of non-argument symbols that currently hold a machine
 * number as their OwnValue (e.g. the outer iteration variable of a nested
 * Table, which the interpreter binds through the symbol table).  Without it such
 * a symbol is simply uncompilable and the whole body bails.
 *
 * ONLY for programs whose lifetime ends before the symbol can be reassigned —
 * i.e. the throwaway programs built by autocompile.{c,h} inside a single builtin
 * call.  A user `Compile[]` object outlives its defining scope, so it must NOT
 * fold: it keeps the bail-to-interpreter behaviour, which stays correct however
 * the global is later redefined. */
#define COMPILE_FOLD_GLOBALS 0x1u

/* Skip the bytecode optimiser (constant folding, CSE, copy propagation, dead-code
 * elimination, loop-invariant code motion).  For A/B testing only: the optimiser
 * is required to be result-preserving, so any body that answers differently with
 * and without this flag is a bug in a pass. */
#define COMPILE_NO_OPT       0x2u

/* Turn OFF elementwise fusion, which is otherwise on.
 *
 * Fusion strip-mines an elementwise array chain into ONE pass over the buffers —
 * each opcode processing a tile of VBLOCK elements in a vectorisable C loop —
 * instead of delegating each operation to the NDArray layer, which makes one
 * full-length pass and allocates one temporary buffer per operation.
 *
 * Measured at -O3, length 65536: `v^2 + 2 v + 1` is 3.8x faster fused (2.3 vs
 * 8.9 ns/element) and `Total[v + v v]` 2.4x.  A body dominated by libm
 * (`Total[Sin[v] Exp[-v] + Sqrt[v]]`) comes out even, because there the
 * per-element transcendental cost swamps both the dispatch and the buffer
 * traffic — fusion never loses, it just cannot help there.
 *
 * For A/B measurement only.  Rank > 1 does not depend on this either way: the
 * delegated NDArray path is already rank-general. */
#define COMPILE_NO_FUSE      0x4u

CompiledProgram* compile_expr_ex(const Expr* body,
                                 const char* const* arg_names,
                                 const CompileType* arg_types, size_t nargs,
                                 unsigned flags);

/* Allow integer-typed registers to be GMP bignums instead of int64 (the
 * overflow-bail is replaced by exact arithmetic).  Opt-in via Compile[]'s
 * "BigIntegers" -> True.  Independent of prec_bits (integers have no precision).
 * Never inferred: the compiler cannot know at compile time whether an int64
 * register overflows, so bignum is a user-requested type, not an autocompile
 * feature. */
#define COMPILE_BIGINT       0x40u

/* Compile with an arbitrary-precision working precision.  `prec_bits == 0` is
 * the ordinary machine path (identical to compile_expr_ex).  `prec_bits > 0`
 * makes real/complex scalars MPFR at that many bits — one FIXED precision for
 * the whole program (see docs/design/compile-arbitrary-precision.md §5), which
 * sidesteps precision-contagion and lets the container arena stay warm.  The
 * COMPILE_BIGINT flag independently turns integer scalars into GMP bignums.
 * compile_expr / compile_expr_ex delegate here with prec_bits = 0. */
CompiledProgram* compile_expr_prec(const Expr* body,
                                   const char* const* arg_names,
                                   const CompileType* arg_types, size_t nargs,
                                   unsigned flags, long prec_bits);

/* Working precision (in MPFR bits) baked into this program, or 0 for a machine
 * program.  Used by the boxing boundary and by autocompile read-back. */
long compiled_prec_bits(const CompiledProgram* p);

/* Why the most recent compile_expr[_ex] call bailed.
 *
 * A bail is otherwise invisible: the caller quietly interprets, the answer is
 * still correct, and the only symptom is being 10-40x slower.  And it is not
 * proportional — the compilable subset is a cliff, so ONE unsupported head costs
 * the entire body, including every head in it that would have compiled.
 *
 * `compiled_bail_expr` is the printed form of the INNERMOST subexpression the
 * emitter could not lower (the actual cause, not the enclosing construct);
 * `compiled_bail_reason` is a short static classification of it.  Both are NULL
 * after a successful compile, and both are valid only until the next compile
 * call on this thread.  Compilation is single-threaded (workers run finished
 * programs, they never compile), so no synchronisation is involved. */
const char* compiled_bail_reason(void);
const char* compiled_bail_expr(void);

CompileType compiled_result_type(const CompiledProgram* p);
size_t      compiled_num_args(const CompiledProgram* p);

/* True when an array-typed result was CONSTRUCTED by the body rather than
 * derived from an array argument.
 *
 * The result KIND has to match the interpreter's: given Lists it threads and
 * returns a List, given NDArrays it returns an NDArray — but a construct like
 * ConstantArray or Table returns a List whatever the arguments were, because it
 * has no packed spelling.  Deciding that from the argument kinds alone answered
 * NDArray for a body that takes an NDArray and builds a fresh array from
 * something else, so the boundary asks the program instead. */
bool        compiled_result_built(const CompiledProgram* p);
/* An array result the interpreter would answer as a plain (never packed) List. */
bool        compiled_result_plain(const CompiledProgram* p);

/* Number of bytecode instructions in the finished program.  Exposed so tests and
 * benchmarks can measure what the optimiser removed; not needed to run a program. */
size_t      compiled_num_instructions(const CompiledProgram* p);

/* Human-readable disassembly of the whole program: a header (argument and
 * result registers with their types, the three register banks, instruction and
 * CSE counts) followed by one line per instruction giving both the raw operands
 * and a rendered pseudo-source form, then a section per callee program reached
 * through OP_CALL.  `arg_names` labels the argument registers and may be NULL.
 *
 * The counts from compiled_num_instructions / compiled_num_cse say how much
 * code there is; this says WHICH code, which is the only way to see whether the
 * constants folded, the array chain fused, or the map will fan out.  No pointer
 * values appear in the output — kernels are resolved to symbol names — so it is
 * stable enough to diff and to assert on.
 *
 * Caller owns the returned string and must free() it; NULL on allocation
 * failure.  Implemented in disasm.c. */
char*       compiled_disassemble(const CompiledProgram* p, const char* const* arg_names);

/* True when every argument and the result are CT_REAL with no array temporaries,
 * i.e. compiled_eval_real applies.  Callers that hold a generic program (a user
 * CompiledFunction, say) use this to take the unboxed entry point instead of
 * paying for CompileValue boxing on every call. */
bool        compiled_program_all_real(const CompiledProgram* p);
/* Does the program use a LinkedList (and so run inside an undo frame)? */
bool        compiled_program_uses_llist(const CompiledProgram* p);

/* How many repeated subtrees the Expr-level CSE hoisted into reserved registers.
 * Exposed so tests can assert that CSE actually engaged — a pass that silently
 * does nothing looks exactly like one that is working. */
size_t      compiled_num_cse(const CompiledProgram* p);

/* Skip Expr-level CSE.  A/B only: results must be identical either way. */
#define COMPILE_NO_CSE       0x8u

/* Let machine-integer arithmetic WRAP instead of falling back to the interpreter.
 *
 * By default every integer opcode that can overflow detects it and abandons the
 * call, so the interpreter re-runs the body and promotes to a bigint — the
 * compiled answer is then always the interpreted one.  With this flag the
 * wrapped int64 value is kept, which is faster by the width of one
 * not-taken branch per integer operation and is WRONG whenever a result leaves
 * the int64 range.  It is the Wolfram Language's
 * `RuntimeOptions -> {"CatchMachineIntegerOverflow" -> False}`, and it is
 * surfaced on Compile[] under that same name.
 *
 * The choice is baked into the emitted instructions (IF_NOCHK in `flags`), not
 * tested per execution, so turning checking off costs nothing at run time.
 * Note that the overflow is still DETECTED — only the branch to the fallback is
 * suppressed; `-DVM_NO_INT_CHECK` at build time removes the detection too, and
 * is what measures the feature's true cost. */
#define COMPILE_WRAP_INT     0x20u

/* Do not emit the parallel fan-out marker on fused MAP loops, so they run on one
 * thread.  A/B only.
 *
 * Threading a map cannot change a result — each output element is computed by
 * exactly the same operations on exactly the same inputs, whichever core runs
 * it — so the two builds must agree BITWISE, and a test asserts that at a length
 * above the fan-out threshold.  (Reductions are never threaded in the first
 * place: floating-point addition is not associative, so partial sums would give
 * a different answer from the serial fold.) */
#define COMPILE_NO_PAR       0x10u

/* LinkedList (compile_llist.c).  A folded global LinkedList that is still EMPTY
 * has no element kind yet; these choose the one the program assumes (default
 * Real), so a caller can retry Integer and Complex when the body pushes those.
 * MUTATE_GLOBALS lets the program change a folded global list: only a runner
 * that executes the WHOLE program once (Do / While / For) may set it, because
 * a per-element program abandoned half way would be re-run by the interpreter
 * from the start (see compile_llist.c). */
#define COMPILE_LL_EMPTY_INT        0x100u
#define COMPILE_LL_EMPTY_CPLX       0x200u
#define COMPILE_LL_MUTATE_GLOBALS   0x400u

/* Branch joins keep the interpreter's types.  Compile[] unifies the branches
 * of If / Which / Switch / Piecewise and the values assigned to a local, as the
 * reference's Compile does: If[EvenQ[i], i, N[i]] is always Real there. The
 * interpreter keeps each branch's own type (2 stays the Integer 2), and a
 * program that STANDS IN for the interpreter -- the whole-loop runner, whose
 * effects (pushes into a list) are observable -- must too: under this flag a
 * join of two different types bails instead of widening. */
#define COMPILE_STRICT_JOIN         0x800u
/* Module locals declared without a value take the one type their assignments
 * give them (refusing a read before assignment or a mixed type), instead of
 * Real initialised to 0.  For the DownValue JIT (jit.c), whose bodies were
 * written for the interpreter; see compile_locals.c. */
#define COMPILE_INFER_LOCALS        0x1000u
/* Refuse any operation that would turn exact Integer inputs into a machine
 * Real: the interpreter keeps 7/2 a Rational and Sqrt[2] symbolic, so a
 * compiled 3.5 or 1.414... would be a different answer.  Concretely, a node
 * whose result is inexact, with an Integer argument and no inexact one, bails
 * (N excepted), and so does an If / Which / Switch whose branches differ in
 * numeric type.  For the DownValue JIT (jit.c). */
#define COMPILE_EXACT_INTS          0x2000u
/* Inline a call g[...] whose head g currently holds a CompiledFunction (its
 * OwnValue), capturing that object's body at compile time -- the user-facing
 * Compile[]'s default, like InlineCompiledFunctions -> True.  Unlike
 * COMPILE_FOLD_GLOBALS this never emits OP_CALL (whose immediate is a raw
 * pointer into the callee, which reassigning g would free) and folds no other
 * global: only the callee's code is copied into the caller's program.  Each
 * inlined callee is recorded with a reference (CompiledProgram.cfdeps), and the
 * caller checks before every call that g still holds that same object
 * (compiled_callee_deps_valid), falling back to the interpreter otherwise -- so a
 * later g = ... is honoured exactly as when the body ran in the interpreter.
 * Without it a user Compile[] calling cf[x] refused the whole body (review P1.5). */
#define COMPILE_INLINE_CALLEES      0x4000u

/* True when every global CompiledFunction the program inlined is still the
 * object that symbol holds.  A user Compile[] calls this before running its
 * program and otherwise falls back to the interpreter, so inlining never makes
 * a redefinition of the callee invisible: the answer is always the one the
 * current definitions give. */
bool compiled_callee_deps_valid(const CompiledProgram* p);

/* Evaluate with `nargs` boxed argument values (coerced to the declared arg
 * types).  Writes *out.  Returns false if the call could not produce a usable
 * value: a non-finite numeric result, an argument that does not match its
 * declared type, or an array operation that left the promised element type
 * (a real-typed program whose buffer went complex, exactly mirroring the scalar
 * "returns non-finite where the interpreter would go complex" rule).  On false
 * the caller falls back to the interpreter.
 *
 * When the result type is an array, `out->v.a` is a NEW EXPR_NDARRAY the caller
 * owns and must expr_free; every array temporary the program allocated is
 * released before returning, on both the success and failure paths. */
bool compiled_eval(const CompiledProgram* p, const CompileValue* args, CompileValue* out);

/* Fast path for an all-Real signature (every arg and the result CT_REAL):
 * args/out are plain doubles, no boxing.  Returns false if the signature is not
 * all-Real or the result is non-finite. */
bool compiled_eval_real(const CompiledProgram* p, const double* args, double* out);
/* compiled_eval_real for a field SAMPLE: an infinity absorbed along the way
 * is kept (the limit), a NaN still declines. */
bool compiled_eval_real_sample(const CompiledProgram* p, const double* args, double* out);

/* Evaluate `nprogs` all-Real programs that share the SAME argument layout
 * (compiled with identical arg_names/arg_types), writing out[i].  The shared
 * arguments are loaded once into a single scratch frame (the largest program's),
 * so a system of N components costs O(nargs + total instructions), not O(N·nargs)
 * — the fast path for a vector RHS (e.g. NDSolve).  Returns false on the first
 * non-real signature or non-finite result. */
bool compiled_eval_real_batch(const CompiledProgram* const* progs, size_t nprogs,
                              const double* args, size_t nargs, double* out);

/* Which argument indices the program actually reads (sorted).  Writes up to
 * `cap` entries into `deps`, returns the count.  Used by clients (e.g. NDSolve
 * colored-FD Jacobian) that need the sparsity of the compiled function. */
size_t compiled_arg_deps(const CompiledProgram* p, int* deps, size_t cap);

void compiled_free(CompiledProgram* p);

/* Does `e` assign the symbol `nm` (interned) anywhere -- Set, the compound
 * assignments, Increment/Decrement, AppendTo/PrependTo, Unset, on the symbol,
 * a Part of it or an element of a List target?  (compile.c) */
bool compile_assigns_symbol(const Expr* e, const char* nm);

/* The number of CompiledFunction calls answered by the interpreter fallback
 * (the program failed or was never built) since startup.  A test reads it
 * before and after a call to prove the compiled path really ran: a fallback is
 * silent by design, so equal answers alone do not show it. */
uint64_t compiled_function_fallback_count(void);

#endif /* MATHILDA_COMPILE_H */
