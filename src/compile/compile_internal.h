/* Mathilda — Compile[] engine: internal bytecode representation.
 *
 * Shared between the emitter/VM (compile.c) and the optimiser (optimize.c).
 * Not part of the public API — clients use compile.h.
 *
 * The instruction set is three-address and monomorphic: the opcode carries the
 * operand type, so the VM does no tag dispatch.  Every opcode belongs to exactly
 * one KIND (see OPLIST), which is what tells the optimiser which fields are
 * register reads, which is a register write, and whether the instruction is pure.
 */
#ifndef MATHILDA_COMPILE_INTERNAL_H
#define MATHILDA_COMPILE_INTERNAL_H

#include <stdbool.h>
#include <stddef.h>
#include <stdint.h>
#include <limits.h>
#include <complex.h>
#include "../expr.h"
#include "../checked_int.h"   /* ci_add / ci_sub / ci_mul / ci_neg / ci_abs / ci_powi */
#include "compile.h"      /* CompileType, CompiledProgram — completed below */

/* Thread-local storage for the VM's per-thread state (compile_vm.c: the
 * call-depth counter and the managed arena).  `_Thread_local` is C11 and
 * `__thread` a GNU extension, so both stay behind a guard; without either the
 * storage is a plain global, still correct for the single-threaded default. */
#if defined(MATHILDA_THREADS) && (defined(__GNUC__) || defined(__clang__))
#define VM_TLS __thread
#else
#define VM_TLS
#endif

/* A register (or an instruction's immediate).  `p` carries a machine-kernel
 * function pointer in an immediate; `arr` carries the OWNED EXPR_NDARRAY handle
 * of an array register (M3a).  The opcode says which member is live. */
typedef union { long long i; double r; double _Complex z; const void* p; Expr* arr; } Slot;

/* scalar kernel signatures exposed by the shared machine-kernel layer */
typedef bool (*kfn_r)(double, double*);
typedef bool (*kfn_c)(double, double, double*, double*);
/* A narrowing kernel arm (NDUnaryKernel.to_int_r): real in, exact integer
 * out; false declines (the program falls back to the interpreter). */
typedef bool (*kfn_ri)(double, int64_t*);
typedef bool (*kfn_ii)(int64_t, int64_t*);   /* an exact-integer kernel's to_int_i */
typedef bool (*kfn_c2)(double, double, double, double, double*, double*);
/* A binary narrowing kernel's arms (NDBinaryKernel.to_int_r / .to_int_i). */
typedef bool (*kfn_ri2)(double, double, int64_t*);
typedef bool (*kfn_ii2)(int64_t, int64_t, int64_t*);
typedef bool (*kfn_cn)(const double*, const double*, size_t, double*, double*);

typedef struct { uint16_t op, flags; uint32_t dst, a, b; Slot imm; } Instr;

/* ------------------------------------------------------------------ *
 *  Opcode list                                                        *
 * ------------------------------------------------------------------ *
 * ONE list drives four things: the opcode enum, the VM's computed-goto jump
 * table, the optimiser's instruction-property table, and the disassembler's
 * opcode-name table.  Adding an opcode anywhere else is a bug that shows up as
 * a VM crash.
 *
 * KIND tells the optimiser the instruction's shape:
 *   K_CONST   dst = imm                       (pure, no register reads)
 *   K_MOVE    dst = a                         (pure)
 *   K_UN      dst = f(a)                      (pure)
 *   K_BIN     dst = f(a, b)                   (pure)
 *   K_BINK    dst = f(a, imm)                 (pure) -- a binary op with its
 *             constant operand folded INTO the instruction.  Created by the
 *             optimiser, never by the emitter: materialising a constant into
 *             a register costs a whole instruction, that instruction
 *             re-executes on every call, and in a polynomial body it is a
 *             THIRD of the stream.  Exactly value-preserving (same C operator
 *             on the same two values), so the opt/no-opt bitwise gate covers
 *             it.
 *   K_POWI    dst = f(a, imm.i)               (pure)
 *   K_KERN1   dst = f(a) via imm.p            (pure)
 *   K_KERN2   dst = f(a, b) via imm.p         (pure)
 *   K_INC     dst = dst + imm.i               (pure, but READS dst)
 *   K_JMP     pc = b                          (b is a TARGET, not a register)
 *   K_JZ      if !a then pc = b               (b is a TARGET, not a register)
 *   K_LOOP    if ++dst < a then pc = b        (b is a TARGET; increment, test and
 *                                              branch in one instruction)
 *   K_APAR    run the strip loop that FOLLOWS this instruction in parallel over
 *             [0, a) and then pc = b; or fall through to run it serially.
 *             dst is the loop index and a the element count, exactly as for the
 *             K_LOOP that closes the range. `b` is a TARGET (one past the loop).
 *             Impure and never moved: it owns the decision to fan out.
 *   K_RET     return dst                      (READS dst)
 *   K_ARR     array op: impure, may allocate/free — never reordered or removed
 *   K_ASTORE  writes array memory or checks a shape: impure and never moved, but
 *             (unlike K_ARR) carries no ownership in its flags, so it does not
 *             stop the optimiser working on the rest of a fused loop
 *   K_VACC    dst += f(a)  (a strip-mined reduction step: READS and WRITES dst;
 *             no opcode uses it since VSUM_* went in v0.7629 -- Total must sum
 *             pairwise like the interpreter, see try_fuse)
 *   K_AIDX    dst = dst*dim(b, imm.i) + resolve(a)   — one axis of a subscript,
 *             READS and WRITES dst.  Folding the multiply, the 1-based/negative
 *             resolution and the per-axis range check into a single instruction
 *             is what keeps `u[[i, j]]` at four instructions instead of ten;
 *             the range check is per AXIS, not on the flat index, because
 *             u[[1, n + 5]] is in range flat and reads the wrong row.  Never
 *             removed: dropping it would drop the check.
 *   K_CALL    dst = callee(a .. a+flags-1)   — imm.p is the callee program and
 *             `flags` the argument count, so the operands are a RANGE rather
 *             than the usual fixed fields
 *   K_NARY    dst = kernel(a .. a+flags-1)   — same operand range as K_CALL but
 *             PURE: a machine kernel has no side effects, so it may be CSE'd
 *             and removed when dead
 *   K_NARYV   tile dst = kernel(a .. a+ns-1 with tile b inserted) element-wise —
 *             the strip-mined form of K_NARY for a kernel with ONE array-valued
 *             operand: the low byte of `flags` is ns, the count of scalar
 *             registers broadcast from `a`; the high byte is the tile's position
 *             counted from the END of the argument list (0 = last, MeijerG's z;
 *             2 = first of three, LerchPhi[v, s, a]). Pure, reads the range AND
 *             b. Walk the range with instr_run_len, never with raw `flags`.
 *   K_ALOAD   dst = a[b], a READ of array memory.  Shaped exactly like K_BIN but
 *             deliberately NOT pure: it was pure while the only writer was
 *             fusion, which stores solely into a fresh result buffer, but once
 *             user code can write a buffer it also reads (`u[[k]] = v` next to
 *             `u[[k]]`) a pure load would be CSE'd across the store, and LICM
 *             would hoist a loop-invariant load out of the loop that mutates it.
 *   K_ARANGE  an array op whose operands are a RANGE: `a` is the first of
 *             `flags` registers, exactly as for K_CALL.  Used where a subscript
 *             list or a dimension list has to reach the VM as values.
 *   K_NOP     removed by a previous pass; deleted at compaction
 */
enum {
    K_CONST, K_MOVE, K_UN, K_BIN, K_BINK, K_POWI, K_KERN1, K_KERN2,
    K_INC, K_JMP, K_JZ, K_LOOP, K_RET, K_ARR, K_ASTORE, K_VACC, K_CALL,
    K_NARY, K_APAR, K_AIDX, K_ARANGE, K_ALOAD, K_NARYV, K_NOP
};

/* ------------------------------------------------------------------ *
 *  Strip mining                                                       *
 * ------------------------------------------------------------------ *
 * Running the scalar VM once per array element does not pay: at a few ns per
 * bytecode instruction, per-element interpretation costs more than the
 * temporary buffers a fused loop saves.  So a fused elementwise chain is
 * strip-mined instead — each opcode processes a TILE of VBLOCK elements in a
 * tight C loop.  Dispatch is then amortised VBLOCK-fold, the loop bodies are
 * shaped so the C compiler can vectorise them, and every temporary is a tile
 * that stays in L1 instead of a full-length heap buffer that page-faults.
 *
 * VBLOCK is chosen so that a handful of live tiles fit comfortably in L1:
 * 64 elements is 512 B as doubles, 1 KiB as complex.
 *
 * Tile registers live in their own bank (like the array bank) and hold a
 * pointer to their tile storage, fixed for the life of the program.  Arithmetic
 * ops always process the FULL VBLOCK — the tail of a partial tile is padded
 * with 1.0 by the load, so no operation ever sees uninitialised memory and no
 * op needs to know the live length.  Only the load, the store and the reduction
 * consult the live length, and they are pinned inside the loop anyway because
 * they read the loop index. */
#define VBLOCK 64

/* Most operands an n-ary kernel instruction (KERNN / KERNN_C / VKERNN_*)
 * carries. MeijerG flattens [shape, r, a_1..a_p, b_1..b_q, z] into one run,
 * so this bounds p + q + 3. */
#define KERNN_MAX_OPERANDS 24

/* K_NARYV's flags: scalar count in the low byte, the tile's position from the
 * end of the argument list in the high byte (see K_NARYV above). */
#define NARYV_FLAGS(ns, pos_from_end) ((uint16_t)((ns) | ((pos_from_end) << 8)))
#define NARYV_NS(f)       ((unsigned)((f) & 0xFFu))
#define NARYV_POS_END(f)  ((unsigned)((f) >> 8))

/* Application cap for an iteration with no user-supplied bound (FixedPoint,
 * NestWhile).  MUST equal ITER_SAFETY_CAP in src/funcprog.c:2062: on reaching
 * it the interpreter frees its history and leaves the whole expression
 * unevaluated, so a compiled loop that ran on would answer where the
 * interpreter declines.  Reaching it emits OP_FAIL, which drops the call to the
 * interpreter — which then gives up in its turn. */
#define VM_ITER_SAFETY_CAP 1000000LL
/* Largest array OP_A_NEW allocates (elements, over all axes): 2^28, 2 GiB of
 * float64.  Beyond it the compiled call fails and the interpreter answers. */
#define A_NEW_MAX_ELEMS ((size_t)1 << 28)

#define OPLIST \
    X(NOP,   K_NOP)   X(JMP,   K_JMP)  X(JZ,    K_JZ)   X(INC_I, K_INC)   \
    X(LOOP,  K_LOOP)  X(APAR,  K_APAR)                                     \
    X(CONST, K_CONST) X(MOVE,  K_MOVE)                                     \
    X(I2R,   K_UN)    X(I2C,   K_UN)   X(R2C,   K_UN)                      \
    X(ADD_I, K_BIN)   X(ADD_R, K_BIN)  X(ADD_C, K_BIN)                     \
    X(SUB_I, K_BIN)   X(SUB_R, K_BIN)  X(SUB_C, K_BIN)                     \
    X(MUL_I, K_BIN)   X(MUL_R, K_BIN)  X(MUL_C, K_BIN)                     \
    X(DIV_R, K_BIN)   X(DIV_C, K_BIN)  X(MOD_I, K_BIN)  X(QUOT_I, K_BIN)   \
    X(NEG_I, K_UN)    X(NEG_R, K_UN)   X(NEG_C, K_UN)                      \
    X(INV_R, K_UN)    X(INV_C, K_UN)                                       \
    X(POWI_I, K_POWI) X(POWI_R, K_POWI) X(POWI_C, K_POWI)                  \
    X(POW_R, K_BIN)   X(POW_C, K_BIN)                                      \
    /* immediate forms: the optimiser folds a constant operand into the      \
     * instruction and DCE then removes the CONST that materialised it.      \
     * `_RK`/`_IK` = register OP constant; `_KR`/`_KI` = constant OP register \
     * (only needed where the op is not commutative).  A comparison with the  \
     * constant on the LEFT is rewritten by SWAPPING the predicate, which is  \
     * NaN-safe: `k < x` and `x > k` are both false for a NaN x. */          \
    X(ADD_RK, K_BINK) X(SUB_RK, K_BINK) X(SUB_KR, K_BINK)                   \
    X(MUL_RK, K_BINK) X(DIV_RK, K_BINK) X(DIV_KR, K_BINK)                   \
    X(ADD_IK, K_BINK) X(SUB_IK, K_BINK) X(SUB_KI, K_BINK) X(MUL_IK, K_BINK) \
    X(LT_RK, K_BINK)  X(LE_RK, K_BINK)  X(GT_RK, K_BINK)  X(GE_RK, K_BINK)  \
    X(LT_IK, K_BINK)  X(LE_IK, K_BINK)  X(GT_IK, K_BINK)  X(GE_IK, K_BINK)  \
    X(SQRT_R, K_UN)   X(SQRT_C, K_UN)  X(EXP_R, K_UN)   X(EXP_C, K_UN)     \
    X(LOG_R, K_UN)    X(LOG_C, K_UN)                                       \
    X(SIN_R, K_UN)    X(SIN_C, K_UN)   X(COS_R, K_UN)   X(COS_C, K_UN)     \
    X(TAN_R, K_UN)    X(TAN_C, K_UN)                                       \
    X(SINH_R, K_UN)   X(SINH_C, K_UN)  X(COSH_R, K_UN)  X(COSH_C, K_UN)    \
    X(TANH_R, K_UN)   X(TANH_C, K_UN)                                      \
    X(ASIN_R, K_UN)   X(ASIN_C, K_UN)  X(ACOS_R, K_UN)  X(ACOS_C, K_UN)    \
    X(ATAN_R, K_UN)   X(ATAN_C, K_UN)                                      \
    X(ABS_I, K_UN)    X(ABS_R, K_UN)   X(ABS_C, K_UN)                      \
    X(SIGN_I, K_UN)   X(SIGN_R, K_UN)                                      \
    /* Integer-CLOSED forms of heads whose real kernels return a double.     \
     * `Binomial[7,3]` is the Integer 35 and `2^10` the Integer 1024, so     \
     * lowering these through the real kernel would answer 35. and 1024. —   \
     * a different HEAD from the interpreter's, which the engine forbids     \
     * however equal the values print.  Each is overflow-checked like the    \
     * arithmetic opcodes, and each ABANDONS the call outside the domain     \
     * where the interpreter returns an integer at all: a negative exponent  \
     * is a Rational, Factorial of a negative is ComplexInfinity, and the    \
     * interpreter is the only thing that can say so. */                     \
    X(POW_II, K_BIN)  X(FACT_I, K_UN)  X(GAMMA_I, K_UN)                    \
    X(BINOM_I, K_BIN) X(POCH_I, K_BIN) X(FIB_I, K_UN)  X(LUCAS_I, K_UN)    \
    /* Arg of an integer is the Integer 0 at or above zero and the SYMBOL Pi   \
     * below it — a head that depends on the sign of a value only known per     \
     * call, so the negative side abandons the call rather than answering       \
     * 3.14159 where the interpreter says Pi. */                                \
    X(ARG_I, K_UN)                                                          \
    /* Integer-only heads: no real counterpart at all, so these have no double \
     * kernel to fall back on and exist only over CT_INT.  ILEN/IEXP take the  \
     * base as their second operand (the emitter materialises the default 10). \
     * PowerMod is K_NARY because it is ternary and an Instr addresses only two \
     * source registers — same shape as KERNN, a run starting at `a`.          \
     *                                                                          \
     * BitLength (OP_BLEN_I, unary: no base operand), BitNot (OP_BNOT_I,      \
     * unary), and BitXor (OP_BXOR_I), BitAnd (OP_BAND_I) and BitOr (OP_BOR_I) \
     * -- all Flat and n-ary, folded left -- are implemented; all are total on \
     * int64 so they never bail.  BSET_I is BitSet[n, k] through              \
     * ndint_bitset_i64, the interpreter's and NDArray kernel's own helper; it  \
     * bails where that declines (k < 0, or a bignum: n >= 0 with k >= 63).     \
     * BCLR_I is BitClear[n, k] through ndint_bitclear_i64, bailing the same    \
     * way (k < 0, or a bignum: n < 0 with k >= 63).                            \
     * BGET_I is BitGet[n, k] through ndint_bitget_i64; always 0 or 1, it      \
     * bails only for k < 0.  BSHL_I / BSHR_I are BitShiftLeft / BitShiftRight  \
     * [n, k] through ndint_bitshiftleft_i64 / ndint_bitshiftright_i64 (the     \
     * one-argument forms get a constant k = 1 from the emitter); they bail     \
     * only where a left shift has no int64 answer (a bignum).                  \
     *                                                                          \
     * PPQ_I is PrimePowerQ: CT_INT -> CT_BOOL (0/1 in .i), answered by the     \
     * interpreter's own mth_prime_power_base_u64 on |n|, so it never bails.    \
     *                                                                          \
     * DSIG_I is DivisorSigma[k, n], through ndint_divisor_sigma_i64 -- the     \
     * helper behind the interpreter and the NDArray kernel.  It bails, even    \
     * under IF_NOCHK, when that declines (n == 0, k < 0, overflow).  PHI_I    \
     * (EulerPhi) and MU_I (MoebiusMu) follow the same template through       \
     * ndint_euler_phi_i64 / ndint_moebius_mu_i64; JACOBI_I (JacobiSymbol)     \
     * through ndint_kronecker_i64, which is total and never bails.             \
     * PARTP_I / PARTQ_I are PartitionsP / PartitionsQ through the exact int64  \
     * table helpers partitions_p_i64 / partitions_q_i64; they bail past the    \
     * int64 range (p beyond n = 405).                                          */ \
    X(GCD_I, K_BIN)   X(LCM_I, K_BIN)  X(ILEN_I, K_BIN) X(IEXP_I, K_BIN)   \
    X(POWMOD_I, K_NARY) X(BLEN_I, K_UN) X(PPQ_I, K_UN) X(DSIG_I, K_BIN)     \
    X(PHI_I, K_UN)    X(MU_I, K_UN)    X(JACOBI_I, K_BIN) X(PRIMEQ_I, K_UN) \
    X(MODINV_I, K_BIN)                                                      \
    X(PARTP_I, K_UN)  X(PARTQ_I, K_UN)  X(BXOR_I, K_BIN)  X(BAND_I, K_BIN)  \
    X(BOR_I, K_BIN)   X(BNOT_I, K_UN)  X(BSET_I, K_BIN)  X(BGET_I, K_BIN)    \
    X(BSHL_I, K_BIN)  X(BSHR_I, K_BIN)  X(BCLR_I, K_BIN)                    \
    X(FLOOR_R, K_UN)  X(CEIL_R, K_UN)  X(ROUND_R, K_UN)  X(TRUNC_R, K_UN)   \
    X(RE_C, K_UN)     X(IM_C, K_UN)    X(ARG_C, K_UN)   X(CONJ_C, K_UN)    \
    X(ATAN2_R, K_BIN) X(MAX_I, K_BIN)  X(MAX_R, K_BIN)                     \
    X(MIN_I, K_BIN)   X(MIN_R, K_BIN)                                      \
    X(ERF_R, K_UN)    X(ERFC_R, K_UN)                                      \
    X(KERN_RR, K_KERN1) X(KERN_R2R, K_KERN1) X(KERN_RC, K_KERN1)           \
    X(KERN_CC, K_KERN1) X(KERN_CR, K_KERN1) X(KERN_RI, K_KERN1)            \
    X(KERN_II, K_KERN1)                                                    \
    X(KERN2_RR, K_KERN2) X(KERN2_RC, K_KERN2) X(KERN2_CC, K_KERN2)         \
    /* An applied InterpolatingFunction (compile_interp.c): imm.p is a        \
     * program-owned InterpNative, R[a] a machine real.  The interpreter's     \
     * own helper (interp_native_eval), so the value is the REPL's bit for     \
     * bit; V_IFN is the rank-1 form, one call over the whole buffer. */      \
    X(IFN_R, K_KERN1)                                                      \
    X(KERN2_RI, K_KERN2) X(KERN2_II, K_KERN2)                              \
    X(LT_I, K_BIN)    X(LT_R, K_BIN)   X(LE_I, K_BIN)   X(LE_R, K_BIN)     \
    X(GT_I, K_BIN)    X(GT_R, K_BIN)   X(GE_I, K_BIN)   X(GE_R, K_BIN)     \
    X(EQ_I, K_BIN)    X(EQ_R, K_BIN)   X(EQ_C, K_BIN)                      \
    X(NE_I, K_BIN)    X(NE_R, K_BIN)   X(NE_C, K_BIN)                      \
    /* SameQ, which is NOT Equal: expr_eq calls two NaNs the same            \
     * (src/expr.c:622), and that is exactly what stops FixedPoint spinning  \
     * on a NaN orbit.  One opcode rather than a compare/isnan/or chain       \
     * because it sits in the innermost loop and is easy to get subtly wrong. \
     * The complex form applies the rule COMPONENTWISE, mirroring expr_eq's   \
     * recursion into Complex[re, im] — not creal==creal && cimag==cimag,     \
     * which differs on a NaN component. */                                  \
    X(SAMEQ_R, K_BIN) X(SAMEQ_C, K_BIN)                                     \
    /* Abort the call: the result is unusable, so compiled_eval returns false \
     * and the caller interprets.  Used where the interpreter itself gives up \
     * (an unbounded iteration reaching ITER_SAFETY_CAP), so the observable    \
     * behaviour is identical — the compiled path merely burns the iterations  \
     * first.  Impure and never removed. */                                   \
    X(FAIL, K_ASTORE)                                                       \
    /* MemoryConstrained[body, b, fail] (src/memacct.h).  MC_ENTER pushes a     \
     * memory frame with budget R[a] and a handler (pc b) on the run's own      \
     * handler stack; MC_LEAVE pops it, or jumps to b when the frame tripped.   \
     * A trip found at an allocation refusal arrives at vm_fail, which resumes  \
     * at the innermost matching handler.  Kind K_JZ so b is relocated as a     \
     * TARGET; a program using them is compiled with COMPILE_NO_OPT, so no pass \
     * reasons about the implicit body -> handler edges. */                     \
    X(MC_ENTER, K_JZ) X(MC_LEAVE, K_JZ)                                     \
    X(AND, K_BIN)     X(OR, K_BIN)     X(XOR, K_BIN)    X(NOT, K_UN)       \
    X(ARR_FREE, K_ARR) X(V_EW, K_ARR)  X(V_POW, K_ARR)  X(V_IFN, K_ARR)    \
    X(V_KERN, K_ARR)  X(V_KERN2, K_ARR) X(V_TOTAL, K_ARR) X(V_LEN, K_ARR)  \
    /* Association read-only parameter bag (B1).  Lookup / KeyExistsQ|MemberQ|   \
     * FreeQ are pure K_KERN1 (CSE + LICM hoist a loop-invariant constant-key    \
     * probe so it runs once); Length is a pure unary read of the handle;        \
     * Values delegates to a packed builder (K_ARR, owned result).               \
     * imm.p borrows a program-owned AssocSpec; flags carries the result CT. */  \
    X(ASSOC_LOOKUP, K_KERN1) X(ASSOC_HASKEY, K_KERN1)                      \
    X(ASSOC_LEN, K_UN) X(ASSOC_VALUES, K_ARR)                             \
    /* B2 runtime-varying (integer/real) key: reads the bag in R[a] and the      \
     * machine key in R[b]; pure K_KERN2, so it CSEs by (a,b,spec) and hoists     \
     * only when the key register is loop-invariant.  flags = result_ct |         \
     * (key_ct << 4). */                                                          \
    X(ASSOC_LOOKUP_DYN, K_KERN2)                                          \
    /* B3 pure set-algebra: KeyDrop / KeyTake produce an OWNED association in the  \
     * array bank (K_ARR, never moved/removed).  flags bit0 = take, bit1 = free    \
     * the source temp.  imm.p is an AssocSpec whose `key` is the drop/keep key(s) \
     * and `assoc` is the constant source (else the bag is R[a]).                   \
     */                                                                            \
    X(ASSOC_KEYSEL, K_ARR)                                                \
    /* Counts[machine array] -> an OWNED association of element->count (K_ARR).   \
     * flags bit0 = free the source array temp.  No imm.                          \
     */                                                                            \
    X(ASSOC_COUNTS, K_ARR)                                                \
    /* B4 higher-order transforms via a compiled callee (imm.p = AssocCalleeSpec, \
     * flags = in_valtype | out_type<<4 | free-source<<8): ASSOC_MAP applies the   \
     * callee to each value -> new association; ASSOC_SELECT keeps entries whose   \
     * value satisfies the (Bool) callee.  vm_call per entry, no evaluator.        \
     */                                                                            \
    X(ASSOC_MAP, K_ARR) X(ASSOC_SELECT, K_ARR)                            \
    /* B5 functional update: Append[assoc, key -> value] -> a new OWNED           \
     * association with key set (replaced in place, else appended).  imm.p =       \
     * AssocSpec (key + optional const source); R[a] source, R[b] machine value;   \
     * flags = value_type | free-source<<8.                                        \
     */                                                                            \
    X(ASSOC_SET, K_ARR)                                                   \
    /* LinkedList (compile_llist.c emits, compile_llist_vm.c runs).  Every one  \
     * is K_ARR: opaque to the optimiser, never moved, CSE'd or removed, and a  \
     * loop holding one is left out of LICM -- a list is MUTABLE shared state, \
     * so even Length must not be hoisted past a push.  Operands (LLF_* flags): \
     *   LL_NEW     dst list = LinkedList[]                                    \
     *   LL_FROMARR dst list = LinkedList[R[a] array]                          \
     *   LL_RETAIN  dst list = R[a] (the same list, one more reference)        \
     *   LL_REF     dst list = imm.p (a folded global's list, retained)        \
     *   LL_PUSH    R[dst] list <- R[a] value, at the back or LLF_FRONT        \
     *   LL_POP     dst value <- R[a] list, last or LLF_FRONT first            \
     *   LL_GET     dst value = R[a][[R[b]]]     LL_SET  R[dst][[R[a]]] = R[b]  \
     *   LL_LEN     dst = Length[R[a]]           LL_TOTAL dst = Total[R[a]]     \
     *   LL_NORMAL  dst array = Normal[R[a]]                                   \
     *   LL_STRUCT  dst list = imm.i-op[R[a], R[b]] (Most, Take, Join, ...)    \
     * A failed op (empty Pop, index out of range, an overflowing Total) fails  \
     * the call: the interpreter then answers, with its message, after the     \
     * undo log has put back any list the run did not create. */              \
    X(LL_NEW, K_ARR)  X(LL_FROMARR, K_ARR) X(LL_RETAIN, K_ARR)            \
    X(LL_REF, K_ARR)  X(LL_PUSH, K_ARR)    X(LL_POP, K_ARR)               \
    X(LL_GET, K_ARR)  X(LL_SET, K_ARR)     X(LL_LEN, K_ARR)               \
    X(LL_TOTAL, K_ARR) X(LL_NORMAL, K_ARR) X(LL_STRUCT, K_ARR)            \
    /* PVector (compile_pvec.c emits, compile_pvec_vm.c runs).  K_ARR like the  \
     * list ops, but a PVector is an immutable VALUE, so there is no undo log. \
     * Operands (PVF_* flags):                                                 \
     *   PV_NEW     dst = PVector[]                                            \
     *   PV_FROMARR dst = PVector[R[a] array]                                  \
     *   PV_RETAIN  dst = R[a] (the same value, one more reference)            \
     *   PV_STRUCT  dst = imm.i-op[R[a], R[b]] (Most, Append); PVF_INPLACE     \
     *              consumes R[a] (dst == a) and updates it in place when held \
     *              once, else the update shares structure with the old value  \
     *   PV_SET     R[dst][[R[a]]] = R[b] (R[dst] an owned local)              \
     *   PV_GET     dst value = R[a][[R[b]]]     PV_LEN  dst = Length[R[a]]    \
     *   PV_TOTAL   dst = Total[R[a]]            PV_NORMAL dst array = Normal  \
     * A failed op (Most of {}, index out of range, an overflowing Total, a    \
     * vector of another kind) fails the call: the interpreter then answers.   \
     * The range PV_NEW..PV_NORMAL is contiguous: vm_array_op dispatches on it. */ \
    X(PV_NEW, K_ARR)  X(PV_FROMARR, K_ARR) X(PV_RETAIN, K_ARR)            \
    X(PV_STRUCT, K_ARR) X(PV_SET, K_ARR)   X(PV_GET, K_ARR)               \
    X(PV_LEN, K_ARR)  X(PV_TOTAL, K_ARR)   X(PV_NORMAL, K_ARR)            \
    /* An array -> SCALAR reduction delegated to the interpreter's own entry   \
     * point (ndred_mean, ndred_variance, ...), the reduction counterpart of   \
     * A_NDFN below.  Total has its own opcode because an int64 sum must stay  \
     * exact past 2^53; everything here is real-valued (Mean of an exact       \
     * integer vector is a Rational, which no machine slot holds) and so needs \
     * no such split.  imm.p is the NdRedSpec. */                              \
    X(V_NDRED, K_ARR)                                                       \
    /* Reduction WITH one trailing integer register: RankedMin[v, n] /          \
     * RankedMax[v, n], the n-th order statistic.  V_NDRED's scalar write plus   \
     * A_NDFN's trailing-int read -- c->a is the array, c->b the int n.  imm.p   \
     * is the NdRedSpec (nextra == 1). */                                        \
    X(V_NDREDN, K_ARR)                                                      \
    /* Norm[array, p] delegated to ndla_norm, the reduction with a COMPILE-TIME  \
     * literal second argument (Norm[v,1] / Norm[v,Infinity] / Norm[v,3] /       \
     * Norm[m,"Frobenius"]).  Unlike RankedMin's trailing register, p can be     \
     * Infinity or a string, so it is baked into imm.r rather than a register:   \
     * 0 = none (bare Norm[array]), +Inf = Infinity, NaN = "Frobenius", a finite \
     * positive value = that p (Integer if integral, else Real).  The bare       \
     * Norm[array] stays on V_NDRED; this opcode carries only the two-arg form.  \
     * c->a is the array; result is a Real scalar. */                            \
    X(V_NORM, K_ARR)                                                        \
    /* Delegated TWO-array heads (COMPILE_MISSING.md §3).  A_NDFN2 reads two    \
     * array registers and produces an array (Dot matrix shapes, LinearSolve,   \
     * Cross, LeastSquares, ListConvolve/Correlate, Join); V_NDFN2 the SCALAR    \
     * form (Dot's vector.vector inner product).  Both rebuild the whole call    \
     * and delegate, like A_NDFN.  imm.p is the NdFn2Spec. */                    \
    X(A_NDFN2, K_ARR) X(V_NDFN2, K_ARR)                                     \
    X(A_SIZE, K_UN)   X(A_NEWLIKE, K_ARR) X(A_SHAPECHK, K_ASTORE)          \
    X(A_LOAD_R, K_ALOAD) X(A_LOAD_C, K_ALOAD) X(A_LOAD_I, K_ALOAD)         \
    X(A_LOAD_B, K_ALOAD)                                                    \
    X(A_STORE_R, K_ASTORE) X(A_STORE_C, K_ASTORE) X(A_STORE_I, K_ASTORE)   \
    X(A_STORE_B, K_ASTORE)                                                  \
    /* Growable append + shrink, for an iteration whose LENGTH is only known    \
     * once it has run (FixedPointList, NestWhileList, and later Select).       \
     * Deliberately separate opcodes rather than a bounds check inside          \
     * A_STORE: that check would then sit in the innermost loop of every fused  \
     * map, forever, for a feature that concerns a handful of lowerings.        \
     * A_PUSH doubles the buffer when the index reaches the end; A_TRUNC sets   \
     * the final length, so the capacity a run happened to reach is never       \
     * observable.  Element kind travels in `flags` (AF_R). */                  \
    X(A_PUSH, K_ASTORE)  X(A_TRUNC, K_ASTORE)                              \
    /* indexed Part (M3c).  A_AXIS resolves ONE subscript against one axis   \
     * and folds it into the running flat index, so the general A_LOAD /      \
     * A_STORE above serve both fusion and user indexing.  A_PART / A_PARTSET \
     * are the escape hatch for every spec that is not a full run of scalar    \
     * subscripts (Span, All, a list of positions, partial indexing): they     \
     * delegate to the interpreter's own ndarray_part / ndarray_part_set, so   \
     * the compiled subset of Part is the interpreted one by construction. */ \
    X(A_AXIS, K_AIDX)    X(A_COPY, K_ARR)    X(A_XFER, K_ARR)             \
    X(A_NEW, K_ARANGE)   X(A_PART, K_ARANGE) X(A_PARTSET, K_ARANGE)        \
    /* A structural head delegated to the interpreter's OWN NDArray entry      \
     * point (ndstruct_reverse, ndred_accumulate, ...), which takes the whole   \
     * call.  Same trick as A_PART, and the same payoff: the compiled subset of \
     * these heads IS the interpreted one by construction.  Their faithful-      \
     * degrade path returns a nested List instead of a packed array, which is    \
     * exactly the signal to hand the call back to the interpreter. */          \
    X(A_NDFN, K_ARANGE)                                                     \
    /* A VARIADIC delegated head (compile_ndfnv.c): several array operands, a  \
     * run of machine scalars and compile-time literals, in any argument      \
     * order -- RecurrenceFilter[{a, b}, x], PolyphaseFilter[h, x, {p, q}],    \
     * WindowSequence["Hann", n].  `a` is the first of `flags` SCALAR registers\
     * (Int/Real, typed per argument in the site), `b` the first of a run of   \
     * CONSECUTIVE owned array registers, imm.p a program-owned NdFnVSite      \
     * that says how to rebuild the call.  The array run is freed by the       \
     * emitter's following ARR_FREEs, exactly as A_NDFN's operand is. */      \
    X(A_NDFNV, K_ARANGE)                                                    \
    /* dst array = R[a] array, one more reference (expr_copy is a refcount   \
     * bump): moves a BORROWED array (an argument) into an owned slot of an   \
     * A_NDFNV operand run without copying its buffer. */                    \
    X(A_RETAIN, K_ARR)                                                      \
    /* strip-mined (tile) forms — one opcode, VBLOCK elements */           \
    X(CALL, K_CALL)   X(KERNN, K_NARY)                                     \
    /* complex n-ary kernel: complex argument run, complex result */       \
    X(KERNN_C, K_NARY)                                                     \
    X(VSETLEN, K_ASTORE)                                                   \
    X(VLOAD_R, K_BIN)   X(VLOAD_C, K_BIN)                                  \
    X(VSTORE_R, K_ASTORE) X(VSTORE_C, K_ASTORE)                            \
    X(VSPLAT_R, K_UN)   X(VSPLAT_C, K_UN)   X(VR2C, K_UN)                  \
    X(VADD_R, K_BIN)    X(VSUB_R, K_BIN)    X(VMUL_R, K_BIN)               \
    X(VDIV_R, K_BIN)    X(VNEG_R, K_UN)     X(VINV_R, K_UN)                \
    X(VADD_C, K_BIN)    X(VSUB_C, K_BIN)    X(VMUL_C, K_BIN)               \
    X(VDIV_C, K_BIN)    X(VNEG_C, K_UN)     X(VINV_C, K_UN)                \
    X(VPOWI_R, K_POWI)  X(VPOWI_C, K_POWI)                                 \
    X(VPOW_R, K_BIN)    X(VPOW_C, K_BIN)    X(VATAN2_R, K_BIN)             \
    X(VSQRT_R, K_UN)    X(VSQRT_C, K_UN)                                   \
    X(VEXP_R, K_UN)     X(VEXP_C, K_UN)     X(VLOG_R, K_UN)  X(VLOG_C, K_UN) \
    X(VSIN_R, K_UN)     X(VSIN_C, K_UN)     X(VCOS_R, K_UN)  X(VCOS_C, K_UN) \
    X(VTAN_R, K_UN)     X(VTAN_C, K_UN)                                    \
    X(VSINH_R, K_UN)    X(VSINH_C, K_UN)    X(VCOSH_R, K_UN) X(VCOSH_C, K_UN) \
    X(VTANH_R, K_UN)    X(VTANH_C, K_UN)                                   \
    X(VASIN_R, K_UN)    X(VASIN_C, K_UN)    X(VACOS_R, K_UN) X(VACOS_C, K_UN) \
    X(VATAN_R, K_UN)    X(VATAN_C, K_UN)                                   \
    X(VABS_R, K_UN)     X(VABS_C, K_UN)     X(VSIGN_R, K_UN)               \
    X(VRE_C, K_UN)      X(VIM_C, K_UN)      X(VARG_C, K_UN) X(VCONJ_C, K_UN) \
    X(VERF_R, K_UN)     X(VERFC_R, K_UN)                                   \
    X(VKERN_RR, K_KERN1)  X(VKERN_R2R, K_KERN1) X(VKERN_RC, K_KERN1)       \
    X(VKERN_CC, K_KERN1)  X(VKERN_CR, K_KERN1)                             \
    X(VKERN2_RR, K_KERN2) X(VKERN2_RC, K_KERN2) X(VKERN2_CC, K_KERN2)      \
    X(VKERNN_R, K_NARYV)  X(VKERNN_C, K_NARYV)                             \
    /* Arbitrary-precision managed scalars — opt-in (WorkingPrecision -> n /   \
     * "BigIntegers" -> True; see docs/design/compile-arbitrary-precision.md).  \
     * A managed register's Slot holds a POINTER to its per-call container      \
     * (mpfr_t for MG_R*, mpz_t for MG_Z*, ncpx for MG_C*), bound once at frame  \
     * entry; the opcode supplies the type, so the container is type-erased in   \
     * the Slot exactly as an array handle is.  MG_R{BIN,UN} carry a raw mpfr_*  \
     * function pointer in imm.p (K_BIN/K_UN, so disasm renders no immediate and \
     * never dereferences it as a kernel).  A program using any of these forces  \
     * COMPILE_NO_OPT | COMPILE_NO_CSE, so the optimiser and Expr-CSE never see  \
     * a managed register and the machine path is provably untouched.            \
     * MG_RFROM_I/MG_RFROM_D lift a machine int/real operand into a managed real;\
     * MG_RCMP writes a Bool (imm.i selects the predicate, as LT_R..NE_R).       */ \
    X(MG_RCONST, K_CONST) X(MG_RMOV, K_MOVE)                                \
    X(MG_RFROM_I, K_UN)   X(MG_RFROM_D, K_UN)                              \
    X(MG_RUN, K_UN)       X(MG_RBIN, K_BIN)   X(MG_RPOWI, K_POWI)          \
    X(MG_RCMP, K_BIN)                                                       \
    /* Bignum (GMP mpz_t) integer scalars.  MG_ZCONST loads a program-owned    \
     * mpz constant (imm.p); MG_Z{ADD,SUB,MUL} are exact; MG_ZPOWI raises to a   \
     * non-negative machine-int power (imm.i); MG_ZFROM_I lifts a machine int64; \
     * MG_ZCMP writes a Bool.  No division opcode: exact integer division is a   \
     * Rational, which no managed-int container holds, so it bails at emit. */    \
    X(MG_ZCONST, K_CONST) X(MG_ZMOV, K_MOVE)  X(MG_ZFROM_I, K_UN)          \
    X(MG_ZADD, K_BIN)     X(MG_ZSUB, K_BIN)   X(MG_ZMUL, K_BIN)            \
    X(MG_ZNEG, K_UN)      X(MG_ZPOWI, K_POWI) X(MG_ZCMP, K_BIN)            \
    /* Arbitrary-precision complex (ncpx = pair of mpfr_t).  MG_CBIN/MG_CUN     \
     * dispatch an ncpx_* kernel in imm.p; MG_CFROM_R lifts a managed real (zero \
     * imaginary part).  MG_CPOWI is an integer power. */                        \
    X(MG_CCONST, K_CONST) X(MG_CMOV, K_MOVE)  X(MG_CFROM_R, K_UN)          \
    X(MG_CUN, K_UN)       X(MG_CBIN, K_BIN)   X(MG_CPOWI, K_POWI)          \
    /* An arbitrary-precision special function (Erf, BesselK, MathieuC, ...):   \
     * operands are the `flags` consecutive managed registers from `a` (K_NARY  \
     * shape), imm.p a program-owned MgdSpecialCall that names the head and its \
     * literal parameters; the head's own arbitrary-precision evaluator runs.   \
     * See compile_mgd_special.h. */                                            \
    X(MG_SPECIAL, K_NARY)                                                       \
    /* Branch if TRUE: the bottom test of a rotated While / For (B2b); a K_JZ   \
     * for the optimiser (reads a, jumps to b).  Appended so no opcode moves. */ \
    X(JNZ, K_JZ)                                                                \
    X(RET, K_RET)

/* The opcode enum, generated from OPLIST so the two cannot drift apart. */
#define X(name, kind) OP_##name,
enum { OPLIST OP__COUNT };
#undef X

/* `flags` bit layout for the array opcodes.  `flags` occupies what was pure
 * padding after `op`, so Instr does not grow. */
#define AF_FREE_A     0x0001u   /* the op consumes (frees) R[a]'s array */
#define AF_FREE_B     0x0002u   /* the op consumes (frees) R[b]'s array */
#define AF_A_SHIFT    2         /* operand-a kind, 3 bits */
#define AF_B_SHIFT    5         /* operand-b kind, 3 bits */
#define AF_R_SHIFT    8         /* promised result element type, 2 bits */
#define AF_A(f)       (((f) >> AF_A_SHIFT) & 7u)
#define AF_B(f)       (((f) >> AF_B_SHIFT) & 7u)
#define AF_R(f)       (((f) >> AF_R_SHIFT) & 3u)

/* LinkedList op flags: the element type (CT_INT / CT_REAL / CT_COMPLEX) in the
 * low two bits, then the end and the temporaries the op consumes. */
#define LLF_ELEM(f)   ((CompileType)((f) & 3u))
#define LLF_FRONT     0x0004u   /* LL_PUSH / LL_POP: the front end              */
#define LLF_FREE_A    0x0008u   /* the op releases R[a]'s handle after reading */
#define LLF_FREE_B    0x0010u   /* ... and R[b]'s                              */
/* LL_STRUCT sub-ops (imm.i) */
enum { LLS_MOST, LLS_REST, LLS_REVERSE, LLS_TAKE, LLS_DROP, LLS_APPEND, LLS_PREPEND,
       LLS_JOIN };

/* The LinkedList ops' runtime (compile_llist_vm.c), called from vm_array_op. */
bool vm_llist_op(const Instr* c, Slot* d, Slot* a, Slot* b);

/* PVector op flags: the element type (CT_INT / CT_REAL) in the low two bits. */
#define PVF_ELEM(f)   ((CompileType)((f) & 3u))
#define PVF_INPLACE   0x0004u   /* PV_STRUCT: consume R[a], result is R[a] itself */
#define PVF_FREE_A    0x0008u   /* PV_FROMARR: release R[a]'s array after reading */
/* PV_STRUCT sub-ops (imm.i) */
enum { PVS_MOST, PVS_APPEND };
/* The PVector ops' runtime (compile_pvec_vm.c), called from vm_array_op. */
bool vm_pvec_op(const Instr* c, Slot* d, Slot* a, Slot* b);
/* Operand kinds for the array opcodes. Three bits each (AF_A/AF_B), so there is
 * room; AK_INT was added when int64 buffers stopped being internal to the
 * compiler.
 *
 * AK_INT is load-bearing, not tidiness. Without it a scalar operand of an array
 * op was only ever Real or Complex, so `Compile[{{u, _Integer, 1}}, u * 2]`
 * loaded the literal 2 into a real register and boxed it as a Real -- and the
 * interpreter's elementwise path then correctly widened the int64 buffer to
 * float64, answering {2., 4., 6.} where Range[3] * 2 is {2, 4, 6}. A wrong
 * compiled answer, which is the one thing this engine may not produce. */
enum { AK_ARR = 0, AK_REAL = 1, AK_COMPLEX = 2, AK_INT = 3 };

/* Scalar-integer opcodes: do not abandon the call on overflow, keep the wrapped
 * value (COMPILE_WRAP_INT / "CatchMachineIntegerOverflow" -> False).
 *
 * It shares the `flags` word with the AF_* bits above, which is safe because the
 * integer opcodes never carry any of them — an array op is never one of the ops
 * below.  A top bit rather than a low one so the two groups stay visually
 * distinct in a disassembly.
 *
 * Baking the choice into the instruction is what makes the option free: the VM
 * evaluates this bit only AFTER an overflow has been detected, so the
 * no-overflow path — every iteration of every real program — is byte for byte
 * the path it would take with the option on. */
#define IF_NOCHK      0x8000u

/* Force an integer instruction to STAY overflow-checked even under
 * COMPILE_WRAP_INT ("Speed" / CatchMachineIntegerOverflow -> False). Wrap mode
 * is a coherent choice for value arithmetic in the body, but a loop's own
 * counter/bound arithmetic is control flow: wrapping it turns the INT64_MAX
 * boundary into a non-terminating loop (Do[..,{i,n-4,n,2}]) or an under-run
 * (unit-step Do returning too few iterations), not just "a different answer".
 * The three loop-control emit sites in compile_emit_ctrl.c carry this bit so
 * they bail to the (correct) interpreter at the boundary instead. Read only by
 * the funnel in compile.c; the VM never sees it (it checks IF_NOCHK alone). */
#define IF_FORCECHK   0x4000u

/* The opcodes IF_NOCHK applies to: the ARITHMETIC ones, whose only failure is
 * overflow.  Kept as one predicate so the emitter, the optimiser and the
 * disassembler cannot disagree about which instructions carry the bit.
 *
 * The integer-closed heads (POW_II, FACT_I, BINOM_I, ...) are deliberately NOT
 * here even though their VM bodies also use IOP().  They fail for TWO reasons —
 * overflow, and an argument outside the domain where the interpreter returns an
 * integer at all (`7^-3` is a Rational, `Factorial[-1]` is ComplexInfinity) —
 * and the two are entangled inside one helper.  Wrapping is a coherent answer
 * for `a*b`; there is no coherent wrapped answer for `Factorial[-1]`, so these
 * always defer to the interpreter whatever the option says. */
static inline bool op_is_checked_int(uint16_t op) {
    switch (op) {
        case OP_ADD_I:  case OP_SUB_I:  case OP_MUL_I:
        case OP_ADD_IK: case OP_SUB_IK: case OP_SUB_KI: case OP_MUL_IK:
        case OP_NEG_I:  case OP_ABS_I:  case OP_POWI_I: case OP_INC_I:
            return true;
        default:
            return false;
    }
}

/* The subscript list of a general (non-scalar) Part, carried in A_PART /
 * A_PARTSET's immediate as `imm.p`.
 *
 * A spec like `u[[i, 2 ;; 5, All]]` mixes subscripts known at compile time with
 * ones that are only known per call, so neither a plain Expr nor a plain
 * register list can describe it. `lit[k]` holds the literal spec for axis k, or
 * NULL when that axis's subscript is computed, in which case `reg[k]` names the
 * register holding its integer value and the Expr is built at call time.
 *
 * The literals are DEEP COPIES: the program can outlive the body it was
 * compiled from (a CompiledFunction is assigned to a symbol, the body Expr is
 * freed), and a borrowed pointer here would dangle. The program owns every
 * PartSpec and frees them in compiled_free. */
typedef struct {
    int    n;             /* subscripts given (may be < rank: trailing All) */
    Expr** lit;           /* [n] literal spec, or NULL if computed */
    int*   reg;           /* [n] register with the computed index, else -1 */
    int    rhs_kind;      /* A_PARTSET: AK_ARR / AK_REAL / AK_COMPLEX */
} PartSpec;

void compile_partspec_free(PartSpec* p);

/* Program-owned Association read-op spec (Compile[] B1).  Mirrors PartSpec's
 * ownership EXACTLY: the three Exprs are DEEP COPIES taken at emit (the program
 * can outlive the body it was compiled from), the program owns every AssocSpec
 * and frees them in compiled_free, and an instruction's `imm.p` borrows one.
 * `assoc` is non-NULL only for a CONSTANT-association operand (a literal
 * `<|...|>`, or a global folded under COMPILE_FOLD_GLOBALS); for a declared
 * `_Association` argument it is NULL and the borrowed handle is read from the
 * operand register instead. */
typedef struct {
    Expr* key;      /* Lookup / membership key (literal), or NULL for Length/Values */
    Expr* deflt;    /* Lookup[a,k,default]'s default value, or NULL */
    Expr* assoc;    /* constant association operand, or NULL for an argument bag */
} AssocSpec;

void compile_assocspec_free(AssocSpec* p);

/* B4 higher-order transform spec: a program-owned compiled CALLEE (the embedded
 * function, compiled as `f[value]` — one machine scalar in, one out) plus an
 * optional constant source association.  Freed in compiled_free (the callee via
 * compiled_free, the assoc via expr_free); an instruction's imm.p borrows one.
 * Unlike PartSpec/AssocSpec the callee needs no Expr deep-copy — a
 * CompiledProgram is self-contained. */
typedef struct {
    struct CompiledProgram* callee;  /* compiled f[value]; owned */
    Expr* assoc;                     /* constant source association, or NULL */
} AssocCalleeSpec;

void compile_assoccallee_free(AssocCalleeSpec* p);

/* Scalar coercions defined in compiled_function.c and shared with the
 * Association opcodes (compile.c) so a looked-up value is coerced to a machine
 * scalar IDENTICALLY to how a scalar argument is boxed by cf_box — that
 * identity is the compiled/interpreted parity guarantee. */
bool cf_to_double(const Expr* e, double* out);
bool cf_to_ll(const Expr* e, long long* out);
bool cf_to_complex(const Expr* e, double* re, double* im);

/* ------------------------------------------------------------------ *
 *  The finished program                                               *
 * ------------------------------------------------------------------ *
 * Lives here rather than in compile.c because three modules need to see inside
 * it: the emitter/VM that builds and runs it, and the disassembler (disasm.c)
 * that renders it.  It stays out of the PUBLIC compile.h — clients hold it as
 * an opaque handle and go through the accessors. */

/* A strip-mined MAP loop lifted out as a self-contained program, so a worker
 * thread can run it with the ordinary `vm_run` entry over its own index range.
 *
 * Extracting rather than teaching `vm_run` to stop at an arbitrary pc is what
 * keeps the change out of the hot path entirely: a stop-pc test would cost a
 * comparison on EVERY dispatch, for a feature that concerns one loop. The
 * lifted copy ends in its own OP_RET, so the VM's inner loop is untouched. */
typedef struct {
    Instr*   code;        /* [n], internal jump targets rebased to 0 */
    size_t   n;
    uint32_t ri, rn;      /* loop index / element-count registers, in frame coords */
    /* Enough of the parent's frame shape to build a worker's own frame. Carried
     * here rather than reached through the CompiledProgram so that `vm_run`
     * needs no extra parameter — it is called on every scalar body too. */
    size_t   frame_slots;
    int      nreg, tile_base, ntiles;
} ParLoop;

/* One managed register: its final (relocated) register number and its container
 * type.  Enumerated at finalize over both managed ARGUMENT registers (an arg
 * declared _Real under WorkingPrecision, which lives in the scalar-bank arg
 * range) and every register of the managed bank, so frame entry/exit can init
 * and clear exactly the containers a call needs. */
typedef struct { int reg; CompileType type; } MgdSlot;

/* A program-owned arbitrary-precision literal container, pointed at from an
 * instruction immediate (MG_*CONST).  `kind`: 0 = mpfr_t, 1 = mpz_t, 2 = ncpx,
 * 3 = an MG_SPECIAL call descriptor.
 * Freed at compiled_free. */
#define MGD_CONST_SPECIAL 3   /* kind: an MgdSpecialCall (compile_mgd_special.h) */
typedef struct { int kind; void* ptr; } MgdConst;

struct CompiledProgram {
    Instr*      code;
    size_t      n;
    ParLoop*    ploops;       /* [nploops] parallelisable strip loops */
    int         nploops;
    PartSpec**  parts;        /* [nparts] general-Part subscript lists */
    int         nparts;
    AssocSpec** assocs;       /* [nassocs] Association read-op specs (B1) */
    int         nassocs;
    AssocCalleeSpec** callees; /* [ncallees] B4 higher-order transform specs */
    int         ncallees;
    Expr**      llrefs;       /* [nllrefs] folded global LinkedLists (LL_REF), one reference each */
    int         nllrefs;
    Expr**      cfdeps;       /* [ncfdeps] inlined global CompiledFunctions, one reference each */
    const char** cfdep_names; /* [ncfdeps] the symbol each was read from */
    int         ncfdeps;
    struct InterpNative** natives; /* [nnatives] InterpolatingFunction handles (IFN_R / V_IFN) */
    int         nnatives;
    struct NdFnVSite** vsites; /* [nvsites] A_NDFNV call-site descriptors */
    int         nvsites;
    bool        uses_llist;   /* any LL_* op: runs inside an undo frame */
    int         nreg;
    int         arr_base;     /* array registers are [arr_base, tile_base) */
    int         tile_base;    /* tile registers are [tile_base, nreg) */
    int         result_reg;
    int         ncse;         /* repeated subtrees hoisted by cse_plan */
    CompileType result_type;
    size_t      nargs;
    CompileType* arg_types;   /* [nargs] */
    unsigned char* argdep;    /* [nargs] which args are read */
    size_t      frame_slots;  /* registers + tile storage, in Slots */
    int         ntiles;       /* tile registers; storage is per-CALL, not per-program */
    bool        all_real;     /* every arg + result is CT_REAL, no array temps */
    /* The array result was CONSTRUCTED by the body (ConstantArray, Table, ...)
     * rather than derived from an array argument, so the interpreter running the
     * same body returns a List however the arguments were spelled.  See Val.built
     * in compile.c and the result-kind decision in compiled_function.c. */
    bool        result_built;
    bool        result_plain;   /* an array result is presented as a plain List (Normal[PVector]) */

    /* Arbitrary precision (managed scalars).  prec_bits == 0 for a machine
     * program, in which case every field below is zero/NULL and every managed
     * mechanism is inert — the machine path never enters the arena, never sizes
     * it, and vm_run's hot loop is unchanged. */
    long        prec_bits;      /* MPFR working precision in bits, or 0        */
    int         managed_base;   /* managed bank is [managed_base, nreg)        */
    MgdSlot*    mgd_slots;      /* every managed register (args + bank)        */
    int         nmgd_slots;
    MgdConst*   mgd_consts;     /* program-owned literal containers            */
    int         nmgd_consts;
};

/* Array and tile temporaries are allocated into virtual ranges and relocated to
 * contiguous banks above the scalar registers at finalize (see patch_reg).  A
 * slot is then always-scalar, always-array or always-tile, so teardown can never
 * mistake a double for a pointer. */
#define ARR_VREG  0x40000000
#define TILE_VREG 0x20000000
/* Managed (arbitrary-precision) register bank.  Relocated at finalize into the
 * fourth contiguous bank, ABOVE the tile bank: scalars, arrays, tiles, managed.
 * Its slots hold container pointers, so patch_reg treats it like the array/tile
 * banks (see compile.c).  Below TILE_VREG so patch_reg's descending threshold
 * tests stay well ordered. */
#define MGD_VREG  0x10000000

/* Managed arbitrary-precision constant helpers: materialised on the emit side
 * (compile_mgd.c) and read on the run side (compile_vm.c's load_arg /
 * mgd_ncpx_set_from_expr box a boxed argument into its container).  mpz is
 * unconditional (GMP is a hard dependency); mpfr rides the USE_MPFR guard. */
void mgd_const_free(MgdConst* mc);
bool mgd_mpz_from_expr(mpz_ptr z, const Expr* e);
#ifdef USE_MPFR
#include <mpfr.h>
bool mgd_mpfr_from_expr(mpfr_ptr m, const Expr* e);
#endif

/* Complex op selectors carried in imm.i of MG_CBIN / MG_CUN (ncpx kernels have
 * heterogeneous signatures, so a selector is cleaner than a function pointer;
 * the working precision is read from the output container).  Set by the emitter
 * (compile_mgd.c) and switched on by the VM (compile_vm.c), so it is shared. */
enum { MGC_ADD = 0, MGC_SUB, MGC_MUL, MGC_DIV, MGC_POW,          /* binary */
       MGC_NEG, MGC_EXP, MGC_LOG, MGC_SIN, MGC_COS, MGC_SQRT,    /* -> complex */
       MGC_ABS, MGC_ARG,                                         /* -> real   */
       MGC_TAN, MGC_CSC, MGC_SEC, MGC_COT };                     /* -> complex */

/* Association value <-> machine-scalar coercions, shared between the emit side
 * (compile_assoc.c) and the VM (compile_vm.c: vm_assoc_values builds a packed
 * vector, vm_assoc_higher/_set box entry values).  assoc_value_to_slot /
 * assoc_slot_to_value coerce a value IDENTICALLY to how a scalar argument is
 * boxed, which is the compiled/interpreted parity guarantee; assoc_elem_ndt
 * picks the packed dtype for a vector of values of a given element type. */
NDType assoc_elem_ndt(CompileType e);
bool   assoc_value_to_slot(const Expr* v, CompileType t, Slot* out);
Expr*  assoc_slot_to_value(Slot s, CompileType t);

/* Kind of each opcode, indexed by opcode.  Defined in optimize.c. */
extern const unsigned char compile_op_kind[OP__COUNT];

/* Length of the register run an instruction reads from `a` (K_CALL, K_NARY,
 * K_ARANGE, K_NARYV): `flags`, except K_NARYV, which keeps the tile's position
 * in the high byte. */
static inline unsigned instr_run_len(const Instr* c) {
    return compile_op_kind[c->op] == K_NARYV ? NARYV_NS(c->flags) : (unsigned)c->flags;
}

/* Optimise `code` (length *n, updated in place) for a program with `nreg`
 * registers whose array bank starts at `arr_base`, and whose result lives in
 * *result_reg.  The scalar bank is renamed and re-packed (optimize.c,
 * "Register renaming and compaction"), so *nreg, *arr_base, *tile_base and
 * *result_reg come back updated; registers [0, nfixed) -- the arguments -- keep
 * their numbers, as does every register an operand run or an opaque
 * instruction names.  Registers in
 * [arr_base, tile_base) are array handles and are never touched by the scalar
 * passes; registers >= tile_base are strip-mining tiles, which may be hoisted or
 * removed but never copied (a MOVE would alias two tiles onto one buffer).
 *
 * Purely a bytecode-to-bytecode transform: same observable results, fewer
 * instructions.  Returns false only on allocation failure, in which case `code`
 * is left exactly as it was (the caller can still run it). */
bool compile_optimize(Instr* code, size_t* n, int* nreg, int* arr_base, int* tile_base,
                      int* result_reg, int nfixed);

/* ------------------------------------------------------------------ *
 *  Delegated ND dispatch tables                                       *
 * ------------------------------------------------------------------ *
 * The tables themselves (ND_FNS / ND_REDS / ND_FN2S) and their lookup/result
 * helpers live in compile_ndtables.c.  The SPEC STRUCTS are declared here
 * because three phases meet on them: the inference pass and the emitter build
 * and read them at compile time (nd_fn_lookup / nd_fn_result, ...), the
 * disassembler renders their head name (nd_*_head_name), and the VM
 * DEREFERENCES one through an instruction immediate (imm.p) at run time
 * (A_NDFN / V_NDRED / A_NDFN2). */

/* Allowed OPERAND element types, one bit per CompileType element (CT_INT etc.).
 * `elems == 0` means "any element type".  A head whose fast path CONVERTS a
 * dtype must exclude that type here, because A_NDFN carries no result-dtype
 * field to catch a promise/result mismatch at run time. */
#define NDF_INT   (1u << (unsigned)CT_INT)
#define NDF_REAL  (1u << (unsigned)CT_REAL)
#define NDF_CPLX  (1u << (unsigned)CT_COMPLEX)

typedef struct {
    const char* head;
    Expr* (*fn)(Expr*);
    int nextra;        /* trailing INTEGER arguments, passed through as written */
    int rank_rule;
    bool int_result;   /* result is an int64 array regardless of the operand's
                        * element type (Ordering: a permutation is integer) */
    unsigned elems;    /* allowed operand element types (NDF_* bits); 0 = any */
    bool complex_result; /* result is a complex array from a REAL/INT operand
                          * (Fourier / InverseFourier: real in, complex out).
                          * The delegate must ALWAYS return NDT_COMPLEX64 (its
                          * fourier_compile wrapper does) so the buffer matches
                          * the CT_COMPLEX register the compiler promises here. */
    bool real_result;  /* result is a REAL array whatever the operand's element
                        * type (SingularValueList of a complex matrix) */
    bool extra_real;     /* this row's trailing arguments are machine REALS,
                          * not integers (MatrixPower[m, s] with a real s).  A
                          * head with both forms has two rows; nd_fn_lookup
                          * finds the integer one, nd_fn_lookup_real the real
                          * one, and the emitter picks by the argument's type
                          * (A_NDFN's flags stay the plain run length). */
} NdFnSpec;

typedef struct {
    const char* head;
    Expr* (*fn)(Expr*);
    bool  int_ok;      /* exact over an int64 array, result CT_INT (Max/Min select) */
    int   rank;        /* required operand rank; 0 = any of {1, 2} (Norm) */
    bool  int_result;  /* result is Integer for a REAL operand regardless of the
                        * reduction's numeric kind (MatrixRank: a rank is an int) */
    int   nextra;      /* trailing INTEGER args past the array (RankedMin/Max: 1),
                        * passed through as written; 0 for the plain reductions */
    bool  bool_result; /* a predicate: True/False for an int or real operand
                        * (DuplicateFreeQ); the register is CT_BOOL */
} NdRedSpec;

typedef enum { R2_DOT, R2_SOLVE, R2_VEC, R2_JOIN, R2_MATRIX, R2_PRED, R2_KRON, R2_MATVEC, R2_OUTER } NdFn2Rank;
typedef enum { NDF2_PROMOTE, NDF2_SAME, NDF2_EXACT } NdFn2Elem;

typedef struct {
    const char* head;
    Expr* (*fn)(Expr*);
    unsigned  elems;      /* allowed operand element types (NDF_* bits), both operands */
    NdFn2Rank rank2;
    NdFn2Elem elem;
} NdFn2Spec;

/* Table lookup + static result-type resolution.  Used by the inference pass and
 * the emitter; `na` is the call's argument count (array + trailing ints). */
/* Variadic delegated heads (A_NDFNV; table + matcher in compile_ndfnv.c).
 *
 * A row's `sig` spells one character per CALL argument:
 *   'a'  rank-1 machine array          'm'  rank-2 machine array
 *   'v'  rank-1 or rank-2 array        'i'  machine Integer scalar
 *   'r'  machine Real scalar (an Integer argument is widened, as the
 *        interpreter's numericalisation would)
 *   'k'  a compile-time LITERAL: any expression free of the body's arguments
 *        and locals (a string, an option rule, a numeric list, a filter-model
 *        call), evaluated ONCE when the body is compiled and spliced into
 *        every rebuilt call
 *   'P'  a syntactic List of two rank-1 arrays, {a, b} (RecurrenceFilter's
 *        coefficient pair, which is ragged and so cannot be one tensor)
 * The result is an array of element type `res_elem` ('R' real, 'C' complex,
 * 'I' integer, 'S' the element type of argument `data_arg` with Integer
 * widened to Real) and rank `res_rank` (0 = the rank of argument
 * `data_arg`).  `elems` gates the operand element types (NDF_* bits; 0 =
 * any).  The delegate BORROWS the rebuilt call and returns a fresh NDArray
 * whose dtype the VM checks against the promise, or NULL / a non-array to
 * decline -- the interpreter then answers, with any message. */
#define NDFNV_MAX_ARGS 8
typedef struct {
    const char* head;
    const char* sig;
    Expr* (*fn)(Expr*);
    char        res_elem;
    int         res_rank;
    int         data_arg;
    unsigned    elems;
} NdFnVSpec;

/* Program-owned per-call-site descriptor of an A_NDFNV instruction (same
 * ownership as PartSpec: built at emit, owned by the program, freed in
 * compiled_free). `lit` holds the evaluated literal arguments (deep, owned). */
typedef struct NdFnVSite {
    const NdFnVSpec* spec;
    int           nargs;
    char          kind[NDFNV_MAX_ARGS];   /* the row's sig, one per argument */
    Expr*         lit[NDFNV_MAX_ARGS];    /* 'k' arguments, else NULL */
    unsigned char sct[NDFNV_MAX_ARGS];    /* scalar run: CT_INT or CT_REAL, in order */
    int           narr, nsc;
    CompileType   result;
} NdFnVSite;

void compile_ndfnv_site_free(NdFnVSite* s);
const char* nd_fnv_head_name(const void* imm);

const NdFnSpec*  nd_fn_lookup(const char* h, size_t na);
const NdFnSpec*  nd_fn_lookup_real(const char* h, size_t na);
CompileType      nd_fn_result(const NdFnSpec* s, CompileType ta);
const NdRedSpec* nd_red_lookup(const char* h, size_t na);
CompileType      nd_red_result(const NdRedSpec* s, CompileType ta);

/* Norm[array, p] two-arg validator + V_NORM immediate encoder (compile_ndtables.c).
 * True iff ndla_norm answers this (literal p, operand type) as a machine Real. */
bool nd_norm2_encode(const Expr* p, CompileType ta, double* imm_r);

/* Norm[{e1,...}, p] over a List literal -> an unevaluated scalar-arithmetic tree
 * (Sqrt/Plus/Max of Abs), or NULL when the operand is not an expandable list
 * literal (a declared-array operand, an induced matrix norm, an empty vector).
 * Defined in compile.c; called by both emit_node and infer_type so the two
 * passes agree on which Norm calls become scalar bodies. */
Expr* norm_try_expand(const Expr* e);
/* Power[E, x] as an owned Exp[x], or NULL (compile.c). */
Expr* compile_e_power_as_exp(const Expr* e);

/* Multinomial[n1, ..., nk] -> the unevaluated product of Binomials over the
 * partial sums (1 for k <= 1).  Defined in compile.c; used by emit_node and
 * infer_type alike. */
Expr* multinomial_try_expand(const Expr* e);

/* Chop[arr, rest...] / Clip[arr, rest...] over a rank-1 array lower by mapping
 * the SCALAR lowering over the buffer: Map[Function[H[Slot[1], rest...]], arr].
 * The array answer is then the scalar one applied elementwise, bit for bit, and
 * every argument form (Chop's delta, Clip's bound list) rides the scalar arm
 * with no new machinery.  Built here and used by BOTH emit_mathfn and infer_type
 * so the two passes accept the array form on exactly the same inputs -- the Map
 * lowering's own source-elem == result-elem gate is the single decision.
 * Returns the Map node (caller owns and frees it), NULL on allocation failure. */
Expr* build_map_scalar_over_array(const char* h, Expr* const* A, size_t na);

const NdFn2Spec* nd_fn2_lookup(const char* h, size_t na);
CompileType      nd_fn2_result(const NdFn2Spec* s, CompileType ta, CompileType tb);

/* The name of the head an instruction delegates to, for the disassembler.
 * Without these an A_NDFN disassembles as "A_NDFN" and a V_NDRED as
 * "V_NDRED(V0, V0)", neither of which says WHICH head was delegated -- and
 * telling Mean from Median in a bytecode dump is the whole point of having a
 * dump.  `imm` is the instruction's Slot.p; NULL-safe. */
const char* nd_fn_head_name(const void* imm);
const char* nd_red_head_name(const void* imm);
const char* nd_fn2_head_name(const void* imm);

#endif /* MATHILDA_COMPILE_INTERNAL_H */
