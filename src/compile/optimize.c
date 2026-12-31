/* Mathilda — Compile[] engine: bytecode optimiser.
 *
 * A bytecode-to-bytecode transform run once, at the end of compilation, between
 * the emitter and the finished program.  The emitter is deliberately naive — it
 * lowers each Expr node independently — so the redundancy it leaves behind is
 * regular and cheap to remove here rather than complicating every lowering.
 *
 * Passes, in order:
 *   1. value numbering (per basic block) — constant folding, CSE, copy
 *      propagation, algebraic identities
 *   2. dead-code elimination, driven by real liveness over the CFG
 *   3. loop-invariant code motion
 *   4. compaction — drop the NOPs left by 1-3 and remap jump targets
 * with 1 and 2 repeated after 3, since hoisting exposes more of both.
 *
 * Invariants every pass must preserve:
 *   - Array registers (>= arr_base) and the impure K_ARR opcodes are never
 *     touched: they allocate, free and can fail, and their ownership is encoded
 *     in instruction flags rather than in the dataflow.
 *   - Instruction *indices* may only change in the compaction/rebuild step,
 *     which remaps every jump target in the same pass.
 *   - Results must be bitwise identical.  Nothing here reassociates floating
 *     point or contracts a multiply-add; folding computes with exactly the
 *     operation the VM would have run.
 */
#include "compile_internal.h"
#include "../mth_machine_pow.h"   /* mth_powi_machine: OP_POWI_R folds as the VM computes it */
#include <stdlib.h>
#include <string.h>
#include <math.h>

/* The kind table, generated from the same OPLIST as the opcode enum and the
 * VM's jump table — a new opcode cannot be added to one and missed by another. */
#define X(name, kind) kind,
const unsigned char compile_op_kind[OP__COUNT] = { OPLIST };
#undef X

/* ------------------------------------------------------------------ *
 *  Instruction shape                                                  *
 * ------------------------------------------------------------------ */
/* Which fields of an instruction are register reads, which is the register
 * write, and whether it is safe to remove or reorder. */
typedef struct {
    unsigned char wd;      /* writes R[dst] */
    unsigned char rd;      /* reads  R[dst] */
    unsigned char ra;      /* reads  R[a]   */
    unsigned char rb;      /* reads  R[b]   */
    unsigned char pure;    /* no side effects: removable when the result is dead */
    unsigned char jump;    /* `b` is a branch target, NOT a register */
} OpDesc;

/* Opcodes whose operands are a RUN of registers starting at `a`, `flags` long,
 * rather than the usual fixed fields.  Liveness and DCE walk the run by hand. */
static bool op_reads_range(unsigned op) {
    unsigned k = compile_op_kind[op];
    return k == K_CALL || k == K_NARY || k == K_ARANGE || k == K_NARYV;
}

static OpDesc op_desc(unsigned op) {
    OpDesc o;
    memset(&o, 0, sizeof o);
    switch (compile_op_kind[op]) {
        case K_NOP:                                                     break;
        case K_CONST:  o.wd = 1;                            o.pure = 1; break;
        case K_MOVE:   o.wd = 1;             o.ra = 1;      o.pure = 1; break;
        case K_UN:
        case K_KERN1:
        /* A binary op with its constant operand in the immediate reads ONE
         * register, which is exactly why it exists. */
        case K_BINK:
        case K_POWI:   o.wd = 1;             o.ra = 1;      o.pure = 1; break;
        case K_BIN:
        case K_KERN2:  o.wd = 1;             o.ra = 1; o.rb = 1;
                                                            o.pure = 1; break;
        case K_INC:    o.wd = 1; o.rd = 1;                  o.pure = 1; break;
        case K_JMP:                                      o.jump = 1;    break;
        case K_JZ:                           o.ra = 1;   o.jump = 1;    break;
        /* increment + test + branch in one: reads and writes the counter,
         * reads the limit, and `b` is a target rather than a register. */
        case K_LOOP:   o.wd = 1; o.rd = 1;   o.ra = 1;   o.jump = 1;    break;
        /* Fans the FOLLOWING strip loop out across threads, or falls through to
         * run it serially.  Reads the counter and the limit and writes neither
         * (each thread works on its own copy), but it must never be moved,
         * duplicated or removed: it decides how the range that follows is
         * executed, so it is a branch and it is not pure. */
        case K_APAR:             o.rd = 1;   o.ra = 1;   o.jump = 1;    break;
        case K_RET:              o.rd = 1;                              break;
        /* Array ops allocate, free, and can fail.  Treated as reading and
         * writing all three operands and never removable — the scalar passes
         * simply flow around them. */
        case K_ARR:    o.wd = 1; o.rd = 1;   o.ra = 1; o.rb = 1;        break;
        /* Writes array memory (or fails on a shape mismatch): impure, so never
         * removed or hoisted, but it owns nothing, so unlike K_ARR it does not
         * force the surrounding fused loop out of the optimiser's reach. */
        case K_ASTORE:           o.rd = 1;   o.ra = 1; o.rb = 1;        break;
        /* A call reads a RANGE of registers, which this descriptor cannot
         * express, so `ra` stays clear and the range is handled explicitly in
         * liveness and DCE.  Not marked pure: removing or duplicating a call
         * would change which programs fail, and a failing callee is what routes
         * the whole evaluation back to the interpreter. */
        case K_CALL:   o.wd = 1;                                        break;
        /* Same range-of-operands shape as a call, but a machine kernel is pure:
         * it may be common-subexpression-eliminated and dropped when dead. */
        case K_NARY:   o.wd = 1;                            o.pure = 1; break;
        /* Its strip-mined twin also reads the tile in `b`. */
        case K_NARYV:  o.wd = 1;                       o.rb = 1; o.pure = 1; break;
        /* Strip-mined reduction step: accumulates into dst, so it READS dst as
         * well as writing it — which is also what keeps LICM from hoisting it
         * out of the tile loop. */
        case K_VACC:   o.wd = 1; o.rd = 1;   o.ra = 1;      o.pure = 1; break;
        /* One axis of a subscript folded into the running flat index: reads and
         * writes that index, reads the subscript in `a` and the array in `b`.
         * NOT pure — it carries the per-axis range check, and a check removed
         * because its index turned out to be dead is a check that no longer
         * catches u[[1, n + 5]]. */
        case K_AIDX:   o.wd = 1; o.rd = 1;   o.ra = 1; o.rb = 1;        break;
        /* Array op over a RANGE of registers (`a` .. `a`+flags-1), like a call:
         * `ra` stays clear because one field cannot describe a run, and the run
         * is walked explicitly by liveness and DCE (op_reads_range). */
        case K_ARANGE: o.wd = 1; o.rd = 1;             o.rb = 1;        break;
        /* A read of array memory.  Same operands as K_BIN, but impure: a store
         * to the same buffer may sit between two identical loads, so CSE would
         * fold away a re-read that has to happen and LICM would hoist a load out
         * of the very loop that changes it. */
        case K_ALOAD:  o.wd = 1;             o.ra = 1; o.rb = 1;        break;
        default:                                                        break;
    }
    return o;
}

/* Immediates are only partly meaningful, and which part depends on the kind, so
 * value numbering compares them per kind rather than memcmp-ing the union (whose
 * unused bytes are indeterminate for everything except CONST, which the emitter
 * zero-fills for exactly this reason). */
static bool imm_eq(unsigned op, Slot x, Slot y) {
    switch (compile_op_kind[op]) {
        /* A K_BINK immediate is a value, and it was copied from a CONST
         * immediate, which the emitter zero-fills for exactly this reason. */
        case K_BINK:
        case K_CONST: return memcmp(&x, &y, sizeof x) == 0;
        case K_POWI:
        case K_AIDX:                          /* the axis number */
        case K_INC:   return x.i == y.i;
        case K_KERN1:
        case K_KERN2: return x.p == y.p;
        default:      return true;             /* immediate carries no value */
    }
}

/* ------------------------------------------------------------------ *
 *  Control-flow graph                                                 *
 * ------------------------------------------------------------------ */
typedef struct {
    size_t   n;            /* instruction count */
    int      nreg;
    int      arr_base;     /* registers in [arr_base, tile_base) are array handles */
    int      tile_base;    /* registers >= this are tile pointers */
    Instr*   code;

    size_t   nblk;
    size_t*  blk_start;    /* [nblk] first instruction of each block */
    size_t*  blk_end;      /* [nblk] one past the last */
    int*     blk_of;       /* [n] block index of each instruction */
    size_t   succ[2];      /* scratch */

    size_t   nw;           /* bitset words per register set */
    uint64_t* live_in;     /* [nblk * nw] */
    uint64_t* live_out;    /* [nblk * nw] */
} Opt;

/* A register whose slot holds a POINTER rather than a number: an array handle or
 * a tile buffer.  The scalar passes must not fold, rewrite or duplicate these —
 * in particular CSE must never turn a tile-producing op into a MOVE, which would
 * copy the pointer and silently alias two tiles onto one buffer. */
static bool is_ptr_reg(const Opt* o, int r) { return r >= o->arr_base; }
static bool is_tile_reg(const Opt* o, int r) { return r >= o->tile_base; }

static void bs_set(uint64_t* s, int r)   { s[r >> 6] |= (uint64_t)1 << (r & 63); }
static void bs_clr(uint64_t* s, int r)   { s[r >> 6] &= ~((uint64_t)1 << (r & 63)); }
static bool bs_get(const uint64_t* s, int r) { return (s[r >> 6] >> (r & 63)) & 1u; }

/* Does this kind end a block by branching?  Every pass that walks jump targets
 * must agree on this set — there are four such places, and a new branch kind
 * added to only three of them corrupts the CFG silently. */
static bool kind_branches(int k) {
    return k == K_JMP || k == K_JZ || k == K_LOOP || k == K_APAR;
}

/* Successors of the block ending at instruction `e`.  Returns the count and
 * fills o->succ. */
static int succ_of(Opt* o, size_t e) {
    unsigned op = o->code[e].op;
    int k = compile_op_kind[op];
    if (k == K_RET) return 0;
    if (k == K_JMP) { o->succ[0] = o->code[e].b; return 1; }
    if (k == K_JZ || k == K_LOOP || k == K_APAR) {
        o->succ[0] = o->code[e].b; o->succ[1] = e + 1;
        return (e + 1 < o->n) ? 2 : 1;
    }
    if (e + 1 < o->n) { o->succ[0] = e + 1; return 1; }
    return 0;
}

static bool build_cfg(Opt* o) {
    unsigned char* leader = calloc(o->n + 1, 1);
    o->blk_of = malloc(o->n * sizeof(int));
    if (!leader || !o->blk_of) { free(leader); return false; }

    leader[0] = 1;
    for (size_t i = 0; i < o->n; i++) {
        int k = compile_op_kind[o->code[i].op];
        if (kind_branches(k)) {
            size_t t = o->code[i].b;
            if (t < o->n) leader[t] = 1;
            if (i + 1 < o->n) leader[i + 1] = 1;
        } else if (k == K_RET && i + 1 < o->n) {
            leader[i + 1] = 1;
        }
    }

    o->nblk = 0;
    for (size_t i = 0; i < o->n; i++) if (leader[i]) o->nblk++;
    o->blk_start = malloc(o->nblk * sizeof(size_t));
    o->blk_end   = malloc(o->nblk * sizeof(size_t));
    if (!o->blk_start || !o->blk_end) { free(leader); return false; }

    size_t b = 0;
    for (size_t i = 0; i < o->n; i++) {
        if (leader[i]) { if (b) o->blk_end[b - 1] = i; o->blk_start[b++] = i; }
        o->blk_of[i] = (int)(b - 1);
    }
    o->blk_end[o->nblk - 1] = o->n;
    free(leader);
    return true;
}

/* Backward liveness over the CFG, at register granularity. */
static bool liveness(Opt* o) {
    o->nw = (size_t)((o->nreg + 63) / 64);
    if (o->nw == 0) o->nw = 1;
    size_t words = o->nblk * o->nw;
    uint64_t* use = calloc(words, sizeof(uint64_t));
    uint64_t* def = calloc(words, sizeof(uint64_t));
    o->live_in  = calloc(words, sizeof(uint64_t));
    o->live_out = calloc(words, sizeof(uint64_t));
    if (!use || !def || !o->live_in || !o->live_out) {
        free(use); free(def); return false;
    }

    /* Per block: `use` = read before any write in the block; `def` = written. */
    for (size_t b = 0; b < o->nblk; b++) {
        uint64_t* u = use + b * o->nw;
        uint64_t* d = def + b * o->nw;
        for (size_t i = o->blk_start[b]; i < o->blk_end[b]; i++) {
            const Instr* c = &o->code[i];
            OpDesc s = op_desc(c->op);
            if (s.rd && !bs_get(d, (int)c->dst)) bs_set(u, (int)c->dst);
            if (s.ra && !bs_get(d, (int)c->a))   bs_set(u, (int)c->a);
            if (s.rb && !s.jump && !bs_get(d, (int)c->b)) bs_set(u, (int)c->b);
            if (op_reads_range(c->op))
                for (unsigned k = 0; k < instr_run_len(c); k++)
                    if (!bs_get(d, (int)c->a + (int)k)) bs_set(u, (int)c->a + (int)k);
            if (s.wd) bs_set(d, (int)c->dst);
        }
    }

    bool changed = true;
    while (changed) {
        changed = false;
        for (size_t bi = o->nblk; bi-- > 0; ) {
            uint64_t* out = o->live_out + bi * o->nw;
            int ns = succ_of(o, o->blk_end[bi] - 1);
            for (int s = 0; s < ns; s++) {
                size_t sb = (size_t)o->blk_of[o->succ[s]];
                const uint64_t* si = o->live_in + sb * o->nw;
                for (size_t w = 0; w < o->nw; w++)
                    if ((out[w] | si[w]) != out[w]) { out[w] |= si[w]; changed = true; }
            }
            uint64_t* in = o->live_in + bi * o->nw;
            const uint64_t* u = use + bi * o->nw;
            const uint64_t* d = def + bi * o->nw;
            for (size_t w = 0; w < o->nw; w++) {
                uint64_t v = u[w] | (out[w] & ~d[w]);
                if (v != in[w]) { in[w] = v; changed = true; }
            }
        }
    }
    free(use); free(def);
    return true;
}

/* ------------------------------------------------------------------ *
 *  Pass 1: value numbering (fold / CSE / copy propagation)            *
 * ------------------------------------------------------------------ */
/* A value-numbering entry: the computation `op(a, b, imm)` is available in
 * register `dst`.  `a` / `b` are 0 when the opcode does not read them. */
typedef struct {
    unsigned op; uint32_t a, b; Slot imm; uint32_t dst; bool valid;
    uint32_t next;          /* next entry in the same hash bucket, or VN_NIL */
} VNEntry;
#define VN_NIL UINT32_MAX

/* The immediate form of a binary opcode, or 0 if it has none.
 *
 * `konst_is_b` says which operand is the constant.  A commutative op takes the
 * same form either way; a comparison with the constant on the LEFT becomes the
 * SWAPPED predicate rather than a second opcode, which is NaN-safe (`k < x` and
 * `x > k` are both false when x is NaN — unlike negating a predicate, which
 * would flip a NaN comparison from false to true).
 *
 * Complex forms are deliberately absent: the immediate is a Slot, so a complex
 * constant fits, but complex bodies are dominated by the arithmetic itself
 * rather than by dispatch, and every added opcode is a line of VM to keep
 * correct. */
static uint16_t bink_of(unsigned op, bool konst_is_b) {
    switch (op) {
        case OP_ADD_R: return OP_ADD_RK;              /* commutative */
        case OP_MUL_R: return OP_MUL_RK;
        case OP_ADD_I: return OP_ADD_IK;
        case OP_MUL_I: return OP_MUL_IK;
        case OP_SUB_R: return konst_is_b ? OP_SUB_RK : OP_SUB_KR;
        case OP_SUB_I: return konst_is_b ? OP_SUB_IK : OP_SUB_KI;
        case OP_DIV_R: return konst_is_b ? OP_DIV_RK : OP_DIV_KR;
        case OP_LT_R:  return konst_is_b ? OP_LT_RK  : OP_GT_RK;
        case OP_LE_R:  return konst_is_b ? OP_LE_RK  : OP_GE_RK;
        case OP_GT_R:  return konst_is_b ? OP_GT_RK  : OP_LT_RK;
        case OP_GE_R:  return konst_is_b ? OP_GE_RK  : OP_LE_RK;
        case OP_LT_I:  return konst_is_b ? OP_LT_IK  : OP_GT_IK;
        case OP_LE_I:  return konst_is_b ? OP_LE_IK  : OP_GE_IK;
        case OP_GT_I:  return konst_is_b ? OP_GT_IK  : OP_LT_IK;
        case OP_GE_I:  return konst_is_b ? OP_GE_IK  : OP_LE_IK;
        default:       return 0;
    }
}

/* Constant-fold `op` over known operand constants.  Computes with exactly the
 * expression the VM would have executed, so the folded value is bit-identical.
 * Returns false for anything not folded (always safe).
 *
 * An integer operation that OVERFLOWS is simply not folded, whether or not the
 * instruction carries IF_NOCHK.  Leaving it in place is correct under both
 * settings — checked, the runtime test fires and the call falls back to the
 * interpreter; wrapping, the VM produces the same wrapped value this would
 * have.  Folding it instead would bake a wrapped constant into a program that
 * was supposed to defer to the interpreter, which is the very bug the runtime
 * checks exist to prevent, and it would do so only when the optimiser happened
 * to run. */
#define FOLD_I(call)  do { if (call) return false; } while (0)
static bool fold_op(unsigned op, Slot a, Slot b, Slot imm, Slot* out) {
    Slot r; memset(&r, 0, sizeof r);
    switch (op) {
        case OP_I2R: r.r = (double)a.i; break;
        case OP_I2C: r.z = (double)a.i; break;
        case OP_R2C: r.z = a.r;         break;
        case OP_ADD_I: FOLD_I(ci_add(a.i, b.i, &r.i)); break;
        case OP_SUB_I: FOLD_I(ci_sub(a.i, b.i, &r.i)); break;
        case OP_MUL_I: FOLD_I(ci_mul(a.i, b.i, &r.i)); break;
        case OP_ADD_R: r.r = a.r + b.r; break;
        case OP_SUB_R: r.r = a.r - b.r; break;
        case OP_MUL_R: r.r = a.r * b.r; break;
        case OP_DIV_R: r.r = a.r / b.r; break;
        case OP_ADD_C: r.z = a.z + b.z; break;
        case OP_SUB_C: r.z = a.z - b.z; break;
        case OP_MUL_C: r.z = a.z * b.z; break;
        case OP_DIV_C: r.z = a.z / b.z; break;
        case OP_NEG_I: FOLD_I(ci_neg(a.i, &r.i)); break;
        case OP_NEG_R: r.r = -a.r;      break;
        case OP_NEG_C: r.z = -a.z;      break;
        case OP_INV_R: r.r = 1.0 / a.r; break;
        case OP_INV_C: r.z = 1.0 / a.z; break;
        case OP_SQRT_R: r.r = sqrt(a.r); break;
        case OP_EXP_R:  r.r = exp(a.r);  break;
        case OP_LOG_R:  r.r = log(a.r);  break;
        case OP_SIN_R:  r.r = sin(a.r);  break;
        case OP_COS_R:  r.r = cos(a.r);  break;
        case OP_ABS_I:  FOLD_I(ci_abs(a.i, &r.i)); break;
        case OP_ABS_R:  r.r = fabs(a.r); break;
        case OP_LT_I: r.i = a.i <  b.i; break;
        case OP_LE_I: r.i = a.i <= b.i; break;
        case OP_GT_I: r.i = a.i >  b.i; break;
        case OP_GE_I: r.i = a.i >= b.i; break;
        /* Real comparisons are NOT folded: the VM applies Internal`$EqualTolerance
         * read at call time (equal_tol.h), which compile time cannot know. */
        case OP_NOT:  r.i = !a.i;       break;
        case OP_AND:  r.i = a.i && b.i; break;
        case OP_OR:   r.i = a.i || b.i; break;
        case OP_MAX_R: r.r = a.r > b.r ? a.r : b.r; break;
        case OP_MIN_R: r.r = a.r < b.r ? a.r : b.r; break;
        case OP_MAX_I: r.i = a.i > b.i ? a.i : b.i; break;
        case OP_MIN_I: r.i = a.i < b.i ? a.i : b.i; break;
        /* Immediate forms.  `b` is unused; the constant lives in `imm`.  Written
         * as the identical C expression to the VM's, so folding one is
         * bit-identical to executing it. */
        case OP_ADD_RK: r.r = a.r + imm.r; break;
        case OP_SUB_RK: r.r = a.r - imm.r; break;
        case OP_SUB_KR: r.r = imm.r - a.r; break;
        case OP_MUL_RK: r.r = a.r * imm.r; break;
        case OP_DIV_RK: r.r = a.r / imm.r; break;
        case OP_DIV_KR: r.r = imm.r / a.r; break;
        case OP_ADD_IK: FOLD_I(ci_add(a.i, imm.i, &r.i)); break;
        case OP_SUB_IK: FOLD_I(ci_sub(a.i, imm.i, &r.i)); break;
        case OP_SUB_KI: FOLD_I(ci_sub(imm.i, a.i, &r.i)); break;
        case OP_MUL_IK: FOLD_I(ci_mul(a.i, imm.i, &r.i)); break;
        case OP_LT_IK: r.i = a.i <  imm.i; break;
        case OP_LE_IK: r.i = a.i <= imm.i; break;
        case OP_GT_IK: r.i = a.i >  imm.i; break;
        case OP_GE_IK: r.i = a.i >= imm.i; break;
        case OP_POWI_R:                      /* exactly the VM's OP_POWI_R */
            r.r = mth_powi_machine(a.r, (int64_t)imm.i);
            break;
        default: return false;
    }
    /* Never fold to an infinity or NaN.  At run time the operation raises the
     * IEEE flag that hands the call to the interpreter (compile_underflow.h);
     * a folded constant raises nothing, so a later op that absorbs it
     * (Exp[-inf] = 0.) would return a finite answer the interpreter never
     * gives.  Leaving the instruction in place keeps the flag. */
    switch (op) {
        case OP_I2C: case OP_R2C: case OP_ADD_C: case OP_SUB_C: case OP_MUL_C:
        case OP_DIV_C: case OP_NEG_C: case OP_INV_C:
            if (!isfinite(creal(r.z)) || !isfinite(cimag(r.z))) return false;
            break;
        case OP_I2R: case OP_ADD_R: case OP_SUB_R: case OP_MUL_R: case OP_DIV_R:
        case OP_NEG_R: case OP_INV_R: case OP_SQRT_R: case OP_EXP_R: case OP_LOG_R:
        case OP_SIN_R: case OP_COS_R: case OP_ABS_R: case OP_MAX_R: case OP_MIN_R:
        case OP_ADD_RK: case OP_SUB_RK: case OP_SUB_KR: case OP_MUL_RK:
        case OP_DIV_RK: case OP_DIV_KR: case OP_POWI_R:
            if (!isfinite(r.r)) return false;
            break;
        default: break;                      /* integer / boolean results */
    }
    *out = r;
    return true;
}

/* Hash of the fields value numbering compares: op, the operands the opcode
 * reads, and the part of the immediate imm_eq looks at.  Two entries imm_eq
 * calls equal hash equal. */
static uint64_t vn_hash(unsigned op, uint32_t a, uint32_t b, Slot imm) {
    uint64_t h = (uint64_t)op * 0x9E3779B97F4A7C15u;
    h = (h ^ a) * 0xff51afd7ed558ccdu;
    h = (h ^ b) * 0xc4ceb9fe1a85ec53u;
    uint64_t w[(sizeof(Slot) + 7) / 8];
    size_t nw = 0;
    switch (compile_op_kind[op]) {
        case K_BINK:
        case K_CONST: memset(w, 0, sizeof w); memcpy(w, &imm, sizeof imm); nw = sizeof w / 8; break;
        case K_POWI:
        case K_AIDX:
        case K_INC:   w[0] = (uint64_t)imm.i; nw = 1; break;
        case K_KERN1:
        case K_KERN2: w[0] = (uint64_t)(uintptr_t)imm.p; nw = 1; break;
        default:      break;
    }
    for (size_t i = 0; i < nw; i++) h = (h ^ w[i]) * 0xff51afd7ed558ccdu;
    /* full avalanche: the bucket is taken from the LOW bits, and a small
     * integer constant (2., 3., ...) differs only in its high bits */
    h ^= h >> 33; h *= 0xff51afd7ed558ccdu;
    h ^= h >> 33; h *= 0xc4ceb9fe1a85ec53u;
    return h ^ (h >> 33);
}

/* Value numbering, per basic block.  Linear in the block: the entries live in a
 * hash keyed on (op, operands, immediate), and every register keeps a list of
 * the entries that NAME it (as dst, a or b), so a write kills exactly those
 * entries instead of scanning the table.  Register renaming gives nearly every
 * temporary its own register, so entries are almost never killed and the old
 * linear table grew with the block: search and kill were O(n) per instruction
 * (97% of the compile time of a 4797-leaf sum).  The decisions are unchanged:
 * at most one live entry ever has a given key (an instruction whose key is
 * already present takes the CSE branch and adds none), so a hash hit finds the
 * same entry the first-match scan did.
 *
 * The constant / alias tables are reset at every block start and opaque array
 * op; a reset now undoes only the registers touched since the last one, rather
 * than sweeping all nreg -- which made a body of many small blocks quadratic. */
static bool pass_vn(Opt* o, bool* progress) {
    int nreg = o->nreg;
    size_t n = o->n ? o->n : 1;
    unsigned char* kk = calloc((size_t)nreg, 1);      /* register holds a constant */
    Slot*  kv  = calloc((size_t)nreg, sizeof(Slot));
    uint32_t* alias = malloc((size_t)nreg * sizeof(uint32_t));
    /* aliased[d]: some other register's alias points at d, so a write to d
     * must reset those aliases. */
    unsigned char* aliased = calloc((size_t)nreg, 1);
    /* Registers whose kk / alias / aliased entry may differ from the reset
     * state, each listed once (intouch). */
    uint32_t* touched = malloc((size_t)(nreg ? nreg : 1) * sizeof(uint32_t));
    unsigned char* intouch = calloc((size_t)nreg, 1);
    VNEntry* vn = calloc(n, sizeof(VNEntry));
    /* hash buckets and per-register entry lists, both stamped with the reset
     * generation so a reset costs O(1) */
    size_t nb = 16;
    while (nb < 2 * n) nb *= 2;
    uint32_t* bhead = malloc(nb * sizeof(uint32_t));
    uint32_t* bgen  = calloc(nb, sizeof(uint32_t));
    uint32_t* rhead = malloc((size_t)(nreg ? nreg : 1) * sizeof(uint32_t));
    uint32_t* rgen  = calloc((size_t)(nreg ? nreg : 1), sizeof(uint32_t));
    struct VNLink { uint32_t entry, next; }* links = malloc(3 * n * sizeof *links);
    if (!kk || !kv || !alias || !aliased || !touched || !intouch || !vn
        || !bhead || !bgen || !rhead || !rgen || !links) {
        free(kk); free(kv); free(alias); free(aliased); free(touched); free(intouch);
        free(vn); free(bhead); free(bgen); free(rhead); free(rgen); free(links);
        return false;
    }
    for (int r = 0; r < nreg; r++) alias[r] = (uint32_t)r;
    size_t ntouched = 0;
    uint32_t gen = 1;           /* 0 is the calloc'd "never stamped" value */
    size_t nvn = 0, nlinks = 0;

    #define VN_TOUCH(r) do { if (!intouch[r]) { intouch[r] = 1; touched[ntouched++] = (uint32_t)(r); } } while (0)
    #define VN_RESET() do {                                                    \
        for (size_t t_ = 0; t_ < ntouched; t_++) {                             \
            uint32_t r_ = touched[t_];                                         \
            kk[r_] = 0; aliased[r_] = 0; alias[r_] = r_; intouch[r_] = 0;      \
        }                                                                      \
        ntouched = 0; nvn = 0; nlinks = 0; gen++;                              \
    } while (0)
    #define VN_LINK(r, ent) do {                                               \
        if ((int)(r) < nreg) {                                                 \
            if (rgen[r] != gen) { rgen[r] = gen; rhead[r] = VN_NIL; }          \
            links[nlinks].entry = (ent); links[nlinks].next = rhead[r];        \
            rhead[r] = (uint32_t)nlinks++;                                     \
        }                                                                      \
    } while (0)

    for (size_t b = 0; b < o->nblk; b++) {
        VN_RESET();

        for (size_t i = o->blk_start[b]; i < o->blk_end[b]; i++) {
            Instr* c = &o->code[i];
            OpDesc s = op_desc(c->op);
            if (compile_op_kind[c->op] == K_ARR
                || compile_op_kind[c->op] == K_ARANGE) {    /* opaque: reset state */
                VN_RESET();
                continue;
            }

            /* copy propagation: read through any alias established earlier */
            if (s.ra && (int)c->a < nreg && c->a != alias[c->a]) { c->a = alias[c->a]; *progress = true; }
            if (s.rb && !s.jump && (int)c->b < nreg && c->b != alias[c->b]) { c->b = alias[c->b]; *progress = true; }

            /* constant folding */
            if (s.pure && s.wd && !is_ptr_reg(o, (int)c->dst)) {
                bool ka = !s.ra || ((int)c->a < nreg && kk[c->a]);
                bool kb = !s.rb || ((int)c->b < nreg && kk[c->b]);
                if (compile_op_kind[c->op] != K_CONST && s.ra && ka && kb && !s.rd) {
                    Slot va = s.ra ? kv[c->a] : (Slot){ 0 };
                    Slot vb = s.rb ? kv[c->b] : (Slot){ 0 };
                    Slot folded;
                    if (fold_op(c->op, va, vb, c->imm, &folded)) {
                        c->op = OP_CONST; c->a = 0; c->b = 0; c->imm = folded;
                        s = op_desc(c->op);
                        *progress = true;
                    }
                }

                /* Not both constant (that folded above), but ONE of them is:
                 * move it into the immediate.  The CONST that materialised it
                 * becomes dead and DCE deletes it, so the win is a whole
                 * instruction per constant operand — a third of the stream in a
                 * polynomial body, and it re-executed on every call.
                 *
                 * The surviving operand becomes `a`, so K_BINK always reads one
                 * register and the VM never has to ask which side. */
                if (compile_op_kind[c->op] == K_BIN && ka != kb
                    && (int)c->a < o->arr_base && (int)c->b < o->arr_base) {
                    uint16_t nk = bink_of(c->op, kb);
                    if (nk) {
                        c->imm = kb ? kv[c->b] : kv[c->a];
                        c->a   = kb ? c->a : c->b;
                        c->b   = 0;
                        c->op  = nk;
                        s = op_desc(c->op);
                        /* Deliberately does NOT set *progress.  The only thing
                         * this enables is deleting the now-dead CONST, and DCE
                         * runs in THIS round; reporting progress bought nothing
                         * but an extra CFG build and liveness solve, which cost
                         * 21% of compile time — a bad trade for the one-shot
                         * bodies Plot and NIntegrate compile. */
                    }
                }
            }

            bool want_entry = false;
            uint64_t key = 0;
            /* common-subexpression elimination.  A redundant computation is
             * rewritten to a MOVE from the register that already holds the
             * value — never deleted outright, so the destination is still
             * written and no later reader can observe a stale slot.  Copy
             * propagation then routes readers past the MOVE and DCE removes it. */
            if (s.pure && s.wd && !s.rd && !is_ptr_reg(o, (int)c->dst)
                && compile_op_kind[c->op] != K_MOVE
                /* value numbering keys on a and b only, which cannot describe
                 * an operand RANGE — so an n-ary kernel is never CSE'd here. */
                && compile_op_kind[c->op] != K_NARY
                && compile_op_kind[c->op] != K_NARYV) {
                bool found = false;
                key = vn_hash(c->op, s.ra ? c->a : 0, s.rb ? c->b : 0, c->imm);
                size_t bk = (size_t)key & (nb - 1);
                for (uint32_t v = bgen[bk] == gen ? bhead[bk] : VN_NIL; v != VN_NIL; v = vn[v].next) {
                    VNEntry* e = &vn[v];
                    if (!e->valid || e->op != c->op) continue;
                    if (s.ra && e->a != c->a) continue;
                    if (s.rb && e->b != c->b) continue;
                    if (!imm_eq(c->op, e->imm, c->imm)) continue;
                    if (e->dst == c->dst) { found = true; break; }  /* already there */
                    c->op = OP_MOVE; c->a = e->dst; c->b = 0;
                    memset(&c->imm, 0, sizeof c->imm);
                    s = op_desc(c->op);
                    *progress = true;
                    found = true;
                    break;
                }
                want_entry = !found;
            }

            /* record the write, and invalidate everything it kills */
            if (s.wd && (int)c->dst < nreg) {
                uint32_t d = c->dst;
                /* Kill every entry that names d -- as its destination or as an
                 * operand -- through d's list. */
                if (rgen[d] == gen) {
                    for (uint32_t l = rhead[d]; l != VN_NIL; l = links[l].next)
                        vn[links[l].entry].valid = false;
                    rhead[d] = VN_NIL;
                }
                if (aliased[d]) {
                    /* only a touched register can have an alias */
                    for (size_t t = 0; t < ntouched; t++)
                        if (alias[touched[t]] == d) alias[touched[t]] = touched[t];
                    aliased[d] = 0;
                }
                /* And d's OWN alias.  Without this, `MOVE d <- a` followed by any
                 * instruction that WRITES d left alias[d] still pointing at a, so
                 * a later read of d was copy-propagated back to a — the value
                 * from before the write.  Every other opcode happened to
                 * re-establish alias[d] just below; a CALL, which writes d
                 * without being a MOVE, is what made it visible. */
                alias[d] = d;
                kk[d] = 0;
                if (compile_op_kind[c->op] == K_CONST && (int)d < o->arr_base) {
                    kk[d] = 1; kv[d] = c->imm; VN_TOUCH(d);
                } else if (compile_op_kind[c->op] == K_MOVE && (int)c->a < nreg) {
                    alias[d] = c->a;                     /* d is now a copy of a */
                    VN_TOUCH(d);
                    if (c->a != d) { aliased[c->a] = 1; VN_TOUCH(c->a); }
                    if (kk[c->a]) { kk[d] = 1; kv[d] = kv[c->a]; }
                }
                /* The value just computed is available in d -- recorded AFTER
                 * the kill above, which drops every entry whose dst is d and
                 * so, before 2026-12-31, dropped this one too: no entry ever
                 * survived its own instruction and CSE never fired.  Not for
                 * d = op(d, ...): the key names the old d. */
                if (want_entry && nvn < o->n
                    && !(s.ra && c->a == d) && !(s.rb && !s.jump && c->b == d)) {
                    uint32_t id = (uint32_t)nvn++;
                    VNEntry* e = &vn[id];
                    e->op = c->op; e->a = s.ra ? c->a : 0; e->b = s.rb ? c->b : 0;
                    e->imm = c->imm; e->dst = d; e->valid = true;
                    size_t bk = (size_t)key & (nb - 1);
                    if (bgen[bk] != gen) { bgen[bk] = gen; bhead[bk] = VN_NIL; }
                    e->next = bhead[bk]; bhead[bk] = id;
                    /* the stored fields, exactly as the kill test reads them
                     * (an unread operand is stored as register 0) */
                    VN_LINK(e->dst, id);
                    VN_LINK(e->a, id);
                    VN_LINK(e->b, id);
                }
            }
        }
    }
    #undef VN_TOUCH
    #undef VN_RESET
    #undef VN_LINK
    free(kk); free(kv); free(alias); free(aliased); free(touched); free(intouch);
    free(vn); free(bhead); free(bgen); free(rhead); free(rgen); free(links);
    return true;
}

/* Exact sign folding.  The emitter spells -s 0.5 as MUL_RK t <- s, -1 then
 * MUL_RK d <- t, 0.5; negation is exact, and IEEE multiplication and division
 * are symmetric in sign, so (-x) k == x (-k) and (-x) / k == x / (-k) bit for
 * bit (signed zeros and infinities included).  The second instruction reads x
 * directly with the negated constant; the first becomes dead when nothing
 * else reads it.  Within a block, looking back a short window for t's
 * definition, and only when x is not written in between. */
static bool pass_signfold(Opt* o, bool* progress) {
    enum { WINDOW = 16 };
    for (size_t b = 0; b < o->nblk; b++) {
        for (size_t i = o->blk_start[b]; i < o->blk_end[b]; i++) {
            Instr* c = &o->code[i];
            if (c->op != OP_MUL_RK && c->op != OP_DIV_RK) continue;
            uint32_t t = c->a;
            size_t lo = o->blk_start[b] + (i - o->blk_start[b] > WINDOW ? i - o->blk_start[b] - WINDOW : 0);
            for (size_t j = i; j-- > lo; ) {
                const Instr* d = &o->code[j];
                OpDesc sd = op_desc(d->op);
                if (!(sd.wd && d->dst == t)) {
                    if (sd.wd && d->dst == c->a) break;
                    continue;
                }
                bool neg = d->op == OP_NEG_R || (d->op == OP_MUL_RK && d->imm.r == -1.0);
                if (!neg || d->a == t) break;
                uint32_t x = d->a;
                bool clobbered = false;
                for (size_t q = j + 1; q < i; q++) {
                    OpDesc sq = op_desc(o->code[q].op);
                    if (sq.wd && o->code[q].dst == x) { clobbered = true; break; }
                }
                if (clobbered) break;
                c->a = x;
                c->imm.r = -c->imm.r;
                *progress = true;
                break;
            }
        }
    }
    return true;
}

/* ------------------------------------------------------------------ *
 *  Pass 2: dead-code elimination                                      *
 * ------------------------------------------------------------------ */
static bool pass_dce(Opt* o, bool* progress) {
    uint64_t* live = malloc(o->nw * sizeof(uint64_t));
    if (!live) return false;
    for (size_t b = 0; b < o->nblk; b++) {
        memcpy(live, o->live_out + b * o->nw, o->nw * sizeof(uint64_t));
        for (size_t i = o->blk_end[b]; i-- > o->blk_start[b]; ) {
            Instr* c = &o->code[i];
            OpDesc s = op_desc(c->op);
            if (compile_op_kind[c->op] == K_NOP) continue;
            /* A dead tile op IS removable — the tile buffer itself is owned by
             * the frame, not by the instruction, so dropping the write leaks
             * nothing.  Array registers stay untouchable: they own an Expr. */
            if (s.pure && s.wd && (!is_ptr_reg(o, (int)c->dst) || is_tile_reg(o, (int)c->dst))
                && !bs_get(live, (int)c->dst)) {
                c->op = OP_NOP;                      /* result never read */
                *progress = true;
                continue;
            }
            if (s.wd && !s.rd && (int)c->dst < o->nreg) bs_clr(live, (int)c->dst);
            if (s.rd && (int)c->dst < o->nreg) bs_set(live, (int)c->dst);
            if (s.ra && (int)c->a   < o->nreg) bs_set(live, (int)c->a);
            if (s.rb && !s.jump && (int)c->b < o->nreg) bs_set(live, (int)c->b);
            if (op_reads_range(c->op))
                for (unsigned k = 0; k < instr_run_len(c); k++)
                    if ((int)c->a + (int)k < o->nreg) bs_set(live, (int)c->a + (int)k);
        }
    }
    free(live);
    return true;
}

/* Can this pure-looking instruction FAIL -- end the run with vm_fail, which
 * hands the whole call to the interpreter?  Checked integer arithmetic
 * (overflow), integer division and Mod (by zero), the integer special
 * functions, Floor/Round of a real that does not fit an int64, real Power at
 * 0^0, Association lookups and the kernels with integer results.  Derived from
 * compile_vm.c: every handler of a value kind (K_UN, K_BIN, K_BINK, K_POWI,
 * K_KERN*, K_NARY*, K_INC) that contains IOP( or goto vm_fail.  A new failing
 * handler must be added here; leaving one out only matters to LICM, below.
 *
 * Value numbering may still merge two such instructions in one block (the
 * first one dominates the second) and DCE may drop a dead one, but LICM must
 * not hoist one: moved to the preheader it runs on iterations -- and in a
 * zero-trip loop or an untaken If branch, on paths -- where the program never
 * asked for it, so a Quotient[n, b] guarded by If[b != 0, ...] failed at b = 0
 * and the call ran in the interpreter (compile review P2/B1). */
static bool op_may_fail(unsigned op) {
    switch (op) {
        case OP_ABS_I: case OP_ADD_I: case OP_ADD_IK: case OP_ARG_I:
        case OP_ASSOC_HASKEY: case OP_ASSOC_LEN: case OP_ASSOC_LOOKUP:
        case OP_ASSOC_LOOKUP_DYN: case OP_A_SIZE: case OP_BCLR_I: case OP_BGET_I:
        case OP_BINOM_I: case OP_BLEN_I: case OP_BSET_I: case OP_BSHL_I:
        case OP_BSHR_I: case OP_CEIL_R: case OP_DSIG_I: case OP_FACT_I: case OP_FIB_I:
        case OP_FLOOR_R: case OP_GAMMA_I: case OP_GCD_I: case OP_IEXP_I:
        case OP_ILEN_I: case OP_INC_I: case OP_KERN2_II: case OP_KERN2_RI:
        case OP_KERNN: case OP_KERNN_C: case OP_KERN_II: case OP_KERN_RI:
        case OP_LCM_I: case OP_LUCAS_I: case OP_MODINV_I: case OP_MOD_I: case OP_MUL_I:
        case OP_MUL_IK: case OP_MU_I: case OP_NEG_I: case OP_PARTP_I: case OP_PARTQ_I:
        case OP_PHI_I: case OP_POCH_I: case OP_POWI_I: case OP_POWMOD_I: case OP_POW_C:
        case OP_POW_II: case OP_POW_R: case OP_QUOT_I: case OP_ROUND_R: case OP_SIGN_I:
        case OP_SUB_I: case OP_SUB_IK: case OP_SUB_KI: case OP_TRUNC_R:
        case OP_VKERNN_C: case OP_VKERNN_R: case OP_VLOAD_R:
            return true;
        default:
            return false;
    }
}

/* ------------------------------------------------------------------ *
 *  Pass 3: loop-invariant code motion                                 *
 * ------------------------------------------------------------------ */
/* The emitter lowers every loop as a single backward JMP closing a contiguous
 * range, so a natural loop is exactly [target, jmp] for each backward JMP.  An
 * instruction in that range is invariant when it is pure, its operands are not
 * written anywhere inside the range, and its own destination is written only by
 * it.  It is hoisted to the preheader (immediately before the range), which is
 * safe for a zero-trip loop because everything hoisted is side-effect free — but
 * only if the destination is not already live there, or the hoist would clobber
 * a value the loop expects to read. */
static bool pass_licm(Opt* o, size_t* hoist_to, bool* progress) {
    unsigned char* written = malloc((size_t)o->nreg);
    unsigned char* ndef    = malloc((size_t)o->nreg);
    if (!written || !ndef) { free(written); free(ndef); return false; }

    for (size_t j = 0; j < o->n; j++) {
        int jk = compile_op_kind[o->code[j].op];
        if (jk != K_JMP && jk != K_LOOP) continue;
        size_t t = o->code[j].b;
        if (t > j) continue;                                  /* forward jump */

        memset(written, 0, (size_t)o->nreg);
        memset(ndef, 0, (size_t)o->nreg);
        bool has_arr = false;
        for (size_t i = t; i <= j; i++) {
            const Instr* c = &o->code[i];
            OpDesc s = op_desc(c->op);
            if (compile_op_kind[c->op] == K_ARR) has_arr = true;
            if (s.wd && (int)c->dst < o->nreg) {
                written[c->dst] = 1;
                if (ndef[c->dst] < 2) ndef[c->dst]++;
            }
        }
        if (has_arr) continue;               /* array ownership: leave alone */

        const uint64_t* live_at_head = o->live_in + (size_t)o->blk_of[t] * o->nw;

        for (size_t i = t; i <= j; i++) {
            Instr* c = &o->code[i];
            OpDesc s = op_desc(c->op);
            if (!s.pure || !s.wd || s.rd) continue;
            if (compile_op_kind[c->op] == K_NOP) continue;
            if (op_may_fail(c->op)) continue;         /* see op_may_fail */
            /* Tiles may be hoisted (a splat of a loop-invariant scalar is
             * exactly what we want out of the strip loop); array handles may not. */
            if (is_ptr_reg(o, (int)c->dst) && !is_tile_reg(o, (int)c->dst)) continue;
            if (hoist_to[i] != (size_t)-1) continue;             /* already moving */
            if (ndef[c->dst] != 1) continue;      /* destination re-assigned */
            if (bs_get(live_at_head, (int)c->dst)) continue;   /* would clobber */
            if (s.ra && (int)c->a < o->nreg && written[c->a]) continue;
            if (s.rb && !s.jump && (int)c->b < o->nreg && written[c->b]) continue;

            hoist_to[i] = t;
            written[c->dst] = 0;      /* now invariant: lets dependents hoist too */
            *progress = true;
        }
    }
    free(written); free(ndef);
    return true;
}

/* ------------------------------------------------------------------ *
 *  Pass 4: rebuild — apply hoists, drop NOPs, remap jump targets      *
 * ------------------------------------------------------------------ */
static bool pass_rebuild(Opt* o, const size_t* hoist_to) {
    Instr* out = malloc((o->n ? o->n : 1) * sizeof(Instr));
    size_t* map = malloc((o->n + 1) * sizeof(size_t));
    if (!out || !map) { free(out); free(map); return false; }

    /* The instructions hoisted to each position, in program order, as linked
     * lists (built back to front so each list comes out ascending).  Scanning
     * the rest of the program for them at every position was O(n^2). */
    size_t* hfirst = NULL;
    size_t* hnext = NULL;
    if (hoist_to) {
        hfirst = malloc((o->n ? o->n : 1) * sizeof(size_t));
        hnext  = malloc((o->n ? o->n : 1) * sizeof(size_t));
        if (!hfirst || !hnext) { free(out); free(map); free(hfirst); free(hnext); return false; }
        for (size_t i = 0; i < o->n; i++) hfirst[i] = (size_t)-1;
        for (size_t h = o->n; h-- > 0; ) {
            size_t t = hoist_to[h];
            if (t == (size_t)-1 || t > h) continue;   /* hoists only move upward */
            hnext[h] = hfirst[t];
            hfirst[t] = h;
        }
    }

    size_t m = 0;
    for (size_t i = 0; i < o->n; i++) {
        /* instructions hoisted to this position come first */
        if (hoist_to) {
            for (size_t h = hfirst[i]; h != (size_t)-1; h = hnext[h])
                if (compile_op_kind[o->code[h].op] != K_NOP)
                    out[m++] = o->code[h];
        }
        map[i] = m;
        if (compile_op_kind[o->code[i].op] == K_NOP) continue;
        if (hoist_to && hoist_to[i] != (size_t)-1) continue;   /* moved above */
        out[m++] = o->code[i];
    }
    map[o->n] = m;

    /* A jump target that landed on a run of removed instructions maps to the
     * next surviving instruction, which map[] already gives. */
    for (size_t i = 0; i < m; i++) {
        int k = compile_op_kind[out[i].op];
        if (kind_branches(k)) {
            size_t t = out[i].b;
            out[i].b = (uint32_t)map[t <= o->n ? t : o->n];
        }
    }

    memcpy(o->code, out, m * sizeof(Instr));
    o->n = m;
    free(out); free(map); free(hfirst); free(hnext);
    return true;
}

/* ------------------------------------------------------------------ *
 *  Register renaming and compaction                                   *
 * ------------------------------------------------------------------ *
 * The emitter allocates temporaries stack-fashion, so one scalar register
 * carries many unrelated values: `I2R R7, R3; MUL_RK R6, R7, k; ...; I2R R8,
 * R3; MUL_RK R7, R8, k2` -- and value numbering, which keys on register names,
 * loses I2R(R3) the moment R7 is overwritten, while LICM's "written once"
 * test fails for every reused temporary (compile review, Phase 2).
 *
 * pass_rename splits every relocatable scalar register into WEBS -- the
 * definitions that reach a common use, unioned -- and gives each web a fresh
 * register above the scalar bank, so the passes above see (mostly) single-
 * assignment temporaries.  pass_compact then packs the scalar bank back down:
 * linear scan over live-range hulls, preferring the register of a MOVE's
 * dying source so `op t; MOVE v, t` coalesces and the MOVE disappears.
 *
 * Only registers whose every occurrence is described by op_desc are moved
 * (`pinned` is everything else): a register in an operand RUN (CALL, the
 * n-ary kernels, the array range ops -- PartSpec subscripts live there), any
 * register named by an instruction outside the value/branch kinds, the
 * arguments, the result register, and anything live on entry.  The scalar
 * passes already depend on op_desc describing every scalar read (DCE would
 * otherwise delete a live value), so renaming relies on nothing new.
 *
 * Points: a use by instruction i is at 2i, a definition (and "live after i")
 * at 2i + 1, so an instruction may write the register an operand of it dies
 * in -- every VM handler reads its operands before it writes RD. */

/* The kinds whose register fields op_desc describes exactly.  The array
 * element ops are impure (a store may sit between two loads, the index carries
 * a range check), which the scalar passes already honour, but which registers
 * they read and write is exact: A_STORE reads the index and the value, A_LOAD
 * writes its result, A_AXIS reads and writes the running flat index. */
static bool kind_is_core(int k) {
    return k == K_CONST || k == K_MOVE || k == K_UN || k == K_BIN || k == K_BINK
        || k == K_POWI || k == K_KERN1 || k == K_KERN2 || k == K_INC
        || k == K_JMP || k == K_JZ || k == K_LOOP || k == K_RET || k == K_NOP
        || k == K_ASTORE || k == K_ALOAD || k == K_AIDX;
}

/* Count trailing zeros of a nonzero word (as arith_ctz64 in arithmetic.c). */
static inline int rr_ctz64(uint64_t v) {
#if defined(__GNUC__)
    return __builtin_ctzll(v);
#else
    int k = 0;
    while (!(v & 1)) { v >>= 1; k++; }
    return k;
#endif
}

static int uf_find(int* p, int x) {
    while (p[x] != x) { p[x] = p[p[x]]; x = p[x]; }
    return x;
}

/* The registers pass_rename and pass_compact must leave where they are, over
 * the scalar bank [0, o->arr_base) as it stands before renaming. */
static unsigned char* rr_pins(const Opt* o, int nfixed, int result_reg) {
    int S = o->arr_base;
    unsigned char* pin = calloc((size_t)(S > 0 ? S : 1), 1);
    if (!pin) return NULL;
    for (int r = 0; r < nfixed && r < S; r++) pin[r] = 1;
    /* The result register is read after the run, so it must be the register
     * every RET names -- then it is renamed with them (pass_rename makes all
     * RETs one web).  Pinned only if some RET names another register. */
    for (size_t i = 0; i < o->n; i++)
        if (compile_op_kind[o->code[i].op] == K_RET && (int)o->code[i].dst != result_reg
            && result_reg >= 0 && result_reg < S) pin[result_reg] = 1;
    for (int r = 0; r < S; r++) if (bs_get(o->live_in, r)) pin[r] = 1;   /* block 0 */
    for (size_t i = 0; i < o->n; i++) {
        const Instr* c = &o->code[i];
        int k = compile_op_kind[c->op];
        if (op_reads_range(c->op))
            for (unsigned j = 0; j < instr_run_len(c); j++)
                if ((int)c->a + (int)j < S) pin[c->a + j] = 1;
        if (!kind_is_core(k)) {
            OpDesc s = op_desc(c->op);
            if ((int)c->dst < S) pin[c->dst] = 1;
            if ((int)c->a < S) pin[c->a] = 1;
            if (!s.jump && (int)c->b < S) pin[c->b] = 1;
        }
    }
    return pin;
}

/* Move every register at or above `from` by `delta` -- the array, tile and
 * managed banks (and the result register, when it is an array) shift as one
 * when the scalar bank grows or shrinks.  Only the
 * fields op_desc names as registers (and the opaque array kinds' three
 * fields, which it describes as registers too) are touched. */
static void rr_shift_banks(Opt* o, int from, int delta, int* result_reg) {
    if (delta == 0) return;
    if (*result_reg >= from) *result_reg += delta;
    for (size_t i = 0; i < o->n; i++) {
        Instr* c = &o->code[i];
        OpDesc s = op_desc(c->op);
        if ((s.wd || s.rd) && (int)c->dst >= from) c->dst = (uint32_t)((int)c->dst + delta);
        if (s.ra && (int)c->a >= from) c->a = (uint32_t)((int)c->a + delta);
        if (s.rb && !s.jump && (int)c->b >= from) c->b = (uint32_t)((int)c->b + delta);
    }
    o->nreg += delta; o->arr_base += delta; o->tile_base += delta;
}

/* Needs build_cfg + liveness on the current code.  Returns false only on
 * allocation failure (code untouched); *changed says whether it renamed. */
static bool pass_rename(Opt* o, const unsigned char* pin, int* result_reg, bool* changed) {
    *changed = false;
    const size_t n = o->n;
    const int S = o->arr_base;
    int* defid = malloc(n * sizeof(int));
    if (!defid) return false;
    int ndefs = 0;
    for (size_t i = 0; i < n; i++) {
        const Instr* c = &o->code[i];
        OpDesc s = op_desc(c->op);
        defid[i] = -1;
        if (kind_is_core(compile_op_kind[c->op]) && s.wd && (int)c->dst < S && !pin[c->dst])
            defid[i] = ndefs++;
    }
    if (ndefs == 0) { free(defid); return true; }

    size_t dw = ((size_t)ndefs + 63) / 64;
    /* Reaching definitions costs nblk * dw words four times over; a body that
     * large is a one-shot compile where the extra passes would not pay. */
    if (o->nblk * dw > ((size_t)1 << 21)) { free(defid); return true; }

    int* def_reg  = malloc((size_t)ndefs * sizeof(int));
    int* roff     = calloc((size_t)S + 1, sizeof(int));     /* defs of r: rdefs[roff[r]..roff[r+1]) */
    int* rdefs    = malloc((size_t)ndefs * sizeof(int));
    uint64_t* IN  = calloc(o->nblk * dw, sizeof(uint64_t));
    uint64_t* OUT = calloc(o->nblk * dw, sizeof(uint64_t));
    uint64_t* GEN = calloc(o->nblk * dw, sizeof(uint64_t));
    uint64_t* KIL = calloc(o->nblk * dw, sizeof(uint64_t));
    int* parent   = malloc((size_t)ndefs * sizeof(int));
    int* cur      = malloc((size_t)S * sizeof(int));
    int* use_a    = malloc(n * sizeof(int));
    int* use_b    = malloc(n * sizeof(int));
    int* use_d    = malloc(n * sizeof(int));
    int* webreg   = malloc((size_t)ndefs * sizeof(int));
    bool ok = def_reg && roff && rdefs && IN && OUT && GEN && KIL && parent && cur
              && use_a && use_b && use_d && webreg;
    if (!ok) goto done;

    for (size_t i = 0; i < n; i++) if (defid[i] >= 0) { def_reg[defid[i]] = (int)o->code[i].dst; roff[o->code[i].dst + 1]++; }
    for (int r = 0; r < S; r++) roff[r + 1] += roff[r];
    {
        int* fill = malloc((size_t)S * sizeof(int));
        if (!fill) { ok = false; goto done; }
        for (int r = 0; r < S; r++) fill[r] = roff[r];
        for (int d = 0; d < ndefs; d++) rdefs[fill[def_reg[d]]++] = d;
        free(fill);
    }

    /* GEN = each register's last definition in the block; KILL = every
     * definition of each register the block defines. */
    for (int r = 0; r < S; r++) cur[r] = -1;
    for (size_t b = 0; b < o->nblk; b++) {
        uint64_t* g = GEN + b * dw; uint64_t* k = KIL + b * dw;
        for (size_t i = o->blk_start[b]; i < o->blk_end[b]; i++)
            if (defid[i] >= 0) cur[o->code[i].dst] = defid[i];
        for (size_t i = o->blk_start[b]; i < o->blk_end[b]; i++) {
            if (defid[i] < 0) continue;
            int r = (int)o->code[i].dst;
            if (cur[r] < 0) continue;                  /* already handled */
            g[cur[r] >> 6] |= (uint64_t)1 << (cur[r] & 63);
            for (int j = roff[r]; j < roff[r + 1]; j++) k[rdefs[j] >> 6] |= (uint64_t)1 << (rdefs[j] & 63);
            cur[r] = -1;
        }
    }
    for (bool more = true; more; ) {
        more = false;
        for (size_t b = 0; b < o->nblk; b++) {
            uint64_t* in = IN + b * dw; uint64_t* out = OUT + b * dw;
            const uint64_t* g = GEN + b * dw; const uint64_t* k = KIL + b * dw;
            for (size_t w = 0; w < dw; w++) {
                uint64_t v = g[w] | (in[w] & ~k[w]);
                if (v != out[w]) { out[w] = v; more = true; }
            }
            int ns = succ_of(o, o->blk_end[b] - 1);
            for (int s = 0; s < ns; s++) {
                uint64_t* si = IN + (size_t)o->blk_of[o->succ[s]] * dw;
                for (size_t w = 0; w < dw; w++)
                    if ((si[w] | out[w]) != si[w]) { si[w] |= out[w]; more = true; }
            }
        }
    }

    /* Webs: every definition reaching a use is unioned with the others that
     * reach it.  A use with no reaching definition would read the register's
     * value on entry -- impossible for an unpinned register (live on entry is
     * pinned), so it aborts the renaming rather than guess. */
    for (int d = 0; d < ndefs; d++) parent[d] = d;
    for (int r = 0; r < S; r++) cur[r] = -1;
    int ret_rep = -1;                     /* every RET reads the one result web */
    for (size_t b = 0; b < o->nblk && ok; b++) {
        const uint64_t* in = IN + b * dw;
        for (size_t i = o->blk_start[b]; i < o->blk_end[b] && ok; i++) {
            const Instr* c = &o->code[i];
            OpDesc s = op_desc(c->op);
            bool core = kind_is_core(compile_op_kind[c->op]);
            use_a[i] = use_b[i] = use_d[i] = -1;
            for (int f = 0; f < 3 && core; f++) {
                bool reads = f == 0 ? s.ra : f == 1 ? (s.rb && !s.jump) : s.rd;
                if (!reads) continue;
                int r = (int)(f == 0 ? c->a : f == 1 ? c->b : c->dst);
                if (r >= S || pin[r]) continue;
                int rep = cur[r];
                if (rep < 0) {
                    for (int j = roff[r]; j < roff[r + 1]; j++) {
                        int d = rdefs[j];
                        if (!((in[d >> 6] >> (d & 63)) & 1u)) continue;
                        if (rep < 0) rep = d; else parent[uf_find(parent, d)] = uf_find(parent, rep);
                    }
                }
                if (rep < 0) { ok = false; break; }
                if (compile_op_kind[c->op] == K_RET) {
                    if (ret_rep < 0) ret_rep = rep;
                    else parent[uf_find(parent, rep)] = uf_find(parent, ret_rep);
                }
                if (f == 0) use_a[i] = rep; else if (f == 1) use_b[i] = rep; else use_d[i] = rep;
            }
            if (!ok) break;
            if (defid[i] >= 0) {
                /* A register read and written by one instruction (INC, LOOP)
                 * must keep one name: the definition joins the use's web. */
                if (use_d[i] >= 0) parent[uf_find(parent, defid[i])] = uf_find(parent, use_d[i]);
                cur[c->dst] = defid[i];
            }
        }
        /* cur[] is per block: reset only what this block defined */
        for (size_t i = o->blk_start[b]; i < o->blk_end[b]; i++)
            if (defid[i] >= 0) cur[o->code[i].dst] = -1;
    }
    if (!ok) { ok = true; goto done; }               /* unrenamed, not an error */

    int nwebs = 0;
    for (int d = 0; d < ndefs; d++) webreg[d] = -1;
    for (int d = 0; d < ndefs; d++) {
        int root = uf_find(parent, d);
        if (webreg[root] < 0) webreg[root] = nwebs++;
    }
    /* Fresh registers go at [S, S + nwebs): shift the array/tile banks up
     * first, then rewrite the relocatable fields. */
    rr_shift_banks(o, S, nwebs, result_reg);
    for (size_t i = 0; i < n; i++) {
        Instr* c = &o->code[i];
        if (use_a[i] >= 0) c->a = (uint32_t)(S + webreg[uf_find(parent, use_a[i])]);
        if (use_b[i] >= 0) c->b = (uint32_t)(S + webreg[uf_find(parent, use_b[i])]);
        if (defid[i] >= 0) c->dst = (uint32_t)(S + webreg[uf_find(parent, defid[i])]);
        else if (use_d[i] >= 0) c->dst = (uint32_t)(S + webreg[uf_find(parent, use_d[i])]);
    }
    if (ret_rep >= 0 && *result_reg < S && !pin[*result_reg])
        *result_reg = S + webreg[uf_find(parent, ret_rep)];
    *changed = nwebs > 0;

done:
    free(defid); free(def_reg); free(roff); free(rdefs); free(IN); free(OUT); free(GEN);
    free(KIL); free(parent); free(cur); free(use_a); free(use_b); free(use_d); free(webreg);
    return ok;
}

/* `op t <- ...; MOVE v <- t` with t defined once and read only by that MOVE:
 * the op writes v itself and the MOVE goes.  The two are adjacent, so nothing
 * between them can read or write v, and every VM handler reads its operands
 * before writing RD, so `ADD_R v <- v, x` is safe.  This is the
 * `s = s + x` loop body, whose result went through a temporary every
 * iteration.  Needs no CFG; leaves NOPs for pass_rebuild. */
static bool pass_retarget(Opt* o, bool* progress) {
    const int S = o->arr_base;
    int* ndef = calloc((size_t)S, sizeof(int));
    int* nuse = calloc((size_t)S, sizeof(int));
    /* is_target[j]: some branch jumps to j.  Counted once up front -- this
     * pass rewrites only destinations and turns MOVEs into NOPs, so the jumps
     * never change -- instead of rescanning the program per candidate. */
    unsigned char* is_target = calloc(o->n + 1, 1);
    if (!ndef || !nuse || !is_target) { free(ndef); free(nuse); free(is_target); return false; }
    for (size_t j = 0; j < o->n; j++)
        if (kind_branches(compile_op_kind[o->code[j].op]) && o->code[j].b <= o->n)
            is_target[o->code[j].b] = 1;
    for (size_t i = 0; i < o->n; i++) {
        const Instr* c = &o->code[i];
        OpDesc s = op_desc(c->op);
        if ((s.wd || s.rd) && (int)c->dst < S) { if (s.wd) ndef[c->dst]++; if (s.rd) nuse[c->dst]++; }
        if (s.ra && (int)c->a < S) nuse[c->a]++;
        if (s.rb && !s.jump && (int)c->b < S) nuse[c->b]++;
        if (op_reads_range(c->op))
            for (unsigned k = 0; k < instr_run_len(c); k++)
                if ((int)c->a + (int)k < S) nuse[c->a + k]++;
        /* a register named by an opaque kind is out of bounds for this */
        if (!kind_is_core(compile_op_kind[c->op])) {
            if ((int)c->dst < S) ndef[c->dst] += 2;
            if ((int)c->a < S) ndef[c->a] += 2;
            if (!s.jump && (int)c->b < S) ndef[c->b] += 2;
        }
    }
    for (size_t i = 0; i + 1 < o->n; i++) {
        Instr* c = &o->code[i];
        Instr* m = &o->code[i + 1];
        int k = compile_op_kind[c->op];
        OpDesc s = op_desc(c->op);
        if (compile_op_kind[m->op] != K_MOVE || m->a != c->dst) continue;
        if (!(k == K_CONST || k == K_UN || k == K_BIN || k == K_BINK || k == K_POWI
              || k == K_KERN1 || k == K_KERN2)) continue;
        if (!s.wd || s.rd) continue;
        int t = (int)c->dst, v = (int)m->dst;
        if (t >= S || v >= S || t == v) continue;
        if (ndef[t] != 1 || nuse[t] != 1) continue;
        /* a jump INTO the MOVE would arrive without the op */
        if (is_target[i + 1]) continue;
        c->dst = (uint32_t)v;
        m->op = OP_NOP;
        ndef[t] = 0; nuse[t] = 0;
        *progress = true;
    }
    free(ndef); free(nuse); free(is_target);
    return true;
}

/* Counted loops into OP_LOOP (compile review P2/B2).  The emitter lowers the
 * counted loops of Table, Map, Nest, Array, ... top-tested:
 *
 *     t:   LT_I  rc, ri, rn        <- the only jump into t is the back-edge
 *          JZ    rc, -> x
 *          body                    (writes neither ri nor rn)
 *          INC_I ri, 1
 *     j:   JMP   -> t
 *     x:
 *
 * four control instructions per iteration.  With the test left in place as
 * the entry guard, the INC and the JMP become one `LOOP ri, rn, -> t + 2`,
 * which increments, tests ++ri < rn and branches: the same iterations, and ri
 * leaves the loop with the same value (rn) -- ++ri cannot overflow, since
 * ri < rn on entry to it.  Requires rc to be dead at x and unread in the body
 * (it now holds the guard's 1 rather than the last test's 0), and nothing but
 * the back-edge to jump to t or to j.  Leaves a NOP for pass_rebuild. */
static bool pass_loopify(Opt* o, bool* progress) {
    size_t n = o->n;
    unsigned char* tgt = calloc(n + 1, 1);    /* how many jumps target each index (capped) */
    if (!tgt) return false;
    for (size_t i = 0; i < n; i++)
        if (kind_branches(compile_op_kind[o->code[i].op]) && o->code[i].b <= n && tgt[o->code[i].b] < 2)
            tgt[o->code[i].b]++;
    for (size_t j = 3; j < n; j++) {
        Instr* J = &o->code[j];
        if (J->op != OP_JMP || J->b >= j) continue;
        size_t t = J->b;
        if (j < t + 3) continue;
        Instr* T = &o->code[t];
        Instr* Z = &o->code[t + 1];
        Instr* Inc = &o->code[j - 1];
        if (T->op != OP_LT_I || Z->op != OP_JZ || Z->a != T->dst || Z->b != j + 1) continue;
        if (Inc->op != OP_INC_I || Inc->dst != T->a || Inc->imm.i != 1) continue;
        uint32_t rc = T->dst, ri = T->a, rn = T->b;
        if (rc == ri || rc == rn || ri == rn) continue;
        if (tgt[t] != 1 || tgt[j] != 0) continue;            /* only the back-edge enters */
        bool ok = true;
        for (size_t q = t + 2; q < j - 1 && ok; q++) {
            const Instr* c = &o->code[q];
            OpDesc s = op_desc(c->op);
            if ((s.wd || s.rd) && (c->dst == ri || c->dst == rn) && s.wd) ok = false;
            if ((s.ra && c->a == rc) || (s.rb && !s.jump && c->b == rc) || (s.rd && c->dst == rc)) ok = false;
            if (op_reads_range(c->op))
                for (unsigned k = 0; k < instr_run_len(c); k++) if (c->a + k == rc) ok = false;
            /* a jump out of the body to t (a second back-edge) is excluded by
             * tgt[t] == 1; one into the INC (Continue) is fine */
        }
        if (!ok) continue;
        if (j + 1 < n && bs_get(o->live_in + (size_t)o->blk_of[j + 1] * o->nw, (int)rc)) continue;
        Slot one; memset(&one, 0, sizeof one); one.i = 1;
        Inc->op = OP_LOOP; Inc->flags = 0; Inc->dst = ri; Inc->a = rn; Inc->b = (uint32_t)(t + 2); Inc->imm = one;
        J->op = OP_NOP;
        *progress = true;
    }
    free(tgt);
    return true;
}

typedef struct { int reg, lo, hi; } RRIval;
static int rr_ival_cmp(const void* x, const void* y) {
    const RRIval* a = (const RRIval*)x; const RRIval* b = (const RRIval*)y;
    return (a->lo > b->lo) - (a->lo < b->lo);
}

/* Pack the relocatable scalar registers into as few slots as their live
 * ranges allow, then shift the other banks down onto the new scalar top.
 * `pin` covers [0, npin); pinned registers keep their numbers.  Needs
 * build_cfg + liveness.  On success *result_reg is updated. */
static bool pass_compact(Opt* o, const unsigned char* pin, int npin, int* result_reg) {
    const size_t n = o->n;
    const int S = o->arr_base;
    int* lo = malloc((size_t)S * sizeof(int));
    int* hi = malloc((size_t)S * sizeof(int));
    int* phys = malloc((size_t)S * sizeof(int));
    uint64_t* live = malloc(o->nw * sizeof(uint64_t));
    if (!lo || !hi || !phys || !live) { free(lo); free(hi); free(phys); free(live); return false; }
    #define RR_MOVABLE(r) ((r) < S && !((r) < npin && pin[r]))
    #define RR_MARK(r, p) do { if (RR_MOVABLE(r)) { if ((p) < lo[r]) lo[r] = (p); if ((p) > hi[r]) hi[r] = (p); } } while (0)
    for (int r = 0; r < S; r++) { lo[r] = INT32_MAX; hi[r] = -1; phys[r] = -1; }

    /* Each register's interval is [lo, hi] over the points 2i (before
     * instruction i) and 2i+1 (after it) at which it is live or written.  Only
     * the extremes matter, and within a block a register is live over unbroken
     * runs of points, so it is enough to mark where each run STARTS and ENDS
     * in the backward walk -- rather than marking every live register at every
     * point, which made this pass O(n * live) (O(n^2) for a long body).
     * seg_hi[r] is the first (highest) point of r's current run. */
    int* seg_hi = malloc((size_t)(o->nreg ? o->nreg : 1) * sizeof(int));
    if (!seg_hi) { free(lo); free(hi); free(phys); free(live); return false; }
    #define RR_OPEN(r, p) do { if (!bs_get(live, (r))) { bs_set(live, (r)); seg_hi[r] = (p); } } while (0)
    #define RR_CLOSE(r, p) do { RR_MARK((r), seg_hi[r]); RR_MARK((r), (p)); } while (0)
    for (size_t b = 0; b < o->nblk; b++) {
        size_t last = o->blk_end[b] - 1;
        memcpy(live, o->live_out + b * o->nw, o->nw * sizeof(uint64_t));
        for (size_t w = 0; w < o->nw; w++)                     /* runs open at the block end */
            for (uint64_t m = live[w]; m; m &= m - 1)
                seg_hi[(int)(w * 64) + rr_ctz64(m)] = 2 * (int)last + 1;
        for (size_t i = o->blk_end[b]; i-- > o->blk_start[b]; ) {
            const Instr* c = &o->code[i];
            OpDesc s = op_desc(c->op);
            int pd = 2 * (int)i + 1, pu = 2 * (int)i;
            if (s.wd && (int)c->dst < o->nreg) {
                int d = (int)c->dst;
                RR_MARK(d, pd);
                /* a write that is not also a read ends d's run here: the last
                 * point it was live at is just after i */
                if (!s.rd && bs_get(live, d)) { RR_CLOSE(d, pd); bs_clr(live, d); }
            }
            if (s.rd && (int)c->dst < o->nreg) RR_OPEN((int)c->dst, pu);
            if (s.ra && (int)c->a < o->nreg) RR_OPEN((int)c->a, pu);
            if (s.rb && !s.jump && (int)c->b < o->nreg) RR_OPEN((int)c->b, pu);
            if (op_reads_range(c->op))
                for (unsigned k = 0; k < instr_run_len(c); k++)
                    if ((int)c->a + (int)k < o->nreg) RR_OPEN((int)c->a + (int)k, pu);
        }
        int first = 2 * (int)o->blk_start[b];
        for (size_t w = 0; w < o->nw; w++)                     /* runs still open at the start */
            for (uint64_t m = live[w]; m; m &= m - 1) {
                int r = (int)(w * 64) + rr_ctz64(m);
                RR_CLOSE(r, first);
            }
    }
    #undef RR_OPEN
    #undef RR_CLOSE
    free(seg_hi);

    /* MOVE hints: `MOVE d, s` with s dying there prefers s's slot for d. */
    int* hint = malloc((size_t)S * sizeof(int));
    RRIval* iv = malloc((size_t)S * sizeof(RRIval));
    int* active = malloc((size_t)S * sizeof(int));
    unsigned char* busy = calloc((size_t)S + (size_t)npin + 1, 1);
    bool ok = hint && iv && active && busy;
    if (ok) {
        for (int r = 0; r < S; r++) hint[r] = -1;
        for (size_t i = 0; i < n; i++) {
            const Instr* c = &o->code[i];
            if (compile_op_kind[c->op] != K_MOVE) continue;
            int d = (int)c->dst, s = (int)c->a;
            if (RR_MOVABLE(d) && RR_MOVABLE(s) && lo[d] == 2 * (int)i + 1 && hi[s] == 2 * (int)i)
                hint[d] = s;
        }
        int niv = 0;
        for (int r = 0; r < S; r++) if (RR_MOVABLE(r) && hi[r] >= 0) { iv[niv].reg = r; iv[niv].lo = lo[r]; iv[niv].hi = hi[r]; niv++; }
        qsort(iv, (size_t)niv, sizeof *iv, rr_ival_cmp);
        /* busy[p]: slot p is held by a pinned register or a live interval. */
        for (int r = 0; r < npin; r++) if (pin[r]) busy[r] = 1;
        int nact = 0, top = 0;
        for (int r = 0; r < npin; r++) if (pin[r]) top = r + 1;
        for (int k = 0; k < niv; k++) {
            int j = 0;
            for (int a = 0; a < nact; a++) {                 /* expire */
                int r = active[a];
                if (hi[r] < iv[k].lo) busy[phys[r]] = 0; else active[j++] = r;
            }
            nact = j;
            int r = iv[k].reg, p = -1;
            if (hint[r] >= 0 && phys[hint[r]] >= 0 && !busy[phys[hint[r]]]) p = phys[hint[r]];
            if (p < 0) { p = 0; while (busy[p]) p++; }
            phys[r] = p; busy[p] = 1; active[nact++] = r;
            if (p + 1 > top) top = p + 1;
        }
        /* rewrite the movable fields; a MOVE that became r <- r goes */
        for (size_t i = 0; i < n; i++) {
            Instr* c = &o->code[i];
            OpDesc s = op_desc(c->op);
            if ((s.wd || s.rd) && RR_MOVABLE((int)c->dst) && phys[c->dst] >= 0) c->dst = (uint32_t)phys[c->dst];
            if (s.ra && RR_MOVABLE((int)c->a) && phys[c->a] >= 0) c->a = (uint32_t)phys[c->a];
            if (s.rb && !s.jump && RR_MOVABLE((int)c->b) && phys[c->b] >= 0) c->b = (uint32_t)phys[c->b];
            if (compile_op_kind[c->op] == K_MOVE && c->dst == c->a) c->op = OP_NOP;
        }
        if (RR_MOVABLE(*result_reg) && phys[*result_reg] >= 0) *result_reg = phys[*result_reg];
        rr_shift_banks(o, S, top - S, result_reg);
    }
    #undef RR_MOVABLE
    #undef RR_MARK
    free(lo); free(hi); free(phys); free(live); free(hint); free(iv); free(active); free(busy);
    return ok;
}

static void opt_free(Opt* o) {
    free(o->blk_start); free(o->blk_end); free(o->blk_of);
    free(o->live_in); free(o->live_out);
    o->blk_start = NULL; o->blk_end = NULL; o->blk_of = NULL;
    o->live_in = NULL; o->live_out = NULL;
}

/* ------------------------------------------------------------------ *
 *  Driver                                                             *
 * ------------------------------------------------------------------ */
bool compile_optimize(Instr* code, size_t* np, int* nregp, int* arr_basep, int* tile_basep,
                      int* result_regp, int nfixed) {
    if (!code || !np || *np == 0 || *nregp <= 0) return true;

    Opt o;
    memset(&o, 0, sizeof o);
    o.code = code; o.n = *np; o.nreg = *nregp;
    o.arr_base = *arr_basep; o.tile_base = *tile_basep;
    int result_reg = *result_regp;

    /* Renaming changes register numbers, so keep the input to fall back to: a
     * failure anywhere after it leaves the unoptimised program, which is
     * correct, rather than a half-renamed one. */
    Instr* orig = malloc(o.n * sizeof(Instr));
    size_t* hoist = malloc(o.n * sizeof(size_t));
    if (!orig || !hoist) { free(orig); free(hoist); return false; }
    memcpy(orig, code, o.n * sizeof(Instr));
    const size_t n0 = o.n;

    bool ok = true, renamed = false;
    unsigned char* pin = NULL;
    int npin = o.arr_base;
    if (!build_cfg(&o) || !liveness(&o)) ok = false;
    if (ok) {
        pin = rr_pins(&o, nfixed, result_reg);
        if (!pin || !pass_rename(&o, pin, &result_reg, &renamed)) ok = false;
    }
    opt_free(&o);


    for (int round = 0; round < 3 && ok; round++) {
        bool progress = false;
        if (!build_cfg(&o) || !liveness(&o)) { ok = false; opt_free(&o); break; }
        ok = pass_vn(&o, &progress) && pass_signfold(&o, &progress) && pass_dce(&o, &progress);
        if (ok && round == 0) {
            for (size_t i = 0; i < o.n; i++) hoist[i] = (size_t)-1;
            ok = pass_licm(&o, hoist, &progress);
            if (ok) ok = pass_rebuild(&o, hoist);
        }
        opt_free(&o);
        if (!progress) break;
    }

    if (ok) {
        if (!build_cfg(&o)) { opt_free(&o); ok = false; }
        else { ok = pass_rebuild(&o, NULL); opt_free(&o); }
    }
    if (ok) {                                      /* counted loops -> OP_LOOP */
        bool lp = false;
        if (!build_cfg(&o) || !liveness(&o)) ok = false;
        else ok = pass_loopify(&o, &lp);
        opt_free(&o);
        if (ok && lp) {
            if (!build_cfg(&o)) ok = false;
            else ok = pass_rebuild(&o, NULL);
            opt_free(&o);
        }
    }
    if (ok && renamed) {
        bool rp = false;
        ok = pass_retarget(&o, &rp);
        if (ok && rp) {
            if (!build_cfg(&o)) ok = false;
            else ok = pass_rebuild(&o, NULL);
            opt_free(&o);
        }
    }
    if (ok && renamed) {
        ok = build_cfg(&o) && liveness(&o) && pass_compact(&o, pin, npin, &result_reg);
        opt_free(&o);
        if (ok) {                                  /* the NOPs left by coalescing */
            if (!build_cfg(&o)) ok = false;
            else ok = pass_rebuild(&o, NULL);
            opt_free(&o);
        }
    }
    free(pin); free(hoist);
    if (!ok) {                                     /* the input, untouched */
        memcpy(code, orig, n0 * sizeof(Instr));
        free(orig);
        return false;
    }
    free(orig);
    *np = o.n; *nregp = o.nreg; *arr_basep = o.arr_base; *tile_basep = o.tile_base;
    *result_regp = result_reg;
    return true;
}
