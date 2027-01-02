/*
 * numloop.c -- Automatic numeric loop fast-path (see numloop.h).
 *
 * Compiles a numeric-closed arithmetic Expr body into a small stack-machine
 * bytecode over `double`, then runs the enclosing loop entirely in doubles with
 * no per-iteration Expr allocation. Gated hard on the correctness contract in
 * numloop.h: only machine-real, inexact-result computations take this path.
 */
#include "equal_tol.h"
#include "numloop.h"
#include "eval.h"
#include "symtab.h"
#include "sym_names.h"
#include "numeric.h"
#include "arithmetic.h"
#include "pack.h"
#include "core.h"   /* tc_deadline_passed */
#include "ndarray.h"   /* is_packed_list — Map over a packed List */
#include "checked_int.h"  /* ci_*_i64: overflow-checked int64 for exact loops */
#include "mth_machine_pow.h"  /* mth_pow_machine: the one machine Power */
#include "compile/compile_underflow.h"  /* cvm_fpflags_*: IEEE flags around a run */
#include "compile/autocompile.h"       /* Map through the Compile engine when numloop declines */
#include "sym_intern.h"
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <gmp.h>

/* Master enable switch. Defaults on; the env var MATHILDA_NO_NUMLOOP (read
 * once) or numloop_set_enabled() force every entry point to fall through to
 * the interpreter -- used by the differential test to compare the two paths
 * bit-for-bit. */
static int g_numloop_enabled = -1;   /* -1 = uninitialised */
void numloop_set_enabled(bool on) { g_numloop_enabled = on ? 1 : 0; }
/* IEEE exception flags around a double-VM run (compile/compile_underflow.h):
 * each loop checks only that its values stay finite, so an infinity or NaN
 * made and then absorbed inside one step -- Exp[-1/x] at 0. is Exp[-inf] = 0.,
 * Im-free paths through a NaN -- gave a finite answer where the interpreter's
 * 1/0. is ComplexInfinity and the answer Indeterminate.  A run that raised
 * divide-by-zero, invalid, overflow or underflow is declined BEFORE its
 * writeback, so the interpreter re-runs it from the untouched state.  The
 * exact-integer (int64) loops never touch the FPU and need neither. */
static inline void nl_fp_clear(void) { cvm_fpflags_clear(); }
static inline bool nl_fp_raised(void) { return cvm_fpflags_raised(); }

static bool numloop_off(void) {
    /* MATHILDA_NO_AUTOCOMPILE turns numloop off too, as $AutoCompilation =
     * False already does (eval.c): one switch for "no automatic compilation". */
    if (g_numloop_enabled < 0)
        g_numloop_enabled = (getenv("MATHILDA_NO_NUMLOOP") || getenv("MATHILDA_NO_AUTOCOMPILE")) ? 0 : 1;
    return g_numloop_enabled == 0;
}

/* Does e itself name a built-in that carries user rules (Unprotect[Times];
 * Times[3, 3] = 1000)?  numloop lowers every head it knows to its machine
 * operation, so such a body must stay in the interpreter.  Free while no
 * built-in has ever had a rule added.
 *
 * The definitions of user functions in e are NOT walked.  numloop rejects a
 * head it does not know, and the compiler, which does inline a user function,
 * refuses a ruled built-in at every node it emits, inlined bodies included
 * (emit_node, compile.c).  This runs before every Do/While/For/Map/Fold, so it
 * must cost no more than the body: following definitions multiplied over the
 * call graph and was 90% of a Trager integration (v0.7674 to v0.7692). */
static bool nl_ruled_rec(const Expr* e) {
    if (!e) return false;
    if (e->type == EXPR_SYMBOL) return symtab_builtin_has_rules(e->data.symbol.name);
    if (e->type != EXPR_FUNCTION) return false;
    if (nl_ruled_rec(e->data.function.head)) return true;
    for (size_t i = 0; i < e->data.function.arg_count; i++)
        if (nl_ruled_rec(e->data.function.args[i])) return true;
    return false;
}
static bool nl_ruled(const Expr* a, const Expr* b, const Expr* c) {
    if (!g_symtab_builtin_rules_gen) return false;
    return nl_ruled_rec(a) || nl_ruled_rec(b) || nl_ruled_rec(c);
}

/* ------------------------------------------------------------------------
 *  Bytecode
 * ---------------------------------------------------------------------- */
typedef enum {
    OP_CONST,   /* push consts[a]            */
    OP_VAR,     /* push regs[a]              */
    OP_ADD, OP_SUB, OP_MUL, OP_DIV, OP_NEG,
    OP_POW,     /* pop e,b -> push b^e (mth_pow_machine) */
    OP_SIN, OP_COS, OP_TAN,
    OP_SINH, OP_COSH, OP_TANH,
    OP_EXP, OP_LOG, OP_SQRT, OP_ABS, OP_ARCTAN,
    OP_LOAD,    /* pop 1-based index -> push arr[a][index] (NaN if out of range) */
    OP_RMUL     /* pop b,a -> push a*(1/b): a divided by an exact b (prog_settle) */
} NumOp;

typedef struct { uint8_t op; int32_t a; } NInsn;

/* Array context for OP_LOAD (indexed reads of NDArray buffers inside a Part
 * loop). NULL for scalar programs, which never emit OP_LOAD. OP_LOAD pops
 * `rank` 1-based indices (i1..iR, deepest on top), validates each against
 * `dims`, and pushes the row-major element (NaN if any index is out of range). */
typedef struct {
    double*        buf[4];    /* flat float64 buffers */
    int            rank[4];   /* rank of each array */
    const int64_t* dims[4];   /* dims of each array */
    size_t         count;
} ArrCtx;

/* A quotient a/b in a program, Times[a, Power[b, -1]].  The interpreter rounds
 * it once when b is inexact (k1_fuse_quotients, eval.c) and multiplies by the
 * rounded 1/b when b is exact and a is not, so which operation reproduces it
 * depends on the exactness of the variables, which the caller knows and the
 * compiler does not: prog_settle picks it. A mask holds the variables an
 * operand reads; *_leaf says it has an inexact leaf of its own. */
#define NL_MAX_QUOTS 16
#define NL_MAX_DIVISORS 4
typedef struct {
    size_t   at;                          /* index of the OP_DIV in code */
    uint32_t num, den[NL_MAX_DIVISORS];
    bool     num_leaf, den_leaf[NL_MAX_DIVISORS];
    bool     num_int;                     /* integer-valued when its variables are */
    bool     num_rat;                     /* a literal Rational */
    bool     lone;                        /* no other factor beside the quotient */
    int      nden;
} NlQuot;

typedef struct {
    NInsn*  code;   size_t ncode, ccode;
    double* consts; size_t nconsts, cconsts;
    NlQuot  quot[NL_MAX_QUOTS]; size_t nquot;
    size_t  nvars;
    size_t  max_stack;
    size_t  cur_stack;   /* compile-time bookkeeping */
    bool    ok;
} NumProg;

static void prog_init(NumProg* p, size_t nvars) {
    memset(p, 0, sizeof(*p));
    p->nvars = nvars;
    p->ok = true;
}

static void prog_free(NumProg* p) {
    free(p->code);
    free(p->consts);
}

static void prog_push_depth(NumProg* p, int delta) {
    if (delta > 0) {
        p->cur_stack += (size_t)delta;
        if (p->cur_stack > p->max_stack) p->max_stack = p->cur_stack;
    } else {
        p->cur_stack -= (size_t)(-delta);
    }
}

static void emit(NumProg* p, NumOp op, int32_t a, int stack_delta) {
    if (!p->ok) return;
    if (p->ncode == p->ccode) {
        size_t nc = p->ccode ? p->ccode * 2 : 16;
        NInsn* g = realloc(p->code, nc * sizeof(NInsn));
        if (!g) { p->ok = false; return; }
        p->code = g; p->ccode = nc;
    }
    p->code[p->ncode].op = (uint8_t)op;
    p->code[p->ncode].a  = a;
    p->ncode++;
    prog_push_depth(p, stack_delta);
}

static int32_t add_const(NumProg* p, double v) {
    if (p->nconsts == p->cconsts) {
        size_t nc = p->cconsts ? p->cconsts * 2 : 8;
        double* g = realloc(p->consts, nc * sizeof(double));
        if (!g) { p->ok = false; return 0; }
        p->consts = g; p->cconsts = nc;
    }
    p->consts[p->nconsts] = v;
    return (int32_t)p->nconsts++;
}

/* ------------------------------------------------------------------------
 *  Variable resolution + leaf helpers
 * ---------------------------------------------------------------------- */

/* When slot_var is set the single variable is Slot[1] (index 0); otherwise the
 * variables are named symbols whose interned names sit in var_names[]. */
typedef struct {
    const char** var_names;   /* interned names, length nvars (named mode) */
    size_t       nvars;
    bool         slot_var;    /* Slot[1] -> var 0 (pure-function mode) */
    const bool*  defined;     /* optional length-nvars mask: only vars marked
                                 defined resolve; an undefined read then falls to
                                 const-fold and bails. NULL = all defined. */
    const char** arr_names;   /* array-variable names: Part[name, i1..iR] on one
                                 of these compiles to R index pushes + an OP_LOAD
                                 instead of const-folding. NULL = none. */
    const int*   arr_rank;    /* rank of each array var (indices expected) */
    size_t       narr;
} VarCtx;

/* Resolve a bare symbol to an array-variable index, or -1. */
static int resolve_arr(const VarCtx* vc, const Expr* e) {
    if (!vc->arr_names || e->type != EXPR_SYMBOL) return -1;
    for (size_t i = 0; i < vc->narr; i++)
        if (e->data.symbol.name == vc->arr_names[i]) return (int)i;
    return -1;
}

/* Return k for a Slot[k] node (k >= 1), or -1 if `e` is not a numbered Slot. */
static int slot_index(const Expr* e) {
    if (e->type == EXPR_FUNCTION
        && e->data.function.head->type == EXPR_SYMBOL
        && e->data.function.head->data.symbol.name == SYM_Slot
        && e->data.function.arg_count == 1
        && e->data.function.args[0]->type == EXPR_INTEGER)
        return (int)e->data.function.args[0]->data.integer;
    return -1;
}

/* Resolve `e` to a variable index, or -1 if it is not one of the loop vars.
 * In slot mode Slot[k] maps to var k-1 (k in 1..nvars). */
static int resolve_var(const VarCtx* vc, const Expr* e) {
    if (vc->slot_var) {
        int k = slot_index(e);
        if (k >= 1 && (size_t)k <= vc->nvars) return k - 1;
        return -1;
    }
    if (e->type == EXPR_SYMBOL) {
        for (size_t i = 0; i < vc->nvars; i++)
            if (e->data.symbol.name == vc->var_names[i]) {
                if (vc->defined && !vc->defined[i]) return -1;   /* read-before-def */
                return (int)i;
            }
    }
    return -1;
}

/* Does `e` reference any loop variable (scalar or indexed array read) anywhere
 * in its tree? An array element load is loop-varying, so it counts even when its
 * index is constant -- otherwise a constant-index read would be frozen. */
static bool contains_var(const VarCtx* vc, const Expr* e) {
    if (resolve_var(vc, e) >= 0) return true;
    if (e->type == EXPR_FUNCTION) {
        if (e->data.function.head->type == EXPR_SYMBOL &&
            e->data.function.head->data.symbol.name == SYM_Part &&
            e->data.function.arg_count >= 2 &&
            resolve_arr(vc, e->data.function.args[0]) >= 0)
            return true;
        if (contains_var(vc, e->data.function.head)) return true;
        for (size_t i = 0; i < e->data.function.arg_count; i++)
            if (contains_var(vc, e->data.function.args[i])) return true;
    }
    return false;
}

/* Coerce an already-numericalized value to a machine double. Accepts Integer,
 * Real, BigInt, and Rational[num,den]; rejects Complex/MPFR/symbolic. */
static bool to_machine_double(const Expr* v, double* out) {
    if (!v) return false;
    switch (v->type) {
        case EXPR_INTEGER: *out = (double)v->data.integer; return true;
        case EXPR_REAL:    *out = v->data.real;            return true;
        case EXPR_BIGINT:  *out = numeric_mpz_to_double(v->data.bigint); return true;
        default: break;
    }
    int64_t n, d;
    if (is_rational((Expr*)v, &n, &d) && d != 0) {
        *out = (double)n / (double)d;
        return true;
    }
    return false;
}

/* Numericalize a variable-free subexpression to a machine double. */
static bool const_fold(const Expr* e, double* out) {
    /* An internal probe: a constant that warns (the 1/0 of #/0 &) declines
     * here, and the interpreter then evaluates the body and reports it once.
     * Unmuted, Nest[#/0 &, 1, 1] printed Power::infy twice (audit Nest#2,
     * Fold#3). */
    arith_warnings_mute_push();
    /* exact arithmetic first, as the interpreter: 2/3 is one Rational, rounded
     * once, not 2. times the rounded 1/3 */
    Expr* ev = evaluate((Expr*)e);
    Expr* v = numericalize(ev, numeric_machine_spec());
    expr_free(ev);
    arith_warnings_mute_pop();
    bool ok = to_machine_double(v, out);
    expr_free(v);
    return ok;
}

/* Above this element count the interpreter's vectorized NDArray kernels
 * (tight C / BLAS loops) beat per-element bytecode interpretation, so the fused
 * fast-path only earns its keep for small arrays in tight loops -- where the
 * per-iteration evaluator + allocation overhead the fast-path removes dominates.
 * Larger arrays decline it and use the interpreter's vectorized path. */
#define NUMLOOP_ARRAY_MAX_ELEMS 256

/* True for a dense real (float64) NDArray -- the dtype whose flat buffer is a
 * plain double[] the scalar VM can iterate element-by-element. Complex/float32
 * arrays are left to the interpreter. */
static bool is_f64_ndarray(const Expr* e) {
    return e && e->type == EXPR_NDARRAY && e->data.ndarray.dtype == NDT_FLOAT64;
}

/* Element count of an NDArray (product of its dims). */
static size_t nd_elem_count(const Expr* e) {
    size_t n = 1;
    for (int i = 0; i < e->data.ndarray.rank; i++)
        n *= (size_t)e->data.ndarray.dims[i];
    return n;
}

/* True if `e` carries a machine-inexact leaf (Real / MPFR, incl. inside
 * Complex[...]). Presence of one anywhere in the body guarantees the
 * interpreter's result is inexact, which is what makes the double result
 * authoritative even from an exact seed. */
static bool has_inexact_leaf(const Expr* e) {
    if (!e) return false;
    if (e->type == EXPR_REAL) return true;
#ifdef USE_MPFR
    if (e->type == EXPR_MPFR) return true;
#endif
    if (e->type == EXPR_FUNCTION) {
        if (has_inexact_leaf(e->data.function.head)) return true;
        for (size_t i = 0; i < e->data.function.arg_count; i++)
            if (has_inexact_leaf(e->data.function.args[i])) return true;
    }
    return false;
}

/* ------------------------------------------------------------------------
 *  Compiler
 * ---------------------------------------------------------------------- */

static void compile_walk(NumProg* p, const VarCtx* vc, const Expr* e);

/* Compile a variadic Plus/Times as a left fold of binary ops. */
static void compile_fold(NumProg* p, const VarCtx* vc, const Expr* e,
                         NumOp binop, double identity) {
    size_t n = e->data.function.arg_count;
    if (n == 0) { emit(p, OP_CONST, add_const(p, identity), +1); return; }
    compile_walk(p, vc, e->data.function.args[0]);
    for (size_t i = 1; i < n; i++) {
        compile_walk(p, vc, e->data.function.args[i]);
        emit(p, binop, 0, -1);   /* pop 2, push 1 */
    }
}

/* The variables `e` reads, and whether it has an inexact leaf or reads a
 * float64 array. */
static void nl_operand_scan(const VarCtx* vc, const Expr* e, uint32_t* mask, bool* leaf) {
    int vi = resolve_var(vc, e);
    if (vi >= 0) { if (vi < 32) *mask |= UINT32_C(1) << vi; return; }
    if (e->type == EXPR_REAL) { *leaf = true; return; }
#ifdef USE_MPFR
    if (e->type == EXPR_MPFR) { *leaf = true; return; }
#endif
    if (e->type != EXPR_FUNCTION) return;
    const Expr* h = e->data.function.head;
    if (h->type == EXPR_SYMBOL) {
        if (h->data.symbol.name == SYM_N) { *leaf = true; return; }
        if (h->data.symbol.name == SYM_Part && e->data.function.arg_count >= 2 &&
            resolve_arr(vc, e->data.function.args[0]) >= 0) { *leaf = true; return; }
    }
    for (size_t i = 0; i < e->data.function.arg_count; i++)
        nl_operand_scan(vc, e->data.function.args[i], mask, leaf);
}

/* Integer-valued whenever its variables are: + and * of integers, positive
 * integer powers. */
static bool nl_integer_closed(const VarCtx* vc, const Expr* e) {
    if (e->type == EXPR_INTEGER || resolve_var(vc, e) >= 0) return true;
    if (e->type != EXPR_FUNCTION || e->data.function.head->type != EXPR_SYMBOL) return false;
    const char* h = e->data.function.head->data.symbol.name;
    size_t n = e->data.function.arg_count;
    if (h == SYM_Power)
        return n == 2 && e->data.function.args[1]->type == EXPR_INTEGER &&
               e->data.function.args[1]->data.integer > 0 &&
               nl_integer_closed(vc, e->data.function.args[0]);
    if (h != SYM_Plus && h != SYM_Times) return false;
    for (size_t i = 0; i < n; i++)
        if (!nl_integer_closed(vc, e->data.function.args[i])) return false;
    return true;
}

/* A factor Power[b, -1] that may be a machine divisor: b has an inexact leaf
 * or reads a variable. 1/3 and 1/Pi are constants like any other. */
static bool nl_is_divisor(const VarCtx* vc, const Expr* x) {
    if (x->type != EXPR_FUNCTION || x->data.function.arg_count != 2 ||
        x->data.function.head->type != EXPR_SYMBOL ||
        x->data.function.head->data.symbol.name != SYM_Power ||
        x->data.function.args[1]->type != EXPR_INTEGER ||
        x->data.function.args[1]->data.integer != -1) return false;
    uint32_t m = 0; bool leaf = false;
    nl_operand_scan(vc, x->data.function.args[0], &m, &leaf);
    return leaf || m != 0;
}

static bool nl_is_rational_literal(const Expr* e) {
    return e->type == EXPR_FUNCTION && e->data.function.arg_count == 2 &&
           e->data.function.head->type == EXPR_SYMBOL &&
           e->data.function.head->data.symbol.name == SYM_Rational;
}

/* x/3 alone: a Rational, rounded once, when x is an Integer, and x N[1/3] when
 * it is inexact, so the literal divisor too waits for prog_settle. */
static bool nl_is_integer_quotient(const VarCtx* vc, const Expr* e) {
    if (e->data.function.arg_count != 2) return false;
    const Expr* a = e->data.function.args[0];
    const Expr* x = e->data.function.args[1];
    uint32_t m = 0; bool leaf = false;
    nl_operand_scan(vc, a, &m, &leaf);
    return m != 0 && !leaf && nl_integer_closed(vc, a) &&
           x->type == EXPR_FUNCTION && x->data.function.arg_count == 2 &&
           x->data.function.head->type == EXPR_SYMBOL &&
           x->data.function.head->data.symbol.name == SYM_Power &&
           x->data.function.args[0]->type == EXPR_INTEGER &&
           x->data.function.args[0]->data.integer != 0 &&
           x->data.function.args[1]->type == EXPR_INTEGER &&
           x->data.function.args[1]->data.integer == -1;
}

/* Compile a product.  With a divisor in it, the first factor that can be a
 * machine numerator (one that reads a variable or has an inexact leaf, else an
 * Integer) is divided by the product of the divisors, where it stands, as the
 * interpreter does; the other factors multiply as before. */
static void compile_times(NumProg* p, const VarCtx* vc, const Expr* e) {
    const size_t n = e->data.function.arg_count;
    Expr* const* A = e->data.function.args;
    const bool lit = nl_is_integer_quotient(vc, e);      /* A[1] is the divisor */
    size_t ndiv = 0, num = n, nrest = 0;
    for (size_t i = 0; i < n; i++) {
        if ((lit && i == 1) || nl_is_divisor(vc, A[i])) { ndiv++; continue; }
        uint32_t m = 0; bool leaf = false;
        nl_operand_scan(vc, A[i], &m, &leaf);
        nrest++;
        if (!m && !leaf && A[i]->type != EXPR_INTEGER && !nl_is_rational_literal(A[i])) continue;
        if (num == n || ((A[num]->type == EXPR_INTEGER || nl_is_rational_literal(A[num])) &&
                         (m || leaf))) num = i;
    }
    if (ndiv == 0 || num == n) { compile_fold(p, vc, e, OP_MUL, 1.0); return; }
    if (ndiv > NL_MAX_DIVISORS || p->nquot == NL_MAX_QUOTS) { p->ok = false; return; }

    bool first = true;
    for (size_t i = 0; i < n; i++) {
        if ((lit && i == 1) || nl_is_divisor(vc, A[i])) continue;
        compile_walk(p, vc, A[i]);
        if (i == num) {
            NlQuot q;
            memset(&q, 0, sizeof(q));
            nl_operand_scan(vc, A[i], &q.num, &q.num_leaf);
            q.num_int = nl_integer_closed(vc, A[i]);
            q.num_rat = nl_is_rational_literal(A[i]);
            q.lone = nrest == 1;
            for (size_t k = 0; k < n; k++) {
                if (!(lit && k == 1) && !nl_is_divisor(vc, A[k])) continue;
                const Expr* b = A[k]->data.function.args[0];
                nl_operand_scan(vc, b, &q.den[q.nden], &q.den_leaf[q.nden]);
                compile_walk(p, vc, b);
                if (q.nden++ > 0) emit(p, OP_MUL, 0, -1);
            }
            if (!p->ok || p->nquot == NL_MAX_QUOTS) { p->ok = false; return; }
            q.at = p->ncode;
            emit(p, OP_DIV, 0, -1);
            p->quot[p->nquot++] = q;
        }
        if (!first) emit(p, OP_MUL, 0, -1);
        first = false;
    }
}

/* Choose the operation of every quotient, given which variables are inexact
 * (`inx`), which are exact Integers (`exi`), and which are one or the other on
 * every pass (`any`, a superset of both). False when that does not decide one:
 * the caller leaves the loop to the interpreter. */
static bool prog_settle(NumProg* p, uint32_t inx, uint32_t exi, uint32_t any) {
    any |= inx | exi;
    for (size_t k = 0; k < p->nquot; k++) {
        const NlQuot* q = &p->quot[k];
        const bool num_inx = q->num_leaf || (q->num & inx);
        int inexact = 0, exact = 0;
        for (int i = 0; i < q->nden; i++) {
            if (q->den_leaf[i] || (q->den[i] & inx)) inexact++;
            else if (!(q->den[i] & ~exi)) exact++;
        }
        if (inexact == q->nden) {
            /* one rounding, for a numerator that is a Real, an Integer or a
             * Rational constant (which the walk has rounded) */
            if (!num_inx && !q->num_rat && !(q->num_int && !(q->num & ~any))) return false;
            if (!num_inx && !q->lone) return false;      /* a Real factor goes first */
        } else if (exact == q->nden && q->nden == 1) {
            if (num_inx) p->code[q->at].op = (uint8_t)OP_RMUL;
            else if (!q->num_int || (q->num & ~exi) || !q->lone) return false;
            /* else a Rational of two Integers: converted with one rounding */
        } else return false;
    }
    return true;
}

static NumOp unary_op_for(const char* head) {
    if (head == SYM_Sin)    return OP_SIN;
    if (head == SYM_Cos)    return OP_COS;
    if (head == SYM_Tan)    return OP_TAN;
    if (head == SYM_Sinh)   return OP_SINH;
    if (head == SYM_Cosh)   return OP_COSH;
    if (head == SYM_Tanh)   return OP_TANH;
    if (head == SYM_Exp)    return OP_EXP;
    if (head == SYM_Log)    return OP_LOG;
    if (head == SYM_Sqrt)   return OP_SQRT;
    if (head == SYM_Abs)    return OP_ABS;
    if (head == SYM_ArcTan) return OP_ARCTAN;
    return (NumOp)255;   /* not a supported unary head */
}

/* Gate for the variable-free const-fold below.
 *
 * const_fold() *evaluates* whatever it is handed (numericalize walks the tree
 * and applies the evaluator to each node), so handing it an arbitrary
 * subexpression is a speculative evaluation of user code. That is wrong twice
 * over:
 *
 *   - Side effects fire an extra time. `f[] := (c = c + 1; 1.5)` in
 *     `Do[y = f[], {5}]` incremented `c` six times: once for the probe, then
 *     five times for the loop the probe failed to replace.
 *   - The probe is not even the same computation. numericalize() rewrites
 *     exact integers to machine reals *before* evaluating, so a call like
 *     `istep[grid, grid, lam, 41]` was evaluated with 41. in the argument
 *     that ends up as a `Table` bound and a `Part` subscript. Real subscripts
 *     do not resolve, so the body collapsed into one huge symbolic `Plus`
 *     whose like-term hashing is O(grid) *per element* -- the probe ran ~4x
 *     slower than the real evaluation it was trying to pre-empt, and its
 *     result was then discarded.
 *
 * So fold only what is syntactically closed over numeric literals, numeric
 * constants and the arithmetic/elementary heads this block already lowers.
 * Anything else bails to the interpreter, which is always a correct outcome
 * for a fast path -- numloop is an optimization, never a semantic. */
static bool const_foldable(const Expr* e) {
    switch (e->type) {
        case EXPR_INTEGER:
        case EXPR_REAL:
        case EXPR_BIGINT:
#ifdef USE_MPFR
        case EXPR_MPFR:
#endif
            return true;
        /* A bare symbol is foldable when reading it is a pure lookup: either it
         * has no OwnValue at all (Pi, E, Degree -- numericalize resolves the
         * constant, and const_fold rejects anything else), or its OwnValue is
         * already a number, as `x = 2.5` leaves it.
         *
         * A *delayed* OwnValue (`x := (c = c + 1; 1.5)`) is a held expression
         * re-run on every read, so folding it both fires its side effects once
         * and freezes the first value as a loop constant -- `Do[y = x + 1., {5}]`
         * evaluated the body once instead of five times. Reject anything whose
         * stored value is not already a number. */
        case EXPR_SYMBOL: {
            SymbolDef* def = symtab_lookup(e->data.symbol.name);
            if (!def || !def->own_values) return true;
            const Expr* v = def->own_values->replacement;
            if (!v) return false;
            if (v->type == EXPR_INTEGER || v->type == EXPR_REAL ||
                v->type == EXPR_BIGINT) return true;
#ifdef USE_MPFR
            if (v->type == EXPR_MPFR) return true;
#endif
            {
                int64_t rn, rd;
                return is_rational((Expr*)v, &rn, &rd);
            }
        }
        case EXPR_FUNCTION:
            break;
        default:
            return false;
    }

    const Expr* h = e->data.function.head;
    if (h->type != EXPR_SYMBOL) return false;
    const char* nm = h->data.symbol.name;
    if (!(nm == SYM_Plus || nm == SYM_Times || nm == SYM_Power ||
          nm == SYM_Subtract || nm == SYM_Divide || nm == SYM_Rational ||
          nm == SYM_N || unary_op_for(nm) != (NumOp)255))
        return false;

    for (size_t i = 0; i < e->data.function.arg_count; i++)
        if (!const_foldable(e->data.function.args[i])) return false;
    return true;
}

static void compile_walk(NumProg* p, const VarCtx* vc, const Expr* e) {
    if (!p->ok) return;

    /* A built-in head carrying user rules (Unprotect[Sin]; Sin[x_Real] := 0.)
     * is not its machine operation any more: leave the loop to the interpreter. */
    if (g_symtab_builtin_rules_gen && e->type == EXPR_FUNCTION
        && e->data.function.head->type == EXPR_SYMBOL
        && symtab_builtin_has_rules(e->data.function.head->data.symbol.name)) {
        p->ok = false;
        return;
    }

    /* Indexed array read Part[arr, i1..iR]. Handled before the const-fold check
     * because the array's elements change across iterations, so it must NOT be
     * frozen to a constant. The number of indices must match the array's rank. */
    if (e->type == EXPR_FUNCTION &&
        e->data.function.head->type == EXPR_SYMBOL &&
        e->data.function.head->data.symbol.name == SYM_Part &&
        e->data.function.arg_count >= 2) {
        int ai = resolve_arr(vc, e->data.function.args[0]);
        if (ai >= 0) {
            size_t nidx = e->data.function.arg_count - 1;
            if ((int)nidx != vc->arr_rank[ai]) { p->ok = false; return; }
            for (size_t j = 0; j < nidx; j++)
                compile_walk(p, vc, e->data.function.args[j + 1]);  /* push i_{j+1} */
            emit(p, OP_LOAD, ai, -(int)(nidx - 1));   /* pop R, push 1 */
            return;
        }
    }

    /* Variable reference (bare symbol or Slot[1]). */
    int vi = resolve_var(vc, e);
    if (vi >= 0) { emit(p, OP_VAR, vi, +1); return; }

    /* Any variable-free subexpression collapses to a single constant. This
     * folds Pi, E, Rational[p,q], Sqrt[2], and plain literals uniformly --
     * but only once const_foldable() has confirmed that folding it cannot
     * run a user-defined rule (see the note on that predicate). */
    if (!contains_var(vc, e)) {
        double c;
        if (!const_foldable(e))    { p->ok = false; return; }
        if (!const_fold(e, &c))    { p->ok = false; return; }
        emit(p, OP_CONST, add_const(p, c), +1);
        return;
    }

    /* Structural nodes that mix in a variable. */
    if (e->type != EXPR_FUNCTION || e->data.function.head->type != EXPR_SYMBOL) {
        p->ok = false;
        return;
    }
    const char* head = e->data.function.head->data.symbol.name;
    size_t argc = e->data.function.arg_count;

    if (head == SYM_Plus)  { compile_fold(p, vc, e, OP_ADD, 0.0); return; }
    if (head == SYM_Times) { compile_times(p, vc, e); return; }

    if (head == SYM_Power && argc == 2) {
        /* E^x is Exp[x]: the Exp op, not pow(N[E], x), which is a few ulps
         * off Exp[x] (3.7e-14 at x = 700) -- Map[E^# &, v] then disagreed with
         * E^v and with (E^# &)[x] (adversarial round 2 #6) */
        const Expr* b0 = e->data.function.args[0];
        if (b0->type == EXPR_SYMBOL && b0->data.symbol.name == SYM_E &&
            unary_op_for(SYM_Exp) != (NumOp)255) {
            compile_walk(p, vc, e->data.function.args[1]);
            emit(p, unary_op_for(SYM_Exp), 0, 0);
            return;
        }
        compile_walk(p, vc, e->data.function.args[0]);   /* base */
        compile_walk(p, vc, e->data.function.args[1]);   /* exponent */
        emit(p, OP_POW, 0, -1);                          /* pop 2, push 1 */
        return;
    }

    if (argc == 1) {
        /* N[x] is the identity on a value already carried as a machine double. */
        if (head == SYM_N) { compile_walk(p, vc, e->data.function.args[0]); return; }
        NumOp uop = unary_op_for(head);
        if (uop != (NumOp)255) {
            compile_walk(p, vc, e->data.function.args[0]);
            emit(p, uop, 0, 0);   /* pop 1, push 1 */
            return;
        }
    }

    p->ok = false;   /* unsupported head -> not compilable */
}

/* Compile `body` over the given variables. On success returns true and the
 * program is ready to run; the caller must prog_free it. */
static bool numprog_compile(NumProg* p, const Expr* body, const VarCtx* vc) {
    prog_init(p, vc->nvars);
    compile_walk(p, vc, body);
    if (!p->ok || p->cur_stack != 1) {   /* must net exactly one result */
        prog_free(p);
        return false;
    }
    return true;
}

/* Compile a callable `f` applied to `arity` machine-double arguments (register
 * indices 0..arity-1) into `p`. Handles a pure Function (slot body, named
 * single parameter, or named parameter list) and a bare unary numeric function
 * head such as Cos. *body_inexact reports whether the body carries a Real
 * literal (always false for a bare head -- its inexactness must come from the
 * seed). Returns true on success; the caller must prog_free(p). */
static bool compile_function(NumProg* p, const Expr* f, size_t arity,
                             bool* body_inexact) {
    *body_inexact = false;

    /* Bare numeric head, e.g. Nest[Cos, x0, n] / FixedPoint[Cos, x0]. */
    if (f->type == EXPR_SYMBOL) {
        if (arity != 1) return false;
        NumOp uop = unary_op_for(f->data.symbol.name);
        if (uop == (NumOp)255) return false;
        prog_init(p, 1);
        emit(p, OP_VAR, 0, +1);
        emit(p, uop, 0, 0);
        if (!p->ok || p->cur_stack != 1) { prog_free(p); return false; }
        return true;
    }

    if (f->type != EXPR_FUNCTION ||
        f->data.function.head->type != EXPR_SYMBOL ||
        f->data.function.head->data.symbol.name != SYM_Function)
        return false;

    size_t fargc = f->data.function.arg_count;
    const Expr* body = NULL;
    const char* names[8];
    /* Zero-initialised, not merely assigned field-by-field below: the branches
     * set var_names/nvars/slot_var and nothing else, so `defined`, `arr_names`,
     * `arr_rank` and `narr` would keep whatever was on the stack. Both optional
     * pointers are read as "NULL means absent" -- resolve_var dereferences
     * `defined[i]` the moment `defined` is non-NULL -- so stack litter there is a
     * wild read, not a wrong answer. It stayed invisible for as long as every
     * caller happened to leave zeros at those offsets; routing one more head
     * (FixedPointList) through here changed the stack shape and it faulted. */
    VarCtx vc = {0};

    if (fargc == 1) {                                   /* Function[body] */
        body = f->data.function.args[0];
        vc.var_names = NULL; vc.nvars = arity; vc.slot_var = true;
    } else if (fargc >= 2 && f->data.function.args[0]->type == EXPR_SYMBOL &&
               f->data.function.args[0]->data.symbol.name == SYM_Null) {
        body = f->data.function.args[1];                /* Function[Null, body, ...] */
        vc.var_names = NULL; vc.nvars = arity; vc.slot_var = true;
    } else if (fargc == 2 && f->data.function.args[0]->type == EXPR_SYMBOL) {
        if (arity != 1) return false;                   /* Function[x, body] */
        names[0] = f->data.function.args[0]->data.symbol.name;
        body = f->data.function.args[1];
        vc.var_names = names; vc.nvars = 1; vc.slot_var = false;
    } else if (fargc == 2 && f->data.function.args[0]->type == EXPR_FUNCTION &&
               f->data.function.args[0]->data.function.head->type == EXPR_SYMBOL &&
               f->data.function.args[0]->data.function.head->data.symbol.name == SYM_List) {
        const Expr* pl = f->data.function.args[0];      /* Function[{x1,...}, body] */
        size_t k = pl->data.function.arg_count;
        if (k != arity || k > 8) return false;
        for (size_t i = 0; i < k; i++) {
            if (pl->data.function.args[i]->type != EXPR_SYMBOL) return false;
            names[i] = pl->data.function.args[i]->data.symbol.name;
        }
        body = f->data.function.args[1];
        vc.var_names = names; vc.nvars = k; vc.slot_var = false;
    } else {
        return false;
    }

    *body_inexact = has_inexact_leaf(body);
    return numprog_compile(p, body, &vc);
}

/* ------------------------------------------------------------------------
 *  Runtime VM
 * ---------------------------------------------------------------------- */
static double numprog_run_ac(const NumProg* p, const double* regs,
                             double* stack, const ArrCtx* ac) {
    size_t sp = 0;
    const NInsn* c = p->code;
    size_t n = p->ncode;
    for (size_t i = 0; i < n; i++) {
        switch ((NumOp)c[i].op) {
            case OP_CONST: stack[sp++] = p->consts[c[i].a]; break;
            case OP_VAR:   stack[sp++] = regs[c[i].a];      break;
            case OP_ADD:   stack[sp-2] = stack[sp-2] + stack[sp-1]; sp--; break;
            case OP_SUB:   stack[sp-2] = stack[sp-2] - stack[sp-1]; sp--; break;
            case OP_MUL:   stack[sp-2] = stack[sp-2] * stack[sp-1]; sp--; break;
            case OP_DIV:   stack[sp-2] = stack[sp-2] / stack[sp-1]; sp--; break;
            case OP_RMUL:  stack[sp-2] = stack[sp-2] * (1.0 / stack[sp-1]); sp--; break;
            case OP_POW:   stack[sp-2] = mth_pow_machine(stack[sp-2], stack[sp-1]); sp--; break;
            case OP_NEG:   stack[sp-1] = -stack[sp-1];      break;
            case OP_SIN:   stack[sp-1] = sin(stack[sp-1]);  break;
            case OP_COS:   stack[sp-1] = cos(stack[sp-1]);  break;
            case OP_TAN:   stack[sp-1] = tan(stack[sp-1]);  break;
            case OP_SINH:  stack[sp-1] = sinh(stack[sp-1]); break;
            case OP_COSH:  stack[sp-1] = cosh(stack[sp-1]); break;
            case OP_TANH:  stack[sp-1] = tanh(stack[sp-1]); break;
            case OP_EXP:   stack[sp-1] = exp(stack[sp-1]);  break;
            case OP_LOG:   stack[sp-1] = log(stack[sp-1]);  break;
            case OP_SQRT:  stack[sp-1] = sqrt(stack[sp-1]); break;
            case OP_ABS:   stack[sp-1] = fabs(stack[sp-1]); break;
            case OP_ARCTAN:stack[sp-1] = atan(stack[sp-1]); break;
            case OP_LOAD: {
                /* pop `rank` 1-based indices (i1..iR, iR on top), validate each
                 * against dims, push the row-major element; any out-of-range or
                 * non-integer index -> NaN, which the caller's isfinite check
                 * turns into a fall-back to the interpreter. */
                size_t av = (size_t)c[i].a;
                int R = ac->rank[av];
                int64_t off = 0;
                bool oob = false;
                for (int d = 0; d < R; d++) {
                    double xd = stack[sp - R + d];
                    int64_t id = (int64_t)xd;
                    if ((double)id != xd || id < 1 || id > ac->dims[av][d]) { oob = true; break; }
                    off = off * ac->dims[av][d] + (id - 1);
                }
                sp -= (size_t)R;
                stack[sp++] = oob ? (double)NAN : ac->buf[av][off];
                break;
            }
        }
    }
    return stack[0];
}

static double numprog_run(const NumProg* p, const double* regs, double* stack) {
    return numprog_run_ac(p, regs, stack, NULL);
}

/* ------------------------------------------------------------------------
 *  Seed / writeback helpers
 * ---------------------------------------------------------------------- */

/* Read the current OwnValue of a bare symbol and coerce it to a machine
 * double. Returns false if unbound or non-real. *inexact is set true when the
 * bound value is itself machine-inexact (Real/MPFR), which -- like a Real
 * literal in the body -- guarantees the interpreter's result is inexact. */
static bool seed_from_symbol(const Expr* sym, double* out, bool* inexact) {
    Expr* cur = evaluate((Expr*)sym);   /* evaluate borrows, returns fresh */
    bool ok = false;
    /* Only a numeric value is converted: numericalising anything else
     * evaluates it with machine numbers in it, so user rules fire with side
     * effects (res = h[0, k - p] before a Do fired h[x_Real, y_] on
     * h[0.0, k - 1.0 p] -- FeynCalc's TemporalPair message, TID-ID50). */
    if (cur && cur != sym && cur->type != EXPR_SYMBOL && expr_is_numeric_quantity(cur)) {
        Expr* v = numericalize(cur, numeric_machine_spec());
        ok = to_machine_double(v, out);
        if (ok) *inexact = has_inexact_leaf(cur);
        expr_free(v);
    }
    expr_free(cur);
    return ok;
}

/* Set symbol `sym`'s OwnValue to `value` (adopts nothing: add_rule copies). */
static void writeback_symbol(const Expr* sym, Expr* value) {
    symtab_add_own_value(sym->data.symbol.name, (Expr*)sym, value);
    expr_free(value);   /* add_rule kept its own copy */
}

/* Evaluate a held numeric expression to a machine double (used for For bounds
 * and start values). Returns false if not a machine number. */
static bool eval_to_double(const Expr* e, double* out) {
    Expr* v = eval_and_free(expr_copy((Expr*)e));
    Expr* nv = numericalize(v, numeric_machine_spec());
    bool ok = to_machine_double(nv, out);
    expr_free(nv);
    expr_free(v);
    return ok;
}

/* Evaluate a held expression to an exact int64, if it is one. */
static bool eval_to_int(const Expr* e, int64_t* out) {
    Expr* v = eval_and_free(expr_copy((Expr*)e));
    bool ok = (v && v->type == EXPR_INTEGER);
    if (ok) *out = v->data.integer;
    expr_free(v);
    return ok;
}

/* ------------------------------------------------------------------------
 *  Nest[f, x0, n]
 * ---------------------------------------------------------------------- */
static bool value_is_inexact(const Expr* v);

/* One more element of a list: still all inexact? all Integers? each of them
 * one or the other? */
static void nl_note_element(const Expr* el, bool* inexact, bool* integer, bool* each) {
    const bool ix = value_is_inexact(el), in = expr_is_integer_like(el);
    if (!ix) *inexact = false;
    if (!in) *integer = false;
    if (!ix && !in) *each = false;
}

/* prog_settle for x -> f[x] iterated from x0: from a Real every iterate is one;
 * from an Integer the first application sees an Integer and the later ones a
 * Real. */
static bool nl_settle_iterate(NumProg* p, const Expr* x0) {
    return prog_settle(p, value_is_inexact(x0), 0, expr_is_integer_like(x0));
}

/* True when a seed value forces the interpreter's result inexact by itself. */
static bool value_is_inexact(const Expr* v) {
    if (v->type == EXPR_REAL) return true;
#ifdef USE_MPFR
    if (v->type == EXPR_MPFR) return true;
#endif
    return false;
}

/* ------------------------------------------------------------------------
 *  Collecting the iterates of a *List head
 *
 *  NestList / FoldList / NestWhileList / FixedPointList differ from their
 *  scalar twins only in keeping every iterate instead of the last. Both stages
 *  below collect raw doubles and box to Expr only once the loop has finished
 *  successfully, so a bail -- the common case for a body that leaves the
 *  compilable subset or goes non-finite midway -- costs no Expr allocation at
 *  all and has nothing to unwind. (numloop_map predates this and boxes as it
 *  goes, which is why it carries a `done` counter to free the prefix.)
 * ---------------------------------------------------------------------- */

/* Box n doubles as List[Real...]. Every value here is a machine real by
 * construction, so a big enough result goes straight into a packed buffer -- one
 * memcpy instead of n Expr allocations. The four callers (NestList, FoldList and
 * the two growable-accumulator loops) all reach this with a plain array. */
static Expr* reals_to_list(const double* v, size_t n) {
    double* buf = NULL;
    Expr* packed = ndbuild_open_f64((int64_t)n, &buf);
    if (packed) { memcpy(buf, v, n * sizeof(double)); return packed; }

    Expr** items = malloc((n ? n : 1) * sizeof(Expr*));
    if (!items) return NULL;
    for (size_t i = 0; i < n; i++) items[i] = expr_new_real(v[i]);
    Expr* r = expr_new_function(expr_new_symbol(SYM_List), items, n);
    free(items);
    return r;
}

/* Growable double vector, for the two loops whose length is not known before
 * they run (NestWhileList, FixedPointList). */
typedef struct { double* v; size_t n, cap; } DVec;

static bool dvec_push(DVec* d, double x) {
    if (d->n == d->cap) {
        size_t cap = d->cap ? d->cap * 2 : 64;
        double* nv = realloc(d->v, cap * sizeof(double));
        if (!nv) return false;
        d->v = nv; d->cap = cap;
    }
    d->v[d->n++] = x;
    return true;
}

static void dvec_free(DVec* d) { free(d->v); d->v = NULL; d->n = d->cap = 0; }

/* Nest[f, arr, n] over a dense float64 NDArray: the compiled scalar body is run
 * per element (element-local, so the update is safe in place), fusing the whole
 * map with no intermediate array temporaries and no per-iteration Expr/NDArray
 * allocation. The body may reference Slot[1] and scalar constants only. */
static Expr* numloop_nest_array(const Expr* f, const Expr* x0, int64_t n) {
    NumProg p;
    bool body_inexact;
    if (!compile_function(&p, f, 1, &body_inexact)) return NULL;
    if (p.nvars != 1 || !prog_settle(&p, 1, 0, 0)) { prog_free(&p); return NULL; }   /* single register per element */

    size_t N = nd_elem_count(x0);
    if (N == 0 || N > NUMLOOP_ARRAY_MAX_ELEMS) { prog_free(&p); return NULL; }
    double* buf = malloc(N * sizeof(double));
    if (!buf) { prog_free(&p); return NULL; }
    memcpy(buf, x0->data.ndarray.data, N * sizeof(double));

    double* stack = malloc(p.max_stack * sizeof(double));
    if (!stack) { free(buf); prog_free(&p); return NULL; }

    nl_fp_clear();
    bool bail = false;
    for (int64_t i = 0; i < n && !bail; i++) {
        for (size_t k = 0; k < N; k++) {
            double v = numprog_run(&p, &buf[k], stack);
            if (!isfinite(v)) { bail = true; break; }
            buf[k] = v;
        }
    }
    free(stack);
    prog_free(&p);
    if (bail || nl_fp_raised()) { free(buf); return NULL; }   /* interpreter re-runs the whole Nest */
    return expr_new_ndarray_like(x0, x0->data.ndarray.rank, x0->data.ndarray.dims,
                            buf, NDT_FLOAT64);   /* takes ownership of buf */
}

static Expr* numloop_nest_impl(const Expr* f, const Expr* x0, int64_t n, bool as_list) {
    if (numloop_off()) return NULL;
    if (n < 0) return NULL;

    /* The fused in-place array map answers with the FINAL array; NestList over
     * an array seed would have to keep n+1 whole arrays, which is the
     * interpreter's own allocation problem and none of the loop overhead this
     * path exists to remove. */
    if (is_f64_ndarray(x0)) return as_list ? NULL : numloop_nest_array(f, x0, n);

    double x;
    if (!to_machine_double(x0, &x)) return NULL;

    /* The iterate buffer is n+1 doubles; refuse a count whose byte size would
     * not compute, rather than wrapping into a short allocation. */
    if (as_list && (uint64_t)n + 1 > (uint64_t)(SIZE_MAX / sizeof(double))) return NULL;

    NumProg p;
    bool body_inexact;
    if (!compile_function(&p, f, 1, &body_inexact)) return NULL;

    /* Result must be inexact: seed already Real/MPFR, or the body carries a
     * Real literal. Otherwise the interpreter would stay exact/symbolic. */
    if (!value_is_inexact(x0) && !body_inexact) { prog_free(&p); return NULL; }

    /* ...but a Real literal in the body only licenses positions the body
     * COMPUTED. NestList hands back the seed unevaluated at out[[1]], and so
     * does Nest at n = 0, so those need the seed itself to be Real:
     * NestList[# + 0. &, 1, 3] is {1, 1., 1., 1.}, not {1., 1., 1., 1.}. */
    if ((as_list || n == 0) && !value_is_inexact(x0)) { prog_free(&p); return NULL; }
    if (!nl_settle_iterate(&p, x0)) { prog_free(&p); return NULL; }

    double* stack = malloc(p.max_stack * sizeof(double));
    double* out   = as_list ? malloc(((size_t)n + 1) * sizeof(double)) : NULL;
    if (!stack || (as_list && !out)) { free(stack); free(out); prog_free(&p); return NULL; }

    nl_fp_clear();
    bool bail = false;
    if (as_list) out[0] = x;
    for (int64_t i = 0; i < n; i++) {
        x = numprog_run(&p, &x, stack);
        if (!isfinite(x)) { bail = true; break; }
        if (as_list) out[i + 1] = x;
    }
    free(stack);
    prog_free(&p);
    if (bail || nl_fp_raised()) { free(out); return NULL; }   /* interpreter re-runs the whole Nest */
    Expr* r = as_list ? reals_to_list(out, (size_t)n + 1) : expr_new_real(x);
    free(out);
    return r;
}

Expr* numloop_nest(const Expr* f, const Expr* x0, int64_t n) {
    if (nl_ruled(f, x0, NULL)) return NULL;
    return numloop_nest_impl(f, x0, n, false);
}

Expr* numloop_nestlist(const Expr* f, const Expr* x0, int64_t n) {
    if (nl_ruled(f, x0, NULL)) return NULL;
    return numloop_nest_impl(f, x0, n, true);
}

/* ------------------------------------------------------------------------
 *  Map[f, expr] at level {1}
 * ---------------------------------------------------------------------- */
/* Map[f, packed real list] when numloop's own lowering declines f: a user
 * definition (f[x_] := ...), a Function its narrow compiler does not take (If,
 * Mod, a special function).  The Compile engine lowers f[x] -- inlining a user
 * definition or a pure function (compile.c, inline_user_call) -- and the
 * buffer is mapped through it: Map[f, v] with f[x_] := Sin[x]^2 + x was ~1100
 * ns an element, against ~25 for the same body as a pure function.  Every
 * result is handed back as it is, so the exactness rules of Table apply
 * (autocompile_new_exact), and a run that raised an IEEE flag or produced a
 * value the program cannot carry gives the whole Map back to the interpreter,
 * which then answers exactly as before. */
static Expr* nl_map_compiled(const Expr* f, const Expr* expr) {
    if (!is_packed_list(expr) || expr->data.ndarray.rank != 1
        || expr->data.ndarray.dtype != NDT_FLOAT64) return NULL;
    size_t n = (size_t)expr->data.ndarray.dims[0];
    if (n < 4) return NULL;                       /* not worth a compilation */
    Expr* x = expr_new_symbol(intern_symbol("Numloop`Private`mapx$"));
    Expr* a1[1] = { expr_copy(x) };
    Expr* body = expr_new_function(expr_copy((Expr*)f), a1, 1);
    AutoCompiled* ac = autocompile_new_exact(body, (const Expr* const*)&x, 1);
    expr_free(body);
    if (!ac) { expr_free(x); return NULL; }
    const double* src = (const double*)expr->data.ndarray.data;
    Expr* out = NULL;
    /* A timeout / MemoryConstrained trip / interrupt ends the map with the
     * abort (AUTOCOMPILE_STOP_DUE), never NULL: NULL hands the whole map to
     * the interpreter.  Without the poll TimeConstrained's backstop unwound
     * this loop and leaked the result buffer and the program (80 MB a
     * timeout on a 10^7 vector). */
    bool stopped = false;
    cvm_fpflags_clear();
    if (autocompiled_result_is_real(ac)) {
        int64_t d1 = (int64_t)n;
        void* vb = NULL;
        Expr* packed = ndbuild_open_like(expr, 1, &d1, NDT_FLOAT64, &vb);
        double* buf = (double*)vb;
        bool ok = packed != NULL;
        for (size_t i = 0; ok && i < n; i++) {
            if (AUTOCOMPILE_STOP_DUE()) { ok = false; stopped = true; break; }
            ok = autocompiled_eval_real(ac, &src[i], &buf[i]) && !cvm_subnormal(buf[i]);
        }
        if (ok && !cvm_fpflags_raised()) out = packed;
        else if (packed) expr_free(packed);
    } else {
        Expr** el = malloc(n * sizeof(Expr*));
        size_t k = 0;
        bool ok = el != NULL;
        for (; ok && k < n; k++) {
            if (AUTOCOMPILE_STOP_DUE()) { ok = false; stopped = true; break; }
            el[k] = autocompiled_eval_boxed(ac, &src[k]); ok = el[k] != NULL;
        }
        if (!ok && !stopped && k) k--;            /* el[k] was NULL */
        if (ok && !cvm_fpflags_raised()) {
            /* the interpreter's Map over a packed list repacks what it built
             * (Map[Floor[#] &, v] is a packed Integer array), so this must too */
            out = pack_repack_like(expr, expr_new_function(expr_new_symbol(SYM_List), el, n));
        } else if (el) {
            for (size_t i = 0; i < k; i++) expr_free(el[i]);
        }
        free(el);
    }
    autocompiled_free(ac);
    expr_free(x);
    return stopped ? autocompile_stop_result() : out;
}

static Expr* numloop_map_impl(const Expr* f, const Expr* expr, bool as_scan) {
    if (numloop_off()) return NULL;

    /* A PACKED List is accepted alongside a plain one, and that is not a
     * convenience: without it Map over a packed list fell past this fast path to
     * the ndarray leading-axis walk, which applies f through the INTERPRETER per
     * element. Measured at 10^6 elements, Map[#^2 &, x] was 424 ms packed against
     * 222 ms plain and Map[Sin[#] Exp[-#] &, x] 1120 ms against 180 ms -- so
     * automatic packing made the most-used functional head up to 6x SLOWER. Only
     * rank 1: Map over a matrix maps over its ROWS, and this body takes a scalar.
     */
    size_t n;
    bool   packed_src = false;
    NDType sdt = NDT_FLOAT64;
    if (is_packed_list(expr) && expr->data.ndarray.rank == 1) {
        sdt = expr->data.ndarray.dtype;
        if (sdt != NDT_FLOAT64 && sdt != NDT_INT64) return NULL;   /* not ours */
        n = (size_t)expr->data.ndarray.dims[0];
        packed_src = true;
    } else if (expr->type == EXPR_FUNCTION) {
        n = expr->data.function.arg_count;
    } else {
        return NULL;
    }
    if (n == 0) return NULL;   /* trivial; let the interpreter handle it */

    NumProg p;
    bool body_inexact;
    if (!compile_function(&p, f, 1, &body_inexact))
        return as_scan ? NULL : nl_map_compiled(f, expr);

    /* Every element must be a machine number; note whether they are ALL inexact. */
    double* vals = malloc(n * sizeof(double));
    if (!vals) { prog_free(&p); return NULL; }
    bool all_inexact = true, all_int = true, each = true, ok = true;
    if (packed_src) {
        /* THE O(1) TYPE DECISION. A buffer's dtype answers for every element at
         * once -- float64 means all of them are inexact machine reals, int64 that
         * all are exact Integers -- so the per-element probe the plain path has to
         * run disappears entirely. int64 widens through `double` exactly as
         * to_machine_double does for an Integer, rounding past 2^53 the same way,
         * because matching the plain List is the contract here. */
        all_inexact = (sdt == NDT_FLOAT64);
        all_int = !all_inexact;
        if (sdt == NDT_FLOAT64) {
            memcpy(vals, expr->data.ndarray.data, n * sizeof(double));
        } else {
            const int64_t* src = (const int64_t*)expr->data.ndarray.data;
            for (size_t i = 0; i < n; i++) vals[i] = (double)src[i];
        }
    } else {
    for (size_t i = 0; i < n; i++) {
        if (!to_machine_double(expr->data.function.args[i], &vals[i])) { ok = false; break; }
        const bool ix = value_is_inexact(expr->data.function.args[i]);
        const bool in = expr_is_integer_like(expr->data.function.args[i]);
        if (!ix) all_inexact = false;
        if (!in) all_int = false;
        if (!ix && !in) each = false;
    }
    }
    /* Every result element must be inexact. Element i's is, if the body carries
     * a Real literal (so every element computes to a Real) or element i is
     * itself Real. ALL, not ANY: a body that just returns its argument passes
     * the exact ones straight through, so Map[# &, {1., 2, 3}] is {1., 2, 3} --
     * one Real element does not make the whole result inexact. */
    if (!ok || (!all_inexact && !body_inexact) ||
        !prog_settle(&p, all_inexact, all_int && !all_inexact, each)) {
        free(vals); prog_free(&p); return NULL;
    }

    double* stack = malloc(p.max_stack * sizeof(double));
    if (!stack) { free(vals); prog_free(&p); return NULL; }

    /* Every result element is a machine real (checked just above), so a List
     * result of any size worth packing is written straight into a buffer. Only
     * for a List head: Map[f, g[1., 2.]] keeps the head g, which no buffer can
     * carry. A bail discards the whole result either way -- the interpreter
     * re-runs the Map -- so there is nothing to abandon partially. */
    double* pbuf = NULL;
    Expr* packed = NULL;
    if (!as_scan && packed_src) {
        /* DERIVED from a buffer, so no threshold and no switch: Sin[packed] is
         * packed at any length and Map must be too. See ndbuild_open_like. */
        int64_t d1 = (int64_t)n;
        void* vb = NULL;
        packed = ndbuild_open_like(expr, 1, &d1, NDT_FLOAT64, &vb);
        pbuf = (double*)vb;
    } else if (!as_scan &&
               expr->data.function.head->type == EXPR_SYMBOL &&
               expr->data.function.head->data.symbol.name == SYM_List) {
        /* PRODUCED from a plain List: the producer rule, threshold and all. */
        packed = ndbuild_open_f64((int64_t)n, &pbuf);
    }

    /* Scan discards every f[element]; only Map builds a result. */
    Expr** out = (as_scan || packed) ? NULL : malloc(n * sizeof(Expr*));
    if (!as_scan && !packed && !out) { free(stack); free(vals); prog_free(&p); return NULL; }

    nl_fp_clear();
    bool bail = false;
    size_t done = 0;
    for (size_t i = 0; i < n; i++) {
        double r = numprog_run(&p, &vals[i], stack);
        if (!isfinite(r)) { bail = true; break; }
        if (packed) pbuf[i] = r;
        else if (!as_scan) { out[i] = expr_new_real(r); done++; }
    }
    free(stack);
    free(vals);
    prog_free(&p);
    if (bail || nl_fp_raised()) {
        for (size_t i = 0; i < done; i++) expr_free(out[i]);
        free(out);
        if (packed) expr_free(packed);
        return NULL;
    }
    if (as_scan) return expr_new_symbol(SYM_Null);
    if (packed) return packed;
    /* A packed source always has the List head, and always takes the buffer path
     * above unless ndbuild_open declined (packing off, or under the threshold) --
     * in which case the result is a plain List of that head. */
    Expr* head = packed_src ? expr_new_symbol(SYM_List)
                            : expr_copy(expr->data.function.head);
    Expr* result = expr_new_function(head, out, n);
    free(out);
    return result;
}

Expr* numloop_map(const Expr* f, const Expr* expr) {
    if (nl_ruled(f, NULL, NULL)) return NULL;
    return numloop_map_impl(f, expr, false);
}

/* Scan[f, expr] answers Null and exists for f's side effects -- of which a
 * numeric-closed body has none, so the loop below is observably a no-op and
 * could in principle be skipped outright. It is run anyway, because the ONE
 * thing the interpreter would still do is stop at a non-finite element (where
 * it goes complex, or divides by zero); running the compiled body keeps that
 * boundary exactly where the interpreter puts it, and hands those cases back. */
Expr* numloop_scan(const Expr* f, const Expr* expr) {
    if (nl_ruled(f, NULL, NULL)) return NULL;
    return numloop_map_impl(f, expr, true);
}

/* ========================================================================
 *  Imperative loop bodies as numeric assignment blocks
 *
 *  Do / For / While bodies compile as a *block* of assignments -- a single
 *  Set[v, e], or a CompoundExpression Set[v1,e1]; Set[v2,e2]; ... All mutated
 *  variables share one double register file and statements run in order each
 *  iteration, so later statements observe earlier updates (e.g.
 *  `x = 3.5 x (1-x); y = 4 x; x = y/4`). Read-only symbols with a fixed real
 *  value fold to constants; a symbolic operand, a non-Set statement, or a
 *  variable read before it is assigned makes compilation bail to the
 *  interpreter.
 * ==================================================================== */

#define NUMBLOCK_MAXVARS  16
#define NUMBLOCK_MAXSTMTS 32

typedef struct {
    bool     quots_settled;               /* prog_settle decided every quotient */
    uint32_t entry_inexact, entry_integer;  /* the variables' types when a pass starts */
    const char* names[NUMBLOCK_MAXVARS];
    const Expr* syms[NUMBLOCK_MAXVARS];   /* bare-symbol Expr, for writeback */
    bool   assigned[NUMBLOCK_MAXVARS];    /* written by some statement */
    bool   defined[NUMBLOCK_MAXVARS];     /* has a value at the current point */
    bool   seeded[NUMBLOCK_MAXVARS];      /* had a machine-real initial value */
    double regs[NUMBLOCK_MAXVARS];
    size_t nvars;
    int    counter_idx;                   /* loop-counter var index, or -1 */

    NumProg progs[NUMBLOCK_MAXSTMTS];
    int     lhs[NUMBLOCK_MAXSTMTS];
    size_t  nstmts;
    size_t  max_stack;
    bool    forces_real;
    /* Some assigned variable is not provably inexact at the end of a pass
     * (numblock_types): the double VM, which writes every assigned variable
     * back as a Real, would turn the interpreter's exact answer inexact. */
    bool    exact_assigned;
    int64_t steps;                        /* passes run by numblock_step */
    /* Exact-integer registers (numblock_types): an assigned variable that is
     * not provably inexact but provably stays an Integer -- an integral seed,
     * and every statement assigning it reads only such variables and the
     * (integer) counter -- runs its statements on the int64 VM, mirrored into
     * regs[] for the Real statements that read it, and is written back as an
     * Integer.  int64 overflow, a division, a transcendental or a fractional
     * constant fails the step, and the loop bails to the interpreter before
     * any writeback.  So y = y + 1 beside x = x + 1. keeps the loop compiled
     * and y exact (audit While#1, For#3, without the interpreter cliff). */
    bool    int_reg[NUMBLOCK_MAXVARS];
    bool    any_int;
    int64_t iregs[NUMBLOCK_MAXVARS];
    int64_t* istack;                      /* max_stack int64 slots, if any_int */

    /* Array mode (all block variables are same-shape float64 NDArrays): the
     * compiled scalar bytecode is run per element over these flat buffers,
     * fusing the whole element-wise map with no intermediate array temporaries. */
    bool     is_array;
    double*  abuf[NUMBLOCK_MAXVARS];       /* owned float64 buffer per var */
    size_t   nelem;                        /* element count (all vars) */
    int      arr_rank;
    int64_t  arr_dims[8];                  /* shape for writeback */
    /* Read-only float64 arrays (scalar mode): a global packed List / NDArray
     * read as Part[a, i1..iR] in a statement, with a held reference for the
     * loop's duration.  The block never assigns them (every LHS is a block
     * variable and these are not), so the buffer cannot change under it. */
    Expr*       ro_arr[4];
    const char* ro_names[4];
    int         ro_rank[4];
    size_t      nro;
    ArrCtx      ro_ac;
    uint8_t  arr_present;                  /* presentation written back: NDArray[...]
                                            * if any seed is a visible NDArray, else a
                                            * packed List (the interpreter's
                                            * most-visible-wins join, nd_present_src2) */
} NumBlock;

static void numblock_free(NumBlock* b) {
    for (size_t i = 0; i < b->nro; i++) { expr_free(b->ro_arr[i]); b->ro_arr[i] = NULL; }
    b->nro = 0;
    for (size_t i = 0; i < b->nstmts; i++) prog_free(&b->progs[i]);
    b->nstmts = 0;
    free(b->istack);
    b->istack = NULL;
    if (b->is_array)
        for (size_t i = 0; i < b->nvars; i++) { free(b->abuf[i]); b->abuf[i] = NULL; }
}

static int nb_var(NumBlock* b, const char* name, const Expr* sym) {
    for (size_t i = 0; i < b->nvars; i++)
        if (b->names[i] == name) return (int)i;
    if (b->nvars >= NUMBLOCK_MAXVARS) return -1;
    size_t i = b->nvars++;
    b->names[i] = name; b->syms[i] = sym;
    b->assigned[i] = b->defined[i] = b->seeded[i] = false;
    b->regs[i] = 0.0;
    return (int)i;
}

/* Recognise Set[sym, rhs] with sym a bare symbol. */
static bool stmt_is_set(const Expr* s, const Expr** sym, const Expr** rhs) {
    if (s->type != EXPR_FUNCTION ||
        s->data.function.head->type != EXPR_SYMBOL ||
        s->data.function.head->data.symbol.name != SYM_Set ||
        s->data.function.arg_count != 2 ||
        s->data.function.args[0]->type != EXPR_SYMBOL)
        return false;
    *sym = s->data.function.args[0];
    *rhs = s->data.function.args[1];
    return true;
}

/* Recognise a block statement that assigns a bare symbol: Set[sym, rhs], or a
 * compound assignment read as the Set it performs --
 *   AddTo[x, e]       x += e   ->  x = x + e
 *   SubtractFrom[x,e] x -= e   ->  x = x + (-1) e   (negation is exact, so the
 *                                                   double is x - e bit for bit)
 *   TimesBy[x, e]     x *= e   ->  x = x e
 *   Increment / PreIncrement   ->  x = x + 1
 *   Decrement / PreDecrement   ->  x = x - 1
 * A statement's value is never read (Do/For/While return Null), so x++ and
 * ++x agree.  DivideBy is left out: the interpreter divides, and x (1/e) is not
 * x/e bit for bit.  The rewritten right-hand side is built here and returned in
 * *owned (NULL for a plain Set); the caller frees it once the statement's
 * bytecode is built.  An unbound x makes the rewritten RHS read an undefined
 * variable, so the block bails exactly as the Set spelling would, and the
 * interpreter reports AddTo::rvalue itself. */
static bool stmt_assign(const Expr* s, const Expr** sym, const Expr** rhs, Expr** owned) {
    *owned = NULL;
    if (stmt_is_set(s, sym, rhs)) return true;
    if (s->type != EXPR_FUNCTION ||
        s->data.function.head->type != EXPR_SYMBOL ||
        s->data.function.arg_count < 1 ||
        s->data.function.args[0]->type != EXPR_SYMBOL)
        return false;
    const char* h = s->data.function.head->data.symbol.name;
    size_t argc = s->data.function.arg_count;
    const Expr* x = s->data.function.args[0];
    Expr* r = NULL;
    if (argc == 2 && (h == SYM_AddTo || h == SYM_SubtractFrom || h == SYM_TimesBy)) {
        Expr* e = expr_copy((Expr*)s->data.function.args[1]);
        if (h == SYM_SubtractFrom) {
            Expr* t[2] = { expr_new_integer(-1), e };
            e = expr_new_function(expr_new_symbol(SYM_Times), t, 2);
        }
        Expr* a[2] = { expr_copy((Expr*)x), e };
        r = expr_new_function(expr_new_symbol(h == SYM_TimesBy ? SYM_Times : SYM_Plus), a, 2);
    } else if (argc == 1 && (h == SYM_Increment || h == SYM_PreIncrement ||
                             h == SYM_Decrement || h == SYM_PreDecrement)) {
        int64_t d = (h == SYM_Increment || h == SYM_PreIncrement) ? 1 : -1;
        Expr* a[2] = { expr_copy((Expr*)x), expr_new_integer(d) };
        r = expr_new_function(expr_new_symbol(SYM_Plus), a, 2);
    } else {
        return false;
    }
    *sym = x; *rhs = r; *owned = r;
    return true;
}

/* The right-hand sides stmt_assign built for one block, freed together. */
typedef struct { Expr* e[NUMBLOCK_MAXSTMTS]; size_t n; } NlOwned;
static void nl_owned_free(NlOwned* o) {
    for (size_t i = 0; i < o->n; i++) expr_free(o->e[i]);
    o->n = 0;
}

/* An integral double is an exact int64 seed below 2^53 (numblock_types). */
#define NL_I64_SEED_MAX 9007199254740992.0

/* The current value of a global bare symbol when it is a float64 NDArray
 * (a packed List or a visible NDArray) of rank `rank`: its plain OwnValue only,
 * read without evaluating (a delayed or conditional OwnValue does not count). */
static Expr* nb_global_f64_array(const char* name, int rank) {
    for (Rule* r = symtab_get_own_values(name); r; r = r->next) {
        if (!r->pattern || r->pattern->type != EXPR_SYMBOL) continue;
        if (r->pattern->data.symbol.name != name) continue;
        if (r->scoped_cond) return NULL;      /* a guarded value: not a plain one */
        Expr* v = r->replacement;
        if (v && is_f64_ndarray(v) && v->data.ndarray.rank == rank) return v;
        return NULL;
    }
    return NULL;
}

/* Register every global array read Part[a, i1..iR] in `e` (a not a block
 * variable) as a read-only array of the block.  False when more than four
 * distinct arrays are read -- the read then stays unresolved and the block
 * bails as before. */
static bool nb_collect_ro(NumBlock* b, const Expr* e) {
    if (e->type != EXPR_FUNCTION) return true;
    if (e->data.function.head->type == EXPR_SYMBOL &&
        e->data.function.head->data.symbol.name == SYM_Part &&
        e->data.function.arg_count >= 2 &&
        e->data.function.args[0]->type == EXPR_SYMBOL) {
        const char* nm = e->data.function.args[0]->data.symbol.name;
        int rank = (int)e->data.function.arg_count - 1;
        bool known = false;
        for (size_t i = 0; i < b->nvars; i++) if (b->names[i] == nm) known = true;
        for (size_t i = 0; i < b->nro; i++) if (b->ro_names[i] == nm) known = true;
        if (!known && rank <= 8) {
            Expr* a = nb_global_f64_array(nm, rank);
            if (a) {
                if (b->nro >= 4) return false;
                size_t k = b->nro++;
                b->ro_arr[k] = expr_copy(a);            /* held for the loop */
                b->ro_names[k] = nm;
                b->ro_rank[k] = rank;
                b->ro_ac.buf[k] = (double*)b->ro_arr[k]->data.ndarray.data;
                b->ro_ac.rank[k] = rank;
                b->ro_ac.dims[k] = b->ro_arr[k]->data.ndarray.dims;
                b->ro_ac.count = b->nro;
            }
        }
    }
    for (size_t i = 0; i < e->data.function.arg_count; i++)
        if (!nb_collect_ro(b, e->data.function.args[i])) return false;
    return true;
}

/* Does `e` read one of the block's read-only arrays?  Such a read is a machine
 * Real -- an inexact leaf for numblock_types. */
static bool nb_reads_ro(const NumBlock* b, const Expr* e) {
    if (b->nro == 0 || e->type != EXPR_FUNCTION) return false;
    if (e->data.function.head->type == EXPR_SYMBOL &&
        e->data.function.head->data.symbol.name == SYM_Part &&
        e->data.function.arg_count >= 2 &&
        e->data.function.args[0]->type == EXPR_SYMBOL)
        for (size_t i = 0; i < b->nro; i++)
            if (b->ro_names[i] == e->data.function.args[0]->data.symbol.name) return true;
    for (size_t i = 0; i < e->data.function.arg_count; i++)
        if (nb_reads_ro(b, e->data.function.args[i])) return true;
    return false;
}

/* Bit i set for every block variable i the expression `e` reads. */
static void nb_reads(const Expr* e, const NumBlock* b, uint32_t* mask) {
    if (e->type == EXPR_SYMBOL) {
        for (size_t i = 0; i < b->nvars; i++)
            if (b->names[i] == e->data.symbol.name) { *mask |= UINT32_C(1) << i; return; }
        return;
    }
    if (e->type != EXPR_FUNCTION) return;
    nb_reads(e->data.function.head, b, mask);
    for (size_t i = 0; i < e->data.function.arg_count; i++)
        nb_reads(e->data.function.args[i], b, mask);
}

/* Which assigned variables are PROVABLY inexact after a pass, as the
 * interpreter computes them?  A statement's value is inexact when its
 * right-hand side has an inexact leaf or reads a variable that is inexact at
 * that point: one assigned earlier in the pass reads that statement's value;
 * a loop-carried one (not yet assigned in the pass) is the seed on the first
 * pass and its last assignment after, so it is inexact only when both are.
 * A must-analysis over the loop, iterated down from "all inexact" to the
 * fixed point.  Anything not proven inexact sets b->exact_assigned: y = 0;
 * While[x < 3., x = x + 1.; y = y + 1] must leave y the Integer 2, and
 * x = 2.5; For[i = 0, i < 3, i++, x = i] the Integer 2 (audit While#1,
 * For#3). */
static void numblock_types(NumBlock* b, const Expr* const* rhs, const int* lhs, size_t ns,
                           const bool* seed_inexact, const bool* seed_integer) {
    uint32_t reads[NUMBLOCK_MAXSTMTS];
    bool leaf[NUMBLOCK_MAXSTMTS];
    int last[NUMBLOCK_MAXVARS];
    for (size_t v = 0; v < b->nvars; v++) last[v] = -1;
    for (size_t i = 0; i < ns; i++) {
        reads[i] = 0;
        nb_reads(rhs[i], b, &reads[i]);
        leaf[i] = has_inexact_leaf(rhs[i]) || nb_reads_ro(b, rhs[i]);
        last[lhs[i]] = (int)i;
    }
    bool fin[NUMBLOCK_MAXVARS];           /* inexact at the end of a pass */
    for (size_t v = 0; v < b->nvars; v++) fin[v] = true;
    bool val[NUMBLOCK_MAXSTMTS];
    uint32_t at[NUMBLOCK_MAXSTMTS];       /* the variables inexact at statement i */
    for (bool changed = true; changed; ) {
        changed = false;
        bool cur[NUMBLOCK_MAXVARS];
        for (size_t v = 0; v < b->nvars; v++) {
            cur[v] = seed_inexact[v] && (last[v] < 0 || fin[v]);
        }
        for (size_t i = 0; i < ns; i++) {
            at[i] = 0;
            for (size_t v = 0; v < b->nvars; v++) if (cur[v]) at[i] |= UINT32_C(1) << v;
            bool r = leaf[i];
            for (size_t v = 0; v < b->nvars && !r; v++)
                if ((reads[i] >> v) & 1u) r = cur[v];
            val[i] = r;
            cur[lhs[i]] = r;
        }
        for (size_t v = 0; v < b->nvars; v++) {
            bool f = last[v] >= 0 ? val[last[v]] : fin[v];
            if (f != fin[v]) { fin[v] = f; changed = true; }
        }
    }
    /* Exact-integer candidates: every assigned variable not proven inexact
     * whose seed (if it has one) is an integer a double holds exactly.  Then
     * drop, to a fixed point, any whose assigning statements read a variable
     * that is neither the counter nor a candidate: its int64 register would
     * read a mirror that is not exact. */
    bool ok[NUMBLOCK_MAXVARS];
    for (size_t v = 0; v < b->nvars; v++) {
        ok[v] = false;
        if (!b->assigned[v] || fin[v]) continue;
        double r = b->regs[v];
        ok[v] = !b->seeded[v] ||
                (!seed_inexact[v] && r == rint(r) && fabs(r) <= NL_I64_SEED_MAX);
    }
    for (bool changed = true; changed; ) {
        changed = false;
        for (size_t i = 0; i < ns; i++) {
            if (!ok[lhs[i]]) continue;
            for (size_t v = 0; v < b->nvars; v++) {
                if (!((reads[i] >> v) & 1u)) continue;
                if ((int)v == b->counter_idx || ok[v]) continue;
                ok[lhs[i]] = false; changed = true; break;
            }
        }
    }
    b->exact_assigned = false;
    b->any_int = false;
    for (size_t v = 0; v < b->nvars; v++) {
        b->int_reg[v] = ok[v];
        if (ok[v]) {
            b->any_int = true;
            b->iregs[v] = b->seeded[v] ? (int64_t)b->regs[v] : 0;
        } else if (b->assigned[v] && !fin[v]) {
            b->exact_assigned = true;
        }
    }
    /* Exact Integers on every pass: the counter, the int64 registers, and an
     * unassigned variable seeded with one. */
    uint32_t exi = 0;
    for (size_t v = 0; v < b->nvars; v++)
        if ((int)v == b->counter_idx || ok[v] ||
            (!b->assigned[v] && b->seeded[v] && seed_integer[v])) exi |= UINT32_C(1) << v;
    b->quots_settled = true;
    for (size_t i = 0; i < ns; i++)
        if (!prog_settle(&b->progs[i], at[i], exi & ~at[i], 0)) b->quots_settled = false;
    b->entry_inexact = ns ? at[0] : 0;
    b->entry_integer = exi & ~b->entry_inexact;
}

/* Build a compiled block from an imperative body. counter_sym (or NULL) names a
 * loop-managed variable seeded to counter_seed; it may be read but not assigned
 * by the block. Returns true on success (caller must numblock_free). */
static bool numblock_build(NumBlock* b, const Expr* body,
                           const Expr* counter_sym, double counter_seed) {
    memset(b, 0, sizeof(*b));
    b->counter_idx = -1;

    if (counter_sym) {
        b->counter_idx = nb_var(b, counter_sym->data.symbol.name, counter_sym);
        b->defined[b->counter_idx] = b->seeded[b->counter_idx] = true;
        b->regs[b->counter_idx] = counter_seed;
    }

    /* Flatten the body into statements (a CompoundExpression, else a single). */
    const Expr* stmts[NUMBLOCK_MAXSTMTS];
    size_t ns = 0;
    if (body->type == EXPR_FUNCTION &&
        body->data.function.head->type == EXPR_SYMBOL &&
        body->data.function.head->data.symbol.name == SYM_CompoundExpression) {
        for (size_t i = 0; i < body->data.function.arg_count; i++) {
            const Expr* a = body->data.function.args[i];
            if (a->type == EXPR_SYMBOL && a->data.symbol.name == SYM_Null) continue;
            if (ns >= NUMBLOCK_MAXSTMTS) return false;
            stmts[ns++] = a;
        }
    } else {
        stmts[ns++] = body;
    }
    if (ns == 0) return false;

    /* Pass 1: every statement must be an assignment; register its LHS variable. */
    const Expr* rhs_of[NUMBLOCK_MAXSTMTS];
    int         lhs_of[NUMBLOCK_MAXSTMTS];
    NlOwned     own = { { NULL }, 0 };   /* rewritten compound-assignment RHSs */
    for (size_t i = 0; i < ns; i++) {
        const Expr *sym, *rhs;
        Expr* o;
        if (!stmt_assign(stmts[i], &sym, &rhs, &o)) { nl_owned_free(&own); return false; }
        if (o) own.e[own.n++] = o;
        int vi = nb_var(b, sym->data.symbol.name, sym);
        if (vi < 0 || vi == b->counter_idx) {          /* table full / assigns counter */
            nl_owned_free(&own);
            return false;
        }
        b->assigned[vi] = true;
        lhs_of[i] = vi;
        rhs_of[i] = rhs;
    }

    /* Seed assigned variables from their current OwnValues (the loop-carried
     * initial value). A var that fails to seed stays undefined until it is first
     * assigned; reading it earlier makes pass 2 bail. */
    bool seed_inexact[NUMBLOCK_MAXVARS] = { false };
    bool seed_integer[NUMBLOCK_MAXVARS] = { false };
    for (size_t i = 0; i < b->nvars; i++) {
        if ((int)i == b->counter_idx) continue;
        double v; bool inexact = false;
        if (seed_from_symbol(b->syms[i], &v, &inexact)) {
            b->regs[i] = v;
            b->defined[i] = b->seeded[i] = true;
            if (inexact) b->forces_real = true;
            seed_inexact[i] = inexact;
            seed_integer[i] = !inexact && v == rint(v);
        }
    }

    /* Global float64 arrays read by index become read-only block arrays
     * (review P1.6: Do[s = s + v[[i]]^2, ...] over a packed v ran in the
     * interpreter at ~1200 ns/iteration). */
    for (size_t i = 0; i < ns; i++)
        if (!nb_collect_ro(b, rhs_of[i])) {
            numblock_free(b); nl_owned_free(&own); return false;
        }

    /* Pass 2: compile each statement in order over the currently-defined vars.
     * A read of a not-yet-defined variable does not resolve, so it const-folds
     * and bails. After compiling, the LHS becomes defined for later statements. */
    VarCtx vc = { .var_names = b->names, .nvars = b->nvars,
                  .slot_var = false, .defined = b->defined,
                  .arr_names = b->nro ? b->ro_names : NULL, .arr_rank = b->ro_rank,
                  .narr = b->nro };
    for (size_t i = 0; i < ns; i++) {
        if (has_inexact_leaf(rhs_of[i]) || nb_reads_ro(b, rhs_of[i])) b->forces_real = true;
        if (!numprog_compile(&b->progs[i], rhs_of[i], &vc)) {
            b->nstmts = i;             /* only [0,i) were compiled */
            numblock_free(b);
            nl_owned_free(&own);
            return false;
        }
        if (b->progs[i].max_stack > b->max_stack) b->max_stack = b->progs[i].max_stack;
        b->lhs[i] = lhs_of[i];
        b->defined[lhs_of[i]] = true;
    }
    b->nstmts = ns;
    if (b->max_stack == 0) b->max_stack = 1;
    numblock_types(b, rhs_of, lhs_of, ns, seed_inexact, seed_integer);
    if (!b->quots_settled) { numblock_free(b); nl_owned_free(&own); return false; }
    nl_owned_free(&own);               /* the bytecode no longer needs them */
    if (b->any_int) {
        b->istack = malloc(b->max_stack * sizeof(int64_t));
        if (!b->istack) { numblock_free(b); return false; }
    }
    return true;
}

/* Run one pass of the block, updating regs in place. Returns false on a
 * non-finite result (the caller then bails to the interpreter). */
static bool numprog_run_i64(const NumProg* p, const int64_t* regs,
                            int64_t* stack, int64_t* out);

/* Every 1024th loop step asks whether a Ctrl-C, TimeConstrained deadline or
 * MemoryConstrained trip is pending (tc_deadline_passed).  A step that says
 * so fails, the loop bails before any writeback, and the interpreter re-runs
 * it -- whose first evaluation step raises the Abort[] / timeout.  Before
 * v0.7633 these loops never polled, so Ctrl-C could not stop a long one short
 * of killing the session (review P1.8c).  numloop runs on the main thread
 * only, so one counter serves every loop. */
static unsigned g_nl_steps = 0;
/* Set when a step failed because a stop was requested (not a non-finite
 * value): the loop's variables then hold the state after the last complete
 * iteration, which the drivers write back before ending with the abort --
 * the interpreter, stopped there, leaves them part-way too.  Before, they
 * bailed with nothing written and the interpreter's re-run aborted at its
 * first step: s = 0; TimeConstrained[Do[s += 1, {i, 10^10}], .5] left s = 0. */
static bool g_nl_stopped = false;
static bool nl_stop_requested(void) {
    if ((++g_nl_steps & 1023u) == 0 && tc_deadline_passed()) { g_nl_stopped = true; return true; }
    return false;
}
/* End a stopped loop as the interpreter would: with the abort, never NULL
 * (NULL re-runs the loop in the interpreter from the start). */
static Expr* nl_interrupted(void) {
    g_nl_stopped = false;
    tc_note_deadline();
    Expr* ab = expr_new_function(expr_new_symbol(SYM_Abort), NULL, 0);
    Expr* r = evaluate(ab);
    expr_free(ab);
    return r;
}

static bool numblock_step(NumBlock* b, double* stack) {
    if (nl_stop_requested()) return false;
    if (b->any_int && b->counter_idx >= 0) {
        /* The counter is an integer in every caller; mirror it for the int64
         * statements (past 2^53 its double is no longer exact). */
        double c = b->regs[b->counter_idx];
        if (!(fabs(c) <= NL_I64_SEED_MAX)) return false;
        b->iregs[b->counter_idx] = (int64_t)c;
    }
    for (size_t i = 0; i < b->nstmts; i++) {
        int l = b->lhs[i];
        if (b->int_reg[l]) {
            int64_t iv;
            if (!numprog_run_i64(&b->progs[i], b->iregs, b->istack, &iv)) return false;
            b->iregs[l] = iv;
            b->regs[l] = (double)iv;   /* as a Real statement reads an Integer */
            continue;
        }
        double v = numprog_run_ac(&b->progs[i], b->regs, stack, b->nro ? &b->ro_ac : NULL);
        if (!isfinite(v)) return false;
        b->regs[l] = v;
    }
    b->steps++;
    return true;
}

/* Write every assigned variable's final value back to its OwnValue: an
 * exact-integer register as an Integer, every other one as a Real.
 * After no pass at all the variables keep the values they had (an exact seed
 * written back as a Real would change its type). */
static void numblock_writeback(NumBlock* b) {
    if (b->steps == 0) return;
    for (size_t i = 0; i < b->nvars; i++)
        if (b->assigned[i])
            writeback_symbol(b->syms[i], b->int_reg[i] ? expr_new_integer(b->iregs[i])
                                                       : expr_new_real(b->regs[i]));
}

/* ---- int64 execution of a scalar block (exact-integer loops) -----------
 *
 * The double VM cannot run an exact-integer loop such as Do[s = s + i, {i, n}]
 * with `s` seeded to the exact Integer 0: its result would be a Real where the
 * interpreter gives an Integer, and it cannot see the overflow into a bignum
 * that the interpreter handles by promoting to GMP. So a block with no inexact
 * leaf (forces_real == false) used to bail straight to the interpreter.
 *
 * When every operation is integer-closed the SAME compiled bytecode runs in
 * int64 with overflow-checked arithmetic: exact by construction, and on the
 * first overflow -- or the first op that is not integer-closed (a division,
 * a transcendental, a non-integer constant) -- the whole attempt bails and the
 * interpreter re-runs from untouched state. So the answer is always the
 * interpreter's, exactly as an explicit Compile[] of an _Integer body behaves,
 * overflow-then-fall-back included. The addition is strictly a fast path: a
 * block that reaches here already had the interpreter as its only outcome. */

/* Widest double that is an exact integer (2^53). A constant beyond it cannot be
 * recovered losslessly, so the int64 run declines rather than guess. */
#define NL_I64_CONST_MAX 9007199254740992.0

/* Run one statement program in int64. Returns true on success (*out set);
 * false means the computation is not exact-integer -- overflow, division, a
 * transcendental, an array load, or an out-of-range / non-integer constant --
 * and the caller abandons the int64 attempt for the interpreter. */
static bool numprog_run_i64(const NumProg* p, const int64_t* regs,
                            int64_t* stack, int64_t* out) {
    size_t sp = 0;
    const NInsn* c = p->code;
    for (size_t i = 0; i < p->ncode; i++) {
        switch (c[i].op) {
            case OP_CONST: {
                double d = p->consts[c[i].a];
                /* Only an exact, in-range integer constant is representable. A
                 * folded rational (1/2 -> 0.5) is fractional and rejected here,
                 * which is what makes an exact-rational loop decline. */
                if (!isfinite(d) || d != rint(d)
                    || d < -NL_I64_CONST_MAX || d > NL_I64_CONST_MAX)
                    return false;
                stack[sp++] = (int64_t)d;
                break;
            }
            case OP_VAR: stack[sp++] = regs[c[i].a]; break;
            case OP_ADD: { int64_t b = stack[--sp], a = stack[--sp], r;
                           if (ci_add_i64(a, b, &r)) return false;
                           stack[sp++] = r; break; }
            case OP_SUB: { int64_t b = stack[--sp], a = stack[--sp], r;
                           if (ci_sub_i64(a, b, &r)) return false;
                           stack[sp++] = r; break; }
            case OP_MUL: { int64_t b = stack[--sp], a = stack[--sp], r;
                           if (ci_mul_i64(a, b, &r)) return false;
                           stack[sp++] = r; break; }
            case OP_NEG: { int64_t a = stack[--sp], r;
                           if (ci_neg_i64(a, &r)) return false;
                           stack[sp++] = r; break; }
            case OP_ABS: { int64_t a = stack[--sp], r;
                           if (ci_abs_i64(a, &r)) return false;
                           stack[sp++] = r; break; }
            case OP_POW: { int64_t e = stack[--sp], b = stack[--sp], r;
                           if (e < 0) return false;   /* 1/b^|e| is a Rational */
                           /* 0^0 is Indeterminate (Power::indet), never 1:
                            * ci_powi_i64 answers 1, and Do[s += 0^i, {i, 0, n}]
                            * summed it (adversarial round 3) */
                           if (e == 0 && b == 0) return false;
                           if (ci_powi_i64(b, e, &r)) return false;
                           stack[sp++] = r; break; }
            /* OP_DIV is a Rational unless it divides evenly, and the interpreter
             * returns that exact Rational; OP_SIN..OP_ARCTAN / OP_SQRT / OP_LOG /
             * OP_EXP leave the integers; OP_LOAD reads a float64 buffer. All of
             * them mean "not an exact-integer loop" -- decline. */
            default: return false;
        }
    }
    *out = stack[sp - 1];
    return true;
}

/* Seed int64 registers from the block variables' integer OwnValues. Returns
 * false if any seeded variable is not a plain machine Integer -- a BigInt or
 * Rational seed cannot be trusted to int64, so the interpreter runs instead. An
 * assigned-before-read temporary has no seed and starts at 0; pass 2 guarantees
 * it is written before it is read, so that 0 is never observed. */
static bool numblock_seed_i64(const NumBlock* b, int64_t* iregs) {
    for (size_t i = 0; i < b->nvars; i++) {
        iregs[i] = 0;
        if ((int)i == b->counter_idx) continue;   /* set per iteration */
        if (!b->seeded[i]) continue;              /* temporary: starts 0 */
        Expr* cur = evaluate((Expr*)b->syms[i]);
        bool ok = cur && cur->type == EXPR_INTEGER;
        if (ok) iregs[i] = cur->data.integer;
        expr_free(cur);
        if (!ok) return false;
    }
    return true;
}

/* Run one pass of the block in int64. Returns false (decline) on the first
 * statement that is not exact-integer. */
static bool numblock_step_i64(const NumBlock* b, int64_t* iregs, int64_t* stack) {
    if (nl_stop_requested()) return false;
    for (size_t i = 0; i < b->nstmts; i++) {
        int64_t v;
        if (!numprog_run_i64(&b->progs[i], iregs, stack, &v)) return false;
        iregs[b->lhs[i]] = v;
    }
    return true;
}

/* Write every assigned variable's final int64 value back as an exact Integer. */
static void numblock_writeback_i64(const NumBlock* b, const int64_t* iregs) {
    for (size_t i = 0; i < b->nvars; i++)
        if (b->assigned[i])
            writeback_symbol(b->syms[i], expr_new_integer(iregs[i]));
}

/* ---- Array-mode block: all variables are same-shape float64 NDArrays ---- */

/* Build an array block from an imperative body (no loop counter). Every LHS
 * variable must currently hold a float64 NDArray of one common shape (or be an
 * assigned-before-read temporary, which gets a zero buffer of that shape).
 * Read-only operands must be scalar constants. Returns false (so the caller can
 * try the scalar path or the interpreter) when the body is not such a loop. */
static bool numblock_build_array(NumBlock* b, const Expr* body) {
    memset(b, 0, sizeof(*b));
    b->counter_idx = -1;

    const Expr* stmts[NUMBLOCK_MAXSTMTS];
    size_t ns = 0;
    if (body->type == EXPR_FUNCTION &&
        body->data.function.head->type == EXPR_SYMBOL &&
        body->data.function.head->data.symbol.name == SYM_CompoundExpression) {
        for (size_t i = 0; i < body->data.function.arg_count; i++) {
            const Expr* a = body->data.function.args[i];
            if (a->type == EXPR_SYMBOL && a->data.symbol.name == SYM_Null) continue;
            if (ns >= NUMBLOCK_MAXSTMTS) return false;
            stmts[ns++] = a;
        }
    } else {
        stmts[ns++] = body;
    }
    if (ns == 0) return false;

    const Expr* rhs_of[NUMBLOCK_MAXSTMTS];
    int         lhs_of[NUMBLOCK_MAXSTMTS];
    NlOwned     own = { { NULL }, 0 };   /* rewritten compound-assignment RHSs */
    for (size_t i = 0; i < ns; i++) {
        const Expr *sym, *rhs;
        Expr* o;
        if (!stmt_assign(stmts[i], &sym, &rhs, &o)) { nl_owned_free(&own); return false; }
        if (o) own.e[own.n++] = o;
        int vi = nb_var(b, sym->data.symbol.name, sym);
        if (vi < 0) { nl_owned_free(&own); return false; }
        b->assigned[vi] = true;
        lhs_of[i] = vi; rhs_of[i] = rhs;
    }

    /* Seed variables from their current values, establishing the common shape.
     * At least one variable must be a small float64 NDArray for this to be an
     * array loop; the rest must match its shape (or be undefined temporaries). */
    bool have_shape = false, have_shape_seen_any = false;
    for (size_t i = 0; i < b->nvars; i++) {
        Expr* cur = evaluate((Expr*)b->syms[i]);
        if (is_f64_ndarray(cur)) {
            size_t Ni = nd_elem_count(cur);
            if (!have_shape) {
                if (Ni == 0 || Ni > NUMLOOP_ARRAY_MAX_ELEMS ||
                    cur->data.ndarray.rank > 8) { expr_free(cur); goto fail; }
                b->nelem = Ni;
                b->arr_rank = cur->data.ndarray.rank;
                memcpy(b->arr_dims, cur->data.ndarray.dims,
                       sizeof(int64_t) * (size_t)b->arr_rank);
                have_shape = true;
            } else if (Ni != b->nelem) { expr_free(cur); goto fail; }
            if (!have_shape_seen_any) { b->arr_present = NDA_HEAD_LIST; have_shape_seen_any = true; }
            if (cur->data.ndarray.present_as == NDA_HEAD_NDARRAY) b->arr_present = NDA_HEAD_NDARRAY;
            b->abuf[i] = malloc(b->nelem * sizeof(double));
            if (!b->abuf[i]) { expr_free(cur); goto fail; }
            memcpy(b->abuf[i], cur->data.ndarray.data, b->nelem * sizeof(double));
            b->defined[i] = b->seeded[i] = true;
        } else if (cur && cur != b->syms[i] && cur->type != EXPR_SYMBOL) {
            /* a bound non-array value (e.g. a scalar) cannot mix into an array
             * block -- decline so the scalar path / interpreter handles it. */
            expr_free(cur);
            goto fail;
        }
        /* else: unbound -> an assigned-before-read temporary (buffer below). */
        expr_free(cur);
    }
    if (!have_shape) goto fail;   /* no array variable -> not an array loop */

    /* Allocate zero buffers for undefined temporaries now that the shape is known. */
    for (size_t i = 0; i < b->nvars; i++) {
        if (!b->abuf[i]) {
            b->abuf[i] = calloc(b->nelem, sizeof(double));
            if (!b->abuf[i]) goto fail;
        }
    }

    b->is_array = true;
    b->forces_real = true;   /* NDArrays are always inexact */

    /* Compile each statement over the array variables (a read-only array operand
     * doesn't resolve as a var and won't const-fold, so it bails here). */
    VarCtx vc = { .var_names = b->names, .nvars = b->nvars,
                  .slot_var = false, .defined = b->defined };
    for (size_t i = 0; i < ns; i++) {
        if (!numprog_compile(&b->progs[i], rhs_of[i], &vc)) {
            b->nstmts = i;
            numblock_free(b);
            nl_owned_free(&own);
            return false;
        }
        if (b->progs[i].max_stack > b->max_stack) b->max_stack = b->progs[i].max_stack;
        b->lhs[i] = lhs_of[i];
        b->defined[lhs_of[i]] = true;
    }
    b->nstmts = ns;
    for (size_t i = 0; i < ns; i++) (void)prog_settle(&b->progs[i], ~UINT32_C(0), 0, 0);
    if (b->max_stack == 0) b->max_stack = 1;
    nl_owned_free(&own);
    return true;

fail:
    b->is_array = true;   /* so numblock_free releases any abuf already taken */
    numblock_free(b);
    nl_owned_free(&own);
    return false;
}

/* Run one pass of the array block: fuse all statements over one traversal of the
 * element index, updating buffers in place (element-local, so safe). Returns
 * false on a non-finite result. `elem` is a scratch register file of nvars. */
static bool numblock_step_array(NumBlock* b, double* elem, double* stack) {
    if (nl_stop_requested()) return false;
    for (size_t k = 0; k < b->nelem; k++) {
        for (size_t i = 0; i < b->nvars; i++) elem[i] = b->abuf[i][k];
        for (size_t s = 0; s < b->nstmts; s++) {
            double v = numprog_run(&b->progs[s], elem, stack);
            if (!isfinite(v)) return false;
            elem[b->lhs[s]] = v;
            b->abuf[b->lhs[s]][k] = v;
        }
    }
    return true;
}

/* Write each assigned variable's final buffer back as a float64 NDArray. The
 * buffer's ownership transfers to the new NDArray, so it is not freed here. */
static void numblock_writeback_array(NumBlock* b) {
    for (size_t i = 0; i < b->nvars; i++) {
        if (!b->assigned[i]) continue;
        Expr* nd = expr_new_ndarray_raw(b->arr_rank, b->arr_dims, b->abuf[i], NDT_FLOAT64);
        b->abuf[i] = NULL;   /* ownership moved into nd */
        /* a packed-List seed stays a List (it was always NDArray[...] before
         * v0.7624, so x === {...} went False after the loop) */
        if (nd) nd->data.ndarray.present_as = b->arr_present;
        writeback_symbol(b->syms[i], nd);
    }
}

/* ========================================================================
 *  Part-assignment loops:  Do[a[[idx]] = rhs, {i, ...}] / For[...]
 *
 *  A counter-driven loop whose body writes one element of a 1-D float64 NDArray
 *  per iteration. The buffer is mutated *in place* (O(iterations)), avoiding the
 *  interpreter's whole-array copy per Part-set (which is O(iterations * N)). The
 *  rhs may read the counter, other elements a[[jexpr]] (OP_LOAD), and scalar
 *  constants. Single Set[Part[a, idx], rhs] statement.
 * ==================================================================== */
typedef struct {
    const Expr* arr_sym;        /* the array's bare symbol, for writeback */
    double*     buf;            /* owned float64 buffer, mutated in place */
    int64_t     nelem;
    int         rank;
    int64_t     dims[8];
    NumProg     idx_prog[8];    /* one LHS index expression per axis */
    NumProg     rhs_prog;       /* rhs, over {counter} + array reads */
    size_t      max_stack;
    bool        built;
    uint8_t     present_as;     /* the source array's presentation, restored on
                                 * writeback: a packed List stays a List */
} PartLoop;

static void partloop_free(PartLoop* pl) {
    if (!pl->built) return;
    for (int k = 0; k < pl->rank; k++) prog_free(&pl->idx_prog[k]);
    prog_free(&pl->rhs_prog);
    free(pl->buf);
    pl->built = false;
}

/* Build from a single-statement body Set[Part[a, i1..iR], rhs] where a is a bare
 * symbol bound to a rank-R float64 NDArray; counter_name is the loop variable
 * (scalar register 0). The rhs may read a[[j1..jR]] and the counter. */
/* Does e mention the symbol named nm (interned)? */
static bool nl_mentions(const Expr* e, const char* nm) {
    if (!e) return false;
    if (e->type == EXPR_SYMBOL) return e->data.symbol.name == nm;
    if (e->type != EXPR_FUNCTION) return false;
    if (nl_mentions(e->data.function.head, nm)) return true;
    for (size_t i = 0; i < e->data.function.arg_count; i++)
        if (nl_mentions(e->data.function.args[i], nm)) return true;
    return false;
}

static bool partloop_build(PartLoop* pl, const Expr* body, const char* counter_name) {
    memset(pl, 0, sizeof(*pl));
    if (body->type != EXPR_FUNCTION ||
        body->data.function.head->type != EXPR_SYMBOL ||
        body->data.function.head->data.symbol.name != SYM_Set ||
        body->data.function.arg_count != 2)
        return false;
    const Expr* lhs = body->data.function.args[0];
    const Expr* rhs = body->data.function.args[1];
    if (lhs->type != EXPR_FUNCTION ||
        lhs->data.function.head->type != EXPR_SYMBOL ||
        lhs->data.function.head->data.symbol.name != SYM_Part ||
        lhs->data.function.arg_count < 2 ||
        lhs->data.function.args[0]->type != EXPR_SYMBOL)
        return false;
    const Expr* asym = lhs->data.function.args[0];
    size_t nidx = lhs->data.function.arg_count - 1;
    /* The interpreter stores the value as it is: u[[i]] = i i puts the
     * Integer 1, 4, 9, ... into the list (which unpacks).  A double buffer
     * holds only an inexact value, so the right side must be one -- an
     * inexact leaf, or a read of the (machine-real) array itself, by the same
     * contagion rule the blocks use (has_inexact_leaf). */
    if (!has_inexact_leaf(rhs) && !nl_mentions(rhs, asym->data.symbol.name)) return false;

    Expr* cur = evaluate((Expr*)asym);
    if (!is_f64_ndarray(cur) || cur->data.ndarray.rank < 1 ||
        cur->data.ndarray.rank > 8 || (size_t)cur->data.ndarray.rank != nidx) {
        expr_free(cur); return false;
    }
    pl->arr_sym = asym;
    pl->present_as = cur->data.ndarray.present_as;
    pl->rank = cur->data.ndarray.rank;
    pl->nelem = 1;
    for (int k = 0; k < pl->rank; k++) {
        pl->dims[k] = cur->data.ndarray.dims[k];
        pl->nelem *= pl->dims[k];
    }
    pl->buf = malloc((size_t)pl->nelem * sizeof(double));
    if (!pl->buf) { expr_free(cur); return false; }
    memcpy(pl->buf, cur->data.ndarray.data, (size_t)pl->nelem * sizeof(double));
    expr_free(cur);

    const char* cvn = counter_name;
    const char* avn = asym->data.symbol.name;
    int arank = pl->rank;
    VarCtx vc = { .var_names = &cvn, .nvars = 1, .slot_var = false, .defined = NULL,
                  .arr_names = &avn, .arr_rank = &arank, .narr = 1 };

    pl->max_stack = 0;
    for (size_t k = 0; k < nidx; k++) {
        if (!numprog_compile(&pl->idx_prog[k], lhs->data.function.args[k + 1], &vc)) {
            for (size_t j = 0; j < k; j++) prog_free(&pl->idx_prog[j]);
            free(pl->buf); return false;
        }
        if (pl->idx_prog[k].max_stack > pl->max_stack) pl->max_stack = pl->idx_prog[k].max_stack;
    }
    if (!numprog_compile(&pl->rhs_prog, rhs, &vc)) {
        for (size_t j = 0; j < nidx; j++) prog_free(&pl->idx_prog[j]);
        free(pl->buf); return false;
    }
    /* variable 0 is the counter, an exact Integer */
    bool settled = prog_settle(&pl->rhs_prog, 0, 1, 0);
    for (size_t j = 0; j < nidx; j++) settled = prog_settle(&pl->idx_prog[j], 0, 1, 0) && settled;
    if (!settled) {
        for (size_t j = 0; j < nidx; j++) prog_free(&pl->idx_prog[j]);
        prog_free(&pl->rhs_prog);
        free(pl->buf); return false;
    }
    if (pl->rhs_prog.max_stack > pl->max_stack) pl->max_stack = pl->rhs_prog.max_stack;
    pl->built = true;
    return true;
}

/* Run one iteration at counter value `i`. Evaluates each LHS axis index,
 * validates it against the array's shape, and stores the rhs at the row-major
 * offset. Returns false (bail) on an out-of-range index or a non-finite rhs. */
static bool partloop_step(PartLoop* pl, int64_t i, double* regs, double* stack,
                          const ArrCtx* ac) {
    if (nl_stop_requested()) return false;
    regs[0] = (double)i;
    int64_t off = 0;
    for (int k = 0; k < pl->rank; k++) {
        double xk = numprog_run_ac(&pl->idx_prog[k], regs, stack, ac);
        int64_t ik = (int64_t)xk;
        if ((double)ik != xk || ik < 1 || ik > pl->dims[k]) return false;
        off = off * pl->dims[k] + (ik - 1);
    }
    double v = numprog_run_ac(&pl->rhs_prog, regs, stack, ac);
    if (!isfinite(v)) return false;
    pl->buf[off] = v;
    return true;
}

/* Write the mutated buffer back as a float64 NDArray (ownership transfers). */
static void partloop_writeback(PartLoop* pl) {
    Expr* nd = expr_new_ndarray_raw(pl->rank, pl->dims, pl->buf, NDT_FLOAT64);
    pl->buf = NULL;   /* ownership moved into nd */
    /* Until v0.7624 the result was always a visible NDArray[...], so
     * b = Table[0., {5}]; Do[b[[i]] = i 0.5, {i, 5}] left b printing as
     * NDArray[{...}] and b === {...} False -- a wrong answer, not just a lost
     * packing. */
    if (nd) nd->data.ndarray.present_as = pl->present_as;
    for (int k = 0; k < pl->rank; k++) prog_free(&pl->idx_prog[k]);
    prog_free(&pl->rhs_prog);
    pl->built = false;
    writeback_symbol(pl->arr_sym, nd);
}

/* ------------------------------------------------------------------------
 *  Do[body, {n}] count form  /  Do[body, {i, imin, imax, di}] range form
 * ---------------------------------------------------------------------- */
Expr* numloop_do_count(const Expr* body, int64_t n) {
    if (nl_ruled(body, NULL, NULL)) return NULL;
    g_nl_stopped = false;
    if (numloop_off()) return NULL;
    if (n < 1) return NULL;

    NumBlock b;

    /* Small-float64-NDArray body: fuse the element-wise map over the flat
     * buffers (no per-iteration Expr/NDArray allocation). */
    if (numblock_build_array(&b, body)) {
        double* stack = malloc(b.max_stack * sizeof(double));
        double* elem  = malloc(b.nvars * sizeof(double));
        if (!stack || !elem) { free(stack); free(elem); numblock_free(&b); return NULL; }
        nl_fp_clear();
        bool abail = false;
        for (int64_t k = 0; k < n; k++)
            if (!numblock_step_array(&b, elem, stack)) { abail = true; break; }
        free(stack); free(elem);
        if (abail || nl_fp_raised()) { numblock_free(&b); return NULL; }
        numblock_writeback_array(&b);
        numblock_free(&b);
        return expr_new_symbol(SYM_Null);
    }

    if (!numblock_build(&b, body, NULL, 0.0)) return NULL;

    if (!b.forces_real) {
        /* Exact-integer loop: run the block in int64, overflow-checked. */
        int64_t* iregs  = malloc(b.nvars * sizeof(int64_t));
        int64_t* istack = malloc((b.max_stack ? b.max_stack : 1) * sizeof(int64_t));
        if (!iregs || !istack || !numblock_seed_i64(&b, iregs)) {
            free(iregs); free(istack); numblock_free(&b); return NULL;
        }
        bool ibail = false;
        for (int64_t k = 0; k < n; k++)
            if (!numblock_step_i64(&b, iregs, istack)) { ibail = true; break; }
        bool istop = ibail && g_nl_stopped;
        if (!ibail || istop) numblock_writeback_i64(&b, iregs);   /* vars untouched on bail */
        free(iregs); free(istack); numblock_free(&b);
        return istop ? nl_interrupted() : ibail ? NULL : expr_new_symbol(SYM_Null);
    }

    /* The double VM writes every assigned variable back as a Real. */
    if (b.exact_assigned) { numblock_free(&b); return NULL; }
    double* stack = malloc(b.max_stack * sizeof(double));
    if (!stack) { numblock_free(&b); return NULL; }

    nl_fp_clear();
    bool bail = false;
    for (int64_t k = 0; k < n; k++)
        if (!numblock_step(&b, stack)) { bail = true; break; }
    free(stack);
    if (bail && g_nl_stopped && !nl_fp_raised()) {
        numblock_writeback(&b); numblock_free(&b); return nl_interrupted();
    }
    if (bail || nl_fp_raised()) { numblock_free(&b); return NULL; }   /* vars untouched; interp re-runs */

    numblock_writeback(&b);
    numblock_free(&b);
    return expr_new_symbol(SYM_Null);
}

Expr* numloop_do_range(const Expr* body, const Expr* var,
                       int64_t imin, int64_t imax, int64_t di) {
    if (nl_ruled(body, NULL, NULL)) return NULL;
    g_nl_stopped = false;
    if (numloop_off()) return NULL;
    if (di == 0) return NULL;

    /* In-place Part-assignment loop: Do[a[[idx]] = rhs, {i, imin, imax, di}]. */
    {
        PartLoop pl;
        if (partloop_build(&pl, body, var->data.symbol.name)) {
            double* stack = malloc(pl.max_stack * sizeof(double));
            if (!stack) { partloop_free(&pl); return NULL; }
            ArrCtx ac = { .count = 1 };
            ac.buf[0] = pl.buf; ac.rank[0] = pl.rank; ac.dims[0] = pl.dims;
            double regs[1];
            nl_fp_clear();
            bool bail = false;
            for (int64_t i = imin; (di > 0) ? (i <= imax) : (i >= imax); ) {
                if (!partloop_step(&pl, i, regs, stack, &ac)) { bail = true; break; }
                int64_t inext;
                if (ci_add_i64(i, di, &inext)) break;   /* i == imax at the int64 edge */
                i = inext;
            }
            free(stack);
            if (bail || nl_fp_raised()) { partloop_free(&pl); return NULL; }
            partloop_writeback(&pl);   /* iterator stays localised; only `a` persists */
            return expr_new_symbol(SYM_Null);
        }
    }

    NumBlock b;
    if (!numblock_build(&b, body, var, (double)imin)) return NULL;

    if (!b.forces_real) {
        /* Exact-integer loop: run the block in int64, overflow-checked. */
        int64_t* iregs  = malloc(b.nvars * sizeof(int64_t));
        int64_t* istack = malloc((b.max_stack ? b.max_stack : 1) * sizeof(int64_t));
        if (!iregs || !istack || !numblock_seed_i64(&b, iregs)) {
            free(iregs); free(istack); numblock_free(&b); return NULL;
        }
        bool ibail = false;
        for (int64_t i = imin; (di > 0) ? (i <= imax) : (i >= imax); ) {
            iregs[b.counter_idx] = i;
            if (!numblock_step_i64(&b, iregs, istack)) { ibail = true; break; }
            int64_t inext;
            if (ci_add_i64(i, di, &inext)) break;   /* i == imax at the int64 edge */
            i = inext;
        }
        bool istop = ibail && g_nl_stopped;
        if (!ibail || istop) numblock_writeback_i64(&b, iregs);   /* vars untouched on bail */
        free(iregs); free(istack); numblock_free(&b);
        return istop ? nl_interrupted() : ibail ? NULL : expr_new_symbol(SYM_Null);
    }

    /* The double VM writes every assigned variable back as a Real. */
    if (b.exact_assigned) { numblock_free(&b); return NULL; }
    double* stack = malloc(b.max_stack * sizeof(double));
    if (!stack) { numblock_free(&b); return NULL; }

    nl_fp_clear();
    bool bail = false;
    for (int64_t i = imin; (di > 0) ? (i <= imax) : (i >= imax); ) {
        b.regs[b.counter_idx] = (double)i;
        if (!numblock_step(&b, stack)) { bail = true; break; }
        int64_t inext;
        if (ci_add_i64(i, di, &inext)) break;   /* i == imax at the int64 edge */
        i = inext;
    }
    free(stack);
    if (bail && g_nl_stopped && !nl_fp_raised()) {
        numblock_writeback(&b); numblock_free(&b); return nl_interrupted();
    }
    if (bail || nl_fp_raised()) { numblock_free(&b); return NULL; }

    /* Do localises its iterator: we never touched var's OwnValue, so it is
     * already restored. Only the block's assigned variables persist. */
    numblock_writeback(&b);
    numblock_free(&b);
    return expr_new_symbol(SYM_Null);
}

/* ------------------------------------------------------------------------
 *  For[start, test, incr, body]
 * ---------------------------------------------------------------------- */

/* Classify a two-argument comparison head; op: 0 '<', 1 '<=', 2 '>', 3 '>='. */
static bool cmp_op(const char* head, int* op) {
    if (head == SYM_Less)         { *op = 0; return true; }
    if (head == SYM_LessEqual)    { *op = 1; return true; }
    if (head == SYM_Greater)      { *op = 2; return true; }
    if (head == SYM_GreaterEqual) { *op = 3; return true; }
    return false;
}

static bool cmp_eval(double a, double b, int op) {
    switch (op) {
        case 0: return a <  b;
        case 1: return a <= b;
        case 2: return a >  b;
        default:return a >= b;
    }
}

Expr* numloop_for(const Expr* start, const Expr* test,
                  const Expr* incr, const Expr* body) {
    if (nl_ruled(start, test, incr) || nl_ruled(body, NULL, NULL)) return NULL;
    g_nl_stopped = false;
    if (numloop_off()) return NULL;

    /* start = Set[i, <int>] */
    const Expr *ivar, *istart_rhs;
    if (!stmt_is_set(start, &ivar, &istart_rhs)) return NULL;
    int64_t i0;
    if (!eval_to_int(istart_rhs, &i0)) return NULL;

    /* incr = Increment[i] on the same counter */
    if (incr->type != EXPR_FUNCTION ||
        incr->data.function.head->type != EXPR_SYMBOL ||
        incr->data.function.head->data.symbol.name != SYM_Increment ||
        incr->data.function.arg_count != 1 ||
        incr->data.function.args[0]->type != EXPR_SYMBOL ||
        incr->data.function.args[0]->data.symbol.name != ivar->data.symbol.name)
        return NULL;

    /* test = i <cmp> <bound>, counter on the left. */
    if (test->type != EXPR_FUNCTION ||
        test->data.function.head->type != EXPR_SYMBOL ||
        test->data.function.arg_count != 2)
        return NULL;
    int op;
    if (!cmp_op(test->data.function.head->data.symbol.name, &op)) return NULL;
    if (test->data.function.args[0]->type != EXPR_SYMBOL ||
        test->data.function.args[0]->data.symbol.name != ivar->data.symbol.name)
        return NULL;
    double bound;
    if (!eval_to_double(test->data.function.args[1], &bound)) return NULL;

    /* In-place Part-assignment loop: For[i=i0, i<n, i++, a[[idx]] = rhs]. */
    {
        PartLoop pl;
        if (partloop_build(&pl, body, ivar->data.symbol.name)) {
            double* stack = malloc(pl.max_stack * sizeof(double));
            if (!stack) { partloop_free(&pl); return NULL; }
            ArrCtx ac = { .count = 1 };
            ac.buf[0] = pl.buf; ac.rank[0] = pl.rank; ac.dims[0] = pl.dims;
            double regs[1];
            nl_fp_clear();
            bool pbail = false;
            int64_t pi = i0;
            while (cmp_eval((double)pi, bound, op)) {
                if (!partloop_step(&pl, pi, regs, stack, &ac)) { pbail = true; break; }
                pi++;
            }
            free(stack);
            if (pbail || nl_fp_raised()) { partloop_free(&pl); return NULL; }
            partloop_writeback(&pl);
            writeback_symbol(ivar, expr_new_integer(pi));   /* For keeps its counter */
            return expr_new_symbol(SYM_Null);
        }
    }

    NumBlock b;
    if (!numblock_build(&b, body, ivar, (double)i0)) return NULL;

    if (!b.forces_real) {
        /* Exact-integer loop: run the block in int64, overflow-checked. The
         * trip count uses the same (double)i vs bound test as the double path,
         * so the two agree on how many iterations run. */
        int64_t* iregs  = malloc(b.nvars * sizeof(int64_t));
        int64_t* istack = malloc((b.max_stack ? b.max_stack : 1) * sizeof(int64_t));
        if (!iregs || !istack || !numblock_seed_i64(&b, iregs)) {
            free(iregs); free(istack); numblock_free(&b); return NULL;
        }
        bool ibail = false;
        int64_t ii = i0;
        while (cmp_eval((double)ii, bound, op)) {
            iregs[b.counter_idx] = ii;
            if (!numblock_step_i64(&b, iregs, istack)) { ibail = true; break; }
            ii++;
        }
        bool istop = ibail && g_nl_stopped;
        if (!ibail || istop) {
            numblock_writeback_i64(&b, iregs);
            writeback_symbol(ivar, expr_new_integer(ii));   /* For keeps its counter */
        }
        free(iregs); free(istack); numblock_free(&b);
        return istop ? nl_interrupted() : ibail ? NULL : expr_new_symbol(SYM_Null);
    }

    /* The double VM writes every assigned variable back as a Real. */
    if (b.exact_assigned) { numblock_free(&b); return NULL; }
    double* stack = malloc(b.max_stack * sizeof(double));
    if (!stack) { numblock_free(&b); return NULL; }

    nl_fp_clear();
    bool bail = false;
    int64_t i = i0;
    while (cmp_eval((double)i, bound, op)) {
        b.regs[b.counter_idx] = (double)i;
        if (!numblock_step(&b, stack)) { bail = true; break; }
        i++;   /* Increment[i] */
    }
    free(stack);
    if (bail && g_nl_stopped && !nl_fp_raised()) {
        numblock_writeback(&b);
        writeback_symbol(ivar, expr_new_integer(i));
        numblock_free(&b);
        return nl_interrupted();
    }
    if (bail || nl_fp_raised()) { numblock_free(&b); return NULL; }

    /* For does not localise its counter: leave i at its final integer value and
     * the block's assigned variables at their final real values. */
    numblock_writeback(&b);
    writeback_symbol(ivar, expr_new_integer(i));
    numblock_free(&b);
    return expr_new_symbol(SYM_Null);
}

/* ------------------------------------------------------------------------
 *  While[test, body]
 * ---------------------------------------------------------------------- */
Expr* numloop_while(const Expr* test, const Expr* body) {
    if (nl_ruled(test, body, NULL)) return NULL;
    g_nl_stopped = false;
    if (numloop_off()) return NULL;

    /* test = <lhs> <cmp> <rhs> */
    if (test->type != EXPR_FUNCTION ||
        test->data.function.head->type != EXPR_SYMBOL ||
        test->data.function.arg_count != 2)
        return NULL;
    int op;
    if (!cmp_op(test->data.function.head->data.symbol.name, &op)) return NULL;

    NumBlock b;
    if (!numblock_build(&b, body, NULL, 0.0)) return NULL;
    if (!b.forces_real && !has_inexact_leaf(test)) { numblock_free(&b); return NULL; }
    if (b.exact_assigned) { numblock_free(&b); return NULL; }   /* see numblock_types */

    /* The test runs before the body each iteration, so it may read only
     * variables that already hold a value (seeded) -- gate its compile on the
     * seeded mask, not the post-body defined mask. */
    VarCtx tvc = { .var_names = b.names, .nvars = b.nvars,
                   .slot_var = false, .defined = b.seeded };
    NumProg tl, tr;
    if (!numprog_compile(&tl, test->data.function.args[0], &tvc)) { numblock_free(&b); return NULL; }
    if (!numprog_compile(&tr, test->data.function.args[1], &tvc)) {
        prog_free(&tl); numblock_free(&b); return NULL;
    }
    if (!prog_settle(&tl, b.entry_inexact, b.entry_integer, 0) ||
        !prog_settle(&tr, b.entry_inexact, b.entry_integer, 0)) {
        prog_free(&tl); prog_free(&tr); numblock_free(&b); return NULL;
    }

    size_t ms = b.max_stack;
    if (tl.max_stack > ms) ms = tl.max_stack;
    if (tr.max_stack > ms) ms = tr.max_stack;
    double* stack = malloc(ms * sizeof(double));
    if (!stack) { prog_free(&tl); prog_free(&tr); numblock_free(&b); return NULL; }

    nl_fp_clear();
    bool bail = false;
    int64_t guard = 0;
    const int64_t GUARD_CAP = 100000000;   /* runaway backstop */
    while (cmp_eval(numprog_run(&tl, b.regs, stack),
                    numprog_run(&tr, b.regs, stack), op)) {
        if (!numblock_step(&b, stack)) { bail = true; break; }
        if (++guard > GUARD_CAP) { bail = true; break; }
    }
    free(stack);
    prog_free(&tl); prog_free(&tr);
    if (bail && g_nl_stopped && !nl_fp_raised()) {
        numblock_writeback(&b); numblock_free(&b); return nl_interrupted();
    }
    if (bail || nl_fp_raised()) { numblock_free(&b); return NULL; }

    numblock_writeback(&b);
    numblock_free(&b);
    return expr_new_symbol(SYM_Null);
}


/* ------------------------------------------------------------------------
 *  Fold[f, x0, rows] with rows of k machine numbers: #2[[j]] -> slot 1 + j
 * ----------------------------------------------------------------------
 * A recurrence driven by a sequence of k-tuples -- FoldList[#2[[1]] +
 * #2[[2]]/#1 &, 1., RandomChoice[w -> {{a, b}, ...}, n]] -- reads the element
 * only through constant parts.  Rewriting each #2[[j]] to its own slot turns
 * the body into an ordinary (k+1)-ary scalar function, which compile_function
 * already lowers; the element rows are then k consecutive registers.  Any
 * other use of #2 (the whole row, a computed index, a nested Function whose
 * slots are its own) declines, and the interpreter runs the call. */

#define FOLD_ROW_MAX 7          /* compile_function: arity <= 8 = acc + 7 */

static bool is_slot_n(const Expr* e, int64_t n) {
    return e && e->type == EXPR_FUNCTION &&
           e->data.function.head->type == EXPR_SYMBOL &&
           e->data.function.head->data.symbol.name == SYM_Slot &&
           e->data.function.arg_count == 1 &&
           e->data.function.args[0]->type == EXPR_INTEGER &&
           e->data.function.args[0]->data.integer == n;
}

static bool is_named(const Expr* e, const char* name) {
    return name && e && e->type == EXPR_SYMBOL && e->data.symbol.name == name;
}

static Expr* mk_slot(int64_t n) {
    Expr* a[1] = { expr_new_integer(n) };
    return expr_new_function(expr_new_symbol(SYM_Slot), a, 1);
}


/* (body &)[a1, ..., an] -> body with #k replaced by ak (and the two-name or
 * symbol-list form likewise): what applying the inner pure function does, done
 * once at compile time.  NULL when the inner body uses ##, #0, a slot beyond n,
 * or nests a Function of its own. */
static Expr* fold_beta_subst(const Expr* e, const char* const* names, size_t nn,
                             Expr* const* args, size_t na) {
    if (e->type == EXPR_SYMBOL && names) {
        for (size_t i = 0; i < nn; i++)
            if (e->data.symbol.name == names[i]) return expr_copy(args[i]);
        return expr_copy((Expr*)e);
    }
    if (e->type != EXPR_FUNCTION) return expr_copy((Expr*)e);
    const Expr* h = e->data.function.head;
    if (h->type == EXPR_SYMBOL && h->data.symbol.name == SYM_Function) return NULL;
    if (h->type == EXPR_SYMBOL && h->data.symbol.name == SYM_SlotSequence) return NULL;
    if (!names && h->type == EXPR_SYMBOL && h->data.symbol.name == SYM_Slot) {
        if (e->data.function.arg_count != 1 ||
            e->data.function.args[0]->type != EXPR_INTEGER) return NULL;
        int64_t k = e->data.function.args[0]->data.integer;
        if (k < 1 || (size_t)k > na) return NULL;
        return expr_copy(args[k - 1]);
    }
    Expr* nh = fold_beta_subst(h, names, nn, args, na);
    if (!nh) return NULL;
    size_t n = e->data.function.arg_count;
    Expr** nv = malloc(sizeof(Expr*) * (n ? n : 1));
    for (size_t i = 0; i < n; i++) {
        nv[i] = fold_beta_subst(e->data.function.args[i], names, nn, args, na);
        if (!nv[i]) {
            for (size_t q = 0; q < i; q++) expr_free(nv[q]);
            free(nv); expr_free(nh); return NULL;
        }
    }
    Expr* out = expr_new_function(nh, nv, n);
    free(nv);
    return out;
}

/* e = F[a1, ..., an] with F a pure Function: the beta-reduced body, or NULL. */
static Expr* fold_beta(const Expr* e) {
    const Expr* F = e->data.function.head;
    size_t fa = F->data.function.arg_count;
    Expr* const* args = e->data.function.args;
    size_t na = e->data.function.arg_count;
    if (fa == 1) return fold_beta_subst(F->data.function.args[0], NULL, 0, args, na);
    const Expr* params = F->data.function.args[0];
    if (fa != 2) return NULL;
    const char* names[8]; size_t nn = 0;
    if (params->type == EXPR_SYMBOL) {
        if (params->data.symbol.name == SYM_Null) return NULL;
        names[nn++] = params->data.symbol.name;
    } else if (params->type == EXPR_FUNCTION && params->data.function.head->type == EXPR_SYMBOL &&
               params->data.function.head->data.symbol.name == SYM_List &&
               params->data.function.arg_count <= 8) {
        for (size_t i = 0; i < params->data.function.arg_count; i++) {
            if (params->data.function.args[i]->type != EXPR_SYMBOL) return NULL;
            names[nn++] = params->data.function.args[i]->data.symbol.name;
        }
    } else return NULL;
    if (nn != na) return NULL;
    return fold_beta_subst(F->data.function.args[1], names, nn, args, na);
}

/* The fold body in slot form for an accumulator of width A and elements of
 * width E (0 = a scalar).  The accumulator occupies slots 1..Aw (Aw = max(A,1)),
 * the element slots Aw+1..Aw+Ew:
 *   acc        -> Slot[1]          (A = 0)        acc[[i]]  -> Slot[i]       (A > 0)
 *   elem       -> Slot[Aw + 1]     (E = 0)        elem[[j]] -> Slot[Aw + j]  (E > 0)
 * acc / elem are Slot[1] / Slot[2], or the symbols acc_name / el_name of a
 * Function[{a, b}, body].  NULL when either is used any other way (a whole
 * vector, a computed index, a nested Function whose slots are its own). */
static Expr* fold_rewrite(const Expr* e, const char* acc_name, const char* el_name,
                          int64_t A, int64_t E) {
    bool slots = (acc_name == NULL);
    int64_t Aw = A ? A : 1;
    if (e->type != EXPR_FUNCTION) {
        if (!slots && is_named(e, acc_name)) return A ? NULL : mk_slot(1);
        if (!slots && is_named(e, el_name))  return E ? NULL : mk_slot(Aw + 1);
        return expr_copy((Expr*)e);
    }
    const Expr* h = e->data.function.head;
    if (h->type == EXPR_SYMBOL && h->data.symbol.name == SYM_Function)
        return NULL;                                   /* inner slots: decline */
    if (h->type == EXPR_SYMBOL && h->data.symbol.name == SYM_Slot) {
        if (!slots) return NULL;
        if (is_slot_n(e, 1)) return A ? NULL : mk_slot(1);
        if (is_slot_n(e, 2)) return E ? NULL : mk_slot(Aw + 1);
        return NULL;                                   /* #0, ##, #3 ... */
    }
    if (h->type == EXPR_SYMBOL && h->data.symbol.name == SYM_Part &&
        e->data.function.arg_count == 2) {
        const Expr* b = e->data.function.args[0];
        const Expr* j = e->data.function.args[1];
        bool is_acc = slots ? is_slot_n(b, 1) : is_named(b, acc_name);
        bool is_el  = slots ? is_slot_n(b, 2) : is_named(b, el_name);
        int64_t w = is_acc ? A : is_el ? E : 0;
        if (w > 0) {
            if (j->type != EXPR_INTEGER) return NULL;
            int64_t jj = j->data.integer;
            if (jj < 0) jj += w + 1;
            if (jj < 1 || jj > w) return NULL;
            return mk_slot(is_acc ? jj : Aw + jj);
        }
    }
    /* an inner pure function applied in the body: reduce it, then rewrite */
    if (h->type == EXPR_FUNCTION && h->data.function.head->type == EXPR_SYMBOL &&
        h->data.function.head->data.symbol.name == SYM_Function) {
        Expr* red = fold_beta(e);
        if (!red) return NULL;
        Expr* out = fold_rewrite(red, acc_name, el_name, A, E);
        expr_free(red);
        return out;
    }
    Expr* nh = fold_rewrite(h, acc_name, el_name, A, E);
    if (!nh) return NULL;
    size_t n = e->data.function.arg_count;
    Expr** na = malloc(sizeof(Expr*) * (n ? n : 1));
    for (size_t i = 0; i < n; i++) {
        na[i] = fold_rewrite(e->data.function.args[i], acc_name, el_name, A, E);
        if (!na[i]) {
            for (size_t q = 0; q < i; q++) expr_free(na[q]);
            free(na); expr_free(nh);
            return NULL;
        }
    }
    Expr* out = expr_new_function(nh, na, n);
    free(na);
    return out;
}

/* The rewritten body of the fold function f (slot or two-name form), or NULL. */
static Expr* fold_rewrite_body(const Expr* f, int64_t A, int64_t E) {
    if (f->type != EXPR_FUNCTION || f->data.function.head->type != EXPR_SYMBOL ||
        f->data.function.head->data.symbol.name != SYM_Function)
        return NULL;
    size_t fargc = f->data.function.arg_count;
    const Expr* body = NULL;
    const char* acc = NULL; const char* el = NULL;
    if (fargc == 1) body = f->data.function.args[0];
    else if (fargc == 2 && f->data.function.args[0]->type == EXPR_FUNCTION &&
             f->data.function.args[0]->data.function.head->type == EXPR_SYMBOL &&
             f->data.function.args[0]->data.function.head->data.symbol.name == SYM_List &&
             f->data.function.args[0]->data.function.arg_count == 2 &&
             f->data.function.args[0]->data.function.args[0]->type == EXPR_SYMBOL &&
             f->data.function.args[0]->data.function.args[1]->type == EXPR_SYMBOL) {
        acc = f->data.function.args[0]->data.function.args[0]->data.symbol.name;
        el  = f->data.function.args[0]->data.function.args[1]->data.symbol.name;
        if (acc == el) return NULL;
        body = f->data.function.args[1];
    } else return NULL;
    return fold_rewrite(body, acc, el, A, E);
}

static Expr* mk_function1(Expr* body) {
    Expr* a[1] = { body };
    return expr_new_function(expr_new_symbol(SYM_Function), a, 1);
}

/* f as a (k+1)-slot Function (scalar accumulator, rows of k), or NULL. */
static Expr* fold_row_function(const Expr* f, int64_t k) {
    Expr* nb = fold_rewrite_body(f, 0, k);
    return nb ? mk_function1(nb) : NULL;
}

/* True when every value of the slot-form body e is inexact, given that Slot[1]
 * (the fold accumulator) is: a Real literal or Slot[1] is; Plus / Times with an
 * inexact argument is (contagion; 0 * 1.5 is the Real 0.); Power with an
 * inexact base and a non-zero literal exponent is (x^0 is the exact 1); a
 * numeric unary head of an inexact argument is.  Sufficient, not necessary. */
static bool slot_in(const Expr* e, int64_t lo, int64_t hi) {
    if (!(e && e->type == EXPR_FUNCTION && e->data.function.head->type == EXPR_SYMBOL &&
          e->data.function.head->data.symbol.name == SYM_Slot &&
          e->data.function.arg_count == 1 &&
          e->data.function.args[0]->type == EXPR_INTEGER)) return false;
    int64_t i = e->data.function.args[0]->data.integer;
    return i >= lo && i <= hi;
}

/* As below, with the accumulator in slots 1..Aw (all inexact). */
static bool fold_body_acc_inexact_w(const Expr* e, int64_t Aw) {
    if (e->type == EXPR_REAL) return true;
    if (slot_in(e, 1, Aw)) return true;
    if (e->type != EXPR_FUNCTION || e->data.function.head->type != EXPR_SYMBOL)
        return false;
    const char* h = e->data.function.head->data.symbol.name;
    size_t n = e->data.function.arg_count;
    if (h == SYM_Plus || h == SYM_Times) {
        for (size_t i = 0; i < n; i++)
            if (fold_body_acc_inexact_w(e->data.function.args[i], Aw)) return true;
        return false;
    }
    if (h == SYM_Power && n == 2) {
        const Expr* x = e->data.function.args[1];
        bool lit_nonzero = (x->type == EXPR_INTEGER && x->data.integer != 0) ||
                           (x->type == EXPR_REAL) ||
                           (x->type == EXPR_FUNCTION && x->data.function.head->type == EXPR_SYMBOL &&
                            x->data.function.head->data.symbol.name == SYM_Rational);
        return lit_nonzero && fold_body_acc_inexact_w(e->data.function.args[0], Aw);
    }
    if (n == 1 && unary_op_for(h) != (NumOp)255)
        return fold_body_acc_inexact_w(e->data.function.args[0], Aw);
    return false;
}

static bool fold_body_acc_inexact(const Expr* e) {
    return fold_body_acc_inexact_w(e, 1);
}

/* The slot-form body of f (Function[body] or Function[Null, body, ...]). */
static const Expr* fold_slot_body(const Expr* f) {
    if (f->type != EXPR_FUNCTION || f->data.function.head->type != EXPR_SYMBOL ||
        f->data.function.head->data.symbol.name != SYM_Function) return NULL;
    if (f->data.function.arg_count == 1) return f->data.function.args[0];
    if (f->data.function.arg_count >= 2 && f->data.function.args[0]->type == EXPR_SYMBOL &&
        f->data.function.args[0]->data.symbol.name == SYM_Null)
        return f->data.function.args[1];
    return NULL;
}

/* The row width k of a fold argument whose elements are equal-length lists of
 * machine numbers (a rank-2 real/int buffer, or the boxed equivalent); 0 when
 * it is not one, or k is out of range. */
static int64_t fold_row_width(const Expr* list) {
    if (is_ndarray(list)) {
        if (list->data.ndarray.rank != 2 || ndt_is_complex(list->data.ndarray.dtype))
            return 0;
        int64_t k = list->data.ndarray.dims[1];
        return (k >= 1 && k <= FOLD_ROW_MAX) ? k : 0;
    }
    if (list->type != EXPR_FUNCTION || list->data.function.arg_count == 0) return 0;
    const Expr* r0 = list->data.function.args[0];
    if (r0->type != EXPR_FUNCTION || r0->data.function.head->type != EXPR_SYMBOL ||
        r0->data.function.head->data.symbol.name != SYM_List)
        return 0;
    int64_t k = (int64_t)r0->data.function.arg_count;
    return (k >= 1 && k <= FOLD_ROW_MAX) ? k : 0;
}

/* ------------------------------------------------------------------------
 *  Fold[f, x0, list]
 * ---------------------------------------------------------------------- */
static Expr* numloop_fold_impl(const Expr* f, const Expr* x0, const Expr* list,
                               bool as_list) {
    if (numloop_off()) return NULL;
    /* A PACKED list is the common case once anything upstream has been packed,
     * and it used to bail here — so Fold over a buffer was not merely un-
     * accelerated, it was SLOWER than over the equivalent plain List (1246 ms
     * against 143 ms for the same EMA), because the interpreter then
     * materialised the whole array to walk it. A rank-1 real buffer is a
     * contiguous double array; read it. */
    bool packed = is_ndarray(list);
    if (!packed && list->type != EXPR_FUNCTION) return NULL;
    /* k = 1: scalar elements.  k > 1: each element a row of k machine numbers
     * that the body reads through constant parts (fold_row_function). */
    int64_t k = 1;
    Expr* frow = NULL;
    if (packed && list->data.ndarray.rank == 2) {
        k = fold_row_width(list);
        if (!k || !(frow = fold_row_function(f, k))) return NULL;
    } else if (!packed && (k = fold_row_width(list)) > 0) {
        if (!(frow = fold_row_function(f, k))) return NULL;
    } else {
        k = 1;
        if (packed && (list->data.ndarray.rank != 1 ||
                       ndt_is_complex(list->data.ndarray.dtype))) return NULL;
    }
    size_t m = packed ? (size_t)list->data.ndarray.dims[0]
                      : list->data.function.arg_count;
    if (m == 0) { expr_free(frow); return NULL; }   /* Fold[f,x0,{}] = x0: interp */

    double acc;
    if (!to_machine_double(x0, &acc)) { expr_free(frow); return NULL; }

    /* f is binary: Slot[1]=accumulator, Slot[2]=list element (or, for rows,
     * Slot[1 + j] = the element's j-th entry). */
    NumProg p;
    bool body_inexact;
    bool compiled = compile_function(&p, frow ? frow : f, (size_t)k + 1, &body_inexact);
    const Expr* sb = fold_slot_body(frow ? frow : f);
    bool acc_carries = sb && fold_body_acc_inexact(sb);
    expr_free(frow);
    if (!compiled) return NULL;
    size_t mk = m * (size_t)k;

    /* Every list element must already be a machine number; gather them and note
     * whether they are ALL inexact. An int64 buffer holds exact Integers, so it
     * fails the same inexactness test the boxed walk applies below. */
    double* elems = malloc(mk * sizeof(double));
    if (!elems) { prog_free(&p); return NULL; }
    bool elems_inexact = true;
    bool elems_int = true, elems_each = true;     /* all Integers; each Real or Integer */
    bool ok = true;
    if (packed) {
        NDType dt = list->data.ndarray.dtype;
        elems_inexact = (dt != NDT_INT64);
        elems_int = !elems_inexact;
        if (dt == NDT_FLOAT64)
            memcpy(elems, list->data.ndarray.data, mk * sizeof(double));
        else
            for (size_t i = 0; i < mk; i++) {
                double im;
                ndt_get(list->data.ndarray.data, i, dt, &elems[i], &im);
            }
    } else if (k == 1) {
        for (size_t i = 0; i < m; i++) {
            const Expr* el = list->data.function.args[i];
            if (!to_machine_double(el, &elems[i])) { ok = false; break; }
            nl_note_element(el, &elems_inexact, &elems_int, &elems_each);
        }
    } else {
        for (size_t i = 0; i < m && ok; i++) {
            const Expr* row = list->data.function.args[i];
            if (row->type != EXPR_FUNCTION || row->data.function.head->type != EXPR_SYMBOL ||
                row->data.function.head->data.symbol.name != SYM_List ||
                (int64_t)row->data.function.arg_count != k) { ok = false; break; }
            for (int64_t j = 0; j < k; j++) {
                const Expr* el = row->data.function.args[j];
                if (!to_machine_double(el, &elems[i * (size_t)k + (size_t)j])) { ok = false; break; }
                nl_note_element(el, &elems_inexact, &elems_int, &elems_each);
            }
        }
    }
    if (!ok) { free(elems); prog_free(&p); return NULL; }

    /* Every computed iterate must be inexact. A body that returns its second
     * argument (#2 &) hands each element back untouched, so
     * Fold[#2 &, 1., {1, 2, 3}] is the exact Integer 3 -- with exact elements
     * that is only excluded when the body carries a Real literal, which makes
     * every value the body COMPUTES a Real whatever its inputs (numloop.h:
     * "computed" positions). That is the licence numloop_map already uses for
     * exact elements, and it is what lets the common recurrence
     * FoldList[2. + #2/#1 &, 1., RandomChoice[{-1, 1}, n]] -- exact +-1 steps
     * driving a Real accumulator -- run in doubles: the interpreter coerces
     * each exact element to a double at the first mixed operation, which is
     * the same conversion the register load performs here.
     *
     * Given that, the accumulator is inexact if the seed is, or if the body
     * carries a Real literal -- except for FoldList, which emits the seed itself
     * as out[[1]] and so needs it Real however inexact the body is. */
    bool seed_ok = value_is_inexact(x0) || (!as_list && body_inexact);
    /* A body every value of which carries the (inexact) accumulator is inexact
     * whatever the elements are: FoldList[#2[[1]] + #2[[2]]/#1 &, 1., pairs]. */
    bool carried = acc_carries && value_is_inexact(x0);
    const uint32_t em = ((UINT32_C(1) << k) - 1) << 1;   /* the element's slots */
    const bool sx = value_is_inexact(x0);
    if (!(elems_inexact || body_inexact || carried) || !seed_ok ||
        !prog_settle(&p, (sx ? 1u : 0u) | (elems_inexact ? em : 0u),
                     elems_int && !elems_inexact ? em : 0u,
                     (sx || expr_is_integer_like(x0) ? 1u : 0u) | (elems_each ? em : 0u))) {
        free(elems); prog_free(&p); return NULL;
    }

    double* stack = malloc(p.max_stack * sizeof(double));
    if (!stack) { free(elems); prog_free(&p); return NULL; }
    /* FoldList keeps the seed and every partial result: m+1 values. */
    double* out = as_list ? malloc((m + 1) * sizeof(double)) : NULL;
    if (as_list && !out) { free(stack); free(elems); prog_free(&p); return NULL; }

    nl_fp_clear();
    bool bail = false;
    if (as_list) out[0] = acc;
    if (k == 1) {
        for (size_t i = 0; i < m; i++) {
            double regs[2] = { acc, elems[i] };
            acc = numprog_run(&p, regs, stack);
            if (!isfinite(acc)) { bail = true; break; }
            if (as_list) out[i + 1] = acc;
        }
    } else {
        double regs[FOLD_ROW_MAX + 1];
        for (size_t i = 0; i < m; i++) {
            regs[0] = acc;
            memcpy(regs + 1, elems + i * (size_t)k, (size_t)k * sizeof(double));
            acc = numprog_run(&p, regs, stack);
            if (!isfinite(acc)) { bail = true; break; }
            if (as_list) out[i + 1] = acc;
        }
    }
    free(stack);
    free(elems);
    prog_free(&p);
    if (bail || nl_fp_raised()) { free(out); return NULL; }
    if (!as_list) { free(out); return expr_new_real(acc); }
    if (packed) {
        /* Build the history LIKE the source, not merely packed. A visible
         * NDArray[...] argument gives a visible NDArray[...] result -- that is
         * what Map and every other ND path do, and reals_to_list (which always
         * produces the packed-List presentation) quietly broke it: the same
         * FoldList answered with head NDArray for a Plus operator and head List
         * for the equivalent lambda. */
        double* buf = malloc((m + 1) * sizeof(double));
        if (buf) {
            memcpy(buf, out, (m + 1) * sizeof(double));
            free(out);
            int64_t dims[1] = { (int64_t)m + 1 };
            return expr_new_ndarray_like(list, 1, dims, buf, NDT_FLOAT64);
        }
    }
    Expr* r = reals_to_list(out, m + 1);
    free(out);
    return r;
}


/* ------------------------------------------------------------------------
 *  Fold / FoldList with a VECTOR accumulator, and exact-integer folds
 * ----------------------------------------------------------------------
 * Fold[{#1[[2]], #2[[1]] #1[[2]] + #2[[2]] #1[[1]]} &, {1, 1}, pairs] -- a
 * linear recurrence carried as a state vector -- ran through the interpreter
 * at ~2 us a step (application, Part, List per step), and an exact-integer
 * fold of ANY shape did too.  The body is a List of A components (A = 0: a
 * scalar accumulator) over the slots fold_rewrite assigns, and runs:
 *   - in doubles: one NumProg per component, all reading the old state, then
 *     committed together -- under the same inexactness licence as the scalar
 *     path (inexact elements, a Real literal in the component, or a
 *     component every value of which carries the inexact accumulator);
 *   - in exact integers: a GMP tree over Plus / Times / integer constants /
 *     non-negative integer powers.  Integer ring arithmetic is exact, so the
 *     result is the interpreter's by construction.
 * Anything else declines to the interpreter. */

#define FOLD_VEC_MAX 7

typedef enum { FX_CONST, FX_SLOT, FX_ADD, FX_MUL, FX_POW } FxKind;
typedef struct FxNode {
    FxKind kind;
    int slot;                 /* FX_SLOT: 0-based register */
    long pw;                  /* FX_POW: exponent (negative only in mpq mode) */
    struct FxNode** kid; size_t nk;
    mpz_t val;                /* FX_CONST: the constant; otherwise the result */
    mpq_t qv;                 /* the same in mpq (rational) mode */
} FxNode;

/* Does the (rewritten) body need rational arithmetic: a Rational constant or
 * a negative integer power? */
static bool fx_needs_q(const Expr* e) {
    if (e->type != EXPR_FUNCTION || e->data.function.head->type != EXPR_SYMBOL) return false;
    const char* h = e->data.function.head->data.symbol.name;
    if (h == SYM_Rational) return true;
    if (h == SYM_Power && e->data.function.arg_count == 2 &&
        e->data.function.args[1]->type == EXPR_INTEGER &&
        e->data.function.args[1]->data.integer < 0) return true;
    for (size_t i = 0; i < e->data.function.arg_count; i++)
        if (fx_needs_q(e->data.function.args[i])) return true;
    return false;
}

static void fx_free(FxNode* n) {
    if (!n) return;
    for (size_t i = 0; i < n->nk; i++) fx_free(n->kid[i]);
    free(n->kid);
    mpz_clear(n->val);
    mpq_clear(n->qv);
    free(n);
}

static FxNode* fx_build(const Expr* e, int nslots, bool q) {
    FxNode* n = calloc(1, sizeof(FxNode));
    if (!n) return NULL;
    mpz_init(n->val);
    mpq_init(n->qv);
    if (e->type == EXPR_INTEGER || e->type == EXPR_BIGINT) {
        n->kind = FX_CONST; expr_to_mpz(e, n->val); mpq_set_z(n->qv, n->val); return n;
    }
    if (q && e->type == EXPR_FUNCTION && e->data.function.head->type == EXPR_SYMBOL &&
        e->data.function.head->data.symbol.name == SYM_Rational &&
        e->data.function.arg_count == 2) {
        mpz_t a, b; mpz_init(a); mpz_init(b);
        expr_to_mpz(e->data.function.args[0], a);
        expr_to_mpz(e->data.function.args[1], b);
        n->kind = FX_CONST;
        mpq_set_num(n->qv, a); mpq_set_den(n->qv, b); mpq_canonicalize(n->qv);
        mpz_clear(a); mpz_clear(b);
        return n;
    }
    if (slot_in(e, 1, nslots)) {
        n->kind = FX_SLOT; n->slot = (int)e->data.function.args[0]->data.integer - 1;
        return n;
    }
    if (e->type == EXPR_FUNCTION && e->data.function.head->type == EXPR_SYMBOL) {
        const char* h = e->data.function.head->data.symbol.name;
        size_t na = e->data.function.arg_count;
        if (h == SYM_Power && na == 2 && e->data.function.args[1]->type == EXPR_INTEGER &&
            e->data.function.args[1]->data.integer != 0 &&   /* 0^0 is Indeterminate */
            e->data.function.args[1]->data.integer <= 4096 &&
            e->data.function.args[1]->data.integer >= (q ? -4096 : 1)) {
            n->kind = FX_POW; n->pw = (long)e->data.function.args[1]->data.integer;
            n->kid = malloc(sizeof(FxNode*)); n->nk = 1;
            n->kid[0] = fx_build(e->data.function.args[0], nslots, q);
            if (!n->kid[0]) { fx_free(n); return NULL; }
            return n;
        }
        if ((h == SYM_Plus || h == SYM_Times) && na >= 1) {
            n->kind = (h == SYM_Plus) ? FX_ADD : FX_MUL;
            n->kid = calloc(na, sizeof(FxNode*)); n->nk = na;
            for (size_t i = 0; i < na; i++)
                if (!(n->kid[i] = fx_build(e->data.function.args[i], nslots, q))) {
                    fx_free(n); return NULL;
                }
            return n;
        }
    }
    fx_free(n);
    return NULL;
}

/* The value of n (a pointer to its mpz: a constant's, a register's, or the
 * node's own result). */
static mpz_srcptr fx_eval(FxNode* n, mpz_t* regs) {
    switch (n->kind) {
        case FX_CONST: return n->val;
        case FX_SLOT:  return regs[n->slot];
        case FX_POW:   mpz_pow_ui(n->val, fx_eval(n->kid[0], regs), (unsigned long)n->pw); return n->val;
        case FX_ADD:
        case FX_MUL: {
            mpz_set(n->val, fx_eval(n->kid[0], regs));
            for (size_t i = 1; i < n->nk; i++) {
                mpz_srcptr v = fx_eval(n->kid[i], regs);
                if (n->kind == FX_ADD) mpz_add(n->val, n->val, v);
                else                   mpz_mul(n->val, n->val, v);
            }
            return n->val;
        }
    }
    return n->val;
}

/* mpq mode.  *zero_div is set (and the value is garbage) when a negative
 * power meets 0: the interpreter's ComplexInfinity, with its message, is
 * then reproduced by declining. */
static mpq_srcptr fxq_eval(FxNode* n, mpq_t* regs, bool* zero_div) {
    switch (n->kind) {
        case FX_CONST: return n->qv;
        case FX_SLOT:  return regs[n->slot];
        case FX_POW: {
            mpq_srcptr b = fxq_eval(n->kid[0], regs, zero_div);
            unsigned long k = (unsigned long)(n->pw < 0 ? -n->pw : n->pw);
            if (n->pw < 0 && mpq_sgn(b) == 0) { *zero_div = true; return n->qv; }
            mpz_pow_ui(mpq_numref(n->qv), mpq_numref(b), k);   /* coprime stays coprime */
            mpz_pow_ui(mpq_denref(n->qv), mpq_denref(b), k);
            if (n->pw < 0) mpq_inv(n->qv, n->qv);
            return n->qv;
        }
        case FX_ADD:
        case FX_MUL: {
            mpq_set(n->qv, fxq_eval(n->kid[0], regs, zero_div));
            for (size_t i = 1; i < n->nk; i++) {
                mpq_srcptr v = fxq_eval(n->kid[i], regs, zero_div);
                if (n->kind == FX_ADD) mpq_add(n->qv, n->qv, v);
                else                   mpq_mul(n->qv, n->qv, v);
            }
            return n->qv;
        }
    }
    return n->qv;
}

static Expr* fxq_expr(mpq_srcptr q) {
    return make_rational_mpz(mpq_numref(q), mpq_denref(q));
}

static Expr* fx_mpz_expr(mpz_srcptr z) {
    if (mpz_fits_slong_p(z)) return expr_new_integer((int64_t)mpz_get_si(z));
    mpz_t t; mpz_init_set(t, z);
    Expr* e = expr_bigint_normalize(expr_new_bigint_from_mpz(t));
    mpz_clear(t);
    return e;
}

static Expr* fold_list_of(Expr** v, size_t n) {
    Expr* l = expr_new_function(expr_new_symbol(SYM_List), v, n);
    return l;
}

/* The fold's components (A of them; one when A = 0), rewritten, or false. */
static bool fold_components(const Expr* f, int64_t A, int64_t E, Expr** comp, size_t* nc) {
    Expr* body = fold_rewrite_body(f, A, E);
    if (!body) return false;
    if (A == 0) { comp[0] = body; *nc = 1; return true; }
    if (!(body->type == EXPR_FUNCTION && body->data.function.head->type == EXPR_SYMBOL &&
          body->data.function.head->data.symbol.name == SYM_List &&
          (int64_t)body->data.function.arg_count == A)) { expr_free(body); return false; }
    for (int64_t i = 0; i < A; i++) comp[i] = expr_copy(body->data.function.args[i]);
    expr_free(body);
    *nc = (size_t)A;
    return true;
}

/* Exact elements: m x Ew machine integers (boxed Integers or an int64 buffer). */
static bool fold_int_elems(const Expr* list, size_t m, int64_t E, int64_t* out) {
    size_t Ew = E ? (size_t)E : 1;
    if (is_ndarray(list)) {
        if (list->data.ndarray.dtype != NDT_INT64) return false;
        memcpy(out, list->data.ndarray.data, sizeof(int64_t) * m * Ew);
        return true;
    }
    for (size_t i = 0; i < m; i++) {
        const Expr* r = list->data.function.args[i];
        if (E == 0) {
            if (r->type != EXPR_INTEGER) return false;
            out[i] = r->data.integer;
            continue;
        }
        if (!(r->type == EXPR_FUNCTION && r->data.function.head->type == EXPR_SYMBOL &&
              r->data.function.head->data.symbol.name == SYM_List &&
              (int64_t)r->data.function.arg_count == E)) return false;
        for (int64_t j = 0; j < E; j++) {
            const Expr* x = r->data.function.args[j];
            if (x->type != EXPR_INTEGER) return false;
            out[i * Ew + (size_t)j] = x->data.integer;
        }
    }
    return true;
}

static bool fx_is_rational_lit(const Expr* c) {
    return c->type == EXPR_FUNCTION && c->data.function.head->type == EXPR_SYMBOL &&
           c->data.function.head->data.symbol.name == SYM_Rational &&
           c->data.function.arg_count == 2;
}

static Expr* numloop_fold_exact(const Expr* f, const Expr* x0, const Expr* list,
                                bool as_list, int64_t A, int64_t E) {
    size_t m = is_ndarray(list) ? (size_t)list->data.ndarray.dims[0]
                                : list->data.function.arg_count;
    if (m == 0) return NULL;
    int64_t Aw = A ? A : 1, Ew = E ? E : 1;
    if (Aw + Ew > 16) return NULL;
    /* the seed: exact integers, or rationals (then mpq mode) */
    bool q = false;
    for (int64_t i = 0; i < Aw; i++) {
        const Expr* c = A ? x0->data.function.args[i] : x0;
        if (fx_is_rational_lit(c)) q = true;
        else if (c->type != EXPR_INTEGER && c->type != EXPR_BIGINT) return NULL;
    }
    Expr* comp[FOLD_VEC_MAX]; size_t nc = 0;
    if (!fold_components(f, A, E, comp, &nc)) return NULL;
    for (size_t i = 0; i < nc && !q; i++) q = fx_needs_q(comp[i]);
    FxNode* prog[FOLD_VEC_MAX] = {0};
    bool ok = true;
    for (size_t i = 0; i < nc; i++) {
        prog[i] = fx_build(comp[i], (int)(Aw + Ew), q);
        if (!prog[i]) ok = false;
        expr_free(comp[i]);
    }
    int64_t* el = ok ? malloc(sizeof(int64_t) * m * (size_t)Ew) : NULL;
    if (ok && (!el || !fold_int_elems(list, m, E, el))) ok = false;
    if (!ok) {
        for (size_t i = 0; i < nc; i++) fx_free(prog[i]);
        free(el);
        return NULL;
    }
    mpz_t regs[16], nxt[FOLD_VEC_MAX];
    mpq_t qregs[16], qnxt[FOLD_VEC_MAX];
    for (int64_t i = 0; i < Aw + Ew; i++) { mpz_init(regs[i]); mpq_init(qregs[i]); }
    for (size_t i = 0; i < nc; i++) { mpz_init(nxt[i]); mpq_init(qnxt[i]); }
    for (int64_t i = 0; i < Aw; i++) {
        const Expr* c = A ? x0->data.function.args[i] : x0;
        if (fx_is_rational_lit(c)) {
            mpz_t a, b; mpz_init(a); mpz_init(b);
            expr_to_mpz(c->data.function.args[0], a);
            expr_to_mpz(c->data.function.args[1], b);
            mpq_set_num(qregs[i], a); mpq_set_den(qregs[i], b); mpq_canonicalize(qregs[i]);
            mpz_clear(a); mpz_clear(b);
        } else {
            expr_to_mpz(c, regs[i]);
            mpq_set_z(qregs[i], regs[i]);
        }
    }
    Expr** hist = as_list ? malloc(sizeof(Expr*) * (m + 1)) : NULL;
    size_t nh = 0;
    bool bail = as_list && !hist;
    bool zero_div = false;
    for (size_t step = 0; !bail && step <= m; step++) {
        if (as_list) {
            if (A) {
                Expr* v[FOLD_VEC_MAX];
                for (int64_t i = 0; i < A; i++)
                    v[i] = q ? fxq_expr(qregs[i]) : fx_mpz_expr(regs[i]);
                hist[nh++] = fold_list_of(v, (size_t)A);
            } else hist[nh++] = q ? fxq_expr(qregs[0]) : fx_mpz_expr(regs[0]);
        }
        if (step == m) break;
        if ((step & 1023) == 1023 && tc_deadline_passed()) { bail = true; break; }
        if (q) {
            for (int64_t j = 0; j < Ew; j++)
                mth_mpq_set_i64(qregs[Aw + j], el[step * (size_t)Ew + (size_t)j], 1);
            for (size_t i = 0; i < nc; i++) mpq_set(qnxt[i], fxq_eval(prog[i], qregs, &zero_div));
            if (zero_div) { bail = true; break; }
            for (size_t i = 0; i < nc; i++) mpq_swap(qregs[i], qnxt[i]);
        } else {
            for (int64_t j = 0; j < Ew; j++)
                mth_mpz_set_i64(regs[Aw + j], el[step * (size_t)Ew + (size_t)j]);
            for (size_t i = 0; i < nc; i++) mpz_set(nxt[i], fx_eval(prog[i], regs));
            for (size_t i = 0; i < nc; i++) mpz_swap(regs[i], nxt[i]);
        }
    }
    Expr* out = NULL;
    if (!bail) {
        if (as_list) { out = pack_offer(fold_list_of(hist, nh)); }
        else if (A) {
            Expr* v[FOLD_VEC_MAX];
            for (int64_t i = 0; i < A; i++)
                v[i] = q ? fxq_expr(qregs[i]) : fx_mpz_expr(regs[i]);
            out = fold_list_of(v, (size_t)A);
        } else out = q ? fxq_expr(qregs[0]) : fx_mpz_expr(regs[0]);
    } else if (hist) {
        for (size_t i = 0; i < nh; i++) expr_free(hist[i]);
    }
    free(hist);
    for (int64_t i = 0; i < Aw + Ew; i++) { mpz_clear(regs[i]); mpq_clear(qregs[i]); }
    for (size_t i = 0; i < nc; i++) { mpz_clear(nxt[i]); mpq_clear(qnxt[i]); fx_free(prog[i]); }
    free(el);
    return out;
}

/* Machine vector accumulator: x0 a List of A machine numbers. */
static Expr* numloop_fold_vec_machine(const Expr* f, const Expr* x0, const Expr* list,
                                      bool as_list, int64_t A, int64_t E) {
    bool packed = is_ndarray(list);
    size_t m = packed ? (size_t)list->data.ndarray.dims[0] : list->data.function.arg_count;
    if (m == 0) return NULL;
    int64_t Ew = E ? E : 1;
    if (A + Ew > 8) return NULL;                       /* compile_function arity */
    double acc[FOLD_VEC_MAX];
    bool seed_inexact = true;
    for (int64_t i = 0; i < A; i++) {
        const Expr* c = x0->data.function.args[i];
        if (!to_machine_double(c, &acc[i])) return NULL;
        if (!value_is_inexact(c)) seed_inexact = false;
    }
    if (!seed_inexact) return NULL;           /* the history emits the seed itself */
    Expr* comp[FOLD_VEC_MAX]; size_t nc = 0;
    if (!fold_components(f, A, E, comp, &nc)) return NULL;
    NumProg prog[FOLD_VEC_MAX];
    bool binx[FOLD_VEC_MAX], carried[FOLD_VEC_MAX];
    size_t ncomp = 0; bool ok = true;
    for (size_t i = 0; i < nc; i++) {
        carried[i] = fold_body_acc_inexact_w(comp[i], A);
        Expr* fn = mk_function1(comp[i]);              /* takes comp[i] */
        if (ok && compile_function(&prog[ncomp], fn, (size_t)(A + Ew), &binx[i])) ncomp++;
        else ok = false;
        expr_free(fn);
    }
    if (!ok) { for (size_t i = 0; i < ncomp; i++) prog_free(&prog[i]); return NULL; }
    size_t mk = m * (size_t)Ew;
    double* el = malloc(sizeof(double) * mk);
    bool el_inexact = true, el_int = true, el_each = true;
    if (!el) ok = false;
    else if (packed) {
        NDType dt = list->data.ndarray.dtype;
        if (ndt_is_complex(dt) || list->data.ndarray.rank != (E ? 2 : 1)) ok = false;
        else {
            el_inexact = (dt != NDT_INT64);
            el_int = !el_inexact;
            for (size_t i = 0; i < mk; i++) { double im; ndt_get(list->data.ndarray.data, i, dt, &el[i], &im); }
        }
    } else {
        for (size_t i = 0; i < m && ok; i++) {
            const Expr* r = list->data.function.args[i];
            if (E == 0) {
                if (!to_machine_double(r, &el[i])) ok = false;
                else nl_note_element(r, &el_inexact, &el_int, &el_each);
                continue;
            }
            if (!(r->type == EXPR_FUNCTION && r->data.function.head->type == EXPR_SYMBOL &&
                  r->data.function.head->data.symbol.name == SYM_List &&
                  (int64_t)r->data.function.arg_count == E)) { ok = false; break; }
            for (int64_t j = 0; j < E; j++) {
                const Expr* x = r->data.function.args[j];
                if (!to_machine_double(x, &el[i * (size_t)Ew + (size_t)j])) { ok = false; break; }
                nl_note_element(x, &el_inexact, &el_int, &el_each);
            }
        }
    }
    for (size_t i = 0; ok && i < nc; i++)
        if (!(el_inexact || binx[i] || carried[i])) ok = false;
    {
        /* the accumulator is inexact (checked above) in slots 0..A-1 */
        const uint32_t am = (UINT32_C(1) << A) - 1, em = ((UINT32_C(1) << Ew) - 1) << A;
        for (size_t i = 0; ok && i < nc; i++)
            if (!prog_settle(&prog[i], am | (el_inexact ? em : 0u),
                             el_int && !el_inexact ? em : 0u, el_each ? em : 0u)) ok = false;
    }
    size_t ms = 1;
    for (size_t i = 0; i < nc; i++) if (prog[i].max_stack > ms) ms = prog[i].max_stack;
    double* stack = ok ? malloc(sizeof(double) * ms) : NULL;
    double* hist = (ok && as_list) ? malloc(sizeof(double) * (m + 1) * (size_t)A) : NULL;
    if (ok && (!stack || (as_list && !hist))) ok = false;
    if (ok) {
        double regs[8], nxt[FOLD_VEC_MAX];
        nl_fp_clear();
        if (as_list) memcpy(hist, acc, sizeof(double) * (size_t)A);
        for (size_t s = 0; s < m && ok; s++) {
            memcpy(regs, acc, sizeof(double) * (size_t)A);
            memcpy(regs + A, el + s * (size_t)Ew, sizeof(double) * (size_t)Ew);
            for (size_t i = 0; i < nc; i++) {
                nxt[i] = numprog_run(&prog[i], regs, stack);
                if (!isfinite(nxt[i])) { ok = false; break; }
            }
            memcpy(acc, nxt, sizeof(double) * (size_t)A);
            if (as_list) memcpy(hist + (s + 1) * (size_t)A, acc, sizeof(double) * (size_t)A);
        }
    }
    for (size_t i = 0; i < nc; i++) prog_free(&prog[i]);
    free(stack); free(el);
    if (ok && nl_fp_raised()) ok = false;
    if (!ok) { free(hist); return NULL; }
    if (!as_list) {
        Expr* v[FOLD_VEC_MAX];
        for (int64_t i = 0; i < A; i++) v[i] = expr_new_real(acc[i]);
        return fold_list_of(v, (size_t)A);
    }
    int64_t dims[2] = { (int64_t)m + 1, A };
    void* buf = NULL;
    Expr* nd = ndbuild_open(2, dims, NDT_FLOAT64, &buf);
    if (nd) {
        memcpy(buf, hist, sizeof(double) * (m + 1) * (size_t)A);
        free(hist);
        return nd;
    }
    Expr** rows = malloc(sizeof(Expr*) * (m + 1));
    for (size_t s = 0; s <= m; s++) {
        Expr* v[FOLD_VEC_MAX];
        for (int64_t i = 0; i < A; i++) v[i] = expr_new_real(hist[s * (size_t)A + (size_t)i]);
        rows[s] = fold_list_of(v, (size_t)A);
    }
    free(hist);
    Expr* out = fold_list_of(rows, m + 1);
    free(rows);
    return out;
}

/* The width of a vector seed (a plain List of 1..FOLD_VEC_MAX elements), 0
 * for a scalar seed, -1 for anything else. */
static int64_t fold_seed_width(const Expr* x0) {
    if (x0->type == EXPR_FUNCTION && x0->data.function.head->type == EXPR_SYMBOL &&
        x0->data.function.head->data.symbol.name == SYM_List) {
        size_t n = x0->data.function.arg_count;
        return (n >= 1 && n <= FOLD_VEC_MAX) ? (int64_t)n : -1;
    }
    return 0;
}

/* The element width of a fold list: 0 scalar, k rows, -1 neither. */
static int64_t fold_elem_width(const Expr* list) {
    if (is_ndarray(list)) {
        if (list->data.ndarray.rank == 1) return 0;
        int64_t k = fold_row_width(list);
        return k ? k : -1;
    }
    if (list->type != EXPR_FUNCTION || list->data.function.arg_count == 0) return -1;
    int64_t k = fold_row_width(list);
    return k ? k : 0;
}

/* Fold/FoldList beyond the scalar machine path: a vector accumulator (machine
 * or exact) or an exact-integer scalar fold.  NULL declines. */
static Expr* numloop_fold_general(const Expr* f, const Expr* x0, const Expr* list,
                                  bool as_list) {
    if (numloop_off()) return NULL;
    int64_t A = fold_seed_width(x0);
    int64_t E = fold_elem_width(list);
    if (A < 0 || E < 0) return NULL;
    if (A > 0) {
        Expr* r = numloop_fold_vec_machine(f, x0, list, as_list, A, E);
        if (r) return r;
    }
    return numloop_fold_exact(f, x0, list, as_list, A, E);
}

Expr* numloop_fold(const Expr* f, const Expr* x0, const Expr* list) {
    if (nl_ruled(f, NULL, NULL)) return NULL;
    Expr* r = numloop_fold_impl(f, x0, list, false);
    return r ? r : numloop_fold_general(f, x0, list, false);
}

Expr* numloop_foldlist(const Expr* f, const Expr* x0, const Expr* list) {
    if (nl_ruled(f, NULL, NULL)) return NULL;
    Expr* r = numloop_fold_impl(f, x0, list, true);
    return r ? r : numloop_fold_general(f, x0, list, true);
}

/* ------------------------------------------------------------------------
 *  FixedPoint[f, x0]  (default SameTest, no application cap)
 * ---------------------------------------------------------------------- */
static Expr* numloop_fixedpoint_impl(const Expr* f, const Expr* x0, bool as_list) {
    if (numloop_off()) return NULL;

    double x;
    if (!to_machine_double(x0, &x)) return NULL;

    NumProg p;
    bool body_inexact;
    if (!compile_function(&p, f, 1, &body_inexact)) return NULL;
    if (!value_is_inexact(x0) && !body_inexact) { prog_free(&p); return NULL; }

    /* FixedPointList emits the seed unevaluated at out[[1]], so it needs a Real
     * seed even when the body would make every later iterate Real. The exact
     * seed also changes the LENGTH -- the interpreter's SameQ separates 1 from
     * 1., so FixedPointList[# + 0. &, 1] takes one extra step. */
    if (as_list && !value_is_inexact(x0)) { prog_free(&p); return NULL; }
    if (!nl_settle_iterate(&p, x0)) { prog_free(&p); return NULL; }

    double* stack = malloc(p.max_stack * sizeof(double));
    if (!stack) { prog_free(&p); return NULL; }

    /* Iterate x := f(x) until it stops changing (SameQ on machine reals is
     * exact double equality, matching the interpreter's expr_eq). A non-
     * converging orbit hits the safety cap and bails to the interpreter.
     *
     * FixedPointList keeps the seed and every iterate INCLUDING the repeated
     * final value, so the list ends ..., fp, fp -- that trailing duplicate is
     * what the interpreted path produces (FixedPointList[Cos, 1.0] has length
     * 92 with [[-1]] === [[-2]]) and the fast path has to reproduce it. */
    nl_fp_clear();
    bool bail = false;
    int64_t guard = 0;
    const int64_t CAP = 1000000;   /* == ITER_SAFETY_CAP */
    double cur = x;
    DVec acc = { NULL, 0, 0 };
    if (as_list && !dvec_push(&acc, cur)) bail = true;
    while (!bail) {
        double next = numprog_run(&p, &cur, stack);
        if (!isfinite(next)) { bail = true; break; }
        if (as_list && !dvec_push(&acc, next)) { bail = true; break; }
        bool same = (next == cur);
        cur = next;
        if (same) break;
        if (++guard >= CAP) { bail = true; break; }
    }
    free(stack);
    prog_free(&p);
    if (bail || nl_fp_raised()) { dvec_free(&acc); return NULL; }
    if (!as_list) return expr_new_real(cur);
    Expr* r = reals_to_list(acc.v, acc.n);
    dvec_free(&acc);
    return r;
}

Expr* numloop_fixedpoint(const Expr* f, const Expr* x0) {
    if (nl_ruled(f, NULL, NULL)) return NULL;
    return numloop_fixedpoint_impl(f, x0, false);
}

Expr* numloop_fixedpointlist(const Expr* f, const Expr* x0) {
    if (nl_ruled(f, NULL, NULL)) return NULL;
    return numloop_fixedpoint_impl(f, x0, true);
}

/* ------------------------------------------------------------------------
 *  NestWhile[f, x0, test]  (m = 1, default max / n; test a unary predicate)
 * ---------------------------------------------------------------------- */
static Expr* numloop_nestwhile_impl(const Expr* f, const Expr* x0, const Expr* test,
                                    bool as_list) {
    if (numloop_off()) return NULL;

    double x;
    if (!to_machine_double(x0, &x)) return NULL;

    /* test must be a pure Function whose body is a comparison of two
     * numeric-closed operands in Slot[1], e.g. (# < 100 &). */
    const Expr* tbody = NULL;
    if (test->type == EXPR_FUNCTION &&
        test->data.function.head->type == EXPR_SYMBOL &&
        test->data.function.head->data.symbol.name == SYM_Function) {
        if (test->data.function.arg_count == 1)
            tbody = test->data.function.args[0];
        else if (test->data.function.arg_count >= 2 &&
                 test->data.function.args[0]->type == EXPR_SYMBOL &&
                 test->data.function.args[0]->data.symbol.name == SYM_Null)
            tbody = test->data.function.args[1];
    }
    if (!tbody || tbody->type != EXPR_FUNCTION ||
        tbody->data.function.head->type != EXPR_SYMBOL ||
        tbody->data.function.arg_count != 2)
        return NULL;
    int op;
    if (!cmp_op(tbody->data.function.head->data.symbol.name, &op)) return NULL;

    NumProg pf, tl, tr;
    bool body_inexact;
    if (!compile_function(&pf, f, 1, &body_inexact)) return NULL;
    if (!value_is_inexact(x0) && !body_inexact) { prog_free(&pf); return NULL; }

    /* NestWhileList emits the seed unevaluated at out[[1]]. The scalar form
     * hands it back whole when the test fails on the first look, which is not
     * known until the loop runs -- so that case is caught after the loop. */
    if (as_list && !value_is_inexact(x0)) { prog_free(&pf); return NULL; }

    VarCtx vc = { .var_names = NULL, .nvars = 1, .slot_var = true };
    if (!numprog_compile(&tl, tbody->data.function.args[0], &vc)) { prog_free(&pf); return NULL; }
    if (!numprog_compile(&tr, tbody->data.function.args[1], &vc)) {
        prog_free(&pf); prog_free(&tl); return NULL;
    }
    if (!nl_settle_iterate(&pf, x0) || !nl_settle_iterate(&tl, x0) ||
        !nl_settle_iterate(&tr, x0)) {
        prog_free(&pf); prog_free(&tl); prog_free(&tr); return NULL;
    }

    size_t ms = pf.max_stack;
    if (tl.max_stack > ms) ms = tl.max_stack;
    if (tr.max_stack > ms) ms = tr.max_stack;
    double* stack = malloc(ms * sizeof(double));
    if (!stack) { prog_free(&pf); prog_free(&tl); prog_free(&tr); return NULL; }

    /* NestWhile: while test(current) holds, apply f; stop at the first value
     * that fails the test and return it. NestWhileList collects the seed and
     * every iterate up to and including that first failing value. */
    nl_fp_clear();
    bool bail = false;
    int64_t guard = 0;
    const int64_t CAP = 1000000;
    double cur = x;
    bool applied = false;
    DVec acc = { NULL, 0, 0 };
    if (as_list && !dvec_push(&acc, cur)) bail = true;
    while (!bail && cmp_eval(numprog_run(&tl, &cur, stack),
                             numprog_run(&tr, &cur, stack), op)) {
        cur = numprog_run(&pf, &cur, stack);
        applied = true;
        if (!isfinite(cur)) { bail = true; break; }
        if (as_list && !dvec_push(&acc, cur)) { bail = true; break; }
        if (++guard >= CAP) { bail = true; break; }
    }
    free(stack);
    prog_free(&pf); prog_free(&tl); prog_free(&tr);
    /* The test failed immediately: the answer is the seed itself, unevaluated,
     * so an exact seed must stay exact -- NestWhile[# + 0. &, 1, # < 0 &] is 1,
     * not 1.. Nothing was computed, so there is no work to lose by handing it
     * back to the interpreter. */
    if (!applied && !value_is_inexact(x0)) bail = true;
    if (bail || nl_fp_raised()) { dvec_free(&acc); return NULL; }
    if (!as_list) return expr_new_real(cur);
    Expr* r = reals_to_list(acc.v, acc.n);
    dvec_free(&acc);
    return r;
}

Expr* numloop_nestwhile(const Expr* f, const Expr* x0, const Expr* test) {
    if (nl_ruled(f, test, NULL)) return NULL;
    return numloop_nestwhile_impl(f, x0, test, false);
}

Expr* numloop_nestwhilelist(const Expr* f, const Expr* x0, const Expr* test) {
    if (nl_ruled(f, test, NULL)) return NULL;
    return numloop_nestwhile_impl(f, x0, test, true);
}

/* ------------------------------------------------------------------------
 *  Accumulate[list]
 *
 *  The one head here with no function argument to compile: its interpreted
 *  path builds a Plus[running, element] node and calls evaluate() on it once
 *  per element, which is the entire cost. The running sum below is that same
 *  binary double addition in the same order, so the two agree bit-for-bit.
 *
 *  The gate is every element a machine Real -- not merely convertible. A list
 *  that mixes exact and inexact keeps an EXACT prefix (Accumulate[{1, 2., 3}]
 *  is {1, 3., 6.}, whose first element is an Integer), and a uniform buffer of
 *  doubles cannot express that; requiring Real throughout makes the case
 *  unreachable instead of approximating it. Rational and BigInt elements, which
 *  to_machine_double would happily narrow, are excluded for the same reason.
 * ---------------------------------------------------------------------- */
Expr* numloop_accumulate(const Expr* list) {
    if (numloop_off()) return NULL;
    if (!list || list->type != EXPR_FUNCTION) return NULL;
    size_t n = list->data.function.arg_count;
    if (n == 0) return NULL;   /* trivial; let the interpreter copy it */

    for (size_t i = 0; i < n; i++)
        if (list->data.function.args[i]->type != EXPR_REAL) return NULL;

    double* out = malloc(n * sizeof(double));
    if (!out) return NULL;

    double sum = 0.0;
    for (size_t i = 0; i < n; i++) {
        sum = i ? sum + list->data.function.args[i]->data.real
                : list->data.function.args[i]->data.real;
        if (!isfinite(sum)) { free(out); return NULL; }   /* interpreter re-runs */
        out[i] = sum;
    }

    /* Accumulate preserves the argument's head, so this is not always a List. */
    Expr** items = malloc(n * sizeof(Expr*));
    if (!items) { free(out); return NULL; }
    for (size_t i = 0; i < n; i++) items[i] = expr_new_real(out[i]);
    free(out);
    Expr* r = expr_new_function(expr_copy(list->data.function.head), items, n);
    free(items);
    return r;
}

/* ------------------------------------------------------------------------
 *  Compiled boolean predicates -- Select / AllTrue / TakeWhile / ...
 *
 *  THE GAP THIS FILLS. Map[f, packed] has had a compiled fast path since the
 *  auto-compilation experiment (numloop_map above): the body becomes double
 *  bytecode and runs once per element with no evaluate() and no allocation.
 *  The seven heads that apply a BOOLEAN function -- Select, AllTrue, AnyTrue,
 *  NoneTrue, TakeWhile, LengthWhile, SelectFirst -- never got one. Every one of
 *  them opens with ndstruct_delist_repack, which materialises the buffer into
 *  one Expr per element and then calls the test through the interpreter, so
 *  they were the slowest numeric heads in the system by a wide margin:
 *  AllTrue[v, # > 0 &] over 10^6 measured 416 ms against np.all(v > 0)'s
 *  319 us.
 *
 *  compile_function cannot be used directly, because a comparison is not in the
 *  arithmetic subset it compiles -- NumProg's VM has no boolean value at all.
 *  So a predicate is compiled as a TREE of comparisons over NumProgs: each
 *  comparison operand is wrapped back up as a pure function with the original's
 *  parameter spec (function_with_body) and handed to compile_function unchanged.
 *  Nothing about the arithmetic subset is duplicated or has to be kept in sync.
 *
 *  THE TOLERANCE IS THE WHOLE CORRECTNESS QUESTION. Mathilda does not compare
 *  machine reals with C's `<`. compare_numeric (src/comparisons.c) treats two
 *  inexact operands as EQUAL when they agree to a relative 2^-46, so
 *  Less[1., 1. + 1.*^-15] is False where C says true. A compiled `a < b` would
 *  therefore answer differently from the interpreter on operands that are close
 *  but not identical -- silently, and only sometimes. pred_cmp below reproduces
 *  compare_numeric's inexact branch exactly, constant included.
 *
 *  That also fixes the domain: the fast path takes FLOAT64 buffers only. An
 *  int64 buffer is a list of exact Integers, and compare_numeric compares two
 *  exact operands through GMP with no tolerance at all -- a different rule,
 *  which this does not implement rather than approximate.
 * ---------------------------------------------------------------------- */

typedef enum { NPRED_CMP, NPRED_AND, NPRED_OR, NPRED_NOT } NumPredKind;

typedef struct NumPredNode {
    NumPredKind kind;
    NumProg     lhs, rhs;            /* NPRED_CMP */
    int         op;                  /* NPRED_CMP: cmp_op's encoding */
    /* A comparison operand that reads no variable is the same number for every
     * element -- and `# > 0.5` is the overwhelmingly common shape, so half the
     * VM work in the hot loop was re-deriving the constant 0.5 a million times.
     * Folded once at compile time instead. */
    bool        lhs_const, rhs_const;
    double      lhs_val,   rhs_val;
    struct NumPredNode *a, *b;       /* NPRED_AND / NPRED_OR / NPRED_NOT */
} NumPredNode;

/* Does this program read a variable, or is it the same value every time? */
static bool prog_reads_var(const NumProg* p) {
    for (size_t i = 0; i < p->ncode; i++)
        if (p->code[i].op == OP_VAR || p->code[i].op == OP_LOAD) return true;
    return false;
}

struct NumPred {
    NumPredNode* root;
    double*      stack;      /* scratch, sized for the deepest NumProg */
    size_t       max_stack;
};

static void pred_node_free(NumPredNode* n) {
    if (!n) return;
    if (n->kind == NPRED_CMP) { prog_free(&n->lhs); prog_free(&n->rhs); }
    pred_node_free(n->a);
    pred_node_free(n->b);
    free(n);
}

/* Rebuild the pure function `f` with `sub` in place of its body, so the result
 * has exactly f's parameter spec and compile_function resolves Slot[1] (or the
 * named parameter) in it the same way. Caller owns the result. */
static Expr* function_with_body(const Expr* f, const Expr* sub) {
    /* expr_copy takes a non-const pointer because it bumps a refcount, which is
     * a write to the node -- the same cast to_machine_double already makes. The
     * VALUE is not modified. */
    size_t fargc = f->data.function.arg_count;
    if (fargc == 1) {                                   /* Function[body] */
        Expr* a[1] = { expr_copy((Expr*)sub) };
        return expr_new_function(expr_new_symbol(SYM_Function), a, 1);
    }
    if (fargc >= 2) {                                   /* Function[params, body] */
        Expr* a[2] = { expr_copy(f->data.function.args[0]),
                       expr_copy((Expr*)sub) };
        return expr_new_function(expr_new_symbol(SYM_Function), a, 2);
    }
    return NULL;
}

/* Compile one comparison operand. Returns false if it is outside the subset. */
static bool pred_compile_side(NumProg* p, const Expr* f, const Expr* sub,
                              size_t arity) {
    Expr* wrapped = function_with_body(f, sub);
    if (!wrapped) return false;
    bool unused_inexact;
    bool ok = compile_function(p, wrapped, arity, &unused_inexact);
    expr_free(wrapped);
    return ok;
}

/* Fold whichever comparison operands are variable-free into plain doubles, so
 * the per-element loop runs the VM only for the sides that actually change.
 * A NON-FINITE constant is left unfolded on purpose: pred_run_node's isfinite
 * check is what hands the call back to the interpreter, and folding would skip
 * it. */
static void pred_fold_constants(NumPredNode* n, size_t max_stack) {
    double* scratch = malloc((max_stack ? max_stack : 1) * sizeof(double));
    if (!scratch) return;                 /* fold is an optimisation, not a need */
    double dummy = 0.0;
    if (!prog_reads_var(&n->lhs)) {
        double v = numprog_run(&n->lhs, &dummy, scratch);
        if (isfinite(v)) { n->lhs_const = true; n->lhs_val = v; }
    }
    if (!prog_reads_var(&n->rhs)) {
        double v = numprog_run(&n->rhs, &dummy, scratch);
        if (isfinite(v)) { n->rhs_const = true; n->rhs_val = v; }
    }
    free(scratch);
}

static NumPredNode* pred_compile_node(const Expr* f, const Expr* body,
                                      size_t arity, size_t* max_stack) {
    if (!body || body->type != EXPR_FUNCTION ||
        body->data.function.head->type != EXPR_SYMBOL)
        return NULL;

    const char* head = body->data.function.head->data.symbol.name;
    size_t argc = body->data.function.arg_count;

    /* Not[p] */
    if (head == SYM_Not && argc == 1) {
        NumPredNode* inner =
            pred_compile_node(f, body->data.function.args[0], arity, max_stack);
        if (!inner) return NULL;
        NumPredNode* n = calloc(1, sizeof(*n));
        if (!n) { pred_node_free(inner); return NULL; }
        n->kind = NPRED_NOT; n->a = inner;
        return n;
    }

    /* And[p, q, ...] / Or[p, q, ...] -- left-folded into a binary tree, which
     * preserves the interpreter's left-to-right short-circuit order. */
    if ((head == SYM_And || head == SYM_Or) && argc >= 2) {
        NumPredNode* acc =
            pred_compile_node(f, body->data.function.args[0], arity, max_stack);
        if (!acc) return NULL;
        for (size_t i = 1; i < argc; i++) {
            NumPredNode* rhs =
                pred_compile_node(f, body->data.function.args[i], arity, max_stack);
            if (!rhs) { pred_node_free(acc); return NULL; }
            NumPredNode* n = calloc(1, sizeof(*n));
            if (!n) { pred_node_free(acc); pred_node_free(rhs); return NULL; }
            n->kind = (head == SYM_And) ? NPRED_AND : NPRED_OR;
            n->a = acc; n->b = rhs;
            acc = n;
        }
        return acc;
    }

    /* Inequality[e1, op1, e2, op2, e3, ...] -- how a CHAINED comparison
     * actually parses. `0.25 < # < 0.75`, the ordinary way to write a band and
     * the shape every windowing predicate takes, is NOT a three-argument Less:
     * it is Inequality[0.25, Less, Slot[1], Less, 0.75], operands and operator
     * symbols alternating. Handling only Less/Greater declined it silently and
     * it measured 496 ms where the two-argument form beside it cost 12 ms.
     * (Checked with FullForm rather than assumed -- the first attempt at this
     * generalised the wrong head and changed nothing.) */
    if (head == SYM_Inequality && argc >= 3 && (argc % 2) == 1) {
        NumPredNode* acc = NULL;
        for (size_t i = 0; i + 2 < argc; i += 2) {
            const Expr* opsym = body->data.function.args[i + 1];
            int cop;
            if (opsym->type != EXPR_SYMBOL ||
                !cmp_op(opsym->data.symbol.name, &cop)) {
                pred_node_free(acc); return NULL;
            }
            NumPredNode* n = calloc(1, sizeof(*n));
            if (!n) { pred_node_free(acc); return NULL; }
            n->kind = NPRED_CMP; n->op = cop;
            if (!pred_compile_side(&n->lhs, f, body->data.function.args[i],
                                   arity)) {
                free(n); pred_node_free(acc); return NULL;
            }
            if (!pred_compile_side(&n->rhs, f, body->data.function.args[i + 2],
                                   arity)) {
                prog_free(&n->lhs); free(n); pred_node_free(acc); return NULL;
            }
            if (n->lhs.max_stack > *max_stack) *max_stack = n->lhs.max_stack;
            if (n->rhs.max_stack > *max_stack) *max_stack = n->rhs.max_stack;
            pred_fold_constants(n, *max_stack);
            if (!acc) { acc = n; continue; }
            NumPredNode* conj = calloc(1, sizeof(*conj));
            if (!conj) { pred_node_free(acc); pred_node_free(n); return NULL; }
            conj->kind = NPRED_AND; conj->a = acc; conj->b = n;
            acc = conj;
        }
        return acc;
    }

    /* An order comparison. Equal and Unequal are deliberately NOT here:
     * Mathilda's Equal on inexact operands routes through the same tolerance but
     * also has exact, symbolic and Indeterminate arms that this would have to
     * reproduce, and `x == c` is not how numeric predicates are written.
     *
     * THE CHAIN IS NOT OPTIONAL. `0.25 < # < 0.75` -- the ordinary way to write
     * a band, and the shape a windowing predicate always takes -- parses as a
     * THREE-argument Less, not as And[Less[0.25, #], Less[#, 0.75]]. Requiring
     * argc == 2 therefore declined the single most common non-trivial predicate
     * in the language, silently: measured 502 ms where the two-argument form
     * beside it cost 16 ms. Wolfram defines Less[a, b, c] as the conjunction of
     * the consecutive pairs, so that is what is built. */
    int op;
    if (argc >= 2 && cmp_op(head, &op)) {
        NumPredNode* acc = NULL;
        for (size_t i = 0; i + 1 < argc; i++) {
            NumPredNode* n = calloc(1, sizeof(*n));
            if (!n) { pred_node_free(acc); return NULL; }
            n->kind = NPRED_CMP; n->op = op;
            if (!pred_compile_side(&n->lhs, f, body->data.function.args[i],
                                   arity)) {
                free(n); pred_node_free(acc); return NULL;
            }
            if (!pred_compile_side(&n->rhs, f, body->data.function.args[i + 1],
                                   arity)) {
                prog_free(&n->lhs); free(n); pred_node_free(acc); return NULL;
            }
            if (n->lhs.max_stack > *max_stack) *max_stack = n->lhs.max_stack;
            if (n->rhs.max_stack > *max_stack) *max_stack = n->rhs.max_stack;
            pred_fold_constants(n, *max_stack);
            if (!acc) { acc = n; continue; }
            NumPredNode* conj = calloc(1, sizeof(*conj));
            if (!conj) { pred_node_free(acc); pred_node_free(n); return NULL; }
            conj->kind = NPRED_AND; conj->a = acc; conj->b = n;
            acc = conj;
        }
        return acc;
    }

    return NULL;
}

NumPred* numloop_pred_compile(const Expr* f) {
    if (nl_ruled(f, NULL, NULL)) return NULL;
    if (numloop_off()) return NULL;
    if (!f || f->type != EXPR_FUNCTION ||
        f->data.function.head->type != EXPR_SYMBOL ||
        f->data.function.head->data.symbol.name != SYM_Function)
        return NULL;

    /* The body sits where compile_function looks for it. Function[Null, body]
     * is the form Function[body] takes once the evaluator has seen it. */
    size_t fargc = f->data.function.arg_count;
    const Expr* body = NULL;
    if (fargc == 1) body = f->data.function.args[0];
    else if (fargc >= 2) body = f->data.function.args[1];
    if (!body) return NULL;

    size_t max_stack = 1;
    NumPredNode* root = pred_compile_node(f, body, 1, &max_stack);
    if (!root) return NULL;

    NumPred* p = calloc(1, sizeof(*p));
    if (!p) { pred_node_free(root); return NULL; }
    p->root = root;
    p->max_stack = max_stack;
    p->stack = malloc(max_stack * sizeof(double));
    if (!p->stack) { pred_node_free(root); free(p); return NULL; }
    return p;
}

void numloop_pred_free(NumPred* p) {
    if (!p) return;
    pred_node_free(p->root);
    free(p->stack);
    free(p);
}

/* compare_numeric's inexact branch -- the SAME helper it calls
 * (mth_machine_tolerant_cmp, equal_tol.h), so the predicate fast path and the
 * interpreter cannot disagree, Internal`$EqualTolerance included.  Two
 * infinities of one sign compare equal (identical values), not through a NaN
 * difference. */
static bool pred_cmp(double a, double b, int op) {
    int c = mth_machine_tolerant_cmp(a, b, mth_machine_equal_rel());
    return cmp_eval((double)c, 0.0, op);
}

/* Evaluate the tree at `x`. Returns false when any arithmetic intermediate is
 * non-finite: the interpreter would have gone complex or produced Infinity, so
 * the caller must abandon the whole fast path exactly as numloop_map does. */
static bool pred_run_node(const NumPredNode* n, const double* regs,
                          double* stack, bool* out) {
    switch (n->kind) {
        case NPRED_CMP: {
            double a = n->lhs_const ? n->lhs_val
                                    : numprog_run(&n->lhs, regs, stack);
            if (!isfinite(a)) return false;
            double b = n->rhs_const ? n->rhs_val
                                    : numprog_run(&n->rhs, regs, stack);
            if (!isfinite(b)) return false;
            *out = pred_cmp(a, b, n->op);
            return true;
        }
        case NPRED_NOT: {
            bool v;
            if (!pred_run_node(n->a, regs, stack, &v)) return false;
            *out = !v;
            return true;
        }
        case NPRED_AND: {
            bool v;
            if (!pred_run_node(n->a, regs, stack, &v)) return false;
            if (!v) { *out = false; return true; }        /* short-circuit */
            return pred_run_node(n->b, regs, stack, out);
        }
        default: {                                        /* NPRED_OR */
            bool v;
            if (!pred_run_node(n->a, regs, stack, &v)) return false;
            if (v) { *out = true; return true; }          /* short-circuit */
            return pred_run_node(n->b, regs, stack, out);
        }
    }
}

bool numloop_pred_run(NumPred* p, double x, bool* out) {
    /* A comparison on an infinity or NaN made along the way decides
     * differently from the interpreter (1/x > 0 at 0. is unevaluated there,
     * True here): decline, as the value paths do. */
    nl_fp_clear();
    return pred_run_node(p->root, &x, p->stack, out) && !nl_fp_raised();
}

/* ========================================================================
 *  Compiled unary functions over raw machine values (numloop.h, NumFn)
 *
 *  numloop_map's body, without the container: the same compile_function and
 *  numprog_run, so a caller that holds machine numbers in its own storage --
 *  a LinkedList's chunks -- maps them at exactly the speed and to exactly the
 *  bit of Map over a packed List, without gathering them into one.
 * ==================================================================== */
struct NumFn {
    NumProg p;
    double* stack;
    bool    body_inexact;
};

NumFn* numloop_fn_compile(const Expr* f) {
    if (nl_ruled(f, NULL, NULL)) return NULL;
    if (numloop_off()) return NULL;
    NumFn* fn = calloc(1, sizeof(*fn));
    if (!fn) return NULL;
    if (!compile_function(&fn->p, f, 1, &fn->body_inexact)) { free(fn); return NULL; }
    fn->stack = malloc((fn->p.max_stack ? fn->p.max_stack : 1) * sizeof(double));
    if (!fn->stack) { prog_free(&fn->p); free(fn); return NULL; }
    return fn;
}

bool numloop_fn_body_inexact(const NumFn* fn) { return fn->body_inexact; }

bool numloop_fn_run(NumFn* fn, double x, double* out) {
    nl_fp_clear();
    double r = numprog_run(&fn->p, &x, fn->stack);
    if (!isfinite(r) || nl_fp_raised()) return false;
    *out = r;
    return true;
}

void numloop_fn_free(NumFn* fn) {
    if (!fn) return;
    prog_free(&fn->p);
    free(fn->stack);
    free(fn);
}
