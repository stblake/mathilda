/* Mathilda — Compile[]: control-flow heads (If, Sum/Product, CompoundExpression, With/Module, Set/AddTo/..., Do, While/For).
 *
 * One of emit_node's per-category dispatch functions: returns 1 if `h` is
 * one of its heads (result in *out, valid iff c->ok), -1 if it is one but
 * could not be lowered, 0 if `h` belongs to another category. */
#include "compile_emit.h"
#include "compile.h"
#include "../arithmetic.h"
#include "../symtab.h"
#include "../sym_names.h"
#include "../sym_intern.h"
#include <string.h>
#include <math.h>
#include <stdlib.h>

/* Do[body, {x, lo, hi, di}] over machine reals, and Do[body, {x, list}] over a
 * rank-1 array: neither lowered, so the whole body went to the interpreter
 * (~3000-5000 ns an iteration).  The real form runs exactly the interpreter's
 * iteration (iter.h): count = Floor[(hi - lo)/di + tol] + 1 with
 * tol = Min[1e-14 (|lo| + |hi| + |di|)/|di|, 1/2], element k = lo + k di, the
 * last clamped to hi -- each operation in the C code's order, so the same bits;
 * a zero step, a NaN or a count past an int64 fails to the interpreter; the
 * step's sign, read once, picks the clamp.  The list form loads list[[k]].  Returns 0 when neither form applies. */
static bool loopctl_mentions(const Expr* e);
static int emit_do_real_or_list(Ctx* c, Expr* const* A, Val* out) {
    const Expr* sp = A[1];
    if (sp->type != EXPR_FUNCTION || sp->data.function.head->type != EXPR_SYMBOL
        || sp->data.function.head->data.symbol.name != SYM_List) return 0;
    size_t len = sp->data.function.arg_count;
    Expr* const* a = sp->data.function.args;
    if (len < 2 || len > 4 || a[0]->type != EXPR_SYMBOL || c->nscope >= CTX_MAX_SCOPE) return 0;
    const char* var = a[0]->data.symbol.name;
    Slot z; memset(&z, 0, sizeof z);
    int saved_top = c->temp_top;

    if (len == 2) {                                   /* {x, list} */
        CompileType lt;
        if (!infer_type(c, a[1], &lt) || !CT_IS_ARRAY(lt) || CT_RANK(lt) != 1) return 0;
        CompileType el = CT_ELEM(lt);
        if (!(el == CT_REAL || el == CT_INT || el == CT_COMPLEX)) return 0;
        /* no frame here: a Break[] / Continue[] would reach an enclosing loop */
        if (loopctl_mentions(A[0])) { c->ok = false; return -1; }
        Val av; if (!emit(c, a[1], &av)) return -1;
        int rn = alloc_temp(c), rk = alloc_temp(c), rc = alloc_temp(c), rx = alloc_temp(c);
        ins(c, OP_A_SIZE, (uint32_t)rn, (uint32_t)av.reg, 0, z);
        Slot k0; memset(&k0, 0, sizeof k0);
        ins(c, OP_CONST, (uint32_t)rk, 0, 0, k0);
        ins(c, OP_LT_I, (uint32_t)rc, (uint32_t)rk, (uint32_t)rn, z);
        size_t jz = c->n; ins(c, OP_JZ, 0, (uint32_t)rc, 0, z);
        size_t Lb = c->n;
        ins(c, a_load_op(el), (uint32_t)rx, (uint32_t)av.reg, (uint32_t)rk, z);
        c->scope[c->nscope].name = var; c->scope[c->nscope].reg = rx;
        c->scope[c->nscope].type = el; c->scope[c->nscope].built = false; c->nscope++;
        Val bod; bool ok = emit(c, A[0], &bod);
        c->nscope--;
        if (!ok) return -1;
        free_if_tmp(c, bod);
        Slot one; memset(&one, 0, sizeof one); one.i = 1;
        ins(c, OP_LOOP, (uint32_t)rk, (uint32_t)rn, (uint32_t)Lb, one);
        if (c->ok) c->code[jz].b = (uint32_t)c->n;
        c->temp_top = saved_top;
        free_if_tmp(c, av);
    } else {                                          /* {x, lo, hi[, di]} */
        CompileType tl, th, td = CT_INT;
        if (!infer_type(c, a[1], &tl) || !infer_type(c, a[2], &th)) return 0;
        if (len == 4 && !infer_type(c, a[3], &td)) return 0;
        if (!((tl == CT_REAL || tl == CT_INT) && (th == CT_REAL || th == CT_INT)
              && (td == CT_REAL || td == CT_INT))) return 0;
        bool real = tl == CT_REAL || th == CT_REAL || td == CT_REAL;
        if (!real) return 0;                          /* the integer Do below */
        if (loopctl_mentions(A[0])) { c->ok = false; return -1; }   /* as above */
        int rlo = alloc_temp(c), rhi = alloc_temp(c), rcnt = alloc_temp(c), rk = alloc_temp(c);
        int rc = alloc_temp(c), rx = alloc_temp(c), t1 = alloc_temp(c), t2 = alloc_temp(c);
        int rdi = alloc_temp(c), rad = alloc_temp(c), rpos = alloc_temp(c);
        Val lo, hi;
        if (!emit(c, a[1], &lo)) return -1;
        coerce(c, &lo, CT_REAL);
        ins(c, OP_MOVE, (uint32_t)rlo, (uint32_t)lo.reg, 0, z); free_if_tmp(c, lo);
        if (!emit(c, a[2], &hi)) return -1;
        coerce(c, &hi, CT_REAL);
        ins(c, OP_MOVE, (uint32_t)rhi, (uint32_t)hi.reg, 0, z); free_if_tmp(c, hi);
        if (!c->ok) return -1;
        Slot k; memset(&k, 0, sizeof k);
        if (len == 4) {
            Val dv; if (!emit(c, a[3], &dv)) return -1;
            coerce(c, &dv, CT_REAL);
            ins(c, OP_MOVE, (uint32_t)rdi, (uint32_t)dv.reg, 0, z); free_if_tmp(c, dv);
            if (!c->ok) return -1;
        } else { k.r = 1.0; ins(c, OP_CONST, (uint32_t)rdi, 0, 0, k); }
        ins(c, OP_ABS_R, (uint32_t)rad, (uint32_t)rdi, 0, z);
        k.r = 0.0; ins(c, OP_GT_RK, (uint32_t)rpos, (uint32_t)rdi, 0, k);
        /* q = (hi - lo)/di */
        ins(c, OP_SUB_R, (uint32_t)t1, (uint32_t)rhi, (uint32_t)rlo, z);
        ins(c, OP_DIV_R, (uint32_t)t1, (uint32_t)t1, (uint32_t)rdi, z);
        /* tol = Min[1e-14 ((|lo| + |hi|) + |di|) / |di|, 0.5] */
        ins(c, OP_ABS_R, (uint32_t)t2, (uint32_t)rlo, 0, z);
        ins(c, OP_ABS_R, (uint32_t)rx, (uint32_t)rhi, 0, z);
        ins(c, OP_ADD_R, (uint32_t)t2, (uint32_t)t2, (uint32_t)rx, z);
        ins(c, OP_ADD_R, (uint32_t)t2, (uint32_t)t2, (uint32_t)rad, z);
        k.r = 1e-14;    ins(c, OP_MUL_RK, (uint32_t)t2, (uint32_t)t2, 0, k);
        ins(c, OP_DIV_R, (uint32_t)t2, (uint32_t)t2, (uint32_t)rad, z);
        k.r = 0.5;      ins(c, OP_CONST, (uint32_t)rx, 0, 0, k);
        ins(c, OP_MIN_R, (uint32_t)t2, (uint32_t)t2, (uint32_t)rx, z);
        /* count = Max[Floor[q + tol] + 1, 0] (FLOOR_R fails past an int64) */
        ins(c, OP_ADD_R, (uint32_t)t1, (uint32_t)t1, (uint32_t)t2, z);
        ins(c, OP_FLOOR_R, (uint32_t)rcnt, (uint32_t)t1, 0, z);
        memset(&k, 0, sizeof k); k.i = 1;
        ins(c, OP_ADD_IK, (uint32_t)rcnt, (uint32_t)rcnt, 0, k);
        memset(&k, 0, sizeof k);
        ins(c, OP_CONST, (uint32_t)rk, 0, 0, k);
        ins(c, OP_MAX_I, (uint32_t)rcnt, (uint32_t)rcnt, (uint32_t)rk, z);
        ins(c, OP_LT_I, (uint32_t)rc, (uint32_t)rk, (uint32_t)rcnt, z);
        size_t jz = c->n; ins(c, OP_JZ, 0, (uint32_t)rc, 0, z);
        size_t Lb = c->n;
        /* x = lo + k di, clamped to hi as iter_real_at (the side by di's sign) */
        ins(c, OP_I2R, (uint32_t)rx, (uint32_t)rk, 0, z);
        ins(c, OP_MUL_R, (uint32_t)rx, (uint32_t)rx, (uint32_t)rdi, z);
        ins(c, OP_ADD_R, (uint32_t)rx, (uint32_t)rlo, (uint32_t)rx, z);
        size_t jneg = c->n; ins(c, OP_JZ, 0, (uint32_t)rpos, 0, z);
        ins(c, OP_MIN_R, (uint32_t)rx, (uint32_t)rhi, (uint32_t)rx, z);
        size_t jend = c->n; ins(c, OP_JMP, 0, 0, 0, z);
        if (c->ok) c->code[jneg].b = (uint32_t)c->n;
        ins(c, OP_MAX_R, (uint32_t)rx, (uint32_t)rhi, (uint32_t)rx, z);
        if (c->ok) c->code[jend].b = (uint32_t)c->n;
        c->scope[c->nscope].name = var; c->scope[c->nscope].reg = rx;
        c->scope[c->nscope].type = CT_REAL; c->scope[c->nscope].built = false; c->nscope++;
        Val bod; bool ok = emit(c, A[0], &bod);
        c->nscope--;
        if (!ok) return -1;
        free_if_tmp(c, bod);
        Slot one; memset(&one, 0, sizeof one); one.i = 1;
        ins(c, OP_LOOP, (uint32_t)rk, (uint32_t)rcnt, (uint32_t)Lb, one);
        if (c->ok) c->code[jz].b = (uint32_t)c->n;
        c->temp_top = saved_top;
    }
    int r0 = alloc_temp(c); Slot s0; memset(&s0, 0, sizeof s0);
    ins(c, OP_CONST, (uint32_t)r0, 0, 0, s0);
    out->reg = r0; out->tmp = true; out->type = CT_INT; out->built = false;
    return c->ok ? 1 : -1;
}

/* Widen a branch value to the join type -- or, under COMPILE_STRICT_JOIN, bail
 * when the two differ (see compile.h). */
static void join_coerce_e(Ctx* c, Val* v, CompileType t, const Expr* src) {
    if ((c->flags & COMPILE_STRICT_JOIN) && v->type != t) { c->ok = false; return; }
    /* An exact constant branch (If[x > 0, x, 1/2], Which[..., Pi]) is the
     * Rational or symbol itself in the interpreter, never its machine value. */
    if ((c->flags & COMPILE_STRICT_JOIN) && src && compile_exact_nonmachine_value(src)) {
        c->ok = false; return;
    }
    coerce(c, v, t);
}
static void join_coerce(Ctx* c, Val* v, CompileType t) { join_coerce_e(c, v, t, NULL); }

/* ------------------------------------------------------------------ *
 *  Whole-array rebinding: u = rhs on an owned array local             *
 * ------------------------------------------------------------------ *
 * A time-stepping loop -- Module[{u = u0}, Do[u = u + h (u^2 - u), {n}]; u] --
 * rebinds a whole array local every step.  Without this lowering the Set bailed
 * and took the whole body (loop, Module, function) to the interpreter.
 *
 * The local's register OWNS its buffer uniquely (the Module lowering copies a
 * borrowed initialiser with OP_A_COPY and adopts a temporary), which is what
 * lets u[[i]] = x write in place.  Rebinding keeps that invariant:
 *
 *   - the right-hand side is evaluated in full first, reading the OLD u (so
 *     u = RotateLeft[u] - u sees one consistent value), into a fresh buffer;
 *   - a fresh temporary is MOVED into the local's register (OP_A_XFER frees the
 *     old buffer and takes the handle -- no copy);
 *   - anything else (an argument, another local: v = u) is COPIED (OP_A_COPY),
 *     so the two names never share a buffer and a later in-place write to one
 *     cannot show through the other.  An argument is only ever read.
 *
 * Types: the right-hand side must have the local's rank and element type.  An
 * Integer local assigned a Real array (or the reverse, or Complex) is a type
 * change that the interpreter would make silently, so it refuses -- strict or
 * not, there is no element-type widening of a buffer here.  A change of LENGTH
 * is fine: the type records rank and element type, never dims, every consumer
 * reads the dims at run time, and LICM leaves any loop with array ops alone, so
 * u = Join[u, {1.}] grows the buffer exactly as the interpreter's u does.
 *
 * Presentation: Val.built says whether the interpreter would answer a List
 * whatever the arguments' spelling.  The scope records it once, at the local's
 * binding; a rebinding that would flip it refuses rather than misreport.
 *
 * Returns 0 when the target is not an owned array local (the caller's scalar
 * path then decides), 1 on success, -1 after a bail. */
/* Forget the open (not yet assigned) array locals bound at scope depth >= d. */
static void open_arr_trim(Ctx* c, int d) {
    int k = 0;
    for (int i = 0; i < c->nopen_arr; i++)
        if (c->open_arr[i].sidx < d) c->open_arr[k++] = c->open_arr[i];
    c->nopen_arr = k;
}

static int emit_array_rebind(Ctx* c, const Expr* target, const Expr* rhs, Val* out) {
    if (target->type != EXPR_SYMBOL) return 0;
    const char* nm = target->data.symbol.name;
    int sidx = -1;
    for (int s = c->nscope - 1; s >= 0; s--) if (c->scope[s].name == nm) { sidx = s; break; }
    if (sidx < 0) return 0;
    CompileType vt = c->scope[sidx].type;
    bool vbuilt = c->scope[sidx].built;
    int vreg = c->scope[sidx].reg;
    if (!CT_IS_ARRAY(vt) || ct_retain_op(vt)) return 0;
    /* an argument array is borrowed: never rebind the caller's handle; and a
     * rebinding inside a strip-mined body would see tiles, not arrays */
    if (!reg_is_owned_arr(vreg) || c->vector_mode || c->fusing) { c->ok = false; return -1; }
    Val rv;
    if (!emit(c, rhs, &rv)) return -1;
    int open = -1;                       /* looked up after the RHS: a nested scope compacts the table */
    for (int i = 0; i < c->nopen_arr; i++)
        if (c->open_arr[i].sidx == sidx && c->open_arr[i].reg == vreg && c->open_arr[i].name == nm)
            open = i;
    if (open >= 0 && rv.type == vt) {
        /* the first assignment of a local declared without a value fixes its
         * presentation; every later one must agree */
        vbuilt = c->scope[sidx].built = rv.built;
        c->open_arr[open] = c->open_arr[--c->nopen_arr];
    }
    if (!CT_IS_ARRAY(rv.type) || ct_retain_op(rv.type) || rv.type != vt || rv.built != vbuilt) {
        free_if_tmp(c, rv); c->ok = false; return -1;
    }
    Slot z; memset(&z, 0, sizeof z);
    if (rv.reg == vreg) {
        /* u = u: nothing to do */
    } else if (rv.tmp && reg_is_owned_arr(rv.reg)) {
        ins(c, OP_A_XFER, (uint32_t)vreg, (uint32_t)rv.reg, 0, z);   /* move the handle */
        pop_tmp(c, rv);
    } else {
        uint16_t f = (uint16_t)(((unsigned)CT_ELEM(vt) & 3u) << AF_R_SHIFT);
        ins_f(c, OP_A_COPY, f, (uint32_t)vreg, (uint32_t)rv.reg, 0, z);
        free_if_tmp(c, rv);
    }
    /* Set's value is the right-hand side, which now lives in u's register:
     * handed out borrowed, like a read of u. */
    out->reg = vreg; out->tmp = false; out->type = vt; out->built = vbuilt;
    return c->ok ? 1 : -1;
}

/* ------------------------------------------------------------------ *
 *  Break[] / Continue[]                                               *
 * ------------------------------------------------------------------ *
 * A Do / While / For owns the Break[] and Continue[] its body reaches through
 * statement heads only (CompoundExpression, If, Which, Switch, Module, Block,
 * With); a nested Do / While / For owns its own.  Such a loop pushes a frame,
 * the two heads emit an OP_JMP recorded in it, and the loop patches them when
 * its step (Continue) and exit (Break) are known.  Loop control under any
 * other head -- a Table, a Map, an inlined Function, a real or list iterator
 * -- would leave that construct mid-way, so the loop is refused (it ran
 * interpreted before: Do[If[i == 3, Continue[]]; x = x + i, {i, 10^5}] was
 * ~150x slower than its If rewrite). */
static bool loopctl_mentions(const Expr* e) {
    if (!e || e->type != EXPR_FUNCTION) return false;
    const Expr* hd = e->data.function.head;
    if (hd->type == EXPR_SYMBOL && e->data.function.arg_count == 0
        && (hd->data.symbol.name == SYM_Break || hd->data.symbol.name == SYM_Continue)) return true;
    if (loopctl_mentions(hd)) return true;
    for (size_t i = 0; i < e->data.function.arg_count; i++)
        if (loopctl_mentions(e->data.function.args[i])) return true;
    return false;
}
static bool loopctl_scan(const Expr* e) {
    if (!e || e->type != EXPR_FUNCTION) return true;
    const Expr* hd = e->data.function.head;
    if (hd->type != EXPR_SYMBOL) return !loopctl_mentions(e);
    const char* h = hd->data.symbol.name;
    size_t na = e->data.function.arg_count;
    if ((h == SYM_Break || h == SYM_Continue) && na == 0) return true;
    if (h == SYM_Do || h == SYM_While || h == SYM_For) return true;   /* their own */
    if (h == SYM_CompoundExpression || h == SYM_If || h == SYM_Which || h == SYM_Switch
        || h == SYM_Module || h == SYM_Block || h == SYM_With) {
        for (size_t i = 0; i < na; i++)
            if (!loopctl_scan(e->data.function.args[i])) return false;
        return true;
    }
    return !loopctl_mentions(e);
}
/* Open a frame for the loop whose body is `body`; false (c->ok cleared) when
 * the body's loop control is not this loop's to lower. */
static bool loopctl_push(Ctx* c, const Expr* body) {
    if (!loopctl_scan(body) || c->nloopf >= CTX_MAX_LOOPF) { c->ok = false; return false; }
    int k = c->nloopf++;
    c->loopf[k].nbrk = c->loopf[k].ncnt = 0;
    c->loopf[k].nslot = c->nslot;
    c->loopf[k].inlining = c->inlining;
    c->loopf[k].fusing = c->fusing;
    c->loopf[k].ctl_ok = true;
    return true;
}
/* Close the innermost frame: Continue[] goes to `cont`, Break[] to `brk`. */
static void loopctl_pop(Ctx* c, size_t cont, size_t brk) {
    if (c->nloopf <= 0) return;
    int k = --c->nloopf;
    if (!c->ok) return;
    for (int i = 0; i < c->loopf[k].nbrk; i++) c->code[c->loopf[k].brk[i]].b = (uint32_t)brk;
    for (int i = 0; i < c->loopf[k].ncnt; i++) c->code[c->loopf[k].cnt[i]].b = (uint32_t)cont;
}
/* Break[] / Continue[] inside the innermost frame: a jump, patched later. */
static int emit_loopctl(Ctx* c, bool is_break, Val* out) {
    if (c->nloopf <= 0) { c->ok = false; return -1; }
    int k = c->nloopf - 1;
    if (!c->loopf[k].ctl_ok || c->loopf[k].nslot != c->nslot || c->loopf[k].inlining != c->inlining
        || c->loopf[k].fusing != c->fusing || c->vector_mode) { c->ok = false; return -1; }
    int* nj = is_break ? &c->loopf[k].nbrk : &c->loopf[k].ncnt;
    if (*nj >= CTX_MAX_LOOPJ) { c->ok = false; return -1; }
    (is_break ? c->loopf[k].brk : c->loopf[k].cnt)[(*nj)++] = c->n;
    Slot z; memset(&z, 0, sizeof z);
    ins(c, OP_JMP, 0, 0, 0, z);
    Slot s0; memset(&s0, 0, sizeof s0);
    *out = emit_const(c, s0, CT_INT);                  /* never reached: a statement */
    return c->ok ? 1 : -1;
}

/* ------------------------------------------------------------------ *
 *  First-match-wins conditional ladders: Which / Switch / Piecewise    *
 * ------------------------------------------------------------------ *
 * All three reduce, in the interpreter, to "the first clause whose guard holds
 * wins; later clauses are dead".  Compiled, that is exactly If's branch
 * structure repeated: test a guard, jump past this clause if it fails, otherwise
 * evaluate its value into the one result register and jump clear of the rest.
 * collect_ladder turns each head's own spelling into a common list of rungs (and
 * the ladder's result type); emit_ladder lowers that list.  A rung with
 * key==NULL is the unconditional default; its value==NULL means the literal
 * Integer 0 (Piecewise's implied default), which needs no synthesized Expr. */

static bool sym_named(const Expr* e, const char* name) {
    return e && e->type == EXPR_SYMBOL && strcmp(e->data.symbol.name, name) == 0;
}
/* The bare `_` pattern (Blank[] with no head), Switch's catch-all form.  A typed
 * blank (`_Integer`) or a bound pattern (`x_`) is not one of these and declines,
 * so the whole Switch bails rather than guess a runtime match. */
static bool is_blank_pat(const Expr* e) {
    return e && e->type == EXPR_FUNCTION && e->data.function.head->type == EXPR_SYMBOL
        && e->data.function.head->data.symbol.name == SYM_Blank
        && e->data.function.arg_count == 0;
}
/* Fold one rung value's type into the running result type.  A NULL value is the
 * synthesized Integer 0 default. */
static bool ladder_fold_rt(Ctx* c, const Expr* value, CompileType* rt, bool* have) {
    CompileType t;
    if (value == NULL) t = CT_INT;
    else if (!infer_type(c, value, &t)) return false;
    if (CT_NOT_SCALAR(t)) return false;
    if (!*have) { *rt = t; *have = true; }
    else if (*rt != t) { *rt = num_common(*rt, t); if ((int)*rt < 0) return false; }
    return true;
}

/* Pure predicate — never touches c->ok, so infer_type can call it speculatively.
 * Emit callers clear c->ok on a false return; infer callers just propagate it. */
bool collect_ladder(Ctx* c, const char* h, Expr** A, size_t na,
                    Rung* rungs, int* nr_out, bool* has_default_out, CompileType* rt_out) {
    int nr = 0; bool has_default = false, have_rt = false; CompileType rt = CT_ERR;
    #define LADDER_PUSH(k_, v_) do { \
        if (nr >= COND_CHAIN_MAX) return false; \
        if (!ladder_fold_rt(c, (v_), &rt, &have_rt)) return false; \
        if (rungs) { rungs[nr].key = (k_); rungs[nr].value = (v_); } \
        nr++; \
    } while (0)

    if (strcmp(h, "Which") == 0) {
        if (na == 0 || na % 2 != 0) return false;
        for (size_t i = 0; i + 1 < na; i += 2) {
            const Expr* cond = A[i]; const Expr* val = A[i + 1];
            if (sym_named(cond, "False")) continue;                 /* clause dropped */
            if (sym_named(cond, "True")) { LADDER_PUSH(NULL, val); has_default = true; break; }
            LADDER_PUSH(cond, val);
        }
    } else if (strcmp(h, "Switch") == 0) {
        if (na < 3 || na % 2 == 0) return false;
        CompileType dt;                                             /* discriminant scalar-numeric */
        if (!infer_type(c, A[0], &dt) || CT_NOT_SCALAR(dt) || dt == CT_BOOL) return false;
        for (size_t i = 1; i + 1 < na; i += 2) {
            const Expr* form = A[i]; const Expr* val = A[i + 1];
            if (is_blank_pat(form)) { LADDER_PUSH(NULL, val); has_default = true; break; }
            Slot im; CompileType ft;
            if (!literal(form, &im, &ft)) return false;             /* only literal forms or `_` */
            LADDER_PUSH(form, val);
        }
    } else if (strcmp(h, "Piecewise") == 0) {
        if (na < 1 || na > 2) return false;
        const Expr* cl = A[0];
        if (cl->type != EXPR_FUNCTION || cl->data.function.head->type != EXPR_SYMBOL
            || cl->data.function.head->data.symbol.name != SYM_List) return false;
        for (size_t i = 0; i < cl->data.function.arg_count; i++) {
            const Expr* pr = cl->data.function.args[i];
            if (pr->type != EXPR_FUNCTION || pr->data.function.head->type != EXPR_SYMBOL
                || pr->data.function.head->data.symbol.name != SYM_List
                || pr->data.function.arg_count != 2) return false;
            const Expr* val = pr->data.function.args[0];
            const Expr* cond = pr->data.function.args[1];
            if (sym_named(cond, "False")) continue;
            if (sym_named(cond, "True")) { LADDER_PUSH(NULL, val); has_default = true; break; }
            LADDER_PUSH(cond, val);
        }
        if (!has_default) {                                          /* implied default */
            LADDER_PUSH(NULL, (na == 2) ? A[1] : NULL);              /* NULL value => Integer 0 */
            has_default = true;
        }
    } else return false;
    #undef LADDER_PUSH
    if (!have_rt) return false;                                     /* no live value => no result */
    *nr_out = nr; *has_default_out = has_default; *rt_out = rt;
    return true;
}

/* Lower the collected rungs into result register `rr` (declared type `rt`).  For
 * Switch, `disc` is the already-emitted discriminant (borrowed — the caller frees
 * it) and a rung's guard is `disc == key` at the common numeric type; otherwise
 * the guard is `key` itself, which must be Boolean.  With no default a run that
 * matches nothing hits OP_FAIL, handing the call back to the interpreter — which
 * is exactly what a fall-through Which (Null) or an unmatched Switch (unevaluated)
 * does there. */
static bool emit_ladder(Ctx* c, int rr, CompileType rt, const Rung* rungs,
                        int nrungs, const Val* disc, bool has_default, Val* out) {
    Slot z = { 0 };
    size_t ends[COND_CHAIN_MAX]; int nends = 0;
    for (int i = 0; i < nrungs; i++) {
        bool is_default = (rungs[i].key == NULL);
        size_t jz = 0;
        if (!is_default) {
            Val g;
            if (disc) {                             /* Switch: guard is `disc == form` */
                Val f; if (!emit(c, rungs[i].key, &f)) return false;
                Val d = *disc; d.tmp = false;       /* borrow: binop must not consume it */
                CompileType t = num_common(d.type, f.type);
                if ((int)t < 0) { c->ok = false; return false; }
                coerce(c, &d, t); coerce(c, &f, t);
                uint16_t op = t == CT_COMPLEX ? OP_EQ_C : t == CT_INT ? OP_EQ_I : OP_EQ_R;
                g = binop(c, op, d, f, CT_BOOL);
            } else {
                if (!emit(c, rungs[i].key, &g)) return false;
                if (g.type != CT_BOOL) { c->ok = false; return false; }
            }
            jz = c->n; ins(c, OP_JZ, 0, (uint32_t)g.reg, 0, z);
            free_if_tmp(c, g);
        }
        Val v;
        if (rungs[i].value == NULL) { Slot k = { 0 }; v = emit_const(c, k, CT_INT); }  /* default 0 */
        else if (!emit(c, rungs[i].value, &v)) return false;
        if (CT_NOT_SCALAR(v.type)) { c->ok = false; return false; }
        join_coerce_e(c, &v, rt, rungs[i].value);
        ins(c, OP_MOVE, (uint32_t)rr, (uint32_t)v.reg, 0, z);
        free_if_tmp(c, v);
        if (!is_default) {
            if (nends >= COND_CHAIN_MAX) { c->ok = false; return false; }
            ends[nends++] = c->n; ins(c, OP_JMP, 0, 0, 0, z);
            if (c->ok) c->code[jz].b = (uint32_t)c->n;   /* label: next rung */
        }
    }
    if (!has_default) ins(c, OP_FAIL, 0, 0, 0, z);
    for (int i = 0; i < nends; i++) if (c->ok) c->code[ends[i]].b = (uint32_t)c->n;
    out->reg = rr; out->tmp = true; out->type = rt;
    return c->ok;
}

int emit_ctrl(Ctx* c, const char* h, const Expr* e, Expr** A, size_t na, Val* out) {
    if (na == 0 && (strcmp(h, "Break") == 0 || strcmp(h, "Continue") == 0))
        return emit_loopctl(c, h[0] == 'B', out);
    (void)e;
    /*
     * If[cond, then] -- no else branch. A STATEMENT, not a value: the
     * interpreter answers Null when cond is False, so this lowers exactly like
     * While (guard, jump over the body, answer the integer 0) and joins
     * stmt_valued_head so the 0 can never be the program's result.
     *
     * Omitting this was not a small gap. The compilable subset is a cliff, not a
     * slope -- one head outside it costs the WHOLE body -- and `If[test, var =
     * val]` is how anyone writes a running maximum or a conditional store. Both
     * a Sieve of Eratosthenes and a Collatz longest-chain search failed to
     * compile on this single form, and so ran interpreted: Collatz to 10^6 took
     * 240 s instead of 0.35 s. docs/design/compile.md section 11 specified it
     * ("If[c,t] -> f = Null only valid where the value is unused"); it was simply
     * never emitted.
     */
    if (strcmp(h, "If") == 0 && na == 2) {
        Slot z = { 0 };
        Val cond; if (!emit(c, A[0], &cond)) return -1;
        if (cond.type != CT_BOOL) { c->ok = false; return -1; }
        size_t jz = c->n; ins(c, OP_JZ, 0, (uint32_t)cond.reg, 0, z);
        free_if_tmp(c, cond);
        Val th; if (!emit(c, A[1], &th)) return -1;
        free_if_tmp(c, th);                    /* value discarded, as While's body is */
        if (c->ok) c->code[jz].b = (uint32_t)c->n;   /* end label */
        int r0 = alloc_temp(c); Slot s0; s0.i = 0;
        ins(c, OP_CONST, (uint32_t)r0, 0, 0, s0);
        out->reg = r0; out->tmp = true; out->type = CT_INT;
        return c->ok ? 1 : -1;
    }

    /* MemoryConstrained[body, b] / [body, b, fail]:
     *         MC_ENTER  b, H          push the frame and the handler H
     *         <body> -> rr
     *         MC_LEAVE  H             pop; jump to H if the frame tripped
     *         JMP end
     *     H:  <fail> -> rr            (2-arg form: FAIL -> the interpreter)
     *   end:
     * An allocation refused inside the body reaches vm_fail, which resumes at
     * H; the body's array temporaries are reclaimed by the usual register
     * overwrite / arr_sweep discipline. */
    if (strcmp(h, "MemoryConstrained") == 0 && (na == 2 || na == 3)) {
        if (compile_mc_infinite(A[1])) return emit(c, A[0], out) ? 1 : -1;
        CompileType rt;
        if (!compile_mc_type(c, A, na, &rt)) { c->ok = false; return -1; }
        Slot z = { 0 };
        Val bud; if (!emit(c, A[1], &bud)) return -1;
        if (bud.type != CT_INT) { c->ok = false; return -1; }
        size_t enter = c->n; ins(c, OP_MC_ENTER, 0, (uint32_t)bud.reg, 0, z);
        free_if_tmp(c, bud);
        Val bv; if (!emit(c, A[0], &bv)) return -1;
        int rr = -1;
        if (na == 3) {
            if (CT_NOT_SCALAR(bv.type)) { c->ok = false; return -1; }
            join_coerce_e(c, &bv, rt, A[0]);
            rr = alloc_temp(c);
            ins(c, OP_MOVE, (uint32_t)rr, (uint32_t)bv.reg, 0, z);
            free_if_tmp(c, bv);
        }
        size_t leave = c->n; ins(c, OP_MC_LEAVE, 0, 0, 0, z);
        size_t jmp = c->n; ins(c, OP_JMP, 0, 0, 0, z);
        if (c->ok) c->code[enter].b = c->code[leave].b = (uint32_t)c->n;   /* H */
        if (na == 3) {
            Val fv; if (!emit(c, A[2], &fv)) return -1;
            if (CT_NOT_SCALAR(fv.type)) { c->ok = false; return -1; }
            join_coerce_e(c, &fv, rt, A[2]);
            ins(c, OP_MOVE, (uint32_t)rr, (uint32_t)fv.reg, 0, z);
            free_if_tmp(c, fv);
            out->reg = rr; out->tmp = true; out->type = rt;
        } else {
            ins(c, OP_FAIL, 0, 0, 0, z);
            *out = bv;
        }
        if (c->ok) c->code[jmp].b = (uint32_t)c->n;   /* end */
        return c->ok ? 1 : -1;
    }

    /* If[cond, then, else]: branch control flow.  Result lands in one register
     * that whichever branch runs writes; the other branch is jumped over. */
    if (strcmp(h, "If") == 0 && na == 3) {
        CompileType tt, te;
        if (!infer_type(c, A[1], &tt) || !infer_type(c, A[2], &te)) { c->ok = false; return -1; }
        CompileType rt = (tt == te) ? tt : num_common(tt, te);
        /* An array result would have to be copied into the branch-join register;
         * a MOVE only duplicates the handle, so array-valued branches are not in
         * the M3a subset (see docs/design/compile_state.md). A LinkedList value
         * (AppendTo[l, v] in both branches) is the same: its handle lives in an
         * array register, and moving it into the scalar join register corrupted
         * the run -- If[c, AppendTo[l, 1.], PrependTo[l, 2.]] in a Do aborted. */
        if ((int)rt < 0 || CT_NOT_SCALAR(rt) || CT_IS_LLIST(rt)) { c->ok = false; return -1; }
        int rr = alloc_temp(c);                     /* persistent result reg */
        Slot z = { 0 };
        Val cond; if (!emit(c, A[0], &cond)) return -1;
        if (cond.type != CT_BOOL) { c->ok = false; return -1; }
        size_t jz = c->n; ins(c, OP_JZ, 0, (uint32_t)cond.reg, 0, z);
        free_if_tmp(c, cond);
        Val th; if (!emit(c, A[1], &th)) return -1;
        if (CT_NOT_SCALAR(th.type)) { c->ok = false; return -1; }
        join_coerce_e(c, &th, rt, A[1]);
        ins(c, OP_MOVE, (uint32_t)rr, (uint32_t)th.reg, 0, z);
        free_if_tmp(c, th);
        size_t jmp = c->n; ins(c, OP_JMP, 0, 0, 0, z);
        if (c->ok) c->code[jz].b = (uint32_t)c->n;   /* else label */
        Val el; if (!emit(c, A[2], &el)) return -1;
        if (CT_NOT_SCALAR(el.type)) { c->ok = false; return -1; }
        join_coerce_e(c, &el, rt, A[2]);
        ins(c, OP_MOVE, (uint32_t)rr, (uint32_t)el.reg, 0, z);
        free_if_tmp(c, el);
        if (c->ok) c->code[jmp].b = (uint32_t)c->n;   /* end label */
        out->reg = rr; out->tmp = true; out->type = rt;
        return c->ok ? 1 : -1;
    }

    /* Which / Switch / Piecewise: a first-match-wins conditional ladder.  See the
     * collect_ladder / emit_ladder pair above. */
    if (strcmp(h, "Which") == 0 || strcmp(h, "Switch") == 0 || strcmp(h, "Piecewise") == 0) {
        Rung rungs[COND_CHAIN_MAX]; int nr; bool has_default; CompileType rt;
        if (!collect_ladder(c, h, A, na, rungs, &nr, &has_default, &rt)) { c->ok = false; return -1; }
        if (CT_NOT_SCALAR(rt) || CT_IS_LLIST(rt)) { c->ok = false; return -1; }   /* see If */
        int rr = alloc_temp(c);                       /* persistent result register */
        if (strcmp(h, "Switch") == 0) {
            /* The discriminant is emitted once and stays live across every rung
             * (freed after the ladder); rr sits below it so the LIFO temp stack
             * unwinds cleanly. */
            Val disc; if (!emit(c, A[0], &disc)) return -1;
            if (CT_NOT_SCALAR(disc.type) || disc.type == CT_BOOL) { c->ok = false; return -1; }
            bool ok = emit_ladder(c, rr, rt, rungs, nr, &disc, has_default, out);
            free_if_tmp(c, disc);
            return ok ? 1 : -1;
        }
        return emit_ladder(c, rr, rt, rungs, nr, NULL, has_default, out) ? 1 : -1;
    }

    /* Sum[body, {i, lo, hi}] / Product[...]: integer-counted accumulation loop.
     * The loop variable lives in a scoped register; the accumulator survives the
     * body's temporaries and is the result. */
    if ((strcmp(h, "Sum") == 0 || strcmp(h, "Product") == 0) && na == 2) {
        bool prod = h[0] == 'P';
        LoopSpec s;
        /* Named iterator required — see the matching note in infer_type. */
        if (!loop_spec_parse(A[1], &s) || !s.var || !loop_spec_int_bounds(c, &s)
            || c->nscope >= CTX_MAX_SCOPE) { c->ok = false; return -1; }  /* integer iteration only */
        /* the interpreter keeps its own count; a body assigning i cannot run on it */
        if (compile_assigns_symbol(A[0], s.var)) { c->ok = false; return -1; }
        /* body type with i bound as INT */
        c->scope[c->nscope].name = s.var; c->scope[c->nscope].reg = 0;
        c->scope[c->nscope].type = CT_INT; c->nscope++;
        CompileType T; bool okT = infer_type(c, A[0], &T);
        c->nscope--;
        /* An array accumulator would need a per-iteration copy, not a MOVE. */
        if (!okT || T == CT_BOOL || CT_NOT_SCALAR(T)) { c->ok = false; return -1; }
        Slot z = { 0 };
        int racc = alloc_temp(c), rhi = alloc_temp(c), ri = alloc_temp(c);
        Slot iz; iz.i = 0; if (T == CT_INT) iz.i = prod ? 1 : 0; else if (T == CT_REAL) iz.r = prod ? 1.0 : 0.0; else iz.z = prod ? 1.0 : 0.0;
        ins(c, OP_CONST, (uint32_t)racc, 0, 0, iz);
        if (!emit_loop_bound(c, s.lo, ri)) return -1;
        if (!emit_loop_bound(c, s.hi, rhi)) return -1;
        c->scope[c->nscope].name = s.var; c->scope[c->nscope].reg = ri;
        c->scope[c->nscope].type = CT_INT; c->nscope++;
        uint16_t acc = prod ? (T == CT_INT ? OP_MUL_I : T == CT_REAL ? OP_MUL_R : OP_MUL_C)
                            : (T == CT_INT ? OP_ADD_I : T == CT_REAL ? OP_ADD_R : OP_ADD_C);
        if (s.di == 1) {
            /* Unit step: Do's fused shape (compile review P2/B2) -- the entry
             * guard once, the bound as hi + 1 (force-checked: hi = INT64_MAX
             * bails rather than wrap), and OP_LOOP's increment-test-branch in
             * place of INC, LE, JZ and JMP on every iteration. */
            Slot one; memset(&one, 0, sizeof one); one.i = 1;
            int rc = alloc_temp(c), rend = alloc_temp(c);
            ins(c, OP_LE_I, (uint32_t)rc, (uint32_t)ri, (uint32_t)rhi, z);
            size_t jz = c->n; ins(c, OP_JZ, 0, (uint32_t)rc, 0, z);
            ins(c, OP_CONST, (uint32_t)rc, 0, 0, one);
            ins_f(c, OP_ADD_I, IF_FORCECHK, (uint32_t)rend, (uint32_t)rhi, (uint32_t)rc, z);
            size_t Lb = c->n;
            Val rb; if (!emit(c, A[0], &rb)) { c->nscope--; return -1; }
            if (CT_NOT_SCALAR(rb.type)) { c->nscope--; c->ok = false; return -1; }
            coerce(c, &rb, T);
            ins(c, acc, (uint32_t)racc, (uint32_t)racc, (uint32_t)rb.reg, z);
            free_if_tmp(c, rb);
            ins(c, OP_LOOP, (uint32_t)ri, (uint32_t)rend, (uint32_t)Lb, one);
            if (c->ok) c->code[jz].b = (uint32_t)c->n;           /* loop-exit label */
            c->temp_top -= 2;                                   /* rc, rend */
        } else {
        size_t L = c->n;
        int rc = alloc_temp(c);
        ins(c, s.di > 0 ? OP_LE_I : OP_GE_I, (uint32_t)rc, (uint32_t)ri, (uint32_t)rhi, z);
        size_t jz = c->n; ins(c, OP_JZ, 0, (uint32_t)rc, 0, z);
        c->temp_top--;                                          /* free the guard temp */
        Val rb; if (!emit(c, A[0], &rb)) { c->nscope--; return -1; }
        if (CT_NOT_SCALAR(rb.type)) { c->nscope--; c->ok = false; return -1; }
        coerce(c, &rb, T);
        ins(c, acc, (uint32_t)racc, (uint32_t)racc, (uint32_t)rb.reg, z);
        free_if_tmp(c, rb);
        /* Force-check the counter step (Sum/Product), same reason as Do: a
         * wrapped counter at the int64 edge never terminates. IF_FORCECHK. */
        Slot step; step.i = s.di; ins_f(c, OP_INC_I, IF_FORCECHK, (uint32_t)ri, 0, 0, step);
        ins(c, OP_JMP, 0, 0, (uint32_t)L, z);
        if (c->ok) c->code[jz].b = (uint32_t)c->n;               /* loop-exit label */
        }
        c->nscope--;
        c->temp_top -= 2;                                       /* free ri, rhi; racc is result */
        out->reg = racc; out->tmp = true; out->type = T;
        return c->ok ? 1 : -1;
    }

    /* ---- procedural constructs: local variables, mutation, loops ---- */

    /* CompoundExpression[e1,...,en]: run each for side effects, return the last. */
    if (strcmp(h, "CompoundExpression") == 0 && na >= 1) {
        for (size_t i = 0; i + 1 < na; i++) { Val v; if (!emit(c, A[i], &v)) return -1; free_if_tmp(c, v); }
        return emit(c, A[na - 1], out);
    }

    /* With[{v=init,...}, body] / Module[{v or v=init,...}, body]: numeric locals
     * as mutable registers.  The body result is relocated onto the first local's
     * register so the locals free cleanly (LIFO). */
    if ((strcmp(h, "With") == 0 || (strcmp(h, "Module") == 0 || strcmp(h, "Block") == 0)) && na == 2
        && !c->ll_module_inner) {
        /* A LinkedList[] local's element type is a guess until a push shows
         * it; a push of another type names the type it wants, and the body is
         * lowered again with it (compile_llist.c, llist_retry). Each attempt is
         * the ordinary lowering below, entered with ll_module_inner set. */
        EmitMark mk = emit_mark(c);
        for (int attempt = 0; ; attempt++) {
            c->ll_want_name = NULL;
            c->ll_module_inner = true;
            int r = emit_ctrl(c, h, e, A, na, out);
            c->ll_module_inner = false;
            if (r > 0 || attempt >= 3 || !llist_retry(c, A[0])) return r;
            emit_rollback(c, mk);
        }
    }
    if ((strcmp(h, "With") == 0 || (strcmp(h, "Module") == 0 || strcmp(h, "Block") == 0)) && na == 2) {
        c->ll_module_inner = false;   /* nested Modules run their own retry */
        const Expr* L = A[0];
        if (L->type != EXPR_FUNCTION || L->data.function.head->type != EXPR_SYMBOL
            || L->data.function.head->data.symbol.name != SYM_List
            || L->data.function.arg_count == 0
            || (int)(c->nscope + L->data.function.arg_count) > CTX_MAX_SCOPE) { c->ok = false; return -1; }
        size_t nl = L->data.function.arg_count;
        Slot z = { 0 };
        int base_reg = -1, pushed = 0;
        /* Array locals (M3c) get a register in the ARRAY bank on top of their
         * scalar slot, which stays allocated but unused: keeping every local's
         * scalar register in one run is what makes the single temp_top reset at
         * the end correct whatever mix of kinds the locals are. */
        int arr_entry = c->arr_top, arr_regs[16], narr = 0;
        int scope_entry = c->nscope;
        open_arr_trim(c, scope_entry);   /* drop any left by a rolled-back lowering */
        CompileType utypes[64];
        bool infer_locals = (c->flags & COMPILE_INFER_LOCALS) && (strcmp(h, "Module") == 0 || strcmp(h, "Block") == 0);
        if (infer_locals && (nl > 64 || !module_uninit_local_types(c, L, A[1], utypes))) {
            c->ok = false; return -1;
        }
        /* A user's Compile[] keeps the Real register as its fallback, but takes
         * the inferred type whenever every assignment agrees on one: an
         * Integer-only local (x = k; ... EvenQ[x]) was a Real register, so
         * EvenQ/Mod/Quotient on it refused and the WHOLE body ran in the
         * interpreter (review P1.3, Collatz ~3000x).  infer_type below makes
         * the same choice (module_local_types_opportunistic). */
        if (!infer_locals && (strcmp(h, "Module") == 0 || strcmp(h, "Block") == 0) && nl <= 64 &&
            module_local_types_opportunistic(c, L, A[1], utypes))
            infer_locals = true;
        for (size_t i = 0; i < nl; i++) {
            const Expr* spec = L->data.function.args[i];
            const char* vname = NULL; const Expr* init = NULL;
            if (spec->type == EXPR_SYMBOL) vname = spec->data.symbol.name;
            else if (spec->type == EXPR_FUNCTION && spec->data.function.head->type == EXPR_SYMBOL
                     && spec->data.function.head->data.symbol.name == SYM_Set
                     && spec->data.function.arg_count == 2
                     && spec->data.function.args[0]->type == EXPR_SYMBOL) {
                vname = spec->data.function.args[0]->data.symbol.name; init = spec->data.function.args[1];
            } else { c->nscope -= pushed; c->ok = false; return -1; }
            int reg = alloc_temp(c);
            if (base_reg < 0) base_reg = reg;
            CompileType vt = CT_REAL;
            if (init) {
                const char* saved_init = c->ll_init_name;
                c->ll_init_name = vname;      /* LinkedList[] takes this local's guess */
                Val iv; bool oki = emit(c, init, &iv);
                c->ll_init_name = saved_init;
                if (!oki) { c->nscope -= pushed; return -1; }
                if (ct_has_value_semantics(iv.type) && strcmp(h, "With") == 0) {
                    /* A With constant cannot be assigned in the interpreter, so
                     * a lowering that lets the body update it would invent a
                     * result: decline. */
                    c->nscope -= pushed; c->ok = false; return -1;
                }
                if (ct_retain_op(iv.type)) {   /* a list or PVector: shared ownership */
                    /* A list local holds a REFERENCE: a new list is adopted, an
                     * existing one (an argument, another local) is retained, so
                     * `b = a` mutates a, exactly as in the interpreter.  A
                     * PVector local holds a VALUE: adopted or retained the same
                     * way, and a retained one is never changed in place (its
                     * reference count is above one), so `b = a` keeps a. */
                    if (narr >= (int)(sizeof arr_regs / sizeof arr_regs[0])) {
                        c->nscope -= pushed; c->ok = false; return -1;
                    }
                    int areg;
                    if (iv.tmp && reg_is_owned_arr(iv.reg)) areg = iv.reg;
                    else {
                        areg = alloc_arr(c);
                        ins(c, ct_retain_op(iv.type),
                            (uint32_t)areg, (uint32_t)iv.reg, 0, z);
                    }
                    arr_regs[narr++] = areg;
                    c->scope[c->nscope].name = vname; c->scope[c->nscope].reg = areg;
                    c->scope[c->nscope].type = iv.type; c->scope[c->nscope].built = false;
                    c->nscope++; pushed++;
                    continue;
                }
                if (CT_IS_ARRAY(iv.type)) {
                    /* A local may be written through (u[[i]] = ...), so it has to
                     * OWN its array.  An initialiser that is already a temporary
                     * is adopted by leaving its slot allocated for the life of
                     * the scope; anything else — an argument, an enclosing local
                     * — is borrowed and is copied, which is exactly the value
                     * semantics the interpreter gives the same code. */
                    if (narr >= (int)(sizeof arr_regs / sizeof arr_regs[0])) {
                        c->nscope -= pushed; c->ok = false; return -1;
                    }
                    int areg;
                    if (iv.tmp && reg_is_owned_arr(iv.reg)) areg = iv.reg;
                    else {
                        areg = alloc_arr(c);
                        uint16_t f = (uint16_t)(((unsigned)CT_ELEM(iv.type) & 3u) << AF_R_SHIFT);
                        ins_f(c, OP_A_COPY, f, (uint32_t)areg, (uint32_t)iv.reg, 0, z);
                    }
                    arr_regs[narr++] = areg;
                    c->scope[c->nscope].name = vname; c->scope[c->nscope].reg = areg;
                    c->scope[c->nscope].type = iv.type; c->scope[c->nscope].built = iv.built;
                    c->nscope++; pushed++;
                    continue;
                }
                vt = iv.type; ins(c, OP_MOVE, (uint32_t)reg, (uint32_t)iv.reg, 0, z); free_if_tmp(c, iv);
            } else if (infer_locals && CT_IS_ARRAY(utypes[i])) {
                /* An array local declared without a value: a register in the
                 * array bank, NULL until its first assignment (definite
                 * assignment, compile_locals.c, guarantees no read comes
                 * first); its presentation is fixed by that assignment. */
                if (narr >= (int)(sizeof arr_regs / sizeof arr_regs[0])
                    || c->nopen_arr >= (int)(sizeof c->open_arr / sizeof c->open_arr[0])) {
                    c->nscope -= pushed; c->ok = false; return -1;
                }
                int areg = alloc_arr(c);
                arr_regs[narr++] = areg;
                c->open_arr[c->nopen_arr].sidx = c->nscope;
                c->open_arr[c->nopen_arr].reg = areg;
                c->open_arr[c->nopen_arr].name = vname;
                c->nopen_arr++;
                c->scope[c->nscope].name = vname; c->scope[c->nscope].reg = areg;
                c->scope[c->nscope].type = utypes[i]; c->scope[c->nscope].built = false;
                c->nscope++; pushed++;
                continue;
            } else if (infer_locals) {
                vt = utypes[i];
                Slot s; memset(&s, 0, sizeof s);
                if (vt == CT_INT) s.i = 0; else if (vt == CT_COMPLEX) s.z = 0; else s.r = 0.0;
                ins(c, OP_CONST, (uint32_t)reg, 0, 0, s);
            } else { Slot s; s.r = 0.0; ins(c, OP_CONST, (uint32_t)reg, 0, 0, s); }
            c->scope[c->nscope].name = vname; c->scope[c->nscope].reg = reg; c->scope[c->nscope].type = vt;
            c->nscope++; pushed++;
        }
        Val body; if (!emit(c, A[1], &body)) { c->nscope -= pushed; return -1; }
        c->nscope -= pushed;
        open_arr_trim(c, scope_entry);

        if (ct_is_scope_local(body.type)) {   /* array, list or PVector (not an Association) */
            /* The result has to outlive the frees below, so every array local
             * EXCEPT the one carrying it is released, the bank is wound back to
             * where the scope started, and the value is moved down into the
             * first slot — a handle transfer, not a copy. */
            for (int i = narr - 1; i >= 0; i--)
                if (arr_regs[i] != body.reg) ins(c, OP_ARR_FREE, (uint32_t)arr_regs[i], 0, 0, z);
            c->arr_top = arr_entry;
            int rres = alloc_arr(c);
            if (!reg_is_owned_arr(body.reg) && ct_retain_op(body.type)) {
                /* a borrowed list (an argument): the same list, one more reference */
                ins(c, ct_retain_op(body.type),
                    (uint32_t)rres, (uint32_t)body.reg, 0, z);
            } else if (!reg_is_owned_arr(body.reg)) {
                /* borrowed (an argument array): copy, or the caller's node would
                 * be freed twice — once by them and once as our result */
                uint16_t f = (uint16_t)(((unsigned)CT_ELEM(body.type) & 3u) << AF_R_SHIFT);
                ins_f(c, OP_A_COPY, f, (uint32_t)rres, (uint32_t)body.reg, 0, z);
            } else if (rres != body.reg) {
                ins(c, OP_A_XFER, (uint32_t)rres, (uint32_t)body.reg, 0, z);
            }
            c->temp_top = (base_reg - c->nlocals);   /* no scalar result to keep */
            out->reg = rres; out->tmp = true; out->type = body.type; out->built = body.built;
            return c->ok ? 1 : -1;
        }

        for (int i = narr - 1; i >= 0; i--) ins(c, OP_ARR_FREE, (uint32_t)arr_regs[i], 0, 0, z);
        c->arr_top = arr_entry;
        if (body.reg != base_reg) ins(c, OP_MOVE, (uint32_t)base_reg, (uint32_t)body.reg, 0, z);
        c->temp_top = (base_reg - c->nlocals) + 1;   /* free above base_reg; keep result */
        out->reg = base_reg; out->tmp = true; out->type = body.type;
        return c->ok ? 1 : -1;
    }

    /* Set / AddTo / SubtractFrom / TimesBy on a scoped local (return new value);
     * Increment / Decrement (v++ / v--) return the OLD value. */
    {
        int kind = -1;
        if (strcmp(h, "Set") == 0) kind = 0; else if (strcmp(h, "AddTo") == 0) kind = 1;
        else if (strcmp(h, "SubtractFrom") == 0) kind = 2; else if (strcmp(h, "TimesBy") == 0) kind = 3;
        else if (strcmp(h, "Increment") == 0) kind = 4; else if (strcmp(h, "Decrement") == 0) kind = 5;
        else if (strcmp(h, "DivideBy") == 0) kind = 6;
        /* 4 and 5 are the unary forms (v++ / v--); everything else takes a value. */
        #define IC_UNARY(k) ((k) == 4 || (k) == 5)
        /* Part assignment (M3c): u[[i, j]] = v, and the compound forms.
         *
         * The target must be an array the program OWNS, because the write goes
         * into the buffer in place.  An argument array is borrowed — the caller
         * still holds the node it passed in — so writing through it would mutate
         * a value the caller never offered up, and for a List argument (packed
         * into a temporary at the boundary) the write would silently vanish.
         * Copy it into a local first; that is what the interpreter's value
         * semantics do anyway. */
        if (kind >= 0 && !IC_UNARY(kind) && na == 2 && A[0]->type == EXPR_FUNCTION
            && A[0]->data.function.head->type == EXPR_SYMBOL
            && A[0]->data.function.head->data.symbol.name == SYM_Part
            && A[0]->data.function.arg_count >= 2) {
            const Expr* pt = A[0];
            const Expr* const* S = (const Expr* const*)pt->data.function.args;
            size_t ns = pt->data.function.arg_count - 1;
            Val arr;
            if (!emit(c, S[0], &arr)) return -1;
            if (!CT_IS_ARRAY(arr.type) || !reg_is_owned_arr(arr.reg) || arr.tmp
                || (int)ns > CT_RANK(arr.type)) { c->ok = false; return -1; }
            CompileType elem = CT_ELEM(arr.type);
            Slot z; memset(&z, 0, sizeof z);

            /* x[[{i1, ..., ik}]] = {v1, ..., vk} on a vector: the RHS list is
             * computed first (as the interpreter evaluates it), then each vm is
             * stored at im in order, so a repeated index keeps the last value,
             * as it does there.  The general lowering below hands this form to
             * ndarray_part_set, which declines a list index with a list RHS. */
            if (kind == 0 && ns == 1 && CT_RANK(arr.type) == 1
                && S[1]->type == EXPR_FUNCTION && S[1]->data.function.head->type == EXPR_SYMBOL
                && S[1]->data.function.head->data.symbol.name == SYM_List
                && A[1]->type == EXPR_FUNCTION && A[1]->data.function.head->type == EXPR_SYMBOL
                && A[1]->data.function.head->data.symbol.name == SYM_List
                && A[1]->data.function.arg_count == S[1]->data.function.arg_count
                && S[1]->data.function.arg_count >= 1) {
                size_t k = S[1]->data.function.arg_count;
                Val rv;
                if (!emit(c, A[1], &rv)) return -1;
                if (!CT_IS_ARRAY(rv.type) || CT_ELEM(rv.type) != elem) { c->ok = false; return -1; }
                for (size_t m = 0; m < k && c->ok; m++) {
                    const Expr* sub = S[1]->data.function.args[m];
                    if (!part_is_scalar_indexed(c, arr.type, &sub, 1)) { c->ok = false; return -1; }
                    int ridx;
                    if (!emit_flat_index(c, arr, &sub, 1, &ridx)) return -1;
                    int rm = alloc_temp(c), rvv = alloc_temp(c);
                    Slot ms; memset(&ms, 0, sizeof ms); ms.i = (long long)m;
                    ins(c, OP_CONST, (uint32_t)rm, 0, 0, ms);
                    ins(c, a_load_op(elem), (uint32_t)rvv, (uint32_t)rv.reg, (uint32_t)rm, z);
                    ins(c, a_store_op(elem), (uint32_t)arr.reg, (uint32_t)ridx, (uint32_t)rvv, z);
                    c->temp_top = (ridx - c->nlocals);           /* ridx, rm, rvv */
                }
                *out = rv;                               /* Set returns the RHS */
                return c->ok ? 1 : -1;
            }

            if (part_is_scalar_indexed(c, arr.type, S + 1, ns)) {
                int ridx;
                if (!emit_flat_index(c, arr, S + 1, ns, &ridx)) return -1;
                Val val;
                if (kind == 0) {                         /* plain Set */
                    if (!emit(c, A[1], &val)) return -1;
                    /* The interpreter stores the value as it is: w[[1]] = 0
                     * into a Real list leaves the Integer 0 there.  A Real
                     * buffer cannot hold it, so where exactness is the answer
                     * (COMPILE_STRICT_JOIN: the JIT, Table) the body refuses. */
                    if ((c->flags & COMPILE_STRICT_JOIN) && val.type != elem && !CT_NOT_SCALAR(val.type)) {
                        c->ok = false; return -1;
                    }
                } else {                                 /* AddTo / SubtractFrom / TimesBy / DivideBy */
                    /* DivideBy on an Integer element makes a Rational (v[[i]] /= 2
                     * on Range[n] is {1/2, 1, ...}), which no machine buffer holds. */
                    if (elem == CT_INT && kind != 1 && kind != 2 && kind != 3) { c->ok = false; return -1; }
                    int rold = alloc_temp(c);
                    ins(c,a_load_op(elem),
                        (uint32_t)rold, (uint32_t)arr.reg, (uint32_t)ridx, z);
                    Val cur = { rold, true, elem, false }, rhs;
                    if (!emit(c, A[1], &rhs)) return -1;
                    coerce(c, &rhs, elem);
                    /* The element type picks the opcode: an int64 buffer needs the
                     * checked integer ops (overflow declines to the interpreter's
                     * BigInt); the real ops would add the bit patterns as doubles. */
                    uint16_t op = kind == 1 ? (elem == CT_INT ? OP_ADD_I : elem == CT_COMPLEX ? OP_ADD_C : OP_ADD_R)
                                : kind == 2 ? (elem == CT_INT ? OP_SUB_I : elem == CT_COMPLEX ? OP_SUB_C : OP_SUB_R)
                                : kind == 3 ? (elem == CT_INT ? OP_MUL_I : elem == CT_COMPLEX ? OP_MUL_C : OP_MUL_R)
                                            : (elem == CT_COMPLEX ? OP_DIV_C : OP_DIV_R);
                    val = binop(c, op, cur, rhs, elem);
                }
                coerce(c, &val, elem);
                if (!c->ok) return -1;
                ins(c,a_store_op(elem),
                    (uint32_t)arr.reg, (uint32_t)ridx, (uint32_t)val.reg, z);
                /* Set returns the stored value; relocate it onto the index
                 * register so the whole subscript computation is reclaimed. */
                ins(c, OP_MOVE, (uint32_t)ridx, (uint32_t)val.reg, 0, z);
                pop_tmp(c, val);
                c->temp_top = (ridx - c->nlocals) + 1;
                out->reg = ridx; out->tmp = true; out->type = elem;
                return c->ok ? 1 : -1;
            }

            /* General spec: only a plain Set, because the compound forms would
             * have to read a whole slice, combine it and write it back — which
             * is Part-as-an-lvalue on a sub-array, not this. */
            if (kind != 0) { c->ok = false; return -1; }
            int base = -1;
            PartSpec* ps = emit_partspec(c, S + 1, ns, &base);
            if (!ps) return -1;
            if (!ctx_own_partspec(c, ps)) return -1;
            Val val;
            if (!emit(c, A[1], &val)) return -1;
            if (CT_IS_ARRAY(val.type)) ps->rhs_kind = AK_ARR;
            else {
                if ((c->flags & COMPILE_STRICT_JOIN) && val.type != elem) { c->ok = false; return -1; }   /* as above */
                coerce(c, &val, elem);
                if (!c->ok) return -1;
                /* Same exactness rule as arr_prep's: writing 5 into an int64
                 * buffer must box as the Integer 5, or ndarray_part_set's
                 * mixed-exactness check sees an inexact right-hand side. */
                ps->rhs_kind = (elem == CT_COMPLEX) ? AK_COMPLEX
                             : (elem == CT_INT)     ? AK_INT
                                                    : AK_REAL;
            }
            Slot ip; memset(&ip, 0, sizeof ip); ip.p = ps;
            ins_f(c, OP_A_PARTSET, (uint16_t)ns, (uint32_t)arr.reg, (uint32_t)base,
                  (uint32_t)val.reg, ip);
            free_if_tmp(c, val);
            c->temp_top -= (int)ns;
            /* Set's value is the right-hand side; a general one is an array, and
             * an array result would need an owner, so this form is a statement:
             * it reports 0 and is only useful inside a CompoundExpression. */
            Slot k0; memset(&k0, 0, sizeof k0); k0.i = 0;
            *out = emit_const(c, k0, CT_INT);
            return c->ok ? 1 : -1;
        }

        /* List LHS {a, b, ...} = rhs.  A rank-1 RHS DESTRUCTURES into flat
         * scalar locals (below).  A scalar RHS does not thread: {a, b} = c is
         * the interpreter's Set::shape, binding nothing, so it is not lowered
         * and the body bails to the interpreter, which reports it. */
        if (kind == 0 && na == 2 && A[0]->type == EXPR_FUNCTION
            && A[0]->data.function.head->type == EXPR_SYMBOL
            && A[0]->data.function.head->data.symbol.name == SYM_List) {
            Val val; if (!emit(c, A[1], &val)) return -1;
            if (CT_IS_ARRAY(val.type) && CT_RANK(val.type) == 1) {
                /* Destructuring {a1, ..., an} = rhs with a rank-1 RHS (a List
                 * literal, built by the List lowering, or any vector value):
                 * the whole RHS is computed first, so {a, b} = {b, a} swaps, and
                 * then ai = rhs[[i]].  A length other than n is the
                 * interpreter's Set::shape, so the call fails over to it.  Flat
                 * targets only, each a scalar local of the element's type
                 * (strictly: an Integer element is not widened into a Real
                 * local here, because the interpreter would keep it exact). */
                const Expr* L = A[0];
                size_t nt = L->data.function.arg_count;
                CompileType et = CT_ELEM(val.type);
                Slot z; memset(&z, 0, sizeof z);
                for (size_t i = 0; i < nt; i++) {
                    const Expr* t = L->data.function.args[i];
                    CompileType vt;
                    if (t->type != EXPR_SYMBOL || scope_find(c, t->data.symbol.name, &vt, NULL) < 0
                        || vt != et) { free_if_tmp(c, val); c->ok = false; return -1; }
                }
                int rl = alloc_temp(c), rn = alloc_temp(c), rc = alloc_temp(c);
                Slot ns; memset(&ns, 0, sizeof ns); ns.i = (long long)nt;
                ins(c, OP_V_LEN, (uint32_t)rl, (uint32_t)val.reg, 0, z);
                ins(c, OP_CONST, (uint32_t)rn, 0, 0, ns);
                ins(c, OP_EQ_I, (uint32_t)rc, (uint32_t)rl, (uint32_t)rn, z);
                size_t jz = c->n; ins(c, OP_JZ, 0, (uint32_t)rc, 0, z);
                size_t jok = c->n; ins(c, OP_JMP, 0, 0, 0, z);
                if (c->ok) c->code[jz].b = (uint32_t)c->n;
                ins(c, OP_FAIL, 0, 0, 0, z);
                if (c->ok) c->code[jok].b = (uint32_t)c->n;
                c->temp_top -= 3;
                for (size_t i = 0; i < nt && c->ok; i++) {
                    CompileType vt;
                    int vreg = scope_find(c, L->data.function.args[i]->data.symbol.name, &vt, NULL);
                    int rk = alloc_temp(c);
                    Slot ks; memset(&ks, 0, sizeof ks); ks.i = (long long)i;
                    ins(c, OP_CONST, (uint32_t)rk, 0, 0, ks);
                    ins(c, a_load_op(et), (uint32_t)vreg, (uint32_t)val.reg, (uint32_t)rk, z);
                    c->temp_top--;
                }
                *out = val;                          /* Set returns the RHS */
                return c->ok ? 1 : -1;
            }
            free_if_tmp(c, val); c->ok = false; return -1;    /* {a, b} = scalar: Set::shape */
        }

        /* v = rhs on a PVector local (compile_pvec.c): rebinding to a new value. */
        if (kind == 0 && na == 2) {
            int pr = pvec_emit_assign(c, A[0], A[1], out);
            if (pr != 0) return pr;
        }

        /* u = rhs on an owned machine-array local: whole-array rebinding. */
        if (kind == 0 && na == 2) {
            int ar = emit_array_rebind(c, A[0], A[1], out);
            if (ar != 0) return ar;
        }

        if (kind >= 0) {
            size_t want = IC_UNARY(kind) ? 1 : 2;
            if (na != want || A[0]->type != EXPR_SYMBOL) { c->ok = false; return -1; }
            CompileType vt; int vreg = scope_find(c, A[0]->data.symbol.name, &vt, NULL);
            if (vreg < 0 || vt == CT_BOOL) { c->ok = false; return -1; }   /* mutable numeric locals only */
            /* v++ / v += ... on an owned handle (array, list, PVector) would run
             * a scalar op on a handle register. */
            if (CT_IS_HANDLE(vt)) { c->ok = false; return -1; }
            /* DivideBy always produces a Real (or Complex), never an Int. */
            if (kind == 6 && vt == CT_INT) { c->ok = false; return -1; }
            Slot z = { 0 };
            if (IC_UNARY(kind)) {
                int old = alloc_temp(c); ins(c, OP_MOVE, (uint32_t)old, (uint32_t)vreg, 0, z);
                if (vt == CT_INT) { Slot s; s.i = (kind == 4) ? 1 : -1; ins(c, OP_INC_I, (uint32_t)vreg, 0, 0, s); }
                else { int one = alloc_temp(c); Slot s; s.r = (kind == 4) ? 1.0 : -1.0; ins(c, OP_CONST, (uint32_t)one, 0, 0, s);
                       ins(c, vt == CT_COMPLEX ? OP_ADD_C : OP_ADD_R, (uint32_t)vreg, (uint32_t)vreg, (uint32_t)one, z); c->temp_top--; }
                out->reg = old; out->tmp = true; out->type = vt; return c->ok ? 1 : -1;
            }
            Val val; if (!emit(c, A[1], &val)) return -1;
            if (CT_NOT_SCALAR(val.type)) { c->ok = false; return -1; }
            if (kind == 0) join_coerce(c, &val, vt); else coerce(c, &val, vt);
            if (!c->ok) return -1;
            if (kind == 0) ins(c, OP_MOVE, (uint32_t)vreg, (uint32_t)val.reg, 0, z);
            else { uint16_t op = kind == 1 ? (vt == CT_INT ? OP_ADD_I : vt == CT_REAL ? OP_ADD_R : OP_ADD_C)
                              : kind == 2 ? (vt == CT_INT ? OP_SUB_I : vt == CT_REAL ? OP_SUB_R : OP_SUB_C)
                              : kind == 3 ? (vt == CT_INT ? OP_MUL_I : vt == CT_REAL ? OP_MUL_R : OP_MUL_C)
                                          : (vt == CT_COMPLEX ? OP_DIV_C : OP_DIV_R);
                   ins(c, op, (uint32_t)vreg, (uint32_t)vreg, (uint32_t)val.reg, z); }
            free_if_tmp(c, val);
            out->reg = vreg; out->tmp = false; out->type = vt; return c->ok ? 1 : -1;
        }
        #undef IC_UNARY
    }

    /* Do[body, {i, lo, hi}]: counted loop for side effects; returns a dummy 0. */
    /* Do[body, spec1, spec2, ...]: the interpreter nests the iterators with the
     * LAST varying fastest, so rewrite to the nested form and lower that.  Doing
     * it here rather than teaching the loop lowering about several specs keeps
     * one implementation of the loop and makes the multi-iterator form correct
     * by the same argument as the single one. */
    if (strcmp(h, "Do") == 0 && na > 2) {
        /* The nested form would let Break[] leave only the innermost level;
         * the interpreter's leaves the whole Do. */
        if (loopctl_mentions(A[0])) { c->ok = false; return -1; }
        Expr** ia = malloc((na - 1) * sizeof(Expr*));
        if (!ia) { c->ok = false; return -1; }
        ia[0] = expr_copy((Expr*)A[0]);
        for (size_t i = 2; i < na; i++) ia[i - 1] = expr_copy((Expr*)A[i]);
        Expr* inner = expr_new_function(expr_new_symbol(SYM_Do), ia, na - 1);
        free(ia);
        if (!inner) { c->ok = false; return -1; }
        Expr* oa[2] = { inner, expr_copy((Expr*)A[1]) };
        Expr* outer = expr_new_function(expr_new_symbol(SYM_Do), oa, 2);
        if (!outer) { expr_free(inner); c->ok = false; return -1; }
        bool r = emit(c, outer, out);
        /* The rewrite is scaffolding, not the user's own tree: a bail inside it
         * would leave the diagnostic pointing into a node freed on the next
         * line, so blame the Do the user actually wrote. */
        if (!r && expr_subtree_of(outer, c->bail_node)) c->bail_node = e;
        expr_free(outer);
        return r;
    }
    if (strcmp(h, "Do") == 0 && na == 2) {
        int rr = emit_do_real_or_list(c, A, out);
        if (rr != 0) return rr;
    }
    if (strcmp(h, "Do") == 0 && na == 2) {
        LoopSpec s;
        if (!loop_spec_parse(A[1], &s) || !loop_spec_int_bounds(c, &s)
            || c->nscope >= CTX_MAX_SCOPE) { c->ok = false; return -1; }
        /* Do keeps its own count and rebinds i each step: a body that assigns
         * i (Do[If[i > 3, i = 0], {i, 100}]) would rewind the counter register
         * and never end, so it stays in the interpreter. */
        if (s.var && compile_assigns_symbol(A[0], s.var)) { c->ok = false; return -1; }
        Slot z = { 0 };
        int rhi = alloc_temp(c), ri = alloc_temp(c);
        if (!emit_loop_bound(c, s.lo, ri)) return -1;
        if (!emit_loop_bound(c, s.hi, rhi)) return -1;
        int pushed = 0;
        if (s.var) {
            c->scope[c->nscope].name = s.var; c->scope[c->nscope].reg = ri;
            c->scope[c->nscope].type = CT_INT; c->nscope++; pushed = 1;
        }
        /* Unit step gets the fused loop instruction: OP_LOOP increments, tests
         * and branches in ONE, where the general shape below spends four
         * instructions per iteration on control alone (test, branch, increment,
         * back-edge).  On `Do[s = s + 1. i, {i, 1, n}]` that is 8 inner
         * instructions down to 5.  OP_LOOP compares `++i < a`, so the bound
         * register holds hi + 1; the entry guard still runs once, because a
         * loop whose range is empty must execute the body zero times and
         * OP_LOOP tests only at the bottom.
         *
         * A non-unit or negative step keeps the general form — OP_LOOP steps by
         * one, and the direction of the test is baked into it. */
        if (s.di == 1) {
            Slot one; memset(&one, 0, sizeof one); one.i = 1;
            int rc = alloc_temp(c), rend = alloc_temp(c);
            /* Entry guard, ONCE: OP_LOOP tests at the bottom, so an empty range
             * would otherwise run the body a first time. */
            ins(c, OP_LE_I, (uint32_t)rc, (uint32_t)ri, (uint32_t)rhi, z);
            size_t jz = c->n; ins(c, OP_JZ, 0, (uint32_t)rc, 0, z);
            /* OP_LOOP compares `++i < a`, so the bound register holds hi + 1.
             * Force-check this add: if hi is INT64_MAX, hi + 1 overflows, and a
             * wrapped bound (INT64_MIN) would make the loop under-run. Bail to
             * the interpreter instead (see IF_FORCECHK). */
            ins(c, OP_CONST, (uint32_t)rc, 0, 0, one);
            ins_f(c, OP_ADD_I, IF_FORCECHK, (uint32_t)rend, (uint32_t)rhi, (uint32_t)rc, z);
            size_t Lb = c->n;
            if (!loopctl_push(c, A[0])) { c->nscope -= pushed; return -1; }
            Val bod; if (!emit(c, A[0], &bod)) { loopctl_pop(c, 0, 0); c->nscope -= pushed; return -1; }
            free_if_tmp(c, bod);
            size_t Lstep = c->n;                     /* Continue[]: the step */
            ins(c, OP_LOOP, (uint32_t)ri, (uint32_t)rend, (uint32_t)Lb, one);
            loopctl_pop(c, Lstep, c->n);             /* Break[]: past the loop */
            if (c->ok) c->code[jz].b = (uint32_t)c->n;
            c->temp_top -= 2;                                /* rc, rend */
        } else {
            size_t Lp = c->n;
            int rc = alloc_temp(c);
            ins(c, s.di > 0 ? OP_LE_I : OP_GE_I, (uint32_t)rc, (uint32_t)ri, (uint32_t)rhi, z);
            size_t jz = c->n; ins(c, OP_JZ, 0, (uint32_t)rc, 0, z); c->temp_top--;
            if (!loopctl_push(c, A[0])) { c->nscope -= pushed; return -1; }
            Val bod; if (!emit(c, A[0], &bod)) { loopctl_pop(c, 0, 0); c->nscope -= pushed; return -1; }
            free_if_tmp(c, bod);
            /* Force-check the counter step: in wrap mode i += di at the int64
             * edge would wrap and the `i <= hi` test never fails -> non-
             * terminating loop. Bail to the interpreter instead (IF_FORCECHK). */
            size_t Lstep = c->n;
            Slot step; step.i = s.di; ins_f(c, OP_INC_I, IF_FORCECHK, (uint32_t)ri, 0, 0, step);
            ins(c, OP_JMP, 0, 0, (uint32_t)Lp, z);
            loopctl_pop(c, Lstep, c->n);
            if (c->ok) c->code[jz].b = (uint32_t)c->n;
        }
        c->nscope -= pushed; c->temp_top -= 2;
        int r0 = alloc_temp(c); Slot s0; s0.i = 0; ins(c, OP_CONST, (uint32_t)r0, 0, 0, s0);
        out->reg = r0; out->tmp = true; out->type = CT_INT; return c->ok ? 1 : -1;
    }

    /* While[test, body] / For[start, test, incr, body]: data-dependent loops. */
    if ((strcmp(h, "While") == 0 && na == 2) || (strcmp(h, "For") == 0 && na == 4)) {
        bool isfor = h[0] == 'F';
        Slot z = { 0 };
        /* loop control in the start, test or step is not the loop's */
        if (loopctl_mentions(A[0]) || (isfor && (loopctl_mentions(A[1]) || loopctl_mentions(A[2])))) {
            c->ok = false; return -1;
        }
        if (isfor) { Val s; if (!emit(c, A[0], &s)) return -1; free_if_tmp(c, s); }
        /* Rotated (B2b): the test is emitted twice, once as the entry guard
         * and once at the bottom, where a true result branches back to the
         * body (OP_JNZ) -- one jump per iteration instead of a JZ and a JMP.
         * The test still runs exactly once per iteration, as the interpreter
         * evaluates it; lowering it twice is only code. */
        const Expr* test = isfor ? A[1] : A[0];
        Val t; if (!emit(c, test, &t)) return -1;
        if (t.type != CT_BOOL) { c->ok = false; return -1; }
        size_t jz = c->n; ins(c, OP_JZ, 0, (uint32_t)t.reg, 0, z); free_if_tmp(c, t);
        size_t Lb = c->n;
        if (!loopctl_push(c, isfor ? A[3] : A[1])) return -1;
        Val bod; if (!emit(c, isfor ? A[3] : A[1], &bod)) { loopctl_pop(c, 0, 0); return -1; }
        free_if_tmp(c, bod);
        size_t Lstep = c->n;                          /* Continue[]: For's step, While's test */
        if (isfor) { Val ic; if (!emit(c, A[2], &ic)) { loopctl_pop(c, 0, 0); return -1; } free_if_tmp(c, ic); }
        Val t2; if (!emit(c, test, &t2)) { loopctl_pop(c, 0, 0); return -1; }
        if (t2.type != CT_BOOL) { loopctl_pop(c, 0, 0); c->ok = false; return -1; }
        ins(c, OP_JNZ, 0, (uint32_t)t2.reg, (uint32_t)Lb, z); free_if_tmp(c, t2);
        loopctl_pop(c, Lstep, c->n);
        if (c->ok) c->code[jz].b = (uint32_t)c->n;
        int r0 = alloc_temp(c); Slot s0; s0.i = 0; ins(c, OP_CONST, (uint32_t)r0, 0, 0, s0);
        out->reg = r0; out->tmp = true; out->type = CT_INT; return c->ok ? 1 : -1;
    }

    /* Nest[f, x, n]: apply f n times, feeding each result back in.  The
     * accumulator lives in one persistent register (racc) typed to the
     * fixed-point type; the counted loop mirrors Do.  `f` is any function value
     * fn_resolve accepts — Function[u,body], #-slots, a bare head, Composition,
     * a CompiledFunction — so this one lowering covers all of them. */
    return 0;
}
