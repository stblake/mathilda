/* Mathilda — Compile[]: the InterpolatingFunction lowering.
 *
 * An applied 1-D machine interpolant -- ifun[x], ifun'[x], Derivative[n][ifun][x],
 * or f[x] with f a global holding one -- lowers to one opcode:
 *
 *   IFN_R   R[dst] = interp_native_eval(handle, R[a])        scalar Real / Integer
 *   V_IFN   R[dst] = the same over a rank-1 real buffer      ifun[v]
 *
 * whose immediate is a program-owned InterpNative (src/interp.h).  The handle
 * is the interpreter's own machine helper, so a compiled call answers what
 * ifun[x] answers at the REPL bit for bit, and emits InterpolatingFunction::
 * dmval outside the domain the same way.
 *
 * Why it matters: the compilable subset is a cliff (COMPILE_MISSING.md).  An
 * NDSolve solution is the commonest thing that gets integrated, root-found,
 * tabulated and plotted, and one unlowered interpolant sent each of those
 * whole bodies -- NIntegrate[x[t]^2 + y[t]^2, ...], FindRoot[x[t] == 1, ...] --
 * back to the interpreter at every sample.
 *
 * The object is a compile-time constant: a literal InterpolatingFunction[...]
 * in the body (With / Evaluate / Function injection), or, under
 * COMPILE_FOLD_GLOBALS (auto-compilation, which builds and discards its program
 * within one evaluation), a symbol whose OwnValue is one.  Anything else --
 * an array-valued, multi-dimensional, periodic default-method or MPFR
 * interpolant, a complex argument -- is not lowered and the node bails as
 * before. */
#include "compile_emit.h"        /* Ctx / Val + the promoted emit-core primitives */
#include "../interp.h"           /* InterpNative */
#include "../symtab.h"           /* symtab_get_own_values, Rule */
#include "../sym_names.h"        /* SYM_InterpolatingFunction / SYM_Derivative */
#include <stdlib.h>
#include <string.h>

#define IFN_MAX_DER 64           /* nested Derivative heads followed at most */

/* The InterpolatingFunction object `head` denotes (borrowed), with *der the
 * derivative order its Derivative[n] wrappers add; NULL when it denotes none. */
static const Expr* ifn_object(const Ctx* c, const Expr* head, int* der, int depth) {
    if (!head || depth > IFN_MAX_DER) return NULL;
    if (head->type == EXPR_FUNCTION) {
        const Expr* hh = head->data.function.head;
        if (hh->type == EXPR_SYMBOL && hh->data.symbol.name == SYM_InterpolatingFunction)
            return head;
        /* Derivative[n][f] */
        if (hh->type == EXPR_FUNCTION && head->data.function.arg_count == 1
            && hh->data.function.head->type == EXPR_SYMBOL
            && hh->data.function.head->data.symbol.name == SYM_Derivative
            && hh->data.function.arg_count == 1
            && hh->data.function.args[0]->type == EXPR_INTEGER
            && hh->data.function.args[0]->data.integer >= 0
            && hh->data.function.args[0]->data.integer <= IFN_MAX_DER) {
            const Expr* o = ifn_object(c, head->data.function.args[0], der, depth + 1);
            if (o) *der += (int)hh->data.function.args[0]->data.integer;
            return o;
        }
        return NULL;
    }
    if (head->type != EXPR_SYMBOL || !(c->flags & COMPILE_FOLD_GLOBALS)) return NULL;
    const char* nm = head->data.symbol.name;
    CompileType st;
    if (scope_find(c, nm, &st, NULL) >= 0 || arg_find(c, nm) >= 0) return NULL;
    for (Rule* r = symtab_get_own_values(nm); r; r = r->next) {
        if (!r->pattern || r->pattern->type != EXPR_SYMBOL) continue;
        if (strcmp(r->pattern->data.symbol.name, nm) != 0) continue;
        const Expr* v = r->replacement;
        return (v && v->type == EXPR_FUNCTION && v->data.function.head->type == EXPR_SYMBOL
                && v->data.function.head->data.symbol.name == SYM_InterpolatingFunction)
               ? v : NULL;
    }
    return NULL;
}

/* `e` = obj[x] with obj an interpolant: the object and its extra order. */
static const Expr* ifn_call(const Ctx* c, const Expr* e, int* der) {
    *der = 0;
    if (!e || e->type != EXPR_FUNCTION || e->data.function.arg_count != 1) return NULL;
    return ifn_object(c, e->data.function.head, der, 0);
}

/* The result type for an argument of type `ta`, or CT_ERR. */
static CompileType ifn_result(const Expr* obj, CompileType ta) {
    if (CT_IS_ARRAY(ta)) {
        CompileType el = CT_ELEM(ta);
        if (CT_RANK(ta) != 1 || (el != CT_REAL && el != CT_INT)) return CT_ERR;
        return interp_native_supported(obj, false) ? CT_ARRAY(CT_REAL, 1) : CT_ERR;
    }
    if (ta != CT_REAL && ta != CT_INT) return CT_ERR;
    return interp_native_supported(obj, ta == CT_INT) ? CT_REAL : CT_ERR;
}

bool try_infer_ifn(Ctx* c, const Expr* e, CompileType* out) {
    int der;
    const Expr* obj = ifn_call(c, e, &der);
    if (!obj) return false;
    CompileType ta;
    if (!infer_type(c, e->data.function.args[0], &ta)) return false;
    CompileType rt = ifn_result(obj, ta);
    if ((int)rt < 0) return false;
    *out = rt;
    return true;
}

/* A program-owned handle for (obj, der), or NULL (c->ok cleared). */
static InterpNative* ifn_handle(Ctx* c, const Expr* obj, int der) {
    InterpNative* h = interp_native_new(obj, der);
    if (!h) { c->ok = false; return NULL; }
    if (c->nnatives == c->natives_cap) {
        int nc = c->natives_cap ? 2 * c->natives_cap : 4;
        InterpNative** nv = realloc(c->natives, (size_t)nc * sizeof *nv);
        if (!nv) { interp_native_free(h); c->ok = false; return NULL; }
        c->natives = nv;
        c->natives_cap = nc;
    }
    c->natives[c->nnatives++] = h;
    return h;
}

bool try_emit_ifn(Ctx* c, const Expr* e, Val* out) {
    int der;
    const Expr* obj = ifn_call(c, e, &der);
    if (!obj) return false;
    Val a;
    if (!emit(c, e->data.function.args[0], &a)) return true;
    /* No tile form: a strip-mined tile pads its tail, and a padded lane outside
     * the domain would report a dmval the interpreter never saw.  The fusion
     * probe abandons and the whole-array V_IFN below takes the node. */
    if (c->vector_mode && val_is_tile(a)) { c->ok = false; return true; }
    CompileType rt = ifn_result(obj, a.type);
    if ((int)rt < 0) { c->ok = false; return true; }
    InterpNative* h = ifn_handle(c, obj, der);
    if (!h) return true;
    Slot k; k.p = h;
    if (CT_IS_ARRAY(a.type)) {
        *out = arr_op(c, OP_V_IFN, a, arr_noop_val(), rt, k);
        return true;
    }
    if (a.type == CT_INT) coerce(c, &a, CT_REAL);
    pop_tmp(c, a);
    int dst = alloc_temp(c);
    ins(c, OP_IFN_R, (uint32_t)dst, (uint32_t)a.reg, 0, k);
    Val r = { dst, true, CT_REAL, false };
    *out = r;
    return true;
}
