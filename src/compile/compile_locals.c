/* Mathilda — Compile[]: types for Module locals declared without a value.
 *
 * `Module[{a, b}, ...; {a, b} = h; ...]` declares a and b with no initial
 * value.  The emitter gives such a local a register initialised to 0.0 and the
 * Real type, which is the right model for a user's Compile[] of a numeric
 * kernel but the wrong one for code written for the interpreter, where an
 * Integer assigned to the local stays an Integer.  Under COMPILE_INFER_LOCALS
 * (the DownValue JIT, src/compile/jit.c) such a local instead takes the ONE type
 * every assignment in the body gives it, and the body is refused outright --
 * left to the interpreter -- when:
 *
 *   - two assignments disagree (Integer here, Real there): the interpreter
 *     would hold both kinds at different times, a register only one;
 *   - an assignment's right-hand side has no machine type;
 *   - the local may be READ before it is assigned.  The interpreter then sees
 *     the bare local symbol, not a number, so no compiled value could agree.
 *
 * "Assigned before read" is a definite-assignment pass over the body in
 * evaluation order: CompoundExpression runs its parts in sequence; the right
 * side of an assignment is read before its target is written; a loop body or
 * an If branch may not run at all, so what it assigns does not count after it
 * (inside the loop body it does, from the assignment on). */

#include "compile_emit.h"
#include "../sym_names.h"
#include <string.h>
#include <stdlib.h>

#define LOC_MAX 64

typedef struct {
    const char* name[LOC_MAX];
    int n;
} NameSet;

static int ns_find(const NameSet* s, const char* nm) {
    for (int i = 0; i < s->n; i++) if (s->name[i] == nm) return i;
    return -1;
}

static bool is_head(const Expr* e, const char* sym) {
    return e && e->type == EXPR_FUNCTION && e->data.function.head->type == EXPR_SYMBOL &&
           e->data.function.head->data.symbol.name == sym;
}

/* Heads whose arguments after the first are evaluated zero or more times:
 * loops and conditionals.  Assignments inside them do not count afterwards. */
static bool is_conditional_head(const char* h) {
    return h == SYM_Do || h == SYM_While || h == SYM_For || h == SYM_If ||
           h == SYM_Which || h == SYM_Switch || h == SYM_Table || h == SYM_Sum ||
           h == SYM_Product || h == SYM_And || h == SYM_Or || h == SYM_Piecewise;
}

/* Mark the targets an assignment writes (a symbol, or the symbols of a flat
 * List target).  A Part target writes into an existing value: no mark. */
static void mark_targets(const Expr* lhs, const NameSet* watch, bool* assigned) {
    if (lhs->type == EXPR_SYMBOL) {
        int k = ns_find(watch, lhs->data.symbol.name);
        if (k >= 0) assigned[k] = true;
    } else if (is_head(lhs, SYM_List)) {
        for (size_t i = 0; i < lhs->data.function.arg_count; i++)
            mark_targets(lhs->data.function.args[i], watch, assigned);
    }
}

/* Definite assignment.  `assigned` is the state on entry and is updated to the
 * state after e; false when a watched local is read while unassigned. */
static bool da_walk(const Expr* e, const NameSet* watch, bool* assigned) {
    if (!e) return true;
    if (e->type == EXPR_SYMBOL) {
        int k = ns_find(watch, e->data.symbol.name);
        return k < 0 || assigned[k];
    }
    if (e->type != EXPR_FUNCTION) return true;
    const Expr* hd = e->data.function.head;
    Expr** A = e->data.function.args;
    size_t na = e->data.function.arg_count;
    if (hd->type != EXPR_SYMBOL) {
        if (!da_walk(hd, watch, assigned)) return false;
        for (size_t i = 0; i < na; i++) if (!da_walk(A[i], watch, assigned)) return false;
        return true;
    }
    const char* h = hd->data.symbol.name;
    if (h == SYM_Set && na == 2) {
        if (!da_walk(A[1], watch, assigned)) return false;
        /* a Part target reads the array it writes into */
        if (is_head(A[0], SYM_Part)) {
            for (size_t i = 0; i < A[0]->data.function.arg_count; i++)
                if (!da_walk(A[0]->data.function.args[i], watch, assigned)) return false;
        } else {
            mark_targets(A[0], watch, assigned);
        }
        return true;
    }
    if ((h == SYM_AddTo || h == SYM_SubtractFrom || h == SYM_TimesBy || h == SYM_DivideBy ||
         h == SYM_Increment || h == SYM_Decrement) && na >= 1) {
        for (size_t i = na; i-- > 0; ) if (!da_walk(A[i], watch, assigned)) return false;
        return true;                       /* reads its target first */
    }
    if ((h == SYM_Module || h == SYM_Block) || h == SYM_With) {
        /* A nested scope: its own locals shadow ours (they are not in `watch`
         * unless they share a name, in which case the inner one is a different
         * variable -- refuse rather than reason about shadowing). */
        if (na != 2 || !is_head(A[0], SYM_List)) return false;
        for (size_t i = 0; i < A[0]->data.function.arg_count; i++) {
            const Expr* sp = A[0]->data.function.args[i];
            const Expr* v = is_head(sp, SYM_Set) ? sp->data.function.args[0] : sp;
            if (v->type == EXPR_SYMBOL && ns_find(watch, v->data.symbol.name) >= 0) return false;
            if (is_head(sp, SYM_Set) && !da_walk(sp->data.function.args[1], watch, assigned)) return false;
        }
        return da_walk(A[1], watch, assigned);
    }
    if (is_conditional_head(h)) {
        /* The first argument of If/Which/While/And/Or is always evaluated (a
         * test); every later part may not run, so it is walked on a copy.  Loop
         * iterator specs only read. */
        bool tmp[LOC_MAX];
        size_t first = (h == SYM_Do || h == SYM_Table || h == SYM_Sum || h == SYM_Product) ? 1 : 0;
        if (first == 0 && na >= 1 && !da_walk(A[0], watch, assigned)) return false;
        size_t start = first == 0 ? 1 : 0;
        for (size_t i = start; i < na; i++) {
            if (first == 1 && i >= 1) {
                if (!da_walk(A[i], watch, assigned)) return false;    /* iterator spec */
                continue;
            }
            memcpy(tmp, assigned, sizeof(bool) * (size_t)watch->n);
            if (!da_walk(A[i], watch, tmp)) return false;
        }
        return true;
    }
    /* Everything else (CompoundExpression included) evaluates its arguments in
     * order. */
    for (size_t i = 0; i < na; i++) if (!da_walk(A[i], watch, assigned)) return false;
    return true;
}

/* ---- type collection ------------------------------------------------------ */

typedef struct {
    const NameSet* watch;
    CompileType* type;          /* current guess per watched local */
    bool* seen;                 /* an assignment fixed it */
    bool changed, bad;
    /* Two assignments disagreed this round.  Fatal only once the guesses have
     * settled: while they are still moving, a right-hand side typed from a
     * stale guess (v = t with t still at its initial Integer guess, after
     * v = u0 made v an array) disagrees for no reason of its own. */
    bool conflict;
} TypeScan;

static void note_type(TypeScan* T, int k, CompileType t) {
    if (k < 0) return;
    if (!T->seen[k]) { T->seen[k] = true; if (T->type[k] != t) { T->type[k] = t; T->changed = true; } }
    else if (T->type[k] != t) T->conflict = true;
}

static void scan_assign_target(Ctx* c, TypeScan* T, const Expr* lhs, const Expr* rhs) {
    CompileType rt;
    if (!infer_type(c, rhs, &rt)) { T->bad = true; return; }
    if (lhs->type == EXPR_SYMBOL) {
        int k = ns_find(T->watch, lhs->data.symbol.name);
        if (k < 0) return;
        /* A machine array (a plain value-semantics buffer, not a list or
         * PVector handle) is a type too: the local then lives in the array
         * bank and every assignment rebinds it whole (emit_array_rebind). */
        if (rt != CT_INT && rt != CT_REAL && rt != CT_COMPLEX
            && !(CT_IS_ARRAY(rt) && !ct_retain_op(rt))) { T->bad = true; return; }
        note_type(T, k, rt);
    } else if (is_head(lhs, SYM_List)) {
        if (!CT_IS_ARRAY(rt) || CT_RANK(rt) != 1) {
            /* a scalar threads to every target */
            if (rt != CT_INT && rt != CT_REAL && rt != CT_COMPLEX) { T->bad = true; return; }
            for (size_t i = 0; i < lhs->data.function.arg_count; i++)
                if (lhs->data.function.args[i]->type == EXPR_SYMBOL)
                    note_type(T, ns_find(T->watch, lhs->data.function.args[i]->data.symbol.name), rt);
            return;
        }
        for (size_t i = 0; i < lhs->data.function.arg_count; i++)
            if (lhs->data.function.args[i]->type == EXPR_SYMBOL)
                note_type(T, ns_find(T->watch, lhs->data.function.args[i]->data.symbol.name), CT_ELEM(rt));
    }
}

/* Walk e typing every assignment to a watched local, with loop iterators in
 * scope as Integers (the only iterators the loop lowerings accept). */
static void scan_types(Ctx* c, TypeScan* T, const Expr* e) {
    if (!e || e->type != EXPR_FUNCTION || T->bad) return;
    const Expr* hd = e->data.function.head;
    Expr** A = e->data.function.args;
    size_t na = e->data.function.arg_count;
    const char* h = hd->type == EXPR_SYMBOL ? hd->data.symbol.name : NULL;
    if (h == SYM_Set && na == 2) {
        scan_assign_target(c, T, A[0], A[1]);
        scan_types(c, T, A[1]);
        return;
    }
    /* A compound assignment x op= e also assigns x: the type of x op e.  These
     * were not scanned, so x = 0; x += 1.5 typed x an Integer and the Real
     * update was then coerced into it.  x /= e with both Integers is a
     * Rational in the interpreter -- no machine type -- and refuses. */
    if ((h == SYM_AddTo || h == SYM_SubtractFrom || h == SYM_TimesBy || h == SYM_DivideBy) &&
        na == 2 && A[0]->type == EXPR_SYMBOL) {
        int k = ns_find(T->watch, A[0]->data.symbol.name);
        if (k >= 0) {
            CompileType xt, et;
            if (scope_find(c, A[0]->data.symbol.name, &xt, NULL) < 0 ||
                !infer_type(c, A[1], &et) ||
                (et != CT_INT && et != CT_REAL && et != CT_COMPLEX) ||
                (h == SYM_DivideBy && xt == CT_INT && et == CT_INT)) { T->bad = true; return; }
            note_type(T, k, num_common(xt, et));
        }
        scan_types(c, T, A[1]);
        return;
    }
    if ((h == SYM_Do || h == SYM_Table || h == SYM_Sum || h == SYM_Product) && na >= 2) {
        int pushed = 0;
        for (size_t i = 1; i < na; i++) {
            const Expr* sp = A[i];
            if (is_head(sp, SYM_List) && sp->data.function.arg_count >= 2 &&
                sp->data.function.args[0]->type == EXPR_SYMBOL && c->nscope < CTX_MAX_SCOPE) {
                c->scope[c->nscope].name = sp->data.function.args[0]->data.symbol.name;
                c->scope[c->nscope].reg = 0; c->scope[c->nscope].type = CT_INT;
                c->scope[c->nscope].built = false;
                c->nscope++; pushed++;
            }
        }
        scan_types(c, T, A[0]);
        c->nscope -= pushed;
        return;
    }
    if (((h == SYM_Module || h == SYM_Block) || h == SYM_With) && na == 2 && is_head(A[0], SYM_List)) {
        int pushed = 0;
        for (size_t i = 0; i < A[0]->data.function.arg_count && c->nscope < CTX_MAX_SCOPE; i++) {
            const Expr* sp = A[0]->data.function.args[i];
            const Expr* v = is_head(sp, SYM_Set) ? sp->data.function.args[0] : sp;
            if (v->type != EXPR_SYMBOL) { T->bad = true; c->nscope -= pushed; return; }
            CompileType vt = CT_REAL;
            if (is_head(sp, SYM_Set) && !infer_type(c, sp->data.function.args[1], &vt)) {
                T->bad = true; c->nscope -= pushed; return;
            }
            c->scope[c->nscope].name = v->data.symbol.name; c->scope[c->nscope].reg = 0;
            c->scope[c->nscope].type = vt; c->scope[c->nscope].built = false;
            c->nscope++; pushed++;
        }
        scan_types(c, T, A[1]);
        c->nscope -= pushed;
        return;
    }
    for (size_t i = 0; i < na; i++) scan_types(c, T, A[i]);
}

bool module_uninit_local_types(Ctx* c, const Expr* L, const Expr* body, CompileType* types) {
    size_t nl = L->data.function.arg_count;
    if (nl > LOC_MAX) return false;
    NameSet watch; watch.n = 0;
    int idx[LOC_MAX];
    for (size_t i = 0; i < nl; i++) {
        const Expr* sp = L->data.function.args[i];
        types[i] = CT_REAL;
        if (sp->type == EXPR_SYMBOL) { idx[watch.n] = (int)i; watch.name[watch.n++] = sp->data.symbol.name; }
    }
    if (watch.n == 0) return true;
    bool assigned[LOC_MAX];
    memset(assigned, 0, sizeof assigned);
    if (!da_walk(body, &watch, assigned)) return false;

    /* Push every local -- initialised ones with their initialiser's type, the
     * watched ones with the current guess -- and iterate to a fixed point. */
    if (c->nscope + (int)nl > CTX_MAX_SCOPE) return false;
    CompileType guess[LOC_MAX];
    bool seen[LOC_MAX];
    for (int k = 0; k < watch.n; k++) guess[k] = CT_INT;
    int base = c->nscope;
    for (size_t i = 0; i < nl; i++) {
        const Expr* sp = L->data.function.args[i];
        const Expr* v = is_head(sp, SYM_Set) ? sp->data.function.args[0] : sp;
        CompileType vt = CT_INT;
        if (is_head(sp, SYM_Set) && !infer_type(c, sp->data.function.args[1], &vt)) {
            c->nscope = base; return false;
        }
        c->scope[c->nscope].name = v->data.symbol.name; c->scope[c->nscope].reg = 0;
        c->scope[c->nscope].type = vt; c->scope[c->nscope].built = false;
        c->nscope++;
    }
    bool ok = false;
    for (int round = 0; round < 6; round++) {
        for (int k = 0; k < watch.n; k++) c->scope[base + idx[k]].type = guess[k];
        TypeScan T = { &watch, guess, seen, false, false, false };
        memset(seen, 0, sizeof seen);
        scan_types(c, &T, body);
        if (T.bad) break;
        bool all_seen = true;
        for (int k = 0; k < watch.n; k++) if (!seen[k]) all_seen = false;
        if (!all_seen) break;
        if (!T.changed) { ok = !T.conflict; break; }
    }
    c->nscope = base;
    if (!ok) return false;
    for (int k = 0; k < watch.n; k++) types[idx[k]] = guess[k];
    return true;
}

bool module_local_types_opportunistic(Ctx* c, const Expr* L, const Expr* body, CompileType* types) {
    size_t nl = L->data.function.arg_count;
    bool any_uninit = false;
    for (size_t i = 0; i < nl; i++)
        if (L->data.function.args[i]->type == EXPR_SYMBOL) any_uninit = true;
    if (!any_uninit) return false;
    /* A refusal must not leak out: the caller falls back to Real registers. */
    bool ok_saved = c->ok;
    if (!module_uninit_local_types(c, L, body, types)) { c->ok = ok_saved; return false; }
    c->ok = ok_saved;
    for (size_t i = 0; i < nl; i++)
        if (L->data.function.args[i]->type == EXPR_SYMBOL && types[i] != CT_REAL) return true;
    return false;
}
