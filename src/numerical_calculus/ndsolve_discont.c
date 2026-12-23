/* Mathilda — NDSolve discontinuity processing (see ndsolve_discont.h). */
#include "ndsolve_discont.h"
#include "ndsolve_events.h"
#include "../sym_names.h"
#include "../sym_intern.h"
#include "../eval.h"
#include "../common.h"
#include "../arithmetic.h"
#include <math.h>
#include <float.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

NdDiscontStats g_nd_discont_stats;

/* ------------------------------------------------------------------ *
 *  Representation                                                     *
 * ------------------------------------------------------------------ */
typedef enum {
    DC_TWO,   /* two-valued: branch w = 1 where g > 0, w = 0 where g < 0       */
    DC_INT    /* integer cells: branch s = n on [n + a, n + a + 1) of g         */
} DcKind;

/* the value an integer switch takes ON a cell boundary (Floor[2] = 2 is the
 * upper cell's, Ceiling[2] = 2 the lower's) */
enum { IK_FLOOR = 0, IK_CEILING, IK_ROUND };

typedef struct {
    DcKind kind;
    Expr*  g;        /* the switching function in t and the reduced state (owned) */
    double a;        /* DC_INT: cell offset                                      */
    int    ik;       /* DC_INT: IK_*                                             */
    bool   disc;     /* the right-hand side jumps across the surface             */
    bool   slide;    /* sliding mode represented: msym, sigma valid              */
    bool   nonaff;   /* the field is not affine in the branch (an If-form choice) */
    size_t is, im;   /* reduced indices of the branch value and sliding flag    */
    Expr*  sym;      /* branch symbol (owned)                                    */
    Expr*  msym;     /* sliding-flag symbol (owned), or NULL                     */
    Expr*  G;        /* dg/dt along the frozen field, in the branch symbol (owned) or NULL */
    Expr*  sigma;    /* equivalent branch value on the surface (owned), or NULL  */
    Expr*  geff;     /* g as the right-hand side sees it (owned)                 */
    bool   touched;
} DcSwitch;

struct NdDiscont {
    size_t    n, cap;
    DcSwitch* sw;
    size_t    d0;     /* dimension before the extension                         */
};

/* ------------------------------------------------------------------ *
 *  Expression helpers (all consume their arguments)                   *
 * ------------------------------------------------------------------ */
static Expr* dc_add(Expr* a, Expr* b) { return nd_call2(SYM_Plus, a, b); }
static Expr* dc_mul(Expr* a, Expr* b) { return nd_call2(SYM_Times, a, b); }
static Expr* dc_neg(Expr* a) { return dc_mul(expr_new_integer(-1), a); }
static Expr* dc_sub(Expr* a, Expr* b) { return dc_add(a, dc_neg(b)); }
static Expr* dc_omx(Expr* a) { return dc_sub(expr_new_integer(1), a); }   /* 1 - a */
static Expr* dc_int_e(int64_t v) { return expr_new_integer(v); }

static const char* dc_head(const Expr* e) {
    if (!e || e->type != EXPR_FUNCTION || e->data.function.head->type != EXPR_SYMBOL) return NULL;
    return e->data.function.head->data.symbol.name;
}

static bool dc_is_zero(const Expr* e) {
    return e && ((e->type == EXPR_INTEGER && e->data.integer == 0)
                 || (e->type == EXPR_REAL && e->data.real == 0.0));
}

static bool dc_is_sym(const Expr* e, const char* name) {
    return e && e->type == EXPR_SYMBOL && e->data.symbol.name == name;
}

/* The reduced-state symbols are NDSolve`y0, NDSolve`y1, ... (ndsolve.c). */
static bool dc_state_name(const char* nm) {
    return strncmp(nm, "NDSolve`y", 9) == 0 && nm[9] >= '0' && nm[9] <= '9';
}

/* Does e mention the independent variable (when tvar != NULL) or the state? */
static bool dc_depends(const Expr* e, const char* tvar) {
    if (e->type == EXPR_SYMBOL)
        return (tvar && e->data.symbol.name == tvar) || dc_state_name(e->data.symbol.name);
    if (e->type != EXPR_FUNCTION) return false;
    if (dc_depends(e->data.function.head, tvar)) return true;
    for (size_t i = 0; i < e->data.function.arg_count; i++)
        if (dc_depends(e->data.function.args[i], tvar)) return true;
    return false;
}

static bool dc_mentions(const Expr* e, const char* name) {
    if (e->type == EXPR_SYMBOL) return e->data.symbol.name == name;
    if (e->type != EXPR_FUNCTION) return false;
    if (dc_mentions(e->data.function.head, name)) return true;
    for (size_t i = 0; i < e->data.function.arg_count; i++)
        if (dc_mentions(e->data.function.args[i], name)) return true;
    return false;
}

static bool dc_has_head(const Expr* e, const char* h) {
    if (e->type != EXPR_FUNCTION) return false;
    if (dc_head(e) == h) return true;
    if (dc_has_head(e->data.function.head, h)) return true;
    for (size_t i = 0; i < e->data.function.arg_count; i++)
        if (dc_has_head(e->data.function.args[i], h)) return true;
    return false;
}

/* e with the symbol `s` replaced by v (both borrowed), evaluated. */
static Expr* dc_at(const Expr* e, const Expr* s, const Expr* v) {
    Expr* lit = (Expr*)s;
    Expr* sub = (Expr*)v;
    return nd_replace_all(expr_copy((Expr*)e), &lit, &sub, 1);
}

/* D[e, v] (borrowed), evaluated; NULL when it does not evaluate. */
static Expr* dc_D(const Expr* e, const Expr* v) {
    Expr* r = eval_and_free(nd_call2(SYM_D, expr_copy((Expr*)e), expr_copy((Expr*)v)));
    if (r && (dc_has_head(r, SYM_D) || dc_has_head(r, SYM_Derivative))) { expr_free(r); return NULL; }
    return r;
}

static Expr* dc_state_sym(size_t idx) {
    char buf[64];
    snprintf(buf, sizeof buf, "NDSolve`y%zu", idx);
    return expr_new_symbol(intern_symbol(buf));
}

/* ------------------------------------------------------------------ *
 *  Analysis: switching functions -> branch variables                  *
 * ------------------------------------------------------------------ */
typedef struct {
    NdProblem*        P;
    struct NdDiscont* D;
    bool live;      /* the right-hand side's pass (see dc_select)           */
    bool unsafe;    /* a choice had a branch that is not safe (dc_safe)       */
} DcCtx;

static DcSwitch* dc_push(DcCtx* C, DcKind kind, Expr* g) {
    struct NdDiscont* D = C->D;
    if (D->n == D->cap) {
        D->cap = D->cap ? 2 * D->cap : 4;
        D->sw = realloc(D->sw, sizeof(DcSwitch) * D->cap);
    }
    DcSwitch* s = &D->sw[D->n];
    memset(s, 0, sizeof *s);
    s->kind = kind;
    s->g = g;
    s->is = D->d0 + D->n;
    s->sym = dc_state_sym(s->is);
    D->n++;
    return s;
}

/* The indicator of g > 0 (owned): the branch symbol of the surface g = 0, or
 * 1 - it when an earlier use met the surface as -g.  NULL (g freed) when g is
 * free of t and the state: nothing switches. */
static Expr* dc_two(DcCtx* C, Expr* g, bool disc) {
    g = eval_and_free(g);
    if (!g || !dc_depends(g, C->P->tvar)) { expr_free(g); return NULL; }
    Expr* ng = NULL;
    struct NdDiscont* D = C->D;
    for (size_t k = 0; k < D->n; k++) {
        DcSwitch* s = &D->sw[k];
        if (s->kind != DC_TWO) continue;
        if (expr_eq(s->g, g)) {
            s->disc = s->disc || disc;
            expr_free(g); expr_free(ng);
            return expr_copy(s->sym);
        }
        if (!ng) ng = eval_and_free(dc_neg(expr_copy(g)));
        if (expr_eq(s->g, ng)) {
            s->disc = s->disc || disc;
            expr_free(g); expr_free(ng);
            return dc_omx(expr_copy(s->sym));
        }
    }
    expr_free(ng);
    DcSwitch* s = dc_push(C, DC_TWO, g);
    s->disc = disc;
    return expr_copy(s->sym);
}

/* The integer branch of Floor/Ceiling/Round[g] (owned), or NULL (g freed). */
static Expr* dc_intsw(DcCtx* C, Expr* g, int ik) {
    g = eval_and_free(g);
    if (!g || !dc_depends(g, C->P->tvar)) { expr_free(g); return NULL; }
    double a = ik == IK_FLOOR ? 0.0 : (ik == IK_CEILING ? -1.0 : -0.5);
    struct NdDiscont* D = C->D;
    for (size_t k = 0; k < D->n; k++) {
        DcSwitch* s = &D->sw[k];
        if (s->kind == DC_INT && s->ik == ik && expr_eq(s->g, g)) { expr_free(g); return expr_copy(s->sym); }
    }
    DcSwitch* s = dc_push(C, DC_INT, g);
    s->a = a; s->ik = ik; s->disc = true;
    return expr_copy(s->sym);
}

static Expr* dc_walk(DcCtx* C, const Expr* e);

/* e's head with walked arguments. */
static Expr* dc_rebuild(DcCtx* C, const Expr* e) {
    size_t n = e->data.function.arg_count;
    Expr** a = malloc(sizeof(Expr*) * (n ? n : 1));
    for (size_t i = 0; i < n; i++) a[i] = dc_walk(C, e->data.function.args[i]);
    Expr* r = expr_new_function(expr_copy(e->data.function.head), a, n);
    free(a);
    return r;
}

static Expr* dc_call1(const char* h, Expr* x) { return nd_call1(h, x); }

/* The comparison x op y (op one of Greater, GreaterEqual, Less, LessEqual)
 * as 0/1 arithmetic, or NULL. */
static Expr* dc_compare(DcCtx* C, const char* op, const Expr* x, const Expr* y) {
    if (op != SYM_Greater && op != SYM_GreaterEqual && op != SYM_Less && op != SYM_LessEqual)
        return NULL;
    Expr* a = dc_walk(C, x);
    Expr* b = dc_walk(C, y);
    bool gt = (op == SYM_Greater || op == SYM_GreaterEqual);
    Expr* w = dc_two(C, gt ? dc_sub(expr_copy(a), expr_copy(b)) : dc_sub(expr_copy(b), expr_copy(a)), true);
    if (w) { expr_free(a); expr_free(b); return w; }
    /* constant: decide it now */
    Expr* r = eval_and_free(nd_call2(op, a, b));
    Expr* v = NULL;
    if (dc_is_sym(r, SYM_True)) v = dc_int_e(1);
    else if (dc_is_sym(r, SYM_False)) v = dc_int_e(0);
    expr_free(r);
    return v;
}

/* A condition as 0/1 arithmetic of branch variables (owned), or NULL when
 * it is not one this module represents (Equal, a pattern test, ...). */
static Expr* dc_cond(DcCtx* C, const Expr* c) {
    if (dc_is_sym(c, SYM_True)) return dc_int_e(1);
    if (dc_is_sym(c, SYM_False)) return dc_int_e(0);
    const char* h = dc_head(c);
    if (!h) return NULL;
    size_t n = c->data.function.arg_count;
    Expr** A = c->data.function.args;
    if ((h == SYM_Greater || h == SYM_GreaterEqual || h == SYM_Less || h == SYM_LessEqual) && n >= 2) {
        Expr* acc = dc_int_e(1);
        for (size_t i = 0; i + 1 < n; i++) {
            Expr* w = dc_compare(C, h, A[i], A[i + 1]);
            if (!w) { expr_free(acc); return NULL; }
            acc = dc_mul(acc, w);
        }
        return acc;
    }
    if (h == SYM_Inequality && n >= 3 && (n % 2) == 1) {
        Expr* acc = dc_int_e(1);
        for (size_t i = 0; i + 2 < n; i += 2) {
            const char* op = A[i + 1]->type == EXPR_SYMBOL ? A[i + 1]->data.symbol.name : NULL;
            Expr* w = op ? dc_compare(C, op, A[i], A[i + 2]) : NULL;
            if (!w) { expr_free(acc); return NULL; }
            acc = dc_mul(acc, w);
        }
        return acc;
    }
    if ((h == SYM_Positive || h == SYM_NonNegative || h == SYM_Negative || h == SYM_NonPositive)
        && n == 1) {
        Expr* z = dc_int_e(0);
        bool pos = (h == SYM_Positive || h == SYM_NonNegative);
        Expr* r = dc_compare(C, pos ? SYM_Greater : SYM_Less, A[0], z);
        expr_free(z);
        return r;
    }
    if (h == SYM_Not && n == 1) {
        Expr* b = dc_cond(C, A[0]);
        return b ? dc_omx(b) : NULL;
    }
    if ((h == SYM_And || h == SYM_Or) && n >= 1) {
        Expr* acc = dc_int_e(1);
        for (size_t i = 0; i < n; i++) {
            Expr* b = dc_cond(C, A[i]);
            if (!b) { expr_free(acc); return NULL; }
            acc = dc_mul(acc, h == SYM_And ? b : dc_omx(b));
        }
        return h == SYM_And ? acc : dc_omx(acc);
    }
    if (h == SYM_Xor && n == 2) {
        Expr* b1 = dc_cond(C, A[0]);
        Expr* b2 = b1 ? dc_cond(C, A[1]) : NULL;
        if (!b2) { expr_free(b1); return NULL; }
        Expr* prod = dc_mul(dc_int_e(-2), dc_mul(expr_copy(b1), expr_copy(b2)));
        return dc_add(dc_add(b1, b2), prod);
    }
    if (!dc_depends(c, C->P->tvar)) {
        Expr* r = eval_and_free(expr_copy((Expr*)c));
        Expr* v = NULL;
        if (dc_is_sym(r, SYM_True)) v = dc_int_e(1);
        else if (dc_is_sym(r, SYM_False)) v = dc_int_e(0);
        expr_free(r);
        return v;
    }
    return NULL;
}

/* Is e defined (real and finite) for every real value of t and the state?
 * A branch that is may be multiplied by its 0/1 selector; one that is not
 * (Sqrt[y], Log[y], 1/y) would be evaluated outside its region and spoil the
 * selected branch with a NaN (0 * NaN). */
static bool dc_safe(const Expr* e, const char* tvar) {
    if (e->type != EXPR_FUNCTION) return true;
    if (!dc_depends(e, tvar)) return true;
    const char* h = dc_head(e);
    size_t n = e->data.function.arg_count;
    if (h == SYM_Power && n == 2) {
        const Expr* x = e->data.function.args[1];
        bool natural = x->type == EXPR_INTEGER && x->data.integer >= 0;
        bool const_base = !dc_depends(e->data.function.args[0], tvar);
        if (!natural && !const_base) return false;
    } else if (!(h == SYM_Plus || h == SYM_Times || h == SYM_Exp || h == SYM_Sin || h == SYM_Cos
                 || h == SYM_Sinh || h == SYM_Cosh || h == SYM_Tanh || h == SYM_ArcTan
                 || h == SYM_Abs || h == SYM_If || h == SYM_Greater)) return false;
    for (size_t i = 0; i < n; i++)
        if (!dc_safe(e->data.function.args[i], tvar)) return false;
    return true;
}

/* The choice "a where cond, else b", with B the 0/1 arithmetic of cond (all
 * consumed but cond, borrowed): B a + (1 - B) b.  A branch that is not safe
 * to evaluate outside its region cannot be continued past the surface, so
 * there the right-hand side keeps the live choice If[cond, a, b] (the event
 * still tracks the surface, for sliding), and the frozen form If[B > 1/2,
 * a, b] -- not affine in B's variables -- serves the one-sided fields of the
 * sliding analysis only. */
static Expr* dc_walk(DcCtx* C, const Expr* e);
static Expr* dc_select(DcCtx* C, Expr* B, const Expr* cond, Expr* a, Expr* b) {
    if (dc_safe(a, C->P->tvar) && dc_safe(b, C->P->tvar))
        return dc_add(dc_mul(expr_copy(B), a), dc_mul(dc_omx(B), b));
    C->unsafe = true;
    if (C->live) {
        expr_free(B);
        Expr* args[3] = { dc_walk(C, cond), a, b };
        return expr_new_function(expr_new_symbol(SYM_If), args, 3);
    }
    for (size_t k = 0; k < C->D->n; k++)
        if (dc_mentions(B, C->D->sw[k].sym->data.symbol.name)) C->D->sw[k].nonaff = true;
    Expr* args[3] = { nd_call2(SYM_Greater, B, make_rational(1, 2)), a, b };
    return expr_new_function(expr_new_symbol(SYM_If), args, 3);
}

/* Piecewise[{{v1, c1}, ...}, def] / Which[c1, v1, ...]: the pieces from the
 * last, B_i v_i + (1 - B_i) rest.  NULL when a condition is unsupported. */
static Expr* dc_pieces(DcCtx* C, const Expr** vals, const Expr** conds, size_t m, const Expr* def) {
    Expr* acc = def ? dc_walk(C, def) : dc_int_e(0);
    for (size_t q = m; q-- > 0;) {
        Expr* B = dc_cond(C, conds[q]);
        if (!B) { expr_free(acc); return NULL; }
        acc = dc_select(C, B, conds[q], dc_walk(C, vals[q]), acc);
    }
    return acc;
}

static bool dc_is_list(const Expr* e) { return dc_head(e) == SYM_List; }

/* May a frozen branch inside e's arguments be continued past its surface?
 * Only through functions defined for every real argument.  A frozen branch is
 * the analytic continuation of the field on one side, and the integrator
 * evaluates it up to a step beyond the surface before the event is located:
 * Max[p, 0]^(3/2) frozen to p^(3/2) is complex there, and so is Sqrt[Abs[y]]
 * frozen to Sqrt[y].  The switches under any other head are left live. */
static bool dc_transparent(const Expr* e, const char* tvar) {
    const char* h = dc_head(e);
    if (!h) return false;
    if (h == SYM_Power && e->data.function.arg_count == 2) {
        const Expr* x = e->data.function.args[1];
        return x->type == EXPR_INTEGER || !dc_depends(e->data.function.args[0], tvar);
    }
    return h == SYM_Plus || h == SYM_Times || h == SYM_List || h == SYM_Exp || h == SYM_Sin
        || h == SYM_Cos || h == SYM_Sinh || h == SYM_Cosh || h == SYM_Tanh || h == SYM_ArcTan;
}

static Expr* dc_walk(DcCtx* C, const Expr* e) {
    if (e->type != EXPR_FUNCTION) return expr_copy((Expr*)e);
    const char* h = dc_head(e);
    if (!h) return expr_copy((Expr*)e);
    size_t n = e->data.function.arg_count;
    Expr** A = e->data.function.args;
    const char* tv = C->P->tvar;

    if ((h == SYM_Sign || h == intern_symbol("RealSign")) && n == 1) {
        Expr* x = dc_walk(C, A[0]);
        Expr* w = dc_two(C, expr_copy(x), true);
        if (!w) return dc_call1(h, x);
        expr_free(x);
        return dc_add(dc_int_e(-1), dc_mul(dc_int_e(2), w));                    /* 2 w - 1 */
    }
    if ((h == SYM_UnitStep || h == SYM_HeavisideTheta) && n >= 1) {
        Expr* acc = dc_int_e(1);
        for (size_t i = 0; i < n; i++) {
            Expr* x = dc_walk(C, A[i]);
            Expr* w = dc_two(C, expr_copy(x), true);
            if (w) { expr_free(x); acc = dc_mul(acc, w); }
            else acc = dc_mul(acc, dc_call1(h, x));
        }
        return acc;
    }
    if ((h == SYM_Abs || h == intern_symbol("RealAbs") || h == SYM_Ramp) && n == 1) {
        Expr* x = dc_walk(C, A[0]);
        Expr* w = dc_two(C, expr_copy(x), false);
        if (!w) return dc_call1(h, x);
        if (h == SYM_Ramp) return dc_mul(w, x);                                 /* w x */
        return dc_mul(dc_add(dc_int_e(-1), dc_mul(dc_int_e(2), w)), x);         /* (2w - 1) x */
    }
    if ((h == SYM_Max || h == SYM_Min) && n >= 1) {
        for (size_t i = 0; i < n; i++) if (dc_is_list(A[i])) return dc_rebuild(C, e);
        Expr* acc = dc_walk(C, A[0]);
        for (size_t i = 1; i < n; i++) {
            Expr* b = dc_walk(C, A[i]);
            Expr* w = dc_two(C, dc_sub(expr_copy(acc), expr_copy(b)), false);   /* acc > b */
            if (!w) { acc = eval_and_free(nd_call2(h, acc, b)); continue; }
            if (h == SYM_Max) acc = dc_add(expr_copy(b), dc_mul(w, dc_sub(acc, b)));   /* b + w (acc - b) */
            else              acc = dc_add(expr_copy(acc), dc_mul(w, dc_sub(b, acc))); /* acc + w (b - acc) */
        }
        return acc;
    }
    if (h == SYM_Clip && n >= 1 && n <= 3) {
        const Expr* lim = n >= 2 ? A[1] : NULL;
        if (lim && !(dc_is_list(lim) && lim->data.function.arg_count == 2)) return dc_rebuild(C, e);
        if (n <= 2) {
            /* Max[lo, Min[x, hi]] */
            Expr* lo = lim ? expr_copy(lim->data.function.args[0]) : dc_int_e(-1);
            Expr* hi = lim ? expr_copy(lim->data.function.args[1]) : dc_int_e(1);
            Expr* m = nd_call2(SYM_Max, lo, nd_call2(SYM_Min, expr_copy(A[0]), hi));
            Expr* r = dc_walk(C, m);
            expr_free(m);
            return r;
        }
        const Expr* val = A[2];
        if (!(dc_is_list(val) && val->data.function.arg_count == 2)) return dc_rebuild(C, e);
        /* Piecewise[{{vlo, x < lo}, {vhi, x > hi}}, x] */
        Expr* p1 = nd_call2(SYM_List, expr_copy(val->data.function.args[0]),
                            nd_call2(SYM_Less, expr_copy(A[0]), expr_copy(lim->data.function.args[0])));
        Expr* p2 = nd_call2(SYM_List, expr_copy(val->data.function.args[1]),
                            nd_call2(SYM_Greater, expr_copy(A[0]), expr_copy(lim->data.function.args[1])));
        Expr* pw = nd_call2(SYM_Piecewise, nd_call2(SYM_List, p1, p2), expr_copy(A[0]));
        Expr* r = dc_walk(C, pw);
        expr_free(pw);
        return r;
    }
    if (h == SYM_Boole && n == 1) {
        Expr* B = dc_cond(C, A[0]);
        return B ? B : dc_rebuild(C, e);
    }
    if (h == SYM_If && n == 3) {
        Expr* B = dc_cond(C, A[0]);
        if (!B) return dc_rebuild(C, e);
        return dc_select(C, B, A[0], dc_walk(C, A[1]), dc_walk(C, A[2]));
    }
    if (h == SYM_Piecewise && (n == 1 || n == 2) && dc_is_list(A[0])) {
        size_t m = A[0]->data.function.arg_count;
        const Expr** vals = malloc(sizeof(Expr*) * (m ? m : 1));
        const Expr** conds = malloc(sizeof(Expr*) * (m ? m : 1));
        bool ok = true;
        for (size_t q = 0; q < m && ok; q++) {
            const Expr* pc = A[0]->data.function.args[q];
            if (!dc_is_list(pc) || pc->data.function.arg_count != 2) { ok = false; break; }
            vals[q] = pc->data.function.args[0]; conds[q] = pc->data.function.args[1];
        }
        Expr* r = ok ? dc_pieces(C, vals, conds, m, n == 2 ? A[1] : NULL) : NULL;
        free(vals); free(conds);
        return r ? r : dc_rebuild(C, e);
    }
    if (h == SYM_Which && n >= 2 && (n % 2) == 0) {
        /* a final True clause is the default; without one no clause may fail */
        size_t m = n / 2;
        const Expr* def = NULL;
        if (dc_is_sym(A[n - 2], SYM_True)) { def = A[n - 1]; m--; }
        if (!def) return dc_rebuild(C, e);
        const Expr** vals = malloc(sizeof(Expr*) * (m ? m : 1));
        const Expr** conds = malloc(sizeof(Expr*) * (m ? m : 1));
        for (size_t q = 0; q < m; q++) { conds[q] = A[2 * q]; vals[q] = A[2 * q + 1]; }
        Expr* r = dc_pieces(C, vals, conds, m, def);
        free(vals); free(conds);
        return r ? r : dc_rebuild(C, e);
    }
    if ((h == SYM_Floor || h == SYM_Ceiling || h == SYM_Round) && (n == 1 || n == 2)) {
        int ik = h == SYM_Floor ? IK_FLOOR : (h == SYM_Ceiling ? IK_CEILING : IK_ROUND);
        if (n == 2) {
            /* F[x, a] = a F[x / a] for a free of t and the state */
            if (dc_depends(A[1], tv)) return dc_rebuild(C, e);
            Expr* q = nd_call2(SYM_Times, expr_copy(A[1]), nd_call1(h,
                          nd_call2(SYM_Times, expr_copy(A[0]), nd_call2(SYM_Power, expr_copy(A[1]), dc_int_e(-1)))));
            Expr* r = dc_walk(C, q);
            expr_free(q);
            return r;
        }
        Expr* x = dc_walk(C, A[0]);
        Expr* s = dc_intsw(C, expr_copy(x), ik);
        if (!s) return dc_call1(h, x);
        expr_free(x);
        return s;
    }
    if ((h == SYM_IntegerPart || h == SYM_FractionalPart) && n == 1) {
        /* IntegerPart[x] = UnitStep[x] Floor[x] + (1 - UnitStep[x]) Ceiling[x] */
        Expr* x = expr_copy(A[0]);
        Expr* us = nd_call1(SYM_UnitStep, expr_copy(x));
        Expr* ip = dc_add(dc_mul(expr_copy(us), nd_call1(SYM_Floor, expr_copy(x))),
                          dc_mul(dc_omx(us), nd_call1(SYM_Ceiling, expr_copy(x))));
        Expr* q = h == SYM_IntegerPart ? ip : dc_sub(expr_copy(x), ip);
        expr_free(x);
        Expr* r = dc_walk(C, q);
        expr_free(q);
        return r;
    }
    if ((h == SYM_Mod || h == SYM_Quotient) && (n == 2 || n == 3)) {
        /* Mod[m, k, d] = m - k Floor[(m - d)/k], Quotient[m, k, d] = Floor[(m - d)/k],
         * for k (and d) free of t and the state */
        if (dc_depends(A[1], tv) || (n == 3 && dc_depends(A[2], tv))) return dc_rebuild(C, e);
        Expr* num = n == 3 ? dc_sub(expr_copy(A[0]), expr_copy(A[2])) : expr_copy(A[0]);
        Expr* fl = nd_call1(SYM_Floor, dc_mul(num, nd_call2(SYM_Power, expr_copy(A[1]), dc_int_e(-1))));
        Expr* q = h == SYM_Quotient ? fl : dc_sub(expr_copy(A[0]), dc_mul(expr_copy(A[1]), fl));
        Expr* r = dc_walk(C, q);
        expr_free(q);
        return r;
    }
    return dc_transparent(e, tv) ? dc_rebuild(C, e) : expr_copy((Expr*)e);
}

/* ------------------------------------------------------------------ *
 *  Numeric evaluation                                                 *
 * ------------------------------------------------------------------ */
/* e at (t, Y): through the bound state during an integration (`bound`), or
 * by substitution before it starts (binding there would leave the state
 * symbols with values the symbolic preprocessing of the drivers reads). */
static bool dc_eval(NdProblem* P, Expr* e, double t, const double* Y, bool bound, double* out) {
    if (!e) return false;
    if (bound) {
        nd_bind_point(P, t, Y);
        return nd_eval_bound(P, e, out);
    }
    size_t d = P->d;
    Expr** lits = malloc(sizeof(Expr*) * (d + 1));
    Expr** subs = malloc(sizeof(Expr*) * (d + 1));
    for (size_t i = 0; i < d; i++) { lits[i] = P->ysym[i]; subs[i] = expr_new_real(Y[i]); }
    Expr* ts = expr_new_symbol(P->tvar);
    lits[d] = ts; subs[d] = expr_new_real(t);
    Expr* r = nd_replace_all(expr_copy(e), lits, subs, d + 1);
    for (size_t i = 0; i <= d; i++) expr_free(subs[i]);
    expr_free(ts); free(lits); free(subs);
    Expr* nv = r ? numericalize(r, numeric_machine_spec()) : NULL;
    bool ok = nv && nd_to_double(nv, out) && isfinite(*out);
    expr_free(r); expr_free(nv);
    return ok;
}

/* ------------------------------------------------------------------ *
 *  Branch decisions                                                   *
 * ------------------------------------------------------------------ */
/* Switch s sits on the surface between its branch values lo < hi at (t, Y).
 * G(v) is dg/dt with the branch at v: the field on the hi side moves along
 * dir * G(hi), on the lo side along dir * G(lo).  `from` is the side the
 * solution arrives from (+1 hi, -1 lo, 0 none).  Writes the branch into Y. */
static void dc_surface(NdProblem* P, DcSwitch* s, double t, double* Y, double lo, double hi,
                       int from, double dir, bool bound) {
    double Glo = 0.0, Ghi = 0.0;
    bool okg = false;
    if (s->G) {
        double* Yt = malloc(sizeof(double) * P->d);
        memcpy(Yt, Y, sizeof(double) * P->d);
        if (s->slide) Yt[s->im] = 0.0;
        Yt[s->is] = lo;
        okg = dc_eval(P, s->G, t, Yt, bound, &Glo);
        Yt[s->is] = hi;
        okg = okg && dc_eval(P, s->G, t, Yt, bound, &Ghi);
        free(Yt);
    }
    int own = (s->kind == DC_INT && s->ik == IK_CEILING) ? -1 : 1;
    int side;
    double ulo = dir * Glo, uhi = dir * Ghi;
    if (!okg) side = from > 0 ? -1 : (from < 0 ? 1 : own);
    else if (s->slide && uhi < 0.0 && ulo > 0.0) side = 0;          /* both point in */
    else if (from > 0) side = ulo < 0.0 ? -1 : (uhi > 0.0 ? 1 : -1);
    else if (from < 0) side = uhi > 0.0 ? 1 : (ulo < 0.0 ? -1 : 1);
    else side = (uhi > 0.0 && !(ulo < 0.0)) ? 1 : ((ulo < 0.0 && !(uhi > 0.0)) ? -1 : own);
    if (side == 0) {
        Y[s->im] = 1.0;
        Y[s->is] = hi;
        g_nd_discont_stats.slides++;
    } else {
        if (s->slide) Y[s->im] = 0.0;
        Y[s->is] = side > 0 ? hi : lo;
    }
}

static void dc_bounds(const DcSwitch* s, const double* Y, double* lo, double* hi) {
    if (s->kind == DC_TWO) { *lo = 0.0; *hi = 1.0; }
    else { *hi = Y[s->is]; *lo = *hi - 1.0; }
}

/* Leave the sliding mode toward the branch sigma has reached. */
static void dc_exit_slide(NdProblem* P, DcSwitch* s, double t, double* Y, bool bound) {
    double lo, hi, sg;
    dc_bounds(s, Y, &lo, &hi);
    if (!dc_eval(P, s->sigma, t, Y, bound, &sg)) sg = hi;
    Y[s->im] = 0.0;
    Y[s->is] = sg >= 0.5 * (lo + hi) ? hi : lo;
}

bool nd_discont_sliding(const struct NdDiscont* D, size_t k, const double* Y) {
    if (!D || k >= D->n) return false;
    const DcSwitch* s = &D->sw[k];
    return s->slide && Y[s->im] > 0.5;
}

/* tolerance for "on the surface" at a point: relative to the point's size */
static double dc_tol(const struct NdDiscont* D, double t, const double* Y) {
    double m = fabs(t);
    for (size_t i = 0; i < D->d0; i++) if (fabs(Y[i]) > m) m = fabs(Y[i]);
    return 1e-10 * (1.0 + m);
}

/* The branch of a (non-sliding) switch that agrees with (t, Y): by the side
 * of the surface, or, on it, by the direction the field moves (dc_surface).
 * Returns true when it changed. */
static bool dc_agree(NdProblem* P, const struct NdDiscont* D, DcSwitch* s,
                     double t, double* Y, double gv, double dir, bool bound) {
    double tol = dc_tol(D, t, Y);
    double w0 = Y[s->is], m0 = s->slide ? Y[s->im] : 0.0;
    if (s->kind == DC_TWO) {
        bool side = w0 > 0.5;
        if (fabs(gv) <= tol) dc_surface(P, s, t, Y, 0.0, 1.0, side ? 1 : -1, dir, bound);
        else Y[s->is] = gv > 0.0 ? 1.0 : 0.0;
    } else {
        double x = gv - s->a, K = floor(x + 0.5);
        if (fabs(x - K) <= tol) dc_surface(P, s, t, Y, K - 1.0, K, w0 >= K ? 1 : -1, dir, bound);
        else Y[s->is] = floor(x);
    }
    return Y[s->is] != w0 || (s->slide && Y[s->im] != m0);
}

void nd_discont_cross(NdProblem* P, struct NdDiscont* D, size_t k,
                      double te, double* Y, double dir) {
    if (!D || k >= D->n) return;
    DcSwitch* s = &D->sw[k];
    s->touched = true;
    g_nd_discont_stats.crossings++;
    if (s->slide && Y[s->im] > 0.5) { dc_exit_slide(P, s, te, Y, true); return; }
    double gv = 0.0;
    bool ok = dc_eval(P, s->geff, te, Y, true, &gv);
    double tol = dc_tol(D, te, Y);
    if (s->kind == DC_TWO) {
        if (ok && fabs(gv) > 1e3 * tol) dc_agree(P, D, s, te, Y, gv, dir, true);   /* off the surface */
        else dc_surface(P, s, te, Y, 0.0, 1.0, Y[s->is] > 0.5 ? 1 : -1, dir, true);
        return;
    }
    double n = Y[s->is];
    double x = ok ? gv - s->a - n : 0.0;
    if (ok && fabs(x) > 1e3 * tol && fabs(x - 1.0) > 1e3 * tol) dc_agree(P, D, s, te, Y, gv, dir, true);
    else if (x > 0.5) dc_surface(P, s, te, Y, n, n + 1.0, -1, dir, true);   /* up through n + 1 */
    else              dc_surface(P, s, te, Y, n - 1.0, n, 1, dir, true);    /* down through n   */
}

/* Agreement of switch s with the point (t, Y) after an event elsewhere. */
static bool dc_reconcile_one(NdProblem* P, const struct NdDiscont* D, DcSwitch* s,
                             double t, double* Y, double dir, bool bound) {
    double gv;
    if (!dc_eval(P, s->geff, t, Y, bound, &gv)) return false;
    double tol = dc_tol(D, t, Y);
    if (s->slide && Y[s->im] > 0.5) {
        double lo, hi, sg;
        dc_bounds(s, Y, &lo, &hi);
        double off = s->kind == DC_TWO ? gv : gv - s->a - hi;
        if (fabs(off) > 1e3 * tol) {                    /* moved off the surface */
            Y[s->im] = 0.0;
            dc_agree(P, D, s, t, Y, gv, dir, bound);
            return true;
        }
        if (dc_eval(P, s->sigma, t, Y, bound, &sg) && (sg < lo - 1e-9 || sg > hi + 1e-9)) {
            dc_exit_slide(P, s, t, Y, bound);
            return true;
        }
        return false;
    }
    /* consistent and clearly off the surface: nothing to do; on the surface
     * the field's direction decides (a coincident event, a reset onto it) */
    if (s->kind == DC_TWO) {
        if (fabs(gv) > tol && ((Y[s->is] > 0.5) == (gv > 0.0))) return false;
    } else {
        double x = gv - s->a, n = Y[s->is], K = floor(x + 0.5);
        if (fabs(x - K) > tol && x > n && x < n + 1.0) return false;
    }
    return dc_agree(P, D, s, t, Y, gv, dir, bound);
}

bool nd_discont_reconcile(NdProblem* P, struct NdDiscont* D, long skip, const bool* only,
                          double te, double* Y, double dir) {
    if (!D) return false;
    bool changed = false;
    for (size_t k = 0; k < D->n; k++) {
        if ((long)k == skip || (only && !only[k])) continue;
        DcSwitch* s = &D->sw[k];
        if (dc_reconcile_one(P, D, s, te, Y, dir, true)) {
            s->touched = true;
            changed = true;
            g_nd_discont_stats.reconciles++;
        }
    }
    return changed;
}

size_t nd_discont_count(const struct NdDiscont* D) { return D ? D->n : 0; }

bool nd_discont_take_touched(struct NdDiscont* D, size_t k) {
    if (!D || k >= D->n) return false;
    bool t = D->sw[k].touched;
    D->sw[k].touched = false;
    return t;
}

/* ------------------------------------------------------------------ *
 *  Setup                                                              *
 * ------------------------------------------------------------------ */
void nd_discont_free(struct NdDiscont* D) {
    if (!D) return;
    for (size_t k = 0; k < D->n; k++) {
        DcSwitch* s = &D->sw[k];
        expr_free(s->g); expr_free(s->sym); expr_free(s->msym);
        expr_free(s->G); expr_free(s->sigma); expr_free(s->geff);
    }
    free(D->sw);
    free(D);
}

static bool dc_is_dp_rule(const Expr* r) {
    const char* h = dc_head(r);
    if ((h != SYM_Rule && h != SYM_RuleDelayed) || r->data.function.arg_count != 2) return false;
    const Expr* k = r->data.function.args[0];
    const char* kn = k->type == EXPR_STRING ? k->data.string : (k->type == EXPR_SYMBOL ? k->data.symbol.name : "");
    const char* tick = strrchr(kn, '`');
    return strcmp(tick ? tick + 1 : kn, "DiscontinuityProcessing") == 0;
}

/* Method -> {..., "DiscontinuityProcessing" -> v}: v is False?  The rule is
 * an option of the problem, not of the time integrator, so it is taken out
 * of the sub-options the integrators read (they reject an unknown one). */
static bool dc_disabled(NdProblem* P, NdOpts* o) {
    const Expr* l = o ? o->method_subopts : NULL;
    if (!l || dc_head(l) != SYM_List) return false;
    size_t n = l->data.function.arg_count, hit = n;
    for (size_t i = 0; i < n; i++) if (dc_is_dp_rule(l->data.function.args[i])) hit = i;
    if (hit == n) return false;
    bool off = dc_is_sym(l->data.function.args[hit]->data.function.args[1], SYM_False);
    Expr** a = malloc(sizeof(Expr*) * n);
    size_t m = 0;
    for (size_t i = 0; i < n; i++)
        if (!dc_is_dp_rule(l->data.function.args[i])) a[m++] = expr_copy(l->data.function.args[i]);
    /* ... nor is {Name} alone: the name is already o->method */
    if (m == 1 && dc_head(a[0]) != SYM_Rule && dc_head(a[0]) != SYM_RuleDelayed) {
        expr_free(a[0]);
        m = 0;
    }
    if (m == 0) {
        /* {"DiscontinuityProcessing" -> v} alone: no sub-options left, so the
         * method is plain Automatic (an empty list read as a configured
         * ExplicitRungeKutta, with that method's default controller, not
         * Automatic's tuned one: a smooth problem took 29 steps against 31) */
        free(a);
        o->method_subopts = NULL;
        return off;
    }
    Expr* fl = expr_new_function(expr_new_symbol(SYM_List), a, m);
    free(a);
    o->method_subopts = fl;
    nd_events_keep(P, fl);
    return off;
}

/* Is every component affine in the symbol s? */
static bool dc_affine(Expr** f, size_t d0, const Expr* s) {
    for (size_t i = 0; i < d0; i++) {
        if (!dc_mentions(f[i], s->data.symbol.name)) continue;
        Expr* d1 = dc_D(f[i], s);
        Expr* d2 = d1 ? dc_D(d1, s) : NULL;
        bool ok = d2 && dc_is_zero(d2);
        expr_free(d1); expr_free(d2);
        if (!ok) return false;
    }
    return true;
}

/* dg/dt along the field f: sum_j D[g, y_j] f_j + D[g, t]; NULL if any
 * derivative does not evaluate. */
static Expr* dc_gdot(NdProblem* P, Expr** f, size_t d0, const Expr* g) {
    Expr* acc = dc_int_e(0);
    for (size_t j = 0; j < d0; j++) {
        if (!dc_mentions(g, P->ysym[j]->data.symbol.name)) continue;
        Expr* dj = dc_D(g, P->ysym[j]);
        if (!dj) { expr_free(acc); return NULL; }
        acc = dc_add(acc, dc_mul(dj, expr_copy(f[j])));
    }
    if (dc_mentions(g, P->tvar)) {
        Expr* ts = expr_new_symbol(P->tvar);
        Expr* dt = dc_D(g, ts);
        expr_free(ts);
        if (!dt) { expr_free(acc); return NULL; }
        acc = dc_add(acc, dt);
    }
    return eval_and_free(acc);
}

void nd_discont_setup(NdProblem* P, NdOpts* o) {
    memset(&g_nd_discont_stats, 0, sizeof g_nd_discont_stats);
    if (dc_disabled(P, o)) return;
    if (!P->f || !P->ysym || P->d == 0 || !P->tvar) return;
    if (P->rhs_hook || P->op || P->nextra || P->delay || P->realified) return;
    /* symbolic work: t and the state must be free symbols */
    if (symtab_get_def(P->tvar)->own_values) return;
    for (size_t i = 0; i < P->d; i++)
        if (!P->ysym[i] || P->ysym[i]->type != EXPR_SYMBOL
            || !dc_state_name(P->ysym[i]->data.symbol.name)
            || symtab_get_def(P->ysym[i]->data.symbol.name)->own_values) return;

    size_t d0 = P->d;
    struct NdDiscont* D = calloc(1, sizeof *D);
    D->d0 = d0;
    DcCtx C = { P, D, false, false };
    Expr** nf = malloc(sizeof(Expr*) * d0);
    for (size_t i = 0; i < d0; i++) nf[i] = eval_and_free(dc_walk(&C, P->f[i]));
    size_t n = D->n;
    if (n == 0) {
        for (size_t i = 0; i < d0; i++) expr_free(nf[i]);
        free(nf);
        nd_discont_free(D);
        return;
    }
    /* the right-hand side's own pass, with the live choices (it meets the
     * same switches) */
    Expr** nfl = NULL;
    if (C.unsafe) {
        C.live = true;
        nfl = malloc(sizeof(Expr*) * d0);
        for (size_t i = 0; i < d0; i++) nfl[i] = eval_and_free(dc_walk(&C, P->f[i]));
    }

    /* 2. dg/dt on each side; a jump of it across the surface means sliding
     *    can occur there */
    size_t nslide = 0;
    Expr** Glo = calloc(n, sizeof(Expr*));
    Expr** Ghi = calloc(n, sizeof(Expr*));
    for (size_t k = 0; k < n; k++) {
        DcSwitch* s = &D->sw[k];
        s->G = dc_gdot(P, nf, d0, s->g);
        if (!s->G || !s->disc || !dc_depends(s->g, NULL)) continue;
        if (!s->nonaff && !dc_affine(nf, d0, s->sym)) s->nonaff = true;
        Expr* lo = s->kind == DC_TWO ? dc_int_e(0) : eval_and_free(dc_add(expr_copy(s->sym), dc_int_e(-1)));
        Expr* hi = s->kind == DC_TWO ? dc_int_e(1) : expr_copy(s->sym);
        Glo[k] = dc_at(s->G, s->sym, lo);
        Ghi[k] = dc_at(s->G, s->sym, hi);
        expr_free(lo); expr_free(hi);
        Expr* jump = eval_and_free(dc_sub(expr_copy(Glo[k]), expr_copy(Ghi[k])));
        bool flat = !jump || dc_is_zero(jump);
        expr_free(jump);
        if (flat) { expr_free(Glo[k]); expr_free(Ghi[k]); Glo[k] = Ghi[k] = NULL; continue; }
        s->slide = true;
        nslide++;
    }

    /* 3. extend the reduced state: branch values, then sliding flags */
    size_t d = d0 + n + nslide;
    P->f = realloc(P->f, sizeof(Expr*) * d);
    P->ysym = realloc(P->ysym, sizeof(Expr*) * d);
    P->bind_y = realloc(P->bind_y, sizeof(NdBind) * d);
    P->Y0 = realloc(P->Y0, sizeof(double) * d);
    if (P->Y0_expr && P->y0_expr_n == d0) {
        P->Y0_expr = realloc(P->Y0_expr, sizeof(Expr*) * d);
        for (size_t i = d0; i < d; i++) P->Y0_expr[i] = NULL;
        P->y0_expr_n = d;
    }
    size_t mi = d0 + n;
    for (size_t k = 0; k < n; k++) {
        DcSwitch* s = &D->sw[k];
        if (s->slide) { s->im = mi++; s->msym = dc_state_sym(s->im); }
    }
    for (size_t i = d0; i < d; i++) {
        P->f[i] = dc_int_e(0);
        P->ysym[i] = dc_state_sym(i);
        nd_bind_snapshot(&P->bind_y[i], P->ysym[i]->data.symbol.name);
        P->Y0[i] = 0.0;
    }
    P->d = d;

    /* 4. the sliding value, and the right-hand side in sliding mode: an
     *    affine field takes the branch w -> w + m (sigma - w); any other is
     *    If[m > 1/2, f(lo) + (sigma - lo)(f(hi) - f(lo)), f(w)], the Filippov
     *    combination itself, whose branches are evaluated only on the surface */
    Expr** lits = malloc(sizeof(Expr*) * (nslide ? nslide : 1));
    Expr** subs = malloc(sizeof(Expr*) * (nslide ? nslide : 1));
    size_t nr = 0;
    for (size_t k = 0; k < n; k++) {
        DcSwitch* s = &D->sw[k];
        if (!s->slide) continue;
        /* lo + G(lo) (G(lo) - G(hi)) / ((G(lo) - G(hi))^2 + 1 - m) */
        Expr* jump = dc_sub(expr_copy(Glo[k]), expr_copy(Ghi[k]));
        Expr* den = dc_add(dc_add(nd_call2(SYM_Power, expr_copy(jump), dc_int_e(2)), dc_int_e(1)),
                           dc_neg(expr_copy(s->msym)));
        Expr* frac = dc_mul(dc_mul(expr_copy(Glo[k]), jump), nd_call2(SYM_Power, den, dc_int_e(-1)));
        Expr* lo = s->kind == DC_TWO ? dc_int_e(0) : dc_add(expr_copy(s->sym), dc_int_e(-1));
        s->sigma = eval_and_free(dc_add(lo, frac));
        if (s->nonaff) continue;
        lits[nr] = s->sym;
        subs[nr] = eval_and_free(dc_add(expr_copy(s->sym),
                       dc_mul(expr_copy(s->msym), dc_sub(expr_copy(s->sigma), expr_copy(s->sym)))));
        nr++;
    }
    for (size_t i = 0; i < d0; i++) {
        expr_free(P->f[i]);
        Expr* fr = nfl ? nfl[i] : expr_copy(nf[i]);
        P->f[i] = nr ? nd_replace_all(fr, lits, subs, nr) : fr;
        if (nr) nf[i] = nd_replace_all(nf[i], lits, subs, nr);
    }
    free(nfl);
    for (size_t k = 0; k < n; k++) {
        DcSwitch* s = &D->sw[k];
        if (!s->slide || !s->nonaff) continue;
        Expr* lo = s->kind == DC_TWO ? dc_int_e(0) : eval_and_free(dc_add(expr_copy(s->sym), dc_int_e(-1)));
        Expr* hi = s->kind == DC_TWO ? dc_int_e(1) : expr_copy(s->sym);
        for (size_t i = 0; i < d0; i++) {
            if (!dc_mentions(nf[i], s->sym->data.symbol.name)) continue;
            Expr* f0 = dc_at(nf[i], s->sym, lo);
            Expr* f1 = dc_at(nf[i], s->sym, hi);
            Expr* bl = dc_add(expr_copy(f0), dc_mul(dc_sub(expr_copy(s->sigma), expr_copy(lo)), dc_sub(f1, f0)));
            Expr* args[3] = { nd_call2(SYM_Greater, expr_copy(s->msym), make_rational(1, 2)), bl, P->f[i] };
            P->f[i] = eval_and_free(expr_new_function(expr_new_symbol(SYM_If), args, 3));
        }
        expr_free(lo); expr_free(hi);
    }
    for (size_t i = 0; i < d0; i++) expr_free(nf[i]);
    free(nf);
    for (size_t k = 0; k < n; k++) {
        DcSwitch* s = &D->sw[k];
        s->geff = nr ? nd_replace_all(expr_copy(s->g), lits, subs, nr) : expr_copy(s->g);
    }

    /* 5. one event per surface: a function that is positive while the branch
     *    agrees with the state and changes sign when it no longer does */
    for (size_t k = 0; k < n; k++) {
        DcSwitch* s = &D->sw[k];
        Expr* cross;
        if (s->kind == DC_TWO)   /* g (2 w - 1) */
            cross = dc_mul(expr_copy(s->geff), dc_add(dc_int_e(-1), dc_mul(dc_int_e(2), expr_copy(s->sym))));
        else {                   /* (g - s - a)(s + a + 1 - g) */
            Expr* sa = dc_add(expr_copy(s->sym), expr_new_real(s->a));
            Expr* lo = dc_sub(expr_copy(s->geff), expr_copy(sa));
            Expr* hi = dc_sub(dc_add(sa, dc_int_e(1)), expr_copy(s->geff));
            cross = dc_mul(lo, hi);
        }
        Expr* E = cross;
        if (s->slide) {          /* sigma stays between the branch values */
            Expr* sl;
            if (s->kind == DC_TWO) sl = dc_mul(expr_copy(s->sigma), dc_omx(expr_copy(s->sigma)));
            else sl = dc_mul(dc_add(dc_sub(expr_copy(s->sigma), expr_copy(s->sym)), dc_int_e(1)),
                             dc_sub(expr_copy(s->sym), expr_copy(s->sigma)));
            if (s->nonaff) {
                Expr* args[3] = { nd_call2(SYM_Greater, expr_copy(s->msym), make_rational(1, 2)), sl, cross };
                E = expr_new_function(expr_new_symbol(SYM_If), args, 3);
            } else
                E = dc_add(dc_mul(dc_omx(expr_copy(s->msym)), cross), dc_mul(expr_copy(s->msym), sl));
        }
        nd_events_add_switch(P, eval_and_free(E), k);
    }
    for (size_t r = 0; r < nr; r++) expr_free(subs[r]);
    free(lits); free(subs);
    for (size_t k = 0; k < n; k++) { expr_free(Glo[k]); expr_free(Ghi[k]); }
    free(Glo); free(Ghi);

    /* 6. the branches at the initial point, inner switches first */
    double dir = P->tmax > P->t0 ? 1.0 : -1.0;
    for (size_t k = 0; k < n; k++) {
        DcSwitch* s = &D->sw[k];
        double gv;
        if (!dc_eval(P, s->geff, P->t0, P->Y0, false, &gv)) gv = 0.0;
        if (s->kind == DC_TWO) {
            if (gv > 0.0) P->Y0[s->is] = 1.0;
            else if (gv < 0.0) P->Y0[s->is] = 0.0;
            else dc_surface(P, s, P->t0, P->Y0, 0.0, 1.0, 0, dir, false);
        } else {
            double x = gv - s->a, K = floor(x);
            if (x == K) dc_surface(P, s, P->t0, P->Y0, K - 1.0, K, 0, dir, false);
            else P->Y0[s->is] = K;
        }
    }
    if (P->Y0_expr && P->y0_expr_n == d)
        for (size_t i = d0; i < d; i++) P->Y0_expr[i] = expr_new_integer((int64_t)P->Y0[i]);
    nd_events_set_discont(P, D);
    g_nd_discont_stats.switches = (int64_t)n;
}

/* ------------------------------------------------------------------ *
 *  NDSolve`DiscontinuityStatistics[]                                  *
 * ------------------------------------------------------------------ */
static Expr* dc_rule(const char* k, int64_t v) {
    return nd_call2(SYM_Rule, expr_new_string(k), expr_new_integer(v));
}

static Expr* builtin_nd_discont_stats(Expr* res) {
    if (res->type != EXPR_FUNCTION || res->data.function.arg_count != 0) return NULL;
    Expr* r[4] = { dc_rule("Switches", g_nd_discont_stats.switches),
                   dc_rule("Crossings", g_nd_discont_stats.crossings),
                   dc_rule("SlidingModes", g_nd_discont_stats.slides),
                   dc_rule("Reconciliations", g_nd_discont_stats.reconciles) };
    Expr* l = expr_new_function(expr_new_symbol(SYM_List), r, 4);
    return eval_and_free(nd_call1(SYM_Association, l));
}

void nd_discont_init(void) {
    symtab_add_builtin("NDSolve`DiscontinuityStatistics", builtin_nd_discont_stats);
    symtab_get_def("NDSolve`DiscontinuityStatistics")->attributes |= ATTR_PROTECTED;
    symtab_set_docstring("NDSolve`DiscontinuityStatistics",
        "NDSolve`DiscontinuityStatistics[] gives an Association of the last machine- or\n"
        "\tarbitrary-precision NDSolve initial-value solve's discontinuity processing:\n"
        "\t\"Switches\" (switching surfaces found in the right-hand side: Sign, UnitStep,\n"
        "\tIf, Piecewise, Abs, Max, Floor, ...), \"Crossings\" (branch changes located as\n"
        "\tevents), \"SlidingModes\" (sliding motions entered on a surface) and\n"
        "\t\"Reconciliations\" (branches corrected after another event or a state reset).");
}
