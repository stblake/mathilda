/*
 * reduce_cxmixed.c
 *
 * Reduce with complex variables constrained through non-holomorphic or
 * real-asserting quantities.  See reduce_cxmixed.h.
 *
 * Reduce's default domain reads as real only the quantities that appear
 * ALGEBRAICALLY in an ordering inequality.  A variable that occurs inside
 * Re, Im, Abs, Arg or Conjugate, or inside a non-algebraic term of an
 * inequality (Exp[x/2] > 0 asserts Exp[x/2] real, not x), stays complex.  The
 * general engines cannot represent that: they either read the variable as
 * real (Reduce[Abs[x] == 1 && Re[x] == 0, x] was False, Reduce[Exp[x] == 1
 * && Exp[x/2] > 0, x] was x == 0) or declined.  This file decides such a
 * statement by one of three exact strategies:
 *
 *  1. Equations first.  The holomorphic equations are reduced alone over the
 *     Complexes: a union of cases x == v, some of them families in C[k]
 *     (C[k] in Integers), each with side conditions.  The other conditions
 *     are then read at each case.  An ordering relation between possibly
 *     non-real sides means "both sides real and ordered", so every relation is
 *     translated into real conditions (Im[l - r] == 0 && Re[l] op Re[r]) with
 *     C[k] and the real variables real.  A family's conditions are then a
 *     statement about integers: periodic terms in C[k] (Cos[Pi C[k]] from
 *     Exp[I Pi C[k]]) are removed by splitting C[k] into residue classes
 *     modulo their period, and what is left is reduced over the Integers --
 *     or, with real variables, over the Reals in (C[k], reals) and then
 *     intersected with the integers.  A finite set of integers is substituted
 *     back member by member; anything else stays as the condition on C[k].
 *     A variable the equations leave free is reduced, at each case, by a
 *     recursive Reduce of the conditions in it.
 *
 *  2. Realification.  x = a + I b with real a, b: every condition becomes a
 *     real statement in (a, b), reduced over the Reals, and read back with
 *     a -> Re[x], b -> Im[x] (a point a == p && b == q is x == p + I q).
 *     This decides dependent quantities: Abs[x] < 1 && Re[x] > 2 is False.
 *
 *  3. A single quantity.  A variable seen only through one quantity Re[f],
 *     Im[f], Abs[f] or Arg[f] of a polynomial f is that real quantity, with
 *     its range (Abs >= 0, -Pi < Arg <= Pi): Abs[x] == -1 is False and
 *     Abs[x] == 1 stays Abs[x] == 1 (the reading the reference gives a lone
 *     Abs, as for Abs[x] > 1).
 *
 * A top-level Or is reduced disjunct by disjunct; an equation inside an Or
 * conjunct is distributed first.  When no strategy decides the statement it
 * is left unevaluated.
 */
#include "reduce_cxmixed.h"

#include "eval.h"
#include "message.h"
#include "modular.h"         /* mth_scratch_symbol */
#include "sym_names.h"
#include "simp_internal.h"   /* is_real_constant_symbol */

#include <stdlib.h>
#include <string.h>

#define CXM_MAX_ATOMS     8
#define CXM_MAX_RESIDUES  64

/* ------------------------------------------------------------------ *
 *  Small helpers                                                      *
 * ------------------------------------------------------------------ */

static bool is_head(const Expr* e, const char* name) {
    return e && e->type == EXPR_FUNCTION
        && e->data.function.head->type == EXPR_SYMBOL
        && e->data.function.head->data.symbol.name == name;
}

static bool is_sym(const Expr* e, const char* name) {
    return e && e->type == EXPR_SYMBOL && e->data.symbol.name == name;
}

static Expr* mk1(const char* h, Expr* a) {
    return expr_new_function(expr_new_symbol(h), (Expr*[]){ a }, 1);
}
static Expr* mk2(const char* h, Expr* a, Expr* b) {
    return expr_new_function(expr_new_symbol(h), (Expr*[]){ a, b }, 2);
}
static Expr* mk3(const char* h, Expr* a, Expr* b, Expr* c) {
    return expr_new_function(expr_new_symbol(h), (Expr*[]){ a, b, c }, 3);
}
static Expr* ev(Expr* e) { return eval_and_free(e); }

/* A List of copies of v[0..n). */
static Expr* list_of(Expr* const* v, int n) {
    Expr* l = expr_new_function(expr_new_symbol(SYM_List), NULL, (size_t)n);
    for (int i = 0; i < n; i++) l->data.function.args[i] = expr_copy(v[i]);
    return l;
}

/* An (unevaluated) And of the owned a[0..n): True, the element, or And. */
static Expr* and_of(Expr** a, size_t n) {
    if (n == 0) return expr_new_symbol(SYM_True);
    if (n == 1) return a[0];
    return expr_new_function(expr_new_symbol(SYM_And), a, n);
}

static bool mentions(const Expr* e, const Expr* s) {
    if (e->type == EXPR_SYMBOL) return e->data.symbol.name == s->data.symbol.name;
    if (e->type != EXPR_FUNCTION) return false;
    if (mentions(e->data.function.head, s)) return true;
    for (size_t i = 0; i < e->data.function.arg_count; i++)
        if (mentions(e->data.function.args[i], s)) return true;
    return false;
}

static bool mentions_any(const Expr* e, Expr* const* s, int n) {
    for (int i = 0; i < n; i++) if (mentions(e, s[i])) return true;
    return false;
}

static bool in_set(const Expr* s, Expr* const* set, int n) {
    for (int i = 0; i < n; i++)
        if (set[i]->data.symbol.name == s->data.symbol.name) return true;
    return false;
}

static bool unwinding(const Expr* r) { return r && eval_is_inflight_unwind(r); }
/* An answer that cannot be used: absent, or left unevaluated. */
static bool unanswered(const Expr* r) { return !r || is_head(r, SYM_Reduce); }

static bool is_bool_head(const Expr* e) {
    return is_head(e, SYM_And) || is_head(e, SYM_Or) || is_head(e, SYM_Not) ||
           is_head(e, SYM_Implies) || is_head(e, SYM_Xor) || is_head(e, SYM_Equivalent) ||
           is_head(e, SYM_Nand) || is_head(e, SYM_Nor);
}

static bool is_ineq(const Expr* e) {
    return is_head(e, SYM_Less) || is_head(e, SYM_LessEqual) || is_head(e, SYM_Greater) ||
           is_head(e, SYM_GreaterEqual) || is_head(e, SYM_Inequality);
}

static bool is_eqlike(const Expr* e) { return is_head(e, SYM_Equal) || is_head(e, SYM_Unequal); }

/* Re, Im, Abs, Arg, Conjugate of one argument: not holomorphic. */
static bool is_nonholo(const Expr* e) {
    return (is_head(e, SYM_Re) || is_head(e, SYM_Im) || is_head(e, SYM_Abs) ||
            is_head(e, SYM_Arg) || is_head(e, SYM_Conjugate)) && e->data.function.arg_count == 1;
}

static size_t leafcount(const Expr* e) {
    if (e->type != EXPR_FUNCTION) return 1;
    size_t n = leafcount(e->data.function.head);
    for (size_t i = 0; i < e->data.function.arg_count; i++) n += leafcount(e->data.function.args[i]);
    return n;
}

/* Structural replacement of the subtrees from[i] (symbols, or C[k]) by
 * to[i], without evaluation. */
static Expr* subst_ne(const Expr* e, Expr* const* from, Expr* const* to, int n) {
    for (int i = 0; i < n; i++)
        if (expr_eq((Expr*)e, from[i])) return expr_copy(to[i]);
    if (e->type != EXPR_FUNCTION) return expr_copy((Expr*)e);
    size_t na = e->data.function.arg_count;
    Expr* r = expr_new_function(subst_ne(e->data.function.head, from, to, n), NULL, na);
    for (size_t i = 0; i < na; i++) r->data.function.args[i] = subst_ne(e->data.function.args[i], from, to, n);
    return r;
}

/* Evaluated ReplaceAll of e by the rules (owned List). */
static Expr* replace_all(const Expr* e, Expr* rules) {
    return ev(mk2(SYM_ReplaceAll, expr_copy((Expr*)e), rules));
}

static Expr* rule(const Expr* a, const Expr* b) {
    return mk2(SYM_Rule, expr_copy((Expr*)a), expr_copy((Expr*)b));
}

/* Reduce[stmt, vars, dom?] evaluated, messages held back. */
static Expr* sub_reduce(Expr* stmt, Expr* vars, const char* dom) {
    Expr* call = dom ? mk3(SYM_Reduce, stmt, vars, expr_new_symbol(dom))
                     : mk2(SYM_Reduce, stmt, vars);
    mth_msg_suppress_push();
    Expr* r = ev(call);
    mth_msg_suppress_pop();
    return r;
}

/* The atoms of a Boolean statement (borrowed pointers, appended). */
static void collect_atoms(const Expr* e, const Expr*** out, int* n, int* cap) {
    if (is_bool_head(e)) {
        for (size_t i = 0; i < e->data.function.arg_count; i++)
            collect_atoms(e->data.function.args[i], out, n, cap);
        return;
    }
    if (*n == *cap) { *cap = *cap ? 2 * *cap : 16; *out = realloc(*out, (size_t)*cap * sizeof(Expr*)); }
    (*out)[(*n)++] = e;
}

/* ------------------------------------------------------------------ *
 *  Occurrence analysis                                                *
 * ------------------------------------------------------------------ */

enum { K_INEQ, K_EQ, K_OTHER };

typedef struct {
    bool N;        /* inside Re/Im/Abs/Arg/Conjugate */
    bool H;        /* holomorphically, outside every inequality */
    bool T;        /* non-algebraically in an inequality, outside N */
    bool A;        /* algebraically in an inequality: a real quantity */
    bool Neq;      /* an N quantity inside an Equal/Unequal */
    const Expr* atoms[CXM_MAX_ATOMS];   /* the distinct outermost N quantities */
    int natoms;    /* CXM_MAX_ATOMS + 1 when more */
} Occ;

static void occ_walk(const Expr* e, const Expr* v, Occ* o, int kind, bool inN, bool alg) {
    if (e->type == EXPR_SYMBOL) {
        if (e->data.symbol.name != v->data.symbol.name) return;
        if (inN) o->N = true;
        else if (kind == K_INEQ) { if (alg) o->A = true; else o->T = true; }
        else o->H = true;
        return;
    }
    if (e->type != EXPR_FUNCTION) return;
    if (!inN && is_nonholo(e) && mentions(e, v)) {
        bool dup = false;
        for (int i = 0; i < o->natoms && i < CXM_MAX_ATOMS; i++) if (expr_eq(o->atoms[i], (Expr*)e)) dup = true;
        if (!dup) {
            if (o->natoms < CXM_MAX_ATOMS) o->atoms[o->natoms] = e;
            if (o->natoms <= CXM_MAX_ATOMS) o->natoms++;
        }
        if (kind == K_EQ) o->Neq = true;
        occ_walk(e->data.function.args[0], v, o, kind, true, false);
        return;
    }
    bool pt = is_head(e, SYM_Plus) || is_head(e, SYM_Times);
    bool pw = is_head(e, SYM_Power) && e->data.function.arg_count == 2;
    for (size_t i = 0; i < e->data.function.arg_count; i++) {
        bool a = alg && (pt || (pw && i == 0 && (e->data.function.args[1]->type == EXPR_INTEGER ||
                                                  is_head(e->data.function.args[1], SYM_Rational))));
        occ_walk(e->data.function.args[i], v, o, kind, inN, a);
    }
}

static void occ_atom(const Expr* atom, const Expr* v, Occ* o) {
    int kind = is_ineq(atom) ? K_INEQ : is_eqlike(atom) ? K_EQ : K_OTHER;
    if (atom->type != EXPR_FUNCTION) { occ_walk(atom, v, o, kind, false, false); return; }
    bool chain = is_head(atom, SYM_Inequality);
    for (size_t i = 0; i < atom->data.function.arg_count; i++) {
        if (chain && (i % 2) == 1) continue;
        occ_walk(atom->data.function.args[i], v, o, kind, false, kind == K_INEQ);
    }
}

static Occ occ_of(const Expr* stmt, const Expr* v) {
    Occ o;
    memset(&o, 0, sizeof o);
    const Expr** at = NULL; int n = 0, cap = 0;
    collect_atoms(stmt, &at, &n, &cap);
    for (int i = 0; i < n; i++) occ_atom(at[i], v, &o);
    free(at);
    return o;
}

/* The free symbols of e among its arguments (heads skipped), appended. */
static void free_syms(const Expr* e, Expr*** out, int* n, int* cap) {
    if (e->type == EXPR_SYMBOL) {
        const char* nm = e->data.symbol.name;
        if (nm == SYM_I || nm == SYM_True || nm == SYM_False || is_real_constant_symbol(nm)) return;
        for (int i = 0; i < *n; i++) if ((*out)[i]->data.symbol.name == nm) return;
        Expr* q = ev(mk1(SYM_NumericQ, expr_copy((Expr*)e)));
        bool num = is_sym(q, SYM_True);
        expr_free(q);
        if (num) return;
        if (*n == *cap) { *cap = *cap ? 2 * *cap : 8; *out = realloc(*out, (size_t)*cap * sizeof(Expr*)); }
        (*out)[(*n)++] = expr_copy((Expr*)e);
        return;
    }
    if (e->type != EXPR_FUNCTION) return;
    bool chain = is_head(e, SYM_Inequality);
    for (size_t i = 0; i < e->data.function.arg_count; i++)
        if (!(chain && (i % 2) == 1)) free_syms(e->data.function.args[i], out, n, cap);
}

static void free_list(Expr** v, int n) {
    for (int i = 0; i < n; i++) expr_free(v[i]);
    free(v);
}

/* ------------------------------------------------------------------ *
 *  Translation of relations into real conditions                      *
 * ------------------------------------------------------------------ */

typedef struct {
    Expr** cplx; int ncplx;      /* symbols to read as complex */
} Ctx;

/* Copy of e with each outermost Re/Im/Abs/Arg/Conjugate replaced by a fresh
 * real symbol (sym[], val[] appended: val = its ComplexExpand). */
static Expr* standins(const Expr* e, const Ctx* c, Expr*** sym, Expr*** val, int* n, int* cap) {
    if (e->type != EXPR_FUNCTION) return expr_copy((Expr*)e);
    if (is_nonholo(e) && !is_head(e, SYM_Conjugate)) {
        if (*n == *cap) {
            *cap = *cap ? 2 * *cap : 4;
            *sym = realloc(*sym, (size_t)*cap * sizeof(Expr*));
            *val = realloc(*val, (size_t)*cap * sizeof(Expr*));
        }
        Expr* cl = list_of(c->cplx, c->ncplx);
        Expr* v;
        if (is_head(e, SYM_Arg)) {
            /* Arg[u] = ArcTan[Re[u], Im[u]] (ComplexExpand keeps Arg) */
            Expr* u = e->data.function.args[0];
            Expr* cl2 = list_of(c->cplx, c->ncplx);
            v = ev(mk2(SYM_ArcTan, ev(mk2(SYM_ComplexExpand, mk1(SYM_Re, expr_copy(u)), cl)),
                                   ev(mk2(SYM_ComplexExpand, mk1(SYM_Im, expr_copy(u)), cl2))));
        } else {
            v = ev(mk2(SYM_ComplexExpand, expr_copy((Expr*)e), cl));
        }
        (*sym)[*n] = mth_scratch_symbol("Reduce$q");
        (*val)[*n] = v;
        return expr_copy((*sym)[(*n)++]);
    }
    size_t na = e->data.function.arg_count;
    Expr* r = expr_new_function(expr_copy(e->data.function.head), NULL, na);
    for (size_t i = 0; i < na; i++) r->data.function.args[i] = standins(e->data.function.args[i], c, sym, val, n, cap);
    return r;
}

/* ComplexExpand[part[e]] for part Re or Im. */
static Expr* cpart(const char* part, const Expr* e, const Ctx* c) {
    return ev(mk2(SYM_ComplexExpand, mk1(part, expr_copy((Expr*)e)), list_of(c->cplx, c->ncplx)));
}

/* The real meaning of the binary relation h[l, r] (owned, evaluated). */
static Expr* tr_binary(const char* h, const Expr* l, const Expr* r, const Ctx* c) {
    Expr** sym = NULL; Expr** val = NULL; int n = 0, cap = 0;
    Expr* l2 = standins(l, c, &sym, &val, &n, &cap);
    Expr* r2 = standins(r, c, &sym, &val, &n, &cap);
    Expr* lre = cpart(SYM_Re, l2, c);
    Expr* rre = cpart(SYM_Re, r2, c);
    Expr* lim = cpart(SYM_Im, l2, c);
    Expr* rim = cpart(SYM_Im, r2, c);
    expr_free(l2); expr_free(r2);
    Expr* out;
    if (h == SYM_Equal)
        out = mk2(SYM_And, mk2(SYM_Equal, lre, rre), mk2(SYM_Equal, lim, rim));
    else if (h == SYM_Unequal)
        out = mk2(SYM_Or, mk2(SYM_Unequal, lre, rre), mk2(SYM_Unequal, lim, rim));
    else {
        Expr* d = ev(mk2(SYM_Plus, lim, mk2(SYM_Times, expr_new_integer(-1), rim)));
        Expr* rel = mk2(h, lre, rre);
        if (d->type == EXPR_INTEGER && d->data.integer == 0) { expr_free(d); out = rel; }
        else out = mk2(SYM_And, mk2(SYM_Equal, d, expr_new_integer(0)), rel);
    }
    if (n > 0) {
        Expr* rl = expr_new_function(expr_new_symbol(SYM_List), NULL, (size_t)n);
        for (int i = 0; i < n; i++) rl->data.function.args[i] = mk2(SYM_Rule, sym[i], val[i]);
        out = ev(mk2(SYM_ReplaceAll, out, rl));
    } else out = ev(out);
    free(sym); free(val);
    return out;
}

/* The real meaning of a Boolean combination of relations (owned, evaluated).
 * Chains are split into their binary links. */
static Expr* translate(const Expr* e, const Ctx* c) {
    if (is_bool_head(e)) {
        size_t na = e->data.function.arg_count;
        Expr* r = expr_new_function(expr_copy(e->data.function.head), NULL, na);
        for (size_t i = 0; i < na; i++) r->data.function.args[i] = translate(e->data.function.args[i], c);
        return ev(r);
    }
    if (is_head(e, SYM_Inequality) && e->data.function.arg_count % 2 == 1) {
        size_t na = e->data.function.arg_count, np = na / 2;
        Expr** parts = malloc((np ? np : 1) * sizeof(Expr*));
        for (size_t i = 0; i < np; i++) {
            const Expr* op = e->data.function.args[2 * i + 1];
            parts[i] = tr_binary(op->type == EXPR_SYMBOL ? op->data.symbol.name : SYM_Less,
                                 e->data.function.args[2 * i], e->data.function.args[2 * i + 2], c);
        }
        Expr* r = ev(and_of(parts, np));
        free(parts);
        return r;
    }
    if ((is_ineq(e) || is_eqlike(e)) && e->data.function.arg_count >= 2) {
        const char* h = e->data.function.head->data.symbol.name;
        size_t na = e->data.function.arg_count;
        Expr** parts = malloc((na - 1) * sizeof(Expr*));
        for (size_t i = 0; i + 1 < na; i++)
            parts[i] = tr_binary(h, e->data.function.args[i], e->data.function.args[i + 1], c);
        Expr* r = ev(and_of(parts, na - 1));
        free(parts);
        return r;
    }
    return ev(expr_copy((Expr*)e));
}

/* ------------------------------------------------------------------ *
 *  Integer parameters: periodic residues and integer sets             *
 * ------------------------------------------------------------------ */

static bool is_trig(const Expr* e, int* base) {
    if (!e || e->type != EXPR_FUNCTION || e->data.function.arg_count != 1) return false;
    if (is_head(e, SYM_Sin) || is_head(e, SYM_Cos) || is_head(e, SYM_Sec) || is_head(e, SYM_Csc)) { *base = 2; return true; }
    if (is_head(e, SYM_Tan) || is_head(e, SYM_Cot)) { *base = 1; return true; }
    return false;
}

static int64_t gcd64(int64_t a, int64_t b) { if (a < 0) a = -a; if (b < 0) b = -b; while (b) { int64_t t = a % b; a = b; b = t; } return a; }

/* The integer period in k of the trig atom t (1 when t does not depend on k
 * periodically: then 0 is returned for "not periodic in k"). */
static int64_t trig_period(const Expr* t, const Expr* k) {
    int base;
    if (!is_trig(t, &base) || !mentions(t, k)) return 1;
    Expr* arg = t->data.function.args[0];
    Expr* c = ev(mk2(SYM_D, expr_copy(arg), expr_copy((Expr*)k)));
    Expr* q = ev(mk2(SYM_Times, c, mk2(SYM_Power, mk2(SYM_Times, expr_new_integer(base), expr_new_symbol(SYM_Pi)),
                                                    expr_new_integer(-1))));
    int64_t p = 0;
    if (q->type == EXPR_INTEGER && q->data.integer != 0) p = 1;
    else if (is_head(q, SYM_Rational) && q->data.function.args[1]->type == EXPR_INTEGER)
        p = q->data.function.args[1]->data.integer;
    expr_free(q);
    return p;     /* 0: depends on k, not with a rational period */
}

static void collect_trig(const Expr* e, const Expr* k, const Expr*** out, int* n, int* cap) {
    int base;
    if (is_trig(e, &base) && mentions(e, k)) {
        for (int i = 0; i < *n; i++) if (expr_eq((*out)[i], (Expr*)e)) return;
        if (*n == *cap) { *cap = *cap ? 2 * *cap : 8; *out = realloc(*out, (size_t)*cap * sizeof(Expr*)); }
        (*out)[(*n)++] = e;
        return;
    }
    if (e->type != EXPR_FUNCTION) return;
    for (size_t i = 0; i < e->data.function.arg_count; i++) collect_trig(e->data.function.args[i], k, out, n, cap);
}

/* The integer points of a Reduce[..., ms, Integers] alternative, as rules
 * ms[i] -> n (owned List), or NULL when it does not pin every m. */
static Expr* pinned_point(const Expr* alt, Expr* const* ms, int nm, Expr* const* to) {
    Expr* const* at = is_head(alt, SYM_And) ? alt->data.function.args : (Expr* const*)&alt;
    size_t na = is_head(alt, SYM_And) ? alt->data.function.arg_count : 1;
    if ((int)na != nm || nm > 8) return NULL;
    const Expr* val[8] = { NULL };
    for (size_t t = 0; t < na; t++)
        for (int i = 0; i < nm; i++)
            if (is_head(at[t], SYM_Equal) && at[t]->data.function.arg_count == 2 &&
                expr_eq(at[t]->data.function.args[0], ms[i]) &&
                expr_is_integer_like(at[t]->data.function.args[1]) && !val[i])
                val[i] = at[t]->data.function.args[1];
    for (int i = 0; i < nm; i++) if (!val[i]) return NULL;
    Expr* rl = expr_new_function(expr_new_symbol(SYM_List), NULL, (size_t)nm);
    for (int i = 0; i < nm; i++) rl->data.function.args[i] = rule(to[i], val[i]);
    return rl;
}

/* The pieces of one case with integer parameters: `cond` (owned) is the
 * real condition in the scratch reals ms[] (standing for the integers ks[])
 * and the real vars rv[]; `kase` (borrowed) the rest of the case (x == v(ks),
 * side conditions) in ks[].  Appends owned pieces; false to decline. */
static bool family_pieces(Expr* cond, const Expr* kase, Expr* const* ks, Expr* const* ms, int nk,
                          Expr* const* rv, int nrv, Expr*** out, size_t* nout, size_t* cap) {
    #define PUSH(p) do { if (*nout == *cap) { *cap = *cap ? 2 * *cap : 8; \
        *out = realloc(*out, *cap * sizeof(Expr*)); } (*out)[(*nout)++] = (p); } while (0)
    Expr* back = expr_new_function(expr_new_symbol(SYM_List), NULL, (size_t)nk);   /* ms -> ks */
    for (int i = 0; i < nk; i++) back->data.function.args[i] = rule(ms[i], ks[i]);
    Expr* elems = expr_new_function(expr_new_symbol(SYM_And), NULL, (size_t)nk);
    for (int i = 0; i < nk; i++)
        elems->data.function.args[i] = mk2(SYM_Element, expr_copy(ks[i]), expr_new_symbol(SYM_Integers));
    bool ok = true;

    /* the integer set: alternatives, each pinned or kept as a condition */
    Expr* pts = NULL;
    if (nrv == 0) {
        pts = sub_reduce(expr_copy(cond), list_of(ms, nk), SYM_Integers);
        if (unanswered(pts) && !unwinding(pts)) {
            expr_free(pts);
            pts = sub_reduce(expr_copy(cond), list_of(ms, nk), SYM_Reals);
            if (unanswered(pts) && !unwinding(pts)) { expr_free(pts); pts = expr_copy(cond); }
        }
    } else if (nk == 1) {
        Expr** all = malloc((size_t)(1 + nrv) * sizeof(Expr*));
        all[0] = ms[0];
        for (int i = 0; i < nrv; i++) all[1 + i] = rv[i];
        pts = sub_reduce(expr_copy(cond), list_of(all, 1 + nrv), SYM_Reals);
        free(all);
        if (unanswered(pts) && !unwinding(pts)) { expr_free(pts); pts = NULL; ok = false; }
    } else {
        ok = false;
    }
    if (ok && unwinding(pts)) { PUSH(pts); pts = NULL; ok = false; }
    if (ok && !is_sym(pts, SYM_False)) {
        Expr* const* alts = is_head(pts, SYM_Or) ? pts->data.function.args : (Expr* const*)&pts;
        size_t nalt = is_head(pts, SYM_Or) ? pts->data.function.arg_count : 1;
        for (size_t q = 0; q < nalt && ok; q++) {
            const Expr* alt = alts[q];
            if (nrv > 0) {
                /* split the k-part off and intersect it with the integers */
                Expr* const* at = is_head(alt, SYM_And) ? alt->data.function.args : (Expr* const*)&alt;
                size_t na = is_head(alt, SYM_And) ? alt->data.function.arg_count : 1;
                Expr** kp = malloc((na ? na : 1) * sizeof(Expr*));
                Expr** rp = malloc((na ? na : 1) * sizeof(Expr*));
                size_t nkp = 0, nrp = 0;
                for (size_t t = 0; t < na; t++) {
                    if (mentions_any(at[t], rv, nrv)) rp[nrp++] = expr_copy(at[t]);
                    else kp[nkp++] = expr_copy(at[t]);
                }
                Expr* kpart = ev(and_of(kp, nkp));
                Expr* rpart = ev(and_of(rp, nrp));
                free(kp); free(rp);
                Expr* kint = is_sym(kpart, SYM_True) ? NULL
                           : sub_reduce(expr_copy(kpart), list_of(ms, 1), SYM_Integers);
                if (kint && unwinding(kint)) { PUSH(kint); expr_free(kpart); expr_free(rpart); ok = false; break; }
                if (kint && unanswered(kint)) { expr_free(kint); kint = expr_copy(kpart); }
                expr_free(kpart);
                if (kint && is_sym(kint, SYM_False)) { expr_free(kint); expr_free(rpart); continue; }
                Expr* const* ka = (kint && is_head(kint, SYM_Or)) ? kint->data.function.args : (Expr* const*)&kint;
                size_t nka = (kint && is_head(kint, SYM_Or)) ? kint->data.function.arg_count : 1;
                bool all_pinned = kint != NULL;
                for (size_t t = 0; t < nka && all_pinned; t++) {
                    Expr* pr = pinned_point(ka[t], ms, 1, ms);
                    if (!pr) all_pinned = false; else expr_free(pr);
                }
                if (all_pinned) {
                    for (size_t t = 0; t < nka; t++) {
                        Expr* toks = pinned_point(ka[t], ms, 1, ks);
                        Expr* toms = pinned_point(ka[t], ms, 1, ms);
                        Expr* r1 = replace_all(rpart, toms);
                        Expr* r2 = replace_all(kase, toks);
                        PUSH(ev(mk2(SYM_And, r1, r2)));
                    }
                } else {
                    Expr* kc = kint ? replace_all(kint, expr_copy(back)) : expr_new_symbol(SYM_True);
                    Expr* rc = replace_all(rpart, expr_copy(back));
                    PUSH(ev(expr_new_function(expr_new_symbol(SYM_And),
                        (Expr*[]){ expr_copy(elems), kc, rc, expr_copy((Expr*)kase) }, 4)));
                }
                expr_free(kint);
                expr_free(rpart);
                continue;
            }
            Expr* toks = pinned_point(alt, ms, nk, ks);
            if (toks) {
                PUSH(replace_all(kase, toks));
            } else {
                Expr* kc = replace_all(alt, expr_copy(back));
                PUSH(ev(expr_new_function(expr_new_symbol(SYM_And),
                    (Expr*[]){ expr_copy(elems), kc, expr_copy((Expr*)kase) }, 3)));
            }
        }
    }
    expr_free(pts);
    expr_free(back);
    expr_free(elems);
    expr_free(cond);
    return ok;
    #undef PUSH
}

/* Split `cond` (owned) on the residues of the integers ms[] modulo the periods
 * of the trig terms in them, and hand each class to family_pieces with
 * ms[i] -> P_i m_i + r_i and ks[i] -> P_i ks[i] + r_i in the case. */
static bool family_split(Expr* cond, const Expr* kase, Expr* const* ks, Expr* const* ms, int nk,
                         Expr* const* rv, int nrv, Expr*** out, size_t* nout, size_t* cap) {
    int64_t P[8];
    if (nk > 8) { expr_free(cond); return false; }
    int64_t total = 1;
    for (int i = 0; i < nk; i++) {
        const Expr** tr = NULL; int nt = 0, tc = 0;
        collect_trig(cond, ms[i], &tr, &nt, &tc);
        int64_t p = 1;
        for (int t = 0; t < nt && p > 0; t++) {
            int64_t q = trig_period(tr[t], ms[i]);
            if (q <= 0) p = 0;
            else p = p / gcd64(p, q) * q;
        }
        free(tr);
        if (p <= 0 || p > CXM_MAX_RESIDUES) p = 1;   /* not periodic: no split */
        P[i] = p;
        total *= p;
    }
    if (total == 1 || total > CXM_MAX_RESIDUES)
        return family_pieces(cond, kase, ks, ms, nk, rv, nrv, out, nout, cap);
    bool ok = true;
    for (int64_t idx = 0; idx < total && ok; idx++) {
        int64_t rem = idx, r[8];
        for (int i = 0; i < nk; i++) { r[i] = rem % P[i]; rem /= P[i]; }
        /* trig atoms periodic in m_i take m_i -> r_i; then m_i -> P_i m_i + r_i */
        const Expr** tr = NULL; int nt = 0, tc = 0;
        for (int i = 0; i < nk; i++) collect_trig(cond, ms[i], &tr, &nt, &tc);
        Expr* trules = expr_new_function(expr_new_symbol(SYM_List), NULL, (size_t)nt);
        for (int t = 0; t < nt; t++) {
            Expr* a = expr_copy((Expr*)tr[t]);
            for (int i = 0; i < nk; i++)
                if (P[i] > 1)
                    a = ev(mk2(SYM_ReplaceAll, a, mk2(SYM_Rule, expr_copy(ms[i]), expr_new_integer(r[i]))));
            trules->data.function.args[t] = mk2(SYM_Rule, expr_copy((Expr*)tr[t]), a);
        }
        free(tr);
        Expr* c1 = replace_all(cond, trules);
        Expr* mrules = expr_new_function(expr_new_symbol(SYM_List), NULL, (size_t)nk);
        Expr* krules = expr_new_function(expr_new_symbol(SYM_List), NULL, (size_t)nk);
        for (int i = 0; i < nk; i++) {
            mrules->data.function.args[i] = mk2(SYM_Rule, expr_copy(ms[i]),
                mk2(SYM_Plus, mk2(SYM_Times, expr_new_integer(P[i]), expr_copy(ms[i])), expr_new_integer(r[i])));
            krules->data.function.args[i] = mk2(SYM_Rule, expr_copy(ks[i]),
                mk2(SYM_Plus, mk2(SYM_Times, expr_new_integer(P[i]), expr_copy(ks[i])), expr_new_integer(r[i])));
        }
        Expr* c2 = replace_all(c1, mrules);
        expr_free(c1);
        Expr* k2 = replace_all(kase, krules);
        ok = family_pieces(c2, k2, ks, ms, nk, rv, nrv, out, nout, cap);
        expr_free(k2);
    }
    expr_free(cond);
    return ok;
}

/* ------------------------------------------------------------------ *
 *  Strategy 1: equations first                                        *
 * ------------------------------------------------------------------ */

typedef struct {
    Expr** v; int nv;          /* all variables (owned copies) */
    Expr** cv; int ncv;        /* complex variables of the class */
    Expr** rv; int nrv;        /* real variables (algebraic in an inequality) */
    Expr** cplx; int ncplx;    /* complex parameters */
    bool dom_cx;
} Prob;

static Expr* strategy_equations(const Expr* stmt, const Prob* P, bool* declined) {
    *declined = true;
    Expr* const* cj = is_head(stmt, SYM_And) ? stmt->data.function.args : (Expr* const*)&stmt;
    size_t n = is_head(stmt, SYM_And) ? stmt->data.function.arg_count : 1;
    Expr** eqs = malloc(n * sizeof(Expr*));
    Expr** rels = malloc(n * sizeof(Expr*));
    size_t ne = 0, nr = 0;
    for (size_t i = 0; i < n; i++) {
        const Expr* c = cj[i];
        bool holo_eq = is_head(c, SYM_Equal) && mentions_any(c, P->cv, P->ncv);
        for (int j = 0; holo_eq && j < P->ncv; j++) { Occ o = occ_of(c, P->cv[j]); if (o.N) holo_eq = false; }
        if (holo_eq) eqs[ne++] = expr_copy((Expr*)c); else rels[nr++] = expr_copy((Expr*)c);
    }
    Expr* out = NULL;
    if (ne == 0 || nr == 0) {
        free_list(eqs, (int)ne); free_list(rels, (int)nr);
        return NULL;
    }
    Expr* estmt = ev(and_of(eqs, ne));
    free(eqs);
    Expr* rstmt = and_of(rels, nr);
    free(rels);
    Expr* re = sub_reduce(expr_copy(estmt), list_of(P->cv, P->ncv), P->dom_cx ? SYM_Complexes : NULL);
    expr_free(estmt);
    if (unwinding(re)) { *declined = false; expr_free(rstmt); return re; }
    if (unanswered(re) || is_sym(re, SYM_True)) { expr_free(re); expr_free(rstmt); return NULL; }
    if (is_sym(re, SYM_False)) { *declined = false; expr_free(rstmt); return re; }
    /* cases are read off a disjunction of conjunctions */
    if (is_head(re, SYM_And)) {
        bool inner_or = false;
        for (size_t i = 0; i < re->data.function.arg_count; i++)
            if (is_head(re->data.function.args[i], SYM_Or)) inner_or = true;
        if (inner_or) re = ev(mk1(SYM_LogicalExpand, re));
    }

    Expr* const* ds = is_head(re, SYM_Or) ? re->data.function.args : (Expr* const*)&re;
    size_t nd = is_head(re, SYM_Or) ? re->data.function.arg_count : 1;
    Expr** pieces = NULL; size_t np = 0, pcap = 0;
    bool ok = true;
    for (size_t i = 0; i < nd && ok; i++) {
        const Expr* d = ds[i];
        Expr* const* at = is_head(d, SYM_And) ? d->data.function.args : (Expr* const*)&d;
        size_t na = is_head(d, SYM_And) ? d->data.function.arg_count : 1;
        Expr** from = malloc((size_t)P->ncv * sizeof(Expr*));
        Expr** to = malloc((size_t)P->ncv * sizeof(Expr*));
        int nfix = 0;
        Expr** ks = malloc((na ? na : 1) * sizeof(Expr*));
        int nk = 0;
        Expr** kase = malloc((na ? na : 1) * sizeof(Expr*));      /* atoms but Element[C, Integers] */
        size_t nkase = 0;
        for (size_t t = 0; t < na; t++) {
            const Expr* a = at[t];
            if (is_head(a, SYM_Element) && a->data.function.arg_count == 2 &&
                is_head(a->data.function.args[0], SYM_C) && is_sym(a->data.function.args[1], SYM_Integers)) {
                ks[nk++] = a->data.function.args[0];
                continue;
            }
            kase[nkase++] = (Expr*)a;
            /* v == rhs fixes v when rhs mentions neither v nor a variable
             * already fixed, and no fixed value mentions v (the triangular
             * form Reduce gives: later variables in terms of free ones) */
            if (is_head(a, SYM_Equal) && a->data.function.arg_count == 2 &&
                a->data.function.args[0]->type == EXPR_SYMBOL &&
                in_set(a->data.function.args[0], P->cv, P->ncv) &&
                !in_set(a->data.function.args[0], from, nfix) &&
                !mentions(a->data.function.args[1], a->data.function.args[0]) &&
                !mentions_any(a->data.function.args[1], from, nfix)) {
                bool used = false;
                for (int j = 0; j < nfix && !used; j++) used = mentions(to[j], a->data.function.args[0]);
                if (!used) {
                    from[nfix] = a->data.function.args[0];
                    to[nfix++] = a->data.function.args[1];
                }
            }
        }
        Expr* kase_e = expr_new_function(expr_new_symbol(SYM_And), NULL, nkase);
        for (size_t t = 0; t < nkase; t++) kase_e->data.function.args[t] = expr_copy(kase[t]);
        free(kase);
        /* the case's other atoms (side conditions) join the conditions */
        Expr* others = expr_new_function(expr_new_symbol(SYM_And), NULL, 0);
        {
            size_t no = 0;
            Expr** oa = malloc((kase_e->data.function.arg_count + 1) * sizeof(Expr*));
            for (size_t t = 0; t < kase_e->data.function.arg_count; t++) {
                const Expr* a = kase_e->data.function.args[t];
                bool fixeq = is_head(a, SYM_Equal) && a->data.function.arg_count == 2 &&
                             a->data.function.args[0]->type == EXPR_SYMBOL &&
                             in_set(a->data.function.args[0], from, nfix);
                if (!fixeq) oa[no++] = expr_copy((Expr*)a);
            }
            expr_free(others);
            others = and_of(oa, no);
            free(oa);
        }

        if (nfix < P->ncv) {
            /* a variable the equations leave free: the conditions in it,
             * reduced at this case by Reduce itself */
            if (nk > 0 || nfix == 0) ok = false;   /* nothing fixed: no progress */
            else {
                Expr** fv = malloc((size_t)(P->ncv + P->nrv) * sizeof(Expr*));
                int nf = 0;
                for (int j = 0; j < P->ncv; j++) if (!in_set(P->cv[j], from, nfix)) fv[nf++] = P->cv[j];
                for (int j = 0; j < P->nrv; j++) fv[nf++] = P->rv[j];
                Expr* rs = subst_ne(rstmt, from, to, nfix);
                Expr* r = sub_reduce(mk2(SYM_And, rs, expr_copy(others)), list_of(fv, nf),
                                     P->dom_cx ? SYM_Complexes : NULL);
                free(fv);
                if (unwinding(r)) { *declined = false; out = r; ok = false; }
                else if (unanswered(r)) { expr_free(r); ok = false; }
                else {
                    /* keep the equalities of the fixed variables */
                    Expr** fx = malloc((size_t)(nfix + 1) * sizeof(Expr*));
                    for (int j = 0; j < nfix; j++) fx[j] = mk2(SYM_Equal, expr_copy(from[j]), expr_copy(to[j]));
                    fx[nfix] = r;
                    if (np == pcap) { pcap = pcap ? 2 * pcap : 8; pieces = realloc(pieces, pcap * sizeof(Expr*)); }
                    pieces[np++] = ev(expr_new_function(expr_new_symbol(SYM_And), fx, (size_t)nfix + 1));
                    free(fx);
                }
            }
        } else {
            /* every complex variable fixed: the conditions at the case */
            Expr* rs = subst_ne(rstmt, from, to, nfix);
            Expr** ms = malloc((size_t)(nk ? nk : 1) * sizeof(Expr*));
            for (int t = 0; t < nk; t++) ms[t] = mth_scratch_symbol("Reduce$k");
            Expr* rsk = subst_ne(rs, ks, ms, nk);
            expr_free(rs);
            Expr* side = subst_ne(others, ks, ms, nk);
            /* a family's integers must be read as reals, so its conditions are
             * always translated; a finite value with complex parameters keeps
             * them as written (Im[Sqrt[a]] > 0, not its polar form) */
            bool cplx_free = nk > 0 || !mentions_any(rsk, P->cplx, P->ncplx);
            Ctx c = { P->cplx, P->ncplx };
            Expr* cond = cplx_free ? translate(rsk, &c) : ev(expr_copy(rsk));
            expr_free(rsk);
            if (nk == 0) {
                Expr* piece = NULL;
                Expr* r = ev(mk2(SYM_And, side, cond));
                if (P->nrv > 0 && !is_sym(r, SYM_False))
                    r = sub_reduce(r, list_of(P->rv, P->nrv), SYM_Reals);
                if (unwinding(r)) { *declined = false; out = r; ok = false; }
                else if (unanswered(r)) { expr_free(r); ok = false; }
                else if (is_sym(r, SYM_False)) expr_free(r);
                else {
                    /* the fixed variables' equalities, then the conditions */
                    Expr** fx = malloc((size_t)(nfix + 1) * sizeof(Expr*));
                    for (int j = 0; j < nfix; j++) fx[j] = mk2(SYM_Equal, expr_copy(from[j]), expr_copy(to[j]));
                    fx[nfix] = r;
                    piece = ev(expr_new_function(expr_new_symbol(SYM_And), fx, (size_t)nfix + 1));
                    free(fx);
                }
                if (piece) {
                    if (np == pcap) { pcap = pcap ? 2 * pcap : 8; pieces = realloc(pieces, pcap * sizeof(Expr*)); }
                    pieces[np++] = piece;
                }
            } else {
                expr_free(side);
                if (!family_split(cond, kase_e, ks, ms, nk, P->rv, P->nrv, &pieces, &np, &pcap)) ok = false;
                for (size_t t = 0; t < np; t++) if (unwinding(pieces[t])) { *declined = false; ok = false; }
            }
            for (int t = 0; t < nk; t++) expr_free(ms[t]);
            free(ms);
        }
        expr_free(kase_e);
        expr_free(others);
        free(from); free(to); free(ks);
    }
    expr_free(re);
    expr_free(rstmt);
    if (!ok) {
        for (size_t t = 0; t < np; t++) {
            if (!out && unwinding(pieces[t])) { out = pieces[t]; continue; }
            expr_free(pieces[t]);
        }
        free(pieces);
        return out;
    }
    *declined = false;
    out = ev(expr_new_function(expr_new_symbol(SYM_Or), pieces, np));
    free(pieces);
    return out;
}

/* ------------------------------------------------------------------ *
 *  Strategy 2: realification                                          *
 * ------------------------------------------------------------------ */

/* Does e hold an atom v == value for one of the variables? */
static bool has_point(const Expr* e, Expr* const* cv, int n) {
    if (is_head(e, SYM_Equal) && e->data.function.arg_count == 2 &&
        e->data.function.args[0]->type == EXPR_SYMBOL && in_set(e->data.function.args[0], cv, n))
        return true;
    if (is_head(e, SYM_And) || is_head(e, SYM_Or))
        for (size_t i = 0; i < e->data.function.arg_count; i++)
            if (has_point(e->data.function.args[i], cv, n)) return true;
    return false;
}

/* In each disjunct, a == p && b == q (the real and imaginary parts of one
 * variable, p and q free of both) becomes x == p + I q. */
static Expr* points_back(Expr* r, Expr* const* cv, Expr* const* a, Expr* const* b, int n) {
    if (is_head(r, SYM_Or)) {
        for (size_t i = 0; i < r->data.function.arg_count; i++)
            r->data.function.args[i] = points_back(r->data.function.args[i], cv, a, b, n);
        return ev(r);
    }
    if (!is_head(r, SYM_And) && !is_head(r, SYM_Equal)) return r;
    if (is_head(r, SYM_And)) {
        /* a point may sit across an inner Or: a == 0 && (b == -1 || b == 1) */
        bool inner_or = false;
        for (size_t i = 0; i < r->data.function.arg_count; i++)
            if (is_head(r->data.function.args[i], SYM_Or)) inner_or = true;
        if (inner_or) {
            Expr* x = ev(mk1(SYM_LogicalExpand, expr_copy(r)));
            /* taken only when it yields a point: a region keeps its nested form */
            if (is_head(x, SYM_Or)) {
                Expr* px = points_back(x, cv, a, b, n);
                if (has_point(px, cv, n)) { expr_free(r); return px; }
                expr_free(px);
            } else expr_free(x);
        }
    }
    Expr* const* at = is_head(r, SYM_And) ? r->data.function.args : (Expr* const*)&r;
    size_t na = is_head(r, SYM_And) ? r->data.function.arg_count : 1;
    Expr** keep = malloc((na + (size_t)n) * sizeof(Expr*));
    bool* used = calloc(na, sizeof(bool));
    size_t nk = 0;
    for (int j = 0; j < n; j++) {
        int ia = -1, ib = -1;
        for (size_t t = 0; t < na; t++) {
            const Expr* e = at[t];
            if (!is_head(e, SYM_Equal) || e->data.function.arg_count != 2) continue;
            const Expr* rhs = e->data.function.args[1];
            if (mentions(rhs, a[j]) || mentions(rhs, b[j])) continue;
            if (expr_eq(e->data.function.args[0], a[j])) ia = (int)t;
            if (expr_eq(e->data.function.args[0], b[j])) ib = (int)t;
        }
        if (ia >= 0 && ib >= 0) {
            used[ia] = used[ib] = true;
            keep[nk++] = mk2(SYM_Equal, expr_copy(cv[j]),
                ev(mk2(SYM_Plus, expr_copy(at[ia]->data.function.args[1]),
                       mk2(SYM_Times, expr_new_symbol(SYM_I), expr_copy(at[ib]->data.function.args[1])))));
        }
    }
    if (nk == 0) { free(keep); free(used); return r; }
    for (size_t t = 0; t < na; t++) if (!used[t]) keep[nk++] = expr_copy(at[t]);
    free(used);
    expr_free(r);
    Expr* out = ev(and_of(keep, nk));
    free(keep);
    return out;
}

static Expr* strategy_realify(const Expr* stmt, const Prob* P) {
    if (P->ncplx > 0) return NULL;
    int n = P->ncv;
    Expr** a = malloc((size_t)n * sizeof(Expr*));
    Expr** b = malloc((size_t)n * sizeof(Expr*));
    Expr** z = malloc((size_t)n * sizeof(Expr*));
    for (int j = 0; j < n; j++) {
        a[j] = mth_scratch_symbol("Reduce$re");
        b[j] = mth_scratch_symbol("Reduce$im");
        z[j] = mk2(SYM_Plus, expr_copy(a[j]), mk2(SYM_Times, expr_new_symbol(SYM_I), expr_copy(b[j])));
    }
    Expr* s = subst_ne(stmt, P->cv, z, n);
    Ctx c = { NULL, 0 };
    Expr* real = translate(s, &c);
    expr_free(s);
    /* the real unknowns, in the order of the variables */
    Expr** all = malloc((size_t)(2 * P->nv) * sizeof(Expr*));
    int na = 0;
    for (int i = 0; i < P->nv; i++) {
        int j = -1;
        for (int t = 0; t < n; t++) if (P->cv[t]->data.symbol.name == P->v[i]->data.symbol.name) j = t;
        if (j >= 0) { all[na++] = a[j]; all[na++] = b[j]; }
        else if (in_set(P->v[i], P->rv, P->nrv)) all[na++] = P->v[i];
    }
    Expr* r = sub_reduce(real, list_of(all, na), SYM_Reals);
    free(all);
    Expr* out = NULL;
    if (unwinding(r)) out = r;
    else if (unanswered(r)) expr_free(r);
    else {
        r = points_back(r, P->cv, a, b, n);
        Expr* rl = expr_new_function(expr_new_symbol(SYM_List), NULL, (size_t)(2 * n));
        for (int j = 0; j < n; j++) {
            rl->data.function.args[2 * j] = mk2(SYM_Rule, expr_copy(a[j]), mk1(SYM_Re, expr_copy(P->cv[j])));
            rl->data.function.args[2 * j + 1] = mk2(SYM_Rule, expr_copy(b[j]), mk1(SYM_Im, expr_copy(P->cv[j])));
        }
        out = ev(mk2(SYM_ReplaceAll, r, rl));
        /* a free real or imaginary part reads Element[Re[x], Reals]: drop it */
        if (is_head(out, SYM_Element) && (is_head(out->data.function.args[0], SYM_Re) ||
                                          is_head(out->data.function.args[0], SYM_Im))) {
            expr_free(out); out = expr_new_symbol(SYM_True);
        }
    }
    for (int j = 0; j < n; j++) { expr_free(a[j]); expr_free(b[j]); expr_free(z[j]); }
    free(a); free(b); free(z);
    return out;
}

/* ------------------------------------------------------------------ *
 *  Strategy 3: a single real quantity                                 *
 * ------------------------------------------------------------------ */

static Expr* strategy_single(const Expr* stmt, const Prob* P, const Occ* occ) {
    int n = P->ncv;
    Expr** q = malloc((size_t)n * sizeof(Expr*));
    Expr** atom = malloc((size_t)n * sizeof(Expr*));
    Expr** rng = malloc((size_t)n * sizeof(Expr*));
    size_t nr = 0;
    for (int j = 0; j < n; j++) {
        q[j] = mth_scratch_symbol("Reduce$q");
        atom[j] = (Expr*)occ[j].atoms[0];
        if (is_head(atom[j], SYM_Abs))
            rng[nr++] = mk2(SYM_GreaterEqual, expr_copy(q[j]), expr_new_integer(0));
        else if (is_head(atom[j], SYM_Arg))
            rng[nr++] = expr_new_function(expr_new_symbol(SYM_Inequality), (Expr*[]){
                mk1(SYM_Minus, expr_new_symbol(SYM_Pi)), expr_new_symbol(SYM_Less), expr_copy(q[j]),
                expr_new_symbol(SYM_LessEqual), expr_new_symbol(SYM_Pi) }, 5);
    }
    Expr* rl = expr_new_function(expr_new_symbol(SYM_List), NULL, (size_t)n);
    for (int j = 0; j < n; j++) rl->data.function.args[j] = rule(atom[j], q[j]);
    Expr* sq = ev(mk2(SYM_ReplaceAll, expr_copy((Expr*)stmt), rl));
    Expr** all = malloc((size_t)(n + P->nrv) * sizeof(Expr*));
    int na = 0;
    for (int j = 0; j < n; j++) all[na++] = q[j];
    for (int j = 0; j < P->nrv; j++) all[na++] = P->rv[j];
    Expr* out = NULL;
    if (mentions_any(sq, P->cv, P->ncv)) {
        expr_free(sq);
        for (size_t t = 0; t < nr; t++) expr_free(rng[t]);
    } else {
        Expr* rngs = ev(and_of(rng, nr));
        Expr* r1 = sub_reduce(mk2(SYM_And, expr_copy(sq), rngs), list_of(all, na), SYM_Reals);
        Expr* r0 = (nr > 0 && !unanswered(r1) && !unwinding(r1) && !is_sym(r1, SYM_False))
                 ? sub_reduce(expr_copy(sq), list_of(all, na), SYM_Reals) : NULL;
        expr_free(sq);
        Expr* best = NULL;
        if (unwinding(r1)) { out = r1; r1 = NULL; }
        else if (!unanswered(r1)) {
            best = r1; r1 = NULL;
            if (r0 && !unanswered(r0) && !unwinding(r0) && leafcount(r0) < leafcount(best)) {
                expr_free(best); best = r0; r0 = NULL;
            }
        }
        expr_free(r1); expr_free(r0);
        if (best) {
            Expr* back = expr_new_function(expr_new_symbol(SYM_List), NULL, (size_t)n);
            for (int j = 0; j < n; j++) back->data.function.args[j] = rule(q[j], atom[j]);
            out = ev(mk2(SYM_ReplaceAll, best, back));
        }
    }
    if (nr == 0) {}
    free(rng);
    free(all);
    for (int j = 0; j < n; j++) expr_free(q[j]);
    free(q); free(atom);
    return out;
}

/* ------------------------------------------------------------------ *
 *  Dispatcher                                                         *
 * ------------------------------------------------------------------ */

/* Mark the symbols that occur algebraically in an inequality of the
 * statement (the real ones, by Reduce's default-domain rule). */
static void real_syms(const Expr* e, bool alg, Expr*** out, int* n, int* cap) {
    if (e->type == EXPR_SYMBOL) {
        if (!alg) return;
        for (int i = 0; i < *n; i++) if ((*out)[i]->data.symbol.name == e->data.symbol.name) return;
        if (*n == *cap) { *cap = *cap ? 2 * *cap : 8; *out = realloc(*out, (size_t)*cap * sizeof(Expr*)); }
        (*out)[(*n)++] = expr_copy((Expr*)e);
        return;
    }
    if (e->type != EXPR_FUNCTION) return;
    bool pt = is_head(e, SYM_Plus) || is_head(e, SYM_Times);
    bool pw = is_head(e, SYM_Power) && e->data.function.arg_count == 2;
    for (size_t i = 0; i < e->data.function.arg_count; i++) {
        bool a = alg && (pt || (pw && i == 0 && (e->data.function.args[1]->type == EXPR_INTEGER ||
                                                  is_head(e->data.function.args[1], SYM_Rational))));
        real_syms(e->data.function.args[i], a, out, n, cap);
    }
}

static void real_syms_stmt(const Expr* stmt, Expr*** out, int* n, int* cap) {
    const Expr** at = NULL; int na = 0, ac = 0;
    collect_atoms(stmt, &at, &na, &ac);
    for (int i = 0; i < na; i++) {
        if (!is_ineq(at[i])) continue;
        bool chain = is_head(at[i], SYM_Inequality);
        for (size_t k = 0; k < at[i]->data.function.arg_count; k++)
            if (!(chain && (k % 2) == 1)) real_syms(at[i]->data.function.args[k], true, out, n, cap);
    }
    free(at);
}

/* Is any Or/Not/... conjunct of the And holding an equation in a complex
 * variable (to distribute before strategy 1)? */
static bool needs_distribution(const Expr* stmt, Expr* const* cv, int ncv) {
    if (!is_head(stmt, SYM_And)) return false;
    for (size_t i = 0; i < stmt->data.function.arg_count; i++) {
        const Expr* c = stmt->data.function.args[i];
        if (!is_bool_head(c)) continue;
        const Expr** at = NULL; int na = 0, ac = 0;
        collect_atoms(c, &at, &na, &ac);
        bool hit = false;
        for (int t = 0; t < na && !hit; t++)
            hit = is_head(at[t], SYM_Equal) && mentions_any(at[t], cv, ncv);
        free(at);
        if (hit) return true;
    }
    return false;
}

static Expr* cx_mixed_impl(const Expr* stmt, const Expr* vars, bool dom_complexes, bool* handled);

/* Finite point sets read better in order: an Or of v == value for one
 * variable, numeric values, is sorted by real then imaginary part. */
static Expr* sort_points(Expr* r) {
    if (!is_head(r, SYM_Or) || r->data.function.arg_count < 2) return r;
    size_t n = r->data.function.arg_count;
    const Expr* v = NULL;
    double* key = malloc(2 * n * sizeof(double));
    bool ok = true;
    for (size_t i = 0; i < n && ok; i++) {
        const Expr* a = r->data.function.args[i];
        if (!is_head(a, SYM_Equal) || a->data.function.arg_count != 2 ||
            a->data.function.args[0]->type != EXPR_SYMBOL) { ok = false; break; }
        if (!v) v = a->data.function.args[0];
        else if (!expr_eq((Expr*)v, a->data.function.args[0])) { ok = false; break; }
        Expr* re = ev(mk1(SYM_N, mk1(SYM_Re, expr_copy(a->data.function.args[1]))));
        Expr* im = ev(mk1(SYM_N, mk1(SYM_Im, expr_copy(a->data.function.args[1]))));
        double dr = 0, di = 0;
        if (re->type == EXPR_REAL) dr = re->data.real; else if (re->type == EXPR_INTEGER) dr = (double)re->data.integer; else ok = false;
        if (im->type == EXPR_REAL) di = im->data.real; else if (im->type == EXPR_INTEGER) di = (double)im->data.integer; else ok = false;
        expr_free(re); expr_free(im);
        key[2 * i] = dr; key[2 * i + 1] = di;
    }
    if (ok) {
        /* insertion sort: n is small */
        for (size_t i = 1; i < n; i++)
            for (size_t j = i; j > 0; j--) {
                double* p = key + 2 * (j - 1);
                double* q = key + 2 * j;
                bool gt = p[0] > q[0] + 1e-12 || (p[0] > q[0] - 1e-12 && p[1] > q[1]);
                if (!gt) break;
                double t0 = p[0], t1 = p[1]; p[0] = q[0]; p[1] = q[1]; q[0] = t0; q[1] = t1;
                Expr* t = r->data.function.args[j - 1];
                r->data.function.args[j - 1] = r->data.function.args[j];
                r->data.function.args[j] = t;
            }
    }
    free(key);
    return r;
}

Expr* reduce_cx_mixed(const Expr* stmt, const Expr* vars, bool dom_complexes, bool* handled) {
    *handled = false;
    if (!stmt) return NULL;
    Expr* conj = NULL;
    if (is_head(stmt, SYM_List)) {
        /* a list of statements is their conjunction */
        size_t n = stmt->data.function.arg_count;
        Expr* a = expr_new_function(expr_new_symbol(SYM_And), NULL, n);
        for (size_t i = 0; i < n; i++) a->data.function.args[i] = expr_copy(stmt->data.function.args[i]);
        conj = ev(a);
        stmt = conj;
    }
    Expr* r = cx_mixed_impl(stmt, vars, dom_complexes, handled);
    expr_free(conj);
    if (r && !unwinding(r)) r = sort_points(r);
    return r;
}

static Expr* cx_mixed_impl(const Expr* stmt, const Expr* vars, bool dom_complexes, bool* handled) {
    *handled = false;
    if (!stmt || stmt->type != EXPR_FUNCTION) return NULL;
    /* the variables: a symbol or a List of symbols */
    Prob P;
    memset(&P, 0, sizeof P);
    P.dom_cx = dom_complexes;
    if (vars->type == EXPR_SYMBOL) {
        P.v = malloc(sizeof(Expr*)); P.v[0] = expr_copy((Expr*)vars); P.nv = 1;
    } else if (is_head(vars, SYM_List) && vars->data.function.arg_count > 0) {
        P.nv = (int)vars->data.function.arg_count;
        P.v = malloc((size_t)P.nv * sizeof(Expr*));
        for (int i = 0; i < P.nv; i++) {
            if (vars->data.function.args[i]->type != EXPR_SYMBOL) { free_list(P.v, i); return NULL; }
            P.v[i] = expr_copy(vars->data.function.args[i]);
        }
    } else return NULL;

    Expr** reals = NULL; int nreal = 0, rcap = 0;
    real_syms_stmt(stmt, &reals, &nreal, &rcap);

    /* class membership, per complex variable */
    P.cv = malloc((size_t)P.nv * sizeof(Expr*));
    P.rv = malloc((size_t)P.nv * sizeof(Expr*));
    Occ* occ = calloc((size_t)P.nv, sizeof(Occ));
    bool member = false, any_T = false, all_single = true, any_H = false;
    for (int i = 0; i < P.nv; i++) {
        Occ o = occ_of(stmt, P.v[i]);
        if (in_set(P.v[i], reals, nreal)) {
            if (o.N || o.T || o.H || o.A) P.rv[P.nrv++] = P.v[i];
            continue;
        }
        if (!(o.N || o.T || o.H)) continue;
        /* a lone Abs/Arg of a polynomial in an inequality has a range
         * (Abs >= 0, -Pi < Arg <= Pi) the plain stand-in would ignore */
        bool ranged = false;
        if (o.N && o.natoms == 1 && (is_head(o.atoms[0], SYM_Abs) || is_head(o.atoms[0], SYM_Arg))) {
            Expr* pq = ev(mk2(SYM_PolynomialQ, expr_copy(o.atoms[0]->data.function.args[0]), expr_copy(P.v[i])));
            ranged = is_sym(pq, SYM_True);
            expr_free(pq);
        }
        bool c1 = o.N && (o.H || o.T || o.natoms >= 2 || o.Neq || ranged);
        bool c2 = o.T && o.H;
        if (c1 || c2) member = true;
        occ[P.ncv] = o;
        P.cv[P.ncv++] = P.v[i];
        if (o.T) any_T = true;
        if (o.H) any_H = true;
        if (o.natoms != 1 || o.H || o.T) all_single = false;
    }
    /* an explicit Complexes domain with real variables keeps its own rules */
    if (member && dom_complexes && P.nrv > 0) member = false;
    if (!member) {
        free_list(reals, nreal);
        free_list(P.v, P.nv); free(P.cv); free(P.rv); free(occ);
        return NULL;
    }
    *handled = true;

    /* complex parameters: free symbols that are neither variables nor real */
    {
        Expr** fs = NULL; int nf = 0, fc = 0;
        free_syms(stmt, &fs, &nf, &fc);
        P.cplx = malloc((size_t)(nf ? nf : 1) * sizeof(Expr*));
        for (int i = 0; i < nf; i++)
            if (!in_set(fs[i], P.v, P.nv) && !in_set(fs[i], reals, nreal))
                P.cplx[P.ncplx++] = expr_copy(fs[i]);
        free_list(fs, nf);
    }
    free_list(reals, nreal);

    Expr* out = NULL;
    const char* dom = dom_complexes ? SYM_Complexes : NULL;
    Expr* vl = list_of(P.v, P.nv);
    /* Boolean structure first: an Or (or what expands to one) disjunct by
     * disjunct, through Reduce itself */
    Expr* work = NULL;
    if (!is_head(stmt, SYM_And) && !is_head(stmt, SYM_Or) && is_bool_head(stmt))
        work = ev(mk1(SYM_LogicalExpand, expr_copy((Expr*)stmt)));
    else if (needs_distribution(stmt, P.cv, P.ncv))
        work = ev(mk1(SYM_LogicalExpand, expr_copy((Expr*)stmt)));
    const Expr* s = work ? work : stmt;
    if (is_head(s, SYM_Or)) {
        size_t nd = s->data.function.arg_count;
        Expr** parts = malloc(nd * sizeof(Expr*));
        bool ok = true;
        size_t got = 0;
        for (size_t i = 0; i < nd && ok; i++) {
            Expr* r = sub_reduce(expr_copy(s->data.function.args[i]), expr_copy(vl), dom);
            if (unwinding(r)) { out = r; ok = false; }
            else if (unanswered(r)) { expr_free(r); ok = false; }
            else parts[got++] = r;
        }
        if (ok) out = ev(expr_new_function(expr_new_symbol(SYM_Or), parts, got));
        else for (size_t i = 0; i < got; i++) expr_free(parts[i]);
        free(parts);
    } else if (is_head(s, SYM_And) || !is_bool_head(s)) {
        bool declined = true;
        if (any_H) out = strategy_equations(s, &P, &declined);
        if (declined && !unwinding(out)) {
            if (out) { expr_free(out); out = NULL; }
            if (all_single && !any_H) {
                bool polys = true;
                for (int j = 0; j < P.ncv && polys; j++) {
                    const Expr* at = occ[j].atoms[0];
                    Expr* pq = ev(mk2(SYM_PolynomialQ, expr_copy(at->data.function.args[0]), expr_copy(P.cv[j])));
                    bool nonconst = mentions(at->data.function.args[0], P.cv[j]);
                    polys = is_sym(pq, SYM_True) && nonconst && !is_head(at, SYM_Conjugate);
                    expr_free(pq);
                }
                if (polys) out = strategy_single(s, &P, occ);
            } else if (!any_T) {
                out = strategy_realify(s, &P);
            }
        }
    }
    expr_free(work);
    expr_free(vl);
    free_list(P.v, P.nv); free(P.cv); free(P.rv); free(occ);
    free_list(P.cplx, P.ncplx);
    return out;
}
