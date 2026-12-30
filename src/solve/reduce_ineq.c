/*
 * reduce_ineq.c
 *
 * Equations conjoined with inequations for `Reduce` (issue #319).  See
 * reduce_ineq.h for the algorithm and contract.
 */
#include "reduce_ineq.h"

#include "core.h"            /* tc_register_unwind_counter */
#include "eval.h"
#include "message.h"         /* mth_msg_suppress_push/pop around probes */
#include "modular.h"         /* mth_scratch_symbol */
#include "reduce_cxbool.h"    /* reduce_cx_boolean */
#include "simp_internal.h"   /* is_real_constant_symbol */
#include "sym_names.h"
#include "zero_test.h"

#include <stdlib.h>
#include <string.h>

/* At most this many branches in the DNF of a nested Reduce answer. */
#define RI_MAX_BRANCHES 256

/* Depth of the nested Reduce that spells a one-symbol condition group.  That
 * Reduce must not come back here: a group the other engines decline
 * (x != Pi && x != E) would ask for itself again.  While it is positive this
 * engine declines, and the group keeps its product form. */
static int g_ri_spelling = 0;

static bool ri_head(const Expr* e, const char* name) {
    return e && e->type == EXPR_FUNCTION
        && e->data.function.head->type == EXPR_SYMBOL
        && e->data.function.head->data.symbol.name == name;
}

/* Does `e` mention the symbol `name` anywhere (heads included)? */
static bool ri_mentions(const Expr* e, const char* name) {
    if (!e) return false;
    if (e->type == EXPR_SYMBOL) return e->data.symbol.name == name;
    if (e->type != EXPR_FUNCTION) return false;
    if (ri_mentions(e->data.function.head, name)) return true;
    for (size_t i = 0; i < e->data.function.arg_count; i++)
        if (ri_mentions(e->data.function.args[i], name)) return true;
    return false;
}

static bool ri_sym(const Expr* e, const char* name) {
    return e && e->type == EXPR_SYMBOL && e->data.symbol.name == name;
}

static Expr* ri_fn1(const char* h, Expr* a) {
    return expr_new_function(expr_new_symbol(h), (Expr*[]){ a }, 1);
}

static Expr* ri_fn2(const char* h, Expr* a, Expr* b) {
    return expr_new_function(expr_new_symbol(h), (Expr*[]){ a, b }, 2);
}

static Expr* ri_list(Expr** items, size_t n) {
    return expr_new_function(expr_new_symbol(SYM_List), items, n);
}

/* ---- Symbols ------------------------------------------------------------ */

/* A growable set of borrowed "symbol atoms": the free symbols of an
 * expression (named constants excluded) and the C[k] parameters, which act as
 * symbols. */
typedef struct { const Expr** s; size_t n, cap; } RiSyms;

static void ri_syms_add(RiSyms* S, const Expr* e) {
    for (size_t i = 0; i < S->n; i++) if (expr_eq(S->s[i], e)) return;
    if (S->n == S->cap) {
        S->cap = S->cap ? 2 * S->cap : 8;
        S->s = (const Expr**)realloc((void*)S->s, S->cap * sizeof(Expr*));
    }
    S->s[S->n++] = e;
}

static bool ri_is_param(const Expr* e) {
    return ri_head(e, SYM_C) && e->data.function.arg_count == 1;
}

static void ri_syms_collect(const Expr* e, RiSyms* S) {
    if (!e) return;
    if (e->type == EXPR_SYMBOL) {
        const char* n = e->data.symbol.name;
        if (is_real_constant_symbol(n) || n == SYM_I || n == SYM_True || n == SYM_False
            || n == SYM_Infinity || n == SYM_ComplexInfinity) return;
        ri_syms_add(S, e);
        return;
    }
    if (e->type != EXPR_FUNCTION) return;
    if (ri_is_param(e)) { ri_syms_add(S, e); return; }
    /* a head is not a free quantity (Sin, Sqrt); a compound head is walked */
    if (e->data.function.head->type == EXPR_FUNCTION)
        ri_syms_collect(e->data.function.head, S);
    for (size_t i = 0; i < e->data.function.arg_count; i++)
        ri_syms_collect(e->data.function.args[i], S);
}

static bool ri_syms_meet(const RiSyms* a, const RiSyms* b) {
    for (size_t i = 0; i < a->n; i++)
        for (size_t j = 0; j < b->n; j++)
            if (expr_eq(a->s[i], b->s[j])) return true;
    return false;
}

/* ---- DNF of a nested Reduce answer -------------------------------------- */

/* The branches of `e` as a List of Lists of atoms (owned), or NULL past the
 * branch cap.  True is {{}}, False is {}. */
static Expr* ri_dnf(const Expr* e) {
    if (ri_sym(e, SYM_True)) return ri_fn1(SYM_List, ri_list(NULL, 0));
    if (ri_sym(e, SYM_False)) return ri_list(NULL, 0);
    if (ri_head(e, SYM_Or)) {
        size_t cap = 8, n = 0;
        Expr** bs = (Expr**)malloc(cap * sizeof(Expr*));
        for (size_t i = 0; i < e->data.function.arg_count; i++) {
            Expr* d = ri_dnf(e->data.function.args[i]);
            if (!d || n + d->data.function.arg_count > RI_MAX_BRANCHES) {
                expr_free(d);
                for (size_t k = 0; k < n; k++) expr_free(bs[k]);
                free(bs);
                return NULL;
            }
            for (size_t k = 0; k < d->data.function.arg_count; k++) {
                if (n == cap) { cap *= 2; bs = (Expr**)realloc(bs, cap * sizeof(Expr*)); }
                bs[n++] = expr_copy(d->data.function.args[k]);
            }
            expr_free(d);
        }
        Expr* out = ri_list(bs, n);
        free(bs);
        return out;
    }
    if (ri_head(e, SYM_And)) {
        Expr* acc = ri_fn1(SYM_List, ri_list(NULL, 0));
        for (size_t i = 0; i < e->data.function.arg_count; i++) {
            Expr* d = ri_dnf(e->data.function.args[i]);
            size_t na = acc->data.function.arg_count;
            size_t nd = d ? d->data.function.arg_count : 0;
            size_t prod = na * nd;
            if (!d || prod > RI_MAX_BRANCHES) { expr_free(d); expr_free(acc); return NULL; }
            Expr** bs = (Expr**)malloc((prod ? prod : 1) * sizeof(Expr*));
            size_t n = 0;
            for (size_t a = 0; a < na; a++)
                for (size_t b = 0; b < nd; b++) {
                    const Expr* x = acc->data.function.args[a];
                    const Expr* y = d->data.function.args[b];
                    size_t nx = x->data.function.arg_count, ny = y->data.function.arg_count;
                    size_t nt = nx + ny;
                    Expr** at = (Expr**)malloc((nt ? nt : 1) * sizeof(Expr*));
                    for (size_t k = 0; k < nx; k++) at[k] = expr_copy(x->data.function.args[k]);
                    for (size_t k = 0; k < ny; k++) at[nx + k] = expr_copy(y->data.function.args[k]);
                    bs[n++] = ri_list(at, nx + ny);
                    free(at);
                }
            expr_free(acc);
            expr_free(d);
            acc = ri_list(bs, n);
            free(bs);
        }
        return acc;
    }
    return ri_fn1(SYM_List, ri_fn1(SYM_List, expr_copy((Expr*)e)));
}

/* ---- One branch ----------------------------------------------------------- */

/* The substitution of a branch: s -> v for each atom s == v whose left side is
 * a symbol (or C[k]) not occurring in v.  Owned List of rules. */
static Expr* ri_branch_rules(const Expr* br) {
    size_t n = br->data.function.arg_count, k = 0;
    Expr** rs = (Expr**)malloc((n ? n : 1) * sizeof(Expr*));
    for (size_t i = 0; i < n; i++) {
        const Expr* a = br->data.function.args[i];
        if (!ri_head(a, SYM_Equal) || a->data.function.arg_count != 2) continue;
        const Expr* s = a->data.function.args[0];
        const Expr* v = a->data.function.args[1];
        if (s->type != EXPR_SYMBOL || ri_mentions(v, s->data.symbol.name)) continue;
        rs[k++] = ri_fn2(SYM_Rule, expr_copy((Expr*)s), expr_copy((Expr*)v));
    }
    Expr* out = ri_list(rs, k);
    free(rs);
    return out;
}

/* `p` under the rules, applied until nothing changes (a solved form may give a
 * later variable in terms of an earlier one), at most a few rounds. */
static Expr* ri_subst(const Expr* p, const Expr* rules) {
    Expr* cur = expr_copy((Expr*)p);
    if (rules->data.function.arg_count == 0) return cur;
    for (int round = 0; round < 8; round++) {
        Expr* nx = eval_and_free(ri_fn2(SYM_ReplaceAll, expr_copy(cur), expr_copy((Expr*)rules)));
        bool same = expr_eq(nx, cur);
        expr_free(cur);
        cur = nx;
        if (same) break;
    }
    return cur;
}

/* Does the branch carry Element[ck, Integers]? */
static bool ri_branch_has_integer_param(const Expr* br, const Expr* ck) {
    for (size_t i = 0; i < br->data.function.arg_count; i++) {
        const Expr* a = br->data.function.args[i];
        if (ri_head(a, SYM_Element) && a->data.function.arg_count == 2
            && expr_eq(a->data.function.args[0], ck)
            && ri_sym(a->data.function.args[1], SYM_Integers)) return true;
    }
    return false;
}

/* N != 0 over the integer parameter `ck` (N free of every other symbol),
 * decided by Reduce over the Integers on its real and imaginary parts:
 * 1 holds for every integer, 0 for none, -1 neither or undecided. */
static int ri_param_condition(const Expr* N, const Expr* ck) {
    Expr* kv = mth_scratch_symbol("Reduce$k");
    Expr* Nk = eval_and_free(ri_fn2(SYM_ReplaceAll, expr_copy((Expr*)N),
                                    ri_fn2(SYM_Rule, expr_copy((Expr*)ck), expr_copy(kv))));
    /* An identity in the integer parameter first (Cos[2 Pi k] - 1 vanishes
     * for every integer k), which Reduce over the Integers does not see. */
    {
        Expr* sv = eval_and_free(ri_fn2(SYM_Simplify, expr_copy(Nk),
            ri_fn2(SYM_Element, expr_copy(kv), expr_new_symbol(SYM_Integers))));
        ZeroTestResult zt = zero_test_decide(sv);
        bool constant = !ri_mentions(sv, kv->data.symbol.name);
        expr_free(sv);
        if (zt == ZERO_TEST_TRUE || (constant && zt == ZERO_TEST_FALSE)) {
            expr_free(Nk);
            expr_free(kv);
            return zt == ZERO_TEST_TRUE ? 0 : 1;
        }
    }
    Expr* re = eval_and_free(ri_fn1(SYM_ComplexExpand, ri_fn1(SYM_Re, expr_copy(Nk))));
    Expr* im = eval_and_free(ri_fn1(SYM_ComplexExpand, ri_fn1(SYM_Im, Nk)));
    mth_msg_suppress_push();
    Expr* z = eval_and_free(expr_new_function(expr_new_symbol(SYM_Reduce),
        (Expr*[]){ ri_fn2(SYM_And, ri_fn2(SYM_Equal, re, expr_new_integer(0)),
                                   ri_fn2(SYM_Equal, im, expr_new_integer(0))),
                   expr_copy(kv), expr_new_symbol(SYM_Integers) }, 3));
    mth_msg_suppress_pop();
    int rc = ri_sym(z, SYM_False) ? 1 : ri_sym(z, SYM_True) ? 0 : -1;
    expr_free(z);
    expr_free(kv);
    return rc;
}

/* A positive integer or Rational[p, q] with p > 0. */
static bool ri_positive_rational(const Expr* e) {
    if (e->type == EXPR_INTEGER) return e->data.integer > 0;
    return ri_head(e, SYM_Rational) && e->data.function.arg_count == 2
        && e->data.function.args[0]->type == EXPR_INTEGER
        && e->data.function.args[0]->data.integer > 0;
}

/* Append to fs[] (owned) the distinct non-constant irreducible factors of N:
 * 2 b - 2 a gives a - b, (x - 1)^2 gives -1 + x; N itself when FactorList does
 * not answer with a factor list. */
static void ri_factor_core(const Expr* N, const Expr* br, Expr*** fs, size_t* nf, size_t* cap) {
    Expr* fl = eval_and_free(ri_fn1(SYM_FactorList, expr_copy((Expr*)N)));
    bool ok = ri_head(fl, SYM_List);
    for (size_t i = 0; ok && i < fl->data.function.arg_count; i++)
        ok = ri_head(fl->data.function.args[i], SYM_List)
          && fl->data.function.args[i]->data.function.arg_count == 2;
    if (ok) {
        for (size_t i = 0; i < fl->data.function.arg_count; i++) {
            const Expr* f = fl->data.function.args[i]->data.function.args[0];
            /* b^e with e > 0 rational vanishes exactly where b does
             * (Sqrt[a] != 0 is a != 0) */
            while (ri_head(f, SYM_Power) && f->data.function.arg_count == 2
                   && ri_positive_rational(f->data.function.args[1]))
                f = f->data.function.args[0];
            RiSyms S = { NULL, 0, 0 };
            ri_syms_collect(f, &S);
            bool constant = S.n == 0;
            free((void*)S.s);
            if (constant) continue;
            /* a factor the branch already states non-zero (a != 0) */
            bool known = false;
            for (size_t k = 0; br && k < br->data.function.arg_count && !known; k++) {
                const Expr* at = br->data.function.args[k];
                known = ri_head(at, SYM_Unequal) && at->data.function.arg_count == 2
                     && expr_eq(at->data.function.args[0], f)
                     && at->data.function.args[1]->type == EXPR_INTEGER
                     && at->data.function.args[1]->data.integer == 0;
            }
            if (known) continue;
            bool dup = false;
            for (size_t k = 0; k < *nf && !dup; k++) dup = expr_eq((*fs)[k], f);
            if (dup) continue;
            if (*nf == *cap) { *cap = *cap ? 2 * *cap : 8; *fs = (Expr**)realloc(*fs, *cap * sizeof(Expr*)); }
            (*fs)[(*nf)++] = expr_copy((Expr*)f);
        }
    } else {
        if (*nf == *cap) { *cap = *cap ? 2 * *cap : 8; *fs = (Expr**)realloc(*fs, *cap * sizeof(Expr*)); }
        (*fs)[(*nf)++] = expr_copy((Expr*)N);
    }
    expr_free(fl);
}

/* f1 f2 ... != 0 over the Complexes, for factors in the one symbol `s`,
 * spelled as s != c1 && s != c2 && ...: Reduce[f1 == 0 || f2 == 0 || ..., s]
 * is False (then True), or a disjunction of s == c with each c free of s.
 * Exact because the zero set of the product is exactly that set of points.
 * NULL otherwise (a family, a parameter condition, an unsolved branch). */
static Expr* ri_complement_spelling(Expr* const* fs, size_t nf, const Expr* s) {
    Expr** eq = (Expr**)malloc(nf * sizeof(Expr*));
    for (size_t i = 0; i < nf; i++) eq[i] = ri_fn2(SYM_Equal, expr_copy(fs[i]), expr_new_integer(0));
    Expr* disj = nf == 1 ? eq[0] : expr_new_function(expr_new_symbol(SYM_Or), eq, nf);
    free(eq);
    g_ri_spelling++;
    mth_msg_suppress_push();
    Expr* E = eval_and_free(ri_fn2(SYM_Reduce, disj, expr_copy((Expr*)s)));
    mth_msg_suppress_pop();
    g_ri_spelling--;
    Expr* out = NULL;
    if (ri_sym(E, SYM_False)) {
        out = expr_new_symbol(SYM_True);
    } else {
        Expr* d = ri_dnf(E);
        bool ok = d && d->data.function.arg_count > 0;
        size_t n = ok ? d->data.function.arg_count : 0;
        for (size_t i = 0; ok && i < n; i++) {
            const Expr* br = d->data.function.args[i];
            const Expr* a = br->data.function.arg_count == 1 ? br->data.function.args[0] : NULL;
            ok = a && ri_head(a, SYM_Equal) && a->data.function.arg_count == 2
              && expr_eq(a->data.function.args[0], s)
              && !ri_mentions(a->data.function.args[1], s->data.symbol.name);
            if (ok) {   /* c a constant: no other symbol, no parameter */
                RiSyms S = { NULL, 0, 0 };
                ri_syms_collect(a->data.function.args[1], &S);
                ok = S.n == 0;
                free((void*)S.s);
            }
        }
        if (ok) {
            Expr** ne = (Expr**)malloc(n * sizeof(Expr*));
            for (size_t i = 0; i < n; i++)
                ne[i] = ri_fn2(SYM_Unequal, expr_copy((Expr*)s),
                               expr_copy(d->data.function.args[i]->data.function.args[0]->data.function.args[1]));
            Expr* conj = n == 1 ? ne[0] : expr_new_function(expr_new_symbol(SYM_And), ne, n);
            free(ne);
            /* the canonical spelling of the polynomial condition, if any */
            Expr* sv = ri_list((Expr*[]){ expr_copy((Expr*)s) }, 1);
            Expr* c = reduce_cx_boolean(conj, sv);
            expr_free(sv);
            out = c ? c : eval_and_free(expr_copy(conj));
            expr_free(conj);
        }
        expr_free(d);
    }
    expr_free(E);
    return out;
}

/* The conditions `conds[0..n)` (numerators N, owned, each with symbols) as
 * relations: those sharing a symbol are one group, the product of the group's
 * distinct factors != 0, reduced by a nested Reduce over its symbol when the
 * group has one.  Appends to out[] (owned); returns false when a group is
 * False on its own (the branch is empty). */
static bool ri_group_conditions(Expr** conds, size_t n, const Expr* br, const Expr* dom,
                                Expr** out, size_t* nout) {
    RiSyms* S = (RiSyms*)calloc(n ? n : 1, sizeof(RiSyms));
    size_t* g = (size_t*)malloc((n ? n : 1) * sizeof(size_t));
    for (size_t i = 0; i < n; i++) { ri_syms_collect(conds[i], &S[i]); g[i] = i; }
    /* union-find, small n: relabel until stable */
    bool changed = true;
    while (changed) {
        changed = false;
        for (size_t i = 0; i < n; i++)
            for (size_t j = i + 1; j < n; j++)
                if (g[i] != g[j] && ri_syms_meet(&S[i], &S[j])) {
                    size_t from = g[j] > g[i] ? g[j] : g[i], to = g[j] > g[i] ? g[i] : g[j];
                    for (size_t k = 0; k < n; k++) if (g[k] == from) g[k] = to;
                    changed = true;
                }
    }
    bool ok = true;
    for (size_t r = 0; r < n && ok; r++) {
        bool any = false;
        for (size_t i = 0; i < n; i++) if (g[i] == r) any = true;
        if (!any) continue;
        Expr** fs = NULL;
        size_t nf = 0, cap = 0;
        RiSyms GS = { NULL, 0, 0 };
        for (size_t i = 0; i < n; i++)
            if (g[i] == r) {
                ri_factor_core(conds[i], br, &fs, &nf, &cap);
                for (size_t k = 0; k < S[i].n; k++) ri_syms_add(&GS, S[i].s[k]);
            }
        if (nf == 0) { free(fs); free((void*)GS.s); continue; }   /* every factor known */
        /* A group in one symbol, polynomial in it: in the form a nested Reduce
         * of f1 != 0 && f2 != 0 && ... gives it.  Only a polynomial: the
         * nested Reduce of a radical condition (Sqrt[a] != 0) is not to be
         * trusted here. */
        Expr* rel = NULL;
        if (GS.n == 1 && GS.s[0]->type == EXPR_SYMBOL) {
            bool poly = true;
            for (size_t i = 0; i < nf && poly; i++) {
                Expr* pq = eval_and_free(ri_fn2(SYM_PolynomialQ, expr_copy(fs[i]), expr_copy((Expr*)GS.s[0])));
                poly = ri_sym(pq, SYM_True);
                expr_free(pq);
            }
            if (poly) {
                Expr** ne = (Expr**)malloc(nf * sizeof(Expr*));
                for (size_t i = 0; i < nf; i++) ne[i] = ri_fn2(SYM_Unequal, expr_copy(fs[i]), expr_new_integer(0));
                Expr* conj = nf == 1 ? ne[0] : expr_new_function(expr_new_symbol(SYM_And), ne, nf);
                free(ne);
                Expr* args[3] = { conj, expr_copy((Expr*)GS.s[0]), dom ? expr_copy((Expr*)dom) : NULL };
                g_ri_spelling++;
                Expr* red = eval_and_free(expr_new_function(expr_new_symbol(SYM_Reduce), args, dom ? 3 : 2));
                g_ri_spelling--;
                if (ri_head(red, SYM_Reduce)) expr_free(red); else rel = red;
            }
        }
        /* A non-polynomial group in one symbol over the Complexes
         * (Sqrt[a] != 1, Log[a] != 0): the complement of the zero set of
         * its factors, when that zero set is finitely many points. */
        if (!rel && !dom && GS.n == 1 && GS.s[0]->type == EXPR_SYMBOL)
            rel = ri_complement_spelling(fs, nf, GS.s[0]);
        if (!rel) {
            Expr* P = nf == 1 ? expr_copy(fs[0])
                : eval_and_free(expr_new_function(expr_new_symbol(SYM_Times), fs, nf));
            if (nf != 1) nf = 0;                          /* adopted by the product */
            rel = ri_fn2(SYM_Unequal, P, expr_new_integer(0));
        }
        for (size_t i = 0; i < nf; i++) expr_free(fs[i]);
        free(fs);
        if (ri_sym(rel, SYM_False)) ok = false;
        if (ri_sym(rel, SYM_True) || !ok) expr_free(rel);
        else out[(*nout)++] = rel;
        free((void*)GS.s);
    }
    for (size_t i = 0; i < n; i++) free((void*)S[i].s);
    free(S);
    free(g);
    return ok;
}

/* A growable list of owned relations. */
typedef struct { Expr** e; size_t n; } RiRels;

static void ri_push_rel(Expr*** e, size_t* n, Expr* r) {
    /* capacity doubles at powers of two */
    if ((*n & (*n - 1)) == 0) {
        size_t cap = *n ? 2 * *n : 4;
        *e = (Expr**)realloc(*e, cap * sizeof(Expr*));
    }
    (*e)[(*n)++] = r;
}

/* Does `e` hold a head whose values are real only on part of the real line,
 * with a symbol under it: a non-integer power (principal: (-8)^(1/3) is not
 * real), Log, or an inverse function with a bounded real domain? */
static bool ri_has_real_domain_head(const Expr* e) {
    if (!e || e->type != EXPR_FUNCTION) return false;
    if (e->data.function.head->type == EXPR_SYMBOL) {
        const char* h = e->data.function.head->data.symbol.name;
        size_t n = e->data.function.arg_count;
        bool hit = false;
        if (h == SYM_Power && n == 2) {
            const Expr* p = e->data.function.args[1];
            hit = p->type != EXPR_INTEGER && p->type != EXPR_BIGINT;
        } else if (h == SYM_Sqrt || h == SYM_Log || h == SYM_ArcSin || h == SYM_ArcCos
                   || h == SYM_ArcSec || h == SYM_ArcCsc || h == SYM_ArcCosh
                   || h == SYM_ArcTanh || h == SYM_ArcCoth || h == SYM_ArcSech) {
            hit = true;
        }
        if (hit) {
            RiSyms S = { NULL, 0, 0 };
            ri_syms_collect(e, &S);
            bool any = S.n > 0;
            free((void*)S.s);
            if (any) return true;
        }
    }
    for (size_t i = 0; i < e->data.function.arg_count; i++)
        if (ri_has_real_domain_head(e->data.function.args[i])) return true;
    return false;
}

/* The branch `br` (a List of atoms) with every inequation of nes[] imposed:
 * NULL when it is empty, else its relation (owned).
 *
 * Over the Reals every value must be real, so an inequation whose substituted
 * value V holds a radical or a Log of a symbol (Sqrt[-Sqrt[a]] on the branch
 * x == -Sqrt[a] of x^2 == a) also asks that its radicands be non-negative,
 * which the numerator alone (-Sqrt[a]) loses.  Such a V != 0 is appended to
 * `defer` instead, for ri_impose_rels to reduce over the Reals with the
 * branch's other conditions. */
static Expr* ri_branch(const Expr* br, Expr* const* nes, size_t nne, const Expr* dom,
                       RiRels* defer) {
    Expr* rules = ri_branch_rules(br);
    Expr** conds = (Expr**)malloc((nne ? nne : 1) * sizeof(Expr*));
    size_t nc = 0;
    bool empty = false;
    for (size_t i = 0; i < nne && !empty; i++) {
        Expr* V = ri_subst(nes[i], rules);
        if (dom && ri_has_real_domain_head(V)) {
            ri_push_rel(&defer->e, &defer->n, ri_fn2(SYM_Unequal, V, expr_new_integer(0)));
            continue;
        }
        Expr* N = eval_and_free(ri_fn1(SYM_Numerator, ri_fn1(SYM_Together, V)));
        ZeroTestResult zt = zero_test_decide(N);
        if (zt == ZERO_TEST_TRUE) { expr_free(N); empty = true; break; }
        RiSyms S = { NULL, 0, 0 };
        ri_syms_collect(N, &S);
        bool drop_cond = false;
        if (S.n == 0) {
            drop_cond = zt == ZERO_TEST_FALSE;      /* a non-zero constant */
        } else if (S.n == 1 && ri_is_param(S.s[0]) && ri_branch_has_integer_param(br, S.s[0])) {
            int h = ri_param_condition(N, S.s[0]);
            if (h == 1) drop_cond = true;
            else if (h == 0) empty = true;
        }
        free((void*)S.s);
        if (drop_cond || empty) { expr_free(N); continue; }
        conds[nc++] = N;
    }
    expr_free(rules);
    Expr* out = NULL;
    if (!empty) {
        size_t na = br->data.function.arg_count;
        size_t np = na + nc;
        Expr** parts = (Expr**)malloc((np ? np : 1) * sizeof(Expr*));
        size_t k = 0;
        for (size_t i = 0; i < na; i++) parts[k++] = expr_copy(br->data.function.args[i]);
        /* An atom of a single-symbol group's own Reduce may repeat a branch atom. */
        Expr** gs = (Expr**)malloc((nc ? nc : 1) * sizeof(Expr*));
        size_t ng = 0;
        if (ri_group_conditions(conds, nc, br, dom, gs, &ng)) {
            for (size_t i = 0; i < ng; i++) {
                bool dup = false;
                for (size_t j = 0; j < na && !dup; j++) dup = expr_eq(gs[i], br->data.function.args[j]);
                if (dup) expr_free(gs[i]); else parts[k++] = gs[i];
            }
            out = k == 0 ? expr_new_symbol(SYM_True)
                : k == 1 ? parts[0] : expr_new_function(expr_new_symbol(SYM_And), parts, k);
        } else {
            for (size_t i = 0; i < k; i++) expr_free(parts[i]);
        }
        free(gs);
        free(parts);
    }
    for (size_t i = 0; i < nc; i++) expr_free(conds[i]);
    free(conds);
    return out;
}

/* The branch relation `r` (owned; the branch `br` with its inequations
 * imposed) with the relations lts[] imposed as well, over the Reals: the
 * ordering inequalities, and the inequations ri_branch deferred.  Each inequality is substituted with the branch's solved values
 * (x == b/a turns x > 0 into b/a > 0); the substituted inequalities and the
 * branch's other conditions (those on the parameters, and on variables the
 * branch leaves free) are reduced together by a nested Reduce over the Reals
 * in their symbols, parameters first.  NULL when the branch becomes empty;
 * *fail when the nested Reduce declines. */
static Expr* ri_impose_rels(Expr* r, const Expr* br, Expr* const* lts, size_t nlt,
                          Expr** vars, int nv, const Expr* dom, bool* fail) {
    Expr* rules = ri_branch_rules(br);
    size_t na = ri_head(r, SYM_And) ? r->data.function.arg_count : 1;
    Expr** solved = (Expr**)malloc((na + 1) * sizeof(Expr*));
    Expr** rest = (Expr**)malloc((na + nlt + 1) * sizeof(Expr*));
    size_t ns = 0, nr = 0;
    for (size_t i = 0; i < na; i++) {
        const Expr* a = ri_head(r, SYM_And) ? r->data.function.args[i] : r;
        bool sol = false;
        if (ri_head(a, SYM_Equal) && a->data.function.arg_count == 2
            && a->data.function.args[0]->type == EXPR_SYMBOL) {
            for (int v = 0; v < nv && !sol; v++)
                sol = ri_sym(a->data.function.args[0], vars[v]->data.symbol.name)
                   && !ri_mentions(a->data.function.args[1], vars[v]->data.symbol.name);
        }
        if (sol) solved[ns++] = expr_copy((Expr*)a);
        else if (!ri_sym(a, SYM_True)) rest[nr++] = expr_copy((Expr*)a);
    }
    expr_free(r);
    for (size_t i = 0; i < nlt; i++) rest[nr++] = ri_subst(lts[i], rules);
    expr_free(rules);
    Expr* cond = eval_and_free(nr == 1 ? rest[0]
                               : expr_new_function(expr_new_symbol(SYM_And), rest, nr));
    free(rest);
    Expr* red = NULL;
    if (ri_sym(cond, SYM_True) || ri_sym(cond, SYM_False)) {
        red = cond;
    } else {
        /* the symbols: parameters first, then the free variables */
        RiSyms S = { NULL, 0, 0 };
        ri_syms_collect(cond, &S);
        Expr** sv = (Expr**)malloc((S.n ? S.n : 1) * sizeof(Expr*));
        size_t k = 0;
        for (int pass = 0; pass < 2; pass++)
            for (size_t i = 0; i < S.n; i++) {
                bool isvar = false;
                for (int v = 0; v < nv && !isvar; v++) isvar = expr_eq(S.s[i], vars[v]);
                if (isvar == (pass == 1)) sv[k++] = expr_copy((Expr*)S.s[i]);
            }
        free((void*)S.s);
        bool syms_ok = true;
        for (size_t i = 0; i < k; i++) if (sv[i]->type != EXPR_SYMBOL) syms_ok = false;
        Expr* svl = ri_list(sv, k);
        free(sv);
        if (syms_ok) {
            g_ri_spelling++;
            mth_msg_suppress_push();
            red = eval_and_free(expr_new_function(expr_new_symbol(SYM_Reduce),
                (Expr*[]){ cond, svl, expr_copy((Expr*)dom) }, 3));
            mth_msg_suppress_pop();
            g_ri_spelling--;
            if (ri_head(red, SYM_Reduce) || eval_is_inflight_unwind(red)) {
                expr_free(red);
                red = NULL;
            }
        } else {
            expr_free(cond);
            expr_free(svl);
        }
    }
    Expr* out = NULL;
    if (!red) {
        *fail = true;
    } else if (!ri_sym(red, SYM_False)) {
        Expr** parts = (Expr**)malloc((ns + 1) * sizeof(Expr*));
        size_t k = 0;
        if (!ri_sym(red, SYM_True)) parts[k++] = red; else expr_free(red);
        red = NULL;
        for (size_t i = 0; i < ns; i++) { parts[k++] = solved[i]; solved[i] = NULL; }
        out = k == 0 ? expr_new_symbol(SYM_True)
            : k == 1 ? parts[0] : expr_new_function(expr_new_symbol(SYM_And), parts, k);
        free(parts);
    }
    if (red) expr_free(red);
    for (size_t i = 0; i < ns; i++) if (solved[i]) expr_free(solved[i]);
    free(solved);
    return out;
}

/* ---- Entry ---------------------------------------------------------------- */

static void ri_push(Expr*** a, size_t* n, size_t* cap, Expr* e) {
    if (*n == *cap) { *cap = *cap ? 2 * *cap : 8; *a = (Expr**)realloc(*a, *cap * sizeof(Expr*)); }
    (*a)[(*n)++] = e;
}

Expr* reduce_inequations(const RForm* F, Expr** vars, int nv, const Expr* dom) {
    if (!F || F->is_true || F->n == 0 || nv <= 0 || g_ri_spelling > 0) return NULL;
    /* Over the Reals an ordering inequality may stand beside the equations
     * too: it is imposed on each branch like an inequation (see ri_impose_rels). */
    bool any_ne = false, any_lt = false;
    for (int i = 0; i < F->n; i++) {
        bool has_eq = false, has_lt = false;
        for (int k = 0; k < F->c[i]->n; k++) {
            RRel r = F->c[i]->a[k].rel;
            if (r == R_LT || r == R_LE) {
                if (!dom) return NULL;
                has_lt = any_lt = true;
                continue;
            }
            if (r != R_EQ && r != R_NE) return NULL;
            if (r == R_NE) any_ne = true;
            else has_eq = true;
        }
        if (has_lt && !has_eq && !F->c[i]->is_false) return NULL;
    }
    if (!any_ne && !any_lt) return NULL;

    Expr** vv = (Expr**)malloc((size_t)nv * sizeof(Expr*));
    for (int i = 0; i < nv; i++) vv[i] = expr_copy(vars[i]);
    Expr* vlist = ri_list(vv, (size_t)nv);
    free(vv);

    Expr** disj = NULL;
    size_t nd = 0, capd = 0;
    bool ok = true;
    for (int i = 0; i < F->n && ok; i++) {
        const RConj* c = F->c[i];
        if (c->is_false) continue;
        Expr** eqs = NULL; size_t neq = 0, capq = 0;
        Expr** nes = NULL; size_t nne = 0, capn = 0;
        Expr** lts = NULL; size_t nlt = 0, capl = 0;
        for (int k = 0; k < c->n; k++) {
            const RAtom* a = &c->a[k];
            if (a->rel == R_LT || a->rel == R_LE) {
                /* p/q REL 0 has the sign of p q, where q != 0 */
                Expr* pq = a->nonconst_denom && a->denom
                    ? ri_fn2(SYM_Times, expr_copy(a->poly), expr_copy(a->denom))
                    : expr_copy(a->poly);
                ri_push(&lts, &nlt, &capl, ri_fn2(a->rel == R_LT ? SYM_Less : SYM_LessEqual,
                                                  pq, expr_new_integer(0)));
                if (a->nonconst_denom && a->denom)
                    ri_push(&nes, &nne, &capn, expr_copy(a->denom));
                continue;
            }
            if (a->rel == R_EQ)
                ri_push(&eqs, &neq, &capq, ri_fn2(SYM_Equal, expr_copy(a->poly), expr_new_integer(0)));
            else
                ri_push(&nes, &nne, &capn, expr_copy(a->poly));
            if (a->nonconst_denom && a->denom)            /* p/q: q != 0 as well */
                ri_push(&nes, &nne, &capn, expr_copy(a->denom));
        }
        Expr* branches = NULL;
        if (neq == 0) {
            branches = ri_fn1(SYM_List, ri_list(NULL, 0));
        } else {
            Expr* sys = neq == 1 ? eqs[0] : expr_new_function(expr_new_symbol(SYM_And), eqs, neq);
            neq = 0;                                      /* adopted by sys */
            Expr* args[3] = { sys, expr_copy(vlist), dom ? expr_copy((Expr*)dom) : NULL };
            Expr* E = eval_and_free(expr_new_function(expr_new_symbol(SYM_Reduce), args, dom ? 3 : 2));
            if (ri_head(E, SYM_Reduce)) ok = false;
            else branches = ri_dnf(E);
            if (!branches) ok = false;
            expr_free(E);
        }
        for (size_t b = 0; ok && b < branches->data.function.arg_count; b++) {
            bool fail = false;
            RiRels rels = { NULL, 0 };
            Expr* r = ri_branch(branches->data.function.args[b], nes, nne, dom, &rels);
            if (r && (nlt > 0 || rels.n > 0)) {
                for (size_t k = 0; k < nlt; k++)
                    ri_push_rel(&rels.e, &rels.n, expr_copy(lts[k]));
                r = ri_impose_rels(r, branches->data.function.args[b], rels.e, rels.n,
                                   vars, nv, dom, &fail);
            }
            for (size_t k = 0; k < rels.n; k++) expr_free(rels.e[k]);
            free(rels.e);
            if (fail) { expr_free(r); ok = false; break; }
            if (r) ri_push(&disj, &nd, &capd, r);
        }
        expr_free(branches);
        for (size_t k = 0; k < neq; k++) expr_free(eqs[k]);
        free(eqs);
        for (size_t k = 0; k < nne; k++) expr_free(nes[k]);
        free(nes);
        for (size_t k = 0; k < nlt; k++) expr_free(lts[k]);
        free(lts);
    }
    expr_free(vlist);
    if (!ok) {
        for (size_t k = 0; k < nd; k++) expr_free(disj[k]);
        free(disj);
        return NULL;
    }
    Expr* out = nd == 0 ? expr_new_symbol(SYM_False)
              : nd == 1 ? disj[0] : expr_new_function(expr_new_symbol(SYM_Or), disj, nd);
    free(disj);
    out = eval_and_free(out);
    /* One variable over the Complexes, every branch now polynomial in it with
     * numeric coefficients: the gcd-free-basis procedure gives the canonical
     * form (x != 0 || x == 0 is True).  It declines anything else. */
    if (nv == 1 && !dom) {
        Expr* sv = ri_list((Expr*[]){ expr_copy(vars[0]) }, 1);
        Expr* c = reduce_cx_boolean(out, sv);
        expr_free(sv);
        if (c) { expr_free(out); out = c; }
    }
    return out;
}

void reduce_ineq_init(void) {
    tc_register_unwind_counter(&g_ri_spelling);
}
