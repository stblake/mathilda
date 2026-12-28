/*
 * reduce_trigregion.c -- bounded periodic equation + inequality conjunction.
 * See reduce_trigregion.h for the contract and method.
 */
#include "reduce_trigregion.h"

#include <stdbool.h>
#include <stdlib.h>
#include <math.h>

#include "core.h"   /* tc_deadline_passed / tc_note_deadline */
#include "eval.h"
#include "expr.h"
#include "reduce_eq.h"
#include "reduce_opts.h"
#include "sym_names.h"
#include "zero_test.h"

/* Guard against a mis-parsed / pathological interval becoming a runaway loop.
 * A well-posed bounded region selects a handful of members per family. */
#define TRIGREGION_MAX_MEMBERS 100000

/* ------------------------------------------------------------------ *
 *  Small builders / accessors                                         *
 * ------------------------------------------------------------------ */

static Expr* mk_fn1(const char* head_sym, Expr* a) {
    return expr_new_function(expr_new_symbol(head_sym), (Expr*[]){ a }, 1);
}
static Expr* mk_fn2(const char* head_sym, Expr* a, Expr* b) {
    return expr_new_function(expr_new_symbol(head_sym), (Expr*[]){ a, b }, 2);
}

static bool head_is(const Expr* e, const char* name) {
    return e && e->type == EXPR_FUNCTION
        && e->data.function.head->type == EXPR_SYMBOL
        && e->data.function.head->data.symbol.name == name;
}

static bool is_true_sym(const Expr* e) {
    return e && e->type == EXPR_SYMBOL && e->data.symbol.name == SYM_True;
}
static bool is_false_sym(const Expr* e) {
    return e && e->type == EXPR_SYMBOL && e->data.symbol.name == SYM_False;
}

/* Does `e` contain the symbol `var` anywhere? (interned-name compare) */
static bool tr_contains_var(const Expr* e, const Expr* var) {
    if (!e || !var || var->type != EXPR_SYMBOL) return false;
    if (e->type == EXPR_SYMBOL) return e->data.symbol.name == var->data.symbol.name;
    if (e->type != EXPR_FUNCTION) return false;
    if (tr_contains_var(e->data.function.head, var)) return true;
    for (size_t i = 0; i < e->data.function.arg_count; i++)
        if (tr_contains_var(e->data.function.args[i], var)) return true;
    return false;
}

/* ------------------------------------------------------------------ *
 *  Reality + numeric helpers                                          *
 * ------------------------------------------------------------------ */

/* Im[e] provably zero? */
static bool tr_im_is_zero(const Expr* e) {
    Expr* im = eval_and_free(mk_fn1(SYM_Im, expr_copy((Expr*)e)));
    bool z = (zero_test_decide(im) == ZERO_TEST_TRUE);
    expr_free(im);
    return z;
}

/* Evaluate N[e]; store a finite machine value in *out.  false if N[e] is not a
 * plain finite real (a symbol, Infinity, complex, ...). */
static bool tr_to_double(const Expr* e, double* out) {
    Expr* n = eval_and_free(mk_fn1(SYM_N, expr_copy((Expr*)e)));
    bool ok = true;
    if (n->type == EXPR_REAL)         *out = n->data.real;
    else if (n->type == EXPR_INTEGER) *out = (double)n->data.integer;
    else ok = false;
    expr_free(n);
    if (ok && !isfinite(*out)) ok = false;
    return ok;
}

/* stmt /. var -> val   (owned result).  `stmt` and `var` are borrowed; `val` is
 * ADOPTED (freed here) so callers pass a freshly built value directly and a
 * value they must retain as an explicit expr_copy. */
static Expr* tr_subst(const Expr* stmt, const Expr* var, Expr* val) {
    Expr* rule = mk_fn2(SYM_Rule, expr_copy((Expr*)var), val);   /* adopts val */
    return eval_and_free(mk_fn2(SYM_ReplaceAll, expr_copy((Expr*)stmt), rule));
}

/* stmt /. var -> cand  evaluates to exactly True? (`cand` borrowed.) */
static bool tr_verify(const Expr* stmt, const Expr* var, const Expr* cand) {
    Expr* r = tr_subst(stmt, var, expr_copy((Expr*)cand));
    bool ok = is_true_sym(r);
    expr_free(r);
    return ok;
}

/* ------------------------------------------------------------------ *
 *  Feasible-interval extraction (over the real parameter k)           *
 * ------------------------------------------------------------------ */

typedef struct { double lo, hi; } Ivl;
typedef struct { Ivl* a; size_t n, cap; } IvlVec;

static void ivl_push(IvlVec* v, double lo, double hi) {
    if (v->n == v->cap) {
        v->cap = v->cap ? v->cap * 2 : 4;
        v->a = (Ivl*)realloc(v->a, v->cap * sizeof(Ivl));
    }
    v->a[v->n].lo = lo;
    v->a[v->n].hi = hi;
    v->n++;
}

/* Tighten (*has_lo,*lo,*has_hi,*hi) with one relation atom over `k`.
 * Returns false if the atom cannot be interpreted as a bound on `k`. */
static bool tr_atom_bound(const Expr* atom, const Expr* k,
                          bool* has_lo, double* lo,
                          bool* has_hi, double* hi) {
    /* Inequality[b0, o0, k, o1, b1] with k in the middle. */
    if (head_is(atom, SYM_Inequality) && atom->data.function.arg_count == 5) {
        if (!expr_eq(atom->data.function.args[2], k)) return false;
        double b0, b1;
        if (!tr_to_double(atom->data.function.args[0], &b0)) return false;
        if (!tr_to_double(atom->data.function.args[4], &b1)) return false;
        if (!*has_lo || b0 > *lo) { *has_lo = true; *lo = b0; }
        if (!*has_hi || b1 < *hi) { *has_hi = true; *hi = b1; }
        return true;
    }
    if (!(atom && atom->type == EXPR_FUNCTION
          && atom->data.function.arg_count == 2)) return false;
    const char* h = atom->data.function.head->type == EXPR_SYMBOL
                        ? atom->data.function.head->data.symbol.name : NULL;
    if (!h) return false;
    const Expr* L = atom->data.function.args[0];
    const Expr* R = atom->data.function.args[1];
    bool kL = expr_eq(L, k), kR = expr_eq(R, k);
    if (kL == kR) return false;   /* k must appear on exactly one side */
    double b;
    if (kL) {                     /* k  op  R  */
        if (!tr_to_double(R, &b)) return false;
        if (h == SYM_Less || h == SYM_LessEqual) {
            if (!*has_hi || b < *hi) { *has_hi = true; *hi = b; }
        } else if (h == SYM_Greater || h == SYM_GreaterEqual) {
            if (!*has_lo || b > *lo) { *has_lo = true; *lo = b; }
        } else if (h == SYM_Equal) {
            *has_lo = *has_hi = true; *lo = *hi = b;
        } else return false;
    } else {                      /* L  op  k  */
        if (!tr_to_double(L, &b)) return false;
        if (h == SYM_Less || h == SYM_LessEqual) {
            if (!*has_lo || b > *lo) { *has_lo = true; *lo = b; }
        } else if (h == SYM_Greater || h == SYM_GreaterEqual) {
            if (!*has_hi || b < *hi) { *has_hi = true; *hi = b; }
        } else if (h == SYM_Equal) {
            *has_lo = *has_hi = true; *lo = *hi = b;
        } else return false;
    }
    return true;
}

/* A conjunctive region (a single atom or And of atoms) -> one bounded [lo,hi].
 * Returns false if any atom is uninterpretable or a side is left unbounded. */
static bool tr_conj_interval(const Expr* region, const Expr* k, Ivl* out) {
    bool has_lo = false, has_hi = false;
    double lo = 0, hi = 0;
    if (head_is(region, SYM_And)) {
        for (size_t i = 0; i < region->data.function.arg_count; i++)
            if (!tr_atom_bound(region->data.function.args[i], k,
                               &has_lo, &lo, &has_hi, &hi))
                return false;
    } else {
        if (!tr_atom_bound(region, k, &has_lo, &lo, &has_hi, &hi))
            return false;
    }
    if (!has_lo || !has_hi) return false;   /* unbounded */
    out->lo = lo; out->hi = hi;
    return true;
}

/* Parse `regionC` (Reduce[..., k, Reals]) into bounded intervals in `out`.
 * Returns false to DECLINE (True/unbounded/unrecognised); true otherwise, with
 * `out` possibly empty (a False region contributes no members). */
static bool tr_region_intervals(const Expr* regionC, const Expr* k, IvlVec* out) {
    if (is_true_sym(regionC))  return false;   /* all reals -> unbounded */
    if (is_false_sym(regionC)) return true;    /* empty */
    if (head_is(regionC, SYM_Or)) {
        for (size_t i = 0; i < regionC->data.function.arg_count; i++)
            if (!tr_region_intervals(regionC->data.function.args[i], k, out))
                return false;
        return true;
    }
    Ivl iv;
    if (!tr_conj_interval(regionC, k, &iv)) return false;
    if (iv.lo <= iv.hi) ivl_push(out, iv.lo, iv.hi);
    return true;
}

/* ------------------------------------------------------------------ *
 *  Candidate collection (dedup + numeric sort)                        *
 * ------------------------------------------------------------------ */

typedef struct { Expr* e; double key; } Cand;
typedef struct { Cand* a; size_t n, cap; } CandVec;

static void cand_add(CandVec* v, Expr* e /* adopted */) {
    for (size_t i = 0; i < v->n; i++)
        if (expr_eq(v->a[i].e, e)) { expr_free(e); return; }   /* dedup */
    double key;
    if (!tr_to_double(e, &key)) key = 0.0;   /* unorderable -> stable-ish */
    if (v->n == v->cap) {
        v->cap = v->cap ? v->cap * 2 : 8;
        v->a = (Cand*)realloc(v->a, v->cap * sizeof(Cand));
    }
    v->a[v->n].e = e;
    v->a[v->n].key = key;
    v->n++;
}

static int cand_cmp(const void* pa, const void* pb) {
    double a = ((const Cand*)pa)->key, b = ((const Cand*)pb)->key;
    return (a < b) ? -1 : (a > b) ? 1 : 0;
}

/* ------------------------------------------------------------------ *
 *  Parametric families (Cos[x] == a && 0 < x < Pi)                    *
 * ------------------------------------------------------------------ */

/* Is `s` a free parameter (a symbol that is not a numeric constant)? */
static bool tr_is_free_sym(const Expr* s) {
    if (!s || s->type != EXPR_SYMBOL) return false;
    Expr* q = eval_and_free(mk_fn1(SYM_NumericQ, expr_copy((Expr*)s)));
    bool f = !is_true_sym(q);
    expr_free(q);
    return f;
}

/* Collect the distinct free parameters of `e` other than `var` (borrowed
 * pointers into `e`) into *arr. */
static void tr_collect_params(const Expr* e, const Expr* var,
                              const Expr*** arr, size_t* n, size_t* cap) {
    if (!e) return;
    if (e->type == EXPR_SYMBOL) {
        if (var->type == EXPR_SYMBOL && e->data.symbol.name == var->data.symbol.name)
            return;
        for (size_t i = 0; i < *n; i++)
            if ((*arr)[i]->data.symbol.name == e->data.symbol.name) return;
        if (!tr_is_free_sym(e)) return;
        if (*n == *cap) {
            *cap = *cap ? *cap * 2 : 4;
            *arr = (const Expr**)realloc((void*)*arr, *cap * sizeof(Expr*));
        }
        (*arr)[(*n)++] = e;
        return;
    }
    if (e->type != EXPR_FUNCTION) return;
    if (e->data.function.head->type == EXPR_FUNCTION)
        tr_collect_params(e->data.function.head, var, arr, n, cap);
    /* Inequality[a, Less, b, ...] carries its relation symbols at the odd
     * positions; they are operators, not parameters. */
    bool ineq = head_is(e, SYM_Inequality);
    for (size_t i = 0; i < e->data.function.arg_count; i++)
        if (!(ineq && (i % 2 == 1)))
            tr_collect_params(e->data.function.args[i], var, arr, n, cap);
}

/* `off` with every parameter-bearing inverse-circular subterm replaced by the
 * Interval of its real range (ArcSin/ArcTan/ArcCot/ArcCsc -> [-Pi/2, Pi/2],
 * ArcCos/ArcSec -> [0, Pi]).  *ok = false when a parameter survives outside
 * such a subterm (no finite range is known).  Owned, unevaluated. */
static Expr* tr_range_subst(const Expr* off, bool* ok) {
    if (!off) { *ok = false; return NULL; }
    if (off->type == EXPR_SYMBOL) {
        if (tr_is_free_sym(off)) *ok = false;
        return expr_copy((Expr*)off);
    }
    if (off->type != EXPR_FUNCTION) return expr_copy((Expr*)off);
    const Expr* hd = off->data.function.head;
    if (hd->type == EXPR_SYMBOL && off->data.function.arg_count == 1) {
        const char* h = hd->data.symbol.name;
        int kind = 0;
        if (h == SYM_ArcSin || h == SYM_ArcTan || h == SYM_ArcCot || h == SYM_ArcCsc)
            kind = 1;
        else if (h == SYM_ArcCos || h == SYM_ArcSec)
            kind = 2;
        if (kind) {
            const Expr*  *ps = NULL; size_t np = 0, pc = 0;
            Expr* dummy = expr_new_symbol("$ReduceRegionNoVar");
            tr_collect_params(off, dummy, &ps, &np, &pc);
            expr_free(dummy);
            free((void*)ps);
            if (np > 0) {
                Expr* lo = (kind == 1)
                    ? mk_fn2(SYM_Times, expr_new_integer(-1),
                             mk_fn2(SYM_Times, expr_new_symbol(SYM_Pi),
                                    mk_fn2(SYM_Power, expr_new_integer(2),
                                           expr_new_integer(-1))))
                    : expr_new_integer(0);
                Expr* hi = (kind == 1)
                    ? mk_fn2(SYM_Times, expr_new_symbol(SYM_Pi),
                             mk_fn2(SYM_Power, expr_new_integer(2), expr_new_integer(-1)))
                    : expr_new_symbol(SYM_Pi);
                return mk_fn1(SYM_Interval, mk_fn2(SYM_List, lo, hi));
            }
        }
    }
    size_t n = off->data.function.arg_count;
    Expr** a = (Expr**)malloc((n ? n : 1) * sizeof(Expr*));
    for (size_t i = 0; i < n; i++) a[i] = tr_range_subst(off->data.function.args[i], ok);
    Expr* out = expr_new_function(expr_copy((Expr*)hd), a, n);
    free(a);
    return out;
}

/* Numeric range [*lo, *hi] of a family offset over all real parameter values
 * (see tr_range_subst).  false if no finite range is known. */
static bool tr_offset_range(const Expr* off, double* lo, double* hi) {
    bool ok = true;
    Expr* r = tr_range_subst(off, &ok);
    if (!ok) { expr_free(r); return false; }
    Expr* n = eval_and_free(mk_fn1(SYM_N, r));
    bool got = false;
    if (head_is(n, SYM_Interval) && n->data.function.arg_count == 1
        && head_is(n->data.function.args[0], SYM_List)
        && n->data.function.args[0]->data.function.arg_count == 2) {
        got = tr_to_double(n->data.function.args[0]->data.function.args[0], lo)
           && tr_to_double(n->data.function.args[0]->data.function.args[1], hi);
    } else if (tr_to_double(n, lo)) {
        *hi = *lo;
        got = true;
    }
    expr_free(n);
    return got && *lo <= *hi;
}

typedef struct { Expr** a; size_t n, cap; } TermVec;

static void term_push(TermVec* v, Expr* t /* adopted */) {
    if (v->n == v->cap) {
        v->cap = v->cap ? v->cap * 2 : 8;
        v->a = (Expr**)realloc(v->a, v->cap * sizeof(Expr*));
    }
    v->a[v->n++] = t;
}

/* One candidate member `cand` (adopted) of a PARAMETRIC family: the parameter
 * condition under which it is a real solution inside the region is
 *   Reduce[realcond(cand) && full /. var -> cand, params, Reals],
 * pushed as `cond && var == cand`.  false (decline) when its reality cannot be
 * conditioned or that parameter Reduce does not decide. */
static bool tr_param_candidate(Expr* cand, const Expr* full, const Expr* var,
                               const Expr* plist, TermVec* terms) {
    Expr* rc = NULL;
    int r = reduce_value_reality(cand, &rc);
    if (r == -1) { expr_free(cand); return false; }
    if (r == 0)  { expr_free(cand); return true; }      /* never real: no member */
    Expr* at = tr_subst(full, var, expr_copy(cand));
    Expr* stmt = rc ? mk_fn2(SYM_And, rc, at) : at;
    Expr* red = eval_and_free(expr_new_function(expr_new_symbol(SYM_Reduce),
        (Expr*[]){ stmt, expr_copy((Expr*)plist), expr_new_symbol(SYM_Reals) }, 3));
    if (head_is(red, SYM_Reduce)) { expr_free(red); expr_free(cand); return false; }
    if (is_false_sym(red)) { expr_free(red); expr_free(cand); return true; }
    Expr* eq = mk_fn2(SYM_Equal, expr_copy((Expr*)var), cand);
    term_push(terms, is_true_sym(red) ? (expr_free(red), eq) : mk_fn2(SYM_And, red, eq));
    return true;
}

/* Bounded region + a periodic equation whose solution families carry free
 * parameters: Reduce[Cos[x] == a && 0 < x < Pi, x, Reals] -> -1 < a < 1 &&
 * x == ArcCos[a].  The family offset's real RANGE (ArcCos[a] in [0, Pi]) bounds
 * the finitely many members k that can meet the parameter-free region; each
 * candidate is then conditioned exactly on the parameters by
 * tr_param_candidate.  NULL to decline (parametric region, unknown offset
 * range, undecided parameter condition). */
static Expr* tr_periodic_region_parametric(const Expr* sols, const Expr* peq,
                                           const Expr* region_stmt, const Expr* var,
                                           const Expr** ps, size_t np) {
    /* The conjuncts that mention var must pin it to parameter-free bounds.
     * Pure parameter conjuncts (a > 0) need no bound: they stay in `full` and
     * so reach every candidate's parameter condition. */
    size_t nconj = head_is(region_stmt, SYM_And) ? region_stmt->data.function.arg_count : 1;
    Expr** vconj = (Expr**)malloc(nconj * sizeof(Expr*));
    size_t nvc = 0;
    for (size_t i = 0; i < nconj; i++) {
        const Expr* c = head_is(region_stmt, SYM_And)
                      ? region_stmt->data.function.args[i] : region_stmt;
        if (tr_contains_var(c, var)) vconj[nvc++] = expr_copy((Expr*)c);
    }
    Expr* vregion = (nvc == 1) ? vconj[0]
                  : expr_new_function(expr_new_symbol(SYM_And), vconj, nvc);
    free(vconj);
    const Expr** rp = NULL; size_t nrp = 0, rcap = 0;
    tr_collect_params(vregion, var, &rp, &nrp, &rcap);
    free((void*)rp);
    if (nvc == 0 || nrp > 0) { expr_free(vregion); return NULL; }
    Expr* regionX = eval_and_free(expr_new_function(expr_new_symbol(SYM_Reduce),
        (Expr*[]){ vregion, expr_copy((Expr*)var), expr_new_symbol(SYM_Reals) }, 3));
    IvlVec rv = {0};
    bool rok = tr_region_intervals(regionX, var, &rv);
    expr_free(regionX);
    if (!rok) { free(rv.a); return NULL; }

    Expr** pl = (Expr**)malloc(np * sizeof(Expr*));
    for (size_t i = 0; i < np; i++) pl[i] = expr_copy((Expr*)ps[i]);
    Expr* plist = expr_new_function(expr_new_symbol(SYM_List), pl, np);
    free(pl);
    Expr* full = mk_fn2(SYM_And, expr_copy((Expr*)peq), expr_copy((Expr*)region_stmt));

    TermVec terms = {0};
    bool declined = false;
    for (size_t i = 0; i < sols->data.function.arg_count && !declined; i++) {
        Expr* row = sols->data.function.args[i];
        if (!head_is(row, SYM_List) || row->data.function.arg_count != 1) {
            declined = true; break;
        }
        Expr* rule = row->data.function.args[0];
        if (!head_is(rule, SYM_Rule) || rule->data.function.arg_count != 2
            || !expr_eq(rule->data.function.args[0], var)) {
            declined = true; break;
        }
        Expr* val = rule->data.function.args[1];
        const Expr* value = val;
        const Expr* param = NULL;
        if (head_is(val, SYM_ConditionalExpression) && val->data.function.arg_count == 2) {
            const Expr* cond = val->data.function.args[1];
            /* Solve's Reals funnel conjoins a parametric offset's reality
             * condition (-1 <= a <= 1 && Element[C[1], Integers]).  It needs
             * no handling here: every candidate is conditioned exactly
             * against `full` by tr_param_candidate. */
            if (head_is(cond, SYM_And)) {
                const Expr* el = NULL;
                size_t nel = 0;
                for (size_t j = 0; j < cond->data.function.arg_count; j++) {
                    const Expr* cj = cond->data.function.args[j];
                    if (head_is(cj, SYM_Element) && cj->data.function.arg_count == 2) {
                        el = cj; nel++;
                    }
                }
                if (nel == 1) cond = el;
            }
            if (!(head_is(cond, SYM_Element) && cond->data.function.arg_count == 2)) {
                declined = true; break;          /* an unrecognised side condition */
            }
            value = val->data.function.args[0];
            param = cond->data.function.args[0];
        }
        if (!param) {
            declined = !tr_param_candidate(eval_and_free(expr_copy((Expr*)value)),
                                           full, var, plist, &terms);
            continue;
        }
        Expr* p = eval_and_free(mk_fn2(SYM_Coefficient,
                        expr_copy((Expr*)value), expr_copy((Expr*)param)));
        Expr* a = tr_subst(value, param, expr_new_integer(0));
        Expr* pcond = NULL;
        int preal = reduce_value_reality(p, &pcond);
        expr_free(pcond);
        double pd = 0.0;
        if (preal == 0) {
            /* Non-real period: the k = 0 member is the only real candidate. */
            expr_free(p);
            declined = !tr_param_candidate(a, full, var, plist, &terms);
            continue;
        }
        bool have_pd = (preal == 1) && tr_to_double(p, &pd) && pd != 0.0;
        expr_free(p);
        double olo, ohi;
        if (!have_pd || !tr_offset_range(a, &olo, &ohi)) {
            expr_free(a); declined = true; break;
        }
        expr_free(a);
        double ap = fabs(pd);
        for (size_t j = 0; j < rv.n && !declined; j++) {
            /* Members a + pd k meeting [rlo, rhi] need pd k in
             * [rlo - ohi, rhi - olo]; widen by one so none is missed (each
             * candidate is conditioned exactly afterwards). */
            double klo = (rv.a[j].lo - ohi) / ap, khi = (rv.a[j].hi - olo) / ap;
            long kmin = (long)floor(klo) - 1, kmax = (long)ceil(khi) + 1;
            if (kmax < kmin || (kmax - kmin) > TRIGREGION_MAX_MEMBERS) {
                declined = true; break;
            }
            for (long kk = kmin; kk <= kmax && !declined; kk++) {
                long ks = (pd > 0) ? kk : -kk;
                Expr* cand = tr_subst(value, param, expr_new_integer((int64_t)ks));
                declined = !tr_param_candidate(cand, full, var, plist, &terms);
            }
        }
    }
    free(rv.a);
    expr_free(full);
    expr_free(plist);
    if (declined) {
        for (size_t i = 0; i < terms.n; i++) expr_free(terms.a[i]);
        free(terms.a);
        return NULL;
    }
    if (terms.n == 0) { free(terms.a); return expr_new_symbol(SYM_False); }
    Expr* out = (terms.n == 1) ? terms.a[0]
              : expr_new_function(expr_new_symbol(SYM_Or), terms.a, terms.n);
    free(terms.a);
    return eval_and_free(out);
}

static Expr* tr_canon_root(Expr* c);
static Expr* tr_cands_to_or(CandVec* cands, const Expr* var);
static Expr* tr_periodic_region_composite(const Expr* peq, const Expr* region_stmt,
                                          const Expr* var, const ReduceOpts* opts,
                                          bool* handled);

/* ------------------------------------------------------------------ *
 *  Driver                                                             *
 * ------------------------------------------------------------------ */

/* A member of a linear family a + p k with a rational shift is presented
 * over a common denominator, as the reference does: Sin[2 x + 1] == 0 gives
 * x == (-1 + Pi)/2, not -1/2 + Pi/2.  `c` adopted. */
static Expr* tr_present_linear(Expr* c) {
    if (!head_is(c, SYM_Plus)) return c;
    return eval_and_free(mk_fn1(SYM_Together, c));
}

Expr* reduce_periodic_region(const Expr* peq, const Expr* region_stmt,
                             const Expr* var, const ReduceOpts* opts) {
    if (!peq || !region_stmt || !var) return NULL;

    /* Solve the periodic equation over the Reals into its families. */
    Expr* base[3];
    base[0] = expr_copy((Expr*)peq);
    base[1] = expr_copy((Expr*)var);
    base[2] = expr_new_symbol(SYM_Reals);
    Expr* sols = eval_and_free(reduce_opts_build_solve(base, 3, opts));
    if (!head_is(sols, SYM_List)) { expr_free(sols); return NULL; }

    /* Free parameters (Cos[x] == a): the numeric enumeration below cannot
     * place a parametric offset, and dropping it as "not provably real" made
     * Reduce[Cos[x] == a && 0 < x < Pi, x, Reals] return False.  Condition each
     * member on the parameters instead. */
    {
        const Expr** ps = NULL; size_t np = 0, pcap = 0;
        tr_collect_params(peq, var, &ps, &np, &pcap);
        tr_collect_params(region_stmt, var, &ps, &np, &pcap);
        if (np > 0) {
            Expr* out = tr_periodic_region_parametric(sols, peq, region_stmt, var,
                                                      ps, np);
            free((void*)ps);
            expr_free(sols);
            return out;
        }
        free((void*)ps);
    }

    /* A non-linear argument (Sin[x^2], Cos[x^2 + 1], Sin[Sqrt[x]]): Solve's
     * x-families are non-linear in the parameter; enumerate in u = A(x). */
    {
        bool handled = false;
        Expr* out = tr_periodic_region_composite(peq, region_stmt, var, opts, &handled);
        if (handled) { expr_free(sols); return out; }
    }

    /* The full statement, for the exact re-check of every candidate. */
    Expr* full = mk_fn2(SYM_And, expr_copy((Expr*)peq),
                                 expr_copy((Expr*)region_stmt));
    /* Fresh plain symbol standing in for the family parameter C[k] (an indexed
     * C[k] is not a valid Reduce variable). */
    Expr* ksym = expr_new_symbol("$ReduceRegionK");

    CandVec cands = {0};
    bool declined = false;

    for (size_t i = 0; i < sols->data.function.arg_count && !declined; i++) {
        Expr* row = sols->data.function.args[i];
        if (!head_is(row, SYM_List) || row->data.function.arg_count != 1) {
            declined = true; break;
        }
        Expr* rule = row->data.function.args[0];
        if (!head_is(rule, SYM_Rule) || rule->data.function.arg_count != 2
            || !expr_eq(rule->data.function.args[0], var)) {
            declined = true; break;
        }
        Expr* val = rule->data.function.args[1];

        /* Peel ConditionalExpression[value, Element[param, Integers]]. */
        const Expr* value = val;
        const Expr* param = NULL;
        if (head_is(val, SYM_ConditionalExpression)
            && val->data.function.arg_count == 2) {
            value = val->data.function.args[0];
            Expr* cond = val->data.function.args[1];
            if (head_is(cond, SYM_Element) && cond->data.function.arg_count == 2
                && cond->data.function.args[1]->type == EXPR_SYMBOL
                && cond->data.function.args[1]->data.symbol.name == SYM_Integers) {
                param = cond->data.function.args[0];
            }
        }

        if (!param) {
            /* Isolated solution: verify directly against the full statement. */
            Expr* c = eval_and_free(expr_copy((Expr*)value));
            if (tr_verify(full, var, c)) cand_add(&cands, tr_present_linear(c));
            else expr_free(c);
            continue;
        }

        /* Family value = a + p*param.  period p = Coefficient[value, param];
         * offset a = value /. param -> 0. */
        Expr* p = eval_and_free(mk_fn2(SYM_Coefficient,
                        expr_copy((Expr*)value), expr_copy((Expr*)param)));
        Expr* a = tr_subst(value, param, expr_new_integer(0));
        bool period_real = tr_im_is_zero(p);
        bool offset_real = tr_im_is_zero(a);
        expr_free(p);

        if (!period_real) {
            /* Non-real period (e.g. Sinh/Exp's 2 I Pi C[k]): the only candidate
             * real member is the offset a (the k=0 member).  Verify it against
             * the full statement (which enforces the region). */
            if (offset_real) {
                Expr* c = eval_and_free(a);   /* adopts a */
                if (tr_verify(full, var, c)) cand_add(&cands, tr_present_linear(c));
                else expr_free(c);
            } else {
                expr_free(a);
            }
            continue;
        }
        expr_free(a);
        if (!offset_real) continue;   /* real period, complex offset: no members */

        /* Real period: valK = value /. param -> ksym (a plain-symbol parameter),
         * then bound k by reducing the induced constraint over the reals. */
        Expr* valK = tr_subst(value, param, expr_copy(ksym));
        Expr* constraintC = tr_subst(region_stmt, var, expr_copy(valK));
        Expr* regionC = eval_and_free(expr_new_function(
            expr_new_symbol(SYM_Reduce),
            (Expr*[]){ constraintC, expr_copy(ksym), expr_new_symbol(SYM_Reals) }, 3));

        IvlVec iv = {0};
        bool ok = tr_region_intervals(regionC, ksym, &iv);
        expr_free(regionC);
        if (!ok) { free(iv.a); expr_free(valK); declined = true; break; }

        for (size_t j = 0; j < iv.n && !declined; j++) {
            double clo = iv.a[j].lo, chi = iv.a[j].hi;
            /* Widen by one on each side so a borderline family member is never
             * missed; the exact re-check discards any that do not belong. */
            long kmin = (long)floor(clo) - 1;
            long kmax = (long)ceil(chi) + 1;
            if (kmax < kmin || (kmax - kmin) > TRIGREGION_MAX_MEMBERS) {
                declined = true; break;
            }
            for (long kk = kmin; kk <= kmax; kk++) {
                Expr* cand = tr_subst(valK, ksym, expr_new_integer((int64_t)kk));
                if (tr_verify(full, var, cand)) cand_add(&cands, tr_present_linear(cand));
                else expr_free(cand);
            }
        }
        free(iv.a);
        expr_free(valK);
    }

    expr_free(ksym);
    expr_free(full);
    expr_free(sols);

    if (declined) {
        for (size_t i = 0; i < cands.n; i++) expr_free(cands.a[i].e);
        free(cands.a);
        return NULL;
    }
    return tr_cands_to_or(&cands, var);
}

/* ================================================================== *
 *  Trig / hyperbolic INEQUALITY over a bounded region                 *
 *  (Sin[x] > 1/2 && 0 < x < 2 Pi  ->  Pi/6 < x < 5 Pi/6)              *
 * ================================================================== */

static bool is_pole_free_trig(const char* h) {
    return h == SYM_Sin || h == SYM_Cos || h == SYM_Sinh
        || h == SYM_Cosh || h == SYM_Tanh || h == SYM_Sech;
}
static bool is_pole_bearing_trig(const char* h) {
    return h == SYM_Tan || h == SYM_Cot || h == SYM_Sec
        || h == SYM_Csc || h == SYM_Coth || h == SYM_Csch;
}

/* Does `e` contain any trig/hyperbolic head over a `var`-bearing argument? */
static bool tr_has_trig_over_var(const Expr* e, const Expr* var) {
    if (!e || e->type != EXPR_FUNCTION) return false;
    const Expr* h = e->data.function.head;
    if (h->type == EXPR_SYMBOL && e->data.function.arg_count == 1) {
        const char* hn = h->data.symbol.name;
        if ((is_pole_free_trig(hn) || is_pole_bearing_trig(hn))
            && tr_contains_var(e->data.function.args[0], var))
            return true;
    }
    for (size_t i = 0; i < e->data.function.arg_count; i++)
        if (tr_has_trig_over_var(e->data.function.args[i], var)) return true;
    return false;
}

/* Any pole-bearing trig head over `var`? (Tan/Cot/Sec/Csc/Coth/Csch.) */
static bool tr_has_pole_bearing(const Expr* e, const Expr* var) {
    if (!e || e->type != EXPR_FUNCTION) return false;
    const Expr* h = e->data.function.head;
    if (h->type == EXPR_SYMBOL && e->data.function.arg_count == 1
        && is_pole_bearing_trig(h->data.symbol.name)
        && tr_contains_var(e->data.function.args[0], var))
        return true;
    for (size_t i = 0; i < e->data.function.arg_count; i++)
        if (tr_has_pole_bearing(e->data.function.args[i], var)) return true;
    return false;
}

/* A binary relation atom (Less/…/Equal/Unequal) — its residual arg0-arg1. */
static bool is_rel_atom(const Expr* a) {
    if (!a || a->type != EXPR_FUNCTION || a->data.function.arg_count != 2
        || a->data.function.head->type != EXPR_SYMBOL) return false;
    const char* h = a->data.function.head->data.symbol.name;
    return h == SYM_Less || h == SYM_LessEqual || h == SYM_Greater
        || h == SYM_GreaterEqual || h == SYM_Equal || h == SYM_Unequal;
}

static Expr* rel_residual(const Expr* atom) {
    return eval_and_free(mk_fn2(SYM_Plus,
        expr_copy(atom->data.function.args[0]),
        expr_new_function(expr_new_symbol(SYM_Times),
            (Expr*[]){ expr_new_integer(-1),
                       expr_copy(atom->data.function.args[1]) }, 2)));
}

/* ---- exact bounded-interval parsing of a Reduce[…, var, Reals] region --- */

typedef struct { Expr* lo; Expr* hi; } EIvl;   /* owned */
typedef struct { EIvl* a; size_t n, cap; } EIvlVec;

static void eivl_push(EIvlVec* v, Expr* lo, Expr* hi) {
    if (v->n == v->cap) {
        v->cap = v->cap ? v->cap * 2 : 4;
        v->a = (EIvl*)realloc(v->a, v->cap * sizeof(EIvl));
    }
    v->a[v->n].lo = lo; v->a[v->n].hi = hi; v->n++;
}

/* Read the (borrowed) lower/upper bound Exprs a single atom places on `var`. */
static bool tr_atom_exact_bound(const Expr* atom, const Expr* var,
                                const Expr** lo, const Expr** hi) {
    if (head_is(atom, SYM_Inequality) && atom->data.function.arg_count == 5) {
        if (!expr_eq(atom->data.function.args[2], var)) return false;
        *lo = atom->data.function.args[0];
        *hi = atom->data.function.args[4];
        return true;
    }
    if (!is_rel_atom(atom)) return false;
    const char* h = atom->data.function.head->data.symbol.name;
    const Expr* L = atom->data.function.args[0];
    const Expr* R = atom->data.function.args[1];
    bool kL = expr_eq(L, var), kR = expr_eq(R, var);
    if (kL == kR) return false;
    const Expr* b = kL ? R : L;
    /* Orientation: with var on the left, `<`/`<=` bound above and `>`/`>=`
     * below; with var on the right the roles flip. */
    bool upper = kL ? (h == SYM_Less || h == SYM_LessEqual)
                    : (h == SYM_Greater || h == SYM_GreaterEqual);
    bool lower = kL ? (h == SYM_Greater || h == SYM_GreaterEqual)
                    : (h == SYM_Less || h == SYM_LessEqual);
    if (h == SYM_Equal) { *lo = b; *hi = b; return true; }
    if (upper) { *hi = b; return true; }
    if (lower) { *lo = b; return true; }
    return false;   /* Unequal or unhandled */
}

/* Keep the tighter of two lower bounds (larger value); NULL means "unset". */
static const Expr* tighter_lo(const Expr* cur, const Expr* cand) {
    if (!cand) return cur;
    if (!cur) return cand;
    double dc, dn;
    if (tr_to_double(cand, &dn) && tr_to_double(cur, &dc) && dn > dc) return cand;
    return cur;
}
static const Expr* tighter_hi(const Expr* cur, const Expr* cand) {
    if (!cand) return cur;
    if (!cur) return cand;
    double dc, dn;
    if (tr_to_double(cand, &dn) && tr_to_double(cur, &dc) && dn < dc) return cand;
    return cur;
}

/* Tighten (*lo,*hi) with a conjunctive region (a lone atom or And of atoms). */
static bool tr_conj_exact(const Expr* region, const Expr* var,
                          const Expr** lo, const Expr** hi) {
    bool is_and = head_is(region, SYM_And);
    size_t n = is_and ? region->data.function.arg_count : 1;
    for (size_t i = 0; i < n; i++) {
        const Expr* atom = is_and ? region->data.function.args[i] : region;
        const Expr *alo = NULL, *ahi = NULL;
        if (!tr_atom_exact_bound(atom, var, &alo, &ahi)) return false;
        *lo = tighter_lo(*lo, alo);
        *hi = tighter_hi(*hi, ahi);
    }
    return (*lo != NULL && *hi != NULL);
}

/* Parse a Reduce region into bounded exact intervals.  false => decline. */
static bool tr_region_exact(const Expr* region, const Expr* var, EIvlVec* out) {
    if (is_true_sym(region))  return false;   /* unbounded */
    if (is_false_sym(region)) return true;    /* empty */
    if (head_is(region, SYM_Or)) {
        for (size_t i = 0; i < region->data.function.arg_count; i++)
            if (!tr_region_exact(region->data.function.args[i], var, out))
                return false;
        return true;
    }
    const Expr *lo = NULL, *hi = NULL;
    if (!tr_conj_exact(region, var, &lo, &hi)) return false;
    double dlo, dhi;
    if (!tr_to_double(lo, &dlo) || !tr_to_double(hi, &dhi)) return false;
    eivl_push(out, expr_copy((Expr*)lo), expr_copy((Expr*)hi));
    return true;
}

/* Collect the real zeros of `residual` strictly inside (lo,hi) into `out`.
 * false => Solve declined (caller declines the whole problem). */
static bool tr_collect_zeros(const Expr* residual, const Expr* var,
                             double lo, double hi, const ReduceOpts* opts,
                             CandVec* out) {
    Expr* base[3];
    base[0] = mk_fn2(SYM_Equal, expr_copy((Expr*)residual), expr_new_integer(0));
    base[1] = expr_copy((Expr*)var);
    base[2] = expr_new_symbol(SYM_Reals);
    Expr* sols = eval_and_free(reduce_opts_build_solve(base, 3, opts));
    if (!head_is(sols, SYM_List)) { expr_free(sols); return false; }

    bool ok = true;
    for (size_t i = 0; i < sols->data.function.arg_count && ok; i++) {
        Expr* row = sols->data.function.args[i];
        if (!head_is(row, SYM_List) || row->data.function.arg_count != 1) continue;
        Expr* rule = row->data.function.args[0];
        if (!head_is(rule, SYM_Rule) || rule->data.function.arg_count != 2
            || !expr_eq(rule->data.function.args[0], var)) continue;
        Expr* val = rule->data.function.args[1];
        const Expr* value = val;
        const Expr* param = NULL;
        if (head_is(val, SYM_ConditionalExpression)
            && val->data.function.arg_count == 2) {
            value = val->data.function.args[0];
            Expr* cond = val->data.function.args[1];
            if (head_is(cond, SYM_Element) && cond->data.function.arg_count == 2
                && cond->data.function.args[1]->type == EXPR_SYMBOL
                && cond->data.function.args[1]->data.symbol.name == SYM_Integers)
                param = cond->data.function.args[0];
        }
        if (!param) {                       /* isolated root */
            double d;
            if (tr_to_double(value, &d) && d > lo && d < hi)
                cand_add(out, eval_and_free(expr_copy((Expr*)value)));
            continue;
        }
        Expr* p = eval_and_free(mk_fn2(SYM_Coefficient,
                        expr_copy((Expr*)value), expr_copy((Expr*)param)));
        Expr* a = tr_subst(value, param, expr_new_integer(0));
        /* N[·] returns a plain real only for a real value (a complex period or
         * offset -- e.g. Sinh/Exp's 2 I Pi -- yields a Complex head), so the
         * numeric test doubles as the reality test without a zero_test call. */
        double dp, da;
        bool prd = tr_to_double(p, &dp) && dp != 0.0;   /* real nonzero period */
        bool ard = tr_to_double(a, &da);                /* real offset         */
        expr_free(p);
        if (!prd) {                          /* non-real period: k=0 member */
            if (ard && da > lo && da < hi) cand_add(out, a);
            else expr_free(a);
            continue;
        }
        expr_free(a);
        if (!ard) continue;
        /* real period dp, offset da: enumerate integers with member in (lo,hi). */
        double t0 = (lo - da) / dp, t1 = (hi - da) / dp;
        long kmin = (long)floor(t0 < t1 ? t0 : t1) - 1;
        long kmax = (long)ceil(t0 < t1 ? t1 : t0) + 1;
        if (kmax < kmin || (kmax - kmin) > TRIGREGION_MAX_MEMBERS) { ok = false; break; }
        for (long kk = kmin; kk <= kmax; kk++) {
            Expr* m = tr_subst(value, param, expr_new_integer((int64_t)kk));
            double dm;
            if (tr_to_double(m, &dm) && dm > lo && dm < hi) cand_add(out, m);
            else expr_free(m);
        }
    }
    expr_free(sols);
    return ok;
}

/* Statement true at the exact point `pt`? */
static bool tr_stmt_true_at(const Expr* stmt, const Expr* var, const Expr* pt) {
    return tr_verify(stmt, var, pt);
}
/* Statement true at the machine point `x`? */
static bool tr_stmt_true_at_num(const Expr* stmt, const Expr* var, double x) {
    Expr* px = expr_new_real(x);
    bool ok = tr_verify(stmt, var, px);
    expr_free(px);
    return ok;
}

typedef struct { Expr* lo; bool lo_cl; Expr* hi; bool hi_cl; double key; } OutIvl;

Expr* reduce_trig_ineq_region(const Expr* conj, const Expr* var,
                              const ReduceOpts* opts) {
    if (!head_is(conj, SYM_And) || conj->data.function.arg_count < 2) return NULL;
    size_t na = conj->data.function.arg_count;

    /* Partition atoms into trig (over var) and non-trig; require at least one
     * trig atom, and reject any pole-bearing head over var. */
    const Expr** trig = (const Expr**)malloc(na * sizeof(Expr*));
    Expr** nontrig = (Expr**)malloc(na * sizeof(Expr*));
    size_t ntrig = 0, nnt = 0;
    bool bad = false;
    for (size_t i = 0; i < na; i++) {
        const Expr* atom = conj->data.function.args[i];
        if (tr_has_pole_bearing(atom, var)) { bad = true; break; }
        if (is_rel_atom(atom) && tr_has_trig_over_var(atom, var))
            trig[ntrig++] = atom;
        else
            nontrig[nnt++] = expr_copy((Expr*)atom);
    }
    if (bad || ntrig == 0 || nnt == 0) {
        for (size_t i = 0; i < nnt; i++) expr_free(nontrig[i]);
        free(trig); free(nontrig);
        return NULL;
    }

    /* Bounded feasible intervals from the non-trig atoms. */
    Expr* ntconj = (nnt == 1) ? nontrig[0]
                 : expr_new_function(expr_new_symbol(SYM_And),
                                     nontrig, nnt);   /* adopts nontrig[] */
    free(nontrig);
    Expr* region = eval_and_free(expr_new_function(expr_new_symbol(SYM_Reduce),
        (Expr*[]){ ntconj, expr_copy((Expr*)var), expr_new_symbol(SYM_Reals) }, 3));
    EIvlVec box = {0};
    bool ok = tr_region_exact(region, var, &box);
    expr_free(region);
    if (!ok) {
        for (size_t i = 0; i < box.n; i++) { expr_free(box.a[i].lo); expr_free(box.a[i].hi); }
        free(box.a); free(trig);
        return NULL;
    }

    OutIvl* outs = NULL; size_t nouts = 0, capouts = 0;
    bool declined = false;

    for (size_t bi = 0; bi < box.n && !declined; bi++) {
        double lo, hi;
        if (!tr_to_double(box.a[bi].lo, &lo) || !tr_to_double(box.a[bi].hi, &hi)
            || !(lo < hi)) { declined = true; break; }

        /* Interior critical points: zeros of every trig atom in (lo,hi). */
        CandVec zeros = {0};
        for (size_t t = 0; t < ntrig && !declined; t++) {
            Expr* resid = rel_residual(trig[t]);
            if (!tr_collect_zeros(resid, var, lo, hi, opts, &zeros)) declined = true;
            expr_free(resid);
        }
        if (declined) { for (size_t i=0;i<zeros.n;i++) expr_free(zeros.a[i].e); free(zeros.a); break; }
        qsort(zeros.a, zeros.n, sizeof(Cand), cand_cmp);

        /* Nodes: lo, sorted distinct interior zeros, hi. */
        size_t M = zeros.n + 2;
        Expr** pts = (Expr**)malloc(M * sizeof(Expr*));
        double* keys = (double*)malloc(M * sizeof(double));
        size_t m = 0;
        pts[m] = expr_copy(box.a[bi].lo); keys[m] = lo; m++;
        for (size_t i = 0; i < zeros.n; i++) {
            if (m > 1 && zeros.a[i].key - keys[m-1] < 1e-9) { expr_free(zeros.a[i].e); continue; }
            pts[m] = zeros.a[i].e; keys[m] = zeros.a[i].key; m++;   /* adopt */
        }
        pts[m] = expr_copy(box.a[bi].hi); keys[m] = hi; m++;
        free(zeros.a);   /* Expr*s adopted into pts[] or freed above */

        /* Walk cells point(0),open(0,1),point(1),…,point(m-1); merge true runs. */
        bool in_run = false;
        Expr* rlo = NULL; bool rlo_cl = false; double rlo_key = 0;
        bool last_pt = false; size_t last_i = 0;
        size_t ncells = 2 * m - 1;
        for (size_t c = 0; c < ncells; c++) {
            bool is_pt = (c % 2 == 0);
            size_t i = c / 2;
            bool t;
            if (is_pt) t = tr_stmt_true_at(conj, var, pts[i]);
            else       t = tr_stmt_true_at_num(conj, var, (keys[i] + keys[i+1]) / 2.0);
            if (t) {
                if (!in_run) {
                    in_run = true;
                    rlo = is_pt ? pts[i] : pts[i];
                    rlo_cl = is_pt;
                    rlo_key = keys[i];
                }
                last_pt = is_pt; last_i = i;
            } else if (in_run) {
                Expr* rhi = last_pt ? pts[last_i] : pts[last_i + 1];
                bool rhi_cl = last_pt;
                if (nouts == capouts) {
                    capouts = capouts ? capouts * 2 : 8;
                    outs = (OutIvl*)realloc(outs, capouts * sizeof(OutIvl));
                }
                outs[nouts].lo = expr_copy(rlo); outs[nouts].lo_cl = rlo_cl;
                outs[nouts].hi = expr_copy(rhi); outs[nouts].hi_cl = rhi_cl;
                outs[nouts].key = rlo_key; nouts++;
                in_run = false;
            }
        }
        if (in_run) {
            Expr* rhi = last_pt ? pts[last_i] : pts[last_i + 1];
            bool rhi_cl = last_pt;
            if (nouts == capouts) {
                capouts = capouts ? capouts * 2 : 8;
                outs = (OutIvl*)realloc(outs, capouts * sizeof(OutIvl));
            }
            outs[nouts].lo = expr_copy(rlo); outs[nouts].lo_cl = rlo_cl;
            outs[nouts].hi = expr_copy(rhi); outs[nouts].hi_cl = rhi_cl;
            outs[nouts].key = rlo_key; nouts++;
        }
        for (size_t i = 0; i < m; i++) expr_free(pts[i]);
        free(pts); free(keys);
    }

    for (size_t i = 0; i < box.n; i++) { expr_free(box.a[i].lo); expr_free(box.a[i].hi); }
    free(box.a); free(trig);

    if (declined) {
        for (size_t i = 0; i < nouts; i++) { expr_free(outs[i].lo); expr_free(outs[i].hi); }
        free(outs);
        return NULL;
    }
    if (nouts == 0) { free(outs); return expr_new_symbol(SYM_False); }

    /* Sort by left endpoint and render each piece. */
    for (size_t i = 1; i < nouts; i++) {          /* small n: insertion sort */
        OutIvl v = outs[i]; size_t j = i;
        while (j > 0 && outs[j-1].key > v.key) { outs[j] = outs[j-1]; j--; }
        outs[j] = v;
    }
    Expr** terms = (Expr**)malloc(nouts * sizeof(Expr*));
    for (size_t i = 0; i < nouts; i++) {
        double klo, khi;
        bool point = tr_to_double(outs[i].lo, &klo) && tr_to_double(outs[i].hi, &khi)
                     && outs[i].lo_cl && outs[i].hi_cl && (khi - klo) < 1e-9;
        if (point) {
            terms[i] = mk_fn2(SYM_Equal, expr_copy((Expr*)var), outs[i].lo);
            expr_free(outs[i].hi);
        } else {
            terms[i] = expr_new_function(expr_new_symbol(SYM_Inequality),
                (Expr*[]){ outs[i].lo,
                           expr_new_symbol(outs[i].lo_cl ? SYM_LessEqual : SYM_Less),
                           expr_copy((Expr*)var),
                           expr_new_symbol(outs[i].hi_cl ? SYM_LessEqual : SYM_Less),
                           outs[i].hi }, 5);
        }
    }
    free(outs);
    Expr* result = (nouts == 1) ? terms[0]
                 : expr_new_function(expr_new_symbol(SYM_Or), terms, nouts);
    free(terms);
    return eval_and_free(result);
}

/* ------------------------------------------------------------------ *
 *  Root presentation: canonical radical form + canonical order        *
 * ------------------------------------------------------------------ */

/* Integer `m` (Integer/BigInt), returned as its largest perfect n-th power
 * root factor: m = f^n * s with s n-th-power free.  Read off the evaluator's
 * own radical simplification (Power[8, 1/2] -> 2 Sqrt[2]).  Owned f. */
static Expr* tr_pow_factor(const Expr* m, int64_t n) {
    Expr* r = eval_and_free(mk_fn2(SYM_Power, expr_copy((Expr*)m),
        expr_new_function(expr_new_symbol(SYM_Rational),
            (Expr*[]){ expr_new_integer(1), expr_new_integer(n) }, 2)));
    Expr* f = NULL;
    if (expr_is_integer_like(r)) f = expr_copy(r);
    else if (head_is(r, SYM_Times) && r->data.function.arg_count == 2
             && expr_is_integer_like(r->data.function.args[0])
             && head_is(r->data.function.args[1], SYM_Power))
        f = expr_copy(r->data.function.args[0]);
    else f = expr_new_integer(1);
    expr_free(r);
    return f;
}

/* Present a real root in the canonical radical form `s Power[B, 1/n]`: the
 * rational coefficient goes under the radical and only perfect n-th powers of
 * the radicand's rational content stay outside -- Sqrt[8 Pi]/2 -> Sqrt[2 Pi],
 * Sqrt[-8 (2 - 3 Pi)]/4 -> Sqrt[(-2 + 3 Pi)/2], Sqrt[32 Pi]/2 -> 2 Sqrt[2 Pi].
 * Polynomial root formulas (the quadratic formula's Sqrt[b^2 - 4ac]/(2a))
 * otherwise leave a value whose form depends on the route that produced it.
 * Any other shape is returned unchanged; so is a rewrite that does not agree
 * numerically with the input (a safety net, never expected to fire).
 * `c` is adopted. */
static Expr* tr_canon_root(Expr* c) {
    const Expr* coef = NULL;
    const Expr* pw = c;
    if (head_is(c, SYM_Times) && c->data.function.arg_count == 2
        && (expr_is_integer_like(c->data.function.args[0])
            || head_is(c->data.function.args[0], SYM_Rational))) {
        coef = c->data.function.args[0];
        pw = c->data.function.args[1];
    }
    if (!head_is(pw, SYM_Power) || pw->data.function.arg_count != 2) return c;
    const Expr* ex = pw->data.function.args[1];
    if (!head_is(ex, SYM_Rational)
        || ex->data.function.args[0]->type != EXPR_INTEGER
        || ex->data.function.args[0]->data.integer != 1
        || ex->data.function.args[1]->type != EXPR_INTEGER) return c;
    int64_t n = ex->data.function.args[1]->data.integer;
    const Expr* B = pw->data.function.args[0];
    double cd, bd;
    if (n < 2 || !tr_to_double(c, &cd) || !tr_to_double(B, &bd) || bd <= 0.0)
        return c;

    /* B2 = Together[|coef|^n B]; sign kept outside. */
    bool neg = false;
    Expr* acoef = coef ? eval_and_free(mk_fn1(SYM_Abs, expr_copy((Expr*)coef)))
                       : expr_new_integer(1);
    if (coef) {
        double k;
        if (tr_to_double(coef, &k)) neg = (k < 0);
    }
    Expr* B2 = eval_and_free(mk_fn1(SYM_Together, mk_fn2(SYM_Times,
        mk_fn2(SYM_Power, acoef, expr_new_integer(n)), expr_copy((Expr*)B))));

    /* Split B2 = q * rest with q its rational content. */
    Expr* q;
    Expr* rest;
    if (head_is(B2, SYM_Times) && B2->data.function.arg_count >= 2
        && (expr_is_integer_like(B2->data.function.args[0])
            || head_is(B2->data.function.args[0], SYM_Rational))) {
        q = expr_copy(B2->data.function.args[0]);
        rest = eval_and_free(mk_fn2(SYM_Times, expr_copy(B2),
                    mk_fn2(SYM_Power, expr_copy(q), expr_new_integer(-1))));
    } else {
        q = expr_new_integer(1);
        rest = expr_copy(B2);
    }
    expr_free(B2);
    Expr* qn = eval_and_free(mk_fn1(SYM_Numerator, expr_copy(q)));
    Expr* qd = eval_and_free(mk_fn1(SYM_Denominator, q));
    Expr* fn = tr_pow_factor(qn, n);
    Expr* fd = tr_pow_factor(qd, n);
    /* inner = (qn / fn^n) / (qd / fd^n) * rest;  out = +-(fn/fd) inner^(1/n) */
    Expr* inner = mk_fn2(SYM_Times,
        mk_fn2(SYM_Times, qn, mk_fn2(SYM_Power, expr_copy(fn), expr_new_integer(-n))),
        mk_fn2(SYM_Times,
               mk_fn2(SYM_Power, qd, expr_new_integer(-1)),
               mk_fn2(SYM_Times, mk_fn2(SYM_Power, expr_copy(fd), expr_new_integer(n)),
                      rest)));
    Expr* rad = mk_fn2(SYM_Power, inner,
        expr_new_function(expr_new_symbol(SYM_Rational),
            (Expr*[]){ expr_new_integer(1), expr_new_integer(n) }, 2));
    Expr* scale = mk_fn2(SYM_Times, fn, mk_fn2(SYM_Power, fd, expr_new_integer(-1)));
    if (neg) scale = mk_fn2(SYM_Times, expr_new_integer(-1), scale);
    Expr* out = eval_and_free(mk_fn2(SYM_Times, scale, rad));

    double od;
    if (!tr_to_double(out, &od)
        || fabs(od - cd) > 1e-12 * (fabs(cd) > 1.0 ? fabs(cd) : 1.0)) {
        expr_free(out);
        return c;
    }
    expr_free(c);
    return out;
}

/* The candidates as `var == c1 || var == c2 || ...` in Sort's canonical
 * order (the reference orders a finite root set canonically, not by value:
 * x == 0 || x == -Pi || x == Pi).  Consumes the candidate Exprs. */
static Expr* tr_cands_to_or(CandVec* cands, const Expr* var) {
    if (cands->n == 0) { free(cands->a); cands->a = NULL; return expr_new_symbol(SYM_False); }
    Expr** es = (Expr**)malloc(cands->n * sizeof(Expr*));
    for (size_t i = 0; i < cands->n; i++) es[i] = cands->a[i].e;
    size_t n = cands->n;
    free(cands->a);
    cands->a = NULL; cands->n = cands->cap = 0;
    Expr* lst = expr_new_function(expr_new_symbol(SYM_List), es, n);
    free(es);
    Expr* sorted = eval_and_free(mk_fn1(SYM_Sort, lst));
    if (!head_is(sorted, SYM_List)) {   /* cannot happen; keep it sound */
        expr_free(sorted);
        return NULL;
    }
    size_t m = sorted->data.function.arg_count;
    Expr** terms = (Expr**)malloc((m ? m : 1) * sizeof(Expr*));
    for (size_t i = 0; i < m; i++)
        terms[i] = mk_fn2(SYM_Equal, expr_copy((Expr*)var),
                          expr_copy(sorted->data.function.args[i]));
    expr_free(sorted);
    Expr* out = (m == 1) ? terms[0]
              : expr_new_function(expr_new_symbol(SYM_Or), terms, m);
    free(terms);
    return eval_and_free(out);
}

/* ------------------------------------------------------------------ *
 *  Composite argument: f[A(x)] == c with A non-linear in x            *
 *  (Sin[x^2] == 0 && 0 <= x <= 5)                                      *
 * ------------------------------------------------------------------ */

static bool tr_is_periodic_head(const char* h) {
    return is_pole_free_trig(h) || is_pole_bearing_trig(h)
        || h == SYM_Coth || h == SYM_Csch;
}

/* Find the single var-bearing argument A shared by every periodic head over
 * `var` in `e`.  false when two such heads have different arguments. */
static bool tr_kernel_arg(const Expr* e, const Expr* var, const Expr** A) {
    if (!e || e->type != EXPR_FUNCTION) return true;
    const Expr* h = e->data.function.head;
    if (h->type == EXPR_SYMBOL && e->data.function.arg_count == 1
        && tr_is_periodic_head(h->data.symbol.name)
        && tr_contains_var(e->data.function.args[0], var)) {
        const Expr* a = e->data.function.args[0];
        if (*A && !expr_eq(*A, a)) return false;
        *A = a;
    }
    for (size_t i = 0; i < e->data.function.arg_count; i++)
        if (!tr_kernel_arg(e->data.function.args[i], var, A)) return false;
    return true;
}

/* Parse a Reduce[..., var, Reals] region into intervals whose sides may be
 * infinite (a missing bound is +-Infinity): the image of an unbounded piece
 * under A can still be bounded (1/x on x >= 1).  Owned Exprs in `out`.
 * false => an atom that is not a plain bound on var. */
static bool tr_region_pieces(const Expr* region, const Expr* var, EIvlVec* out) {
    if (is_false_sym(region)) return true;
    if (is_true_sym(region)) {
        eivl_push(out, eval_and_free(mk_fn2(SYM_Times, expr_new_integer(-1),
                                            expr_new_symbol(SYM_Infinity))),
                  expr_new_symbol(SYM_Infinity));
        return true;
    }
    if (head_is(region, SYM_Or)) {
        for (size_t i = 0; i < region->data.function.arg_count; i++)
            if (!tr_region_pieces(region->data.function.args[i], var, out))
                return false;
        return true;
    }
    bool is_and = head_is(region, SYM_And);
    size_t n = is_and ? region->data.function.arg_count : 1;
    const Expr *lo = NULL, *hi = NULL;
    for (size_t i = 0; i < n; i++) {
        const Expr* atom = is_and ? region->data.function.args[i] : region;
        const Expr *alo = NULL, *ahi = NULL;
        if (!tr_atom_exact_bound(atom, var, &alo, &ahi)) return false;
        lo = tighter_lo(lo, alo);
        hi = tighter_hi(hi, ahi);
    }
    eivl_push(out,
        lo ? expr_copy((Expr*)lo)
           : eval_and_free(mk_fn2(SYM_Times, expr_new_integer(-1),
                                  expr_new_symbol(SYM_Infinity))),
        hi ? expr_copy((Expr*)hi) : expr_new_symbol(SYM_Infinity));
    return true;
}

/* Enclosure [*lo, *hi] of A over the interval [a, b] by interval arithmetic
 * (A /. var -> Interval[{a, b}]).  false when the image is not a finite
 * Interval (a pole, a domain edge the interval code leaves unevaluated). */
static bool tr_image_enclosure(const Expr* A, const Expr* var,
                               const Expr* a, const Expr* b,
                               double* lo, double* hi) {
    Expr* ivl = mk_fn1(SYM_Interval, mk_fn2(SYM_List, expr_copy((Expr*)a),
                                                     expr_copy((Expr*)b)));
    Expr* img = tr_subst(A, var, eval_and_free(ivl));
    bool ok = head_is(img, SYM_Interval) && img->data.function.arg_count >= 1;
    bool first = true;
    for (size_t i = 0; ok && i < img->data.function.arg_count; i++) {
        const Expr* p = img->data.function.args[i];
        double pl, ph;
        if (!head_is(p, SYM_List) || p->data.function.arg_count != 2
            || !tr_to_double(p->data.function.args[0], &pl)
            || !tr_to_double(p->data.function.args[1], &ph)) { ok = false; break; }
        if (first || pl < *lo) *lo = pl;
        if (first || ph > *hi) *hi = ph;
        first = false;
    }
    expr_free(img);
    return ok;
}

/* Add the roots of `A == uk && region_stmt` (over the Reals) to `cands`.
 * The per-member equation has no periodic head, so Reduce decides it with its
 * algebraic / elementary engines, and returns exactly the real roots in the
 * region -- the inverse branches of A meeting the level set uk.  false =>
 * Reduce did not return a finite point set (decline). */
static bool tr_member_roots(const Expr* A, const Expr* uk, const Expr* region_stmt,
                            const Expr* var, CandVec* cands) {
    Expr* sys = mk_fn2(SYM_And, mk_fn2(SYM_Equal, expr_copy((Expr*)A), expr_copy((Expr*)uk)),
                       expr_copy((Expr*)region_stmt));
    Expr* r = eval_and_free(expr_new_function(expr_new_symbol(SYM_Reduce),
        (Expr*[]){ sys, expr_copy((Expr*)var), expr_new_symbol(SYM_Reals) }, 3));
    bool ok = true;
    if (is_false_sym(r)) { expr_free(r); return true; }
    size_t n = head_is(r, SYM_Or) ? r->data.function.arg_count : 1;
    for (size_t i = 0; i < n && ok; i++) {
        const Expr* t = head_is(r, SYM_Or) ? r->data.function.args[i] : r;
        if (!head_is(t, SYM_Equal) || t->data.function.arg_count != 2
            || !expr_eq(t->data.function.args[0], var)
            || tr_contains_var(t->data.function.args[1], var)) { ok = false; break; }
        Expr* c = expr_copy(t->data.function.args[1]);
        /* Sanity: A(c) - uk must not be provably non-zero. */
        Expr* d = tr_subst(A, var, expr_copy(c));
        Expr* diff = eval_and_free(mk_fn2(SYM_Plus, d,
            mk_fn2(SYM_Times, expr_new_integer(-1), expr_copy((Expr*)uk))));
        bool bad = (zero_test_decide(diff) == ZERO_TEST_FALSE);
        expr_free(diff);
        if (bad) { expr_free(c); ok = false; break; }
        cand_add(cands, tr_canon_root(c));
    }
    expr_free(r);
    return ok;
}

/* Reduce[peq && region_stmt, var, Reals] for peq = F(A(var)), every periodic
 * head of which has the same argument A, non-linear in var.
 *
 * Solve's x-families for such an equation are non-linear in the family
 * parameter (x -> Sqrt[Pi + 2 Pi C[1]] with C[1] >= 0), which the linear
 * enumeration below cannot bound; it used to take them for isolated values,
 * fail their re-check and answer a WRONG False.  Instead work in u = A(x):
 *   1. solve F(u) == 0 over the Reals into the LINEAR families u = a + p k;
 *   2. enclose A's image of the region by interval arithmetic -> [U0, U1],
 *      which bounds k (widened by one each side);
 *   3. for each member u_k, Reduce[A == u_k && region, var, Reals] returns the
 *      roots -- one per monotone branch of A crossing the level u_k.
 * *handled is false when the shape does not apply (linear A, two different
 * arguments, a var outside the periodic heads); then the caller continues.
 * NULL with *handled = true is a decline (leave unevaluated). */
static Expr* tr_periodic_region_composite(const Expr* peq, const Expr* region_stmt,
                                          const Expr* var, const ReduceOpts* opts,
                                          bool* handled) {
    *handled = false;
    const Expr* A = NULL;
    if (!tr_kernel_arg(peq, var, &A) || !A) return NULL;
    /* Linear A: the direct family enumeration handles it. */
    Expr* dA = eval_and_free(mk_fn2(SYM_D, expr_copy((Expr*)A), expr_copy((Expr*)var)));
    bool linear = !tr_contains_var(dA, var);
    expr_free(dA);
    if (linear) return NULL;

    Expr* usym = expr_new_symbol("$ReduceRegionU");
    Expr* peq_u = eval_and_free(mk_fn2(SYM_ReplaceAll, expr_copy((Expr*)peq),
                                       mk_fn2(SYM_Rule, expr_copy((Expr*)A), expr_copy(usym))));
    if (tr_contains_var(peq_u, var)) {        /* var also outside the kernel */
        expr_free(peq_u); expr_free(usym);
        return NULL;
    }
    *handled = true;

    /* Region pieces over var and the image enclosure of each. */
    Expr* regionX = eval_and_free(expr_new_function(expr_new_symbol(SYM_Reduce),
        (Expr*[]){ expr_copy((Expr*)region_stmt), expr_copy((Expr*)var),
                   expr_new_symbol(SYM_Reals) }, 3));
    EIvlVec pieces = {0};
    bool ok = tr_region_pieces(regionX, var, &pieces);
    expr_free(regionX);
    Ivl* imgs = ok && pieces.n ? (Ivl*)malloc(pieces.n * sizeof(Ivl)) : NULL;
    for (size_t i = 0; ok && i < pieces.n; i++)
        ok = tr_image_enclosure(A, var, pieces.a[i].lo, pieces.a[i].hi,
                                &imgs[i].lo, &imgs[i].hi);
    size_t npieces = pieces.n;
    for (size_t i = 0; i < pieces.n; i++) {
        expr_free(pieces.a[i].lo); expr_free(pieces.a[i].hi);
    }
    free(pieces.a);
    if (!ok) { free(imgs); expr_free(peq_u); expr_free(usym); return NULL; }

    /* The u-families. */
    Expr* base[3] = { peq_u, expr_copy(usym), expr_new_symbol(SYM_Reals) };
    Expr* sols = eval_and_free(reduce_opts_build_solve(base, 3, opts));
    if (!head_is(sols, SYM_List)) {
        expr_free(sols); free(imgs); expr_free(usym);
        return NULL;
    }

    CandVec cands = {0};
    bool declined = false;
    for (size_t i = 0; i < sols->data.function.arg_count && !declined; i++) {
        const Expr* row = sols->data.function.args[i];
        if (!head_is(row, SYM_List) || row->data.function.arg_count != 1
            || !head_is(row->data.function.args[0], SYM_Rule)
            || !expr_eq(row->data.function.args[0]->data.function.args[0], usym)) {
            declined = true; break;
        }
        const Expr* val = row->data.function.args[0]->data.function.args[1];
        const Expr* value = val;
        const Expr* param = NULL;
        if (head_is(val, SYM_ConditionalExpression) && val->data.function.arg_count == 2) {
            const Expr* cond = val->data.function.args[1];
            if (!(head_is(cond, SYM_Element) && cond->data.function.arg_count == 2
                  && cond->data.function.args[1]->type == EXPR_SYMBOL
                  && cond->data.function.args[1]->data.symbol.name == SYM_Integers)) {
                declined = true; break;
            }
            value = val->data.function.args[0];
            param = cond->data.function.args[0];
        }
        if (!param) {                          /* an isolated level u0 */
            if (!tr_im_is_zero(value)) continue;
            declined = !tr_member_roots(A, value, region_stmt, var, &cands);
            continue;
        }
        /* value = a + p param, linear in the parameter. */
        Expr* p = eval_and_free(mk_fn2(SYM_Coefficient,
                        expr_copy((Expr*)value), expr_copy((Expr*)param)));
        Expr* a = tr_subst(value, param, expr_new_integer(0));
        Expr* chk = eval_and_free(mk_fn1(SYM_Expand, mk_fn2(SYM_Plus,
            expr_copy((Expr*)value),
            mk_fn2(SYM_Times, expr_new_integer(-1),
                   mk_fn2(SYM_Plus, expr_copy(a),
                          mk_fn2(SYM_Times, expr_copy(p), expr_copy((Expr*)param)))))));
        bool lin = (zero_test_decide(chk) == ZERO_TEST_TRUE);
        expr_free(chk);
        bool preal = lin && tr_im_is_zero(p);
        bool areal = lin && tr_im_is_zero(a);
        double pd = 0.0, ad = 0.0;
        if (!lin) { expr_free(p); expr_free(a); declined = true; break; }
        if (!preal) {
            /* Non-real period (Sinh, Exp): only the k = 0 member can be real. */
            expr_free(p);
            if (areal) declined = !tr_member_roots(A, a, region_stmt, var, &cands);
            expr_free(a);
            continue;
        }
        bool num = areal && tr_to_double(p, &pd) && pd != 0.0 && tr_to_double(a, &ad);
        expr_free(p); expr_free(a);
        if (!areal) continue;                  /* real period, complex offset */
        if (!num) { declined = true; break; }
        for (size_t j = 0; j < npieces && !declined; j++) {
            double k0 = (imgs[j].lo - ad) / pd, k1 = (imgs[j].hi - ad) / pd;
            if (k0 > k1) { double t = k0; k0 = k1; k1 = t; }
            /* Widen by one so no borderline member is lost to rounding; a
             * member outside the image simply has no root in the region. */
            int64_t kmin = (int64_t)floor(k0) - 1, kmax = (int64_t)ceil(k1) + 1;
            for (int64_t kk = kmin; kk <= kmax && !declined; kk++) {
                if (tc_deadline_passed()) { tc_note_deadline(); declined = true; break; }
                if (eval_abort_raised()) { declined = true; break; }
                Expr* uk = tr_subst(value, param, expr_new_integer(kk));
                declined = !tr_member_roots(A, uk, region_stmt, var, &cands);
                expr_free(uk);
            }
        }
    }
    expr_free(sols);
    free(imgs);
    expr_free(usym);
    if (declined) {
        for (size_t i = 0; i < cands.n; i++) expr_free(cands.a[i].e);
        free(cands.a);
        return NULL;
    }
    return tr_cands_to_or(&cands, var);
}
