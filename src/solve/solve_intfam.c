/*
 * solve_intfam.c -- the integer members of an inverse-function solution family.
 *
 * Solve over the Integers answers a transcendental equation in two steps: the
 * inverse-function solvers produce the Complexes answer, a list of families
 *
 *      x == a + p C,        C in Integers,
 *
 * and this module intersects each family with Z.  The decision is exact
 * wherever it is made; anything it cannot decide makes the whole Solve decline
 * (never an unproven `{}`).
 *
 *   1. Parameter-free a and p, polynomial in Pi with Gaussian-rational
 *      coefficients (2 Pi, Pi + 2 Pi C, 1 + 4 C, 2 I Pi C, ...).  Pi is
 *      transcendental, so  sum_i (A_i + P_i k) Pi^i  is an integer iff every
 *      coefficient of Pi^i (i >= 1) and the imaginary part of the constant term
 *      vanish -- linear conditions on k -- and the real constant term
 *      r + q k is an integer.  A condition with a nonzero k-coefficient pins k
 *      (Sin[x] == 0: x = 0 only); otherwise r + q k in Z is a linear
 *      congruence, solved exactly, whose solutions form an arithmetic
 *      progression x0 + N C (Sin[Pi x/2] == 1: 1 + 4 C[1]).
 *   2. Parameter-free, not in that form, with a non-real period
 *      (Log[2] + 2 I Pi C): at most one k makes the value real; that member
 *      is kept if it is an integer, dropped if it is certified not to be one.
 *   3. A symbolic parameter (Sin[a x] == 0 -> 2 Pi C/a): Solve answers for a
 *      GENERIC parameter value, and a member that depends on the parameter is
 *      an integer only on a measure-zero set of values, so only the members
 *      that do not depend on it are kept (here x = 0, at k = 0).
 *
 * Integer families from several rows are merged into the fewest residue
 * classes: Sin[Pi x] == 0 gives 2 C and 1 + 2 C, which together are C.
 */
#include "solve_intfam.h"

#include <stdbool.h>
#include <stdint.h>
#include <stdlib.h>
#include <string.h>

#include "common.h"
#include "eval.h"
#include "expr.h"
#include "sym_names.h"
#include "zero_test.h"

/* ---- small builders -------------------------------------------------- */

static Expr* f1(const char* h, Expr* a) {
    return expr_new_function(expr_new_symbol(h), (Expr*[]){ a }, 1);
}
static Expr* f2(const char* h, Expr* a, Expr* b) {
    return expr_new_function(expr_new_symbol(h), (Expr*[]){ a, b }, 2);
}
static Expr* f3(const char* h, Expr* a, Expr* b, Expr* c) {
    return expr_new_function(expr_new_symbol(h), (Expr*[]){ a, b, c }, 3);
}
static Expr* ev1(const char* h, Expr* a) { return eval_and_free(f1(h, a)); }
static Expr* ev2(const char* h, Expr* a, Expr* b) { return eval_and_free(f2(h, a, b)); }
static Expr* cp(const Expr* e) { return expr_copy((Expr*)e); }

static bool is_sym(const Expr* e, const char* s) {
    return e && e->type == EXPR_SYMBOL && e->data.symbol.name == s;
}
static bool is_int_expr(const Expr* e) {
    return e && (e->type == EXPR_INTEGER || e->type == EXPR_BIGINT);
}
static bool is_zero_int(const Expr* e) {
    return e && e->type == EXPR_INTEGER && e->data.integer == 0;
}
static bool is_rational_number(const Expr* e) {
    return is_int_expr(e) || (head_is(e, SYM_Rational) && e->data.function.arg_count == 2);
}
/* An exact Gaussian rational: a rational or Complex[rational, rational]. */
static bool is_gauss_rational(const Expr* e) {
    if (is_rational_number(e)) return true;
    return head_is(e, SYM_Complex) && e->data.function.arg_count == 2
        && is_rational_number(e->data.function.args[0])
        && is_rational_number(e->data.function.args[1]);
}

/* Does `e` contain any C[j] node (j arbitrary) of the parameter head? */
static bool mentions_any_param(const Expr* e, const Expr* phead) {
    if (!e || e->type != EXPR_FUNCTION) return false;
    if (expr_eq(e->data.function.head, phead)) return true;
    if (mentions_any_param(e->data.function.head, phead)) return true;
    for (size_t i = 0; i < e->data.function.arg_count; i++)
        if (mentions_any_param(e->data.function.args[i], phead)) return true;
    return false;
}

/* Collect the free (non-numeric) leaf symbols of `e` into `out` (unique). */
static void collect_free_symbols(const Expr* e, Expr*** out, size_t* n, size_t* cap) {
    if (!e) return;
    if (e->type == EXPR_SYMBOL) {
        Expr* q = ev1(SYM_NumericQ, cp(e));
        bool numeric = is_sym(q, SYM_True);
        expr_free(q);
        if (numeric) return;
        for (size_t i = 0; i < *n; i++) if (expr_eq((*out)[i], e)) return;
        if (*n == *cap) {
            *cap = *cap ? 2 * *cap : 4;
            *out = (Expr**)realloc(*out, *cap * sizeof(Expr*));
        }
        (*out)[(*n)++] = cp(e);
        return;
    }
    if (e->type != EXPR_FUNCTION) return;
    if (e->data.function.head->type == EXPR_FUNCTION)
        collect_free_symbols(e->data.function.head, out, n, cap);
    for (size_t i = 0; i < e->data.function.arg_count; i++)
        collect_free_symbols(e->data.function.args[i], out, n, cap);
}

/* True (certified) iff |N[e, 40]| > 10^-20. */
static bool certified_nonzero(const Expr* e) {
    Expr* t = eval_and_free(f2(SYM_Greater,
        f1(SYM_Abs, f2(SYM_N, cp(e), expr_new_integer(40))),
        f2(SYM_Power, expr_new_integer(10), expr_new_integer(-20))));
    bool nz = is_sym(t, SYM_True);
    expr_free(t);
    return nz;
}

/* True (certified) iff N[e, 40] > 10^-20. */
static bool certified_positive(const Expr* e) {
    Expr* t = eval_and_free(f2(SYM_Greater, f2(SYM_N, cp(e), expr_new_integer(40)),
        f2(SYM_Power, expr_new_integer(10), expr_new_integer(-20))));
    bool pos = is_sym(t, SYM_True);
    expr_free(t);
    return pos;
}

/* Is the numeric constant c certified to lie strictly inside (lo, hi)? */
static bool certified_between(const Expr* c, Expr* lo, Expr* hi) {
    Expr* d1 = f2(SYM_Plus, cp(c), f2(SYM_Times, expr_new_integer(-1), lo));
    Expr* d2 = f2(SYM_Plus, hi, f2(SYM_Times, expr_new_integer(-1), cp(c)));
    bool ok = certified_positive(d1) && certified_positive(d2);
    expr_free(d1); expr_free(d2);
    return ok;
}

/* Rewrite inverse-of-forward compositions of a real numeric constant to the
 * constant where it lies on the principal branch: ArcSin[Sin[c]] -> c for
 * -Pi/2 < c < Pi/2, ArcCos[Cos[c]] -> c for 0 < c < Pi, ArcTan[Tan[c]] -> c
 * for -Pi/2 < c < Pi/2.  The inverse-function solvers leave them in the
 * offset of Sin[x] == Sin[1] (x -> ArcSin[Sin[1]] + 2 Pi C[1]); without the
 * rewrite the offset has no exact form to intersect with Z.  Owned result. */
static Expr* principal_rewrite(const Expr* e) {
    if (!e || e->type != EXPR_FUNCTION) return cp(e);
    if (e->data.function.arg_count == 1 && e->data.function.head->type == EXPR_SYMBOL
        && e->data.function.args[0]->type == EXPR_FUNCTION
        && e->data.function.args[0]->data.function.arg_count == 1
        && e->data.function.args[0]->data.function.head->type == EXPR_SYMBOL) {
        const char* h = e->data.function.head->data.symbol.name;
        const char* g = e->data.function.args[0]->data.function.head->data.symbol.name;
        const Expr* c = e->data.function.args[0]->data.function.args[0];
        Expr* q = ev1(SYM_NumericQ, cp(c));
        bool numeric = is_sym(q, SYM_True);
        expr_free(q);
        if (numeric) {
            Expr* halfpi = f2(SYM_Times, f2(SYM_Rational, expr_new_integer(1), expr_new_integer(2)),
                              expr_new_symbol(SYM_Pi));
            bool inv = false;
            if ((h == SYM_ArcSin && g == SYM_Sin) || (h == SYM_ArcTan && g == SYM_Tan))
                inv = certified_between(c, f1(SYM_Minus, cp(halfpi)), cp(halfpi));
            else if (h == SYM_ArcCos && g == SYM_Cos)
                inv = certified_between(c, expr_new_integer(0), expr_new_symbol(SYM_Pi));
            expr_free(halfpi);
            if (inv) return cp(c);
        }
    }
    size_t n = e->data.function.arg_count;
    Expr** args = (Expr**)malloc((n ? n : 1) * sizeof(Expr*));
    for (size_t i = 0; i < n; i++) args[i] = principal_rewrite(e->data.function.args[i]);
    Expr* out = eval_and_free(expr_new_function(cp(e->data.function.head), args, n));
    free(args);
    return out;
}

/* 1: v is an integer; 0: v is provably not an integer; -1: undecided. */
static int integer_status(const Expr* v) {
    if (is_int_expr(v)) return 1;
    if (is_gauss_rational(v)) return 0;          /* a non-integer exact number */
    Expr* q = ev1(SYM_NumericQ, cp(v));
    bool numeric = is_sym(q, SYM_True);
    expr_free(q);
    if (!numeric) return -1;
    Expr* nv = ev2(SYM_N, cp(v), expr_new_integer(40));
    Expr* im = ev1(SYM_Im, cp(nv));
    Expr* re = ev1(SYM_Re, cp(nv));
    Expr* fr = eval_and_free(f2(SYM_Plus, cp(re), f2(SYM_Times, expr_new_integer(-1),
                                                     f1(SYM_Round, cp(re)))));
    int st = (certified_nonzero(im) || certified_nonzero(fr)) ? 0 : -1;
    expr_free(nv); expr_free(im); expr_free(re); expr_free(fr);
    return st;
}

/* ---- the members of one family --------------------------------------- */

/* What a family contributes. */
typedef struct {
    Expr** vals;          /* finite integer members (owned) */
    size_t nvals, capvals;
    Expr** offs;          /* integer families x0 + N C: offsets ... (owned) */
    Expr** mods;          /* ... and moduli N > 0 (owned) */
    size_t nfam, capfam;
} Members;

static void push_val(Members* m, Expr* v) {
    if (m->nvals == m->capvals) {
        m->capvals = m->capvals ? 2 * m->capvals : 4;
        m->vals = (Expr**)realloc(m->vals, m->capvals * sizeof(Expr*));
    }
    m->vals[m->nvals++] = v;
}
static void push_fam(Members* m, Expr* x0, Expr* n) {
    if (m->nfam == m->capfam) {
        m->capfam = m->capfam ? 2 * m->capfam : 4;
        m->offs = (Expr**)realloc(m->offs, m->capfam * sizeof(Expr*));
        m->mods = (Expr**)realloc(m->mods, m->capfam * sizeof(Expr*));
    }
    m->offs[m->nfam] = x0;
    m->mods[m->nfam++] = n;
}
static void members_free(Members* m) {
    for (size_t i = 0; i < m->nvals; i++) expr_free(m->vals[i]);
    for (size_t i = 0; i < m->nfam; i++) { expr_free(m->offs[i]); expr_free(m->mods[i]); }
    free(m->vals); free(m->offs); free(m->mods);
}

/* The coefficients of `e` (param-free, borrowed) as a polynomial in Pi, each
 * an exact Gaussian rational: an owned List, or NULL when `e` is not of that
 * form. */
static Expr* pi_coefficients(const Expr* e) {
    Expr* ex = ev1(SYM_Expand, cp(e));
    Expr* cl = ev2(SYM_CoefficientList, ex, expr_new_symbol(SYM_Pi));
    if (!head_is(cl, SYM_List)) { expr_free(cl); return NULL; }
    if (cl->data.function.arg_count == 0) {          /* e == 0 */
        expr_free(cl);
        return f1(SYM_List, expr_new_integer(0));
    }
    for (size_t i = 0; i < cl->data.function.arg_count; i++)
        if (!is_gauss_rational(cl->data.function.args[i])) { expr_free(cl); return NULL; }
    return cl;
}

static Expr* coeff_at(const Expr* cl, size_t i) {
    return i < cl->data.function.arg_count ? cp(cl->data.function.args[i])
                                           : expr_new_integer(0);
}

/* a + p k (owned, evaluated and expanded) for an integer k. */
static Expr* member_at(const Expr* a, const Expr* p, const Expr* k) {
    return ev1(SYM_Expand, f2(SYM_Plus, cp(a), f2(SYM_Times, cp(p), cp(k))));
}

/* Case 1: a and p polynomials in Pi over the Gaussian rationals.  Returns 1
 * (members recorded), or -1 (not in this form). */
static int members_pi_basis(const Expr* a, const Expr* p, Members* m) {
    Expr* ca = pi_coefficients(a);
    if (!ca) return -1;
    Expr* cpp = pi_coefficients(p);
    if (!cpp) { expr_free(ca); return -1; }
    size_t deg = ca->data.function.arg_count;
    if (cpp->data.function.arg_count > deg) deg = cpp->data.function.arg_count;

    /* Linear conditions alpha + beta k == 0 over Q. */
    size_t ncond = 0;
    Expr** al = (Expr**)malloc((2 * deg + 1) * sizeof(Expr*));
    Expr** be = (Expr**)malloc((2 * deg + 1) * sizeof(Expr*));
    for (size_t i = 0; i < deg; i++) {
        Expr* ai = coeff_at(ca, i);
        Expr* pi = coeff_at(cpp, i);
        if (i > 0) {
            al[ncond] = ev1(SYM_Re, cp(ai)); be[ncond++] = ev1(SYM_Re, cp(pi));
        }
        al[ncond] = ev1(SYM_Im, cp(ai)); be[ncond++] = ev1(SYM_Im, cp(pi));
        expr_free(ai); expr_free(pi);
    }
    Expr* r = ev1(SYM_Re, coeff_at(ca, 0));
    Expr* q = ev1(SYM_Re, coeff_at(cpp, 0));
    expr_free(ca); expr_free(cpp);

    Expr* kfix = NULL;          /* the k pinned by a condition, if any */
    bool none = false;
    for (size_t j = 0; j < ncond && !none; j++) {
        if (is_zero_int(be[j])) {
            if (!is_zero_int(al[j])) none = true;
            continue;
        }
        Expr* k = eval_and_free(f2(SYM_Times, expr_new_integer(-1),
                                   f2(SYM_Times, cp(al[j]), f2(SYM_Power, cp(be[j]),
                                                              expr_new_integer(-1)))));
        if (!is_int_expr(k)) { expr_free(k); none = true; break; }
        if (kfix && !expr_eq(kfix, k)) none = true;
        if (!kfix) kfix = k; else expr_free(k);
    }
    if (!none && kfix) {
        /* Every condition must hold at the pinned k. */
        for (size_t j = 0; j < ncond && !none; j++) {
            Expr* z = eval_and_free(f2(SYM_Plus, cp(al[j]), f2(SYM_Times, cp(be[j]), cp(kfix))));
            if (!is_zero_int(z)) none = true;
            expr_free(z);
        }
        if (!none) {
            Expr* v = member_at(a, p, kfix);
            if (is_int_expr(v)) push_val(m, v); else expr_free(v);
        }
    } else if (!none) {
        /* r + q k in Z. */
        if (is_zero_int(q)) {
            if (is_int_expr(r)) push_val(m, cp(r));
        } else {
            Expr* L = ev2(SYM_LCM, ev1(SYM_Denominator, cp(r)), ev1(SYM_Denominator, cp(q)));
            Expr* A = ev2(SYM_Times, cp(L), cp(r));
            Expr* B = ev2(SYM_Times, cp(L), cp(q));
            Expr* g = ev2(SYM_GCD, cp(B), cp(L));
            Expr* am = ev2(SYM_Mod, cp(A), cp(g));
            if (is_zero_int(am)) {
                Expr* M = ev2(SYM_Times, cp(L), f2(SYM_Power, cp(g), expr_new_integer(-1)));
                Expr* Bg = ev2(SYM_Times, cp(B), f2(SYM_Power, cp(g), expr_new_integer(-1)));
                Expr* Ag = ev2(SYM_Times, cp(A), f2(SYM_Power, cp(g), expr_new_integer(-1)));
                Expr* k0;
                if (M->type == EXPR_INTEGER && M->data.integer == 1) {
                    k0 = expr_new_integer(0);
                } else {
                    Expr* inv = eval_and_free(f3("PowerMod", cp(Bg), expr_new_integer(-1), cp(M)));
                    k0 = ev2(SYM_Mod, f2(SYM_Times, expr_new_integer(-1),
                                         f2(SYM_Times, cp(Ag), inv)), cp(M));
                }
                Expr* N = ev1(SYM_Abs, cp(Bg));
                Expr* x0 = ev2(SYM_Mod, f2(SYM_Plus, cp(r), f2(SYM_Times, cp(q), k0)), cp(N));
                if (is_int_expr(x0) && is_int_expr(N)) push_fam(m, x0, N);
                else { expr_free(x0); expr_free(N); none = true; }
                expr_free(M); expr_free(Bg); expr_free(Ag);
            }
            expr_free(L); expr_free(A); expr_free(B); expr_free(g); expr_free(am);
        }
    }
    for (size_t j = 0; j < ncond; j++) { expr_free(al[j]); expr_free(be[j]); }
    free(al); free(be);
    expr_free(kfix); expr_free(r); expr_free(q);
    (void)none;
    return 1;
}

/* Decide the members of a parameter-free family a + p k.  1 decided, -1 not. */
static int members_constant(const Expr* a, const Expr* p, Members* m) {
    if (members_pi_basis(a, p, m) == 1) return 1;
    /* Case 2: a non-real period admits one real member at most. */
    Expr* imp = ev1(SYM_Im, cp(p));
    if (!certified_nonzero(imp)) { expr_free(imp); return -1; }
    Expr* ima = ev1(SYM_Im, cp(a));
    Expr* c = ev2(SYM_N, f2(SYM_Times, expr_new_integer(-1),
                           f2(SYM_Times, ima, f2(SYM_Power, imp, expr_new_integer(-1)))),
                  expr_new_integer(40));
    Expr* k = ev1(SYM_Round, cp(c));
    int rc = -1;
    if (k->type == EXPR_INTEGER) {
        Expr* dist = eval_and_free(f2(SYM_Plus, cp(c), f2(SYM_Times, expr_new_integer(-1), cp(k))));
        if (certified_nonzero(dist)) {
            rc = 1;                                     /* no integer k: no member */
        } else {
            Expr* v = ev1(SYM_Simplify, member_at(a, p, k));
            Expr* imv = ev1(SYM_Im, cp(v));
            ZeroTestResult z = zero_test_decide(imv);
            expr_free(imv);
            if (z == ZERO_TEST_TRUE) {
                int st = integer_status(v);
                if (st == 1) { push_val(m, v); v = NULL; rc = 1; }
                else if (st == 0) rc = 1;
            }
            expr_free(v);
        }
        expr_free(dist);
    }
    expr_free(c); expr_free(k);
    return rc;
}

/* Case 3: a, p carry free parameters; keep the members independent of them.
 * 1 decided, -1 not. */
static int members_generic(const Expr* a, const Expr* p, Expr** params, size_t np,
                           Members* m) {
    Expr* kfix = NULL;
    for (size_t i = 0; i < np; i++) {
        Expr* da = ev1(SYM_Together, ev2(SYM_D, cp(a), cp(params[i])));
        Expr* dp = ev1(SYM_Together, ev2(SYM_D, cp(p), cp(params[i])));
        bool dp0 = is_zero_int(dp) || zero_test_decide(dp) == ZERO_TEST_TRUE;
        bool da0 = is_zero_int(da) || zero_test_decide(da) == ZERO_TEST_TRUE;
        if (dp0) {
            expr_free(da); expr_free(dp);
            if (da0) continue;
            expr_free(kfix);
            return 1;                    /* every member depends on the parameter */
        }
        Expr* k = ev1(SYM_Simplify, f2(SYM_Times, expr_new_integer(-1),
                                       f2(SYM_Times, da, f2(SYM_Power, dp, expr_new_integer(-1)))));
        if (!is_int_expr(k)) {
            bool rat = is_rational_number(k);
            expr_free(k); expr_free(kfix);
            return rat ? 1 : -1;         /* a non-integer constant k: no member */
        }
        if (kfix && !expr_eq(kfix, k)) { expr_free(k); expr_free(kfix); return 1; }
        if (!kfix) kfix = k; else expr_free(k);
    }
    if (!kfix) return -1;
    Expr* v = ev1(SYM_Simplify, member_at(a, p, kfix));
    expr_free(kfix);
    Expr** fs = NULL; size_t nf = 0, cf = 0;
    collect_free_symbols(v, &fs, &nf, &cf);
    for (size_t i = 0; i < nf; i++) expr_free(fs[i]);
    free(fs);
    if (nf > 0) { expr_free(v); return 1; }   /* still depends on a parameter */
    int st = integer_status(v);
    if (st == 1) { push_val(m, v); return 1; }
    expr_free(v);
    return st == 0 ? 1 : -1;
}

/* ---- residue-class merging -------------------------------------------- */

static int64_t gcd64(int64_t a, int64_t b) {
    while (b) { int64_t t = a % b; a = b; b = t; }
    return a < 0 ? -a : a;
}

#define INTFAM_MAX_MODULUS 100000

/* Merge the integer families of `m` into the fewest residue classes, written
 * as rows  {var -> x0 + d C}  appended to `rows`.  Returns false (rows
 * untouched) when the moduli are too large to merge; the caller then writes
 * the families as they are. */
static bool merge_families(const Members* m, Expr*** rowsp, size_t* nrows,
                           const Expr* var, const Expr* ck) {
    int64_t L = 1;
    for (size_t i = 0; i < m->nfam; i++) {
        if (m->mods[i]->type != EXPR_INTEGER || m->offs[i]->type != EXPR_INTEGER) return false;
        int64_t n = m->mods[i]->data.integer;
        if (n <= 0 || n > INTFAM_MAX_MODULUS) return false;
        int64_t l = L / gcd64(L, n) * n;
        if (l > INTFAM_MAX_MODULUS) return false;
        L = l;
    }
    unsigned char* in = (unsigned char*)calloc((size_t)L, 1);
    for (size_t i = 0; i < m->nfam; i++) {
        int64_t n = m->mods[i]->data.integer;
        int64_t x0 = ((m->offs[i]->data.integer % n) + n) % n;
        for (int64_t r = x0; r < L; r += n) in[r] = 1;
    }
    /* The smallest divisor d of L for which the set is a union of classes mod d. */
    int64_t d = L;
    for (int64_t c = 1; c <= L; c++) {
        if (L % c) continue;
        bool ok = true;
        for (int64_t r = 0; r < L && ok; r++)
            if (in[r] && !in[(r + c) % L]) ok = false;
        if (ok) { d = c; break; }
    }
    for (int64_t r = 0; r < d; r++) {
        if (!in[r]) continue;
        Expr* val = (d == 1) ? cp(ck)
                  : eval_and_free(f2(SYM_Plus, expr_new_integer(r),
                                     f2(SYM_Times, expr_new_integer(d), cp(ck))));
        Expr* ce = f2(SYM_ConditionalExpression, val,
                      f2(SYM_Element, cp(ck), expr_new_symbol(SYM_Integers)));
        *rowsp = (Expr**)realloc(*rowsp, (*nrows + 1) * sizeof(Expr*));
        (*rowsp)[(*nrows)++] = f1(SYM_List, f2(SYM_Rule, cp(var), ce));
    }
    free(in);
    return true;
}

/* ---- entry ------------------------------------------------------------- */

/* Sort comparator: values by numeric order (all are exact integers). */
static int cmp_val_rows(const void* x, const void* y) {
    const Expr* a = *(Expr* const*)x;
    const Expr* b = *(Expr* const*)y;
    const Expr* va = a->data.function.args[0]->data.function.args[1];
    const Expr* vb = b->data.function.args[0]->data.function.args[1];
    return expr_compare(va, vb);
}

Expr* solve_intfam_restrict(Expr* sols) {
    if (!head_is(sols, SYM_List)) return sols;
    size_t n = sols->data.function.arg_count;
    Expr* phead = expr_new_symbol(SYM_C);
    Members m;
    memset(&m, 0, sizeof(m));
    Expr** plain = (Expr**)malloc((n ? n : 1) * sizeof(Expr*));
    size_t nplain = 0;
    Expr* var = NULL;      /* the rule lhs of the family rows */
    Expr* ck = NULL;       /* the first family's parameter */
    bool undecided = false, any_family = false;

    for (size_t i = 0; i < n && !undecided; i++) {
        Expr* row = sols->data.function.args[i];
        Expr* rule = (head_is(row, SYM_List) && row->data.function.arg_count == 1)
                   ? row->data.function.args[0] : NULL;
        Expr* val = (rule && head_is(rule, SYM_Rule) && rule->data.function.arg_count == 2)
                  ? rule->data.function.args[1] : NULL;
        if (!val || !mentions_any_param(val, phead)) {
            plain[nplain++] = cp(row);
            continue;
        }
        /* ConditionalExpression[a + p C, Element[C, Integers]] only. */
        if (!(head_is(val, SYM_ConditionalExpression) && val->data.function.arg_count == 2)) {
            undecided = true; break;
        }
        Expr* cond = val->data.function.args[1];
        if (!(head_is(cond, SYM_Element) && cond->data.function.arg_count == 2
              && is_sym(cond->data.function.args[1], SYM_Integers)
              && head_is(cond->data.function.args[0], SYM_C))) {
            undecided = true; break;
        }
        Expr* c = cond->data.function.args[0];
        if (var && !expr_eq(var, rule->data.function.args[0])) { undecided = true; break; }
        if (!var) var = cp(rule->data.function.args[0]);
        if (!ck) ck = cp(c);
        any_family = true;

        Expr* body = val->data.function.args[0];
        Expr* ex = ev1(SYM_Expand, cp(body));
        Expr* a = eval_and_free(f2(SYM_ReplaceAll, cp(ex), f2(SYM_Rule, cp(c), expr_new_integer(0))));
        Expr* p = ev2(SYM_Coefficient, cp(ex), cp(c));
        Expr* chk = ev1(SYM_Expand, f2(SYM_Plus, cp(ex),
            f2(SYM_Times, expr_new_integer(-1), f2(SYM_Plus, cp(a), f2(SYM_Times, cp(p), cp(c))))));
        bool affine = is_zero_int(chk) && !mentions_any_param(a, phead)
                   && !mentions_any_param(p, phead) && !is_zero_int(p);
        expr_free(chk); expr_free(ex);
        if (affine) {
            Expr* a2 = principal_rewrite(a);
            expr_free(a);
            a = a2;
        }
        int rc = -1;
        if (affine) {
            Expr** fs = NULL; size_t nf = 0, cf = 0;
            collect_free_symbols(a, &fs, &nf, &cf);
            collect_free_symbols(p, &fs, &nf, &cf);
            rc = nf ? members_generic(a, p, fs, nf, &m) : members_constant(a, p, &m);
            for (size_t j = 0; j < nf; j++) expr_free(fs[j]);
            free(fs);
        }
        expr_free(a); expr_free(p);
        if (rc != 1) undecided = true;
    }
    expr_free(phead);

    if (undecided || !any_family) {
        for (size_t i = 0; i < nplain; i++) expr_free(plain[i]);
        free(plain);
        members_free(&m);
        expr_free(var); expr_free(ck);
        if (undecided) { expr_free(sols); return NULL; }
        return sols;
    }
    expr_free(sols);

    /* plain rows, then the finite members (ascending), then the families. */
    size_t nrows = 0;
    Expr** rows = (Expr**)malloc((nplain + m.nvals + 1) * sizeof(Expr*));
    for (size_t i = 0; i < nplain; i++) rows[nrows++] = plain[i];
    free(plain);
    size_t first_val = nrows;
    for (size_t i = 0; i < m.nvals; i++) {
        rows[nrows++] = f1(SYM_List, f2(SYM_Rule, cp(var), m.vals[i]));
        m.vals[i] = NULL;
    }
    qsort(rows + first_val, nrows - first_val, sizeof(Expr*), cmp_val_rows);
    m.nvals = 0;
    if (m.nfam > 0 && !merge_families(&m, &rows, &nrows, var, ck)) {
        for (size_t i = 0; i < m.nfam; i++) {
            Expr* v = eval_and_free(f2(SYM_Plus, cp(m.offs[i]), f2(SYM_Times, cp(m.mods[i]), cp(ck))));
            Expr* ce = f2(SYM_ConditionalExpression, v,
                          f2(SYM_Element, cp(ck), expr_new_symbol(SYM_Integers)));
            rows = (Expr**)realloc(rows, (nrows + 1) * sizeof(Expr*));
            rows[nrows++] = f1(SYM_List, f2(SYM_Rule, cp(var), ce));
        }
    }
    members_free(&m);
    expr_free(var); expr_free(ck);
    Expr* out = expr_new_function(expr_new_symbol(SYM_List), rows, nrows);
    free(rows);
    return out;
}
