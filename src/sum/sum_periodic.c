/*
 * sum_periodic.c -- series with a periodic coefficient: Sum`Periodic, and the
 * residue-class decomposition shared with the convergence tests and NSum.
 *
 * A term built from PERIODIC ATOMS of the index k -- functions of k that are
 * exactly periodic on the integers -- and a smooth remainder,
 *
 *     Mod[P(k), q (, d)]          P a polynomial with rational coefficients
 *     JacobiSymbol[P(k), q]       q odd and positive, P integer-valued
 *     DirichletCharacter[q, j, P(k)]
 *     c^E(k)                      E a polynomial, Log[c]/(2 Pi I) (E - E(0))
 *                                 with rational coefficients: (-1)^k, I^k,
 *                                 E^(2 Pi I k/3), (-1)^(k (k + 1)/2), ...
 *     Sin, Cos, Sec, Csc[A(k)]    (A - A(0))/(2 Pi) rational;  Tan, Cot: /Pi
 *
 * is split by residue class.  With m the least common period of its atoms and
 * k = n0 + d (m j + r), r = 0 .. m-1, every atom takes its value at
 * k = n0 + d r whatever the integer j, so
 *
 *     Sum_{i >= 0} f(n0 + d i)  =  Sum_{j >= 0} H(j),
 *     H(j)  =  Sum_r f_r(j),   f_r(j) = f at k = n0 + d (m j + r), atoms fixed,
 *
 * and H is free of the periodic atoms: an ordinary smooth summand.  The
 * grouping is exact when the terms tend to 0 (the partial sums of the series
 * are then within m max|t| of the partial sums of H, a subsequence of them),
 * and the term test reads off the f_r: the series' terms are the union of the
 * f_r(j) sequences.  So
 *
 *   - convergence (sum_periodic_convergence, used by sum_series_convergence):
 *     some f_r provably not tending to 0 -> diverges; all tending to 0 -> the
 *     verdict on H.  Mod[n, 3]/n diverges (H ~ 1/j), (Mod[n, 3] - 1)/n and
 *     (-1)^n Mod[n, 3]/n converge (the 1/j terms cancel: the coefficients sum
 *     to 0 over a period).
 *   - closed form (Sum`Periodic): when every term of every f_r is a power
 *     c (a j + b)^e of a linear form, terms of equal order e = -s are summed
 *     together by the Hurwitz zeta function
 *
 *         Sum_j c (a j + b)^(-s)  =  c a^(-s) Zeta[s, b/a],
 *
 *     valid term by term for Re s > 1 and, for the combination, for Re s > 0
 *     when its leading coefficient L = Sum c a^(-s) vanishes (the combination
 *     is then an entire function of s that the convergent series continues).
 *     At s = 1 the poles cancel and the value is the regularised digamma sum
 *
 *         Sum c a^(-1) (-PolyGamma[0, b/a] - Log[a]),
 *
 *     so Sum[(-1)^n Mod[n, 3]/n, {n, 1, Infinity}] is
 *     -(1/6) Sum_r c_r PolyGamma[0, r/6], elementary by Gauss's digamma
 *     theorem.  Any other smooth part (a rational function with quadratic
 *     poles, a geometric factor) is handed to Sum itself as the single
 *     atom-free summand H.
 *   - numerics (sum_periodic_group, NSum): H summed by NSum's smooth
 *     machinery, which an accelerator cannot do for the original staircase.
 *
 * Gate.  The decomposition is applied when an atom is opaque to the growth and
 * phase tests (Mod, JacobiSymbol, DirichletCharacter, a nonlinear phase such
 * as (-1)^(k (k + 1)/2)), or when any atom sits
 * inside a head other than Times / Plus (Cos[Pi k/2]^2, Log[1 + (-1)^k/k]).
 * A bare sign or trigonometric factor times a smooth term is left to the
 * alternating, trigonometric and phase-split routes that read it directly.
 *
 * Periods are proved, not guessed: a Mod / Jacobi / character atom of P(k)
 * modulo q is periodic with period T = q D^deg P (D the common denominator of
 * P's coefficients; (P(k + T) - P(k))/q then has integer coefficients), a
 * phase atom likewise with q = 1 and P its phase in turns, and
 * the least period is found by comparing exact values over one period, which
 * for a T-periodic sequence decides every divisor of T.  The pattern is then
 * checked again over three periods.
 *
 * Memory contract: the stage takes ownership of res but never frees it;
 * every helper returns owned results and borrows its arguments.
 */

#include "sum_internal.h"
#include "core.h"           /* tc_register_unwind_counter */
#include "sum.h"
#include "symtab.h"
#include "eval.h"
#include "expr.h"
#include "attr.h"
#include "arithmetic.h"   /* is_infinity_sym, is_rational */
#include "sym_names.h"
#include "sym_intern.h"   /* intern_symbol */
#include "message.h"      /* quiet internal Sum */
#include "numeric.h"      /* expr_is_numeric_quantity */
#include "simp.h"         /* simp_default_complexity */
#include <math.h>
#include <stdlib.h>
#include <string.h>

/* Largest period decomposed (H then has this many terms) and the largest
 * candidate period whose least divisor is searched for. */
#define PD_MAX_PERIOD     256
#define PD_MAX_CANDIDATE  4096

/* ------------------------------------------------------------------ */
/*  Small helpers                                                       */
/* ------------------------------------------------------------------ */

static bool pd_head(const Expr* e, const char* h) {
    return e && e->type == EXPR_FUNCTION && e->data.function.head->type == EXPR_SYMBOL
        && e->data.function.head->data.symbol.name == h;
}

static bool pd_is_sym(const Expr* e, const char* s) {
    return e && e->type == EXPR_SYMBOL && e->data.symbol.name == s;
}

static Expr* pd_fn(const char* h, Expr** a, size_t n) {
    return expr_new_function(expr_new_symbol(h), a, n);
}

/* Does e mention the symbol s, as a head or an atom? */
static bool pd_mentions(const Expr* e, const char* s) {
    if (!e) return false;
    if (e->type == EXPR_SYMBOL) return e->data.symbol.name == s;
    if (e->type != EXPR_FUNCTION) return false;
    if (pd_mentions(e->data.function.head, s)) return true;
    for (size_t i = 0; i < e->data.function.arg_count; i++)
        if (pd_mentions(e->data.function.args[i], s)) return true;
    return false;
}

static int64_t pd_gcd(int64_t a, int64_t b) {
    if (a < 0) a = -a;
    if (b < 0) b = -b;
    while (b) { int64_t t = a % b; a = b; b = t; }
    return a;
}

/* lcm, or -1 past the candidate cap. */
static int64_t pd_lcm(int64_t a, int64_t b) {
    int64_t g = pd_gcd(a, b);
    int64_t q = a / g;
    if (q > PD_MAX_CANDIDATE / (b > 0 ? b : 1)) return -1;
    return q * b;
}

/* e an exact rational?  *n / *d with d > 0. */
static bool pd_rat(const Expr* e, int64_t* n, int64_t* d) {
    if (!e) return false;
    if (e->type == EXPR_INTEGER) { *n = e->data.integer; *d = 1; return true; }
    return is_rational(e, n, d) && *d > 0;
}

/* P a polynomial in k with exact rational coefficients?  Sets the degree and
 * the common denominator D of the coefficients. */
static bool pd_rational_poly(Expr* P, Expr* k, int64_t* deg, int64_t* D) {
    Expr* pq = sum_eval("PolynomialQ", (Expr*[]){ expr_copy(P), expr_copy(k) }, 2);
    bool poly = pd_is_sym(pq, SYM_True);
    if (pq) expr_free(pq);
    if (!poly) return false;
    Expr* cl = sum_eval("CoefficientList", (Expr*[]){ expr_copy(P), expr_copy(k) }, 2);
    bool ok = pd_head(cl, SYM_List) && cl->data.function.arg_count >= 1;
    int64_t den = 1;
    for (size_t i = 0; ok && i < cl->data.function.arg_count; i++) {
        int64_t n, d;
        if (!pd_rat(cl->data.function.args[i], &n, &d)) { ok = false; break; }
        den = pd_lcm(den, d);
        if (den < 0) ok = false;
    }
    if (ok) { *deg = (int64_t)cl->data.function.arg_count - 1; *D = den; }
    if (cl) expr_free(cl);
    return ok;
}

/* ------------------------------------------------------------------ */
/*  Periodic atoms                                                      */
/* ------------------------------------------------------------------ */

typedef struct {
    Expr*   atom;      /* borrowed from the term                         */
    int64_t period;    /* least period on the integers                   */
} PdAtom;

typedef struct {
    PdAtom* a;
    size_t  n, cap;
    bool    opaque;    /* an atom the growth/phase tests cannot read      */
    bool    nested;    /* an atom under a head other than Times / Plus    */
    bool    failed;    /* a recognised shape whose period was too large   */
} PdAtoms;

/* The value of atom at k = v (evaluated, owned). */
static Expr* pd_atom_at(Expr* atom, Expr* k, int64_t v) {
    Expr* iv = sum_int(v);
    Expr* r = sum_subst(atom, k, iv);
    expr_free(iv);
    return r;
}

static bool pd_values_equal(Expr* x, Expr* y) {
    if (!x || !y) return false;
    if (expr_eq(x, y)) return true;
    Expr* d = sum_eval("Together", (Expr*[]){
                  sum_eval("Plus", (Expr*[]){ expr_copy(x),
                      sum_eval("Times", (Expr*[]){ sum_int(-1), expr_copy(y) }, 2) }, 2) }, 1);
    bool z = d && d->type == EXPR_INTEGER && d->data.integer == 0;
    if (d) expr_free(d);
    return z;
}

/* The least period of an atom known to have period T: the least divisor T'
 * of T with v(i) = v(i + T') over one period (exact for a T-periodic
 * sequence).  The values over three periods are compared too, a check of
 * the proof.  0 when the values are not numbers or the check fails. */
static int64_t pd_least_period(Expr* atom, Expr* k, int64_t T) {
    if (T <= 0 || T > PD_MAX_CANDIDATE) return 0;
    Expr** v = malloc(sizeof(Expr*) * (size_t)T);
    bool ok = true;
    for (int64_t i = 0; i < T; i++) {
        v[i] = pd_atom_at(atom, k, i);
        if (!v[i] || !sum_free_of(v[i], k) || !expr_is_numeric_quantity(v[i])) {
            ok = false;
            for (int64_t q = 0; q <= i; q++) if (v[q]) expr_free(v[q]);
            break;
        }
    }
    if (!ok) { free(v); return 0; }
    for (int64_t rep = 1; rep <= 2 && ok; rep++) {
        for (int64_t i = 0; i < T && ok && i < 8; i++) {
            Expr* w = pd_atom_at(atom, k, i + rep * T);
            ok = pd_values_equal(v[i], w);
            if (w) expr_free(w);
        }
    }
    int64_t per = T;
    if (ok) {
        int64_t rest = T;
        for (int64_t p = 2; p <= rest; p++) {
            if (rest % p) continue;
            while (rest % p == 0) rest /= p;
            while (per % p == 0) {
                int64_t c = per / p;
                bool is_per = true;
                for (int64_t i = 0; i + c < T && is_per; i++)
                    is_per = expr_eq(v[i], v[i + c]) || pd_values_equal(v[i], v[i + c]);
                if (!is_per) break;
                per = c;
            }
        }
    }
    for (int64_t i = 0; i < T; i++) expr_free(v[i]);
    free(v);
    return ok ? per : 0;
}

/* A period T of g(P(k)) where g depends on its argument modulo q (q > 0):
 * q D^deg P makes (P(k + T) - P(k))/q an integer polynomial.  0 when P is not
 * a rational polynomial in k or T is past the cap. */
static int64_t pd_poly_mod_period(Expr* P, Expr* k, int64_t q) {
    int64_t deg, D;
    if (q <= 0 || !pd_rational_poly(P, k, &deg, &D) || deg < 1) return 0;
    int64_t T = q;
    for (int64_t i = 0; i < deg; i++) {
        if (T > PD_MAX_CANDIDATE / D) return 0;
        T *= D;
    }
    return T;
}

/* Is P integer at every integer?  (A polynomial of degree d integer at d + 1
 * consecutive integers is integer-valued.) */
static bool pd_integer_valued(Expr* P, Expr* k) {
    int64_t deg, D;
    if (!pd_rational_poly(P, k, &deg, &D)) return false;
    if (D == 1) return true;
    for (int64_t i = 0; i <= deg; i++) {
        Expr* v = pd_atom_at(P, k, i);
        bool ok = v && v->type == EXPR_INTEGER;
        if (v) expr_free(v);
        if (!ok) return false;
    }
    return true;
}

/* Is e built from k and k-free parts by Plus, and by Times with one
 * k-dependent factor -- linear in k on sight?  The growth and phase tests
 * read such a sign or frequency; a nonlinear one is opaque to them. */
static bool pd_syntactically_linear(const Expr* e, const Expr* k) {
    if (sum_free_of((Expr*)e, (Expr*)k)) return true;
    if (e->type == EXPR_SYMBOL) return true;              /* k itself */
    if (pd_head(e, SYM_Plus)) {
        for (size_t i = 0; i < e->data.function.arg_count; i++)
            if (!pd_syntactically_linear(e->data.function.args[i], k)) return false;
        return true;
    }
    if (pd_head(e, SYM_Times)) {
        size_t dep = 0;
        for (size_t i = 0; i < e->data.function.arg_count; i++) {
            const Expr* x = e->data.function.args[i];
            if (sum_free_of((Expr*)x, (Expr*)k)) continue;
            if (++dep > 1 || !pd_syntactically_linear(x, k)) return false;
        }
        return true;
    }
    return false;
}

/* A period of a function of A(k) of period 1 in t A(k) (t consumed): A a
 * polynomial in k, P = Expand[t (A - A(0))] with rational coefficients, and
 * T = D^deg P (D their common denominator) makes P(k + T) - P(k) an integer
 * polynomial.  0 when P is not such a polynomial (an irrational frequency). */
static int64_t pd_phase_period(Expr* A, Expr* t, Expr* k) {
    Expr* z = sum_int(0);
    Expr* A0 = sum_subst(A, k, z);
    expr_free(z);
    Expr* P = sum_eval("Expand", (Expr*[]){
                  pd_fn(SYM_Times, (Expr*[]){ t,
                      pd_fn(SYM_Plus, (Expr*[]){ expr_copy(A),
                          pd_fn(SYM_Times, (Expr*[]){ sum_int(-1), A0 }, 2) }, 2) }, 2) }, 1);
    int64_t T = P ? pd_poly_mod_period(P, k, 1) : 0;
    if (P) expr_free(P);
    return T;
}

/* If e is a periodic atom of k, its least period (> 0); *opaque says whether
 * the growth tests cannot read it.  0 otherwise. */
static int64_t pd_atom_period(Expr* e, Expr* k, bool* opaque, bool* too_large) {
    *opaque = false;
    if (e->type != EXPR_FUNCTION || e->data.function.head->type != EXPR_SYMBOL) return 0;
    const char* h = e->data.function.head->data.symbol.name;
    size_t n = e->data.function.arg_count;
    Expr* const* a = e->data.function.args;
    int64_t T = 0;
    if (h == SYM_Mod && (n == 2 || n == 3)) {
        int64_t q, one;
        if (!sum_free_of(a[1], k) || (n == 3 && !sum_free_of(a[2], k))) return 0;
        if (!pd_rat(a[1], &q, &one) || one != 1 || q == 0) return 0;
        T = pd_poly_mod_period(a[0], k, q < 0 ? -q : q);
        *opaque = true;
    } else if (h == SYM_JacobiSymbol && n == 2) {
        int64_t q, one;
        if (!sum_free_of(a[1], k) || !pd_rat(a[1], &q, &one) || one != 1 || q <= 0 || q % 2 == 0)
            return 0;
        if (!pd_integer_valued(a[0], k)) return 0;
        T = pd_poly_mod_period(a[0], k, q);
        *opaque = true;
    } else if (h == SYM_DirichletCharacter && n == 3) {
        int64_t q, one, jj, jd;
        if (!sum_free_of(a[0], k) || !sum_free_of(a[1], k)) return 0;
        if (!pd_rat(a[0], &q, &one) || one != 1 || q <= 0 || !pd_rat(a[1], &jj, &jd) || jd != 1)
            return 0;
        if (!pd_integer_valued(a[2], k)) return 0;
        T = pd_poly_mod_period(a[2], k, q);
        *opaque = true;
    } else if (h == SYM_Power && n == 2) {
        /* c^E(k), E a polynomial: with t = Log[c]/(2 Pi I) rational, c^E(k)
         * depends on t (E(k) - E(0)) modulo 1 -- a period of g(P(k)) mod 1
         * with P = t (E - E(0)).  (-1)^k, I^k, E^(2 Pi I k/3),
         * (-1)^(k (k + 1)/2). */
        if (!sum_free_of(a[0], k) || sum_free_of(a[1], k)) return 0;
        Expr* t = pd_fn(SYM_Times, (Expr*[]){
                      pd_fn(SYM_Log, (Expr*[]){ expr_copy(a[0]) }, 1),
                      pd_fn(SYM_Power, (Expr*[]){
                          pd_fn(SYM_Times, (Expr*[]){ sum_int(2), expr_new_symbol(SYM_Pi),
                                                      expr_new_symbol(SYM_I) }, 3),
                          sum_int(-1) }, 2) }, 2);
        T = pd_phase_period(a[1], t, k);
        *opaque = !pd_syntactically_linear(a[1], k);
        if (T <= 0) return 0;        /* not periodic: an ordinary power */
    } else if ((h == SYM_Sin || h == SYM_Cos || h == SYM_Sec || h == SYM_Csc ||
                h == SYM_Tan || h == SYM_Cot) && n == 1) {
        /* periods 2 Pi (Pi for Tan, Cot): A(k)/(2 Pi) modulo 1 */
        int fac = (h == SYM_Tan || h == SYM_Cot) ? 1 : 2;
        Expr* t = pd_fn(SYM_Power, (Expr*[]){
                      pd_fn(SYM_Times, (Expr*[]){ sum_int(fac), expr_new_symbol(SYM_Pi) }, 2),
                      sum_int(-1) }, 2);
        T = pd_phase_period(a[0], t, k);
        *opaque = !pd_syntactically_linear(a[0], k);
        if (T <= 0) return 0;
    } else {
        return 0;
    }
    if (T <= 0) { *too_large = true; return 0; }
    int64_t per = pd_least_period(e, k, T);
    if (per <= 0) *too_large = true;
    return per;
}

static void pd_collect(Expr* e, Expr* k, bool nested, PdAtoms* A) {
    if (A->failed || e->type != EXPR_FUNCTION || sum_free_of(e, k)) return;
    for (size_t i = 0; i < A->n; i++)
        if (expr_eq(A->a[i].atom, e)) { if (nested) A->nested = true; return; }
    bool opaque = false, too_large = false;
    int64_t T = pd_atom_period(e, k, &opaque, &too_large);
    if (too_large) { A->failed = true; return; }
    if (T > 0) {
        if (A->n == A->cap) {
            A->cap = A->cap ? 2 * A->cap : 4;
            A->a = realloc(A->a, sizeof(PdAtom) * A->cap);
        }
        A->a[A->n].atom = e;
        A->a[A->n].period = T;
        A->n++;
        if (opaque) A->opaque = true;
        if (nested) A->nested = true;
        return;
    }
    bool arith = pd_head(e, SYM_Times) || pd_head(e, SYM_Plus);
    for (size_t i = 0; i < e->data.function.arg_count; i++)
        pd_collect(e->data.function.args[i], k, nested || !arith, A);
}

/* The structural gate, before any algebra: an opaque head (Mod,
 * JacobiSymbol, DirichletCharacter) of k, or a candidate sign / trigonometric
 * atom of k under a head other than Times / Plus.  Every summand passes
 * through the convergence test, and almost none has either. */
static bool pd_may_apply(const Expr* e, const Expr* k, bool nested) {
    if (e->type != EXPR_FUNCTION || e->data.function.head->type != EXPR_SYMBOL) return false;
    const char* h = e->data.function.head->data.symbol.name;
    if (sum_free_of((Expr*)e, (Expr*)k)) return false;
    if (h == SYM_Mod || h == SYM_JacobiSymbol || h == SYM_DirichletCharacter) return true;
    if (h == SYM_Power && e->data.function.arg_count == 2 &&
        sum_free_of(e->data.function.args[0], (Expr*)k) &&
        (nested || !pd_syntactically_linear(e->data.function.args[1], k)))
        return true;
    if ((h == SYM_Sin || h == SYM_Cos || h == SYM_Tan || h == SYM_Cot ||
         h == SYM_Sec || h == SYM_Csc) && e->data.function.arg_count == 1 &&
        (nested || !pd_syntactically_linear(e->data.function.args[0], k)))
        return true;
    bool arith = h == SYM_Times || h == SYM_Plus;
    for (size_t i = 0; i < e->data.function.arg_count; i++)
        if (pd_may_apply(e->data.function.args[i], k, nested || !arith)) return true;
    return false;
}

/* The atoms of f and their least common period; 0 when the gate fails (no
 * atom, only plain sign / trigonometric factors) or the period is too large. */
static int64_t pd_scan(Expr* f, Expr* k, PdAtoms* A) {
    memset(A, 0, sizeof *A);
    if (!f || !k || k->type != EXPR_SYMBOL || !pd_may_apply(f, k, false)) return 0;
    pd_collect(f, k, false, A);
    if (A->failed || A->n == 0 || !(A->opaque || A->nested)) return 0;
    int64_t m = 1;
    for (size_t i = 0; i < A->n; i++) {
        m = pd_lcm(m, A->a[i].period);
        if (m < 0 || m > PD_MAX_PERIOD) return 0;
    }
    return m;
}

/* f with each atom replaced by its value vals[i] and k by kval elsewhere. */
static Expr* pd_subst(Expr* e, Expr* k, const PdAtoms* A, Expr** vals, Expr* kval) {
    if (e->type == EXPR_SYMBOL && expr_eq(e, k)) return expr_copy(kval);
    if (e->type != EXPR_FUNCTION || sum_free_of(e, k)) return expr_copy(e);
    for (size_t i = 0; i < A->n; i++)
        if (expr_eq(A->a[i].atom, e)) return expr_copy(vals[i]);
    size_t n = e->data.function.arg_count;
    Expr** a = malloc(sizeof(Expr*) * (n ? n : 1));
    for (size_t i = 0; i < n; i++) a[i] = pd_subst(e->data.function.args[i], k, A, vals, kval);
    Expr* r = expr_new_function(pd_subst(e->data.function.head, k, A, vals, kval), a, n);
    free(a);
    return r;
}

/* ------------------------------------------------------------------ */
/*  Residue classes                                                     */
/* ------------------------------------------------------------------ */

Expr** sum_periodic_residues(Expr* f, Expr* k, Expr* n0, Expr* d, Expr* j, int64_t* m_out) {
    *m_out = 0;
    PdAtoms A;
    int64_t m = pd_scan(f, k, &A);
    if (m <= 0) { free(A.a); return NULL; }
    Expr** out = malloc(sizeof(Expr*) * (size_t)m);
    Expr** vals = malloc(sizeof(Expr*) * (A.n ? A.n : 1));
    bool ok = true;
    for (int64_t r = 0; r < m && ok; r++) {
        /* the atoms at k = n0 + d r */
        Expr* kr = sum_eval("Plus", (Expr*[]){ expr_copy(n0),
                       sum_eval("Times", (Expr*[]){ expr_copy(d), sum_int(r) }, 2) }, 2);
        for (size_t i = 0; i < A.n; i++) {
            vals[i] = sum_subst(A.a[i].atom, k, kr);
            if (!vals[i] || !sum_free_of(vals[i], k)) {
                for (size_t q = 0; q <= i; q++) if (vals[q]) expr_free(vals[q]);
                ok = false;
                break;
            }
        }
        if (!ok) { expr_free(kr); for (int64_t q = 0; q < r; q++) expr_free(out[q]); break; }
        /* k = n0 + d (m j + r) */
        Expr* kv = sum_eval("Plus", (Expr*[]){ kr,
                       sum_eval("Times", (Expr*[]){ expr_copy(d), sum_int(m), expr_copy(j) }, 3) }, 2);
        out[r] = eval_and_free(pd_subst(f, k, &A, vals, kv));
        expr_free(kv);
        for (size_t i = 0; i < A.n; i++) expr_free(vals[i]);
        if (!out[r]) { for (int64_t q = 0; q < r; q++) expr_free(out[q]); ok = false; }
    }
    free(vals);
    free(A.a);
    if (!ok) { free(out); return NULL; }
    *m_out = m;
    return out;
}

static void pd_free_residues(Expr** fr, int64_t m) {
    if (!fr) return;
    for (int64_t r = 0; r < m; r++) expr_free(fr[r]);
    free(fr);
}

/* Does f_r(j) tend to 0 as j -> Infinity?  +1 proved, -1 disproved, 0 not
 * decided.  Read from the growth; otherwise a bounded Limit. */
int sum_periodic_term_test(Expr* fr, Expr* j) {
    if (!fr) return 0;
    if (sum_free_of(fr, j)) {
        if (fr->type == EXPR_INTEGER) return fr->data.integer == 0 ? 1 : -1;
        if (expr_is_numeric_quantity(fr)) {
            Expr* z = sum_eval("PossibleZeroQ", (Expr*[]){ expr_copy(fr) }, 1);
            bool zero = pd_is_sym(z, SYM_True);
            if (z) expr_free(z);
            return zero ? 1 : -1;
        }
        return 0;
    }
    SumGrowth g;
    if (sum_term_growth(fr, j, &g)) {
        const double eps = 1e-12;
        if (g.geo < 1.0 - eps) return 1;
        if (g.geo > 1.0 + eps) return g.osc ? 0 : -1;
        if (g.ad < -eps || (fabs(g.ad) <= eps && g.lg < -eps)) return 1;
        return g.osc ? 0 : -1;
    }
    Expr* rule = pd_fn(SYM_Rule, (Expr*[]){ expr_copy(j), expr_new_symbol(SYM_Infinity) }, 2);
    Expr* lim = pd_fn(SYM_Limit, (Expr*[]){ expr_copy(fr), rule }, 2);
    unsigned long fired = mth_msg_fired_count();
    mth_msg_suppress_push();
    Expr* L = sum_eval(SYM_CPUTimeConstrained, (Expr*[]){ lim, sum_int(2),
                       expr_new_symbol(SYM_Indeterminate) }, 3);
    mth_msg_suppress_pop();
    mth_msg_fired_restore(fired);
    int v = 0;
    if (L && L->type == EXPR_INTEGER) v = L->data.integer == 0 ? 1 : -1;
    else if (L && pd_is_sym(L, SYM_Infinity)) v = -1;
    if (L) expr_free(L);
    return v;
}

/* The fresh index of the grouped sums. */
static Expr* pd_index(void) { return expr_new_symbol(intern_symbol("Sum`Private`period$j")); }

/* Sum of the residues, evaluated. */
static Expr* pd_total(Expr** fr, int64_t m) {
    Expr** a = malloc(sizeof(Expr*) * (size_t)m);
    for (int64_t r = 0; r < m; r++) a[r] = expr_copy(fr[r]);
    Expr* H = eval_and_free(pd_fn(SYM_Plus, a, (size_t)m));
    free(a);
    return H;
}

/* The verdict of the term test over all residues: -1 when one provably does
 * not tend to 0, +1 when all do, 0 otherwise. */
static int pd_terms_tend_to_zero(Expr** fr, int64_t m, Expr* j) {
    int all = 1;
    for (int64_t r = 0; r < m; r++) {
        int t = sum_periodic_term_test(fr[r], j);
        if (t < 0) return -1;
        if (t == 0) all = 0;
    }
    return all;
}

/* H (consumed) as one fraction when it is rational in j: the classes of a
 * rational term are each ~ c_r/j and their sum ~ 1/j^2, so summed apart they
 * cancel to a relative error that grows with j, which the tail of a numeric
 * sum samples far out. */
static Expr* pd_together_if_rational(Expr* H, Expr* j) {
    if (!H) return NULL;
    Expr* t = sum_eval("Together", (Expr*[]){ expr_copy(H) }, 1);
    Expr* num = sum_eval("Numerator", (Expr*[]){ expr_copy(t) }, 1);
    Expr* den = sum_eval("Denominator", (Expr*[]){ expr_copy(t) }, 1);
    Expr* pn = sum_eval("PolynomialQ", (Expr*[]){ num, expr_copy(j) }, 2);
    Expr* pdn = sum_eval("PolynomialQ", (Expr*[]){ den, expr_copy(j) }, 2);
    bool rat = pd_is_sym(pn, SYM_True) && pd_is_sym(pdn, SYM_True);
    if (pn) expr_free(pn);
    if (pdn) expr_free(pdn);
    if (!rat) { if (t) expr_free(t); return H; }
    expr_free(H);
    return t;
}

static int g_pd_depth = 0;

Expr* sum_periodic_group(Expr* f, Expr* k, Expr* n0, Expr* d, Expr* j, int64_t* m_out) {
    int64_t m = 0;
    *m_out = 0;
    g_pd_depth++;
    Expr** fr = sum_periodic_residues(f, k, n0, d, j, &m);
    Expr* H = NULL;
    if (fr && pd_terms_tend_to_zero(fr, m, j) > 0) {
        H = pd_together_if_rational(pd_total(fr, m), j);
        *m_out = m;
    }
    pd_free_residues(fr, m);
    g_pd_depth--;
    return H;
}

/* ------------------------------------------------------------------ */
/*  Sum`Periodic                                                        */
/* ------------------------------------------------------------------ */

/* ------------------------------------------------------------------ */
/*  Classes that are powers of linear forms: Hurwitz zeta              */
/* ------------------------------------------------------------------ */

/* The terms c (a j + b)^e of all classes, collected by order e. */
typedef struct {
    Expr* e;       /* order (owned)                                     */
    Expr* L;       /* leading coefficient Sum c a^e                     */
    Expr* val;     /* Sum c a^e Zeta[-e, b/a]              (e != -1)    */
    Expr* val1;    /* Sum c a^-1 (-PolyGamma[0, b/a] - Log[a])  (e = -1) */
} PdOrder;

typedef struct { PdOrder* o; size_t n, cap; } PdOrders;

static void pd_orders_free(PdOrders* O) {
    for (size_t w = 0; w < O->n; w++) {
        expr_free(O->o[w].e); expr_free(O->o[w].L); expr_free(O->o[w].val); expr_free(O->o[w].val1);
    }
    free(O->o);
    memset(O, 0, sizeof *O);
}

static Expr* pd_decide(Expr* cond) {
    Expr* c = eval_and_free(cond);
    if (!c || pd_is_sym(c, SYM_True) || pd_is_sym(c, SYM_False)) return c;
    return sum_eval(SYM_Refine, (Expr*[]){ c }, 1);
}

static Expr* pd_add(Expr* acc, Expr* t) {
    return eval_and_free(pd_fn(SYM_Plus, (Expr*[]){ acc, t }, 2));
}

/* Collect every term of every class; false when one is not c (a j + b)^e
 * with a > 0 and b > 0 numbers (every base positive on j >= 0). */
static bool pd_orders(Expr** fr, int64_t m, Expr* j, PdOrders* O) {
    memset(O, 0, sizeof *O);
    for (int64_t r = 0; r < m; r++) {
        Expr* x = fr[r];
        if (x->type == EXPR_INTEGER && x->data.integer == 0) continue;
        Expr* const* ta = &x;
        size_t nt = 1;
        if (pd_head(x, SYM_Plus)) { ta = x->data.function.args; nt = x->data.function.arg_count; }
        for (size_t i = 0; i < nt; i++) {
            Expr *c = NULL, *a = NULL, *b = NULL, *e = NULL;
            if (!sum_power_of_linear(ta[i], j, &c, &a, &b, &e)) { pd_orders_free(O); return false; }
            Expr* pos = pd_decide(pd_fn(SYM_And, (Expr*[]){
                            pd_fn(SYM_Greater, (Expr*[]){ expr_copy(a), sum_int(0) }, 2),
                            pd_fn(SYM_Greater, (Expr*[]){ expr_copy(b), sum_int(0) }, 2) }, 2));
            bool p = pd_is_sym(pos, SYM_True);
            if (pos) expr_free(pos);
            if (!p) {
                expr_free(c); expr_free(a); expr_free(b); expr_free(e);
                pd_orders_free(O);
                return false;
            }
            size_t w = 0;
            while (w < O->n && !expr_eq(O->o[w].e, e)) w++;
            if (w == O->n) {
                if (O->n == O->cap) {
                    O->cap = O->cap ? 2 * O->cap : 4;
                    O->o = realloc(O->o, sizeof(PdOrder) * O->cap);
                }
                O->o[w].e = expr_copy(e);
                O->o[w].L = sum_int(0);
                O->o[w].val = sum_int(0);
                O->o[w].val1 = sum_int(0);
                O->n++;
            }
            PdOrder* o = &O->o[w];
            Expr* x0 = sum_eval("Together", (Expr*[]){
                           pd_fn(SYM_Times, (Expr*[]){ b,
                               pd_fn(SYM_Power, (Expr*[]){ expr_copy(a), sum_int(-1) }, 2) }, 2) }, 1);
            o->L = pd_add(o->L, pd_fn(SYM_Times, (Expr*[]){ expr_copy(c),
                                    pd_fn(SYM_Power, (Expr*[]){ expr_copy(a), expr_copy(e) }, 2) }, 2));
            /* Order 1 (e = -1): the digamma form, as Zeta[1, x] is a pole.
             * Any other order: c a^e Zeta[-e, b/a]. */
            if (e->type == EXPR_INTEGER && e->data.integer == -1) {
                expr_free(e);
                o->val1 = pd_add(o->val1, pd_fn(SYM_Times, (Expr*[]){ c,
                              pd_fn(SYM_Power, (Expr*[]){ expr_copy(a), sum_int(-1) }, 2),
                              pd_fn(SYM_Plus, (Expr*[]){
                                  pd_fn(SYM_Times, (Expr*[]){ sum_int(-1),
                                      pd_fn(SYM_PolyGamma, (Expr*[]){ sum_int(0), x0 }, 2) }, 2),
                                  pd_fn(SYM_Times, (Expr*[]){ sum_int(-1),
                                      pd_fn(SYM_Log, (Expr*[]){ a }, 1) }, 2) }, 2) }, 3));
            } else {
                Expr* s = sum_eval("Times", (Expr*[]){ sum_int(-1), expr_copy(e) }, 2);
                o->val = pd_add(o->val, pd_fn(SYM_Times, (Expr*[]){ c,
                             pd_fn(SYM_Power, (Expr*[]){ a, e }, 2),
                             pd_fn(SYM_Zeta, (Expr*[]){ s, x0 }, 2) }, 3));
            }
        }
    }
    return true;
}

/* Is the leading coefficient L zero?  +1 proved (Together, then a quiet
 * Simplify), -1 a number clearly away from 0, 0 undecided. */
static int pd_is_zero(Expr* L) {
    Expr* t = sum_eval("Together", (Expr*[]){ expr_copy(L) }, 1);
    bool z = t && t->type == EXPR_INTEGER && t->data.integer == 0;
    if (t) expr_free(t);
    if (z) return 1;
    unsigned long fired = mth_msg_fired_count();
    mth_msg_suppress_push();
    Expr* sm = sum_eval("Simplify", (Expr*[]){ expr_copy(L) }, 1);
    Expr* nv = sum_eval("Abs", (Expr*[]){ sum_eval("N", (Expr*[]){ expr_copy(L) }, 1) }, 1);
    mth_msg_suppress_pop();
    mth_msg_fired_restore(fired);
    int v = 0;
    if (sm && sm->type == EXPR_INTEGER && sm->data.integer == 0) v = 1;
    else if (nv && nv->type == EXPR_REAL && nv->data.real > 1e-10) v = -1;
    if (sm) expr_free(sm);
    if (nv) expr_free(nv);
    return v;
}

/* The convergence condition of one order: Re s > 1, or Re s > 0 when its
 * leading coefficient vanishes.  Owned True / False / open condition. */
static Expr* pd_order_condition(const PdOrder* o, int* lz) {
    *lz = pd_is_zero(o->L);
    Expr* s = sum_eval("Times", (Expr*[]){ sum_int(-1), expr_copy(o->e) }, 2);
    return pd_decide(pd_fn(SYM_Greater, (Expr*[]){
               pd_fn(SYM_Re, (Expr*[]){ s }, 1), sum_int(*lz > 0 ? 0 : 1) }, 2));
}

/* Convergence of the series from its orders: YES when every order's
 * condition holds; NO when one order with a nonzero leading coefficient has
 * Re s <= 1 (no other order can cancel its partial sums, which grow like
 * j^(1 - Re s) or Log[j]), or a cancelled one has Re s <= 0. */
static SumConvergence pd_orders_convergence(const PdOrders* O) {
    bool all = true;
    for (size_t w = 0; w < O->n; w++) {
        int lz;
        Expr* cs = pd_order_condition(&O->o[w], &lz);
        bool t = pd_is_sym(cs, SYM_True), f = pd_is_sym(cs, SYM_False);
        if (cs) expr_free(cs);
        if (f && lz != 0) return SUM_CONV_NO;
        if (!t) all = false;
    }
    return all ? SUM_CONV_YES : SUM_CONV_UNKNOWN;
}

/* The closed form of Sum_{j >= 0} Sum_r f_r(j) from its orders; NULL when a
 * condition is false.  Open conditions become a ConditionalExpression when
 * `simplify` (the symbolic Sum), and decline otherwise (NSum). */
static Expr* pd_hurwitz(Expr** fr, int64_t m, Expr* j, bool simplify) {
    PdOrders O;
    if (!pd_orders(fr, m, j, &O)) return NULL;
    if (O.n == 0) { pd_orders_free(&O); return NULL; }
    Expr* total = sum_int(0);
    Expr* cond = NULL;
    bool ok = true;
    for (size_t w = 0; w < O.n && ok; w++) {
        const PdOrder* o = &O.o[w];
        int lz;
        Expr* cs = pd_order_condition(o, &lz);
        if (!cs || pd_is_sym(cs, SYM_False)) { if (cs) expr_free(cs); ok = false; break; }
        if (!pd_is_sym(cs, SYM_True))
            cond = cond ? eval_and_free(pd_fn(SYM_And, (Expr*[]){ cond, cs }, 2)) : cs;
        else
            expr_free(cs);
        bool one = o->e->type == EXPR_INTEGER && o->e->data.integer == -1;
        total = pd_add(total, expr_copy(one ? o->val1 : o->val));
    }
    pd_orders_free(&O);
    if (!ok || (cond && !simplify)) {
        expr_free(total);
        if (cond) expr_free(cond);
        return NULL;
    }
    if (!simplify) return total;
    /* Gauss's digamma theorem makes PolyGamma[0, p/q] elementary; the
     * expanded form is kept only when Simplify finds it no larger.  Quiet:
     * the simplification is not the user's computation. */
    unsigned long fired = mth_msg_fired_count();
    mth_msg_suppress_push();
    Expr* fe = sum_eval("FunctionExpand", (Expr*[]){ expr_copy(total) }, 1);
    Expr* simp = sum_eval("Simplify", (Expr*[]){ fe }, 1);
    Expr* plain = sum_eval("Simplify", (Expr*[]){ expr_copy(total) }, 1);
    mth_msg_suppress_pop();
    mth_msg_fired_restore(fired);
    Expr* best;
    if (simp && plain && simp_default_complexity(simp) <= simp_default_complexity(plain)) {
        best = simp; expr_free(plain);
    } else if (plain) {
        best = plain; if (simp) expr_free(simp);
    } else {
        best = expr_copy(total); if (simp) expr_free(simp);
    }
    expr_free(total);
    if (cond)
        best = eval_and_free(pd_fn(SYM_ConditionalExpression, (Expr*[]){ best, cond }, 2));
    return best;
}

Expr* sum_periodic_hurwitz(Expr* f, Expr* k, Expr* n0, Expr* d) {
    Expr* j = pd_index();
    int64_t m = 0;
    g_pd_depth++;
    Expr** fr = sum_periodic_residues(f, k, n0, d, j, &m);
    g_pd_depth--;
    Expr* out = NULL;
    if (fr && pd_terms_tend_to_zero(fr, m, j) >= 0) out = pd_hurwitz(fr, m, j, false);
    pd_free_residues(fr, m);
    expr_free(j);
    return out;
}

SumConvergence sum_periodic_convergence(Expr* f, Expr* k) {
    if (g_pd_depth > 0) return SUM_CONV_UNKNOWN;     /* H is atom-free; no nesting */
    Expr* j = pd_index();
    Expr* zero = sum_int(0);
    Expr* one = sum_int(1);
    int64_t m = 0;
    g_pd_depth++;
    Expr** fr = sum_periodic_residues(f, k, zero, one, j, &m);
    SumConvergence v = SUM_CONV_UNKNOWN;
    if (fr) {
        int tt = pd_terms_tend_to_zero(fr, m, j);
        PdOrders O;
        if (tt < 0) v = SUM_CONV_NO;
        else if (pd_orders(fr, m, j, &O)) {
            /* powers of linear forms: decided order by order */
            v = O.n ? pd_orders_convergence(&O) : SUM_CONV_YES;
            pd_orders_free(&O);
        } else if (tt > 0) {
            Expr* H = pd_together_if_rational(pd_total(fr, m), j);
            v = sum_series_convergence(H, j);
            expr_free(H);
        }
        pd_free_residues(fr, m);
    }
    g_pd_depth--;
    expr_free(zero); expr_free(one); expr_free(j);
    return v;
}

/* Any other atom-free H: Sum itself, quietly (a declined stage must not
 * leave a message about an internal sum). */
static Expr* pd_sum_grouped(Expr* H, Expr* j) {
    if (H->type == EXPR_INTEGER && H->data.integer == 0) return sum_int(0);
    if (sum_series_convergence(H, j) != SUM_CONV_YES) return NULL;
    Expr* rat = sum_eval("Together", (Expr*[]){ expr_copy(H) }, 1);
    Expr* it = pd_fn(SYM_List, (Expr*[]){ expr_copy(j), sum_int(0), expr_new_symbol(SYM_Infinity) }, 3);
    unsigned long fired = mth_msg_fired_count();
    mth_msg_suppress_push();
    Expr* r = sum_eval(SYM_Sum, (Expr*[]){ rat, it }, 2);
    mth_msg_suppress_pop();
    mth_msg_fired_restore(fired);
    if (!r || !sum_free_of(r, j) || pd_mentions(r, SYM_Sum) ||
        pd_mentions(r, SYM_Indeterminate) || pd_mentions(r, SYM_ComplexInfinity)) {
        if (r) expr_free(r);
        return NULL;
    }
    /* The classes' digamma terms combine (Mod[n, 3]/(n (n + 1)) is Log[3]);
     * Simplify is kept when it is no larger. */
    fired = mth_msg_fired_count();
    mth_msg_suppress_push();
    Expr* sm = sum_eval("Simplify", (Expr*[]){ expr_copy(r) }, 1);
    mth_msg_suppress_pop();
    mth_msg_fired_restore(fired);
    if (sm && simp_default_complexity(sm) <= simp_default_complexity(r)) { expr_free(r); return sm; }
    if (sm) expr_free(sm);
    return r;
}

Expr* builtin_sum_periodic(Expr* res);

Expr* builtin_sum_periodic(Expr* res) {
    Expr *f, *var, *imin, *imax;
    bool definite;
    if (!sum_stage_args(res, &f, &var, &imin, &imax, &definite)) return NULL;
    if (!definite || !is_infinity_sym(imax) || imin->type != EXPR_INTEGER) return NULL;
    if (var->type != EXPR_SYMBOL) return NULL;

    Expr* fn = evaluate(f);
    if (!fn) return NULL;
    Expr* j = pd_index();
    Expr* one = sum_int(1);
    int64_t m = 0;
    g_pd_depth++;
    Expr** fr = sum_periodic_residues(fn, var, imin, one, j, &m);
    g_pd_depth--;
    expr_free(fn);
    expr_free(one);
    Expr* out = NULL;
    /* The Hurwitz conditions (Re s > 1, or Re s > 0 with the leading
     * coefficient cancelled) imply that every class tends to 0, so a symbolic
     * order, which the term test cannot decide, is still summed there. */
    int tt = fr ? pd_terms_tend_to_zero(fr, m, j) : -1;
    if (tt >= 0) {
        out = pd_hurwitz(fr, m, j, true);
        if (!out && tt > 0) {
            Expr* H = pd_total(fr, m);
            out = pd_sum_grouped(H, j);
            expr_free(H);
        }
    }
    pd_free_residues(fr, m);
    expr_free(j);
    return out;
}

void sum_periodic_init(void) {
    /* nesting counters a TimeConstrained unwind must restore */
    tc_register_unwind_counter(&g_pd_depth);
    symtab_add_builtin("Sum`Periodic", builtin_sum_periodic);
    symtab_get_def("Sum`Periodic")->attributes |= ATTR_PROTECTED;
    symtab_set_docstring("Sum`Periodic",
        "Sum`Periodic[f, i, imin, Infinity] sums a term with a periodic coefficient "
        "(Mod[P(i), q], JacobiSymbol, DirichletCharacter, or a root-of-unity power or "
        "trigonometric function of rational frequency inside another function) by "
        "residue class modulo the least common period m: the m atom-free classes are "
        "summed together, by the Hurwitz zeta function (the regularised digamma "
        "combination at order 1) or by Sum on their total. Declines a series whose "
        "terms are not shown to tend to 0.");
}
