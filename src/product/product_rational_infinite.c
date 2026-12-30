/*
 * product_rational_infinite.c -- Product`RationalInfinite: convergent infinite
 * rational products with complex-conjugate roots, via the Gamma canonical form.
 *
 * A convergent product with unit step,
 *   prod_{k=a}^Inf  c * prod_i (k-alpha_i)^{m_i} / prod_j (k-beta_j)^{n_j},
 * converges to a nonzero limit iff c==1, the degrees balance, and the sums of
 * roots balance (the 1/k term vanishes).  Then
 *   prod_{k=a}^Inf R(k) = prod_j Gamma(a-beta_j)^{n_j} / prod_i Gamma(a-alpha_i)^{m_i}.
 *
 * The resulting product of Gammas at rational / complex-conjugate arguments is
 * reduced to elementary closed form in C:
 *   - integer shift  Gamma(z+1) = z Gamma(z)  to bring Re(z) into (0,1];
 *   - cancellation of equal arguments (opposite exponent);
 *   - conjugate pairs  Gamma(1+ib)Gamma(1-ib) = Pi b / Sinh(Pi b),
 *                      Gamma(1/2+ib)Gamma(1/2-ib) = Pi / Cosh(Pi b);
 *   - real reflection  Gamma(r)Gamma(1-r) = Pi / Sin(Pi r).
 * A residual complex Gamma that does not collapse -> bail (NULL).  The candidate
 * is numerically checked against the raw Gamma product before it is returned.
 *
 * Examples:  prod_{k>=2} (k^2-1)/(k^2+1) = Pi/Sinh[Pi];
 *            prod_{k>=2} (k^3-1)/(k^3+1) = 2/3.
 *
 * This stage runs only when a genuine COMPLEX root is present; all-real-root
 * products are left to the (already working) Product`Infinite limit route.
 *
 * Memory contract: takes ownership of res but must not free it; returns an owned
 * closed form or NULL to fall through.
 */

#include "product_internal.h"
#include "symtab.h"
#include "eval.h"
#include "expr.h"
#include "attr.h"
#include "arithmetic.h"   /* arith_warnings_muted */
#include "sym_names.h"
#include "poly.h"
#include <string.h>
#include <stdlib.h>
#include <stdio.h>
#include "message.h"   /* mth_message: Quiet/Check funnel */

static bool is_inf_sym(const Expr* e) {
    return e->type == EXPR_SYMBOL && e->data.symbol.name == SYM_Infinity;
}


/* evaluate(Head[a]) for a single copied arg. */
static Expr* fn1(const char* head, Expr* a) {
    Expr* e = expr_new_function(expr_new_symbol(head), (Expr*[]){ expr_copy(a) }, 1);
    Expr* r = evaluate(e);
    expr_free(e);
    return r;
}

/* PossibleZeroQ[e] == True (consumes e). */
static bool zeroq(Expr* e) {
    Expr* r = expr_new_function(expr_new_symbol(SYM_PossibleZeroQ), (Expr*[]){ e }, 1);
    Expr* v = evaluate(r);
    expr_free(r);
    bool yes = (v && v->type == EXPR_SYMBOL && v->data.symbol.name == SYM_True);
    if (v) expr_free(v);
    return yes;
}

/* evaluate boolean cmp(a,b) and test for literal True.  a is copied; b is
 * ADOPTED (freed here) so callers may pass a fresh temporary. */
static bool cmp_true(const char* head, Expr* a, Expr* b) {
    Expr* e = expr_new_function(expr_new_symbol(head),
                  (Expr*[]){ expr_copy(a), b }, 2);   /* adopts b */
    Expr* v = evaluate(e);
    expr_free(e);
    bool yes = (v && v->type == EXPR_SYMBOL && v->data.symbol.name == SYM_True);
    if (v) expr_free(v);
    return yes;
}

/* pref <- evaluate(Times[pref, factor^exp]); factor copied, pref adopted. */
static Expr* mul_pow(Expr* pref, Expr* factor, int exp) {
    Expr* p = expr_new_function(expr_new_symbol(SYM_Power),
                  (Expr*[]){ expr_copy(factor), expr_new_integer(exp) }, 2);
    Expr* t = expr_new_function(expr_new_symbol(SYM_Times),
                  (Expr*[]){ pref, p }, 2);   /* adopts pref, p */
    Expr* r = evaluate(t);
    expr_free(t);
    return r;
}

typedef struct { Expr* arg; int exp; } GT;

static void free_roots(Expr** r, int* m, size_t n) {
    if (r) { for (size_t i = 0; i < n; i++) expr_free(r[i]); free(r); }
    free(m);
}

/* Set by Product`RationalInfiniteReal: the all-real-root case is accepted too.
 * That entry runs AFTER Product`Infinite's limit route in the cascade, so the
 * products that route already closes keep their form; the Gamma canonical form
 * is valid for any roots and catches what the limit route cannot take (Wallis:
 * prod 4k^2/(4k^2 - 1) = Pi/2, whose partial-product limit needs Gamma
 * asymptotics). */
static bool g_ri_allow_real = false;

/* Roots of a polynomial whose irreducible factor(s) of degree >= 3 have
 * numeric coefficients and solve in radicals: prod_rational_roots takes the
 * linear and quadratic factors, this takes the rest by Solve (k^4 + 1 has
 * the roots (+-1 +- I)/Sqrt[2]).  Each root is ComplexExpanded (the
 * coefficients are numeric, so no symbol is assumed real).  False when a
 * factor does not solve to exactly deg explicit radical roots. */
static bool ri_roots_radical(Expr* e, Expr* var, Expr** lead_out,
                             Expr*** roots_out, int** mults_out, size_t* n_out) {
    Expr* fl = prod_eval("FactorList", (Expr*[]){ expr_copy(e) }, 1);
    if (!(fl->type == EXPR_FUNCTION && fl->data.function.head->type == EXPR_SYMBOL
          && fl->data.function.head->data.symbol.name == SYM_List)) {
        expr_free(fl); return false;
    }
    Expr* lead = expr_new_integer(1);
    size_t cap = 8, n = 0;
    Expr** roots = malloc(sizeof(Expr*) * cap);
    int* mults = malloc(sizeof(int) * cap);
    bool ok = true;
    for (size_t i = 0; ok && i < fl->data.function.arg_count; i++) {
        Expr* pr = fl->data.function.args[i];
        if (!(pr->type == EXPR_FUNCTION && pr->data.function.arg_count == 2
              && pr->data.function.args[1]->type == EXPR_INTEGER)) { ok = false; break; }
        Expr* g = pr->data.function.args[0];
        int m = (int)pr->data.function.args[1]->data.integer;
        if (prod_free_of(g, var)) {
            lead = mul_pow(lead, g, m);
            continue;
        }
        Expr* vars[1] = { var };
        Expr* ge = prod_eval("Expand", (Expr*[]){ expr_copy(g) }, 1);
        int deg = is_polynomial(ge, vars, 1) ? get_degree_poly(ge, var) : -1;
        if (deg < 1 || deg > 8 || m < 1) { expr_free(ge); ok = false; break; }
        Expr* lc = get_coeff(ge, var, deg);
        Expr* nq = prod_eval("NumericQ", (Expr*[]){ prod_eval("Plus", (Expr*[]){
                       expr_copy(ge), prod_eval("Times", (Expr*[]){ expr_new_integer(-1),
                           expr_copy(lc), prod_eval("Power", (Expr*[]){ expr_copy(var),
                               expr_new_integer(deg) }, 2) }, 3) }, 2) }, 1);
        bool numeric = deg <= 2 || (nq->type == EXPR_SYMBOL && nq->data.symbol.name == SYM_True);
        expr_free(nq);
        if (!numeric) { expr_free(lc); expr_free(ge); ok = false; break; }
        lead = mul_pow(lead, lc, m);
        expr_free(lc);
        /* var /. Solve[g == 0, var] */
        Expr* sol = prod_eval("Solve", (Expr*[]){ prod_eval("Equal", (Expr*[]){
                        ge, expr_new_integer(0) }, 2), expr_copy(var) }, 2);   /* adopts ge */
        Expr* rv = prod_eval("ReplaceAll", (Expr*[]){ expr_copy(var), sol }, 2); /* adopts sol */
        Expr* hasroot = prod_eval("FreeQ", (Expr*[]){ expr_copy(rv), expr_new_symbol("Root") }, 2);
        bool free_root = hasroot->type == EXPR_SYMBOL && hasroot->data.symbol.name == SYM_True;
        expr_free(hasroot);
        if (!free_root || !(rv->type == EXPR_FUNCTION && rv->data.function.head->type == EXPR_SYMBOL
                            && rv->data.function.head->data.symbol.name == SYM_List
                            && rv->data.function.arg_count == (size_t)deg)) {
            expr_free(rv); ok = false; break;
        }
        for (size_t j = 0; j < rv->data.function.arg_count; j++) {
            Expr* rj = rv->data.function.args[j];
            if (!prod_free_of(rj, var)) { ok = false; break; }
            if (n == cap) {
                cap *= 2;
                roots = realloc(roots, sizeof(Expr*) * cap);
                mults = realloc(mults, sizeof(int) * cap);
            }
            roots[n] = deg <= 2 ? expr_copy(rj)
                                : prod_eval("ComplexExpand", (Expr*[]){ expr_copy(rj) }, 1);
            mults[n] = m;
            n++;
        }
        expr_free(rv);
    }
    expr_free(fl);
    if (!ok) { free_roots(roots, mults, n); expr_free(lead); return false; }
    *lead_out = lead; *roots_out = roots; *mults_out = mults; *n_out = n;
    return true;
}

/* Free parameters of e: the non-numeric symbols in argument position. */
static void ri_collect_params(const Expr* e, Expr*** syms, size_t* n, size_t* cap) {
    if (e->type == EXPR_SYMBOL) {
        Expr* nq = prod_eval("NumericQ", (Expr*[]){ expr_copy((Expr*)e) }, 1);
        bool num = nq->type == EXPR_SYMBOL && nq->data.symbol.name == SYM_True;
        expr_free(nq);
        if (num) return;
        for (size_t i = 0; i < *n; i++) if (expr_eq((*syms)[i], e)) return;
        if (*n == *cap) { *cap = *cap ? 2 * *cap : 4; *syms = realloc(*syms, sizeof(Expr*) * *cap); }
        (*syms)[(*n)++] = expr_copy((Expr*)e);
        return;
    }
    if (e->type != EXPR_FUNCTION) return;
    for (size_t i = 0; i < e->data.function.arg_count; i++)
        ri_collect_params(e->data.function.args[i], syms, n, cap);
}

/* e with each free parameter replaced by a fixed generic rational, for the
 * numeric guard (the closed form is derived exactly; the guard confirms it at
 * one generic point).  Consumes e. */
static Expr* ri_sample_params(Expr* e) {
    static const int64_t num[] = { 3, 5, 7, 11, 13, 17 };
    static const int64_t den[] = { 7, 9, 11, 13, 17, 19 };
    Expr** syms = NULL;
    size_t n = 0, cap = 0;
    ri_collect_params(e, &syms, &n, &cap);
    for (size_t i = 0; i < n; i++) {
        Expr* val = expr_new_function(expr_new_symbol(SYM_Rational), (Expr*[]){
                        expr_new_integer(num[i % 6] + (int64_t)(i / 6)),
                        expr_new_integer(den[i % 6]) }, 2);
        Expr* ne = prod_subst(e, syms[i], val);
        expr_free(val); expr_free(e); expr_free(syms[i]);
        e = ne;
    }
    free(syms);
    return e;
}

/* The quadratic formula leaves roots like +-Sqrt[-x^2]; the Gamma form is
 * symmetric in the roots of each factor, so any square root of the
 * discriminant gives the same value, and PowerExpand's (I x) gives the
 * readable Sinh form (1 - x^4/k^4 -> Sin[Pi x] Sinh[Pi x]/(Pi^2 x^2)).
 * The rewritten roots are used only when they still multiply out to poly. */
static void ri_tidy_roots(Expr* poly, Expr* var, Expr* lead, Expr** roots, int* mults, size_t n) {
    if (n == 0) return;
    Expr** nr = malloc(sizeof(Expr*) * n);
    bool changed = false;
    for (size_t i = 0; i < n; i++) {
        nr[i] = prod_eval("PowerExpand", (Expr*[]){ expr_copy(roots[i]) }, 1);
        if (!expr_eq(nr[i], roots[i])) changed = true;
    }
    if (changed) {
        Expr* prod = expr_copy(lead);
        for (size_t i = 0; i < n; i++)
            prod = prod_eval("Times", (Expr*[]){ prod, prod_eval("Power", (Expr*[]){
                       prod_eval("Plus", (Expr*[]){ expr_copy(var), prod_eval("Times",
                           (Expr*[]){ expr_new_integer(-1), expr_copy(nr[i]) }, 2) }, 2),
                       expr_new_integer(mults[i]) }, 2) }, 2);
        Expr* d = prod_eval("Expand", (Expr*[]){ prod_eval("Plus", (Expr*[]){ prod,
                      prod_eval("Times", (Expr*[]){ expr_new_integer(-1), expr_copy(poly) }, 2) }, 2) }, 1);
        bool same = d->type == EXPR_INTEGER && d->data.integer == 0;
        expr_free(d);
        if (same) {
            for (size_t i = 0; i < n; i++) { expr_free(roots[i]); roots[i] = nr[i]; nr[i] = NULL; }
        }
    }
    for (size_t i = 0; i < n; i++) if (nr[i]) expr_free(nr[i]);
    free(nr);
}

Expr* builtin_product_rational_infinite(Expr* res) {
    Expr *f, *var, *imin, *imax;
    bool definite;
    if (!product_stage_args(res, &f, &var, &imin, &imax, &definite)) return NULL;
    if (!definite || !is_inf_sym(imax)) return NULL;
    if (prod_has_symbolic_power(f, var)) return NULL;

    /* Rational split. */
    Expr* tog = prod_eval("Together",    (Expr*[]){ expr_copy(f) }, 1);
    Expr* num = prod_eval("Numerator",   (Expr*[]){ expr_copy(tog) }, 1);
    Expr* den = prod_eval("Denominator", (Expr*[]){ tog }, 1);   /* adopts tog */

    Expr *leadN = NULL, *leadD = NULL, **rootsN = NULL, **rootsD = NULL;
    int *multsN = NULL, *multsD = NULL;
    size_t nN = 0, nD = 0;
    bool okN = false, okD = false;
    bool gotN = prod_rational_roots(num, var, &leadN, &rootsN, &multsN, &nN, &okN);
    bool gotD = prod_rational_roots(den, var, &leadD, &rootsD, &multsD, &nD, &okD);
    /* An irreducible factor of degree >= 3 (k^4 + 1): roots in radicals. */
    if (gotN && !okN) {
        free_roots(rootsN, multsN, nN); expr_free(leadN);
        rootsN = NULL; multsN = NULL; leadN = NULL; nN = 0;
        okN = ri_roots_radical(num, var, &leadN, &rootsN, &multsN, &nN);
    }
    if (gotD && !okD) {
        free_roots(rootsD, multsD, nD); expr_free(leadD);
        rootsD = NULL; multsD = NULL; leadD = NULL; nD = 0;
        okD = ri_roots_radical(den, var, &leadD, &rootsD, &multsD, &nD);
    }
    if (gotN && okN) ri_tidy_roots(num, var, leadN, rootsN, multsN, nN);
    if (gotD && okD) ri_tidy_roots(den, var, leadD, rootsD, multsD, nD);
    expr_free(num); expr_free(den);
    if (!gotN || !gotD || !okN || !okD) {
        if (gotN) free_roots(rootsN, multsN, nN);
        if (gotD) free_roots(rootsD, multsD, nD);
        if (leadN) expr_free(leadN);
        if (leadD) expr_free(leadD);
        return NULL;
    }

    #define RI_CLEAN() do { free_roots(rootsN, multsN, nN); free_roots(rootsD, multsD, nD); \
                            expr_free(leadN); expr_free(leadD); } while (0)

    /* Require at least one genuine complex root; all-real cases are handled by
     * the existing Product`Infinite limit route.  (zeroq consumes its arg.) */
    bool any_complex = false;
    for (size_t i = 0; i < nN; i++) {
        Expr* im = fn1("Im", rootsN[i]);
        bool z = zeroq(im);   /* consumes im */
        if (!z) { any_complex = true; break; }
    }
    if (!any_complex) for (size_t i = 0; i < nD; i++) {
        Expr* im = fn1("Im", rootsD[i]);
        bool z = zeroq(im);
        if (!z) { any_complex = true; break; }
    }
    if (!any_complex && !g_ri_allow_real) { RI_CLEAN(); return NULL; }

    /* --- Convergence gate. --- */
    /* c = leadN/leadD == 1 */
    Expr* c = prod_div(leadN, leadD);
    Expr* cm1 = expr_new_function(expr_new_symbol(SYM_Plus),
                    (Expr*[]){ c, expr_new_integer(-1) }, 2);   /* adopts c */
    if (!zeroq(cm1)) { RI_CLEAN(); return NULL; }   /* cm1 consumed */

    /* degree balance */
    int degN = 0, degD = 0;
    for (size_t i = 0; i < nN; i++) degN += multsN[i];
    for (size_t i = 0; i < nD; i++) degD += multsD[i];
    if (degN != degD) { prod_warn_div(); RI_CLEAN(); return NULL; }

    /* root-sum balance: sum m_i alpha_i == sum n_j beta_j */
    Expr* sumN = expr_new_integer(0);
    for (size_t i = 0; i < nN; i++) {
        Expr* t = expr_new_function(expr_new_symbol(SYM_Times),
                      (Expr*[]){ expr_new_integer(multsN[i]), expr_copy(rootsN[i]) }, 2);
        Expr* s = expr_new_function(expr_new_symbol(SYM_Plus), (Expr*[]){ sumN, t }, 2);
        sumN = evaluate(s); expr_free(s);
    }
    Expr* sumD = expr_new_integer(0);
    for (size_t j = 0; j < nD; j++) {
        Expr* t = expr_new_function(expr_new_symbol(SYM_Times),
                      (Expr*[]){ expr_new_integer(multsD[j]), expr_copy(rootsD[j]) }, 2);
        Expr* s = expr_new_function(expr_new_symbol(SYM_Plus), (Expr*[]){ sumD, t }, 2);
        sumD = evaluate(s); expr_free(s);
    }
    Expr* diffS = expr_new_function(expr_new_symbol(SYM_Plus),
                      (Expr*[]){ sumN, expr_new_function(expr_new_symbol(SYM_Times),
                                     (Expr*[]){ expr_new_integer(-1), sumD }, 2) }, 2); /* adopts */
    /* |prod| ~ n^Re[lambda], lambda = sum beta - sum alpha = -diffS.  A
     * nonzero diffS is divergence only when Re[lambda] > 0 is provable; for
     * Re[lambda] < 0 the product is 0, and a symbolic lambda of unknown sign
     * (Product[(k + a)/(k + b), ...]) proves nothing -- it used to give
     * Product::div. */
    Expr* diff_keep = expr_copy(diffS);
    if (!zeroq(diffS)) {
        Expr* re = prod_eval("Re", (Expr*[]){ diff_keep }, 1);
        Expr* lt = prod_eval("Less", (Expr*[]){ re, expr_new_integer(0) }, 2);
        if (prod_decide_true(lt)) prod_warn_div();
        RI_CLEAN(); return NULL;
    }
    expr_free(diff_keep);

    /* --- Build the Gamma multiset:  Gamma(imin - beta)^+n / Gamma(imin - alpha)^+... --- */
    size_t ntcap = nN + nD;
    GT* T = malloc(sizeof(GT) * (ntcap ? ntcap : 1));
    size_t nt = 0;
    Expr* rawG = expr_new_integer(1);   /* raw product for the numeric guard */
    bool bail = false;

    for (size_t j = 0; j < nD && !bail; j++) {   /* denominator -> +exp */
        Expr* arg = expr_new_function(expr_new_symbol(SYM_Plus),
                        (Expr*[]){ expr_copy(imin),
                                   expr_new_function(expr_new_symbol(SYM_Times),
                                       (Expr*[]){ expr_new_integer(-1), expr_copy(rootsD[j]) }, 2) }, 2);
        Expr* ae = evaluate(arg); expr_free(arg);
        T[nt].arg = ae; T[nt].exp = multsD[j]; nt++;
        Expr* g = fn1("Gamma", ae);
        rawG = mul_pow(rawG, g, multsD[j]); expr_free(g);
    }
    for (size_t i = 0; i < nN && !bail; i++) {   /* numerator -> -exp */
        Expr* arg = expr_new_function(expr_new_symbol(SYM_Plus),
                        (Expr*[]){ expr_copy(imin),
                                   expr_new_function(expr_new_symbol(SYM_Times),
                                       (Expr*[]){ expr_new_integer(-1), expr_copy(rootsN[i]) }, 2) }, 2);
        Expr* ae = evaluate(arg); expr_free(arg);
        T[nt].arg = ae; T[nt].exp = -multsN[i]; nt++;
        Expr* g = fn1("Gamma", ae);
        rawG = mul_pow(rawG, g, -multsN[i]); expr_free(g);
    }
    RI_CLEAN();
    #undef RI_CLEAN

    Expr* pref = expr_new_integer(1);

    /* (a) integer shift each arg into Re in (0,1]. */
    for (size_t i = 0; i < nt && !bail; i++) {
        int guard = 0;
        while (guard++ < 4096) {
            Expr* re = fn1("Re", T[i].arg);
            if (cmp_true("Greater", re, expr_new_integer(1) /* leaked copy below */)) {
                /* Gamma(z) = (z-1) Gamma(z-1). */
                expr_free(re);
                Expr* z1 = expr_new_function(expr_new_symbol(SYM_Plus),
                               (Expr*[]){ expr_copy(T[i].arg), expr_new_integer(-1) }, 2);
                Expr* z1e = evaluate(z1); expr_free(z1);
                pref = mul_pow(pref, z1e, T[i].exp);
                expr_free(T[i].arg); T[i].arg = z1e;
                continue;
            }
            bool le0 = cmp_true("LessEqual", re, expr_new_integer(0));
            expr_free(re);
            if (le0) {
                /* Gamma(z) = Gamma(z+1)/z -> factor z^(-exp); z must be nonzero. */
                if (zeroq(expr_copy(T[i].arg))) { bail = true; break; }
                pref = mul_pow(pref, T[i].arg, -T[i].exp);
                Expr* z1 = expr_new_function(expr_new_symbol(SYM_Plus),
                               (Expr*[]){ expr_copy(T[i].arg), expr_new_integer(1) }, 2);
                Expr* z1e = evaluate(z1); expr_free(z1);
                expr_free(T[i].arg); T[i].arg = z1e;
                continue;
            }
            break;
        }
    }

    /* Cache Re/Im per term. */
    Expr** RE = malloc(sizeof(Expr*) * (nt ? nt : 1));
    Expr** IM = malloc(sizeof(Expr*) * (nt ? nt : 1));
    for (size_t i = 0; i < nt; i++) { RE[i] = fn1("Re", T[i].arg); IM[i] = fn1("Im", T[i].arg); }

    /* (b) cancel equal args (opposite exponent). */
    for (size_t i = 0; i < nt; i++) {
        if (T[i].exp == 0) continue;
        for (size_t j = i + 1; j < nt; j++) {
            if (T[j].exp == 0) continue;
            Expr* d = expr_new_function(expr_new_symbol(SYM_Plus),
                          (Expr*[]){ expr_copy(T[i].arg),
                                     expr_new_function(expr_new_symbol(SYM_Times),
                                         (Expr*[]){ expr_new_integer(-1), expr_copy(T[j].arg) }, 2) }, 2);
            if (zeroq(d)) { T[i].exp += T[j].exp; T[j].exp = 0; if (T[i].exp == 0) break; }
        }
    }

    /* (b2) arguments an integer apart: Gamma(z + d) = Gamma(z) (z)_d moves the
     * exponent onto Gamma(z) and a rational factor into the prefactor.  This
     * is what collapses a symbolic shift, which the Re-based shifting above
     * cannot place: Product[1 - 1/(k + a)^2, {k, 1, Infinity}] =
     * Gamma(1+a)^2/(Gamma(a) Gamma(2+a)) = a/(1 + a). */
    for (int changed = 1; changed && !bail; ) {
        changed = 0;
        for (size_t i = 0; i < nt && !changed; i++) {
            if (T[i].exp == 0) continue;
            for (size_t j = 0; j < nt && !changed; j++) {
                if (j == i || T[j].exp == 0) continue;
                Expr* d = prod_eval("Plus", (Expr*[]){ expr_copy(T[i].arg),
                              prod_eval("Times", (Expr*[]){ expr_new_integer(-1),
                                  expr_copy(T[j].arg) }, 2) }, 2);
                bool shift = d->type == EXPR_INTEGER && d->data.integer > 0
                             && d->data.integer <= 64;
                int64_t dd = shift ? d->data.integer : 0;
                expr_free(d);
                if (!shift) continue;
                /* Gamma(arg_j + dd) = Gamma(arg_j) prod_{t<dd} (arg_j + t) */
                for (int64_t t = 0; t < dd; t++) {
                    Expr* zt = prod_eval("Plus", (Expr*[]){ expr_copy(T[j].arg),
                                   expr_new_integer(t) }, 2);
                    pref = mul_pow(pref, zt, T[i].exp);
                    expr_free(zt);
                }
                T[j].exp += T[i].exp;
                T[i].exp = 0;
                changed = 1;
            }
        }
    }

    /* (c) conjugate pairs -> hyperbolic. */
    for (size_t i = 0; i < nt && !bail; i++) {
        if (T[i].exp == 0) continue;
        if (zeroq(expr_copy(IM[i]))) continue;   /* real term */
        /* find conjugate partner with equal exponent. */
        size_t part = nt;
        for (size_t j = 0; j < nt; j++) {
            if (j == i || T[j].exp != T[i].exp) continue;
            bool re_eq = zeroq(expr_new_function(expr_new_symbol(SYM_Plus),
                             (Expr*[]){ expr_copy(RE[i]),
                                        expr_new_function(expr_new_symbol(SYM_Times),
                                            (Expr*[]){ expr_new_integer(-1), expr_copy(RE[j]) }, 2) }, 2));
            bool im_opp = zeroq(expr_new_function(expr_new_symbol(SYM_Plus),
                             (Expr*[]){ expr_copy(IM[i]), expr_copy(IM[j]) }, 2));
            if (re_eq && im_opp) { part = j; break; }
        }
        if (part == nt) continue;   /* no partner -> residual (bails later) */
        Expr* bpos = fn1("Abs", IM[i]);
        Expr* pib = expr_new_function(expr_new_symbol(SYM_Times),
                        (Expr*[]){ expr_new_symbol(SYM_Pi), expr_copy(bpos) }, 2);
        Expr* pibe = evaluate(pib); expr_free(pib);
        Expr* factor;
        if (cmp_true("Equal", RE[i], expr_new_integer(1))) {
            /* Gamma(1+ib)Gamma(1-ib) = Pi b / Sinh(Pi b). */
            Expr* sh = fn1("Sinh", pibe);
            Expr* pib2 = expr_new_function(expr_new_symbol(SYM_Times),
                             (Expr*[]){ expr_new_symbol(SYM_Pi), expr_copy(bpos) }, 2);
            factor = prod_div(pib2, sh);
            expr_free(sh); expr_free(pib2);
        } else {
            /* Re == 1/2: Gamma(1/2+ib)Gamma(1/2-ib) = Pi / Cosh(Pi b). */
            Expr* half = expr_new_function(expr_new_symbol(SYM_Rational),
                             (Expr*[]){ expr_new_integer(1), expr_new_integer(2) }, 2);
            bool is_half = zeroq(expr_new_function(expr_new_symbol(SYM_Plus),
                              (Expr*[]){ expr_copy(RE[i]),
                                         expr_new_function(expr_new_symbol(SYM_Times),
                                             (Expr*[]){ expr_new_integer(-1), half }, 2) }, 2));
            /* another real part: leave the pair to the reflection step
             * (Gamma(z) Gamma(1 - z), which k^4 + 1 needs) */
            if (!is_half) { expr_free(pibe); expr_free(bpos); continue; }
            Expr* ch = fn1("Cosh", pibe);
            Expr* pi = expr_new_symbol(SYM_Pi);
            factor = prod_div(pi, ch);
            expr_free(ch); expr_free(pi);
        }
        expr_free(pibe); expr_free(bpos);
        pref = mul_pow(pref, factor, T[i].exp);
        expr_free(factor);
        T[i].exp = 0; T[part].exp = 0;
    }

    /* (d) reflection, for a real or a complex z:
     *   Gamma(z) Gamma(1-z) = Pi/Sin(Pi z),
     *   Gamma(z) Gamma(2-z) = (1-z) Pi/Sin(Pi z)   (Gamma(1+w) Gamma(1-w) = Pi w/Sin(Pi w)).
     * The roots of k^4 + 1 pair up the first way, the symbolic +-x of
     * 1 - x^4/k^4 the second.  The Sines are collected and a conjugate pair
     * is combined, Sin(Pi z) Sin(Pi Conjugate[z]) = (Cosh[2 Pi y] - Cos[2 Pi x])/2
     * (z = x + I y; Sin(Pi (1 - Conjugate[z])) is the same Sine). */
    Expr** SZ = malloc(sizeof(Expr*) * (nt ? nt : 1));
    int* SE = malloc(sizeof(int) * (nt ? nt : 1));
    size_t ns = 0;
    for (size_t i = 0; i < nt && !bail; i++) {
        if (T[i].exp == 0) continue;
        for (size_t j = i + 1; j < nt; j++) {
            if (T[j].exp != T[i].exp) continue;
            int kind = 0;
            for (int sum = 1; sum <= 2 && !kind; sum++)
                if (zeroq(expr_new_function(expr_new_symbol(SYM_Plus),
                        (Expr*[]){ expr_copy(T[i].arg), expr_copy(T[j].arg),
                                   expr_new_integer(-sum) }, 3)))
                    kind = sum;
            if (!kind) continue;
            Expr* pi = expr_new_symbol(SYM_Pi);
            pref = mul_pow(pref, pi, T[i].exp);
            expr_free(pi);
            if (kind == 2) {
                Expr* w = prod_eval("Plus", (Expr*[]){ expr_new_integer(1), prod_eval("Times",
                              (Expr*[]){ expr_new_integer(-1), expr_copy(T[i].arg) }, 2) }, 2);
                pref = mul_pow(pref, w, T[i].exp);
                expr_free(w);
            }
            SZ[ns] = expr_copy(T[i].arg); SE[ns] = T[i].exp; ns++;
            T[i].exp = 0; T[j].exp = 0;
            break;
        }
    }
    for (size_t i = 0; i < ns; i++) {
        if (SE[i] == 0) continue;
        Expr* zi_re = fn1("Re", SZ[i]);
        Expr* zi_im = fn1("Im", SZ[i]);
        size_t part = ns;
        if (!zeroq(expr_copy(zi_im))) {
            Expr* cz = prod_eval("Plus", (Expr*[]){ expr_copy(zi_re), prod_eval("Times",
                           (Expr*[]){ expr_new_integer(-1), expr_new_symbol(SYM_I),
                                      expr_copy(zi_im) }, 3) }, 2);
            for (size_t j = i + 1; j < ns && part == ns; j++) {
                if (SE[j] != SE[i]) continue;
                bool c1 = zeroq(prod_eval("Plus", (Expr*[]){ expr_copy(SZ[j]), prod_eval("Times",
                              (Expr*[]){ expr_new_integer(-1), expr_copy(cz) }, 2) }, 2));
                bool c2 = !c1 && zeroq(prod_eval("Plus", (Expr*[]){ expr_copy(SZ[j]),
                              expr_copy(cz), expr_new_integer(-1) }, 3));
                if (c1 || c2) part = j;
            }
            expr_free(cz);
        }
        Expr* sines;
        if (part < ns) {
            Expr* twopi = expr_new_function(expr_new_symbol(SYM_Times),
                              (Expr*[]){ expr_new_integer(2), expr_new_symbol(SYM_Pi) }, 2);
            sines = prod_eval("Times", (Expr*[]){ expr_new_function(expr_new_symbol(SYM_Rational),
                        (Expr*[]){ expr_new_integer(1), expr_new_integer(2) }, 2),
                        prod_eval("Plus", (Expr*[]){
                            prod_eval("Cosh", (Expr*[]){ prod_eval("Times", (Expr*[]){
                                expr_copy(twopi), prod_eval("Abs", (Expr*[]){ expr_copy(zi_im) }, 1) }, 2) }, 1),
                            prod_eval("Times", (Expr*[]){ expr_new_integer(-1),
                                prod_eval("Cos", (Expr*[]){ prod_eval("Times", (Expr*[]){
                                    expr_copy(twopi), expr_copy(zi_re) }, 2) }, 1) }, 2) }, 2) }, 2);
            expr_free(twopi);
            SE[part] = 0;
        } else {
            sines = prod_eval("Sin", (Expr*[]){ prod_eval("Times", (Expr*[]){
                        expr_new_symbol(SYM_Pi), expr_copy(SZ[i]) }, 2) }, 1);
        }
        pref = mul_pow(pref, sines, -SE[i]);
        expr_free(sines);
        expr_free(zi_re); expr_free(zi_im);
        SE[i] = 0;
    }
    for (size_t i = 0; i < ns; i++) expr_free(SZ[i]);
    free(SZ); free(SE);

    for (size_t i = 0; i < nt; i++) { expr_free(RE[i]); expr_free(IM[i]); }
    free(RE); free(IM);

    /* (e) residual: a leftover Gamma at a numeric COMPLEX argument -> bail
     * (no elementary form); keep real Gammas, and Gammas of a symbolic
     * argument (a symbolic lower bound or root: Product[1 + 1/k^2, {k, n,
     * Infinity}] = Gamma[n]^2/(Gamma[n - I] Gamma[n + I])). */
    Expr* result = expr_copy(pref);
    for (size_t i = 0; i < nt && !bail; i++) {
        if (T[i].exp == 0) continue;
        Expr* im = fn1("Im", T[i].arg);
        bool real = zeroq(im);
        if (!real) {
            Expr* nq = fn1("NumericQ", T[i].arg);
            bool num = nq->type == EXPR_SYMBOL && nq->data.symbol.name == SYM_True;
            expr_free(nq);
            if (num) { bail = true; break; }
        }
        Expr* g = fn1("Gamma", T[i].arg);
        Expr* r2 = mul_pow(result, g, T[i].exp);   /* adopts result */
        expr_free(g);
        result = r2;
    }

    for (size_t i = 0; i < nt; i++) expr_free(T[i].arg);
    free(T);
    expr_free(pref);

    if (bail) { expr_free(result); expr_free(rawG); return NULL; }

    /* Collapse conjugate-factor products (e.g. (1/2-ib)(1/2+ib) -> real). */
    Expr* result_e = prod_eval("Simplify", (Expr*[]){ result }, 1);   /* adopts result */

    /* --- Numeric guard: |N[result] - N[rawG]| < 1e-9 (1 + |N[rawG]|). --- */
    Expr* diff = expr_new_function(expr_new_symbol(SYM_Plus),
                     (Expr*[]){ expr_copy(result_e),
                                expr_new_function(expr_new_symbol(SYM_Times),
                                    (Expr*[]){ expr_new_integer(-1), expr_copy(rawG) }, 2) }, 2);
    diff = ri_sample_params(diff);   /* a symbolic parameter gets sample values */
    Expr* absd = expr_new_function(expr_new_symbol(SYM_Abs), (Expr*[]){ diff }, 1); /* adopts */
    Expr* nabs = fn1("N", absd); expr_free(absd);
    bool ok = cmp_true("Less", nabs, expr_new_real(1e-9));   /* adopts tol */
    expr_free(nabs); expr_free(rawG);

    if (!ok) { expr_free(result_e); return NULL; }
    return result_e;
}

static Expr* builtin_product_rational_infinite_real(Expr* res) {
    bool prev = g_ri_allow_real;
    g_ri_allow_real = true;
    Expr* r = builtin_product_rational_infinite(res);
    g_ri_allow_real = prev;
    return r;
}

void product_rational_infinite_init(void) {
    symtab_add_builtin("Product`RationalInfiniteReal", builtin_product_rational_infinite_real);
    symtab_get_def("Product`RationalInfiniteReal")->attributes |= ATTR_PROTECTED;
    symtab_set_docstring("Product`RationalInfiniteReal",
        "Product`RationalInfiniteReal[f, i, imin, Infinity]\n"
        "\tInternal Product stage: Product`RationalInfinite with all-real roots\n"
        "\tadmitted as well (the Gamma canonical form, reduced by shift,\n"
        "\tcancellation and reflection, checked numerically).");
    symtab_add_builtin("Product`RationalInfinite", builtin_product_rational_infinite);
    symtab_get_def("Product`RationalInfinite")->attributes |= ATTR_PROTECTED;
    symtab_set_docstring("Product`RationalInfinite",
        "Product`RationalInfinite[f, i, imin, Infinity] evaluates convergent "
        "infinite rational products with complex-conjugate roots via the Gamma "
        "canonical form (reflection / conjugate->hyperbolic reduction). Fires "
        "only when a complex root is present; returns unevaluated otherwise.");
}
