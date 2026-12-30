/*
 * sum_bilateral.c -- closed forms of two-sided series Sum[f, {k, -Infinity,
 * Infinity}].
 *
 * Two families have a closed form over the whole lattice Z that neither
 * one-sided half has on its own (Sum[1/(k^2 + a^2), {k, 1, Infinity}] is
 * left alone by the one-sided stages, while the bilateral sum is the
 * elementary Pi Coth[Pi a]/a):
 *
 *   1. Rational summands, by residues.  For R = P/Q with deg Q >= deg P + 2
 *      and no pole on Z,
 *
 *          Sum_{k in Z} R(k)        = - Sum_{z : Q(z) = 0} Res_{k=z} Pi Cot[Pi k] R(k),
 *          Sum_{k in Z} (-1)^k R(k) = - Sum_{z : Q(z) = 0} Res_{k=z} Pi Csc[Pi k] R(k)
 *
 *      (the alternating form needs only deg Q >= deg P + 1: each half then
 *      converges by Leibniz).  Both are the contour-integral evaluation over
 *      squares through the half-integers, where Pi Cot[Pi k] and Pi Csc[Pi k]
 *      are bounded and R(k) = O(1/k^2) (O(1/k) suffices for Csc, whose
 *      contour integral then still tends to 0).  At a root z of multiplicity
 *      m, with Q(k) = (k - z)^m g(k),
 *
 *          Res = 1/(m-1)! D[Pi Cot[Pi k] P(k)/g(k), {k, m-1}] at k = z,
 *
 *      where g = rest * q^m, q the quotient of the irreducible factor by
 *      k - z (exact, by synthetic division, whatever the radical z).  Roots
 *      of factors of degree <= 2 are written with an exact square root of
 *      the discriminant (PowerExpand, kept only when its square is the
 *      discriminant, so the pair of roots is always the right pair: k^2 +
 *      a^2 has the roots +-I a, not +-Sqrt[-a^2]); degree 3 and 4 use Solve's
 *      radicals; degree >= 5 (multiplicity 1) a RootSum over the factor.
 *      An integer root makes a term infinite: the series diverges (Sum::div,
 *      decided by the caller).
 *
 *   2. Gaussian (theta) summands A B^(k^2) C^k, A, B, C free of k:
 *
 *          Sum_{k in Z} B^(k^2) C^k = EllipticTheta[3, -I Log[C]/2, B]   (|B| < 1),
 *
 *      the defining series theta_3(u, q) = Sum q^(n^2) E^(2 I n u) with
 *      E^(2 I u) = C; C = 1 and C = -1 are theta_3(0, B) and theta_4(0, B).
 *      The summand is read factor by factor: every power b^e(k) with b free
 *      of k and e a polynomial of degree <= 2 in k (E^(-k^2), q^(k^2),
 *      (-1)^k, 2^k ...) contributes b^e2 to B, b^e1 to C and b^e0 to A.
 *
 * The convergence and pole conditions (|B| < 1; no root of Q on Z) are not
 * attached here: GenerateConditions builds them in sum.c, from the two halves'
 * convergence conditions and sum_bilateral_pole_condition below, as it does
 * for the one-sided stages.
 *
 * Memory contract: every function borrows its Expr* arguments and returns an
 * owned result (NULL: no closed form).
 */

#include "sum_internal.h"
#include "sym_names.h"
#include "eval.h"
#include "expr.h"
#include "arithmetic.h"     /* expr_is_numeric_zero */
#include "rationalize.h"    /* internal_contains_inexact */
#include "message.h"        /* mth_msg_suppress_push */
#include <stdlib.h>
#include <string.h>

/* Largest degree of an irreducible denominator factor whose roots are written
 * explicitly (Solve's radicals); above it the factor goes to a RootSum. */
#define SB_EXPLICIT_DEGREE_MAX 4

/* Time allowed to Simplify the residue sum (presentation only). */
#define SB_SIMPLIFY_SECONDS 4

static bool sb_head(const Expr* e, const char* h) {
    return e && e->type == EXPR_FUNCTION && e->data.function.head->type == EXPR_SYMBOL
        && e->data.function.head->data.symbol.name == h;
}

static bool sb_is_true(const Expr* e) {
    return e && e->type == EXPR_SYMBOL && e->data.symbol.name == SYM_True;
}

/* Exponent[e, var] as a machine integer (-1 on failure). */
static int64_t sb_degree(Expr* e, Expr* var) {
    Expr* d = sum_eval("Exponent", (Expr*[]){ expr_copy(e), expr_copy(var) }, 2);
    int64_t n = (d && d->type == EXPR_INTEGER) ? d->data.integer : -1;
    if (d) expr_free(d);
    return n;
}

static bool sb_poly_in(Expr* e, Expr* var) {
    Expr* p = sum_eval("PolynomialQ", (Expr*[]){ expr_copy(e), expr_copy(var) }, 2);
    bool ok = sb_is_true(p);
    if (p) expr_free(p);
    return ok;
}

/* Does e contain ComplexInfinity, Indeterminate or a DirectedInfinity? */
static bool sb_nonfinite(const Expr* e) {
    if (!e) return true;
    if (e->type == EXPR_SYMBOL)
        return e->data.symbol.name == SYM_ComplexInfinity
            || e->data.symbol.name == SYM_Indeterminate;
    if (e->type != EXPR_FUNCTION) return false;
    if (sb_head(e, SYM_DirectedInfinity)) return true;
    if (sb_nonfinite(e->data.function.head)) return true;
    for (size_t i = 0; i < e->data.function.arg_count; i++)
        if (sb_nonfinite(e->data.function.args[i])) return true;
    return false;
}

/* ------------------------------------------------------------------ */
/*  Roots of the denominator                                           */
/* ------------------------------------------------------------------ */

/* One irreducible factor of the denominator, with its roots.  When the
 * roots are implicit (degree > SB_EXPLICIT_DEGREE_MAX) nroots is 0 and
 * rootsum is set. */
typedef struct {
    Expr*   fac;        /* the factor (owned) */
    int64_t mult;       /* its multiplicity in the denominator */
    Expr**  roots;      /* owned roots, nroots of them */
    size_t  nroots;
    bool    rootsum;    /* roots left implicit: sum over them by RootSum */
} SbFactor;

static void sb_factors_free(SbFactor* fs, size_t n) {
    for (size_t i = 0; i < n; i++) {
        expr_free(fs[i].fac);
        for (size_t j = 0; j < fs[i].nroots; j++) expr_free(fs[i].roots[j]);
        free(fs[i].roots);
    }
    free(fs);
}

/* The roots of c2 k^2 + c1 k + c0: (-c1 +- w)/(2 c2), w an exact square root
 * of the discriminant -- PowerExpand's, when it squares back to it (2 I a for
 * -4 a^2), else Sqrt[disc].  Either choice gives the same pair of roots. */
static bool sb_quadratic_roots(Expr* fac, Expr* var, Expr** out) {
    Expr* c[3];
    for (int i = 0; i < 3; i++)
        c[i] = sum_eval("Coefficient", (Expr*[]){ expr_copy(fac), expr_copy(var), sum_int(i) }, 3);
    Expr* disc = sum_eval("Expand", (Expr*[]){ sum_eval("Plus", (Expr*[]){
                     sum_eval("Power", (Expr*[]){ expr_copy(c[1]), sum_int(2) }, 2),
                     sum_eval("Times", (Expr*[]){ sum_int(-4), expr_copy(c[2]), expr_copy(c[0]) }, 3) }, 2) }, 1);
    Expr* w = sum_eval("PowerExpand", (Expr*[]){
                  expr_new_function(expr_new_symbol(SYM_Sqrt), (Expr*[]){ expr_copy(disc) }, 1) }, 1);
    Expr* chk = sum_eval("Expand", (Expr*[]){ sum_eval("Plus", (Expr*[]){
                    sum_eval("Power", (Expr*[]){ expr_copy(w), sum_int(2) }, 2),
                    sum_eval("Times", (Expr*[]){ sum_int(-1), expr_copy(disc) }, 2) }, 2) }, 1);
    if (!(chk && expr_is_numeric_zero(chk))) {
        expr_free(w);
        w = sum_eval("Sqrt", (Expr*[]){ expr_copy(disc) }, 1);
    }
    if (chk) expr_free(chk);
    for (int s = 0; s < 2; s++) {
        Expr* pm = s == 0 ? expr_copy(w)
                          : sum_eval("Times", (Expr*[]){ sum_int(-1), expr_copy(w) }, 2);
        out[s] = sum_eval("Together", (Expr*[]){ sum_eval("Times", (Expr*[]){
                     sum_eval("Plus", (Expr*[]){ sum_eval("Times", (Expr*[]){ sum_int(-1), expr_copy(c[1]) }, 2), pm }, 2),
                     sum_eval("Power", (Expr*[]){ sum_eval("Times", (Expr*[]){ sum_int(2), expr_copy(c[2]) }, 2),
                                                  sum_int(-1) }, 2) }, 2) }, 1);
    }
    expr_free(w); expr_free(disc);
    for (int i = 0; i < 3; i++) expr_free(c[i]);
    return out[0] && out[1];
}

/* The roots of fac (degree d >= 1 in var) into a fresh array; false when
 * they cannot be written (Solve fails or answers with Root objects). */
static bool sb_explicit_roots(Expr* fac, Expr* var, int64_t d, Expr*** roots, size_t* n) {
    *roots = NULL; *n = 0;
    if (d == 1) {
        Expr* c1 = sum_eval("Coefficient", (Expr*[]){ expr_copy(fac), expr_copy(var), sum_int(1) }, 3);
        Expr* c0 = sum_eval("Coefficient", (Expr*[]){ expr_copy(fac), expr_copy(var), sum_int(0) }, 3);
        *roots = malloc(sizeof(Expr*));
        (*roots)[0] = sum_eval("Together", (Expr*[]){ sum_eval("Times", (Expr*[]){ sum_int(-1), c0,
                          sum_eval("Power", (Expr*[]){ c1, sum_int(-1) }, 2) }, 3) }, 1);
        *n = 1;
        return true;
    }
    if (d == 2) {
        *roots = malloc(2 * sizeof(Expr*));
        if (!sb_quadratic_roots(fac, var, *roots)) {
            for (int i = 0; i < 2; i++) if ((*roots)[i]) expr_free((*roots)[i]);
            free(*roots); *roots = NULL;
            return false;
        }
        *n = 2;
        return true;
    }
    /* Solve[fac == 0, var]: a list of d one-rule lists, radicals only. */
    mth_msg_suppress_push();
    Expr* sol = sum_eval("Solve", (Expr*[]){
                    expr_new_function(expr_new_symbol(SYM_Equal), (Expr*[]){ expr_copy(fac), sum_int(0) }, 2),
                    expr_copy(var) }, 2);
    mth_msg_suppress_pop();
    bool ok = sb_head(sol, SYM_List) && (int64_t)sol->data.function.arg_count == d;
    Expr* rootsym = expr_new_symbol("Root");
    for (size_t i = 0; ok && i < sol->data.function.arg_count; i++) {
        Expr* rl = sol->data.function.args[i];
        ok = sb_head(rl, SYM_List) && rl->data.function.arg_count == 1 &&
             sb_head(rl->data.function.args[0], SYM_Rule) &&
             expr_eq(rl->data.function.args[0]->data.function.args[0], var) &&
             sum_free_of(rl->data.function.args[0]->data.function.args[1], rootsym) &&
             sum_free_of(rl->data.function.args[0]->data.function.args[1], var);
    }
    expr_free(rootsym);
    if (ok) {
        *n = sol->data.function.arg_count;
        *roots = malloc(sizeof(Expr*) * *n);
        for (size_t i = 0; i < *n; i++)
            (*roots)[i] = expr_copy(sol->data.function.args[i]->data.function.args[0]->data.function.args[1]);
    }
    if (sol) expr_free(sol);
    return ok;
}

/* The irreducible factors of den depending on var, each with its roots.
 * NULL (and *nf = 0) when a factor's roots cannot be handled. */
static SbFactor* sb_factor_roots(Expr* den, Expr* var, size_t* nf) {
    *nf = 0;
    Expr* fl = sum_eval("FactorList", (Expr*[]){ expr_copy(den) }, 1);
    if (!sb_head(fl, SYM_List)) { if (fl) expr_free(fl); return NULL; }
    size_t cap = fl->data.function.arg_count;
    SbFactor* fs = calloc(cap ? cap : 1, sizeof(SbFactor));
    bool ok = true;
    for (size_t i = 0; ok && i < fl->data.function.arg_count; i++) {
        Expr* pr = fl->data.function.args[i];
        if (!(sb_head(pr, SYM_List) && pr->data.function.arg_count == 2 &&
              pr->data.function.args[1]->type == EXPR_INTEGER)) { ok = false; break; }
        Expr* fac = pr->data.function.args[0];
        if (sum_free_of(fac, var)) continue;
        int64_t d = sb_degree(fac, var);
        int64_t m = pr->data.function.args[1]->data.integer;
        if (d < 1 || m < 1) { ok = false; break; }
        SbFactor* F = &fs[(*nf)++];
        F->fac = expr_copy(fac);
        F->mult = m;
        if (d <= SB_EXPLICIT_DEGREE_MAX && sb_explicit_roots(fac, var, d, &F->roots, &F->nroots))
            continue;
        /* implicit roots: only a simple factor goes to RootSum */
        if (m != 1) { ok = false; break; }
        F->rootsum = true;
    }
    expr_free(fl);
    if (!ok) { sb_factors_free(fs, *nf); *nf = 0; return NULL; }
    return fs;
}

/* Is the exact numeric root z an integer? */
static bool sb_integer_root(Expr* z) {
    Expr* q = sum_eval("IntegerQ", (Expr*[]){ expr_copy(z) }, 1);
    bool yes = sb_is_true(q);
    if (q) expr_free(q);
    return yes;
}

static bool sb_numeric(Expr* z) {
    Expr* q = sum_eval("NumericQ", (Expr*[]){ expr_copy(z) }, 1);
    bool yes = sb_is_true(q);
    if (q) expr_free(q);
    return yes;
}

/* ------------------------------------------------------------------ */
/*  Rational summands                                                  */
/* ------------------------------------------------------------------ */

/* Split fe into (-1)^var * R: *alt is set and *R the cofactor when fe is a
 * product with a factor (-1)^var; otherwise *R = copy of fe. */
static void sb_split_alternating(Expr* fe, Expr* var, bool* alt, Expr** R) {
    *alt = false;
    if (sb_head(fe, SYM_Times)) {
        size_t n = fe->data.function.arg_count, w = 0;
        Expr** rest = malloc(sizeof(Expr*) * (n ? n : 1));
        for (size_t i = 0; i < n; i++) {
            Expr* a = fe->data.function.args[i];
            if (!*alt && sb_head(a, SYM_Power) && a->data.function.arg_count == 2 &&
                a->data.function.args[0]->type == EXPR_INTEGER &&
                a->data.function.args[0]->data.integer == -1 &&
                expr_eq(a->data.function.args[1], var)) {
                *alt = true;
                continue;
            }
            rest[w++] = expr_copy(a);
        }
        if (*alt) {
            *R = sum_eval("Times", rest, w);
            free(rest);
            return;
        }
        for (size_t i = 0; i < w; i++) expr_free(rest[i]);
        free(rest);
    } else if (sb_head(fe, SYM_Power) && fe->data.function.arg_count == 2 &&
               fe->data.function.args[0]->type == EXPR_INTEGER &&
               fe->data.function.args[0]->data.integer == -1 &&
               expr_eq(fe->data.function.args[1], var)) {
        *alt = true;
        *R = sum_int(1);
        return;
    }
    *R = expr_copy(fe);
}

/* Read fe as [(-1)^var] num/den with num, den polynomials in var, den
 * non-constant.  Owned *num, *den on success. */
static bool sb_rational_parts(Expr* fe, Expr* var, bool* alt, Expr** num, Expr** den) {
    Expr* R = NULL;
    sb_split_alternating(fe, var, alt, &R);
    Expr* t = sum_eval("Together", (Expr*[]){ R }, 1);
    *num = sum_eval("Numerator", (Expr*[]){ expr_copy(t) }, 1);
    *den = sum_eval("Denominator", (Expr*[]){ t }, 1);
    bool ok = *num && *den && sb_poly_in(*num, var) && sb_poly_in(*den, var) &&
              !sum_free_of(*den, var);
    if (!ok) {
        if (*num) expr_free(*num);
        if (*den) expr_free(*den);
        *num = *den = NULL;
    }
    return ok;
}

/* - Res_{k=z} ker(k) num(k)/den(k), den = fac^m rest, fac(z) = 0 simple. */
static Expr* sb_residue(Expr* ker, Expr* num, Expr* dden, Expr* rest, Expr* fac, int64_t m,
                        Expr* z, Expr* var) {
    if (m == 1) {
        /* a simple pole: ker(z) num(z)/den'(z), free of the quotient's
         * unsimplified radicals */
        Expr* h = sum_eval("Times", (Expr*[]){ expr_copy(ker), expr_copy(num),
                      sum_eval("Power", (Expr*[]){ expr_copy(dden), sum_int(-1) }, 2) }, 3);
        Expr* v = sum_subst(h, var, z);
        expr_free(h);
        return v ? sum_eval("Times", (Expr*[]){ sum_int(-1), v }, 2) : NULL;
    }
    Expr* lin = sum_eval("Plus", (Expr*[]){ expr_copy(var),
                    sum_eval("Times", (Expr*[]){ sum_int(-1), expr_copy(z) }, 2) }, 2);
    Expr* q = sum_eval("PolynomialQuotient", (Expr*[]){ expr_copy(fac), lin, expr_copy(var) }, 3);
    if (!q || sb_head(q, SYM_PolynomialQuotient)) { if (q) expr_free(q); return NULL; }
    Expr* h = sum_eval("Times", (Expr*[]){ expr_copy(ker), expr_copy(num),
                  sum_eval("Power", (Expr*[]){ expr_copy(rest), sum_int(-1) }, 2),
                  sum_eval("Power", (Expr*[]){ q, sum_int(-m) }, 2) }, 4);
    if (m > 1) {
        h = sum_eval("D", (Expr*[]){ h, expr_new_function(expr_new_symbol(SYM_List),
                         (Expr*[]){ expr_copy(var), sum_int(m - 1) }, 2) }, 2);
        h = sum_eval("Times", (Expr*[]){ h, sum_eval("Power", (Expr*[]){
                         sum_eval("Factorial", (Expr*[]){ sum_int(m - 1) }, 1), sum_int(-1) }, 2) }, 2);
    }
    Expr* v = sum_subst(h, var, z);
    expr_free(h);
    return v ? sum_eval("Times", (Expr*[]){ sum_int(-1), v }, 2) : NULL;
}

/* The bilateral sum of a rational (or (-1)^k times rational) summand. */
static Expr* sb_rational(Expr* fe, Expr* var, bool* diverges) {
    bool alt = false;
    Expr *num = NULL, *den = NULL;
    if (!sb_rational_parts(fe, var, &alt, &num, &den)) return NULL;
    /* machine coefficients: the root-by-root form would be read off inexact
     * radicals; the two-halves split sums those numerically instead */
    if (internal_contains_inexact(num) || internal_contains_inexact(den)) {
        expr_free(num); expr_free(den);
        return NULL;
    }
    int64_t dn = expr_is_numeric_zero(num) ? -1 : sb_degree(num, var);
    int64_t dd = sb_degree(den, var);
    if (dd < 0 || (!expr_is_numeric_zero(num) && dn < 0) || dd - dn < (alt ? 1 : 2)) {
        expr_free(num); expr_free(den);
        return NULL;
    }
    size_t nf = 0;
    SbFactor* fs = sb_factor_roots(den, var, &nf);
    if (!fs) { expr_free(num); expr_free(den); return NULL; }

    /* An integer root is a term 1/0: no value (the caller holds, Sum::div). */
    for (size_t i = 0; i < nf; i++)
        for (size_t j = 0; j < fs[i].nroots; j++)
            if (sb_numeric(fs[i].roots[j]) && sb_integer_root(fs[i].roots[j])) {
                *diverges = true;
                sb_factors_free(fs, nf); expr_free(num); expr_free(den);
                return NULL;
            }

    Expr* pik = sum_eval("Times", (Expr*[]){ expr_new_symbol(SYM_Pi), expr_copy(var) }, 2);
    Expr* ker = sum_eval("Times", (Expr*[]){ expr_new_symbol(SYM_Pi),
                    sum_eval(alt ? "Csc" : "Cot", (Expr*[]){ pik }, 1) }, 2);
    Expr* dden = sum_eval("D", (Expr*[]){ expr_copy(den), expr_copy(var) }, 2);
    size_t cap = 4, nt = 0;
    Expr** terms = malloc(sizeof(Expr*) * cap);
    bool ok = true;
    for (size_t i = 0; ok && i < nf; i++) {
        SbFactor* F = &fs[i];
        Expr* facm = sum_eval("Power", (Expr*[]){ expr_copy(F->fac), sum_int(F->mult) }, 2);
        Expr* rest = sum_eval("Cancel", (Expr*[]){ sum_eval("Times", (Expr*[]){ expr_copy(den),
                         sum_eval("Power", (Expr*[]){ facm, sum_int(-1) }, 2) }, 2) }, 1);
        if (!rest || !sb_poly_in(rest, var)) { if (rest) expr_free(rest); ok = false; break; }
        if (F->rootsum) {
            /* -Sum over the roots of fac of ker num/den' (simple roots):
             * RootSum[Function[var, fac], Function[var, -ker num/D[den, var]]] */
            Expr* body = sum_eval("Times", (Expr*[]){ sum_int(-1), expr_copy(ker), expr_copy(num),
                             sum_eval("Power", (Expr*[]){ expr_copy(dden), sum_int(-1) }, 2) }, 4);
            Expr* fpoly = expr_new_function(expr_new_symbol(SYM_Function),
                              (Expr*[]){ expr_copy(var), expr_copy(F->fac) }, 2);
            Expr* fbody = expr_new_function(expr_new_symbol(SYM_Function),
                              (Expr*[]){ expr_copy(var), body }, 2);
            Expr* rs = sum_eval("RootSum", (Expr*[]){ fpoly, fbody }, 2);
            if (!rs) { ok = false; expr_free(rest); break; }
            if (nt == cap) { cap *= 2; terms = realloc(terms, sizeof(Expr*) * cap); }
            terms[nt++] = rs;
        } else {
            for (size_t j = 0; ok && j < F->nroots; j++) {
                Expr* r = sb_residue(ker, num, dden, rest, F->fac, F->mult, F->roots[j], var);
                if (!r) { ok = false; break; }
                if (nt == cap) { cap *= 2; terms = realloc(terms, sizeof(Expr*) * cap); }
                terms[nt++] = r;
            }
        }
        expr_free(rest);
    }
    expr_free(ker);
    expr_free(dden);
    sb_factors_free(fs, nf);
    expr_free(num); expr_free(den);
    if (!ok || nt == 0) {
        for (size_t i = 0; i < nt; i++) expr_free(terms[i]);
        free(terms);
        return NULL;
    }
    Expr* total = sum_eval("Plus", terms, nt);
    free(terms);
    /* Presentation only (Pi Coth[Pi a]/a from the two residues at +-I a):
     * bounded, since radical roots of a cubic or quartic can keep Simplify
     * busy for minutes; on timeout the residue sum is kept as it is. */
    mth_msg_suppress_push();
    Expr* simp = sum_eval("TimeConstrained", (Expr*[]){
                     expr_new_function(expr_new_symbol(SYM_Simplify), (Expr*[]){ expr_copy(total) }, 1),
                     sum_int(SB_SIMPLIFY_SECONDS), expr_new_symbol(SYM_DollarFailed) }, 3);
    mth_msg_suppress_pop();
    if (simp && !sb_nonfinite(simp) && !(simp->type == EXPR_SYMBOL && simp->data.symbol.name == SYM_DollarFailed)) {
        expr_free(total); total = simp;
    } else if (simp) expr_free(simp);
    if (sb_nonfinite(total)) { expr_free(total); return NULL; }
    return total;
}

/* ------------------------------------------------------------------ */
/*  Gaussian (theta) summands                                          */
/* ------------------------------------------------------------------ */

/* Multiply *acc (NULL = 1) by b^e (copies). */
static void sb_mul_pow(Expr** acc, Expr* b, Expr* e) {
    Expr* p = expr_new_function(expr_new_symbol(SYM_Power), (Expr*[]){ expr_copy(b), expr_copy(e) }, 2);
    *acc = *acc ? expr_new_function(expr_new_symbol(SYM_Times), (Expr*[]){ *acc, p }, 2) : p;
}

/* One factor of the summand into A B^(k^2) C^k form. */
static bool sb_theta_factor(Expr* a, Expr* var, Expr** A, Expr** B, Expr** C, bool* quad) {
    if (sum_free_of(a, var)) {
        *A = *A ? expr_new_function(expr_new_symbol(SYM_Times), (Expr*[]){ *A, expr_copy(a) }, 2)
                : expr_copy(a);
        return true;
    }
    if (!(sb_head(a, SYM_Power) && a->data.function.arg_count == 2)) return false;
    Expr* b = a->data.function.args[0];
    Expr* e = a->data.function.args[1];
    if (!sum_free_of(b, var) || !sb_poly_in(e, var)) return false;
    int64_t d = sb_degree(e, var);
    if (d < 1 || d > 2) return false;
    Expr* cl = sum_eval("CoefficientList", (Expr*[]){ expr_copy(e), expr_copy(var) }, 2);
    if (!sb_head(cl, SYM_List) || (int64_t)cl->data.function.arg_count != d + 1) {
        if (cl) expr_free(cl);
        return false;
    }
    sb_mul_pow(A, b, cl->data.function.args[0]);
    sb_mul_pow(C, b, cl->data.function.args[1]);
    if (d == 2) { sb_mul_pow(B, b, cl->data.function.args[2]); *quad = true; }
    expr_free(cl);
    return true;
}

static Expr* sb_theta(Expr* fe, Expr* var) {
    Expr *A = NULL, *B = NULL, *C = NULL;
    bool quad = false, ok = true;
    if (sb_head(fe, SYM_Times)) {
        for (size_t i = 0; ok && i < fe->data.function.arg_count; i++)
            ok = sb_theta_factor(fe->data.function.args[i], var, &A, &B, &C, &quad);
    } else {
        ok = sb_theta_factor(fe, var, &A, &B, &C, &quad);
    }
    if (!ok || !quad) {
        if (A) expr_free(A);
        if (B) expr_free(B);
        if (C) expr_free(C);
        return NULL;
    }
    Expr* Bv = evaluate(B); expr_free(B);
    Expr* Cv = C ? evaluate(C) : sum_int(1);
    if (C) expr_free(C);
    Expr* Av = A ? evaluate(A) : sum_int(1);
    if (A) expr_free(A);
    /* |B| >= 1 numerically: no value (the divergence gate normally caught it) */
    if (sb_numeric(Bv)) {
        Expr* lt = sum_eval("Less", (Expr*[]){ sum_eval("Abs", (Expr*[]){ expr_copy(Bv) }, 1), sum_int(1) }, 2);
        bool conv = sb_is_true(lt);
        if (lt) expr_free(lt);
        if (!conv) { expr_free(Av); expr_free(Bv); expr_free(Cv); return NULL; }
    }
    Expr* theta;
    bool c_one = Cv->type == EXPR_INTEGER && Cv->data.integer == 1;
    bool c_mone = Cv->type == EXPR_INTEGER && Cv->data.integer == -1;
    if (c_one || c_mone) {
        theta = expr_new_function(expr_new_symbol("EllipticTheta"),
                    (Expr*[]){ sum_int(c_one ? 3 : 4), sum_int(0), Bv }, 3);
        expr_free(Cv);
    } else {
        Expr* u = expr_new_function(expr_new_symbol(SYM_Times),
                      (Expr*[]){ expr_new_function(expr_new_symbol(SYM_Complex),
                                     (Expr*[]){ sum_int(0), sum_int(-1) }, 2),
                                 expr_new_function(expr_new_symbol(SYM_Log), (Expr*[]){ Cv }, 1),
                                 expr_new_function(expr_new_symbol(SYM_Rational),
                                     (Expr*[]){ sum_int(1), sum_int(2) }, 2) }, 3);
        theta = expr_new_function(expr_new_symbol("EllipticTheta"),
                    (Expr*[]){ sum_int(3), u, Bv }, 3);
    }
    Expr* r = sum_eval("Times", (Expr*[]){ Av, theta }, 2);
    if (sb_nonfinite(r)) { expr_free(r); return NULL; }
    return r;
}

/* ------------------------------------------------------------------ */
/*  Entry points                                                       */
/* ------------------------------------------------------------------ */

Expr* sum_bilateral_closed_form(Expr* f, Expr* var, bool* diverges) {
    *diverges = false;
    if (!var || var->type != EXPR_SYMBOL) return NULL;
    Expr* fe = evaluate(f);
    if (!fe) return NULL;
    Expr* r = sb_theta(fe, var);
    if (!r) r = sb_rational(fe, var, diverges);
    expr_free(fe);
    return r;
}

/* Abs[B] < 1 for a Gaussian summand A B^(k^2) C^k; NULL otherwise. */
static Expr* sb_theta_condition(Expr* fe, Expr* var) {
    Expr *A = NULL, *B = NULL, *C = NULL;
    bool quad = false, ok = true;
    if (sb_head(fe, SYM_Times)) {
        for (size_t i = 0; ok && i < fe->data.function.arg_count; i++)
            ok = sb_theta_factor(fe->data.function.args[i], var, &A, &B, &C, &quad);
    } else {
        ok = sb_theta_factor(fe, var, &A, &B, &C, &quad);
    }
    if (A) expr_free(A);
    if (C) expr_free(C);
    if (!ok || !quad) { if (B) expr_free(B); return NULL; }
    return sum_eval("Less", (Expr*[]){ sum_eval("Abs", (Expr*[]){ B }, 1), sum_int(1) }, 2);
}

/* The smaller of z and -z (LeafCount): the representative printed in a
 * condition !(z in Integers), which holds for both. */
static Expr* sb_sign_representative(Expr* z0) {
    Expr* z = sum_eval("Simplify", (Expr*[]){ expr_copy(z0) }, 1);
    Expr* mz = sum_eval("Simplify", (Expr*[]){ sum_eval("Times", (Expr*[]){ sum_int(-1), expr_copy(z) }, 2) }, 1);
    Expr* lz = sum_eval("LeafCount", (Expr*[]){ expr_copy(z) }, 1);
    Expr* lm = sum_eval("LeafCount", (Expr*[]){ expr_copy(mz) }, 1);
    bool use_m = lz && lm && lz->type == EXPR_INTEGER && lm->type == EXPR_INTEGER &&
                 lm->data.integer < lz->data.integer;
    if (lz) expr_free(lz);
    if (lm) expr_free(lm);
    if (use_m) { expr_free(z); return mz; }
    expr_free(mz);
    return z;
}

Expr* sum_bilateral_condition(Expr* f, Expr* var) {
    if (!var || var->type != EXPR_SYMBOL) return NULL;
    Expr* fe = evaluate(f);
    if (!fe) return NULL;
    Expr* tc = sb_theta_condition(fe, var);
    if (tc) { expr_free(fe); return tc; }
    bool alt = false;
    Expr *num = NULL, *den = NULL;
    bool rat = sb_rational_parts(fe, var, &alt, &num, &den);
    expr_free(fe);
    if (!rat) return NULL;
    expr_free(num);
    size_t nf = 0;
    SbFactor* fs = sb_factor_roots(den, var, &nf);
    expr_free(den);
    if (!fs) return NULL;
    /* !(z in Integers) for each symbolic root, once per class z + Z, -z + Z
     * (z in Z iff -z in Z iff z + c in Z) */
    size_t cap = 8, nz = 0;
    Expr** seen = malloc(sizeof(Expr*) * cap);
    Expr* cond = NULL;
    for (size_t i = 0; i < nf; i++) {
        for (size_t j = 0; j < fs[i].nroots; j++) {
            Expr* z = fs[i].roots[j];
            if (sb_numeric(z)) continue;
            bool dup = false;
            for (size_t s = 0; s < nz && !dup; s++) {
                for (int sg = -1; sg <= 1 && !dup; sg += 2) {
                    Expr* dz = sum_eval("Simplify", (Expr*[]){ sum_eval("Plus", (Expr*[]){ expr_copy(z),
                                   sum_eval("Times", (Expr*[]){ sum_int(sg), expr_copy(seen[s]) }, 2) }, 2) }, 1);
                    dup = dz && dz->type == EXPR_INTEGER;
                    if (dz) expr_free(dz);
                }
            }
            if (dup) continue;
            if (nz == cap) { cap *= 2; seen = realloc(seen, sizeof(Expr*) * cap); }
            seen[nz++] = z;
            Expr* nin = sum_eval("Not", (Expr*[]){ sum_eval("Element", (Expr*[]){ sb_sign_representative(z),
                            expr_new_symbol(SYM_Integers) }, 2) }, 1);
            cond = cond ? sum_eval("And", (Expr*[]){ cond, nin }, 2) : nin;
        }
    }
    free(seen);   /* borrowed pointers into fs */
    sb_factors_free(fs, nf);
    return cond;
}
