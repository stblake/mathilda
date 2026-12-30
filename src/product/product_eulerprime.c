/*
 * product_eulerprime.c -- Product`EulerPrime: Euler products over the primes.
 *
 * Recognises bodies that depend on the index only through Prime[k] and maps the
 * Euler factor to a zeta / Dirichlet-L value:
 *
 *   prod_k 1/(1 - Prime[k]^-s)                 = Zeta[s]
 *       (even s auto-reduces: Zeta[2]=Pi^2/6, Zeta[4]=Pi^4/90)
 *   prod_{k>=2} 1/(1 - (-1)^((Prime[k]-1)/2)/Prime[k]) = L(1, chi_4) = Pi/4
 *       (chi_4 is the non-principal character mod 4, over the ODD primes.
 *        The body is not chi_4 at p = 2: (-1)^(1/2) = I there, so the k = 1
 *        factor is 1/(1 - I/2), not 1 -- the old claim that k >= 1 gives the
 *        same product was a wrong answer.)
 *
 * Recognition: substitute Prime[k] -> p (a fresh formal symbol), require the
 * result free of k, then match the reduced Euler factor r = Simplify[1 - 1/pf]
 * against the templates p^-s (zeta) and (-1)^((p-1)/2) p^-1 (chi_4).
 *
 * Each template's closed form is the product from its BASE index b (zeta:
 * b = 1, all primes; chi_4: b = 2, odd primes).  Another lower bound is
 * reached by dividing out f(b) .. f(imin - 1) (imin > b) or multiplying in
 * f(imin) .. f(b - 1) (imin < b).  (The
 * bug was Product[1/(1 - Prime[k]^-2), {k, 2, Infinity}] == Pi^2/6, the
 * product over ALL primes; over the odd primes it is Pi^2/8.)
 *
 * chi_4 is hard-coded as a single character; a general Dirichlet-L engine is a
 * much larger project and is intentionally out of scope -- any other character
 * falls through (NULL).
 *
 * Memory contract: takes ownership of res but must not free it; returns an
 * owned closed form or NULL to fall through.
 */

#include "product_internal.h"
#include "symtab.h"
#include "eval.h"
#include "expr.h"
#include "attr.h"
#include "sym_names.h"
#include "poly.h"   /* is_polynomial, get_degree_poly */
#include <string.h>
#include <stdlib.h>

#define PROD_EULER_MAX_OMITTED 10000

static bool is_inf_sym(const Expr* e) {
    return e->type == EXPR_SYMBOL && e->data.symbol.name == SYM_Infinity;
}

static bool is_power(const Expr* e) {
    return e && e->type == EXPR_FUNCTION
        && e->data.function.head->type == EXPR_SYMBOL
        && e->data.function.head->data.symbol.name == SYM_Power
        && e->data.function.arg_count == 2;
}

/* PossibleZeroQ[a - b] == True. */
static bool same_val(Expr* a, Expr* b) {
    Expr* neg = expr_new_function(expr_new_symbol(SYM_Times),
                    (Expr*[]){ expr_new_integer(-1), expr_copy(b) }, 2);
    Expr* diff = expr_new_function(expr_new_symbol(SYM_Plus),
                     (Expr*[]){ expr_copy(a), neg }, 2);          /* adopts neg */
    Expr* r = prod_eval("PossibleZeroQ", (Expr*[]){ diff }, 1);   /* adopts diff */
    bool yes = (r && r->type == EXPR_SYMBOL && r->data.symbol.name == SYM_True);
    if (r) expr_free(r);
    return yes;
}

/* Replace every Prime[var] in e by the formal symbol p (ReplaceAll). */
static Expr* subst_prime(Expr* e, Expr* var, Expr* p) {
    Expr* pk = expr_new_function(expr_new_symbol(SYM_Prime),
                   (Expr*[]){ expr_copy(var) }, 1);
    Expr* rule = expr_new_function(expr_new_symbol(SYM_Rule),
                     (Expr*[]){ pk, expr_copy(p) }, 2);           /* adopts pk */
    Expr* args[2] = { expr_copy(e), rule };                      /* adopts rule */
    return prod_eval("ReplaceAll", args, 2);
}

/* ---------------------------------------------------------------------- */
/*  Cyclotomic Euler factors                                               */
/* ---------------------------------------------------------------------- */

/* Moebius mu(n) and Euler phi(n) for small n (trial division). */
static int ep_moebius(int n) {
    int mu = 1;
    for (int q = 2; q * q <= n; q++) {
        if (n % q == 0) {
            n /= q;
            if (n % q == 0) return 0;
            mu = -mu;
        }
    }
    if (n > 1) mu = -mu;
    return mu;
}

static int ep_phi(int n) {
    int r = n;
    for (int q = 2; q * q <= n; q++) {
        if (n % q == 0) {
            while (n % q == 0) n /= q;
            r -= r / q;
        }
    }
    if (n > 1) r -= r / n;
    return r;
}

/* Largest cyclotomic index considered (an Euler factor of degree up to
 * EP_MAX_DEG in p; phi(d) >= sqrt(d/2), so d <= 2 deg^2). */
#define EP_MAX_DEG 48
#define EP_MAX_D   (2 * EP_MAX_DEG * EP_MAX_DEG)

/* If g (a polynomial in p, irreducible over Q) is +-Cyclotomic[d, p], return
 * d; 0 when it is p itself (a pure power of p); -1 otherwise. */
static int ep_cyclotomic_index(Expr* g, Expr* p) {
    if (expr_eq(g, p)) return 0;
    Expr* vars[1] = { p };
    if (!is_polynomial(g, vars, 1)) return -1;
    int deg = get_degree_poly(g, p);
    if (deg < 1 || deg > EP_MAX_DEG) return -1;
    for (int d = 1; d <= EP_MAX_D; d++) {
        if (ep_phi(d) != deg) continue;
        Expr* cy = prod_eval("Cyclotomic", (Expr*[]){ expr_new_integer(d), expr_copy(p) }, 2);
        for (int sg = 1; sg >= -1; sg -= 2) {
            Expr* diff = prod_eval("Expand", (Expr*[]){ prod_eval("Plus", (Expr*[]){
                             expr_copy(g), prod_eval("Times", (Expr*[]){
                                 expr_new_integer(-sg), expr_copy(cy) }, 2) }, 2) }, 1);
            bool z = diff->type == EXPR_INTEGER && diff->data.integer == 0;
            expr_free(diff);
            if (z) { expr_free(cy); return d; }
        }
        expr_free(cy);
    }
    return -1;
}

/* Accumulate the cyclotomic exponents n[d] (sign `sgn`) of the polynomial
 * `poly` in p.  False when an irreducible factor is not cyclotomic (or a
 * constant factor carries a symbol). */
static bool ep_cyclotomic_exponents(Expr* poly, Expr* p, int sgn, int* n) {
    Expr* fl = prod_eval("FactorList", (Expr*[]){ expr_copy(poly) }, 1);
    bool ok = fl && fl->type == EXPR_FUNCTION
              && fl->data.function.head->type == EXPR_SYMBOL
              && fl->data.function.head->data.symbol.name == SYM_List;
    for (size_t i = 0; ok && i < fl->data.function.arg_count; i++) {
        Expr* pr = fl->data.function.args[i];
        if (!(pr->type == EXPR_FUNCTION && pr->data.function.arg_count == 2
              && pr->data.function.args[1]->type == EXPR_INTEGER)) { ok = false; break; }
        Expr* g = pr->data.function.args[0];
        int64_t m = pr->data.function.args[1]->data.integer;
        if (prod_free_of(g, p)) {
            /* a numeric content factor; the identity check below settles it */
            Expr* nq = prod_eval("NumericQ", (Expr*[]){ expr_copy(g) }, 1);
            ok = nq->type == EXPR_SYMBOL && nq->data.symbol.name == SYM_True;
            expr_free(nq);
            continue;
        }
        int d = ep_cyclotomic_index(g, p);
        if (d < 0 || m < 1 || m > 1000) { ok = false; break; }
        if (d > 0) n[d] += sgn * (int)m;
    }
    if (fl) expr_free(fl);
    return ok;
}

/* The Euler factor pf(p), a rational function of p, as a product of
 * cyclotomic polynomials: pf = prod_e (1 - p^-e)^E[e], with
 *   E[e] = sum_{e | d} mu(d/e) n[d]      (Phi_d(p) p^-phi(d) = prod_{e|d} (1 - p^-e)^mu(d/e)).
 * Then prod_p pf(p) = prod_{e >= 2} Zeta[e]^-E[e] when E[1] = 0; it is 0
 * when E[1] > 0 (prod (1 - 1/p) diverges to 0, Mertens) and diverges when
 * E[1] < 0.  Every e >= 2 factor converges absolutely.
 *
 * Returns 1 with *out set (a value, or 0), 2 for a divergent product, 0 when
 * pf is not of this shape.  1 - p^-2 is 1/Zeta[2] = 6/Pi^2, 1 + p^-2 =
 * Zeta[2]/Zeta[4] = 15/Pi^2, (p^2 - 1)/(p^2 + 1) = Zeta[4]/Zeta[2]^2 = 2/5. */
static int ep_cyclotomic_product(Expr* pf, Expr* p, Expr** out) {
    *out = NULL;
    Expr* tg  = prod_eval("Together", (Expr*[]){ expr_copy(pf) }, 1);
    Expr* num = prod_eval("Numerator", (Expr*[]){ expr_copy(tg) }, 1);
    Expr* den = prod_eval("Denominator", (Expr*[]){ tg }, 1);   /* adopts tg */
    Expr* vars[1] = { p };
    int* n = NULL;
    int rc = 0;
    if (!is_polynomial(num, vars, 1) || !is_polynomial(den, vars, 1)) goto done;
    n = calloc(EP_MAX_D + 1, sizeof(int));
    if (!ep_cyclotomic_exponents(num, p, 1, n) || !ep_cyclotomic_exponents(den, p, -1, n))
        goto done;

    int dmax = 0;
    for (int d = 1; d <= EP_MAX_D; d++) if (n[d]) dmax = d;
    if (dmax == 0) goto done;   /* constant body: not an Euler factor */
    /* E[e] for e = 1 .. dmax */
    int* E = calloc((size_t)dmax + 1, sizeof(int));
    for (int d = 1; d <= dmax; d++) {
        if (!n[d]) continue;
        for (int e = 1; e <= d; e++)
            if (d % e == 0) E[e] += ep_moebius(d / e) * n[d];
    }
    /* Identity check: pf == prod_e (1 - p^-e)^E[e] (this also pins the
     * numeric content and the power of p, which the exponents ignore). */
    Expr* rebuilt = expr_new_integer(1);
    Expr* zeta = expr_new_integer(1);
    for (int e = 1; e <= dmax; e++) {
        if (!E[e]) continue;
        Expr* fac = prod_eval("Power", (Expr*[]){ prod_eval("Plus", (Expr*[]){
                        expr_new_integer(1), prod_eval("Times", (Expr*[]){
                            expr_new_integer(-1), prod_eval("Power", (Expr*[]){
                                expr_copy(p), expr_new_integer(-e) }, 2) }, 2) }, 2),
                        expr_new_integer(E[e]) }, 2);
        rebuilt = prod_eval("Times", (Expr*[]){ rebuilt, fac }, 2);
        if (e >= 2)
            zeta = prod_eval("Times", (Expr*[]){ zeta, prod_eval("Power", (Expr*[]){
                       prod_eval("Zeta", (Expr*[]){ expr_new_integer(e) }, 1),
                       expr_new_integer(-E[e]) }, 2) }, 2);
    }
    Expr* chk = prod_eval("Together", (Expr*[]){ prod_eval("Plus", (Expr*[]){
                    expr_copy(pf), prod_eval("Times", (Expr*[]){
                        expr_new_integer(-1), rebuilt }, 2) }, 2) }, 1);
    bool same = chk->type == EXPR_INTEGER && chk->data.integer == 0;
    expr_free(chk);
    int e1 = E[1];
    free(E);
    if (!same) { expr_free(zeta); goto done; }
    if (e1 < 0) { expr_free(zeta); rc = 2; goto done; }
    if (e1 > 0) { expr_free(zeta); *out = expr_new_integer(0); rc = 1; goto done; }
    *out = zeta;
    rc = 1;
done:
    free(n);
    expr_free(num); expr_free(den);
    return rc;
}

/* Zeta template: r == p^(-s), s free of p, with the convergence test on
 * Re[s] below.  Returns Zeta[s] or NULL. */
static Expr* zeta_template(Expr* r, Expr* p) {
    Expr* out = NULL;
    if (is_power(r) && expr_eq(r->data.function.args[0], p)) {
        Expr* e = r->data.function.args[1];
        Expr* s = expr_new_function(expr_new_symbol(SYM_Times),
                      (Expr*[]){ expr_new_integer(-1), expr_copy(e) }, 2);
        Expr* se = evaluate(s);
        expr_free(s);
        if (prod_free_of(se, p)) {
            /* The Euler product converges (absolutely) to Zeta[s] exactly
             * for Re[s] > 1.  For Re[s] < 0 each factor has modulus ~ p^Re[s]
             * and the partial products tend to 0; for Re[s] = 0 the factors
             * never tend to 1.  The test is on Re[s], not s: `s > 1` is
             * unordered for a complex s (Greater::nord, and never False), so
             * Zeta[-1 + I] used to be returned.  A numeric s is accepted only
             * on a literal True (or Re[s] = 1, s != 1); a symbolic s keeps
             * the generic answer unless Re[s] > 1 is literally False. */
            Expr* re = expr_new_function(expr_new_symbol(SYM_Re),
                           (Expr*[]){ expr_copy(se) }, 1);
            Expr* gt = expr_new_function(expr_new_symbol(SYM_Greater),
                           (Expr*[]){ re, expr_new_integer(1) }, 2); /* adopts re */
            Expr* gte = evaluate(gt);
            expr_free(gt);
            bool is_true = gte && gte->type == EXPR_SYMBOL
                           && gte->data.symbol.name == SYM_True;
            bool is_false = gte && gte->type == EXPR_SYMBOL
                            && gte->data.symbol.name == SYM_False;
            if (gte) expr_free(gte);
            Expr* nq = prod_eval("NumericQ", (Expr*[]){ expr_copy(se) }, 1);
            bool numeric = nq && nq->type == EXPR_SYMBOL
                           && nq->data.symbol.name == SYM_True;
            if (nq) expr_free(nq);
            /* On the line Re[s] = 1, s != 1, the product still converges
             * (conditionally, by the prime number theorem) to Zeta[s]. */
            if (numeric && !is_true) {
                Expr* on_line = prod_eval("And", (Expr*[]){
                    prod_eval("Equal", (Expr*[]){ prod_eval("Re", (Expr*[]){ expr_copy(se) }, 1),
                                                  expr_new_integer(1) }, 2),
                    prod_eval("Unequal", (Expr*[]){ expr_copy(se), expr_new_integer(1) }, 2) }, 2);
                is_true = on_line && on_line->type == EXPR_SYMBOL
                          && on_line->data.symbol.name == SYM_True;
                if (on_line) expr_free(on_line);
            }
            bool accept = is_true || (!numeric && !is_false);
            if (accept)
                out = prod_eval("Zeta", (Expr*[]){ expr_copy(se) }, 1);
        }
        expr_free(se);
    }

    return out;
}

Expr* builtin_product_eulerprime(Expr* res) {
    Expr *f, *var, *imin, *imax;
    bool definite;
    if (!product_stage_args(res, &f, &var, &imin, &imax, &definite)) return NULL;
    if (!definite || !is_inf_sym(imax)) return NULL;
    /* imin >= 1; the omitted leading factors are divided out below.  Beyond
     * PROD_EULER_MAX_OMITTED the closed form would be a product of that many
     * explicit factors -- no simpler than the input -- so it is left held. */
    if (imin->type != EXPR_INTEGER || imin->data.integer < 1
        || imin->data.integer > PROD_EULER_MAX_OMITTED + 1) return NULL;

    /* Body must depend on k only through Prime[k]. */
    if (prod_free_of(f, var)) return NULL;
    Expr* p = expr_new_symbol("Product`EulerPrime`p");
    Expr* pf = subst_prime(f, var, p);
    if (!prod_free_of(pf, var)) { expr_free(pf); expr_free(p); return NULL; }

    /* Reduced Euler factor r = Simplify[1 - 1/pf]. */
    Expr* invpf = expr_new_function(expr_new_symbol(SYM_Power),
                      (Expr*[]){ expr_copy(pf), expr_new_integer(-1) }, 2);
    Expr* neg = expr_new_function(expr_new_symbol(SYM_Times),
                    (Expr*[]){ expr_new_integer(-1), invpf }, 2);   /* adopts invpf */
    Expr* one_minus = expr_new_function(expr_new_symbol(SYM_Plus),
                          (Expr*[]){ expr_new_integer(1), neg }, 2); /* adopts neg */
    Expr* r = prod_eval("Simplify", (Expr*[]){ one_minus }, 1);      /* adopts */
    expr_free(pf);

    Expr* out = NULL;
    int64_t base_index = 1;           /* the index the template's value starts at */

    /* Zeta template: r == p^(-s); the reciprocal body 1 - p^-s, whose
     * 1 - pf is p^-s, is 1/Zeta[s]. */
    out = zeta_template(r, p);
    if (!out) {
        Expr* r2 = prod_eval("Simplify", (Expr*[]){ prod_eval("Plus", (Expr*[]){
                       expr_new_integer(1), prod_eval("Times", (Expr*[]){
                           expr_new_integer(-1), subst_prime(f, var, p) }, 2) }, 2) }, 1);
        Expr* z = zeta_template(r2, p);
        expr_free(r2);
        if (z) out = prod_eval("Power", (Expr*[]){ z, expr_new_integer(-1) }, 2);
    }

    /* chi_4 template: r == (-1)^((p-1)/2) * p^(-1). */
    if (!out) {
        Expr* pm1 = expr_new_function(expr_new_symbol(SYM_Plus),
                        (Expr*[]){ expr_new_integer(-1), expr_copy(p) }, 2);
        Expr* halfexp = expr_new_function(expr_new_symbol(SYM_Times),
                            (Expr*[]){ expr_new_function(expr_new_symbol(SYM_Rational),
                                          (Expr*[]){ expr_new_integer(1),
                                                     expr_new_integer(2) }, 2),
                                       pm1 }, 2);                 /* adopts pm1 */
        Expr* chi = expr_new_function(expr_new_symbol(SYM_Power),
                        (Expr*[]){ expr_new_integer(-1), halfexp }, 2); /* adopts halfexp */
        Expr* invp = expr_new_function(expr_new_symbol(SYM_Power),
                         (Expr*[]){ expr_copy(p), expr_new_integer(-1) }, 2);
        Expr* expected = expr_new_function(expr_new_symbol(SYM_Times),
                             (Expr*[]){ chi, invp }, 2);          /* adopts chi, invp */
        Expr* expected_e = evaluate(expected);
        expr_free(expected);
        if (same_val(r, expected_e)) {
            /* L(1, chi_4) = Pi/4. */
            out = expr_new_function(expr_new_symbol(SYM_Times),
                      (Expr*[]){ expr_new_function(expr_new_symbol(SYM_Rational),
                                     (Expr*[]){ expr_new_integer(1),
                                                expr_new_integer(4) }, 2),
                                 expr_new_symbol(SYM_Pi) }, 2);
            base_index = 2;
        }
        expr_free(expected_e);
    }

    /* Any rational Euler factor that is a product of cyclotomic polynomials
     * in p (1 - p^-2, 1 + p^-2, (p^2 - 1)/(p^2 + 1), 1 - 1/p, ...). */
    if (!out) {
        Expr* pf2 = subst_prime(f, var, p);
        Expr* cv = NULL;
        int rc = ep_cyclotomic_product(pf2, p, &cv);
        expr_free(pf2);
        if (rc == 2) {
            expr_free(r); expr_free(p);
            prod_warn_div();
            return NULL;
        }
        if (rc == 1 && cv->type == EXPR_INTEGER && cv->data.integer == 0) {
            /* the partial products tend to 0, whatever the leading factors */
            expr_free(r); expr_free(p);
            return cv;
        }
        if (rc == 1) out = cv;
    }

    expr_free(r);
    expr_free(p);

    /* Move from the template's base index to imin: divide out f(j) for
     * base <= j < imin, multiply in f(j) for imin <= j < base. */
    int64_t lo_i = imin->data.integer;
    if (out && lo_i != base_index) {
        int64_t a = lo_i < base_index ? lo_i : base_index;
        int64_t b = lo_i < base_index ? base_index : lo_i;
        int64_t sign = lo_i < base_index ? 1 : -1;
        size_t w = 0;
        Expr** fac = malloc(sizeof(Expr*) * (size_t)(b - a + 1));
        fac[w++] = out;
        for (int64_t j = a; j < b; j++) {
            Expr* jj = expr_new_integer(j);
            Expr* fj = prod_subst(f, var, jj);
            expr_free(jj);
            fac[w++] = expr_new_function(expr_new_symbol(SYM_Power),
                           (Expr*[]){ fj, expr_new_integer(sign) }, 2);
        }
        Expr* t = expr_new_function(expr_new_symbol(SYM_Times), fac, w);
        free(fac);
        out = evaluate(t);
        expr_free(t);
    }
    return out;
}

void product_eulerprime_init(void) {
    symtab_add_builtin("Product`EulerPrime", builtin_product_eulerprime);
    symtab_get_def("Product`EulerPrime")->attributes |= ATTR_PROTECTED;
    symtab_set_docstring("Product`EulerPrime",
        "Product`EulerPrime[f, i, imin, Infinity] evaluates Euler products over "
        "the primes: prod_{i>=1} 1/(1-Prime[i]^-s) = Zeta[s], and the chi_4 product "
        "prod_{i>=2} 1/(1-(-1)^((Prime[i]-1)/2)/Prime[i]) = Pi/4; another lower "
        "bound adjusts by the omitted or extra leading factors. Returns "
        "unevaluated otherwise.");
}
