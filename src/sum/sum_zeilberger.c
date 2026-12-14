/*
 * sum_zeilberger.c -- Sum`Zeilberger: definite hypergeometric sums to a
 * symbolic bound by creative telescoping (Zeilberger) and the hypergeometric
 * solutions of the resulting recurrence (Petkovsek's Hyper).
 *
 *   Sum`Zeilberger[F, k, l, u]  ->  closed form of Sum_{k=l}^{u(n)} F(n, k)
 *
 * where n is the single symbol of the bounds, u(n) = s n + beta (s >= 1 and
 * beta integers; a lower bound affine in n is shifted to a constant first) and
 * F is a hypergeometric term in both n and k: F(n+1,k)/F(n,k) and
 * F(n,k+1)/F(n,k) are rational.  This is the decision method for a closed form
 * that is a linear combination of hypergeometric terms in n (Petkovsek, Wilf
 * and Zeilberger, "A = B", chapters 6 and 8):
 *
 *  1. Creative telescoping.  For J = 1, 2, ... find a_0(n) .. a_J(n), not all
 *     zero, and a rational certificate R(n, k) with
 *         Sum_j a_j(n) F(n+j, k) = G(n, k+1) - G(n, k),   G = R F,
 *     by Gosper's algorithm run on t(k) = Sum_j a_j F(n+j, k) with the a_j as
 *     unknowns: t is P(k) H(k) with P = Sum_j a_j N_j(k) linear in the a_j,
 *     and Gosper's polynomial equation a(k) x(k+1) - b(k-1) x(k) = c(k) P(k)
 *     is LINEAR in the coefficients of x and the a_j jointly.  It is solved
 *     over Q(n, parameters) by coefficient comparison
 *     (sum_solve_linear_coeffs), with a_J = 1: at the first order J that has
 *     a solution, every solution has a_J != 0 (else a lower order would).
 *     The certificate is checked as a rational-function identity before use.
 *  2. The recurrence.  Summing over k = l .. u(n),
 *         Sum_j a_j(n) S(n+j) = G(n, u+1) - G(n, l)
 *                               + Sum_j a_j(n) Sum_{i=1}^{s j} F(n+j, u+i),
 *     the last terms being the summands S(n+j) has beyond u(n).  A natural
 *     boundary (Binomial[n, k]) makes the right side 0; a non-zero right side
 *     that is itself a hypergeometric term h(n) is annihilated by one more
 *     order: L S(n+1) - (h(n+1)/h(n)) L S(n) = 0.
 *  3. Hyper.  Every hypergeometric solution y of Sum_j p_j(n) y(n+j) = 0 has
 *         y(n+1)/y(n) = Z A(n)/B(n) C(n+1)/C(n),
 *     A a monic divisor of p_0(n), B of p_J(n-J+1), Z a root of the leading
 *     coefficient equation and C a polynomial (degree bounded by the
 *     indicial polynomial of the shifted operator).  All pairs (A, B) built
 *     from the linear factors are tried; y = C(n) Z^n Prod Gamma(n + alpha) /
 *     Prod Gamma(n + beta).
 *  4. Initial values.  S(n) = Sum_i c_i y_i(n), the c_i from direct
 *     enumeration at integer n past the integer roots of p_J (where the
 *     recurrence determines S from J consecutive values), then checked at
 *     further points: agreement on J consecutive values there PROVES the
 *     identity for every larger n, given the verified certificate.  The
 *     closed form is finally spot-checked from n = 0 (sum_verify_at_integers).
 *
 * Anything outside the method -- a summand that is not hypergeometric in n
 * and k, no recurrence up to ZB_MAX_ORDER, a recurrence with no (or too few)
 * hypergeometric solutions (Sum[Binomial[n, k]^3, {k, 0, n}], Franel's
 * numbers, has none), a non-hypergeometric right side -- falls through, and
 * the Sum stays unevaluated.  Every step is linear algebra or a bounded
 * enumeration, so the stage always terminates.
 */

#include "sum_internal.h"
#include "symtab.h"
#include "eval.h"
#include "expr.h"
#include "attr.h"
#include "poly.h"
#include "arithmetic.h"   /* is_infinity_sym */
#include "message.h"      /* mth_msg_suppress_push: quiet internal probes */
#include "sym_names.h"
#include <string.h>
#include <stdlib.h>
#include <stdio.h>
#include <stdint.h>
#include <stdarg.h>

#define ZB_MAX_ORDER      3      /* creative-telescoping orders tried       */
#define ZB_MAX_XDEG      24      /* Gosper polynomial degree cap            */
#define ZB_DISPERSION    64      /* Gosper-Petkovsek dispersion search      */
#define ZB_MAX_PAIRS   1024      /* Hyper (A, B) pairs                      */
#define ZB_MAX_CDEG      24      /* Hyper polynomial C degree cap           */
#define ZB_MAX_SOLS      16      /* hypergeometric solutions kept           */
#define ZB_MAX_FACTORS   12      /* linear factors of p_0 / p_J             */

/* ------------------------------------------------------------------ */
/*  Small expression helpers                                           */
/* ------------------------------------------------------------------ */

/* head[args...] from n owned args, evaluated. */
static Expr* zc(const char* head, int n, ...) {
    Expr* a[8];
    va_list ap;
    va_start(ap, n);
    for (int i = 0; i < n; i++) a[i] = va_arg(ap, Expr*);
    va_end(ap);
    return sum_eval(head, a, (size_t)n);
}

/* Unevaluated head[args...] from n owned args. */
static Expr* zu(const char* head, int n, ...) {
    Expr* a[8];
    va_list ap;
    va_start(ap, n);
    for (int i = 0; i < n; i++) a[i] = va_arg(ap, Expr*);
    va_end(ap);
    return expr_new_function(expr_new_symbol(head), a, (size_t)n);
}

static Expr* cp(const Expr* e) { return expr_copy((Expr*)e); }

static bool zb_head(const Expr* e, const char* h) {
    return e && e->type == EXPR_FUNCTION && e->data.function.head->type == EXPR_SYMBOL
        && e->data.function.head->data.symbol.name == h;
}

static bool zb_is_int(const Expr* e, int64_t v) {
    return e && e->type == EXPR_INTEGER && e->data.integer == v;
}

static bool zb_singular(const Expr* e) {
    if (!e) return true;
    if (e->type == EXPR_SYMBOL)
        return e->data.symbol.name == SYM_Indeterminate || e->data.symbol.name == SYM_ComplexInfinity
            || e->data.symbol.name == SYM_Infinity;
    if (e->type != EXPR_FUNCTION) return false;
    if (zb_head(e, SYM_DirectedInfinity)) return true;
    if (zb_singular(e->data.function.head)) return true;
    for (size_t i = 0; i < e->data.function.arg_count; i++)
        if (zb_singular(e->data.function.args[i])) return true;
    return false;
}

/* e /. v -> v + s */
static Expr* zb_shift(Expr* e, Expr* v, int64_t s) {
    if (s == 0) return cp(e);
    Expr* nv = zc("Plus", 2, cp(v), sum_int(s));
    Expr* r = sum_subst(e, v, nv);
    expr_free(nv);
    return r;
}

static Expr* zb_together(Expr* e) { return zc("Together", 1, e); }   /* consumes */

static bool zb_poly_in(Expr* e, Expr* v) {
    Expr* vars[1] = { v };
    return is_polynomial(e, vars, 1);
}

static int zb_deg(Expr* e, Expr* v) {
    if (zb_is_int(e, 0)) return -1;
    Expr* x = zc("Exponent", 2, zc("Expand", 1, cp(e)), cp(v));
    int d = (x && x->type == EXPR_INTEGER) ? (int)x->data.integer : -2;
    if (x) expr_free(x);
    return d;
}

static Expr* zb_coeff(Expr* e, Expr* v, int d) {
    return zc("Coefficient", 3, zc("Expand", 1, cp(e)), cp(v), sum_int(d));
}

static bool zb_is_zero(Expr* e) {
    Expr* t = zb_together(cp(e));
    bool z = zb_is_int(t, 0);
    expr_free(t);
    return z;
}

/* Binomial, Pochhammer, Gamma, Multinomial -> Factorial throughout e (owned
 * copy), so Simplify reduces the term ratio of a hypergeometric term to a
 * rational function. */
static Expr* zb_fact(const Expr* e) {
    if (e->type != EXPR_FUNCTION) return cp(e);
    size_t n = e->data.function.arg_count;
    Expr** a = malloc(sizeof(Expr*) * (n ? n : 1));
    for (size_t i = 0; i < n; i++) a[i] = zb_fact(e->data.function.args[i]);
    const Expr* h = e->data.function.head;
    Expr* out = NULL;
    if (h->type == EXPR_SYMBOL && h->data.symbol.name == SYM_Binomial && n == 2) {
        out = zu("Times", 3, zu("Factorial", 1, cp(a[0])),
                 zu("Power", 2, zu("Factorial", 1, cp(a[1])), sum_int(-1)),
                 zu("Power", 2, zu("Factorial", 1, zu("Plus", 2, cp(a[0]),
                     zu("Times", 2, sum_int(-1), cp(a[1])))), sum_int(-1)));
    } else if (h->type == EXPR_SYMBOL && h->data.symbol.name == SYM_Pochhammer && n == 2) {
        out = zu("Times", 2, zu("Factorial", 1, zu("Plus", 3, cp(a[0]), cp(a[1]), sum_int(-1))),
                 zu("Power", 2, zu("Factorial", 1, zu("Plus", 2, cp(a[0]), sum_int(-1))), sum_int(-1)));
    } else if (h->type == EXPR_SYMBOL && h->data.symbol.name == SYM_Gamma && n == 1) {
        out = zu("Factorial", 1, zu("Plus", 2, cp(a[0]), sum_int(-1)));
    }
    if (out) {
        for (size_t i = 0; i < n; i++) expr_free(a[i]);
        free(a);
        return out;
    }
    out = expr_new_function(cp(h), a, n);
    free(a);
    return out;
}

/* Fx(v + 1)/Fx(v) reduced to a rational function in BOTH vars (Fx already
 * factorialised), or NULL. */
static Expr* zb_ratio(Expr* Fx, Expr* v, Expr* w) {
    Expr* sh = zb_shift(Fx, v, 1);
    Expr* r = zb_together(zc("Simplify", 1, zu("Times", 2, sh, zu("Power", 2, cp(Fx), sum_int(-1)))));
    Expr* num = zc("Numerator", 1, cp(r));
    Expr* den = zc("Denominator", 1, cp(r));
    bool ok = !zb_singular(r) && zb_poly_in(num, v) && zb_poly_in(den, v)
              && zb_poly_in(num, w) && zb_poly_in(den, w);
    expr_free(num); expr_free(den);
    if (!ok) { expr_free(r); return NULL; }
    return r;
}

static bool zb_int_affine(Expr* e, Expr* n, int64_t* s, int64_t* beta);

/* The value of e for every LARGE integer n (owned copy): a factorial whose
 * argument is c + s n with s < 0 sits on a pole of Gamma for every n past
 * c/|s|, so it is ComplexInfinity there (1/(-n)! is 0), and (-1)^(s n + c)
 * with s even is (-1)^c.  The closed form is a statement about generic
 * (large) n, and is verified at small n separately. */
static Expr* zb_large_n(const Expr* e, Expr* n) {
    if (e->type != EXPR_FUNCTION) return cp(e);
    size_t m = e->data.function.arg_count;
    Expr** a = malloc(sizeof(Expr*) * (m ? m : 1));
    for (size_t i = 0; i < m; i++) a[i] = zb_large_n(e->data.function.args[i], n);
    Expr* out = expr_new_function(cp(e->data.function.head), a, m);
    free(a);
    int64_t s, c;
    if (zb_head(out, SYM_Factorial) && m == 1) {
        Expr* x = zc("Expand", 1, cp(out->data.function.args[0]));
        bool pole = !sum_free_of(x, n) && zb_int_affine(x, n, &s, &c) && s < 0;
        expr_free(x);
        if (pole) { expr_free(out); return expr_new_symbol(SYM_ComplexInfinity); }
    }
    if (zb_head(out, SYM_Power) && m == 2 && zb_is_int(out->data.function.args[0], -1)) {
        Expr* x = zc("Expand", 1, cp(out->data.function.args[1]));
        bool even = !sum_free_of(x, n) && zb_int_affine(x, n, &s, &c) && s % 2 == 0;
        expr_free(x);
        if (even) { expr_free(out); return sum_int(c % 2 ? -1 : 1); }
    }
    return out;
}

/* Evaluate F at (n, k) = (an, ak) through the factorial form, quietly, for
 * large integer n; a term past a natural boundary (n!/((n+1)! (-1)!) or
 * 1/(-n)!) comes out 0. */
static Expr* zb_at(Expr* Fx, Expr* n, Expr* an, Expr* k, Expr* ak) {
    mth_msg_suppress_push();
    Expr* t1 = sum_subst(Fx, n, an);
    Expr* t2 = sum_subst(t1, k, ak);
    expr_free(t1);
    Expr* t3 = zb_large_n(t2, n);
    expr_free(t2);
    Expr* r = zc("Simplify", 1, t3);
    mth_msg_suppress_pop();
    return r;
}

/* ------------------------------------------------------------------ */
/*  Gosper-Petkovsek normal form                                       */
/* ------------------------------------------------------------------ */

/* A/B (polys in k) -> a/b * c(k+1)/c(k) with gcd(a(k), b(k+h)) = 1, h >= 1.
 * Consumes A and B. */
static void zb_gp_form(Expr* A, Expr* B, Expr* k, Expr** a_out, Expr** b_out, Expr** c_out) {
    Expr* a = A;
    Expr* b = B;
    Expr* c = sum_int(1);
    for (int h = 1; h <= ZB_DISPERSION; h++) {
        for (;;) {
            Expr* bh = zb_shift(b, k, h);
            Expr* g = zc("PolynomialGCD", 2, cp(a), bh);
            if (zb_deg(g, k) <= 0) { expr_free(g); break; }
            Expr* a2 = zc("PolynomialQuotient", 3, cp(a), cp(g), cp(k));
            Expr* gs = zb_shift(g, k, -h);
            Expr* b2 = zc("PolynomialQuotient", 3, cp(b), gs, cp(k));
            expr_free(a); a = a2;
            expr_free(b); b = b2;
            for (int i = 1; i <= h; i++) c = zc("Times", 2, c, zb_shift(g, k, -i));
            expr_free(g);
        }
    }
    *a_out = a; *b_out = b; *c_out = zc("Expand", 1, c);
}

/* ------------------------------------------------------------------ */
/*  Creative telescoping                                               */
/* ------------------------------------------------------------------ */

typedef struct {
    int     J;          /* order */
    Expr**  a;          /* a_0 .. a_J, rational in n (owned) */
    Expr*   R;          /* certificate, rational in n, k (owned) */
} ZbRec;

static void zb_rec_free(ZbRec* z) {
    if (z->a) { for (int j = 0; j <= z->J; j++) if (z->a[j]) expr_free(z->a[j]); free(z->a); }
    if (z->R) expr_free(z->R);
    z->a = NULL; z->R = NULL;
}

static int zb_counter = 0;

/* Try order J; on success fills *out and returns true. rk = F(n,k+1)/F(n,k),
 * rn = F(n+1,k)/F(n,k), both rational. */
static bool zb_telescope(Expr* rk, Expr* rn, Expr* n, Expr* k, int J, ZbRec* out) {
    /* r_j = F(n+j, k)/F(n, k) */
    Expr* r[ZB_MAX_ORDER + 1];
    r[0] = sum_int(1);
    for (int j = 1; j <= J; j++)
        r[j] = zb_together(zc("Times", 2, cp(r[j - 1]), zb_shift(rn, n, j - 1)));
    /* common denominator D and numerators N_j = r_j D */
    Expr* D = sum_int(1);
    for (int j = 1; j <= J; j++)
        D = zc("PolynomialLCM", 2, D, zc("Denominator", 1, cp(r[j])));
    Expr* N[ZB_MAX_ORDER + 1];
    for (int j = 0; j <= J; j++) N[j] = zc("Expand", 1, zc("Cancel", 1, zc("Times", 2, cp(r[j]), cp(D))));
    /* H = F/D; H(k+1)/H(k) = rk D(k)/D(k+1) */
    Expr* hr = zb_together(zc("Times", 3, cp(rk), cp(D), zu("Power", 2, zb_shift(D, k, 1), sum_int(-1))));
    Expr* A0 = zc("Numerator", 1, cp(hr));
    Expr* B0 = zc("Denominator", 1, hr);
    Expr *ga, *gb, *gc;
    zb_gp_form(A0, B0, k, &ga, &gb, &gc);
    Expr* gbb = zb_shift(gb, k, -1);           /* b(k-1) */

    /* unknown coefficient symbols */
    int id = ++zb_counter;
    char name[80];
    Expr* asym[ZB_MAX_ORDER + 1];
    for (int j = 0; j <= J; j++) {
        snprintf(name, sizeof name, "Sum`Zeilberger`a$%d$%d", id, j);
        asym[j] = expr_new_symbol(name);
    }
    /* P = Sum_j a_j N_j with a_J = 1 */
    Expr** pt = malloc(sizeof(Expr*) * (size_t)(J + 1));
    for (int j = 0; j <= J; j++)
        pt[j] = j == J ? cp(N[j]) : zu("Times", 2, cp(asym[j]), cp(N[j]));
    Expr* P = zc("Expand", 1, sum_eval("Plus", pt, (size_t)(J + 1)));
    free(pt);
    Expr* p = zc("Expand", 1, zc("Times", 2, cp(gc), cp(P)));

    /* Gosper degree bound for x */
    int dA = zb_deg(ga, k), dB = zb_deg(gbb, k);
    int dp = -1;
    for (int j = 0; j <= J; j++) {
        Expr* cn = zc("Expand", 1, zc("Times", 2, cp(gc), cp(N[j])));
        int d = zb_deg(cn, k);
        expr_free(cn);
        if (d > dp) dp = d;
    }
    int Dx = -1;
    bool ok = dA >= 0 && dB >= 0 && dp >= 0;
    if (ok) {
        Expr* lA = zb_coeff(ga, k, dA);
        Expr* lB = zb_coeff(gbb, k, dB);
        Expr* dl = zc("Plus", 2, cp(lA), zc("Times", 2, sum_int(-1), cp(lB)));
        bool same_lc = dA == dB && zb_is_zero(dl);
        expr_free(dl);
        if (!same_lc) {
            Dx = dp - (dA > dB ? dA : dB);
        } else {
            Dx = dp - dA + 1;
            if (dA >= 1) {
                Expr* t = zb_together(zc("Times", 2,
                              zc("Plus", 2, zb_coeff(gbb, k, dA - 1),
                                 zc("Times", 2, sum_int(-1), zb_coeff(ga, k, dA - 1))),
                              zu("Power", 2, cp(lA), sum_int(-1))));
                if (t->type == EXPR_INTEGER && t->data.integer > Dx) Dx = (int)t->data.integer;
                expr_free(t);
            }
        }
        expr_free(lA); expr_free(lB);
        ok = Dx >= 0 && Dx <= ZB_MAX_XDEG;
    }

    bool found = false;
    if (ok) {
        int nu = Dx + 1 + J;
        Expr** u = malloc(sizeof(Expr*) * (size_t)nu);
        Expr** xt = malloc(sizeof(Expr*) * (size_t)(Dx + 1));
        for (int i = 0; i <= Dx; i++) {
            snprintf(name, sizeof name, "Sum`Zeilberger`u$%d$%d", id, i);
            u[i] = expr_new_symbol(name);
            xt[i] = zu("Times", 2, cp(u[i]), zu("Power", 2, cp(k), sum_int(i)));
        }
        for (int j = 0; j < J; j++) u[Dx + 1 + j] = cp(asym[j]);
        Expr* x = sum_eval("Plus", xt, (size_t)(Dx + 1));
        free(xt);
        Expr* eq = zc("Expand", 1, zu("Plus", 3,
                       zu("Times", 2, cp(ga), zb_shift(x, k, 1)),
                       zu("Times", 3, sum_int(-1), cp(gbb), cp(x)),
                       zu("Times", 2, sum_int(-1), cp(p))));
        Expr* sol = sum_solve_linear_coeffs(eq, k, u, (size_t)nu);
        expr_free(eq);
        if (zb_head(sol, SYM_List) && sol->data.function.arg_count >= 1
            && zb_head(sol->data.function.args[0], SYM_List)) {
            Expr* rules = sol->data.function.args[0];
            /* apply, then zero every unknown left free */
            Expr** zr = malloc(sizeof(Expr*) * (size_t)nu);
            for (int i = 0; i < nu; i++) zr[i] = zu("Rule", 2, cp(u[i]), sum_int(0));
            Expr* zrl = sum_eval("List", zr, (size_t)nu);
            free(zr);
            Expr* xs = zc("ReplaceAll", 2, zc("ReplaceAll", 2, cp(x), cp(rules)), cp(zrl));
            out->J = J;
            out->a = calloc((size_t)(J + 1), sizeof(Expr*));
            for (int j = 0; j < J; j++)
                out->a[j] = zb_together(zc("ReplaceAll", 2, zc("ReplaceAll", 2, cp(asym[j]), cp(rules)), cp(zrl)));
            out->a[J] = sum_int(1);
            /* R = b(k-1) x(k)/(c(k) D) */
            out->R = zb_together(zc("Times", 3, cp(gbb), xs,
                        zu("Power", 2, zc("Times", 2, cp(gc), cp(D)), sum_int(-1))));
            expr_free(zrl);
            /* certificate: Sum_j a_j r_j - (R(k+1) rk - R) == 0 */
            Expr** ct = malloc(sizeof(Expr*) * (size_t)(J + 3));
            for (int j = 0; j <= J; j++) ct[j] = zu("Times", 2, cp(out->a[j]), cp(r[j]));
            ct[J + 1] = zu("Times", 3, sum_int(-1), zb_shift(out->R, k, 1), cp(rk));
            ct[J + 2] = cp(out->R);
            Expr* cert = zb_together(sum_eval("Plus", ct, (size_t)(J + 3)));
            free(ct);
            found = zb_is_int(cert, 0) && !zb_singular(out->a[0]);
            expr_free(cert);
            /* a trivial recurrence (every a_j 0 but a_J) cannot happen with
             * a_J = 1; a vanishing a_0 means a lower order exists -- harmless. */
            if (!found) zb_rec_free(out);
        }
        expr_free(sol);
        expr_free(x);
        for (int i = 0; i < nu; i++) expr_free(u[i]);
        free(u);
    }

    for (int j = 0; j <= J; j++) { expr_free(r[j]); expr_free(N[j]); expr_free(asym[j]); }
    expr_free(D); expr_free(ga); expr_free(gb); expr_free(gc); expr_free(gbb);
    expr_free(P); expr_free(p);
    return found;
}

/* ------------------------------------------------------------------ */
/*  Hyper                                                              */
/* ------------------------------------------------------------------ */

typedef struct { Expr* alpha; int mult; } ZbLin;   /* (n + alpha)^mult */

/* Monic linear factors of the polynomial P in n: fills fs (owned alphas) and
 * returns their count; *nonlinear set when a factor of degree > 1 exists. */
static int zb_linear_factors(Expr* P, Expr* n, ZbLin* fs, int cap, bool* nonlinear) {
    *nonlinear = false;
    Expr* fl = zc("FactorList", 1, cp(P));
    int nf = 0;
    if (!zb_head(fl, SYM_List)) { expr_free(fl); *nonlinear = true; return 0; }
    for (size_t i = 0; i < fl->data.function.arg_count; i++) {
        Expr* pr = fl->data.function.args[i];
        if (!zb_head(pr, SYM_List) || pr->data.function.arg_count != 2
            || pr->data.function.args[1]->type != EXPR_INTEGER) continue;
        Expr* g = pr->data.function.args[0];
        int d = zb_deg(g, n);
        if (d <= 0) continue;
        if (d > 1) { *nonlinear = true; continue; }
        if (nf >= cap) { *nonlinear = true; continue; }
        /* g = g1 n + g0 -> alpha = g0/g1 */
        Expr* g1 = zb_coeff(g, n, 1);
        Expr* g0 = zb_coeff(g, n, 0);
        fs[nf].alpha = zb_together(zc("Times", 2, g0, zu("Power", 2, g1, sum_int(-1))));
        fs[nf].mult = (int)pr->data.function.args[1]->data.integer;
        nf++;
    }
    expr_free(fl);
    return nf;
}

/* Prod (n + alpha_i)^e_i over the divisor exponent vector e (unevaluated -> evaluated). */
static Expr* zb_divisor(ZbLin* fs, const int* e, int nf, Expr* n) {
    Expr* r = sum_int(1);
    for (int i = 0; i < nf; i++)
        if (e[i]) r = zc("Times", 2, r, zu("Power", 2, zc("Plus", 2, cp(n), cp(fs[i].alpha)), sum_int(e[i])));
    return r;
}

/* Is a root Z acceptable: nonzero, finite, rational in the parameters (no
 * radical, Root object or imaginary unit: those terms are hypergeometric
 * only over an extension, and the closed form is kept over Q(params)). */
static bool zb_irrational(const Expr* z) {
    if (!z) return true;
    if (z->type == EXPR_SYMBOL) return z->data.symbol.name == SYM_I;
    if (z->type != EXPR_FUNCTION) return false;
    if (zb_head(z, SYM_Root) || zb_head(z, SYM_Complex)) return true;
    if (zb_head(z, SYM_Power) && z->data.function.arg_count == 2
        && z->data.function.args[1]->type != EXPR_INTEGER) return true;
    for (size_t i = 0; i < z->data.function.arg_count; i++)
        if (zb_irrational(z->data.function.args[i])) return true;
    return false;
}

static bool zb_plain_root(Expr* z) {
    return z && !zb_is_int(z, 0) && !zb_singular(z) && !zb_irrational(z);
}

/* Nonnegative integer roots of the polynomial phi in the symbol D, largest
 * first, capped. */
static int zb_nonneg_int_roots(Expr* phi, Expr* Dsym, int* out, int cap) {
    Expr* sol = zc("Solve", 2, zu("Equal", 2, cp(phi), sum_int(0)), cp(Dsym));
    int nr = 0;
    if (zb_head(sol, SYM_List)) {
        for (size_t i = 0; i < sol->data.function.arg_count && nr < cap; i++) {
            Expr* s = sol->data.function.args[i];
            if (!zb_head(s, SYM_List) || s->data.function.arg_count != 1) continue;
            Expr* rl = s->data.function.args[0];
            if (!zb_head(rl, SYM_Rule)) continue;
            Expr* v = rl->data.function.args[1];
            if (v->type == EXPR_INTEGER && v->data.integer >= 0 && v->data.integer <= ZB_MAX_CDEG) {
                bool dup = false;
                for (int t = 0; t < nr; t++) dup |= out[t] == (int)v->data.integer;
                if (!dup) out[nr++] = (int)v->data.integer;
            }
        }
    }
    expr_free(sol);
    /* sort descending */
    for (int i = 0; i < nr; i++)
        for (int j = i + 1; j < nr; j++)
            if (out[j] > out[i]) { int t = out[i]; out[i] = out[j]; out[j] = t; }
    return nr;
}

/* Polynomial solutions C (nonzero) of Sum_j q_j(n) C(n+j) = 0; returns the
 * first found (owned) or NULL. */
static Expr* zb_poly_solution(Expr** q, int J, Expr* n) {
    /* Delta form: r_i = Sum_{j >= i} Binomial(j, i) q_j */
    Expr* rr[ZB_MAX_ORDER + 2];
    int b = INT32_MIN;
    for (int i = 0; i <= J; i++) {
        Expr** t = malloc(sizeof(Expr*) * (size_t)(J + 1));
        size_t w = 0;
        for (int j = i; j <= J; j++) {
            int64_t bin = 1;
            for (int s = 0; s < i; s++) bin = bin * (j - s) / (s + 1);
            t[w++] = zu("Times", 2, sum_int(bin), cp(q[j]));
        }
        rr[i] = zc("Expand", 1, sum_eval("Plus", t, w));
        free(t);
        int d = zb_deg(rr[i], n);
        if (d >= 0 && d - i > b) b = d - i;
    }
    Expr* Dsym = expr_new_symbol("Sum`Zeilberger`D$");
    Expr* phi = sum_int(0);
    for (int i = 0; i <= J; i++) {
        int d = zb_deg(rr[i], n);
        if (d < 0 || d - i != b) continue;
        Expr* ff = sum_int(1);
        for (int s = 0; s < i; s++) ff = zc("Times", 2, ff, zc("Plus", 2, cp(Dsym), sum_int(-s)));
        phi = zc("Plus", 2, phi, zc("Times", 2, zb_coeff(rr[i], n, d), ff));
    }
    for (int i = 0; i <= J; i++) expr_free(rr[i]);
    int roots[ZB_MAX_CDEG + 1];
    int nr = zb_nonneg_int_roots(phi, Dsym, roots, ZB_MAX_CDEG + 1);
    expr_free(phi); expr_free(Dsym);

    Expr* found = NULL;
    for (int ri = 0; ri < nr && !found; ri++) {
        int Dd = roots[ri];
        Expr** cs = malloc(sizeof(Expr*) * (size_t)(Dd + 1));
        Expr** ct = malloc(sizeof(Expr*) * (size_t)(Dd + 1));
        char name[64];
        int id = ++zb_counter;
        for (int i = 0; i <= Dd; i++) {
            snprintf(name, sizeof name, "Sum`Zeilberger`c$%d$%d", id, i);
            cs[i] = expr_new_symbol(name);
            ct[i] = zu("Times", 2, i == Dd ? sum_int(1) : cp(cs[i]), zu("Power", 2, cp(n), sum_int(i)));
        }
        Expr* C = sum_eval("Plus", ct, (size_t)(Dd + 1));
        free(ct);
        Expr** lt = malloc(sizeof(Expr*) * (size_t)(J + 1));
        for (int j = 0; j <= J; j++) lt[j] = zu("Times", 2, cp(q[j]), zb_shift(C, n, j));
        Expr* eq = zc("Expand", 1, sum_eval("Plus", lt, (size_t)(J + 1)));
        free(lt);
        Expr* sol = Dd > 0 ? sum_solve_linear_coeffs(eq, n, cs, (size_t)Dd)
                           : (zb_is_int(eq, 0)
                                  ? zu("List", 1, zu("List", 0))
                                  : zu("List", 0));
        if (zb_head(sol, SYM_List) && sol->data.function.arg_count >= 1) {
            Expr** zr = malloc(sizeof(Expr*) * (size_t)(Dd + 1));
            for (int i = 0; i <= Dd; i++) zr[i] = zu("Rule", 2, cp(cs[i]), sum_int(0));
            Expr* zrl = sum_eval("List", zr, (size_t)(Dd + 1));
            free(zr);
            found = zc("Expand", 1, zc("ReplaceAll", 2, zc("ReplaceAll", 2, cp(C),
                        cp(sol->data.function.args[0])), zrl));
            if (zb_is_int(found, 0)) { expr_free(found); found = NULL; }
        }
        expr_free(sol); expr_free(eq); expr_free(C);
        for (int i = 0; i <= Dd; i++) expr_free(cs[i]);
        free(cs);
    }
    return found;
}

typedef struct { Expr* y; Expr* ratio; } ZbSol;

/* All hypergeometric solutions (up to the caps) of Sum_j p_j y(n+j) = 0. */
static int zb_hyper(Expr** pj, int J, Expr* n, ZbSol* sols, int cap) {
    int ns = 0;
    ZbLin fa[ZB_MAX_FACTORS], fb[ZB_MAX_FACTORS];
    bool nl0, nl1;
    int na = zb_linear_factors(pj[0], n, fa, ZB_MAX_FACTORS, &nl0);
    Expr* pJs = zb_shift(pj[J], n, -(J - 1));
    int nb = zb_linear_factors(pJs, n, fb, ZB_MAX_FACTORS, &nl1);
    expr_free(pJs);
    /* divisor exponent vectors */
    int64_t cntA = 1, cntB = 1;
    for (int i = 0; i < na; i++) cntA *= fa[i].mult + 1;
    for (int i = 0; i < nb; i++) cntB *= fb[i].mult + 1;
    if (cntA * cntB > ZB_MAX_PAIRS) goto done;
    int ea[ZB_MAX_FACTORS], eb[ZB_MAX_FACTORS];
    for (int64_t ia = 0; ia < cntA && ns < cap; ia++) {
        int64_t t = ia;
        for (int i = 0; i < na; i++) { ea[i] = (int)(t % (fa[i].mult + 1)); t /= fa[i].mult + 1; }
        Expr* A = zb_divisor(fa, ea, na, n);
        for (int64_t ib = 0; ib < cntB && ns < cap; ib++) {
            int64_t u = ib;
            for (int i = 0; i < nb; i++) { eb[i] = (int)(u % (fb[i].mult + 1)); u /= fb[i].mult + 1; }
            Expr* B = zb_divisor(fb, eb, nb, n);
            /* P_j = p_j Prod_{i<j} A(n+i) Prod_{i=j}^{J-1} B(n+i) */
            Expr* P[ZB_MAX_ORDER + 2];
            int dmax = -1;
            for (int j = 0; j <= J; j++) {
                Expr* pr = cp(pj[j]);
                for (int i = 0; i < j; i++) pr = zc("Times", 2, pr, zb_shift(A, n, i));
                for (int i = j; i < J; i++) pr = zc("Times", 2, pr, zb_shift(B, n, i));
                P[j] = zc("Expand", 1, pr);
                int d = zb_deg(P[j], n);
                if (d > dmax) dmax = d;
            }
            Expr* Zs = expr_new_symbol("Sum`Zeilberger`Z$");
            Expr* zp = sum_int(0);
            for (int j = 0; j <= J; j++)
                if (zb_deg(P[j], n) == dmax)
                    zp = zc("Plus", 2, zp, zc("Times", 2, zb_coeff(P[j], n, dmax),
                                                zu("Power", 2, cp(Zs), sum_int(j))));
            Expr* zsol = zc("Solve", 2, zu("Equal", 2, zp, sum_int(0)), cp(Zs));
            if (zb_head(zsol, SYM_List)) {
                for (size_t zi = 0; zi < zsol->data.function.arg_count && ns < cap; zi++) {
                    Expr* s = zsol->data.function.args[zi];
                    if (!zb_head(s, SYM_List) || s->data.function.arg_count != 1
                        || !zb_head(s->data.function.args[0], SYM_Rule)) continue;
                    Expr* Z = s->data.function.args[0]->data.function.args[1];
                    if (!zb_plain_root(Z)) continue;
                    Expr* q[ZB_MAX_ORDER + 2];
                    for (int j = 0; j <= J; j++)
                        q[j] = zc("Expand", 1, zc("Times", 2, zu("Power", 2, cp(Z), sum_int(j)), cp(P[j])));
                    Expr* C = zb_poly_solution(q, J, n);
                    for (int j = 0; j <= J; j++) expr_free(q[j]);
                    if (!C) continue;
                    /* ratio and term */
                    Expr* ratio = zb_together(zc("Times", 4, cp(Z), cp(A),
                                      zu("Power", 2, cp(B), sum_int(-1)),
                                      zc("Times", 2, zb_shift(C, n, 1), zu("Power", 2, cp(C), sum_int(-1)))));
                    bool dup = false;
                    for (int t2 = 0; t2 < ns && !dup; t2++) {
                        Expr* d = zc("Plus", 2, cp(ratio), zc("Times", 2, sum_int(-1), cp(sols[t2].ratio)));
                        dup = zb_is_zero(d);
                        expr_free(d);
                    }
                    if (dup) { expr_free(ratio); expr_free(C); continue; }
                    Expr* y = zc("Times", 2, C, zu("Power", 2, cp(Z), cp(n)));
                    for (int i = 0; i < na; i++)
                        if (ea[i]) y = zc("Times", 2, y, zu("Power", 2,
                                      zu("Gamma", 1, zc("Plus", 2, cp(n), cp(fa[i].alpha))), sum_int(ea[i])));
                    for (int i = 0; i < nb; i++)
                        if (eb[i]) y = zc("Times", 2, y, zu("Power", 2,
                                      zu("Gamma", 1, zc("Plus", 2, cp(n), cp(fb[i].alpha))), sum_int(-eb[i])));
                    sols[ns].y = y;
                    sols[ns].ratio = ratio;
                    ns++;
                }
            }
            expr_free(zsol); expr_free(Zs);
            for (int j = 0; j <= J; j++) expr_free(P[j]);
            expr_free(B);
        }
        expr_free(A);
    }
done:
    for (int i = 0; i < na; i++) expr_free(fa[i].alpha);
    for (int i = 0; i < nb; i++) expr_free(fb[i].alpha);
    return ns;
}

/* ------------------------------------------------------------------ */
/*  The definite sum                                                   */
/* ------------------------------------------------------------------ */

/* e == s n + beta with machine integers s, beta. */
static bool zb_int_affine(Expr* e, Expr* n, int64_t* s, int64_t* beta) {
    Expr* z = sum_int(0); Expr* o = sum_int(1);
    Expr* e0 = sum_subst(e, n, z);
    Expr* e1 = sum_subst(e, n, o);
    expr_free(z); expr_free(o);
    bool ok = e0->type == EXPR_INTEGER && e1->type == EXPR_INTEGER;
    if (ok) {
        *beta = e0->data.integer;
        *s = e1->data.integer - *beta;
        Expr* chk = zc("Expand", 1, zu("Plus", 3, cp(e), zu("Times", 2, sum_int(-*s), cp(n)), sum_int(-*beta)));
        ok = zb_is_int(chk, 0);
        expr_free(chk);
    }
    expr_free(e0); expr_free(e1);
    return ok;
}

/* Integer roots of the polynomial P in n (largest returned, or INT64_MIN). */
static int64_t zb_max_int_root(Expr* P, Expr* n) {
    Expr* sol = zc("Solve", 2, zu("Equal", 2, cp(P), sum_int(0)), cp(n));
    int64_t best = INT64_MIN;
    if (zb_head(sol, SYM_List))
        for (size_t i = 0; i < sol->data.function.arg_count; i++) {
            Expr* s = sol->data.function.args[i];
            if (!zb_head(s, SYM_List) || s->data.function.arg_count != 1
                || !zb_head(s->data.function.args[0], SYM_Rule)) continue;
            Expr* v = s->data.function.args[0]->data.function.args[1];
            if (v->type == EXPR_INTEGER && v->data.integer > best) best = v->data.integer;
        }
    expr_free(sol);
    return best;
}

/* S(v) by direct enumeration (quiet), or NULL. */
static Expr* zb_enumerate(Expr* f, Expr* k, Expr* l, Expr* u, Expr* n, int64_t v) {
    Expr* ve = sum_int(v);
    Expr* hi = sum_subst(u, n, ve);
    Expr* fv = sum_subst(f, n, ve);
    expr_free(ve);
    if (hi->type != EXPR_INTEGER) { expr_free(hi); expr_free(fv); return NULL; }
    mth_msg_suppress_push();
    Expr* s = zc("Sum", 2, fv, zu("List", 3, cp(k), cp(l), hi));
    mth_msg_suppress_pop();
    if (zb_singular(s) || zb_head(s, SYM_Sum)) { expr_free(s); return NULL; }
    return s;
}

/* The right side of the summed telescoping relation,
 *   G(n, u+1) - G(n, l) + Sum_j a_j(n) Sum_{i=1}^{s j} F(n+j, u+i),
 * with G = R F.  A boundary value is formed as a hypergeometric term times a
 * rational factor reduced BEFORE substitution, so a vanishing F against a
 * pole of R (the natural boundary: Binomial[n, n + 1] = 0, R(n, n + 1) = oo)
 * cancels instead of giving 0 oo:
 *   G(n, u+1) = [R(n, k+1) rk(n, k)]_{k=u} F(n, u),
 *   G(n, l)   = R(n, l) F(n, l), or [R(n, k)/rk(n, k)]_{k=l} F(n, l+1).
 * NULL when a boundary value stays singular. */
static Expr* zb_rhs(ZbRec* rec, Expr* Fx, Expr* rk, Expr* n, Expr* k,
                    Expr* l, Expr* u, int64_t s) {
    Expr* brk = zb_together(zc("Times", 2, zb_shift(rec->R, k, 1), cp(rk)));
    Expr* br = zb_together(sum_subst(brk, k, u));
    expr_free(brk);
    if (zb_singular(br)) { expr_free(br); return NULL; }
    Expr* Gu = zc("Times", 2, br, zb_at(Fx, n, n, k, u));
    Expr* Rl = zb_together(sum_subst(rec->R, k, l));
    Expr* Gl = NULL;
    if (!zb_singular(Rl)) {
        Gl = zc("Times", 2, cp(Rl), zb_at(Fx, n, n, k, l));
    } else {
        Expr* q = zb_together(zc("Times", 2, cp(rec->R), zu("Power", 2, cp(rk), sum_int(-1))));
        Expr* br2 = zb_together(sum_subst(q, k, l));
        expr_free(q);
        if (!zb_singular(br2)) {
            Expr* lp1 = zc("Plus", 2, cp(l), sum_int(1));
            Gl = zc("Times", 2, br2, zb_at(Fx, n, n, k, lp1));
            expr_free(lp1);
        } else {
            expr_free(br2);
        }
    }
    expr_free(Rl);
    if (!Gl || zb_singular(Gu) || zb_singular(Gl)) {
        expr_free(Gu);
        if (Gl) expr_free(Gl);
        return NULL;
    }
    Expr* rhs = zc("Plus", 2, Gu, zc("Times", 2, sum_int(-1), Gl));
    for (int j = 1; j <= rec->J; j++) {
        for (int64_t i = 1; i <= s * j; i++) {
            Expr* nj = zc("Plus", 2, cp(n), sum_int(j));
            Expr* ki = zc("Plus", 2, cp(u), sum_int(i));
            Expr* t = zb_at(Fx, n, nj, k, ki);
            expr_free(nj); expr_free(ki);
            rhs = zc("Plus", 2, rhs, zc("Times", 2, cp(rec->a[j]), t));
        }
    }
    rhs = zc("Simplify", 1, rhs);
    if (zb_singular(rhs)) { expr_free(rhs); return NULL; }
    return rhs;
}

#define ZB_FIT_SCAN 40   /* integer n inspected for fitting points */

static Expr* zb_definite(Expr* f, Expr* k, Expr* l, Expr* u, Expr* n) {
    int64_t s, beta;
    if (!zb_int_affine(u, n, &s, &beta) || s < 1 || s > 8) return NULL;
    if (l->type != EXPR_INTEGER) return NULL;

    Expr* Fx = zb_fact(f);
    Expr* rk = zb_ratio(Fx, k, n);
    Expr* rn = rk ? zb_ratio(Fx, n, k) : NULL;
    if (!rk || !rn) { if (rk) expr_free(rk); if (rn) expr_free(rn); expr_free(Fx); return NULL; }

    ZbRec rec = { 0, NULL, NULL };
    bool have = false;
    for (int J = 1; J <= ZB_MAX_ORDER && !have; J++) have = zb_telescope(rk, rn, n, k, J, &rec);
    Expr* result = NULL;
    if (!have) goto out;

    {
        int J = rec.J;
        mth_msg_suppress_push();   /* boundary probes may touch poles */
        Expr* rhs = zb_rhs(&rec, Fx, rk, n, k, l, u, s);
        mth_msg_suppress_pop();
        if (!rhs) goto out;

        /* recurrence coefficients (rational) -> polynomials p_j */
        int Jp = J;
        Expr* co[ZB_MAX_ORDER + 2];
        if (zb_is_int(rhs, 0)) {
            for (int j = 0; j <= J; j++) co[j] = cp(rec.a[j]);
        } else {
            Expr* rho = zb_together(zc("Simplify", 1, zu("Times", 2, zb_shift(rhs, n, 1),
                                         zu("Power", 2, cp(rhs), sum_int(-1)))));
            Expr* rnum = zc("Numerator", 1, cp(rho));
            Expr* rden = zc("Denominator", 1, cp(rho));
            bool rat = zb_poly_in(rnum, n) && zb_poly_in(rden, n) && !zb_singular(rho);
            expr_free(rnum); expr_free(rden);
            if (!rat) { expr_free(rho); expr_free(rhs); goto out; }
            Jp = J + 1;
            for (int j = 0; j <= Jp; j++) {
                Expr* hi = j >= 1 ? zb_shift(rec.a[j - 1], n, 1) : sum_int(0);
                Expr* lo = j <= J ? zc("Times", 2, cp(rho), cp(rec.a[j])) : sum_int(0);
                co[j] = zb_together(zc("Plus", 2, hi, zc("Times", 2, sum_int(-1), lo)));
            }
            expr_free(rho);
        }
        expr_free(rhs);
        Expr* L = sum_int(1);
        for (int j = 0; j <= Jp; j++) L = zc("PolynomialLCM", 2, L, zc("Denominator", 1, cp(co[j])));
        Expr* pj[ZB_MAX_ORDER + 2];
        for (int j = 0; j <= Jp; j++) {
            pj[j] = zc("Expand", 1, zc("Cancel", 1, zc("Times", 2, co[j], cp(L))));
        }
        expr_free(L);
        /* content: divide out a common factor free of n is unnecessary */

        ZbSol sols[ZB_MAX_SOLS];
        int ns = (zb_is_int(pj[0], 0) || zb_is_int(pj[Jp], 0)) ? 0
                 : zb_hyper(pj, Jp, n, sols, ZB_MAX_SOLS);

        if (ns > 0) {
            /* fitting points: n >= n1, range nonempty, all y finite */
            int64_t n1 = 0;
            int64_t rt = zb_max_int_root(pj[Jp], n);
            if (rt != INT64_MIN && rt - Jp + 1 > n1) n1 = rt - Jp + 1;   /* p_J(n - J) != 0 beyond */
            if (rt != INT64_MIN && rt + 1 > n1) n1 = rt + 1;
            int need = ns + (Jp > ns ? Jp : ns) + 2;   /* fit + proof window */
            int64_t pts[ZB_FIT_SCAN];
            Expr* sv[ZB_FIT_SCAN];
            Expr** yv = calloc((size_t)ZB_FIT_SCAN * (size_t)ns, sizeof(Expr*));
            int npt = 0;
            for (int64_t v = n1; v < n1 + ZB_FIT_SCAN && npt < need; v++) {
                Expr* ve = sum_int(v);
                Expr* hi = sum_subst(u, n, ve);
                bool nonempty = hi->type == EXPR_INTEGER && hi->data.integer >= l->data.integer;
                expr_free(hi);
                bool fin = nonempty;
                Expr* yy[ZB_MAX_SOLS];
                mth_msg_suppress_push();
                for (int i = 0; i < ns; i++) {
                    yy[i] = fin ? sum_subst(sols[i].y, n, ve) : NULL;
                    if (fin && zb_singular(yy[i])) fin = false;
                }
                mth_msg_suppress_pop();
                Expr* S = fin ? zb_enumerate(f, k, l, u, n, v) : NULL;
                if (!S) {
                    for (int i = 0; i < ns; i++) if (yy[i]) expr_free(yy[i]);
                    /* a break in the window restarts it (consecutive points) */
                    for (int t = 0; t < npt; t++) {
                        expr_free(sv[t]);
                        for (int i = 0; i < ns; i++) expr_free(yv[t * ns + i]);
                    }
                    npt = 0;
                    expr_free(ve);
                    continue;
                }
                pts[npt] = v;
                sv[npt] = S;
                for (int i = 0; i < ns; i++) yv[npt * ns + i] = yy[i];
                npt++;
                expr_free(ve);
            }
            if (npt == need) {
                /* solve Sum_i c_i y_i(pts[t]) = S(pts[t]) on the first ns points */
                Expr* csym[ZB_MAX_SOLS];
                char name[64];
                int id = ++zb_counter;
                for (int i = 0; i < ns; i++) {
                    snprintf(name, sizeof name, "Sum`Zeilberger`k$%d$%d", id, i);
                    csym[i] = expr_new_symbol(name);
                }
                Expr** eqs = malloc(sizeof(Expr*) * (size_t)ns);
                for (int t = 0; t < ns; t++) {
                    Expr** tt = malloc(sizeof(Expr*) * (size_t)ns);
                    for (int i = 0; i < ns; i++) tt[i] = zu("Times", 2, cp(csym[i]), cp(yv[t * ns + i]));
                    eqs[t] = zu("Equal", 2, sum_eval("Plus", tt, (size_t)ns), cp(sv[t]));
                    free(tt);
                }
                Expr* cl = sum_eval("List", csym, (size_t)ns);   /* adopts csym */
                Expr* sol = zc("Quiet", 1, zu("Solve", 2, sum_eval("List", eqs, (size_t)ns), cp(cl)));
                free(eqs);
                if (zb_head(sol, SYM_List) && sol->data.function.arg_count == 1) {
                    Expr* rules = sol->data.function.args[0];
                    Expr** zr = malloc(sizeof(Expr*) * (size_t)ns);
                    for (int i = 0; i < ns; i++) zr[i] = zu("Rule", 2, cp(cl->data.function.args[i]), sum_int(0));
                    Expr* zrl = sum_eval("List", zr, (size_t)ns);
                    free(zr);
                    Expr** terms = malloc(sizeof(Expr*) * (size_t)ns);
                    for (int i = 0; i < ns; i++)
                        terms[i] = zu("Times", 2, zc("Together", 1, zc("ReplaceAll", 2,
                                       zc("ReplaceAll", 2, cp(cl->data.function.args[i]), cp(rules)), cp(zrl))),
                                   cp(sols[i].y));
                    Expr* cand = sum_eval("Plus", terms, (size_t)ns);
                    free(terms);
                    expr_free(zrl);
                    /* check every remaining point of the window */
                    bool good = !zb_singular(cand);
                    for (int t = ns; t < npt && good; t++) {
                        Expr* pv = sum_int(pts[t]);
                        mth_msg_suppress_push();
                        Expr* cv = sum_subst(cand, n, pv);
                        mth_msg_suppress_pop();
                        Expr* d = zc("Plus", 2, cv, zc("Times", 2, sum_int(-1), cp(sv[t])));
                        Expr* dz = zc("Simplify", 1, zc("Together", 1, d));
                        good = zb_is_int(dz, 0);
                        expr_free(dz); expr_free(pv);
                    }
                    if (good) result = cand; else expr_free(cand);
                }
                expr_free(sol); expr_free(cl);
            }
            for (int t = 0; t < npt; t++) {
                expr_free(sv[t]);
                for (int i = 0; i < ns; i++) expr_free(yv[t * ns + i]);
            }
            free(yv);
            for (int i = 0; i < ns; i++) { expr_free(sols[i].y); expr_free(sols[i].ratio); }
        }
        for (int j = 0; j <= Jp; j++) expr_free(pj[j]);
    }

out:
    zb_rec_free(&rec);
    expr_free(rk); expr_free(rn); expr_free(Fx);
    return result;
}

static Expr* zb_stage(Expr* res);

/* Quiet, as every internal probe: see builtin_sum_hypergeometric. */
Expr* builtin_sum_zeilberger(Expr* res) {
    mth_msg_suppress_push();
    Expr* r = zb_stage(res);
    mth_msg_suppress_pop();
    return r;
}

static Expr* zb_stage(Expr* res) {
    Expr *f, *var, *imin, *imax;
    bool definite;
    if (!sum_stage_args(res, &f, &var, &imin, &imax, &definite)) return NULL;
    if (!definite || is_infinity_sym(imax) || imax->type == EXPR_INTEGER) return NULL;
    /* the single symbol of the bounds is the recurrence variable */
    Expr* bv = zc("Variables", 1, zu("List", 2, cp(imin), cp(imax)));
    if (!zb_head(bv, SYM_List) || bv->data.function.arg_count != 1
        || bv->data.function.args[0]->type != EXPR_SYMBOL) {
        expr_free(bv);
        return NULL;
    }
    Expr* n = cp(bv->data.function.args[0]);
    expr_free(bv);
    if (sum_free_of(imax, n)) { expr_free(n); return NULL; }

    /* A lower bound depending on n: k -> k + imin, range 0 .. imax - imin. */
    Expr *g, *lo, *hi;
    if (!sum_free_of(imin, n)) {
        Expr* sh = zc("Plus", 2, cp(var), cp(imin));
        g = sum_subst(f, var, sh);
        expr_free(sh);
        lo = sum_int(0);
        hi = zc("Expand", 1, zc("Plus", 2, cp(imax), zc("Times", 2, sum_int(-1), cp(imin))));
    } else {
        g = cp(f); lo = cp(imin); hi = cp(imax);
    }
    Expr* r = zb_definite(g, var, lo, hi, n);
    if (r) {
        Expr* vs = zu("List", 1, cp(n));
        r = sum_tidy_closed_form(r, vs);
        expr_free(vs);
        if (!sum_verify_at_integers(r, f, var, imin, imax, n)) { expr_free(r); r = NULL; }
    }
    expr_free(g); expr_free(lo); expr_free(hi); expr_free(n);
    return r;
}

/* Sum`HyperSolutions[{p0, ..., pJ}, n]: the hypergeometric solutions y(n) of
 * the homogeneous recurrence Sum_j p_j(n) y(n + j) = 0, p_j polynomials in n
 * over Q(parameters), 1 <= J <= ZB_MAX_ORDER + 1, by Hyper above: a list of
 * pairwise dissimilar terms C(n) Z^n Prod Gamma(n + a)^(+-1), possibly empty.
 * Only rational Z are tried (see zb_plain_root), so the list may be shorter
 * than the full hypergeometric basis over an extension.  Used by RSolve
 * (src/calculus/rsolve.c, src/internal/RSolve.m), which verifies every
 * answer it builds from these terms. */
static Expr* builtin_sum_hypersolutions(Expr* res) {
    if (res->type != EXPR_FUNCTION || res->data.function.arg_count != 2) return NULL;
    Expr* L = res->data.function.args[0];
    Expr* n = res->data.function.args[1];
    if (!zb_head(L, SYM_List) || n->type != EXPR_SYMBOL) return NULL;
    size_t m = L->data.function.arg_count;
    if (m < 2 || m > ZB_MAX_ORDER + 2) return NULL;
    int J = (int)m - 1;
    Expr* pj[ZB_MAX_ORDER + 2];
    bool ok = true;
    for (int j = 0; j <= J; j++) {
        pj[j] = zc("Expand", 1, cp(L->data.function.args[j]));
        if (!zb_poly_in(pj[j], n)) ok = false;
    }
    if (ok && (zb_is_int(pj[0], 0) || zb_is_int(pj[J], 0))) ok = false;
    Expr* out = NULL;
    if (ok) {
        ZbSol sols[ZB_MAX_SOLS];
        mth_msg_suppress_push();
        int ns = zb_hyper(pj, J, n, sols, ZB_MAX_SOLS);
        mth_msg_suppress_pop();
        Expr** ys = malloc(sizeof(Expr*) * (size_t)(ns ? ns : 1));
        for (int i = 0; i < ns; i++) { ys[i] = sols[i].y; expr_free(sols[i].ratio); }
        out = sum_eval("List", ys, (size_t)ns);
        free(ys);
    }
    for (int j = 0; j <= J; j++) expr_free(pj[j]);
    return out;
}

void sum_zeilberger_init(void) {
    symtab_add_builtin("Sum`HyperSolutions", builtin_sum_hypersolutions);
    symtab_get_def("Sum`HyperSolutions")->attributes |= ATTR_PROTECTED;
    symtab_set_docstring("Sum`HyperSolutions",
        "Sum`HyperSolutions[{p0, ..., pJ}, n] gives the hypergeometric solutions "
        "y(n) of Sum_j p_j(n) y(n + j) == 0 (p_j polynomials in n, J <= 4) found by "
        "Petkovsek's Hyper over the rationals, as a list.");
    symtab_add_builtin("Sum`Zeilberger", builtin_sum_zeilberger);
    symtab_get_def("Sum`Zeilberger")->attributes |= ATTR_PROTECTED;
    symtab_set_docstring("Sum`Zeilberger",
        "Sum`Zeilberger[f, k, imin, imax] gives the closed form of the definite "
        "sum of a hypergeometric term f (in k and in the bound symbol n) over "
        "imin <= k <= imax, imax affine in n, by Zeilberger's creative "
        "telescoping and the hypergeometric solutions of the resulting "
        "recurrence (Petkovsek's Hyper), fitted to initial values and verified. "
        "Returns unevaluated when the sum has no such closed form.");
}
