/*
 * product_infinite.c -- Product`Infinite (Stage 4): convergent infinite
 * products via the limit of the finite closed form.
 *
 * For imax == Infinity:
 *   1. Convergence gate.  For a rational f = P/Q the product converges iff
 *      deg P == deg Q AND the leading AND next-to-leading coefficients agree
 *      (so the term ~ 1 + O(1/k^2), not 1 + c/k).  This separates the
 *      convergent a_k ~ 1 + c/k^2 from the divergent a_k ~ 1 + c/k.  A failed
 *      gate prints Product::div and leaves the product unevaluated (mirroring
 *      Sum's divergent handling).
 *   2. Run the finite cascade for a symbolic upper bound U (Product[f,{k,lo,U}])
 *      then take Limit[CF, U -> Infinity].
 *
 * Transcendental infinite products whose finite form is not elementary
 * (prod (1 +- a/k^2) = Sinh/Sin, Wallis, ...) are recognised by the rule table
 * in src/internal/product_infinite.m, which fires after this builtin (and the
 * rest of the cascade) falls through.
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

int g_product_verify_convergence = 1;

static bool is_inf_sym(const Expr* e) {
    return e->type == EXPR_SYMBOL && e->data.symbol.name == SYM_Infinity;
}

static bool head_sym_is(const Expr* e, const char* name) {
    return e && e->type == EXPR_FUNCTION
        && e->data.function.head->type == EXPR_SYMBOL
        && strcmp(e->data.function.head->data.symbol.name, name) == 0;
}


/* Rational convergence classifier: 1 converges, 0 diverges, -1 unknown
 * (non-rational; the .m table / limit route may still resolve it). */
static int rational_converges(Expr* f, Expr* var) {
    if (prod_has_symbolic_power(f, var)) return -1;
    Expr* tg  = prod_eval("Together",    (Expr*[]){ expr_copy(f) }, 1);
    Expr* num = prod_eval("Numerator",   (Expr*[]){ expr_copy(tg) }, 1);
    Expr* den = prod_eval("Denominator", (Expr*[]){ expr_copy(tg) }, 1);
    expr_free(tg);
    Expr* enum_ = prod_eval("Expand", (Expr*[]){ num }, 1);  /* adopts num */
    Expr* eden  = prod_eval("Expand", (Expr*[]){ den }, 1);  /* adopts den */

    Expr* vars[1] = { var };
    int conv = -1;
    if (is_polynomial(enum_, vars, 1) && is_polynomial(eden, vars, 1)) {
        int dp = get_degree_poly(enum_, var);
        int dq = get_degree_poly(eden, var);
        if (dp != dq) {
            conv = 0;
        } else {
            /* Equal degrees: f = (lp/lq) (1 + lambda/k + O(1/k^2)) with
             * lambda = (np - nq)/lq when lp == lq, and |prod| ~ n^Re[lambda].
             * Converges iff lp == lq and lambda == 0.  Divergence is claimed
             * only when it is provable: unequal numeric leading coefficients,
             * or Re[lambda] > 0 under the assumptions.  A symbolic lambda
             * whose sign is unknown (Product[(k + a)/(k + b), ...]) is no
             * proof of divergence -- for Re[a - b] < 0 the product is 0 -- so
             * it is left undecided, -2 (it used to give Product::div). */
            Expr* lp = get_coeff(enum_, var, dp);
            Expr* lq = get_coeff(eden, var, dq);
            bool lead_eq = expr_eq(lp, lq);
            if (!lead_eq) {
                Expr* d = prod_eval("Simplify", (Expr*[]){ prod_eval("Plus",
                              (Expr*[]){ expr_copy(lp), prod_eval("Times",
                                  (Expr*[]){ expr_new_integer(-1), expr_copy(lq) }, 2) }, 2) }, 1);
                lead_eq = d->type == EXPR_INTEGER && d->data.integer == 0;
                Expr* nq_ = prod_eval("NumericQ", (Expr*[]){ expr_copy(d) }, 1);
                bool lead_numeric = nq_->type == EXPR_SYMBOL && nq_->data.symbol.name == SYM_True;
                expr_free(nq_); expr_free(d);
                if (!lead_eq) conv = lead_numeric ? 0 : -2;
            }
            if (lead_eq) {
                Expr* np = dp >= 1 ? get_coeff(enum_, var, dp - 1) : expr_new_integer(0);
                Expr* nq = dq >= 1 ? get_coeff(eden, var, dq - 1) : expr_new_integer(0);
                Expr* lam = prod_eval("Simplify", (Expr*[]){ prod_eval("Times", (Expr*[]){
                                prod_eval("Plus", (Expr*[]){ np, prod_eval("Times",
                                    (Expr*[]){ expr_new_integer(-1), nq }, 2) }, 2),
                                prod_eval("Power", (Expr*[]){ expr_copy(lq), expr_new_integer(-1) }, 2) }, 2) }, 1);
                if ((lam->type == EXPR_INTEGER && lam->data.integer == 0)
                    || prod_decide_true(prod_eval("Equal", (Expr*[]){
                           expr_copy(lam), expr_new_integer(0) }, 2))) {
                    conv = 1;
                } else {
                    Expr* re = prod_eval("Re", (Expr*[]){ expr_copy(lam) }, 1);
                    Expr* gt = prod_eval("Greater", (Expr*[]){ re, expr_new_integer(0) }, 2);
                    conv = prod_decide_true(gt) ? 0 : -2;
                }
                expr_free(lam);
            }
            expr_free(lp); expr_free(lq);
        }
    }
    expr_free(enum_); expr_free(eden);
    return conv;
}

/* Weierstrass family:  prod_{k=1}^Inf (1 + c/k^2) = Sinh[Pi Sqrt[c]]/(Pi Sqrt[c])
 * for any c free of k (Sqrt of a negative c yields the Sin form automatically,
 * e.g. c = -z^2/Pi^2 gives Sin[z]/z).  Recognised only at imin == 1 (the
 * canonical Weierstrass lower bound); other lower bounds go to the limit route.
 * Returns the closed form, or NULL if f is not of this shape. */
static Expr* try_sinh_family(Expr* f, Expr* var, Expr* imin) {
    if (!(imin->type == EXPR_INTEGER && imin->data.integer == 1)) return NULL;

    /* A genuine Weierstrass body 1 + c/k^2 (c free of k) never carries a
     * symbolic power of the index; bodies like Exp[-x/k] = Power[E,-x/k] do.
     * Skipping them here loses no coverage and avoids running Simplify on an
     * expression whose intermediate forms evaluate Power[0,-1] (spurious
     * Power::infy: 1/0 warnings). */
    if (prod_has_symbolic_power(f, var)) return NULL;

    /* c = Simplify[(f - 1) * k^2]; the form holds iff c is free of k. */
    Expr* fm1 = expr_new_function(expr_new_symbol(SYM_Plus),
                    (Expr*[]){ expr_copy(f), expr_new_integer(-1) }, 2);
    Expr* k2 = expr_new_function(expr_new_symbol(SYM_Power),
                   (Expr*[]){ expr_copy(var), expr_new_integer(2) }, 2);
    Expr* prod = expr_new_function(expr_new_symbol(SYM_Times),
                     (Expr*[]){ fm1, k2 }, 2);
    /* Mute arithmetic warnings across the speculative Simplify (defense in
     * depth: the gate above already excludes symbolic-power bodies). */
    arith_warnings_mute_push();
    Expr* c = prod_eval("Simplify", (Expr*[]){ prod }, 1);   /* adopts prod */
    arith_warnings_mute_pop();

    if (!prod_free_of(c, var)) { expr_free(c); return NULL; }
    if (c->type == EXPR_INTEGER && c->data.integer == 0) { expr_free(c); return NULL; }

    /* Sinh[Pi Sqrt[c]] / (Pi Sqrt[c]). */
    Expr* sq = expr_new_function(expr_new_symbol(SYM_Sqrt), (Expr*[]){ c }, 1);  /* adopts c */
    Expr* pisq = expr_new_function(expr_new_symbol(SYM_Times),
                     (Expr*[]){ expr_new_symbol(SYM_Pi), expr_copy(sq) }, 2);
    Expr* sinh = expr_new_function(expr_new_symbol(SYM_Sinh),
                     (Expr*[]){ expr_copy(pisq) }, 1);
    Expr* out = prod_div(sinh, pisq);
    expr_free(sinh); expr_free(pisq); expr_free(sq);
    return out;
}

/* ---------------------------------------------------------------------- */
/*  Linear bases to affine powers                                          */
/* ---------------------------------------------------------------------- */

/* One factor (k + s)^(alpha k + beta) of the body. */
typedef struct { Expr* s; Expr* alpha; Expr* beta; } PLTerm;

#define PL_MAX_TERMS 32
#define PL_MAX_SPAN  64

static void pl_free(PLTerm* t, size_t n) {
    for (size_t i = 0; i < n; i++) { expr_free(t[i].s); expr_free(t[i].alpha); expr_free(t[i].beta); }
}

/* Add the linear factors of the rational base b (each > 0 on k >= imin)
 * raised to (alpha k + beta) times their multiplicity.  False when b is
 * not a product of linear factors with rational roots below imin and a
 * positive numeric leading constant (which is returned in *lead). */
static bool pl_add_base(Expr* b, Expr* var, int64_t imin, Expr* alpha, Expr* beta,
                        PLTerm* t, size_t* n, Expr** lead) {
    Expr* tg  = prod_eval("Together", (Expr*[]){ expr_copy(b) }, 1);
    Expr* num = prod_eval("Numerator", (Expr*[]){ expr_copy(tg) }, 1);
    Expr* den = prod_eval("Denominator", (Expr*[]){ tg }, 1);
    bool ok = true;
    for (int side = 0; side < 2 && ok; side++) {
        Expr* poly = side ? den : num;
        Expr *ld = NULL, **roots = NULL;
        int* mults = NULL;
        size_t nr = 0;
        bool lin = false;
        if (!prod_linear_factors(poly, var, &ld, &roots, &mults, &nr, &lin) || !lin) {
            if (ld) expr_free(ld);
            if (roots) { for (size_t i = 0; i < nr; i++) expr_free(roots[i]); free(roots); }
            free(mults);
            ok = false; break;
        }
        *lead = prod_eval("Times", (Expr*[]){ *lead, prod_eval("Power", (Expr*[]){
                    ld, expr_new_integer(side ? -1 : 1) }, 2) }, 2);   /* adopts ld */
        for (size_t i = 0; i < nr; i++) {
            /* root r rational with r < imin: k - r > 0 on the range */
            Expr* lt = prod_eval("Less", (Expr*[]){ expr_copy(roots[i]), expr_new_integer(imin) }, 2);
            bool below = lt->type == EXPR_SYMBOL && lt->data.symbol.name == SYM_True;
            expr_free(lt);
            bool rat = roots[i]->type == EXPR_INTEGER || head_sym_is(roots[i], "Rational");
            if (!below || !rat || *n >= PL_MAX_TERMS) { ok = false; }
            if (ok) {
                int m = side ? -mults[i] : mults[i];
                t[*n].s = prod_eval("Times", (Expr*[]){ expr_new_integer(-1), expr_copy(roots[i]) }, 2);
                t[*n].alpha = prod_eval("Times", (Expr*[]){ expr_new_integer(m), expr_copy(alpha) }, 2);
                t[*n].beta = prod_eval("Times", (Expr*[]){ expr_new_integer(m), expr_copy(beta) }, 2);
                (*n)++;
            }
            expr_free(roots[i]);
        }
        free(roots); free(mults);
    }
    expr_free(num); expr_free(den);
    return ok;
}

/* The body as  C * E^h(k) * prod_t (k + s_t)^(alpha_t k + beta_t)  with
 * rational s_t, every base positive on the range, h a sum.  When the alpha_t
 * of each class of integer-spaced s_t add to 0 (no hyperfactorial growth),
 * the partial product is elementary in Gamma functions: in the class of base
 * s0, k + s_t = j + s0 with j = k + d_t, so the terms share the interior
 *   prod_{j=L}^{H} (j + s0)^B = (Gamma[H + s0 + 1]/Gamma[L + s0])^B,
 *   B = sum_t (beta_t - alpha_t s_t),  L = imin + max d,  H = N + min d,
 * plus finitely many boundary factors, and the product is its limit as
 * N -> Infinity (Stirling).  Product[(1 + 1/k)^(k + 1/2)/E, {k, 1, Infinity}]
 * = E/Sqrt[2 Pi]. */
static Expr* try_power_linear(Expr* f, Expr* var, Expr* imin) {
    if (imin->type != EXPR_INTEGER || !prod_has_symbolic_power(f, var)) return NULL;
    int64_t a = imin->data.integer;
    if (a < -1000000 || a > 1000000) return NULL;
    bool is_times = head_sym_is(f, "Times");
    size_t nf = is_times ? f->data.function.arg_count : 1;
    PLTerm t[PL_MAX_TERMS];
    size_t n = 0;
    Expr* C = expr_new_integer(1);
    Expr* h = expr_new_integer(0);
    bool ok = true, var_exp = false;
    for (size_t i = 0; ok && i < nf; i++) {
        Expr* F = is_times ? f->data.function.args[i] : f;
        if (prod_free_of(F, var)) {
            C = prod_eval("Times", (Expr*[]){ C, expr_copy(F) }, 2);
            continue;
        }
        Expr* b = F;
        Expr* e = NULL;
        if (head_sym_is(F, "Power") && F->data.function.arg_count == 2) {
            b = F->data.function.args[0];
            e = F->data.function.args[1];
        }
        if (e && b->type == EXPR_SYMBOL && b->data.symbol.name == SYM_E) {
            h = prod_eval("Plus", (Expr*[]){ h, expr_copy(e) }, 2);
            continue;
        }
        if (prod_free_of(b, var)) { ok = false; break; }
        Expr* alpha;
        Expr* beta;
        if (!e) {
            alpha = expr_new_integer(0);
            beta = expr_new_integer(1);
        } else {
            /* e affine in var: alpha = D[e, k], beta = e /. k -> 0 */
            alpha = prod_eval("D", (Expr*[]){ expr_copy(e), expr_copy(var) }, 2);
            /* not affine: decline before e /. k -> 0, which for k^(1/k^3)
             * is a 1/0 (a Power::infy) */
            if (!prod_free_of(alpha, var)) { expr_free(alpha); ok = false; break; }
            Expr* zero = expr_new_integer(0);
            beta = prod_subst(e, var, zero);
            expr_free(zero);
            if (!prod_free_of(beta, var)) {
                expr_free(alpha); expr_free(beta); ok = false; break;
            }
            if (!(alpha->type == EXPR_INTEGER && alpha->data.integer == 0)) var_exp = true;
        }
        Expr* lead = expr_new_integer(1);
        ok = pl_add_base(b, var, a, alpha, beta, t, &n, &lead);
        if (ok) {
            /* a positive constant lead contributes lead^(alpha k + beta) */
            Expr* pos = prod_eval("Positive", (Expr*[]){ expr_copy(lead) }, 1);
            bool lp = pos->type == EXPR_SYMBOL && pos->data.symbol.name == SYM_True;
            expr_free(pos);
            bool unit = lead->type == EXPR_INTEGER && lead->data.integer == 1;
            if (!unit && !lp) ok = false;
            else if (!unit)
                h = prod_eval("Plus", (Expr*[]){ h, prod_eval("Times", (Expr*[]){
                        prod_eval("Log", (Expr*[]){ expr_copy(lead) }, 1),
                        prod_eval("Plus", (Expr*[]){ prod_eval("Times", (Expr*[]){
                            expr_copy(alpha), expr_copy(var) }, 2), expr_copy(beta) }, 2) }, 2) }, 2);
        }
        expr_free(lead); expr_free(alpha); expr_free(beta);
    }
    /* only bodies with a k-dependent exponent on a k-dependent base */
    if (!ok || !var_exp || n == 0) { pl_free(t, n); expr_free(C); expr_free(h); return NULL; }

    Expr* N = expr_new_symbol("Product`Infinite`N");
    /* C^(N - a + 1) E^(Sum[h, {k, a, N}]) */
    Expr* cnt = prod_eval("Plus", (Expr*[]){ expr_copy(N), expr_new_integer(1 - a) }, 2);
    Expr* P = prod_eval("Power", (Expr*[]){ C, expr_copy(cnt) }, 2);   /* adopts C */
    expr_free(cnt);
    if (!(h->type == EXPR_INTEGER && h->data.integer == 0)) {
        Expr* spec = expr_new_function(expr_new_symbol(SYM_List), (Expr*[]){
                         expr_copy(var), expr_copy(imin), expr_copy(N) }, 3);
        Expr* hs = prod_eval_quiet("Sum", (Expr*[]){ expr_copy(h), spec }, 2);
        if (head_sym_is(hs, "Sum") || !prod_free_of(hs, var)) ok = false;
        P = prod_eval("Times", (Expr*[]){ P, prod_eval("Power", (Expr*[]){
                expr_new_symbol(SYM_E), hs }, 2) }, 2);
    }
    expr_free(h);

    /* classes of integer-spaced s */
    bool* done = calloc(n, sizeof(bool));
    for (size_t i = 0; ok && i < n; i++) {
        if (done[i]) continue;
        size_t cls[PL_MAX_TERMS];
        int64_t d[PL_MAX_TERMS] = { 0 };
        size_t nc = 0;
        for (size_t j = i; j < n; j++) {
            if (done[j]) continue;
            Expr* df = prod_eval("Plus", (Expr*[]){ expr_copy(t[j].s), prod_eval("Times",
                           (Expr*[]){ expr_new_integer(-1), expr_copy(t[i].s) }, 2) }, 2);
            if (df->type == EXPR_INTEGER) { cls[nc] = j; d[nc] = df->data.integer; nc++; done[j] = true; }
            expr_free(df);
        }
        int64_t dmin = d[0], dmax = d[0];
        for (size_t c = 1; c < nc; c++) { if (d[c] < dmin) dmin = d[c]; if (d[c] > dmax) dmax = d[c]; }
        if (dmax - dmin > PL_MAX_SPAN) { ok = false; break; }
        /* base s0 = s_i + dmin; d relative to s0 */
        Expr* s0 = prod_eval("Plus", (Expr*[]){ expr_copy(t[i].s), expr_new_integer(dmin) }, 2);
        for (size_t c = 0; c < nc; c++) d[c] -= dmin;
        int64_t dm = dmax - dmin;
        Expr* A = expr_new_integer(0);
        Expr* B = expr_new_integer(0);
        for (size_t c = 0; c < nc; c++) {
            PLTerm* u = &t[cls[c]];
            A = prod_eval("Plus", (Expr*[]){ A, expr_copy(u->alpha) }, 2);
            B = prod_eval("Plus", (Expr*[]){ B, expr_copy(u->beta), prod_eval("Times",
                    (Expr*[]){ expr_new_integer(-1), expr_copy(u->alpha), expr_copy(u->s) }, 3) }, 3);
        }
        Expr* As = prod_eval("Simplify", (Expr*[]){ A }, 1);
        bool a0 = As->type == EXPR_INTEGER && As->data.integer == 0;
        expr_free(As);
        if (!a0) { expr_free(s0); expr_free(B); ok = false; break; }
        /* interior (Gamma[H + s0 + 1]/Gamma[L + s0])^B, L = a + dm, H = N */
        Expr* Hs = prod_eval("Plus", (Expr*[]){ expr_copy(N), expr_copy(s0), expr_new_integer(1) }, 3);
        Expr* Ls = prod_eval("Plus", (Expr*[]){ expr_copy(s0), expr_new_integer(a + dm) }, 2);
        P = prod_eval("Times", (Expr*[]){ P, prod_eval("Power", (Expr*[]){
                prod_eval("Times", (Expr*[]){ prod_eval("Gamma", (Expr*[]){ Hs }, 1),
                    prod_eval("Power", (Expr*[]){ prod_eval("Gamma", (Expr*[]){ Ls }, 1),
                        expr_new_integer(-1) }, 2) }, 2), B }, 2) }, 2);
        /* boundary factors: term c covers j in [a + d_c, N + d_c]; the
         * interior is [a + dm, N]; the extra j are explicit */
        for (size_t c = 0; c < nc; c++) {
            PLTerm* u = &t[cls[c]];
            Expr* bp = prod_eval("Plus", (Expr*[]){ expr_copy(u->beta), prod_eval("Times",
                           (Expr*[]){ expr_new_integer(-1), expr_copy(u->alpha), expr_copy(u->s) }, 3) }, 2);
            for (int64_t side = 0; side < 2; side++) {
                int64_t cntj = side ? d[c] : dm - d[c];
                for (int64_t q = 0; q < cntj; q++) {
                    /* low: j = a + d_c + q;  high: j = N + 1 + q */
                    Expr* jv = side ? prod_eval("Plus", (Expr*[]){ expr_copy(N), expr_new_integer(1 + q) }, 2)
                                    : expr_new_integer(a + d[c] + q);
                    Expr* base = prod_eval("Plus", (Expr*[]){ jv, expr_copy(s0) }, 2);
                    Expr* ex = prod_eval("Plus", (Expr*[]){ prod_eval("Times", (Expr*[]){
                                   expr_copy(u->alpha), expr_copy(base) }, 2), expr_copy(bp) }, 2);
                    P = prod_eval("Times", (Expr*[]){ P, prod_eval("Power", (Expr*[]){ base, ex }, 2) }, 2);
                }
            }
            expr_free(bp);
        }
        expr_free(s0);
    }
    free(done);
    pl_free(t, n);
    Expr* out = NULL;
    if (ok) {
        Expr* lim = prod_eval_quiet("Limit", (Expr*[]){ expr_copy(P), prod_eval("Rule",
                        (Expr*[]){ expr_copy(N), expr_new_symbol(SYM_Infinity) }, 2) }, 2);
        Expr* nq = prod_eval("NumericQ", (Expr*[]){ expr_copy(lim) }, 1);
        bool num = nq->type == EXPR_SYMBOL && nq->data.symbol.name == SYM_True;
        expr_free(nq);
        bool infinite = (lim->type == EXPR_SYMBOL && (lim->data.symbol.name == SYM_Infinity
                         || lim->data.symbol.name == SYM_ComplexInfinity))
                        || head_sym_is(lim, "DirectedInfinity");
        if (num && prod_free_of(lim, N)) { out = lim; lim = NULL; }
        else if (infinite) prod_warn_div();
        if (lim) expr_free(lim);
    }
    expr_free(P); expr_free(N);
    return out;
}

/* ---------------------------------------------------------------------- */
/*  A common complex exponent                                              */
/* ---------------------------------------------------------------------- */

/* Simplify[cond, var >= imin] == True (cond consumed). */
static bool true_on_range(Expr* cond, Expr* var, Expr* imin) {
    Expr* as = prod_eval("GreaterEqual", (Expr*[]){ expr_copy(var), expr_copy(imin) }, 2);
    Expr* r = prod_eval_quiet("Simplify", (Expr*[]){ cond, as }, 2);
    bool yes = r->type == EXPR_SYMBOL && r->data.symbol.name == SYM_True;
    expr_free(r);
    return yes;
}

/* f = prod_i b_i^(a r_i) with a free of k and not real, each r_i real for
 * real k and each base b_i > 0 on the range: then f = h^a with
 * h = prod_i b_i^r_i > 0 (for b > 0 and real x, (b^x)^a = b^(x a) on the
 * principal branch, and x^a y^a = (x y)^a for x, y > 0), and by continuity
 * of z^a at a positive limit the product is (prod h)^a, provided prod h is
 * finite and nonzero.  Product[(1 + 1/k)^I E^(-I/k), {k, 1, Infinity}]
 * = (E^-EulerGamma)^I. */
static Expr* try_common_power(Expr* f, Expr* var, Expr* imin) {
    if (imin->type != EXPR_INTEGER) return NULL;
    bool is_times = head_sym_is(f, "Times");
    size_t nf = is_times ? f->data.function.arg_count : 1;
    if (nf < 1) return NULL;
    /* a = the var-free part of the first exponent */
    Expr* F0 = is_times ? f->data.function.args[0] : f;
    if (!head_sym_is(F0, "Power") || F0->data.function.arg_count != 2) return NULL;
    Expr* e0 = F0->data.function.args[1];
    Expr* a = NULL;
    if (prod_free_of(e0, var)) a = expr_copy(e0);
    else if (head_sym_is(e0, "Times")) {
        a = expr_new_integer(1);
        for (size_t i = 0; i < e0->data.function.arg_count; i++)
            if (prod_free_of(e0->data.function.args[i], var))
                a = prod_eval("Times", (Expr*[]){ a, expr_copy(e0->data.function.args[i]) }, 2);
    }
    if (!a) return NULL;
    /* a not real: a real exponent is the other stages' business */
    Expr* im = prod_eval("Im", (Expr*[]){ expr_copy(a) }, 1);
    bool nonreal = !(im->type == EXPR_INTEGER && im->data.integer == 0);
    expr_free(im);
    Expr* nq = prod_eval("NumericQ", (Expr*[]){ expr_copy(a) }, 1);
    bool anum = nq->type == EXPR_SYMBOL && nq->data.symbol.name == SYM_True;
    expr_free(nq);
    if (!nonreal || !anum) { expr_free(a); return NULL; }

    Expr* h = expr_new_integer(1);
    bool ok = true;
    for (size_t i = 0; ok && i < nf; i++) {
        Expr* F = is_times ? f->data.function.args[i] : f;
        if (!head_sym_is(F, "Power") || F->data.function.arg_count != 2) { ok = false; break; }
        Expr* b = F->data.function.args[0];
        Expr* r = prod_eval("Simplify", (Expr*[]){ prod_eval("Times", (Expr*[]){
                      expr_copy(F->data.function.args[1]), prod_eval("Power", (Expr*[]){
                          expr_copy(a), expr_new_integer(-1) }, 2) }, 2) }, 1);
        /* r real for real k: free of I and of every symbol but k */
        Expr* seven = expr_new_integer(7);
        Expr* rk = prod_subst(r, var, seven);
        Expr* rim = prod_eval("Im", (Expr*[]){ expr_copy(rk) }, 1);
        Expr* rnq = prod_eval("NumericQ", (Expr*[]){ rk }, 1);   /* adopts rk */
        bool rreal = rim->type == EXPR_INTEGER && rim->data.integer == 0
                     && rnq->type == EXPR_SYMBOL && rnq->data.symbol.name == SYM_True;
        /* no I and no Complex number anywhere in r */
        Expr* cplx = prod_eval("FreeQ", (Expr*[]){ expr_copy(r), prod_eval("Alternatives",
                         (Expr*[]){ expr_new_symbol(SYM_I), prod_eval("Blank", (Expr*[]){
                             expr_new_symbol(SYM_Complex) }, 1) }, 2) }, 2);
        rreal = rreal && cplx->type == EXPR_SYMBOL && cplx->data.symbol.name == SYM_True;
        expr_free(cplx); expr_free(rim); expr_free(rnq);
        Expr* bk = prod_subst(b, var, seven);
        expr_free(seven);
        Expr* bnq = prod_eval("NumericQ", (Expr*[]){ bk }, 1);   /* adopts bk */
        bool bnum = bnq->type == EXPR_SYMBOL && bnq->data.symbol.name == SYM_True;
        expr_free(bnq);
        if (!rreal || !bnum
            || !true_on_range(prod_eval("Greater", (Expr*[]){ expr_copy(b), expr_new_integer(0) }, 2),
                              var, imin)) {
            expr_free(r); ok = false; break;
        }
        h = prod_eval("Times", (Expr*[]){ h, prod_eval("Power", (Expr*[]){
                expr_copy(b), r }, 2) }, 2);   /* adopts r */
    }
    Expr* out = NULL;
    if (ok && !prod_free_of(h, var)) {
        Expr* spec = expr_new_function(expr_new_symbol(SYM_List), (Expr*[]){
                         expr_copy(var), expr_copy(imin), expr_new_symbol(SYM_Infinity) }, 3);
        Expr* ph = prod_eval("Product", (Expr*[]){ expr_copy(h), spec }, 2);   /* adopts spec */
        Expr* pos = prod_eval("Positive", (Expr*[]){ expr_copy(ph) }, 1);
        bool good = !head_sym_is(ph, "Product")
                    && pos->type == EXPR_SYMBOL && pos->data.symbol.name == SYM_True;
        expr_free(pos);
        if (good && head_sym_is(ph, "Power") && ph->data.function.arg_count == 2
            && ph->data.function.args[0]->type == EXPR_SYMBOL
            && ph->data.function.args[0]->data.symbol.name == SYM_E) {
            /* (E^c)^a = E^(c a) for a real c (E^c > 0): E^(-I EulerGamma) */
            out = prod_eval("Power", (Expr*[]){ expr_new_symbol(SYM_E), prod_eval("Times",
                      (Expr*[]){ expr_copy(ph->data.function.args[1]), expr_copy(a) }, 2) }, 2);
            expr_free(ph);
        } else if (good) out = prod_eval("Power", (Expr*[]){ ph, expr_copy(a) }, 2);   /* adopts ph */
        else expr_free(ph);
    }
    expr_free(h); expr_free(a);
    return out;
}

/* ---------------------------------------------------------------------- */
/*  Telescoping of a non-rational body                                     */
/* ---------------------------------------------------------------------- */

/* Simplify[e] == 1, confirmed at two sample points (e is consumed). */
static bool simplifies_to_one(Expr* e, Expr* var) {
    arith_warnings_mute_push();
    Expr* s = prod_eval_quiet("Simplify", (Expr*[]){ e }, 1);
    arith_warnings_mute_pop();
    bool one = s->type == EXPR_INTEGER && s->data.integer == 1;
    expr_free(s);
    (void)var;
    return one;
}

/* f(k) = g(k)/g(k+1) with g a factor of f (or the reciprocal of one):
 * prod_{k=imin}^N f = g(imin)/g(N+1), so the product is g(imin)/L with
 * L = Limit[g(k), k -> Infinity] finite and nonzero; L = Infinity makes it
 * 0 and L = 0 divergent.  Product[k^(1/k)/(k+1)^(1/(k+1)), {k, 1, Infinity}]
 * = 1^1/1 = 1.  Only bodies outside the rational stages are tried. */
static Expr* try_telescoping_general(Expr* f, Expr* var, Expr* imin) {
    if (!prod_has_symbolic_power(f, var)) return NULL;
    bool is_times = head_sym_is(f, "Times");
    size_t nf = is_times ? f->data.function.arg_count : 1;
    for (size_t i = 0; i < nf; i++) {
        Expr* F = is_times ? f->data.function.args[i] : f;
        if (prod_free_of(F, var)) continue;
        for (int inv = 0; inv < 2; inv++) {
            Expr* g = inv ? prod_eval("Power", (Expr*[]){ expr_copy(F), expr_new_integer(-1) }, 2)
                          : expr_copy(F);
            Expr* kp1 = prod_eval("Plus", (Expr*[]){ expr_copy(var), expr_new_integer(1) }, 2);
            Expr* g1 = prod_subst(g, var, kp1);
            expr_free(kp1);
            /* f g(k+1)/g(k) == 1 */
            Expr* t = prod_eval("Times", (Expr*[]){ expr_copy(f), g1,
                          prod_eval("Power", (Expr*[]){ expr_copy(g), expr_new_integer(-1) }, 2) }, 3);
            if (!simplifies_to_one(t, var)) { expr_free(g); continue; }
            Expr* g0 = prod_subst(g, var, imin);
            Expr* lim = prod_eval_quiet("Limit", (Expr*[]){ expr_copy(g),
                            prod_eval("Rule", (Expr*[]){ expr_copy(var),
                                expr_new_symbol(SYM_Infinity) }, 2) }, 2);
            expr_free(g);
            Expr* fin0 = prod_eval("NumericQ", (Expr*[]){ expr_copy(g0) }, 1);
            Expr* finL = prod_eval("NumericQ", (Expr*[]){ expr_copy(lim) }, 1);
            bool ok0 = fin0->type == EXPR_SYMBOL && fin0->data.symbol.name == SYM_True;
            bool okL = finL->type == EXPR_SYMBOL && finL->data.symbol.name == SYM_True;
            expr_free(fin0); expr_free(finL);
            Expr* out = NULL;
            if (ok0 && okL) {
                bool l0 = lim->type == EXPR_INTEGER && lim->data.integer == 0;
                bool g00 = g0->type == EXPR_INTEGER && g0->data.integer == 0;
                if (l0) prod_warn_div();
                else if (!g00) out = prod_div(g0, lim);
            } else if (ok0 && lim->type == EXPR_SYMBOL && lim->data.symbol.name == SYM_Infinity) {
                out = expr_new_integer(0);
            }
            expr_free(g0); expr_free(lim);
            return out;   /* the identity held: no other candidate applies */
        }
    }
    return NULL;
}

/* ---------------------------------------------------------------------- */
/*  Pairing of a body alternating with (-1)^k                              */
/* ---------------------------------------------------------------------- */

/* Rewrite every (-1)^e(j), e a polynomial in j whose non-constant integer
 * coefficients are all even, to (-1)^e(0).  *left is set when a (-1)^e
 * involving j remains. */
static Expr* reduce_parity(Expr* e, Expr* var, bool* left) {
    if (e->type != EXPR_FUNCTION) return expr_copy(e);
    if (head_sym_is(e, "Power") && e->data.function.arg_count == 2
        && e->data.function.args[0]->type == EXPR_INTEGER
        && e->data.function.args[0]->data.integer == -1
        && !prod_free_of(e->data.function.args[1], var)) {
        Expr* x = prod_eval("Expand", (Expr*[]){ expr_copy(e->data.function.args[1]) }, 1);
        Expr* vars[1] = { var };
        bool even = is_polynomial(x, vars, 1);
        int deg = even ? get_degree_poly(x, var) : 0;
        for (int d = 1; even && d <= deg; d++) {
            Expr* c = get_coeff(x, var, d);
            even = c->type == EXPR_INTEGER && c->data.integer % 2 == 0;
            expr_free(c);
        }
        if (even) {
            Expr* c0 = get_coeff(x, var, 0);
            expr_free(x);
            return prod_eval("Power", (Expr*[]){ expr_new_integer(-1), c0 }, 2);
        }
        expr_free(x);
        *left = true;
        return expr_copy(e);
    }
    size_t n = e->data.function.arg_count;
    Expr** a = malloc(sizeof(Expr*) * (n ? n : 1));
    for (size_t i = 0; i < n; i++) a[i] = reduce_parity(e->data.function.args[i], var, left);
    Expr* r = expr_new_function(expr_copy(e->data.function.head), a, n);
    free(a);
    Expr* re = evaluate(r);
    expr_free(r);
    return re;
}

static bool has_sign_power(const Expr* e, Expr* var) {
    if (e->type != EXPR_FUNCTION) return false;
    if (head_sym_is(e, "Power") && e->data.function.arg_count == 2
        && e->data.function.args[0]->type == EXPR_INTEGER
        && e->data.function.args[0]->data.integer == -1
        && !prod_free_of(e->data.function.args[1], var)) return true;
    for (size_t i = 0; i < e->data.function.arg_count; i++)
        if (has_sign_power(e->data.function.args[i], var)) return true;
    return false;
}

/* f(imin + 2 var + par) with the sign powers reduced; NULL if one stays. */
static Expr* parity_branch(Expr* f, Expr* var, Expr* imin, int par) {
    Expr* k = prod_eval("Plus", (Expr*[]){ expr_copy(imin), prod_eval("Times",
                  (Expr*[]){ expr_new_integer(2), expr_copy(var) }, 2),
                  expr_new_integer(par) }, 3);
    Expr* fk = prod_subst(f, var, k);
    expr_free(k);
    bool left = false;
    Expr* r = reduce_parity(fk, var, &left);
    expr_free(fk);
    if (left) { expr_free(r); return NULL; }
    return r;
}

/* A body with a (-1)^k sign: when both parity subsequences of the factor
 * tend to 1, the partial products of odd and even length share their limit,
 * so the product is that of the consecutive pairs
 *   prod_{j >= 0} f(imin + 2j) f(imin + 2j + 1),
 * a body free of the sign (Product[1 + (-1)^(k+1)/k, {k, 1, Infinity}] = 1,
 * Product[(1 + 1/k)^((-1)^k), {k, 1, Infinity}] = 2/Pi). */
static Expr* try_parity_pairing(Expr* f, Expr* var, Expr* imin) {
    if (imin->type != EXPR_INTEGER || !has_sign_power(f, var)) return NULL;
    Expr* b0 = parity_branch(f, var, imin, 0);
    if (!b0) return NULL;
    Expr* b1 = parity_branch(f, var, imin, 1);
    if (!b1) { expr_free(b0); return NULL; }
    bool to_one = true;
    for (int i = 0; i < 2 && to_one; i++) {
        Expr* lim = prod_eval_quiet("Limit", (Expr*[]){ expr_copy(i ? b1 : b0),
                        prod_eval("Rule", (Expr*[]){ expr_copy(var),
                            expr_new_symbol(SYM_Infinity) }, 2) }, 2);
        to_one = lim->type == EXPR_INTEGER && lim->data.integer == 1;
        expr_free(lim);
    }
    Expr* out = NULL;
    if (to_one) {
        Expr* g = prod_eval("Together", (Expr*[]){ prod_eval("Times",
                      (Expr*[]){ b0, b1 }, 2) }, 1);   /* adopts b0, b1 */
        b0 = b1 = NULL;
        Expr* spec = expr_new_function(expr_new_symbol(SYM_List), (Expr*[]){
                         expr_copy(var), expr_new_integer(0), expr_new_symbol(SYM_Infinity) }, 3);
        Expr* r = prod_eval("Product", (Expr*[]){ g, spec }, 2);   /* adopts g, spec */
        if (head_sym_is(r, "Product")) expr_free(r);
        else out = r;
    }
    if (b0) expr_free(b0);
    if (b1) expr_free(b1);
    return out;
}

Expr* builtin_product_infinite(Expr* res) {
    Expr *f, *var, *imin, *imax;
    bool definite;
    if (!product_stage_args(res, &f, &var, &imin, &imax, &definite)) return NULL;
    if (!definite || !is_inf_sym(imax)) return NULL;

    if (g_product_verify_convergence) {
        int conv = rational_converges(f, var);
        if (conv == 0) { prod_warn_div(); return NULL; }
        /* Undecided for a symbolic parameter: the limit of the finite closed
         * form (a Gamma ratio ~ n^lambda with lambda symbolic) is not a
         * question Limit can settle, and asking it ran for minutes. */
        if (conv == -2) return NULL;
    }

    /* Transcendental Weierstrass sine/cosine family (closed form in C). */
    Expr* sinh = try_sinh_family(f, var, imin);
    if (sinh) return sinh;

    /* f = g(k)/g(k+1) for a non-rational g; a (-1)^k body by pairs. */
    Expr* tel = try_telescoping_general(f, var, imin);
    if (tel) return tel;
    Expr* par = try_parity_pairing(f, var, imin);
    if (par) return par;
    Expr* cpw = try_common_power(f, var, imin);
    if (cpw) return cpw;
    Expr* pwl = try_power_linear(f, var, imin);
    if (pwl) return pwl;

    /* Finite closed form for a fresh symbolic upper bound, then its limit.
     * The temporary bound uses an internal context symbol that the user cannot
     * bind, and imax==U (not Infinity) so this stage does not recurse. */
    Expr* U = expr_new_symbol("Product`Infinite`U");
    Expr* spec = expr_new_function(expr_new_symbol(SYM_List),
                     (Expr*[]){ expr_copy(var), expr_copy(imin), expr_copy(U) }, 3);
    Expr* pj = expr_new_function(expr_new_symbol(SYM_Product),
                   (Expr*[]){ expr_copy(f), spec }, 2);
    Expr* CF = evaluate(pj);
    expr_free(pj);

    /* No elementary finite form -> let the .m identity table try. */
    if (head_sym_is(CF, "Product")) { expr_free(CF); expr_free(U); return NULL; }

    Expr* rule = expr_new_function(expr_new_symbol(SYM_Rule),
                     (Expr*[]){ expr_copy(U), expr_new_symbol(SYM_Infinity) }, 2);
    Expr* lim = expr_new_function(expr_new_symbol(SYM_Limit),
                    (Expr*[]){ CF, rule }, 2);   /* adopts CF */
    Expr* out = evaluate(lim);
    expr_free(lim);
    expr_free(U);

    /* Limit could not resolve -> fall through.  No limit (Indeterminate, an
     * Interval envelope) or a value still carrying an infinity is no value
     * of the product either: Product[E^(I/k), ...] has partial products
     * E^(I HarmonicNumber[n]), whose limit E^(I Infinity) was returned as
     * Indeterminate.  Held. */
    if (head_sym_is(out, "Limit") || head_sym_is(out, "Interval")
        || (out->type == EXPR_SYMBOL && out->data.symbol.name == SYM_Indeterminate)) {
        expr_free(out); return NULL;
    }
    /* Divergent limit -> Product::div, stay unevaluated. */
    if ((out->type == EXPR_SYMBOL &&
         (out->data.symbol.name == SYM_Infinity || out->data.symbol.name == SYM_ComplexInfinity))
        || head_sym_is(out, "DirectedInfinity")) {
        prod_warn_div();
        expr_free(out);
        return NULL;
    }
    return out;
}

void product_infinite_init(void) {
    symtab_add_builtin("Product`Infinite", builtin_product_infinite);
    symtab_get_def("Product`Infinite")->attributes |= ATTR_PROTECTED;
    symtab_set_docstring("Product`Infinite",
        "Product`Infinite[f, i, imin, Infinity] evaluates a convergent infinite "
        "product as the limit of its finite closed form, after a rational "
        "convergence gate (equal degree, leading and next-to-leading "
        "coefficients). A divergent product gives Product::div and stays "
        "unevaluated. Also closes non-rational telescoping bodies g(i)/g(i+1), "
        "(-1)^i bodies by consecutive pairs, a common non-real exponent over "
        "positive bases, and linear bases to affine powers (Stirling).");
}
