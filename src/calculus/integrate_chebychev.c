/* integrate_chebychev.c
 *
 * Integration of Chebychev binomial differentials  x^p (a x^r + b)^q  (p, q, r
 * rational, a, b free of x).  See integrate_chebychev.h for the high-level
 * description and Chebychev's theorem.
 *
 * ---------------------------------------------------------------------
 * Algorithm
 * ---------------------------------------------------------------------
 * 1. Recognition (single structural scan, no expansion): split f into the
 *    constant prefactor C (factors free of x), the pure power x^p, and the
 *    binomial power (a x^r + b)^q.  Extract p, q, r as reduced rationals and
 *    a, b as expressions free of x.  A base that is not literally a x^r + b
 *    but expands to x^s (a x^r + b) -- a monomial shared by both terms, or a
 *    product of constants, x^s and a binomial -- is normalised: p += s q and
 *    the locally constant factor W = base^q / (x^(s q) (a x^r + b)^q) joins C
 *    (parse_binom_general).  Reject anything else (trinomial base, two
 *    binomials, x inside a transcendental, non-rational exponents, ...).
 *
 * 2. Type selection (Chebychev):
 *      q in Z, N = LCM(den p, den r) >= 2   -> Type I   : x = u^N
 *      else (s = den q >= 2):
 *        (p+1)/r in Z                       -> Type II  : u^s = a x^r + b
 *        q + (p+1)/r in Z                   -> Type III : u = x^r, t^s=(a u+b)/u
 *        else  non-elementary               -> NULL (cascade falls through)
 *
 * 3. Build the rationalised integrand g in the new variable (closed forms
 *    derived in the per-type comments below), confirm it is a rational function
 *    of that variable (Numerator/Denominator are polynomials), and recurse
 *    Integrate[g, newvar].
 *
 * 4. Back-substitute.  Types I and II introduce a single principal radical and
 *    the substitution is an exact bijection on the principal-branch domain, so
 *    the antiderivative is correct by construction (mirrors LinearRadicals /
 *    LinearRatioRadicals -- no differentiate-back verification, which is
 *    branch-fragile and prohibitively expensive with symbolic a, b).  Type III
 *    is branch-sensitive: the forward substitution uses the *combined* radical
 *    t = ((a x^r + b)/x^r)^(1/s) but the antiderivative must use the *split*
 *    radical  t -> (a x^r + b)^(1/s) / x^(r/s)  so every radical in the result
 *    is the principal root of a sub-expression that appears in the original
 *    integrand.  (This is the generalisation of Sqrt[u-1]/Sqrt[u], not
 *    Sqrt[(u-1)/u], from the worked example.)  Finally multiply C back in.
 *
 * Memory: builtins take ownership of `res`; helpers below own every Expr they
 * construct and free intermediates explicitly.  `eval_take`/`replace_one`
 * consume their argument.  We never expr_free(res).  The small helper set
 * mirrors integrate_linrad.c / integrate_linratiorad.c (each integration-method
 * file keeps a private copy).
 */

#include "integrate_chebychev.h"
#include "modular.h"           /* mth_scratch_symbol */

#include "expr.h"
#include "eval.h"
#include "symtab.h"
#include "attr.h"
#include "common.h"
#include "internal.h"
#include "sym_intern.h"
#include "sym_names.h"
#include "arithmetic.h"
#include "poly.h"
#include "core.h"   /* tc_register_unwind_counter */

#include <stdbool.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

/* ---------------------------------------------------------------------- */
/* Small builders / evaluation helpers (mirrors integrate_linrad.c)       */
/* ---------------------------------------------------------------------- */

static Expr* mk_int(int64_t v) { return expr_new_integer(v); }

static Expr* mk_fn1(const char* name, Expr* a) {
    Expr* args[1] = { a };
    return expr_new_function(expr_new_symbol(name), args, 1);
}

static Expr* mk_fn2(const char* name, Expr* a, Expr* b) {
    Expr* args[2] = { a, b };
    return expr_new_function(expr_new_symbol(name), args, 2);
}

static Expr* mk_fn3(const char* name, Expr* a, Expr* b, Expr* c) {
    Expr* args[3] = { a, b, c };
    return expr_new_function(expr_new_symbol(name), args, 3);
}

/* Power[base, rn/rd], with the exponent reduced/normalised by make_rational
 * (returns an Integer when rd | rn).  Consumes base. */
static Expr* mk_pow_rat(Expr* base, int64_t rn, int64_t rd) {
    return mk_fn2("Power", base, make_rational(rn, rd));
}

/* Power[base, n] for an integer exponent.  Consumes base. */
static Expr* mk_pow_int(Expr* base, int64_t n) {
    return mk_fn2("Power", base, mk_int(n));
}

/* Evaluate `call` to a fixed point, freeing `call`. */
static Expr* eval_take(Expr* call) {
    Expr* r = evaluate(call);
    expr_free(call);
    return r;
}

/* True if `f` contains no subexpression structurally equal to `x`. */
static bool expr_free_of(const Expr* f, const Expr* x) {
    if (expr_eq((Expr*)f, (Expr*)x)) return false;
    if (f->type == EXPR_FUNCTION) {
        if (!expr_free_of(f->data.function.head, x)) return false;
        for (size_t i = 0; i < f->data.function.arg_count; i++) {
            if (!expr_free_of(f->data.function.args[i], x)) return false;
        }
    }
    return true;
}

/* True if `e` contains any unevaluated Integrate[...] call. */
static bool contains_unintegrated(const Expr* e) {
    if (!e || e->type != EXPR_FUNCTION) return false;
    if (head_is(e, SYM_Integrate)) return true;
    if (contains_unintegrated(e->data.function.head)) return true;
    for (size_t i = 0; i < e->data.function.arg_count; i++) {
        if (contains_unintegrated(e->data.function.args[i])) return true;
    }
    return false;
}

/* Cancel[Together[e]], consuming `e`. */
static Expr* cancel_together(Expr* e) {
    if (!e) return NULL;
    Expr* t = eval_take(internal_together((Expr*[]){ e }, 1));
    if (!t) return NULL;
    return eval_take(internal_cancel((Expr*[]){ t }, 1));
}

/* ReplaceAll[expr, from -> to]; consumes `expr`; returns owned (evaluated). */
static Expr* replace_one(Expr* expr, const Expr* from, const Expr* to) {
    Expr* rule = mk_fn2("Rule", expr_copy((Expr*)from), expr_copy((Expr*)to));
    Expr* call = internal_replace_all((Expr*[]){ expr, rule }, 2);
    return eval_take(call);
}

/* Recurse into the full integrator: Integrate[g, u].  Returns the closed
 * antiderivative, or NULL if it does not close.  Borrows g and u. */
static Expr* integrate_in(const Expr* g, const Expr* u) {
    Expr* r = eval_take(mk_fn2("Integrate", expr_copy((Expr*)g),
                               expr_copy((Expr*)u)));
    if (!r) return NULL;
    if (contains_unintegrated(r)) { expr_free(r); return NULL; }
    return r;
}

/* True iff `e`, after Cancel[Together[.]], is a rational function of the single
 * variable `var` (Numerator and Denominator are polynomials in var).  Borrows
 * e and var. */
static bool is_rational_in(Expr* e, Expr* var) {
    Expr* num = eval_take(mk_fn1("Numerator",   expr_copy(e)));
    Expr* den = eval_take(mk_fn1("Denominator", expr_copy(e)));
    Expr* vars[1] = { var };
    bool ok = num && den &&
              is_polynomial(num, vars, 1) &&
              is_polynomial(den, vars, 1);
    if (num) expr_free(num);
    if (den) expr_free(den);
    return ok;
}

/* ---------------------------------------------------------------------- */
/* Small int64 rational arithmetic (exponent bookkeeping)                 */
/* ---------------------------------------------------------------------- */

/* Reduce n/d to lowest terms with d > 0. */
static void frac_reduce(int64_t* n, int64_t* d) {
    if (*d < 0) { *n = -*n; *d = -*d; }
    int64_t g = gcd(*n < 0 ? -*n : *n, *d);
    if (g > 1) { *n /= g; *d /= g; }
}

/* (an/ad) + (bn/bd) -> on/od (reduced). */
static void frac_add(int64_t an, int64_t ad, int64_t bn, int64_t bd,
                     int64_t* on, int64_t* od) {
    *on = an * bd + bn * ad;
    *od = ad * bd;
    frac_reduce(on, od);
}

/* ---------------------------------------------------------------------- */
/* Recursion guard + fresh-symbol counter                                 */
/* ---------------------------------------------------------------------- */

#define CH_MAX_DEPTH 8
static int ch_depth = 0;

/* ---------------------------------------------------------------------- */
/* Recognition                                                            */
/* ---------------------------------------------------------------------- */

/* Is `g` the symbol x or Power[x, rational]?  On success fills the exponent
 * en/ed (reduced, ed > 0) and returns true.  Borrows g, x. */
static bool is_x_power(Expr* g, Expr* x, int64_t* en, int64_t* ed) {
    if (expr_eq(g, x)) { *en = 1; *ed = 1; return true; }
    if (head_is(g, SYM_Power) && g->data.function.arg_count == 2 &&
        expr_eq(g->data.function.args[0], x) &&
        is_rational(g->data.function.args[1], en, ed)) {
        frac_reduce(en, ed);
        return true;
    }
    return false;
}

/* Parse a monomial T = c * x^r into (c, r).  c is any product of factors free
 * of x (returned as an owned Expr; integer 1 when none); exactly one factor
 * must be x or Power[x, rational].  Returns false (allocating nothing) when T
 * is not such a monomial.  Borrows T, x. */
static bool parse_monomial(Expr* T, Expr* x, Expr** c_out,
                           int64_t* rn, int64_t* rd) {
    int64_t en, ed;
    if (is_x_power(T, x, &en, &ed)) {
        *c_out = mk_int(1);
        *rn = en; *rd = ed;
        return true;
    }
    if (head_is(T, SYM_Times)) {
        Expr* c = mk_int(1);
        int xcount = 0;
        int64_t lrn = 0, lrd = 1;
        for (size_t i = 0; i < T->data.function.arg_count; i++) {
            Expr* h = T->data.function.args[i];
            int64_t hn, hd;
            if (is_x_power(h, x, &hn, &hd)) {
                xcount++;
                lrn = hn; lrd = hd;
            } else if (expr_free_of(h, x)) {
                c = mk_fn2("Times", c, expr_copy(h));
            } else {
                expr_free(c);
                return false;   /* x buried in a non-monomial factor */
            }
        }
        if (xcount != 1) { expr_free(c); return false; }
        *c_out = c;
        *rn = lrn; *rd = lrd;
        return true;
    }
    return false;
}

/* Parse the binomial base = a x^r + b: a 2-term Plus with exactly one term free
 * of x (= b) and the other a monomial a x^r.  Fills owned a, b and r = rn/rd.
 * Returns false (allocating nothing) otherwise.  Borrows base, x. */
static bool parse_binom(Expr* base, Expr* x, Expr** a_out, Expr** b_out,
                        int64_t* rn, int64_t* rd) {
    if (!head_is(base, SYM_Plus) || base->data.function.arg_count != 2)
        return false;
    Expr* t0 = base->data.function.args[0];
    Expr* t1 = base->data.function.args[1];
    Expr* xterm; Expr* bterm;
    if (expr_free_of(t0, x) && !expr_free_of(t1, x))      { bterm = t0; xterm = t1; }
    else if (expr_free_of(t1, x) && !expr_free_of(t0, x)) { bterm = t1; xterm = t0; }
    else return false;   /* both free (no x) or both x-dependent (trinomial-ish) */

    Expr* a = NULL;
    if (!parse_monomial(xterm, x, &a, rn, rd)) return false;
    if (*rn == 0) { expr_free(a); return false; }   /* r == 0 */

    *a_out = a;
    *b_out = expr_copy(bterm);
    return true;
}

/* True iff e is the exact Integer 0. */
static bool is_int_zero(const Expr* e) {
    return e->type == EXPR_INTEGER && e->data.integer == 0;
}

/* Cheap structural gate for parse_binom_general, so the Expand is paid only on
 * a base that can expand to a sum of monomials without multiplying out powers:
 * a Plus of terms each free of x or a monomial c x^e, or (allow_times) a Times
 * of factors each free of x, a power of x, or such a Plus.  Borrows base, x. */
static bool plausible_monomial_sum(Expr* base, Expr* x, bool allow_times) {
    if (head_is(base, SYM_Plus)) {
        for (size_t i = 0; i < base->data.function.arg_count; i++) {
            Expr* T = base->data.function.args[i];
            Expr* c = NULL; int64_t tn, td;
            if (expr_free_of(T, x)) continue;
            if (!parse_monomial(T, x, &c, &tn, &td)) return false;
            expr_free(c);
        }
        return true;
    }
    if (allow_times && head_is(base, SYM_Times)) {
        for (size_t i = 0; i < base->data.function.arg_count; i++) {
            Expr* h = base->data.function.args[i];
            int64_t en, ed;
            if (expr_free_of(h, x) || is_x_power(h, x, &en, &ed)) continue;
            if (!plausible_monomial_sum(h, x, false)) return false;
        }
        return true;
    }
    return false;
}

/* Generalised binomial base: base = x^s (a x^r + b) up to expansion, i.e.
 * Expand[base] is a sum whose terms are monomials c x^e (or free of x, e = 0)
 * carrying exactly two distinct exponents e1 < e2.  Then s = e1, r = e2 - e1,
 * b = (sum of the coefficients at e1), a = (sum at e2).  This covers the shapes
 * the strict parse_binom misses: a common monomial factor shared by both terms
 * (2 c2 x^(5/2) + 4 c3 x^3 = x^(5/2) (2 c2 + 4 c3 x^(1/2))), and a base written
 * as a product of constants, a power of x and a binomial
 * (-12 x^3 (-1 - 2 c3 x^3/c2)/c2).  Called only after parse_binom has declined,
 * and only on a Plus/Times base, so the Expand is never paid on the fast path.
 * Fills owned a, b and r = rn/rd, s = sn/sd (reduced).  Returns false
 * (allocating nothing) otherwise.  Borrows base, x. */
static bool parse_binom_general(Expr* base, Expr* x, Expr** a_out, Expr** b_out,
                                int64_t* rn, int64_t* rd,
                                int64_t* sn, int64_t* sd) {
    if (!plausible_monomial_sum(base, x, true)) return false;
    Expr* E =eval_take(internal_expand((Expr*[]){ expr_copy(base) }, 1));
    if (!E) return false;
    bool ok = false;
    Expr* acc[2] = { NULL, NULL };      /* coefficient sums at e[0], e[1] */
    int64_t en[2] = { 0, 0 }, ed[2] = { 1, 1 };
    int nclass = 0;
    if (!head_is(E, SYM_Plus)) goto out;

    for (size_t i = 0; i < E->data.function.arg_count; i++) {
        Expr* T = E->data.function.args[i];
        Expr* c = NULL; int64_t tn, td;
        if (expr_free_of(T, x)) { c = expr_copy(T); tn = 0; td = 1; }
        else if (!parse_monomial(T, x, &c, &tn, &td)) goto out;
        frac_reduce(&tn, &td);
        int k = -1;
        for (int j = 0; j < nclass; j++)
            if (en[j] == tn && ed[j] == td) { k = j; break; }
        if (k < 0) {
            if (nclass == 2) { expr_free(c); goto out; }   /* trinomial */
            k = nclass++;
            en[k] = tn; ed[k] = td;
            acc[k] = c;
        } else {
            acc[k] = mk_fn2("Plus", acc[k], c);
        }
    }
    if (nclass != 2) goto out;

    /* Order the classes so class 0 carries the lower exponent. */
    if (en[0] * ed[1] > en[1] * ed[0]) {
        Expr* t = acc[0]; acc[0] = acc[1]; acc[1] = t;
        int64_t tn = en[0], td = ed[0];
        en[0] = en[1]; ed[0] = ed[1]; en[1] = tn; ed[1] = td;
    }
    Expr* bb = eval_take(acc[0]); acc[0] = NULL;
    Expr* aa = eval_take(acc[1]); acc[1] = NULL;
    if (!aa || !bb || is_int_zero(aa) || is_int_zero(bb)) {
        if (aa) expr_free(aa);
        if (bb) expr_free(bb);
        goto out;
    }
    *sn = en[0]; *sd = ed[0];
    frac_add(en[1], ed[1], -en[0], ed[0], rn, rd);
    *a_out = aa;
    *b_out = bb;
    ok = true;

out:
    if (acc[0]) expr_free(acc[0]);
    if (acc[1]) expr_free(acc[1]);
    expr_free(E);
    return ok;
}

/* Recognise f = C * x^p * (a x^r + b)^q.  On success returns true and fills:
 *   *C  owned constant prefactor (Integer 1 when none),
 *   p = pn/pd, q = qn/qd, r = rn/rd  (reduced, denominators > 0),
 *   *a, *b owned, free of x.
 * On false nothing is allocated.  Borrows f, x. */
static bool recognise(Expr* f, Expr* x, bool general,
                      Expr** C, int64_t* pn, int64_t* pd,
                      int64_t* qn, int64_t* qd, int64_t* rn, int64_t* rd,
                      Expr** a, Expr** b) {
    /* Factor list: args of Times, or the single node f. */
    Expr** factors; size_t nfac;
    if (head_is(f, SYM_Times)) {
        factors = f->data.function.args;
        nfac    = f->data.function.arg_count;
    } else {
        factors = &f;
        nfac    = 1;
    }

    Expr* c = mk_int(1);          /* constant prefactor */
    int64_t ppn = 0, ppd = 1;     /* accumulated p */
    bool have_binom = false;
    Expr* la = NULL; Expr* lb = NULL;
    int64_t lqn = 0, lqd = 1, lrn = 0, lrd = 1;

    for (size_t i = 0; i < nfac; i++) {
        Expr* g = factors[i];

        if (expr_free_of(g, x)) {                 /* constant factor */
            c = mk_fn2("Times", c, expr_copy(g));
            continue;
        }

        int64_t en, ed;
        if (is_x_power(g, x, &en, &ed)) {         /* pure power x^p */
            int64_t nn, dd;
            frac_add(ppn, ppd, en, ed, &nn, &dd);
            ppn = nn; ppd = dd;
            continue;
        }

        if (head_is(g, SYM_Power) && g->data.function.arg_count == 2) {
            Expr* gb = g->data.function.args[0];
            Expr* ge = g->data.function.args[1];
            int64_t tqn, tqd;
            if (!expr_free_of(gb, x) && is_rational(ge, &tqn, &tqd)) {
                /* candidate binomial power */
                if (have_binom) goto fail;        /* a second binomial */
                Expr* pa = NULL; Expr* pb = NULL; int64_t prn, prd;
                lqn = tqn; lqd = tqd; frac_reduce(&lqn, &lqd);
                int64_t psn = 0, psd = 1;
                if (!parse_binom(gb, x, &pa, &pb, &prn, &prd) &&
                    !(general && parse_binom_general(gb, x, &pa, &pb, &prn, &prd,
                                         &psn, &psd)))
                    goto fail;
                la = pa; lb = pb;
                lrn = prn; lrd = prd; frac_reduce(&lrn, &lrd);
                have_binom = true;
                if (psn != 0) {
                    /* gb = x^s B with B = a x^r + b: integrate
                     * x^(p + s q) B^q instead, times the locally constant
                     * W = gb^q / (x^(s q) B^q)  (D[W, x] = 0 wherever
                     * analytic, so W F0 is an antiderivative on every
                     * interval).  W = 1 identically only when q is an
                     * integer.  Otherwise W is kept even where it is 1 on
                     * the real line (x > 0): for x < 0 it can be -1
                     * (Sqrt[x^3 B] vs x^(3/2) Sqrt[B]), and off the real
                     * line a phase, so dropping it would leave an
                     * antiderivative that is right only on part of the
                     * domain.  The B^q in W cancels structurally against
                     * the B^(q+k) of the back-substituted F0, so the
                     * result is typically gb^q times a rational function
                     * of x^(1/N). */
                    int64_t sqn = psn * lqn, sqd = psd * lqd, nn, dd;
                    frac_reduce(&sqn, &sqd);
                    frac_add(ppn, ppd, sqn, sqd, &nn, &dd);
                    ppn = nn; ppd = dd;
                    if (lqd != 1) {
                        Expr* B = mk_fn2("Plus",
                            mk_fn2("Times", expr_copy(la),
                                   mk_pow_rat(expr_copy(x), lrn, lrd)),
                            expr_copy(lb));
                        Expr* W = mk_fn3("Times",
                            expr_copy(g),
                            mk_pow_rat(expr_copy(x), -sqn, sqd),
                            mk_pow_rat(B, -lqn, lqd));
                        c = mk_fn2("Times", c, W);
                    }
                }
                continue;
            }
            goto fail;   /* x-dependent power that is not a binomial */
        }

        goto fail;       /* any other x-dependent factor */
    }

    if (!have_binom) goto fail;

    *C = c;
    *pn = ppn; *pd = ppd;
    *qn = lqn; *qd = lqd;
    *rn = lrn; *rd = lrd;
    *a = la; *b = lb;
    return true;

fail:
    expr_free(c);
    if (la) expr_free(la);
    if (lb) expr_free(lb);
    return false;
}

/* ---------------------------------------------------------------------- */
/* Core driver                                                            */
/* ---------------------------------------------------------------------- */

static Expr* ch_core(Expr* f, Expr* x, bool general) {
    if (x->type != EXPR_SYMBOL)   return NULL;
    if (expr_free_of(f, x))       return NULL;   /* nothing to integrate in x */
    if (ch_depth >= CH_MAX_DEPTH) return NULL;

    Expr* C = NULL; Expr* a = NULL; Expr* b = NULL;
    int64_t pn, pd, qn, qd, rn, rd;
    if (!recognise(f, x, general, &C, &pn, &pd, &qn, &qd, &rn, &rd, &a, &b))
        return NULL;

    /* Fresh substitution variable. */
    /* A scratch symbol, reclaimed once the descent drops it (a session-long
     * counter interned a permanent u$N per call). */
    Expr* u = mth_scratch_symbol("Integrate`ChebychevAlgebraic`u");

    Expr* result = NULL;
    Expr* g = NULL;   /* rationalised integrand in u */
    Expr* G = NULL;   /* its antiderivative */
    Expr* back = NULL;

    /* --- Type selection. --- */
    int64_t s = qd;   /* den(q) */

    if (qd == 1) {
        /* ---------- Type I : q in Z, x = u^N, N = LCM(den p, den r). -------- */
        int64_t N = lcm(pd, rd);
        if (N < 2) goto done;          /* p, r integral -> rational, not ours */
        int64_t P = N * pn / pd;       /* exact: pd | N */
        int64_t R = N * rn / rd;       /* exact: rd | N */
        int64_t qz = qn;               /* q as an integer */

        /* g = N u^(N-1+P) (a u^R + b)^q */
        Expr* binom = mk_fn2("Plus",
            mk_fn2("Times", expr_copy(a), mk_pow_int(expr_copy(u), R)),
            expr_copy(b));
        g = mk_fn3("Times",
            mk_int(N),
            mk_pow_int(expr_copy(u), N - 1 + P),
            mk_pow_int(binom, qz));
        g = cancel_together(g);
        if (!g || !is_rational_in(g, u)) goto done;

        ch_depth++;
        G = integrate_in(g, u);
        ch_depth--;
        if (!G) goto done;

        back = mk_pow_rat(expr_copy(x), 1, N);     /* u -> x^(1/N) */
        result = replace_one(G, u, back);          /* consumes G */
        G = NULL;
    } else if ( ((pn + pd) * rd) % (pd * rn) == 0 ) {
        /* ---------- Type II : (p+1)/r in Z, u^s = a x^r + b. --------------- */
        /* k = (p+1)/r = ((pn+pd) rd) / (pd rn) (an integer here). */
        int64_t k = ((pn + pd) * rd) / (pd * rn);

        /* g = (s/(a r)) u^(s q + s - 1) ((u^s - b)/a)^(k-1).
         *   s q = qn (since q = qn/s);  1/r = rd/rn.
         *   coeff = s * (rd/rn) * a^-1. */
        Expr* coeff = mk_fn3("Times",
            mk_int(s),
            make_rational(rd, rn),
            mk_pow_int(expr_copy(a), -1));
        Expr* usb_over_a = mk_fn2("Times",
            mk_fn2("Plus", mk_pow_int(expr_copy(u), s),
                           mk_fn2("Times", mk_int(-1), expr_copy(b))),
            mk_pow_int(expr_copy(a), -1));          /* (u^s - b)/a */
        g = mk_fn3("Times",
            coeff,
            mk_pow_int(expr_copy(u), qn + s - 1),
            mk_pow_int(usb_over_a, k - 1));
        g = cancel_together(g);
        if (!g || !is_rational_in(g, u)) goto done;

        ch_depth++;
        G = integrate_in(g, u);
        ch_depth--;
        if (!G) goto done;

        /* u -> (a x^r + b)^(1/s). */
        back = mk_pow_rat(
            mk_fn2("Plus", mk_fn2("Times", expr_copy(a),
                                  mk_pow_rat(expr_copy(x), rn, rd)),
                           expr_copy(b)), 1, s);
        result = replace_one(G, u, back);           /* consumes G */
        G = NULL;
    } else {
        /* ---------- Type III : q + (p+1)/r in Z. -------------------------- */
        /* m = q + (p+1)/r = qn/qd + ((pn+pd) rd)/(pd rn). */
        int64_t mn, md;
        frac_add(qn, qd, (pn + pd) * rd, pd * rn, &mn, &md);
        if (md != 1) goto done;        /* non-elementary */
        int64_t m = mn;

        /* r > 0: t = (a x^r + b)^(1/s) x^(-r/s) has a pole at x = 0, where
         * the integrand is finite when it is defined on both sides
         * ((x^4 + 1)^(-1/4)).  An ArcTan[t] of the t-antiderivative then jumps
         * by Pi there and a Log[t - c] changes its imaginary part, although f
         * is smooth: -ArcTan[t]/2 + ArcTanh[1/t]/2 for (x^4 + 1)^(-1/4).  The
         * reciprocal w = 1/t = x^(r/s) (a x^r + b)^(-1/s) is finite at x = 0
         * and has its poles only at the branch points a x^r + b = 0, so the
         * rational antiderivative in w (continuous in w: Rioboo) is continuous
         * on every interval where f is real and finite.  g dt = g_w dw,
         *   g_w = (s/r) b^m w^(s m - s q - 1) (1 - a w^s)^(-(m+1)),
         * and w is the principal 1/t (z^(-1/s) = 1/z^(1/s) for z != 0), so
         * the branch argument below carries over unchanged. */
        bool recip = rn > 0;
        if (recip) {
            Expr* oaw = mk_fn2("Plus", mk_int(1),
                mk_fn3("Times", mk_int(-1), expr_copy(a), mk_pow_int(expr_copy(u), s)));
            g = expr_new_function(expr_new_symbol(SYM_Times), (Expr*[]){
                mk_int(s),
                make_rational(rd, rn),                 /* 1/r */
                mk_pow_int(expr_copy(b), m),           /* b^m */
                mk_pow_int(expr_copy(u), s * m - qn - 1),
                mk_pow_int(oaw, -(m + 1))              /* (1 - a w^s)^-(m+1) */
            }, 5);
        } else {
            /* g (in t) = -(s/r) b^m t^(s q + s - 1) (t^s - a)^(-(m+1)).
             *   -(s/r) = -s * (rd/rn) = Times[-1, s, rd/rn]. */
            Expr* tsa = mk_fn2("Plus", mk_pow_int(expr_copy(u), s),
                                       mk_fn2("Times", mk_int(-1), expr_copy(a)));
            g = expr_new_function(expr_new_symbol(SYM_Times), (Expr*[]){
                mk_int(-1),
                mk_int(s),
                make_rational(rd, rn),                 /* 1/r */
                mk_pow_int(expr_copy(b), m),           /* b^m */
                mk_pow_int(expr_copy(u), qn + s - 1),  /* t^(s q + s - 1) */
                mk_pow_int(tsa, -(m + 1))              /* (t^s - a)^-(m+1) */
            }, 6);
        }
        g = cancel_together(g);
        if (!g || !is_rational_in(g, u)) goto done;

        ch_depth++;
        G = integrate_in(g, u);
        ch_depth--;
        if (!G) goto done;

        /* Branch-correct split back-substitution:
         *   t -> (a x^r + b)^(1/s) * x^(-r/s)   (w -> its reciprocal). */
        back = mk_fn2("Times",
            mk_pow_rat(
                mk_fn2("Plus", mk_fn2("Times", expr_copy(a),
                                      mk_pow_rat(expr_copy(x), rn, rd)),
                               expr_copy(b)), recip ? -1 : 1, s),
            mk_pow_rat(expr_copy(x), recip ? rn : -rn, rd * s));
        result = replace_one(G, u, back);           /* consumes G */
        G = NULL;
    }

    /* Multiply the constant prefactor back in. */
    if (result) {
        result = eval_take(mk_fn2("Times", expr_copy(C), result));
    }

done:
    if (C)    expr_free(C);
    if (a)    expr_free(a);
    if (b)    expr_free(b);
    if (u)    expr_free(u);
    if (g)    expr_free(g);
    if (G)    expr_free(G);
    if (back) expr_free(back);
    return result;
}

/* ---------------------------------------------------------------------- */
/* Public entry points                                                    */
/* ---------------------------------------------------------------------- */

Expr* integrate_chebychev_try(Expr* f, Expr* x) {
    return ch_core(f, x, false);
}

Expr* integrate_chebychev_general_try(Expr* f, Expr* x) {
    return ch_core(f, x, true);
}

/* Seconds FunctionExpand may spend naming the 2F1 of a non-elementary
 * binomial.  Measured: a named form comes back in 0.05-0.1 s, a 2F1 with none
 * declines in ~1.3 s (its probes' ParallelMixedSpecial budget, see
 * PMS_BINOMIAL_BUDGET_SECONDS). */
#define CH_NAMED_FORM_SECONDS 3

/* Nonzero while that FunctionExpand runs.  Its integration probes are binomials
 * of this class and reach this stage again; a nested naming attempt can only
 * hand the probe a 2F1, which the probe rejects, so it is skipped -- otherwise
 * each probe level paid the whole bound. Restored across a timeout unwind. */
static int ch_named_depth = 0;

static bool has_hypergeometric(const Expr* e) {
    if (e->type != EXPR_FUNCTION) return false;
    const Expr* h = e->data.function.head;
    if (h->type == EXPR_SYMBOL &&
        (h->data.symbol.name == SYM_Hypergeometric2F1 ||
         h->data.symbol.name == SYM_HypergeometricPFQ ||
         h->data.symbol.name == SYM_MeijerG)) return true;
    if (has_hypergeometric(h)) return true;
    for (size_t i = 0; i < e->data.function.arg_count; i++)
        if (has_hypergeometric(e->data.function.args[i])) return true;
    return false;
}

bool integrate_chebychev_nonelementary(Expr* f, Expr* x) {
    if (x->type != EXPR_SYMBOL || expr_free_of(f, x)) return false;
    Expr* C = NULL; Expr* a = NULL; Expr* b = NULL;
    int64_t pn, pd, qn, qd, rn, rd;
    if (!recognise(f, x, false, &C, &pn, &pd, &qn, &qd, &rn, &rd, &a, &b))
        return false;
    if (C) expr_free(C);
    if (a) expr_free(a);
    if (b) expr_free(b);
    /* Chebychev: elementary iff q, (p+1)/r or q + (p+1)/r is an integer. */
    if (qd == 1) return false;
    if (((pn + pd) * rd) % (pd * rn) == 0) return false;
    int64_t mn, md;
    frac_add(qn, qd, (pn + pd) * rd, pd * rn, &mn, &md);
    return md != 1;
}

Expr* integrate_chebychev_hypergeometric(Expr* f, Expr* x) {
    return integrate_chebychev_hypergeometric_form(f, x, true);
}

Expr* integrate_chebychev_hypergeometric_form(Expr* f, Expr* x, bool named_form) {
    if (!integrate_chebychev_nonelementary(f, x)) return NULL;
    Expr* C = NULL; Expr* a = NULL; Expr* b = NULL;
    int64_t pn, pd, qn, qd, rn, rd;
    if (!recognise(f, x, false, &C, &pn, &pd, &qn, &qd, &rn, &rd, &a, &b))
        return NULL;
    /* p + 1 and mu = (p + 1)/r, both nonzero (p = -1 makes (p+1)/r = 0 an
     * integer, which is the elementary Type II). */
    int64_t p1n = pn + pd, p1d = pd;
    int64_t mun = p1n * rd, mud = p1d * rn;
    Expr* mu = eval_take(make_rational(mun, mud));
    Expr* mu1 = eval_take(mk_fn2("Plus", expr_copy(mu), mk_int(1)));
    Expr* q = make_rational(qn, qd);
    Expr* xr = mk_pow_rat(expr_copy(x), rn, rd);                   /* x^r */
    /* -(a/b) x^r */
    Expr* z = mk_fn3("Times", mk_int(-1),
                     mk_fn2("Times", expr_copy(a), mk_pow_int(expr_copy(b), -1)),
                     expr_copy(xr));
    Expr* F21 = expr_new_function(expr_new_symbol(SYM_Hypergeometric2F1), (Expr*[]){
        mk_fn2("Times", mk_int(-1), expr_copy(q)), expr_copy(mu), mu1, z }, 4);
    /* A named form when FunctionExpand has one (EllipticF for 1/Sqrt[1 + x^4]),
     * meant as an identity of the function so that the branch-safe prefactor
     * still holds.  It is not always one on the cut z > 1: the EllipticF form
     * of 2F1(-1/4, 1/4; 5/4; z) differs there, and the answer to
     * (2 x^4 - 1)^(1/4) was wrong for every real x > 2^(-1/4).  So the caller
     * differentiates the named answer back and, if it fails, asks again with
     * named_form = false for the 2F1 itself.  Bounded: its integration probes
     * are binomials of this same class. */
    if (named_form && ch_named_depth == 0) {
        ch_named_depth++;
        Expr* named = eval_take(mk_fn3(SYM_CPUTimeConstrained,
            mk_fn1("Quiet", mk_fn1("FunctionExpand", expr_copy(F21))),
            mk_int(CH_NAMED_FORM_SECONDS), expr_copy(F21)));
        ch_named_depth--;
        if (named && eval_is_inflight_abort(named)) {
            /* an enclosing budget's abort: hand it on, do not answer */
            expr_free(named); expr_free(F21);
            expr_free(mu); expr_free(q); expr_free(xr);
            expr_free(C); expr_free(a); expr_free(b);
            return NULL;
        }
        if (named && !has_hypergeometric(named)) { expr_free(F21); F21 = named; }
        else if (named) expr_free(named);
    }
    /* (a x^r + b)^q / (1 + a x^r/b)^q: locally constant, b^q when b > 0. */
    Expr* bpos = eval_take(mk_fn1("Positive", expr_copy(b)));
    bool b_positive = bpos->type == EXPR_SYMBOL && bpos->data.symbol.name == SYM_True;
    expr_free(bpos);
    Expr* K;
    if (b_positive) {
        K = mk_fn2("Power", expr_copy(b), expr_copy(q));
    } else {
        Expr* base = mk_fn2("Plus", mk_fn2("Times", expr_copy(a), expr_copy(xr)), expr_copy(b));
        Expr* unit = mk_fn2("Plus", mk_int(1),
                            mk_fn2("Times", expr_copy(a),
                                   mk_fn2("Times", expr_copy(xr), mk_pow_int(expr_copy(b), -1))));
        K = mk_fn2("Times", mk_fn2("Power", base, expr_copy(q)),
                   mk_fn2("Power", unit, mk_fn2("Times", mk_int(-1), expr_copy(q))));
    }
    /* C x^(p+1)/(p+1) K 2F1(-q, mu; mu + 1; -(a/b) x^r) */
    Expr* result = eval_take(expr_new_function(expr_new_symbol(SYM_Times), (Expr*[]){
        expr_copy(C), mk_pow_rat(expr_copy(x), p1n, p1d), make_rational(p1d, p1n), K, F21 }, 5));
    expr_free(mu); expr_free(q); expr_free(xr);
    expr_free(C); expr_free(a); expr_free(b);
    return result;
}

Expr* builtin_integrate_chebychev(Expr* res) {
    if (res->type != EXPR_FUNCTION) return NULL;
    if (res->data.function.arg_count != 2) return NULL;
    Expr* f = res->data.function.args[0];
    Expr* x = res->data.function.args[1];
    return ch_core(f, x, true);
}

void integrate_chebychev_init(void) {
    /* nesting counters a TimeConstrained unwind must restore */
    tc_register_unwind_counter(&ch_depth);
    tc_register_unwind_counter(&ch_named_depth);
    symtab_add_builtin("Integrate`ChebychevAlgebraic", builtin_integrate_chebychev);
    symtab_get_def("Integrate`ChebychevAlgebraic")->attributes |=
        ATTR_PROTECTED;
    symtab_set_docstring("Integrate`ChebychevAlgebraic",
        "Integrate`ChebychevAlgebraic[f, x] integrates a Chebychev binomial\n"
        "differential x^p (a x^r + b)^q (p, q, r rational, a, b free of x). By\n"
        "Chebychev's theorem this is elementary iff one of q, (p+1)/r, q+(p+1)/r is\n"
        "an integer, giving substitutions x = u^N (Type I), u^s = a x^r + b\n"
        "(Type II), or u = x^r then t^s = (a u + b)/u (Type III) that reduce f to a\n"
        "rational function. Strict: returns unevaluated when f is not a Chebychev\n"
        "binomial or the integral is non-elementary.");
}
