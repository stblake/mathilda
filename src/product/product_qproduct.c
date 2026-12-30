/*
 * product_qproduct.c -- Product`QProduct (Stage 5): q-rational products.
 *
 * Recognises factors linear in q^k (q free of k, exponent exactly k):
 *   prod_{k=imin}^{imax} (alpha + beta q^k)
 *       = alpha^count * QPochhammer[(-beta/alpha) q^imin, q, count],
 *   count = imax - imin + 1,
 * so e.g.
 *   Product[1 - q^k,   {k, 1, n}]   = QPochhammer[q, q, n],
 *   Product[1 - a q^k, {k, 0, n-1}] = QPochhammer[a, q, n].
 * A reciprocal factor (denominator) contributes the reciprocal.
 *
 * CRITICAL: q^k is a symbolic power -- Together/Factor would loop on it
 * (project_together_factor_hang_exponential), so this stage walks the Times
 * factors structurally and never normalises across a q^k term.
 */

#include "product_internal.h"
#include "symtab.h"
#include "eval.h"
#include "expr.h"
#include "attr.h"
#include "sym_names.h"
#include <string.h>
#include <stdlib.h>

static bool is_head(const Expr* e, const char* sym) {
    return e->type == EXPR_FUNCTION && e->data.function.head->type == EXPR_SYMBOL
        && e->data.function.head->data.symbol.name == sym;
}

/* Analyse one factor `base` as alpha + beta * qbase^k (q-linear).
 * On success returns true and sets owned *alpha, *beta, *qbase; returns false
 * (nothing owned) if base is not q-linear in var. */
/* If `x` is affine in var, b var + c with b != 0 free of var, set owned *b, *c. */
static bool q_affine_exponent(Expr* x, Expr* var, Expr** b, Expr** c) {
    Expr* d1 = prod_eval("D", (Expr*[]){ expr_copy(x), expr_copy(var) }, 2);
    if (!prod_free_of(d1, var)
        || (d1->type == EXPR_INTEGER && d1->data.integer == 0)) {
        expr_free(d1);
        return false;
    }
    Expr* zero = expr_new_integer(0);
    Expr* c0 = prod_subst(x, var, zero);
    expr_free(zero);
    /* x == d1 var + c0 exactly (D of a non-affine x can be var-free only if
     * x is affine, but a held form may hide var: check the identity). */
    Expr* diff = prod_eval("Expand", (Expr*[]){ prod_eval("Plus", (Expr*[]){
                     expr_copy(x), prod_eval("Times", (Expr*[]){ expr_new_integer(-1),
                     expr_copy(d1), expr_copy(var) }, 3),
                     prod_eval("Times", (Expr*[]){ expr_new_integer(-1), expr_copy(c0) }, 2) }, 3) }, 1);
    bool ok = diff->type == EXPR_INTEGER && diff->data.integer == 0
              && prod_free_of(c0, var);
    expr_free(diff);
    if (!ok) { expr_free(d1); expr_free(c0); return false; }
    *b = d1;
    *c = c0;
    return true;
}

/* Recursively walk the (possibly nested) multiplicative factors of `e`.
 * Sets *qb (owned) to the base of the single q-power found -- for a factor
 * Power[q, b var + c] (q free of var, the exponent affine in var) that base is
 * q^b, and q^c joins the coefficient: q^(b k + c) = (q^b)^k q^c holds for
 * every integer k and complex q on the principal branch.  Every other
 * (var-free) factor multiplies into *bprod.  Returns false if var appears
 * outside such a single q-power, or two q-powers appear (*qb is then freed
 * by the caller, if set). */
static bool split_qpow(Expr* e, Expr* var, Expr** qb, Expr** bprod) {
    if (is_head(e, SYM_Times)) {
        for (size_t i = 0; i < e->data.function.arg_count; i++)
            if (!split_qpow(e->data.function.args[i], var, qb, bprod)) return false;
        return true;
    }
    if (is_head(e, SYM_Power) && e->data.function.arg_count == 2
            && prod_free_of(e->data.function.args[0], var)
            && !prod_free_of(e->data.function.args[1], var)) {
        if (*qb) return false;                        /* two q^k factors */
        Expr* x = e->data.function.args[1];
        if (x->type == EXPR_SYMBOL && x->data.symbol.name == var->data.symbol.name) {
            *qb = expr_copy(e->data.function.args[0]);
            return true;
        }
        Expr *b = NULL, *c = NULL;
        if (!q_affine_exponent(x, var, &b, &c)) return false;
        Expr* q = e->data.function.args[0];
        *qb = prod_eval("Power", (Expr*[]){ expr_copy(q), b }, 2);   /* adopts b */
        Expr* qc = prod_eval("Power", (Expr*[]){ expr_copy(q), c }, 2);  /* adopts c */
        *bprod = prod_eval("Times", (Expr*[]){ *bprod, qc }, 2);
        return true;
    }
    if (prod_free_of(e, var)) {
        Expr* p = expr_new_function(expr_new_symbol(SYM_Times),
                      (Expr*[]){ *bprod, expr_copy(e) }, 2);   /* adopts *bprod */
        *bprod = evaluate(p); expr_free(p);
        return true;
    }
    return false;                                     /* var appears non-q-linearly */
}

static bool q_linear(Expr* base, Expr* var, Expr** alpha, Expr** beta, Expr** qbase) {
    /* terms of base (Plus args, or the single term) */
    size_t nt = is_head(base, SYM_Plus) ? base->data.function.arg_count : 1;
    Expr* asum = expr_new_integer(0);
    Expr* kterm = NULL;
    for (size_t i = 0; i < nt; i++) {
        Expr* t = is_head(base, SYM_Plus) ? base->data.function.args[i] : base;
        if (prod_free_of(t, var)) {
            Expr* s = expr_new_function(expr_new_symbol(SYM_Plus),
                          (Expr*[]){ asum, expr_copy(t) }, 2);   /* adopts asum */
            asum = evaluate(s); expr_free(s);
        } else if (!kterm) {
            kterm = t;
        } else {
            expr_free(asum); return false;            /* two k-terms: not q-linear */
        }
    }
    if (!kterm) { expr_free(asum); return false; }    /* free of k: not q-linear */
    /* alpha == 0: base is the pure power beta q^k, not alpha + beta q^k.
     * q_contribution divides by alpha, so this used to build
     * 0^n QPochhammer[q ComplexInfinity, q, n]; the caller treats the pure
     * power as a geometric factor instead. */
    if (asum->type == EXPR_INTEGER && asum->data.integer == 0) {
        expr_free(asum); return false;
    }

    /* kterm = beta * Power[qbase, k]; pull out the q^k subfactor (any nesting). */
    Expr* qb = NULL; Expr* bprod = expr_new_integer(1);
    if (!split_qpow(kterm, var, &qb, &bprod) || !qb) {
        expr_free(asum); expr_free(bprod); if (qb) expr_free(qb); return false;
    }

    *alpha = asum;
    *beta = bprod;
    *qbase = qb;
    return true;
}

/* QPochhammer[(-beta/alpha) qbase^imin, qbase, count] * alpha^count, ^expo. */
static Expr* q_contribution(Expr* alpha, Expr* beta, Expr* qbase,
                            Expr* imin, Expr* count, int expo) {
    /* a = -beta/alpha */
    Expr* nbeta = expr_new_function(expr_new_symbol(SYM_Times),
                      (Expr*[]){ expr_new_integer(-1), expr_copy(beta) }, 2);
    Expr* a = prod_div(nbeta, alpha);
    expr_free(nbeta);
    /* a * qbase^imin */
    Expr* qimin = expr_new_function(expr_new_symbol(SYM_Power),
                      (Expr*[]){ expr_copy(qbase), expr_copy(imin) }, 2);
    Expr* a0raw = expr_new_function(expr_new_symbol(SYM_Times),
                      (Expr*[]){ a, qimin }, 2);   /* adopts a, qimin */
    Expr* a0 = evaluate(a0raw); expr_free(a0raw);
    /* QPochhammer[a0, qbase, count] */
    Expr* qp = expr_new_function(expr_new_symbol(SYM_QPochhammer),
                   (Expr*[]){ a0, expr_copy(qbase), expr_copy(count) }, 3);  /* adopts a0 */
    /* alpha^count */
    Expr* ac = expr_new_function(expr_new_symbol(SYM_Power),
                   (Expr*[]){ expr_copy(alpha), expr_copy(count) }, 2);
    Expr* full = expr_new_function(expr_new_symbol(SYM_Times),
                     (Expr*[]){ ac, qp }, 2);   /* adopts ac, qp */
    if (expo == 1) return full;
    Expr* p = expr_new_function(expr_new_symbol(SYM_Power),
                  (Expr*[]){ full, expr_new_integer(expo) }, 2);  /* adopts full */
    return p;
}

/* ---- infinite (q;q)_infinity branch ---------------------------------------
 *
 *   prod_{k=imin}^Infinity (1 - a qbase^(b k + c))
 *       = QPochhammer[a qbase^(b imin + c), qbase^b]     (|qbase^b| < 1)
 *
 * generalising the finite path to an affine exponent b k + c.  A reciprocal /
 * integer-power factor contributes the corresponding power of the QPochhammer.
 */

/* True if Simplify[e - 1] == 0 (the k-free part converges to 1). */
static bool qinf_is_one(Expr* e) {
    Expr* d = expr_new_function(expr_new_symbol(SYM_Plus),
                  (Expr*[]){ expr_copy(e), expr_new_integer(-1) }, 2);
    Expr* s = prod_eval("Simplify", (Expr*[]){ d }, 1);   /* adopts d */
    bool z = (s->type == EXPR_INTEGER && s->data.integer == 0);
    expr_free(s);
    return z;
}

/* Walk multiplicative factors of e; find a single Power[qbase, exp] with qbase
 * free of var and exp depending on var; record qbase/exp (aliases); other
 * var-free factors multiply into *bprod. */
static bool qinf_split(Expr* e, Expr* var, Expr** qb, Expr** qexp, Expr** bprod) {
    if (is_head(e, SYM_Times)) {
        for (size_t i = 0; i < e->data.function.arg_count; i++)
            if (!qinf_split(e->data.function.args[i], var, qb, qexp, bprod)) return false;
        return true;
    }
    if (is_head(e, SYM_Power) && e->data.function.arg_count == 2
            && prod_free_of(e->data.function.args[0], var)
            && !prod_free_of(e->data.function.args[1], var)) {
        if (*qb) return false;                        /* two q^(..k..) factors */
        *qb = e->data.function.args[0];
        *qexp = e->data.function.args[1];
        return true;
    }
    if (prod_free_of(e, var)) {
        Expr* p = expr_new_function(expr_new_symbol(SYM_Times),
                      (Expr*[]){ *bprod, expr_copy(e) }, 2);   /* adopts *bprod */
        *bprod = evaluate(p); expr_free(p);
        return true;
    }
    return false;
}

/* Analyse base = 1 - a qbase^(b var + c).  On success sets owned *a_out, *qbase_out,
 * *c_out and *b_out (the integer step). */
static bool qinf_affine(Expr* base, Expr* var, Expr** a_out, Expr** qbase_out,
                        int64_t* b_out, Expr** c_out) {
    size_t nt = is_head(base, SYM_Plus) ? base->data.function.arg_count : 1;
    Expr* asum = expr_new_integer(0);
    Expr* kterm = NULL;
    for (size_t i = 0; i < nt; i++) {
        Expr* t = is_head(base, SYM_Plus) ? base->data.function.args[i] : base;
        if (prod_free_of(t, var)) {
            Expr* s = expr_new_function(expr_new_symbol(SYM_Plus),
                          (Expr*[]){ asum, expr_copy(t) }, 2);
            asum = evaluate(s); expr_free(s);
        } else if (!kterm) {
            kterm = t;
        } else { expr_free(asum); return false; }
    }
    if (!kterm) { expr_free(asum); return false; }

    /* constant part must converge to 1. */
    if (!qinf_is_one(asum)) { expr_free(asum); return false; }
    expr_free(asum);

    Expr* qb = NULL; Expr* qexp = NULL; Expr* bprod = expr_new_integer(1);
    if (!qinf_split(kterm, var, &qb, &qexp, &bprod) || !qb) {
        expr_free(bprod); return false;
    }

    /* exp = qexp must be affine b*var + c, b a positive integer. */
    Expr* zero = expr_new_integer(0), *one = expr_new_integer(1);
    Expr* c = prod_subst(qexp, var, zero);      /* qexp /. var->0 */
    Expr* e1 = prod_subst(qexp, var, one);      /* qexp /. var->1 */
    expr_free(zero); expr_free(one);
    Expr* bexpr = expr_new_function(expr_new_symbol(SYM_Plus),
                      (Expr*[]){ e1, expr_new_function(expr_new_symbol(SYM_Times),
                          (Expr*[]){ expr_new_integer(-1), expr_copy(c) }, 2) }, 2);
    Expr* bev = evaluate(bexpr); expr_free(bexpr);
    /* A negative step reads the base inverted: 2^(-k) = (1/2)^k (a literal
     * (1/2)^k auto-normalises to 2^(-k), so Product[1 - 1/2^k, ...] was
     * missed). */
    Expr* qb_own = NULL;
    Expr* qexp_own = NULL;
    if (bev->type == EXPR_INTEGER && bev->data.integer <= -1
        && bev->data.integer > INT64_MIN && prod_free_of(c, var)) {
        qb_own = prod_eval("Power", (Expr*[]){ expr_copy(qb), expr_new_integer(-1) }, 2);
        qexp_own = prod_eval("Times", (Expr*[]){ expr_new_integer(-1), expr_copy(qexp) }, 2);
        Expr* nc = prod_eval("Times", (Expr*[]){ expr_new_integer(-1), c }, 2);  /* adopts c */
        c = nc;
        int64_t nb = -bev->data.integer;
        expr_free(bev);
        bev = expr_new_integer(nb);
        qb = qb_own;
        qexp = qexp_own;
    }
    bool ok_b = (bev->type == EXPR_INTEGER && bev->data.integer >= 1
                 && prod_free_of(c, var));
    if (ok_b) {
        /* verify qexp == b var + c. */
        Expr* lin = expr_new_function(expr_new_symbol(SYM_Plus),
                        (Expr*[]){ expr_copy(c), expr_new_function(expr_new_symbol(SYM_Times),
                            (Expr*[]){ expr_copy(bev), expr_copy(var) }, 2) }, 2);
        Expr* diff = expr_new_function(expr_new_symbol(SYM_Plus),
                         (Expr*[]){ expr_copy(qexp), expr_new_function(expr_new_symbol(SYM_Times),
                             (Expr*[]){ expr_new_integer(-1), lin }, 2) }, 2);
        Expr* ds = prod_eval("Simplify", (Expr*[]){ diff }, 1);
        ok_b = (ds->type == EXPR_INTEGER && ds->data.integer == 0);
        expr_free(ds);
    }
    if (qexp_own) expr_free(qexp_own);
    if (!ok_b) {
        expr_free(bprod); expr_free(c); expr_free(bev);
        if (qb_own) expr_free(qb_own);
        return false;
    }

    /* a = -beta = -bprod  (since alpha == 1). */
    Expr* a = expr_new_function(expr_new_symbol(SYM_Times),
                  (Expr*[]){ expr_new_integer(-1), bprod }, 2);   /* adopts bprod */
    *a_out = evaluate(a); expr_free(a);
    *qbase_out = qb_own ? qb_own : expr_copy(qb);
    *b_out = bev->data.integer;
    expr_free(bev);
    *c_out = c;
    return true;
}

/* QPochhammer[a qbase^(b imin + c), qbase^b] ^ expo. */
static Expr* qinf_contribution(Expr* a, Expr* qbase, int64_t b, Expr* c,
                               Expr* imin, int expo) {
    Expr* bimin = expr_new_function(expr_new_symbol(SYM_Times),
                      (Expr*[]){ expr_new_integer(b), expr_copy(imin) }, 2);
    Expr* e1 = expr_new_function(expr_new_symbol(SYM_Plus),
                   (Expr*[]){ bimin, expr_copy(c) }, 2);
    Expr* exp1 = evaluate(e1); expr_free(e1);
    Expr* qp1 = expr_new_function(expr_new_symbol(SYM_Power),
                    (Expr*[]){ expr_copy(qbase), exp1 }, 2);   /* adopts exp1 */
    Expr* arg1raw = expr_new_function(expr_new_symbol(SYM_Times),
                        (Expr*[]){ expr_copy(a), qp1 }, 2);
    Expr* arg1 = evaluate(arg1raw); expr_free(arg1raw);
    Expr* arg2raw = expr_new_function(expr_new_symbol(SYM_Power),
                        (Expr*[]){ expr_copy(qbase), expr_new_integer(b) }, 2);
    Expr* arg2 = evaluate(arg2raw); expr_free(arg2raw);
    Expr* qp = expr_new_function(expr_new_symbol(SYM_QPochhammer),
                   (Expr*[]){ arg1, arg2 }, 2);   /* adopts arg1, arg2 */
    if (expo == 1) return qp;
    return expr_new_function(expr_new_symbol(SYM_Power),
               (Expr*[]){ qp, expr_new_integer(expo) }, 2);
}

/* Is |qbase^b| < 1 -- the convergence condition of the infinite q-product --
 * allowed?  Refine[Abs[qbase^b] < 1] under $Assumptions (the Product's
 * Assumptions option is in it, see builtin_product): True accepts, False
 * declines (|q| > 1: the factors diverge; |q| = 1: they are dense on a circle
 * and never tend to 1, or a root of unity puts a zero factor on the range --
 * neither is QPochhammer[a, q]).  Undecided: a numeric q declines, a symbolic
 * q keeps the generic answer. */
static bool qinf_modulus_ok(Expr* qbase, int64_t b) {
    Expr* qb = expr_new_function(expr_new_symbol(SYM_Power),
                   (Expr*[]){ expr_copy(qbase), expr_new_integer(b) }, 2);
    Expr* ab = expr_new_function(expr_new_symbol(SYM_Abs), (Expr*[]){ qb }, 1);
    Expr* lt = expr_new_function(expr_new_symbol(SYM_Less),
                   (Expr*[]){ ab, expr_new_integer(1) }, 2);
    Expr* r = prod_eval("Refine", (Expr*[]){ lt }, 1);
    bool is_true = r && r->type == EXPR_SYMBOL && r->data.symbol.name == SYM_True;
    bool is_false = r && r->type == EXPR_SYMBOL && r->data.symbol.name == SYM_False;
    if (r) expr_free(r);
    if (is_true) return true;
    if (is_false) return false;
    Expr* nq = prod_eval("NumericQ", (Expr*[]){ expr_copy(qbase) }, 1);
    bool numeric = nq && nq->type == EXPR_SYMBOL && nq->data.symbol.name == SYM_True;
    if (nq) expr_free(nq);
    return !numeric;
}

static Expr* try_qproduct_infinite(Expr* f, Expr* var, Expr* imin) {
    if (!prod_has_symbolic_power(f, var)) return NULL;

    bool is_times = is_head(f, SYM_Times);
    size_t fc = is_times ? f->data.function.arg_count : 1;
    Expr** out = malloc(sizeof(Expr*) * (fc + 1));
    size_t nout = 0;
    bool bail = false;

    for (size_t i = 0; i < fc && !bail; i++) {
        Expr* fac = is_times ? f->data.function.args[i] : f;
        Expr* base = fac; int expo = 1;
        if (is_head(fac, SYM_Power) && fac->data.function.arg_count == 2
                && fac->data.function.args[1]->type == EXPR_INTEGER) {
            base = fac->data.function.args[0];
            expo = (int)fac->data.function.args[1]->data.integer;
        }
        if (prod_free_of(base, var)) {
            /* infinite product of a k-free constant converges only if it is 1. */
            if (!qinf_is_one(base)) { bail = true; break; }
            continue;
        }
        Expr *a = NULL, *qbase = NULL, *c = NULL; int64_t b = 0;
        if (!qinf_affine(base, var, &a, &qbase, &b, &c)) { bail = true; break; }
        if (!qinf_modulus_ok(qbase, b)) {
            expr_free(a); expr_free(qbase); expr_free(c);
            bail = true; break;
        }
        out[nout++] = qinf_contribution(a, qbase, b, c, imin, expo);
        expr_free(a); expr_free(qbase); expr_free(c);
    }

    if (bail || nout == 0) {
        for (size_t i = 0; i < nout; i++) expr_free(out[i]);
        free(out);
        return NULL;
    }
    Expr* prod = expr_new_function(expr_new_symbol(SYM_Times), out, nout);
    free(out);
    Expr* result = evaluate(prod);   /* Times only -- never Factor/Together */
    expr_free(prod);
    return result;
}

/* True when Simplify[e] is exactly 0.  Consumes e. */
static bool q_simplifies_to_zero(Expr* e) {
    Expr* s = prod_eval("Simplify", (Expr*[]){ e }, 1);
    bool z = s && s->type == EXPR_INTEGER && s->data.integer == 0;
    if (s) expr_free(s);
    return z;
}

/* qbase == E^(+-2 Pi I/N) with N == count: the count consecutive powers
 * qbase^k are then all the N-th roots of unity, whatever the lower bound. */
static bool q_full_root_cycle(Expr* qbase, Expr* count) {
    if (!is_head(qbase, SYM_Power) || qbase->data.function.arg_count != 2) return false;
    Expr* b = qbase->data.function.args[0];
    if (!(b->type == EXPR_SYMBOL && b->data.symbol.name == SYM_E)) return false;
    /* N = 2 Pi I / z must equal +-count */
    Expr* N = prod_eval("Simplify", (Expr*[]){ prod_eval("Times", (Expr*[]){
                  expr_new_integer(2), expr_new_symbol(SYM_Pi), expr_new_symbol(SYM_I),
                  prod_eval("Power", (Expr*[]){ expr_copy(qbase->data.function.args[1]),
                                                expr_new_integer(-1) }, 2) }, 4) }, 1);
    bool ok = q_simplifies_to_zero(prod_eval("Plus", (Expr*[]){ expr_copy(N),
                  prod_eval("Times", (Expr*[]){ expr_new_integer(-1), expr_copy(count) }, 2) }, 2))
           || q_simplifies_to_zero(prod_eval("Plus", (Expr*[]){ expr_copy(N), expr_copy(count) }, 2));
    expr_free(N);
    return ok;
}

/* One factor alpha + beta qbase^k of the finite product, kept apart so that
 * a q-telescoping pair can be merged before the result is built. */
typedef struct { Expr* alpha; Expr* beta; Expr* qbase; int expo; } QLin;

/* If x == y qbase^m for an integer 1 <= |m| <= 16 (checked structurally after
 * evaluation), return m; else 0. */
static int q_shift_between(Expr* x, Expr* y, Expr* qbase) {
    Expr* ratio = prod_div(x, y);
    int found = 0;
    for (int m = 1; m <= 16 && !found; m++) {
        for (int sg = 1; sg >= -1 && !found; sg -= 2) {
            Expr* t = prod_eval("Times", (Expr*[]){ expr_copy(ratio),
                          prod_eval("Power", (Expr*[]){ expr_copy(qbase),
                              expr_new_integer(-sg * m) }, 2) }, 2);
            if (t->type == EXPR_INTEGER && t->data.integer == 1) found = sg * m;
            expr_free(t);
        }
    }
    expr_free(ratio);
    return found;
}

Expr* builtin_product_qproduct(Expr* res) {
    Expr *f, *var, *imin, *imax;
    bool definite;
    if (!product_stage_args(res, &f, &var, &imin, &imax, &definite)) return NULL;
    if (!definite) return NULL;                       /* indefinite q-products deferred */
    if (imax->type == EXPR_SYMBOL && imax->data.symbol.name == SYM_Infinity)
        return try_qproduct_infinite(f, var, imin);   /* NULL -> fall through */
    if (!prod_has_symbolic_power(f, var)) return NULL; /* no q^k -> not our job */

    /* count = imax - imin + 1 */
    Expr* nmin = expr_new_function(expr_new_symbol(SYM_Times),
                     (Expr*[]){ expr_new_integer(-1), expr_copy(imin) }, 2);
    Expr* csum = expr_new_function(expr_new_symbol(SYM_Plus),
                     (Expr*[]){ expr_copy(imax), nmin, expr_new_integer(1) }, 3);
    Expr* count = evaluate(csum); expr_free(csum);

    bool is_times = is_head(f, SYM_Times);
    size_t fc = is_times ? f->data.function.arg_count : 1;
    size_t cap = fc + 1, nout = 0, nql = 0;
    Expr** out = malloc(sizeof(Expr*) * cap);
    QLin* ql = malloc(sizeof(QLin) * cap);
    bool bail = false;

    for (size_t i = 0; i < fc && !bail; i++) {
        Expr* fac = is_times ? f->data.function.args[i] : f;
        Expr* base = fac; int expo = 1;
        if (is_head(fac, SYM_Power) && fac->data.function.arg_count == 2
                && fac->data.function.args[1]->type == EXPR_INTEGER) {
            base = fac->data.function.args[0];
            expo = (int)fac->data.function.args[1]->data.integer;
        }
        if (prod_free_of(base, var)) {
            /* constant factor -> base^(expo*count) */
            Expr* ec = expr_new_function(expr_new_symbol(SYM_Times),
                           (Expr*[]){ expr_new_integer(expo), expr_copy(count) }, 2);
            Expr* p = expr_new_function(expr_new_symbol(SYM_Power),
                          (Expr*[]){ expr_copy(base), evaluate(ec) }, 2);
            expr_free(ec);
            out[nout++] = p;
            continue;
        }
        /* A pure power beta q^k (no constant part): prod_{k=imin}^{imax}
         * beta q^k = beta^count q^((imin + imax) count / 2). */
        {
            Expr* qb = NULL; Expr* bprod = expr_new_integer(1);
            if (!is_head(base, SYM_Plus) && split_qpow(base, var, &qb, &bprod) && qb) {
                Expr* ksum = expr_new_function(expr_new_symbol(SYM_Times), (Expr*[]){
                    expr_new_integer(expo), expr_copy(count),
                    expr_new_function(expr_new_symbol(SYM_Plus),
                        (Expr*[]){ expr_copy(imin), expr_copy(imax) }, 2),
                    expr_new_function(expr_new_symbol(SYM_Rational),
                        (Expr*[]){ expr_new_integer(1), expr_new_integer(2) }, 2) }, 4);
                Expr* bc = expr_new_function(expr_new_symbol(SYM_Times),
                    (Expr*[]){ expr_new_integer(expo), expr_copy(count) }, 2);
                out[nout++] = expr_new_function(expr_new_symbol(SYM_Times), (Expr*[]){
                    expr_new_function(expr_new_symbol(SYM_Power), (Expr*[]){ bprod, bc }, 2),
                    expr_new_function(expr_new_symbol(SYM_Power),
                        (Expr*[]){ qb, ksum }, 2) }, 2);   /* adopts qb */
                continue;
            }
            if (qb) expr_free(qb);
            expr_free(bprod);
        }
        Expr *alpha = NULL, *beta = NULL, *qbase = NULL;
        if (!q_linear(base, var, &alpha, &beta, &qbase)) { bail = true; break; }
        /* A full cycle of roots of unity: qbase = E^(2 Pi I/N), N == count.
         * prod_j (alpha + beta w^j) over all N-th roots w^j is
         * alpha^N - (-beta)^N, so Product[x - E^(2 Pi I k/n), {k, 0, n - 1}]
         * is x^n - 1 (for every positive integer n). */
        if (q_full_root_cycle(qbase, count)) {
            Expr* nb = prod_eval("Times", (Expr*[]){ expr_new_integer(-1), expr_copy(beta) }, 2);
            Expr* v = prod_eval("Plus", (Expr*[]){
                prod_eval("Power", (Expr*[]){ expr_copy(alpha), expr_copy(count) }, 2),
                prod_eval("Times", (Expr*[]){ expr_new_integer(-1),
                    prod_eval("Power", (Expr*[]){ nb, expr_copy(count) }, 2) }, 2) }, 2);
            out[nout++] = expo == 1 ? v
                : expr_new_function(expr_new_symbol(SYM_Power),
                      (Expr*[]){ v, expr_new_integer(expo) }, 2);
            expr_free(alpha); expr_free(beta); expr_free(qbase);
            continue;
        }
        ql[nql].alpha = alpha; ql[nql].beta = beta; ql[nql].qbase = qbase;
        ql[nql].expo = expo;
        nql++;
    }

    /* q-telescoping: a numerator factor 1 - x q^(k+m) against the denominator
     * 1 - x q^k (same q, same alpha) cancels all but m factors at each end:
     *   (x q^m; q)_n / (x; q)_n = (x q^n; q)_m / (x; q)_m,
     * so Product[(1 - q^(k+1))/(1 - q^k), {k, 1, n}] is (1 - q^(n+1))/(1 - q). */
    for (size_t i = 0; i < nql && !bail; i++) {
        if (!ql[i].alpha || ql[i].expo <= 0) continue;
        for (size_t j = 0; j < nql; j++) {
            if (!ql[j].alpha || ql[j].expo != -ql[i].expo) continue;
            if (!expr_eq(ql[i].qbase, ql[j].qbase) || !expr_eq(ql[i].alpha, ql[j].alpha))
                continue;
            int m = q_shift_between(ql[i].beta, ql[j].beta, ql[i].qbase);
            if (m == 0) continue;
            /* a0 = (-beta_lo/alpha) q^imin for the factor with the lower shift */
            size_t lo = m > 0 ? j : i;
            int am = m > 0 ? m : -m;
            Expr* nbeta = prod_eval("Times", (Expr*[]){ expr_new_integer(-1),
                              expr_copy(ql[lo].beta) }, 2);
            Expr* x = prod_div(nbeta, ql[lo].alpha);
            expr_free(nbeta);
            Expr* x0 = prod_eval("Times", (Expr*[]){ x, prod_eval("Power",
                           (Expr*[]){ expr_copy(ql[lo].qbase), expr_copy(imin) }, 2) }, 2);
            Expr* xn = prod_eval("Times", (Expr*[]){ expr_copy(x0), prod_eval("Power",
                           (Expr*[]){ expr_copy(ql[lo].qbase), expr_copy(count) }, 2) }, 2);
            Expr* top = expr_new_function(expr_new_symbol(SYM_QPochhammer),
                            (Expr*[]){ xn, expr_copy(ql[lo].qbase), expr_new_integer(am) }, 3);
            Expr* bot = expr_new_function(expr_new_symbol(SYM_QPochhammer),
                            (Expr*[]){ x0, expr_copy(ql[lo].qbase), expr_new_integer(am) }, 3);
            /* the higher-shift factor is the one with positive exponent when m > 0 */
            int e = m > 0 ? ql[i].expo : -ql[i].expo;
            Expr* q = expr_new_function(expr_new_symbol(SYM_Times),
                          (Expr*[]){ top, expr_new_function(expr_new_symbol(SYM_Power),
                              (Expr*[]){ bot, expr_new_integer(-1) }, 2) }, 2);
            out[nout++] = e == 1 ? q : expr_new_function(expr_new_symbol(SYM_Power),
                                           (Expr*[]){ q, expr_new_integer(e) }, 2);
            /* the alpha^count factors cancel (equal alphas, opposite exponents) */
            for (size_t t = 0; t < 2; t++) {
                size_t idx = t ? j : i;
                expr_free(ql[idx].alpha); expr_free(ql[idx].beta); expr_free(ql[idx].qbase);
                ql[idx].alpha = ql[idx].beta = ql[idx].qbase = NULL;
            }
            break;
        }
    }
    for (size_t i = 0; i < nql; i++) {
        if (!ql[i].alpha) continue;
        if (!bail)
            out[nout++] = q_contribution(ql[i].alpha, ql[i].beta, ql[i].qbase,
                                         imin, count, ql[i].expo);
        expr_free(ql[i].alpha); expr_free(ql[i].beta); expr_free(ql[i].qbase);
    }
    free(ql);

    if (bail || nout == 0) {
        for (size_t i = 0; i < nout; i++) expr_free(out[i]);
        free(out); expr_free(count);
        return NULL;
    }
    Expr* prod = expr_new_function(expr_new_symbol(SYM_Times), out, nout);
    free(out);
    Expr* result = evaluate(prod);   /* Times only -- never Factor/Together */
    expr_free(prod); expr_free(count);
    return result;
}

void product_qproduct_init(void) {
    symtab_add_builtin("Product`QProduct", builtin_product_qproduct);
    symtab_get_def("Product`QProduct")->attributes |= ATTR_PROTECTED;
    symtab_set_docstring("Product`QProduct",
        "Product`QProduct[f, i, imin, imax] evaluates products of factors linear "
        "in q^i (q free of i) in terms of QPochhammer: "
        "prod (1 - a q^i) = QPochhammer[a q^imin, q, imax-imin+1] for finite imax, "
        "and the infinite (a;q)_Infinity form when imax is Infinity.");
}
