/*
 * sum_gosper.c -- Sum`Gosper: Gosper's indefinite hypergeometric summation,
 * plus the DifferenceDelta forward-difference operator.
 *
 * Given a hypergeometric term t(i) (one whose term ratio t(i+1)/t(i) is a
 * rational function of i), Gosper's algorithm finds a hypergeometric
 * antidifference F with F(i+1)-F(i) = t(i), or proves none exists.  The output
 * has the shape F = R(i) t(i) with R rational, so no new special functions are
 * needed.
 *
 *   1. r(i) = t(i+1)/t(i); require it rational (Simplify reduces factorial
 *      ratios, then Together gives num/den polynomials a, b).
 *   2. Gosper-Petkovsek normal form r = (a/b)(c(i+1)/c(i)) with
 *      gcd(a(i), b(i+h)) = 1 for all integers h >= 0, via the dispersion set
 *      (h with deg gcd(a(i), b(i+h)) > 0) and gcd peeling.
 *   3. Solve a(i) x(i+1) - b(i-1) x(i) = c(i) for a polynomial x by undetermined
 *      coefficients (SolveAlways).  No solution => t is not Gosper-summable.
 *   4. Antidifference F(i) = (b(i-1)/c(i)) x(i) t(i).
 *
 *   Sum`Gosper[f, i]              -> F(i)                 (indefinite)
 *   Sum`Gosper[f, i, imin, imax]  -> F(imax+1) - F(imin)  (definite, finite)
 */

#include "sum_internal.h"
#include "symtab.h"
#include "eval.h"
#include "expr.h"
#include "attr.h"
#include "poly.h"
#include "sym_names.h"
#include <string.h>
#include <stdlib.h>
#include <stdio.h>
#include <stdint.h>

#define GOSPER_DISPERSION_MAX 64   /* cap on dispersion-set search */

static int gosper_counter = 0;

/* ---- small polynomial helpers built on existing builtins ---- */

/* degree of e in var (expanding first). */
static int pdeg(Expr* e, Expr* var) {
    Expr* ea[1] = { expr_copy(e) };
    Expr* ex = sum_eval("Expand", ea, 1);
    int d = get_degree_poly(ex, var);
    expr_free(ex);
    return d;
}

/* e is a polynomial in var? */
static bool poly_in(Expr* e, Expr* var) {
    Expr* vars[1] = { var };
    return is_polynomial(e, vars, 1);
}

/* PolynomialGCD[a, b] */
static Expr* pgcd(Expr* a, Expr* b) {
    Expr* args[2] = { expr_copy(a), expr_copy(b) };
    return sum_eval("PolynomialGCD", args, 2);
}

/* PolynomialQuotient[a, b, var] */
static Expr* pquot(Expr* a, Expr* b, Expr* var) {
    Expr* args[3] = { expr_copy(a), expr_copy(b), expr_copy(var) };
    return sum_eval("PolynomialQuotient", args, 3);
}

/* e /. var -> var + k */
static Expr* shift_var(Expr* e, Expr* var, int k) {
    Expr* nv = expr_new_function(expr_new_symbol(SYM_Plus),
                   (Expr*[]){ expr_copy(var), sum_int(k) }, 2);
    Expr* r = sum_subst(e, var, nv);
    expr_free(nv);
    return r;
}

/*
 * True if e contains a subexpression Power[base, exp] whose exponent is not an
 * integer literal and whose base depends on var -- e.g. Sqrt[p(var)], which is
 * Power[p(var), 1/2].  For any such factor the term ratio t(var+1)/t(var) is a
 * radical, not a rational function, so t is not a hypergeometric term and
 * Gosper cannot sum it.  Rejecting it here is not merely an optimisation: the
 * Simplify in step 1 below, asked to rationalise such a term ratio, can diverge
 * (e.g. the multi-symbol quadratic radical of the Thomson-problem summand), so
 * the structural check must run *before* that Simplify is ever built.
 */
static bool has_var_radical(Expr* e, Expr* var) {
    if (!e || e->type != EXPR_FUNCTION) return false;
    Expr* head = e->data.function.head;
    size_t argc = e->data.function.arg_count;
    if (head->type == EXPR_SYMBOL && head->data.symbol.name == SYM_Power
        && argc == 2) {
        Expr* base = e->data.function.args[0];
        Expr* exp  = e->data.function.args[1];
        if (exp->type != EXPR_INTEGER && exp->type != EXPR_BIGINT
            && !sum_free_of(base, var))
            return true;
    }
    if (has_var_radical(head, var)) return true;
    for (size_t k = 0; k < argc; k++)
        if (has_var_radical(e->data.function.args[k], var)) return true;
    return false;
}

/*
 * head[args] is an "opaque indexed accessor" when `head` is a plain, wholly
 * undefined symbol -- no builtin, not Protected, no down/own values -- i.e. an
 * indexed variable like v in v[i], not a known math head.  Every head Gosper or
 * the closed-form cascade can actually carry the index through (Factorial,
 * Binomial, Gamma, Pochhammer, Power, Sin, ...) is a Protected C builtin, so
 * this never rejects a summable term, and a symbol with a definition would have
 * been evaluated away before the body reached a stage.
 */
static bool sum_head_is_opaque(Expr* head) {
    if (!head || head->type != EXPR_SYMBOL) return false;
    SymbolDef* d = symtab_lookup(head->data.symbol.name);
    if (!d) return true;                 /* never materialised: undefined */
    if (d->builtin_func) return false;   /* a C builtin head */
    if (d->attributes & ATTR_PROTECTED) return false;
    if (d->down_values || d->own_values) return false;  /* user-defined */
    return true;                         /* a plain, undefined indexed accessor */
}

/*
 * True if e contains an opaque indexed accessor whose argument depends on var,
 * e.g. v[i] on its own or nested in Cos[2 Pi v[i]].  The term ratio
 * t(var+1)/t(var) of such a summand carries unrelated opaque leaves and can
 * never be a rational function, so it is not a hypergeometric term; worse, the
 * step-1 Simplify churns combinatorially on such a transcendental body before
 * failing (measured 0.34 s for Sum[v[i]^2 - 10 Cos[2 Pi v[i]], {i,1,5}] versus
 * 0.1 ms enumerated).  Both the Gosper early-bail and the short-range cascade
 * skip (sum.c) use this -- the single site where the two share the test.
 */
bool sum_body_has_opaque_index(Expr* e, Expr* var) {
    if (!e || e->type != EXPR_FUNCTION) return false;
    if (sum_head_is_opaque(e->data.function.head)) {
        for (size_t k = 0; k < e->data.function.arg_count; k++)
            if (!sum_free_of(e->data.function.args[k], var)) return true;
    }
    if (sum_body_has_opaque_index(e->data.function.head, var)) return true;
    for (size_t k = 0; k < e->data.function.arg_count; k++)
        if (sum_body_has_opaque_index(e->data.function.args[k], var)) return true;
    return false;
}

/*
 * Gosper's algorithm.  Returns the indefinite antidifference F(var) such that
 * F(var+1) - F(var) = t(var), or NULL if t is not a hypergeometric term or not
 * Gosper-summable.
 */
static Expr* gosper_antidiff(Expr* t, Expr* var, Expr* bsyms) {
    /* A var-dependent radical gives an irrational term ratio, so t cannot be a
     * hypergeometric term.  Bail before the step-1 Simplify, which can diverge
     * on such radicals. */
    if (has_var_radical(t, var)) return NULL;

    /* Likewise an opaque indexed accessor (v[i] for an undefined v): no rational
     * term ratio exists, and the step-1 Simplify churns on such a body.  Bail
     * first, like the radical case. */
    if (sum_body_has_opaque_index(t, var)) return NULL;

    /* 1. term ratio r = t(var+1)/t(var), reduced to a rational function. */
    Expr* tshift = shift_var(t, var, 1);
    Expr* ratio_raw = expr_new_function(expr_new_symbol(SYM_Times),
                          (Expr*[]){ tshift,
                                     expr_new_function(expr_new_symbol(SYM_Power),
                                         (Expr*[]){ expr_copy(t), sum_int(-1) }, 2) }, 2);
    Expr* sarg[1] = { ratio_raw };
    Expr* simp = sum_eval("Simplify", sarg, 1);
    Expr* targ[1] = { simp };
    Expr* ratio = sum_eval("Together", targ, 1);

    Expr* na[1] = { expr_copy(ratio) };
    Expr* num = sum_eval("Numerator", na, 1);
    Expr* dna[1] = { expr_copy(ratio) };
    Expr* den = sum_eval("Denominator", dna, 1);

    if (!poly_in(num, var) || !poly_in(den, var)) {
        expr_free(num); expr_free(den); expr_free(ratio);
        return NULL;
    }

    /* 2. Gosper-Petkovsek normal form.  a, b, c polynomials. */
    Expr* a = num;            /* takes ownership */
    Expr* b = den;
    Expr* c = sum_int(1);
    Expr* f0 = expr_copy(a);
    Expr* g0 = expr_copy(b);

    int Z[GOSPER_DISPERSION_MAX];
    int zc = 0;
    for (int h = 1; h <= GOSPER_DISPERSION_MAX; h++) {
        Expr* g0h = shift_var(g0, var, h);
        Expr* s = pgcd(f0, g0h);
        if (pdeg(s, var) > 0) Z[zc++] = h;
        expr_free(g0h); expr_free(s);
    }
    expr_free(f0); expr_free(g0);

    for (int zi = 0; zi < zc; zi++) {
        int h = Z[zi];
        Expr* bh = shift_var(b, var, h);
        Expr* s = pgcd(a, bh);
        expr_free(bh);
        if (pdeg(s, var) <= 0) { expr_free(s); continue; }

        Expr* a2 = pquot(a, s, var);
        expr_free(a); a = a2;

        Expr* sh = shift_var(s, var, -h);
        Expr* b2 = pquot(b, sh, var);
        expr_free(sh);
        expr_free(b); b = b2;

        for (int i = 1; i <= h; i++) {
            Expr* si = shift_var(s, var, -i);
            Expr* tc = expr_new_function(expr_new_symbol(SYM_Times),
                           (Expr*[]){ c, si }, 2);
            c = evaluate(tc);
            expr_free(tc);
        }
        expr_free(s);
    }

    /* 3. Solve a(var) x(var+1) - b(var-1) x(var) = c(var) for polynomial x. */
    Expr* bb = shift_var(b, var, -1);          /* b(var-1) */
    int da = pdeg(a, var), db = pdeg(b, var), dc = pdeg(c, var);
    int Dmax = dc + (da > db ? da : db) + 2;
    if (Dmax < 0) Dmax = 0;

    Expr* x_sol = NULL;
    int id = ++gosper_counter;

    for (int d = 0; d <= Dmax && !x_sol; d++) {
        /* x = sum_{k=0}^{d} u_k var^k with fresh coefficient symbols. */
        char name[64];
        Expr** csym = malloc(sizeof(Expr*) * (d + 1));
        Expr** xt = malloc(sizeof(Expr*) * (d + 1));
        for (int k = 0; k <= d; k++) {
            snprintf(name, sizeof name, "Sum`gx`%d`%d", id, k);
            csym[k] = expr_new_symbol(name);
            Expr* pw = expr_new_function(expr_new_symbol(SYM_Power),
                           (Expr*[]){ expr_copy(var), sum_int(k) }, 2);
            xt[k] = expr_new_function(expr_new_symbol(SYM_Times),
                        (Expr*[]){ expr_copy(csym[k]), pw }, 2);
        }
        Expr** xa = malloc(sizeof(Expr*) * (d + 1));
        for (int k = 0; k <= d; k++) xa[k] = expr_copy(xt[k]);
        Expr* x = expr_new_function(expr_new_symbol(SYM_Plus), xa, d + 1);
        free(xa);
        for (int k = 0; k <= d; k++) expr_free(xt[k]);
        free(xt);

        /* eqn = a*x(var+1) - bb*x - c */
        Expr* xshift = shift_var(x, var, 1);
        Expr* term1 = expr_new_function(expr_new_symbol(SYM_Times),
                          (Expr*[]){ expr_copy(a), xshift }, 2);
        Expr* term2 = expr_new_function(expr_new_symbol(SYM_Times),
                          (Expr*[]){ sum_int(-1), expr_copy(bb), expr_copy(x) }, 3);
        Expr* term3 = expr_new_function(expr_new_symbol(SYM_Times),
                          (Expr*[]){ sum_int(-1), expr_copy(c) }, 2);
        Expr* eqraw = expr_new_function(expr_new_symbol(SYM_Plus),
                          (Expr*[]){ term1, term2, term3 }, 3);
        Expr* eea[1] = { eqraw };
        Expr* eqn = sum_eval("Expand", eea, 1);
        /* The ansatz is LINEAR in the unknown coefficients u_k, so the
         * identity in var is the linear system "every coefficient of var
         * vanishes", solved for the u_k ONLY (sum_solve_linear_coeffs).  It
         * used to go to SolveAlways, which solves for every symbol but var --
         * the summand's parameters too -- turning a linear problem into a
         * nonlinear Groebner basis computation in u_k, n, p, q, ...: issue
         * #150, Sum[Binomial[n, k] p^k q^(n - k), {k, 0, n}], spent 30 s
         * there (10 s on the degree-3 ansatz alone, growing with every extra
         * parameter) only to find the term not Gosper-summable. */
        Expr* sol = sum_solve_linear_coeffs(eqn, var, csym, (size_t)(d + 1));
        expr_free(eqn);

        bool solved = false;
        if (sol->type == EXPR_FUNCTION
            && sol->data.function.head->type == EXPR_SYMBOL
            && sol->data.function.head->data.symbol.name == SYM_List
            && sol->data.function.arg_count >= 1) {
            Expr* rules = sol->data.function.args[0];
            /* Only the coefficients are solved for, so a rule can never pin a
             * parameter of the summand (SolveAlways once returned x -> -1 for
             * Binomial[3, k] x^k: an antidifference valid at x = -1 alone).
             * The check stays as a cheap invariant. */
            bool coeffs_only = rules->type == EXPR_FUNCTION;
            for (size_t ri = 0; coeffs_only && ri < rules->data.function.arg_count; ri++) {
                Expr* rl = rules->data.function.args[ri];
                Expr* lhs = (rl->type == EXPR_FUNCTION && rl->data.function.arg_count == 2)
                                ? rl->data.function.args[0] : NULL;
                bool hit = false;
                for (int k = 0; lhs && k <= d && !hit; k++) hit = expr_eq(lhs, csym[k]);
                coeffs_only = hit;
                /* A coefficient over a symbolic denominator in a BOUND
                 * symbol (-1/n for {k, 0, n}) is valid for generic n only,
                 * and n ranges over the integers, where the antidifference
                 * then fails (Sum[(-1)^k Binomial[n, k], {k, 0, n}] read 0 at
                 * n = 0).  Decline.  A denominator in another parameter
                 * (1/(m + 1) for Binomial[k, m]) is the generic answer every
                 * closed form in m is (Binomial[n + 1, m + 1]), and is kept;
                 * so is any denominator of an indefinite sum (bsyms NULL). */
                if (coeffs_only) {
                    Expr* ta[1] = { expr_copy(rl->data.function.args[1]) };
                    Expr* tg = sum_eval("Together", ta, 1);
                    Expr* da[1] = { tg };
                    Expr* den = sum_eval("Denominator", da, 1);
                    if (!expr_is_numeric_like(den) && bsyms) {
                        for (size_t bi = 0; bi < bsyms->data.function.arg_count; bi++)
                            if (!sum_free_of(den, bsyms->data.function.args[bi]))
                                coeffs_only = false;
                    }
                    expr_free(den);
                }
            }
            if (coeffs_only
                && rules->data.function.arg_count >= 1) {
                /* apply the solution, then zero any free coefficients. */
                Expr* ra[2] = { expr_copy(x), expr_copy(rules) };
                Expr* xr = sum_eval("ReplaceAll", ra, 2);
                /* zero leftovers */
                Expr** zr = malloc(sizeof(Expr*) * (d + 1));
                for (int k = 0; k <= d; k++)
                    zr[k] = expr_new_function(expr_new_symbol(SYM_Rule),
                                (Expr*[]){ expr_copy(csym[k]), sum_int(0) }, 2);
                Expr* zrl = expr_new_function(expr_new_symbol(SYM_List), zr, d + 1);
                free(zr);
                Expr* za[2] = { xr, zrl };
                x_sol = sum_eval("ReplaceAll", za, 2);
                solved = true;
            }
        }
        expr_free(sol);
        expr_free(x);
        for (int k = 0; k <= d; k++) expr_free(csym[k]);
        free(csym);
        (void)solved;
    }

    Expr* result = NULL;
    if (x_sol) {
        /* 4. F = R t with R = b(var-1) x / c, cleaned with Cancel. */
        Expr* Rcoef = expr_new_function(expr_new_symbol(SYM_Times),
                          (Expr*[]){ expr_copy(bb), x_sol,
                                     expr_new_function(expr_new_symbol(SYM_Power),
                                         (Expr*[]){ expr_copy(c), sum_int(-1) }, 2) }, 3);
        /* Certificate: F(var+1) - F(var) == t  <=>  R(var+1) r - R - 1 == 0, a
         * rational-function identity in var (r the term ratio) -- exact, and
         * cheap.  A failed check is a decline, never an answer. */
        Expr* Rsh = shift_var(Rcoef, var, 1);
        Expr* cert = expr_new_function(expr_new_symbol(SYM_Plus),
                         (Expr*[]){ expr_new_function(expr_new_symbol(SYM_Times),
                                        (Expr*[]){ Rsh, expr_copy(ratio) }, 2),
                                    expr_new_function(expr_new_symbol(SYM_Times),
                                        (Expr*[]){ sum_int(-1), expr_copy(Rcoef) }, 2),
                                    sum_int(-1) }, 3);
        Expr* cta[1] = { cert };
        Expr* cz = sum_eval("Together", cta, 1);
        bool certified = cz->type == EXPR_INTEGER && cz->data.integer == 0;
        expr_free(cz);
        if (!certified) {
            expr_free(Rcoef);
            expr_free(ratio); expr_free(bb);
            expr_free(a); expr_free(b); expr_free(c);
            return NULL;
        }
        Expr* Fraw = expr_new_function(expr_new_symbol(SYM_Times),
                         (Expr*[]){ Rcoef, expr_copy(t) }, 2);
        Expr* F = evaluate(Fraw);
        expr_free(Fraw);
        Expr* ca[1] = { F };
        result = sum_eval("Cancel", ca, 1);
    }

    expr_free(ratio); expr_free(bb);
    expr_free(a); expr_free(b); expr_free(c);
    return result;
}

Expr* builtin_sum_gosper(Expr* res) {
    Expr *f, *var, *imin, *imax;
    bool definite;
    if (!sum_stage_args(res, &f, &var, &imin, &imax, &definite)) return NULL;

    if (definite && imax->type == EXPR_SYMBOL && imax->data.symbol.name == SYM_Infinity)
        return NULL;

    /* the symbols of the bounds (an integer range): see the denominator
     * test in gosper_antidiff */
    Expr* bsyms = NULL;
    if (definite) {
        Expr* bl = expr_new_function(expr_new_symbol(SYM_List),
                       (Expr*[]){ expr_copy(imin), expr_copy(imax) }, 2);
        bsyms = sum_eval("Variables", (Expr*[]){ bl }, 1);
        if (bsyms->type != EXPR_FUNCTION) { expr_free(bsyms); bsyms = NULL; }
    }
    Expr* F = gosper_antidiff(f, var, bsyms);
    if (bsyms) expr_free(bsyms);
    if (!F) return NULL;
    /* Present the antidifference with its Binomial contracted:
     * (k - m)/(m + 1) Binomial[k, m] is Binomial[k, m + 1], so the hockey
     * stick Sum[Binomial[k, m], {k, 0, n}] reads Binomial[1 + n, 1 + m] -
     * Binomial[0, 1 + m] (both terms exact for every m), not the expanded
     * ((1 + n - m) Binomial[1 + n, m] + m Binomial[0, m])/(1 + m), which is
     * 0/0 at m = -1 (review S-W8). */
    {
        Expr* Fc = sum_binomial_contract(F);
        expr_free(F);
        F = Fc;
    }

    if (!definite) return F;

    /* Definite: F(imax+1) - F(imin), cleaned with Cancel. */
    Expr* up = expr_new_function(expr_new_symbol(SYM_Plus),
                   (Expr*[]){ expr_copy(imax), sum_int(1) }, 2);
    Expr* Fhi = sum_subst(F, var, up);
    Expr* Flo = sum_subst(F, var, imin);
    expr_free(up);
    expr_free(F);
    Expr* diff = sum_sub(Fhi, Flo);
    expr_free(Fhi); expr_free(Flo);
    Expr* ca[1] = { diff };
    return sum_eval("Cancel", ca, 1);
}

/* ---- DifferenceDelta[f, i] = (f /. i -> i+1) - f ---- */
Expr* builtin_differencedelta(Expr* res) {
    /* DifferenceDelta#3: DifferenceDelta[f, i, j, ...] differences in i, then
     * in j, ... -- DifferenceDelta[i^2 j^2, i, j] is (1 + 2 i)(1 + 2 j),
     * expanded. */
    if (res->type == EXPR_FUNCTION && res->data.function.arg_count > 2) {
        size_t n = res->data.function.arg_count;
        Expr* cur = expr_copy(res->data.function.args[0]);
        for (size_t k = 1; k < n; k++) {
            Expr* call = expr_new_function(expr_new_symbol("DifferenceDelta"),
                             (Expr*[]){ cur, expr_copy(res->data.function.args[k]) }, 2);
            Expr* r = builtin_differencedelta(call);
            if (!r) { expr_free(call); return NULL; }
            expr_free(call);
            cur = r;
        }
        return cur;
    }
    if (res->type != EXPR_FUNCTION || res->data.function.arg_count != 2)
        return NULL;
    Expr* f   = res->data.function.args[0];
    Expr* var = res->data.function.args[1];
    /* DifferenceDelta[f, {i, n}] and {i, n, h}: the n-th forward difference
     * with step h (default 1), Delta applied n times (audit
     * DifferenceDelta#1): DifferenceDelta[i^3, {i, 2}] is 6 + 6 i. */
    if (var->type == EXPR_FUNCTION && var->data.function.head->type == EXPR_SYMBOL &&
        var->data.function.head->data.symbol.name == SYM_List &&
        (var->data.function.arg_count == 2 || var->data.function.arg_count == 3) &&
        var->data.function.args[0]->type == EXPR_SYMBOL &&
        var->data.function.args[1]->type == EXPR_INTEGER &&
        var->data.function.args[1]->data.integer >= 0 &&
        var->data.function.args[1]->data.integer <= 1000) {
        Expr* v = var->data.function.args[0];
        Expr* h = (var->data.function.arg_count == 3) ? var->data.function.args[2] : NULL;
        int64_t n = var->data.function.args[1]->data.integer;
        Expr* cur = expr_copy(f);
        for (int64_t k = 0; k < n; k++) {
            Expr* sh;
            if (h) {
                Expr* step = expr_new_function(expr_new_symbol(SYM_Plus),
                                 (Expr*[]){ expr_copy(v), expr_copy(h) }, 2);
                Expr* rule = expr_new_function(expr_new_symbol(SYM_Rule),
                                 (Expr*[]){ expr_copy(v), step }, 2);
                Expr* ra[2] = { expr_copy(cur), rule };
                sh = sum_eval("ReplaceAll", ra, 2);
            } else {
                sh = shift_var(cur, v, 1);
            }
            Expr* d = sum_sub(sh, cur);
            expr_free(sh);
            expr_free(cur);
            Expr* ea[1] = { d };
            cur = sum_eval("Expand", ea, 1);
        }
        return cur;
    }
    if (var->type != EXPR_SYMBOL) return NULL;

    Expr* shifted = shift_var(f, var, 1);
    Expr* diff = sum_sub(shifted, f);
    expr_free(shifted);
    Expr* ea[1] = { diff };
    return sum_eval("Expand", ea, 1);
}

void sum_gosper_init(void) {
    symtab_add_builtin("Sum`Gosper", builtin_sum_gosper);
    symtab_get_def("Sum`Gosper")->attributes |= ATTR_PROTECTED;
    symtab_set_docstring("Sum`Gosper",
        "Sum`Gosper[f, i] gives the indefinite sum of a hypergeometric term f "
        "in i via Gosper's algorithm; Sum`Gosper[f, i, imin, imax] gives the "
        "finite definite sum. Returns unevaluated if f is not a hypergeometric "
        "term or is not Gosper-summable.");

    symtab_add_builtin("DifferenceDelta", builtin_differencedelta);
    symtab_get_def("DifferenceDelta")->attributes |= ATTR_PROTECTED;
    symtab_set_docstring("DifferenceDelta",
        "DifferenceDelta[f, i] gives the forward difference (f /. i -> i+1) - f, "
        "the discrete analogue of D. It is the left inverse of indefinite Sum.");
}
