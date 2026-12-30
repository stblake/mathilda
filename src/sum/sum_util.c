/* sum_util.c -- shared helpers for the Sum sub-algorithms. */

#include "sum_internal.h"
#include "sym_names.h"
#include "eval.h"
#include "expr.h"
#include "message.h"   /* mth_msg_suppress_push: quiet internal probes */
#include "core.h"      /* tc_register_unwind_counter */
#include <string.h>
#include <stdlib.h>

Expr* sum_eval(const char* head, Expr** args, size_t n) {
    Expr* call = expr_new_function(expr_new_symbol(head), args, n);
    Expr* r = evaluate(call);
    expr_free(call);
    return r;
}

Expr* sum_int(int64_t v) { return expr_new_integer(v); }

bool sum_re_positive(Expr* a) {
    mth_msg_suppress_push();
    Expr* r = sum_eval("Refine", (Expr*[]){ expr_new_function(expr_new_symbol(SYM_Greater),
                  (Expr*[]){ expr_new_function(expr_new_symbol(SYM_Re), (Expr*[]){ expr_copy(a) }, 1),
                             sum_int(0) }, 2) }, 1);
    mth_msg_suppress_pop();
    bool yes = r && r->type == EXPR_SYMBOL && r->data.symbol.name == SYM_True;
    if (r) expr_free(r);
    return yes;
}

Expr* sum_subst(Expr* e, Expr* var, Expr* val) {
    Expr* rule = expr_new_function(expr_new_symbol(SYM_Rule),
                    (Expr*[]){ expr_copy(var), expr_copy(val) }, 2);
    Expr* args[2] = { expr_copy(e), rule };
    return sum_eval("ReplaceAll", args, 2);
}

Expr* sum_factor(Expr* e) {
    Expr* arg[1] = { expr_copy(e) };
    Expr* r = sum_eval("Factor", arg, 1);
    /* If Factor came back unevaluated (head Factor), keep the input form. */
    if (r && r->type == EXPR_FUNCTION
          && r->data.function.head->type == EXPR_SYMBOL
          && r->data.function.head->data.symbol.name == SYM_Factor) {
        expr_free(r);
        return expr_copy(e);
    }
    return r;
}

bool sum_free_of(Expr* e, Expr* var) {
    Expr* args[2] = { expr_copy(e), expr_copy(var) };
    Expr* r = sum_eval("FreeQ", args, 2);
    bool yes = (r && r->type == EXPR_SYMBOL && r->data.symbol.name == SYM_True);
    if (r) expr_free(r);
    return yes;
}

Expr* sum_sub(Expr* a, Expr* b) {
    Expr* neg = expr_new_function(expr_new_symbol(SYM_Times),
                    (Expr*[]){ expr_new_integer(-1), expr_copy(b) }, 2);
    Expr* args[2] = { expr_copy(a), neg };
    return sum_eval("Plus", args, 2);
}

bool sum_stage_args(Expr* res, Expr** f, Expr** var,
                    Expr** imin, Expr** imax, bool* definite) {
    if (res->type != EXPR_FUNCTION) return false;
    size_t argc = res->data.function.arg_count;
    Expr** a = res->data.function.args;
    if (argc != 2 && argc != 4) return false;
    if (a[1]->type != EXPR_SYMBOL) return false;   /* summation var */
    *f = a[0];
    *var = a[1];
    if (argc == 4) {
        *imin = a[2];
        *imax = a[3];
        *definite = true;
    } else {
        *imin = NULL;
        *imax = NULL;
        *definite = false;
    }
    return true;
}

/* Head test on an interned name. */
static bool su_head(const Expr* e, const char* h) {
    return e && e->type == EXPR_FUNCTION && e->data.function.head
        && e->data.function.head->type == EXPR_SYMBOL
        && e->data.function.head->data.symbol.name == h;
}

/* Record the integer root of one irreducible factor b of a denominator, when
 * b is linear in var with exact numeric coefficients: b = a var + c gives
 * var = -c/a. */
static void su_linear_integer_root(Expr* b, Expr* var, int64_t* out,
                                   size_t cap, size_t* n) {
    if (*n >= cap || sum_free_of(b, var)) return;
    Expr* deg = sum_eval("Exponent", (Expr*[]){ expr_copy(b), expr_copy(var) }, 2);
    bool linear = deg && deg->type == EXPR_INTEGER && deg->data.integer == 1;
    if (deg) expr_free(deg);
    if (!linear) return;
    Expr* a = sum_eval("Coefficient", (Expr*[]){ expr_copy(b), expr_copy(var), sum_int(1) }, 3);
    Expr* c = sum_eval("Coefficient", (Expr*[]){ expr_copy(b), expr_copy(var), sum_int(0) }, 3);
    Expr* r = sum_eval("Times", (Expr*[]){ sum_int(-1), c,
                  expr_new_function(expr_new_symbol(SYM_Power), (Expr*[]){ a, sum_int(-1) }, 2) }, 3);
    if (r && r->type == EXPR_INTEGER) out[(*n)++] = r->data.integer;
    if (r) expr_free(r);
}

size_t sum_integer_poles(Expr* f, Expr* var, int64_t* out, size_t cap) {
    Expr* tg = sum_eval("Together", (Expr*[]){ expr_copy(f) }, 1);
    Expr* den = sum_eval("Denominator", (Expr*[]){ tg }, 1);
    size_t n = 0;
    if (!den || sum_free_of(den, var)) { if (den) expr_free(den); return 0; }
    Expr* fac = sum_factor(den);
    expr_free(den);
    size_t nf = su_head(fac, SYM_Times) ? fac->data.function.arg_count : 1;
    for (size_t i = 0; i < nf; i++) {
        Expr* t = su_head(fac, SYM_Times) ? fac->data.function.args[i] : fac;
        /* Any power of a linear factor vanishes where the factor does: a
         * fractional or symbolic order (k^(3/2), (2 k - 4)^s) is a candidate
         * pole too.  The caller evaluates the term there, so a candidate that
         * is no pole costs nothing. */
        if (su_head(t, SYM_Power) && t->data.function.arg_count == 2)
            t = t->data.function.args[0];
        su_linear_integer_root(t, var, out, cap, &n);
    }
    expr_free(fac);
    return n;
}

/* Solve the polynomial identity eqn == 0 (identically in var) for the
 * unknowns u[0..nu-1], in which eqn is LINEAR.  The identity is the linear
 * system "every coefficient of var vanishes" (CoefficientList), handed to
 * Solve with the unknowns named, so the summand's parameters stay parameters:
 * the solution is the generic one over the field Q(params).  This is what an
 * undetermined-coefficients ansatz (Gosper's polynomial equation, Zeilberger's
 * telescoper) needs, and it stays linear algebra however many parameters
 * there are -- SolveAlways, by contrast, solves for every symbol but var and
 * turns the linear problem into a nonlinear one (issue #150).  Returns Solve's
 * result: {} when the system is inconsistent, {{u_k -> ...}} otherwise
 * (unknowns left free are absent from the rules).  eqn is borrowed.  Quiet:
 * an under-determined system is an expected outcome of an internal probe. */
Expr* sum_solve_linear_coeffs(Expr* eqn, Expr* var, Expr** u, size_t nu) {
    Expr* cl = sum_eval("CoefficientList", (Expr*[]){ expr_copy(eqn), expr_copy(var) }, 2);
    if (!cl || cl->type != EXPR_FUNCTION
        || cl->data.function.head->type != EXPR_SYMBOL
        || cl->data.function.head->data.symbol.name != SYM_List) {
        if (cl) expr_free(cl);
        return expr_new_function(expr_new_symbol(SYM_List), NULL, 0);
    }
    size_t ne = cl->data.function.arg_count;
    Expr** eqs = malloc(sizeof(Expr*) * (ne ? ne : 1));
    size_t w = 0;
    for (size_t i = 0; i < ne; i++) {
        Expr* c = cl->data.function.args[i];
        if (c->type == EXPR_INTEGER && c->data.integer == 0) continue;
        eqs[w++] = expr_new_function(expr_new_symbol(SYM_Equal),
                       (Expr*[]){ expr_copy(c), expr_new_integer(0) }, 2);
    }
    expr_free(cl);
    if (w == 0) {   /* identically satisfied: every unknown free */
        free(eqs);
        return expr_new_function(expr_new_symbol(SYM_List),
                   (Expr*[]){ expr_new_function(expr_new_symbol(SYM_List), NULL, 0) }, 1);
    }
    Expr* eql = expr_new_function(expr_new_symbol(SYM_List), eqs, w);
    free(eqs);
    Expr** uv = malloc(sizeof(Expr*) * (nu ? nu : 1));
    for (size_t k = 0; k < nu; k++) uv[k] = expr_copy(u[k]);
    Expr* ul = expr_new_function(expr_new_symbol(SYM_List), uv, nu);
    free(uv);
    Expr* solve = expr_new_function(expr_new_symbol(SYM_Solve), (Expr*[]){ eql, ul }, 2);
    return sum_eval("Quiet", (Expr*[]){ solve }, 1);
}

static bool su_singular(const Expr* e) {
    if (!e) return true;
    if (e->type == EXPR_SYMBOL)
        return e->data.symbol.name == SYM_Indeterminate || e->data.symbol.name == SYM_ComplexInfinity;
    if (e->type != EXPR_FUNCTION) return false;
    if (su_head(e, SYM_DirectedInfinity)) return true;
    if (su_singular(e->data.function.head)) return true;
    for (size_t i = 0; i < e->data.function.arg_count; i++)
        if (su_singular(e->data.function.args[i])) return true;
    return false;
}

/* a == b exactly?  Together first (rational in the parameters: the common
 * case, and decisive), then PossibleZeroQ for transcendental constants. */
static bool su_equal(Expr* a, Expr* b) {
    Expr* d = sum_eval("Together", (Expr*[]){ sum_sub(a, b) }, 1);
    bool z = d && d->type == EXPR_INTEGER && d->data.integer == 0;
    if (!z && d && !su_singular(d)) {
        Expr* pz = sum_eval("PossibleZeroQ", (Expr*[]){ expr_copy(d) }, 1);
        z = pz && pz->type == EXPR_SYMBOL && pz->data.symbol.name == SYM_True;
        if (pz) expr_free(pz);
    }
    if (d) expr_free(d);
    return z;
}

#define SU_VERIFY_POINTS 6     /* nonempty integer instances examined */
#define SU_VERIFY_TAIL   3     /* the largest ones must all agree */

/* Collect, once each and at most SU_MAX_PARAMS, the symbols other than var
 * and nsym that occur in an argument of a Binomial / Factorial / Gamma /
 * Pochhammer in e: parameters that are integers by nature, at whose integer
 * values a closed form "for generic m" is most often wrong. */
#define SU_MAX_PARAMS 3
static void su_collect_symbols(const Expr* e, const Expr* var, const Expr* nsym,
                               const Expr** out, size_t* n) {
    if (!e || *n >= SU_MAX_PARAMS) return;
    if (e->type == EXPR_SYMBOL) {
        if (e->data.symbol.name == var->data.symbol.name ||
            e->data.symbol.name == nsym->data.symbol.name) return;
        Expr* nq = sum_eval("NumericQ", (Expr*[]){ expr_copy((Expr*)e) }, 1);
        bool numeric = nq && nq->type == EXPR_SYMBOL && nq->data.symbol.name == SYM_True;
        if (nq) expr_free(nq);
        if (numeric) return;
        for (size_t i = 0; i < *n; i++)
            if (out[i]->data.symbol.name == e->data.symbol.name) return;
        out[(*n)++] = e;
        return;
    }
    if (e->type != EXPR_FUNCTION) return;
    for (size_t i = 0; i < e->data.function.arg_count; i++)
        su_collect_symbols(e->data.function.args[i], var, nsym, out, n);
}

static void su_collect_combinatorial_params(const Expr* e, const Expr* var, const Expr* nsym,
                                            const Expr** out, size_t* n) {
    if (!e || e->type != EXPR_FUNCTION) return;
    if (su_head(e, SYM_Binomial) || su_head(e, SYM_Factorial) || su_head(e, SYM_Gamma) ||
        (e->data.function.head->type == EXPR_SYMBOL &&
         strcmp(e->data.function.head->data.symbol.name, "Pochhammer") == 0)) {
        for (size_t i = 0; i < e->data.function.arg_count; i++)
            su_collect_symbols(e->data.function.args[i], var, nsym, out, n);
    }
    for (size_t i = 0; i < e->data.function.arg_count; i++)
        su_collect_combinatorial_params(e->data.function.args[i], var, nsym, out, n);
}

/* The check behind sum_verify_at_integers.  When patch is non-NULL, a finite
 * mismatch below the verified tail is not a rejection: *patch receives the
 * correction Sum (s(v) - cf(v)) KroneckerDelta[nsym, v] over those points
 * (NULL when there are none), so cf + *patch is right at every index. */
static bool su_verify_core(Expr* cf, Expr* f, Expr* var, Expr* imin, Expr* imax,
                           Expr* nsym, Expr** patch) {
    if (patch) *patch = NULL;
    if (!cf || !nsym || nsym->type != EXPR_SYMBOL) return false;
    int verdict[SU_VERIFY_POINTS];   /* 1 match, 0 mismatch, -1 cf singular */
    Expr* corr[SU_VERIFY_POINTS];
    int np = 0;
    mth_msg_suppress_push();
    for (int64_t v = 0; v < 64 && np < SU_VERIFY_POINTS; v++) {
        Expr* ve = sum_int(v);
        Expr* lo = sum_subst(imin, nsym, ve);
        Expr* hi = sum_subst(imax, nsym, ve);
        bool ok = lo->type == EXPR_INTEGER && hi->type == EXPR_INTEGER
                  && hi->data.integer >= lo->data.integer
                  && hi->data.integer - lo->data.integer < 4096;
        if (ok) {
            Expr* fv = sum_subst(f, nsym, ve);
            Expr* spec = expr_new_function(expr_new_symbol(SYM_List),
                             (Expr*[]){ expr_copy(var), expr_copy(lo), expr_copy(hi) }, 3);
            Expr* sv = sum_eval("Sum", (Expr*[]){ fv, spec }, 2);
            Expr* cv = sum_subst(cf, nsym, ve);
            corr[np] = NULL;
            if (su_singular(cv)) verdict[np++] = -1;
            else if (su_singular(sv) || su_head(sv, SYM_Sum)) verdict[np++] = -1;
            else if (su_equal(cv, sv)) verdict[np++] = 1;
            else {
                /* (s(v) - cf(v)) KroneckerDelta[nsym, v] */
                corr[np] = sum_eval("Times", (Expr*[]){ sum_sub(sv, cv),
                               sum_eval("KroneckerDelta", (Expr*[]){ expr_copy(nsym), sum_int(v) }, 2) }, 2);
                verdict[np++] = 0;
            }
            expr_free(sv); expr_free(cv);
        }
        expr_free(lo); expr_free(hi); expr_free(ve);
    }
    mth_msg_suppress_pop();
    bool ok = np >= SU_VERIFY_TAIL;
    int matches = 0;
    for (int i = 0; i < np; i++) if (verdict[i] == 1) matches++;
    for (int i = (np >= SU_VERIFY_TAIL ? np - SU_VERIFY_TAIL : 0); i < np && ok; i++)
        if (verdict[i] != 1) ok = false;
    if (ok && matches < SU_VERIFY_TAIL) ok = false;
    /* A FINITE value that disagrees with the enumeration below the tail is a
     * wrong answer there -- not a generic form's removable edge (those are
     * singular, verdict -1, and stay allowed).  Sum[Binomial[2 n, 2 k], {k,
     * 0, n}] = 2^(2 n - 1) is 1/2 at n = 0, where the sum is 1 (review W12);
     * Zeilberger's 0 for Sum[Binomial[n, k] (-1)^k k^2, {k, 0, n}] is wrong
     * at n = 1, 2 (review W9).  Rejected -- or, when the caller asks, patched
     * with KroneckerDelta terms at exactly those indices. */
    Expr* acc = NULL;
    for (int i = 0; i < np; i++) {
        if (verdict[i] != 0) continue;
        if (!ok || !patch) { ok = false; expr_free(corr[i]); continue; }
        acc = acc ? sum_eval("Plus", (Expr*[]){ acc, corr[i] }, 2) : corr[i];
    }
    if (!ok && acc) { expr_free(acc); acc = NULL; }
    if (patch) *patch = acc;
    else if (acc) expr_free(acc);
    return ok;
}

/* >0 while su_verify_params re-verifies at integer parameters (no nesting).
 * Registered with TimeConstrained (sum_util_init): a timeout jump past the
 * decrement left parameter verification off for the session. */
static int su_verify_depth = 0;

void sum_util_init(void) {
    tc_register_unwind_counter(&su_verify_depth);
}

static bool su_verify_params(Expr* cf, Expr* f, Expr* var, Expr* imin, Expr* imax,
                             Expr* nsym) {
    if (su_verify_depth > 0 || var->type != EXPR_SYMBOL) return true;
    /* The closed form must also hold at integer values of the summand's
     * combinatorial parameters (Binomial[k, m]'s m): Zeilberger's
     * Sin[m Pi]/((m - n) Pi) for Sum[Binomial[n, k] Binomial[k, m] (-1)^k,
     * {k, 0, n}] is right for generic m only -- at m = 2 it reads 0 for every
     * n, where the sum is (-1)^m KroneckerDelta[n, m] (review W9). */
    const Expr* ps[SU_MAX_PARAMS];
    size_t npar = 0;
    su_collect_combinatorial_params(f, var, nsym, ps, &npar);
    bool ok = true;
    su_verify_depth++;
    for (size_t i = 0; i < npar && ok; i++) {
        for (int64_t c = 3; c <= 4 && ok; c++) {
            Expr* cv = sum_int(c);
            Expr* cf2 = sum_subst(cf, (Expr*)ps[i], cv);
            Expr* f2 = sum_subst(f, (Expr*)ps[i], cv);
            Expr* lo2 = sum_subst(imin, (Expr*)ps[i], cv);
            Expr* hi2 = sum_subst(imax, (Expr*)ps[i], cv);
            expr_free(cv);
            ok = su_verify_core(cf2, f2, var, lo2, hi2, nsym, NULL);
            expr_free(cf2); expr_free(f2); expr_free(lo2); expr_free(hi2);
        }
    }
    su_verify_depth--;
    return ok;
}

bool sum_verify_at_integers(Expr* cf, Expr* f, Expr* var, Expr* imin, Expr* imax,
                            Expr* nsym) {
    if (!su_verify_core(cf, f, var, imin, imax, nsym, NULL)) return false;
    return su_verify_params(cf, f, var, imin, imax, nsym);
}

Expr* sum_verify_and_patch(Expr* cf, Expr* f, Expr* var, Expr* imin, Expr* imax,
                           Expr* nsym) {
    Expr* patch = NULL;
    if (!su_verify_core(cf, f, var, imin, imax, nsym, &patch)) {
        expr_free(cf);
        return NULL;
    }
    if (patch) cf = sum_eval("Plus", (Expr*[]){ cf, patch }, 2);
    if (!su_verify_params(cf, f, var, imin, imax, nsym)) {
        expr_free(cf);
        return NULL;
    }
    return cf;
}
