/* risch_structure.c — the Risch structure theorems (Bronstein §9.3).
 *
 * See risch_structure.h.  The Q-span decision (risch_rational_span) sets up the
 * identity theta == Sum c_i g_i with fresh constant unknowns c_i and hands the
 * coefficient-matching to SolveAlways (which is RowReduce/FLINT-backed); a
 * rational solution certifies membership, its absence certifies independence.
 * The structure-theorem front-ends build the monomial generators (Dt_i for a
 * logarithm, Dt_i/t_i for an exponential) and the target (Da/a or Db) and defer
 * to the span decision.
 */

#include "risch_structure.h"
#include "sym_names.h"

#include "expr.h"
#include "eval.h"
#include "symtab.h"
#include "attr.h"
#include "sym_intern.h"
#include "arithmetic.h"
#include "risch_field.h"
#include "risch_util.h"
#include "context.h"

#include <stdio.h>
#include <stdlib.h>
#include <string.h>

/* ------------------------------------------------------------------ */
/* Evaluation helpers.                                                 */
/* ------------------------------------------------------------------ */

static Expr* rs_cp(const Expr* e) { return expr_copy((Expr*)e); }
static Expr* rs_eval_adopt(Expr* call) {
    Expr* r = evaluate(call);
    expr_free(call);
    return r;
}
static Expr* rs_fn(const char* head, Expr** args, size_t n) {
    return rs_eval_adopt(expr_new_function(expr_new_symbol(head), args, n));
}
static Expr* rs_call1(const char* head, Expr* a) { return rs_fn(head, (Expr*[]){ a }, 1); }
static Expr* rs_call2(const char* head, Expr* a, Expr* b) { return rs_fn(head, (Expr*[]){ a, b }, 2); }
static Expr* rs_times(Expr* a, Expr* b) {
    return expr_new_function(expr_new_symbol(SYM_Times), (Expr*[]){ a, b }, 2);
}
static Expr* rs_pow(Expr* a, long n) {
    return expr_new_function(expr_new_symbol(SYM_Power), (Expr*[]){ a, expr_new_integer(n) }, 2);
}

/* True iff e is a rational-number constant (Integer, BigInt, or Rational[p,q]). */
/* An explicit algebraic number: integers, rationals, Complex of those, and
 * Plus / Times / Power with a rational exponent / Root[poly &, k] over them. */
static bool rs_is_algebraic_number(const Expr* e) {
    if (!e) return false;
    if (e->type == EXPR_INTEGER || e->type == EXPR_BIGINT) return true;
    if (e->type != EXPR_FUNCTION || e->data.function.head->type != EXPR_SYMBOL) return false;
    const char* h = e->data.function.head->data.symbol.name;
    size_t n = e->data.function.arg_count;
    if (h == intern_symbol("Rational") || h == intern_symbol("Complex")) {
        for (size_t i = 0; i < n; i++)
            if (!rs_is_algebraic_number(e->data.function.args[i])) return false;
        return true;
    }
    if (h == intern_symbol("Root")) return true;   /* Root[f &, k]: algebraic by construction */
    if (h == intern_symbol("Power") && n == 2) {
        const Expr* ex = e->data.function.args[1];
        bool ratexp = ex->type == EXPR_INTEGER || ex->type == EXPR_BIGINT
            || (ex->type == EXPR_FUNCTION && ex->data.function.head->type == EXPR_SYMBOL
                && ex->data.function.head->data.symbol.name == intern_symbol("Rational"));
        return ratexp && rs_is_algebraic_number(e->data.function.args[0]);
    }
    if (h == intern_symbol("Plus") || h == intern_symbol("Times")) {
        for (size_t i = 0; i < n; i++)
            if (!rs_is_algebraic_number(e->data.function.args[i])) return false;
        return true;
    }
    return false;
}

static bool rs_is_rational(const Expr* e) {
    if (!e) return false;
    if (e->type == EXPR_INTEGER || e->type == EXPR_BIGINT) return true;
    return e->type == EXPR_FUNCTION &&
           e->data.function.head->type == EXPR_SYMBOL &&
           e->data.function.head->data.symbol.name == intern_symbol("Rational");
}
/* True iff e is the structural integer 0. */
static bool rs_is_zero(const Expr* e) {
    return e && e->type == EXPR_INTEGER && e->data.integer == 0;
}
static bool rs_is_list(const Expr* e) {
    return e && e->type == EXPR_FUNCTION &&
           e->data.function.head->type == EXPR_SYMBOL &&
           e->data.function.head->data.symbol.name == intern_symbol("List");
}

/* Symbolic parameters: rt_collect_params (risch_util.c), shared with the
 * ansatz sites' rt_solve_ansatz. */

/* ------------------------------------------------------------------ */
/* The rational Q-span decision.                                       */
/* ------------------------------------------------------------------ */

/* The Gaussian constants of e.  Returns 1 when e carries a Complex[a, b] with
 * rational a and b, -1 when it carries a Complex of anything else (a machine
 * or MPFR part), 0 when it carries none. */
static int rs_gauss_kind(const Expr* e) {
    if (!e || e->type != EXPR_FUNCTION) return 0;
    int k = 0;
    if (e->data.function.head->type == EXPR_SYMBOL
        && e->data.function.head->data.symbol.name == intern_symbol("Complex")) {
        if (e->data.function.arg_count != 2) return -1;
        return (rs_is_rational(e->data.function.args[0])
                && rs_is_rational(e->data.function.args[1])) ? 1 : -1;
    }
    int kh = rs_gauss_kind(e->data.function.head);
    if (kh < 0) return -1;
    if (kh) k = 1;
    for (size_t i = 0; i < e->data.function.arg_count; i++) {
        int ki = rs_gauss_kind(e->data.function.args[i]);
        if (ki < 0) return -1;
        if (ki) k = 1;
    }
    return k;
}
/* True when every constant of e is real, so that iota^2 + 1 stays
 * irreducible over the field they generate: numbers, symbols (variables,
 * parameters, Pi, E), Complex (spelled with iota), and Plus / Times / Power
 * / Rational / Equal over those, a Power with a non-integer exponent only of
 * a positive rational base.  Anything else -- Sqrt[-3] = I Sqrt[3] in another
 * spelling, a Root, Log[-2], an unknown head -- is not known to be real, and
 * splitting at iota there could miss a relation. */
static bool rs_real_constants(const Expr* e) {
    if (!e || e->type != EXPR_FUNCTION) return true;
    if (e->data.function.head->type != EXPR_SYMBOL) return false;
    const char* h = e->data.function.head->data.symbol.name;
    size_t n = e->data.function.arg_count;
    if (h == intern_symbol("Complex") || h == intern_symbol("Rational")) return true;
    if (h == intern_symbol("Power") && n == 2) {
        const Expr* b = e->data.function.args[0];
        const Expr* ex = e->data.function.args[1];
        bool intexp = ex->type == EXPR_INTEGER || ex->type == EXPR_BIGINT;
        /* E^(I x): iota inside an exponent is not polynomial arithmetic */
        if (!intexp && rs_gauss_kind(ex) != 0) return false;
        if (!intexp && (b->type == EXPR_INTEGER || b->type == EXPR_BIGINT || rs_is_rational(b))) {
            Expr* pos = rs_call1("Positive", rs_cp(b));
            bool ok = pos && pos->type == EXPR_SYMBOL && pos->data.symbol.name == intern_symbol("True");
            if (pos) expr_free(pos);
            if (!ok) return false;
            return rs_real_constants(ex);
        }
        if (!intexp && b->type != EXPR_SYMBOL) {
            /* a non-integer power of a compound base is real only for a
             * positive base, which is not checked here: a variable base
             * (a tower symbol, a parameter) is the identity's business */
            return false;
        }
        return rs_real_constants(b) && rs_real_constants(ex);
    }
    if (h == intern_symbol("Plus") || h == intern_symbol("Times") || h == intern_symbol("Equal")
        || h == intern_symbol("List")) {
        for (size_t i = 0; i < n; i++)
            if (!rs_real_constants(e->data.function.args[i])) return false;
        return true;
    }
    return false;
}
/* e with every Gaussian constant Complex[a, b] spelled a + b iota (owned,
 * unevaluated). */
static Expr* rs_gauss_subst(const Expr* e, const Expr* iota) {
    if (!e || e->type != EXPR_FUNCTION) return rs_cp(e);
    if (e->data.function.head->type == EXPR_SYMBOL
        && e->data.function.head->data.symbol.name == intern_symbol("Complex")
        && e->data.function.arg_count == 2)
        return expr_new_function(expr_new_symbol(SYM_Plus), (Expr*[]){
            rs_cp(e->data.function.args[0]),
            rs_times(rs_cp(e->data.function.args[1]), rs_cp(iota)) }, 2);
    size_t n = e->data.function.arg_count;
    Expr** a = malloc((n ? n : 1) * sizeof(Expr*));
    for (size_t i = 0; i < n; i++) a[i] = rs_gauss_subst(e->data.function.args[i], iota);
    Expr* r = expr_new_function(rs_gauss_subst(e->data.function.head, iota), a, n);
    free(a);
    return r;
}

/* The coordinates of a numerator over Q(theta): num reduced modulo the
 * minimal polynomial `mod` of theta in the symbol `mv` (consumes num); NULL
 * when the remainder is not a polynomial of degree < deg mod in mv. */
static Expr* rs_mod_reduce(Expr* num, const Expr* mod, const Expr* mv) {
    if (!num) return NULL;
    Expr* r = rs_call1("Expand", rs_fn("PolynomialRemainder",
        (Expr*[]){ rs_call1("Expand", num), rs_cp(mod), rs_cp(mv) }, 3));
    if (r && rs_is_zero(r)) return r;            /* Exponent[0, mv] is -Infinity */
    Expr* pq = r ? rs_call2("PolynomialQ", rs_cp(r), rs_cp(mv)) : NULL;
    Expr* er = r ? rs_call2("Exponent", rs_cp(r), rs_cp(mv)) : NULL;
    Expr* em = rs_call2("Exponent", rs_cp(mod), rs_cp(mv));
    bool ok = pq && pq->type == EXPR_SYMBOL && pq->data.symbol.name == intern_symbol("True")
              && er && em && er->type == EXPR_INTEGER && em->type == EXPR_INTEGER
              && er->data.integer < em->data.integer;
    if (pq) expr_free(pq);
    if (er) expr_free(er);
    if (em) expr_free(em);
    if (!ok) { if (r) expr_free(r); return NULL; }
    return r;
}
/* An element of Q(theta)(vars) is zero: its numerator reduced mod `mod`. */
static bool rs_is_zero_mod(Expr* e, const Expr* mod, const Expr* mv) {   /* consumes e */
    if (!mod) { bool z = rs_is_zero(e); expr_free(e); return z; }
    Expr* r = rs_mod_reduce(rs_call1("Numerator", e), mod, mv);
    bool z = r && rs_is_zero(r);
    if (r) expr_free(r);
    return z;
}
/* The span decision proper.  `mod` (with its symbol `mv`, which the caller
 * has put among vars) is NULL, or the minimal polynomial of a primitive
 * element theta of the problem's algebraic constants, written as mv in theta
 * and the gens (rs_span_alg): every zero test is then taken modulo it. */
static Expr* rs_rational_span_core(const Expr* theta, Expr* const* gens, size_t m,
                                   const Expr* vars, bool* failed,
                                   const Expr* mod, const Expr* mv) {
    *failed = false;
    /* theta == 0 is in every span with all-zero coefficients. */
    bool theta_zero = rs_is_zero_mod(rs_call1("Together", rs_cp(theta)), mod, mv);
    if (theta_zero) {
        Expr** zs = (m ? malloc(m * sizeof(Expr*)) : NULL);
        for (size_t i = 0; i < m; i++) zs[i] = expr_new_integer(0);
        Expr* r = expr_new_function(expr_new_symbol(SYM_List), zs, m);
        free(zs);
        return r;
    }
    if (m == 0) return NULL;   /* nonzero theta cannot be an empty combination */

    /* Fresh constant unknowns c_i and the combination Sum c_i g_i. */
    Expr** cs = malloc(m * sizeof(Expr*));
    Expr** terms = malloc(m * sizeof(Expr*));
    for (size_t i = 0; i < m; i++) {
        char name[32];
        snprintf(name, sizeof name, "$RSpan$%zu", i);
        cs[i] = expr_new_symbol(name);
        terms[i] = rs_times(rs_cp(cs[i]), rs_cp(gens[i]));
    }
    Expr* sum = expr_new_function(expr_new_symbol(SYM_Plus), terms, m);
    free(terms);
    /* Clear denominators so SolveAlways sees a polynomial identity:
     * Numerator[Together[theta - Sum c_i g_i]] == 0. */
    Expr* diff = expr_new_function(expr_new_symbol(SYM_Plus),
        (Expr*[]){ rs_cp(theta),
                   expr_new_function(expr_new_symbol(SYM_Times),
                       (Expr*[]){ expr_new_integer(-1), sum }, 2) }, 2);
    /* Gaussian constants.  Matching coefficients over C(vars) finds the
     * C-span, not the Q-span: -I over {I, 1} is c_0 I + c_1 = -I, a line
     * of complex solutions whose pinned point c_1 = -I is not rational, so
     * the decision gave up (gauss-elem-27: E^(-I (1 + x)) beside E^x and
     * E^(-2 I + I x), every exponential tower over Q(i) stayed "dependent,
     * undecided").  With the constants in Q(i), spell I as a fresh symbol
     * iota: an identity in Q(i)(vars) with rational c_i holds iff the
     * numerator, reduced mod iota^2 + 1, vanishes as a polynomial in vars
     * and iota -- its iota^0 and iota^1 parts separately.  (The denominator
     * at iota = I is the original nonzero one.)  The system is then over Q,
     * its solution space is Q-defined, and an empty one is a proof. */
    Expr* iota = NULL;
    if (rs_is_list(vars) && !mod) {
        int gk = rs_gauss_kind(theta);
        for (size_t i = 0; i < m && gk >= 0; i++) {
            int g = rs_gauss_kind(gens[i]);
            if (g < 0) gk = -1; else if (g) gk = 1;
        }
        bool real = gk == 1 && rs_real_constants(theta);
        for (size_t i = 0; i < m && real; i++) real = rs_real_constants(gens[i]);
        if (real) iota = expr_new_symbol("$RSpanIota");
    }
    Expr* num;
    bool split_bad = false;   /* the reduction mod iota^2 + 1 did not come out linear */
    if (iota) {
        Expr* dg = rs_eval_adopt(rs_gauss_subst(diff, iota));
        expr_free(diff);
        Expr* nm = rs_call1("Numerator", rs_call1("Together", dg));
        Expr* mp = expr_new_function(expr_new_symbol(SYM_Plus), (Expr*[]){
            rs_pow(rs_cp(iota), 2), expr_new_integer(1) }, 2);
        num = rs_call1("Expand", rs_fn("PolynomialRemainder",
            (Expr*[]){ rs_call1("Expand", nm), mp, rs_cp(iota) }, 3));
        /* only a remainder that is a polynomial of degree <= 1 in iota is
         * the split; an empty solution set of anything else is no proof */
        Expr* pq = num ? rs_call2("PolynomialQ", rs_cp(num), rs_cp(iota)) : NULL;
        Expr* ex = num ? rs_call2("Exponent", rs_cp(num), rs_cp(iota)) : NULL;
        split_bad = !(pq && pq->type == EXPR_SYMBOL && pq->data.symbol.name == intern_symbol("True")
                      && ex && ex->type == EXPR_INTEGER && ex->data.integer <= 1);
        if (pq) expr_free(pq);
        if (ex) expr_free(ex);
        if (!num) num = expr_new_symbol(SYM_DollarFailed);
    } else {
        num = rs_call1("Numerator", rs_call1("Together", diff));
        if (mod) {
            /* the coordinates over Q(theta) vanish separately, as iota's do */
            num = rs_mod_reduce(num, mod, mv);
            if (!num) { split_bad = true; num = expr_new_symbol(SYM_DollarFailed); }
        }
    }
    Expr* eqn = expr_new_function(expr_new_symbol(SYM_Equal),
        (Expr*[]){ num, expr_new_integer(0) }, 2);   /* num == 0 */
    /* Dependent generators make the system underdetermined by design; mute the
     * Solve::svars informational message during this internal probe. */
    /* The identity must hold for ALL values of the symbolic parameters too, so
     * they join the SolveAlways variables.  The structure-theorem multipliers
     * r_i are rational NUMBERS (Bronstein Thm 9.3.x), never functions of the
     * parameters: left out of `vars`, a parameter c is solved for as one more
     * unknown beside the c_i, so E^(-c x) over E^(c x) gave the underdetermined
     * -c - r c == 0 (Solve::nsdim, "not decided") instead of r = -1, and x over
     * E^(c x) could equally have produced the bogus r = 1/c. */
    Expr* allvars = rs_cp(vars);
    bool nonrat = false;   /* a parameter outside a rational position */
    if (rs_is_list(vars)) {
        const char** ps = NULL; size_t np = 0, pcap = 0;
        rt_collect_params(theta, vars, true, &nonrat, &ps, &np, &pcap);
        for (size_t i = 0; i < m; i++)
            rt_collect_params(gens[i], vars, true, &nonrat, &ps, &np, &pcap);
        size_t ni = iota ? 1 : 0;
        if (np || ni) {
            size_t nv = vars->data.function.arg_count;
            Expr** vv = malloc((nv + np + ni) * sizeof(Expr*));
            for (size_t i = 0; i < nv; i++) vv[i] = rs_cp(vars->data.function.args[i]);
            for (size_t i = 0; i < np; i++) vv[nv + i] = expr_new_symbol(ps[i]);
            if (ni) vv[nv + np] = rs_cp(iota);
            expr_free(allvars);
            allvars = expr_new_function(expr_new_symbol(SYM_List), vv, nv + np + ni);
            free(vv);
        }
        free(ps);
    }
    if (iota) expr_free(iota);
    arith_warnings_mute_push();
    Expr* sol = rs_call2("SolveAlways", eqn, allvars);
    arith_warnings_mute_pop();

    /* sol is a List of solution-rule-lists; {} means no solution (theta != 0 so
     * it is a genuine contradiction, not the always-true degenerate case) -- the
     * only NULL that is a proof.  Anything that is not a List (SolveAlways left
     * unevaluated or gave up) is an undecided answer. */
    Expr* result = NULL;
    if (!rs_is_list(sol)) *failed = true;
    /* ...unless a parameter sits outside a rational position, where SolveAlways
     * treats Sqrt[c] / Log[c] as extra unknowns: then {} is not a proof. */
    if (rs_is_list(sol) && sol->data.function.arg_count == 0 && (nonrat || split_bad)) *failed = true;
    if (rs_is_list(sol) && sol->data.function.arg_count >= 1) {
        Expr* first = sol->data.function.args[0];   /* List of Rule[c_i, val] */
        Expr** res = malloc(m * sizeof(Expr*));
        for (size_t i = 0; i < m; i++) res[i] = NULL;
        /* `unique`: one solution, every rule binds some c_i, every c_i is
         * bound to a numeric constant free of the c's -- the solution point is
         * then the only one (the system in the c's has full rank), so a
         * non-rational value at it PROVES there is no rational relation
         * (review F9: 2 over {Sqrt[2]}, E^(Sqrt[2] u) beside E^(2 u)). */
        bool unique = sol->data.function.arg_count == 1 && rs_is_list(first) && !nonrat;
        if (rs_is_list(first)) {
            for (size_t k = 0; k < first->data.function.arg_count; k++) {
                Expr* rule = first->data.function.args[k];
                bool bound = false;
                if (rule->type == EXPR_FUNCTION &&
                    rule->data.function.head->type == EXPR_SYMBOL &&
                    rule->data.function.head->data.symbol.name == intern_symbol("Rule") &&
                    rule->data.function.arg_count == 2) {
                    Expr* lhs = rule->data.function.args[0];
                    for (size_t i = 0; i < m; i++)
                        if (lhs->type == EXPR_SYMBOL && cs[i]->type == EXPR_SYMBOL &&
                            lhs->data.symbol.name == cs[i]->data.symbol.name) {
                            res[i] = rs_cp(rule->data.function.args[1]);
                            bound = true;
                        }
                }
                if (!bound) unique = false;
            }
        }
        /* Each value must be an explicit ALGEBRAIC number (only numbers, +, x,
         * rational powers, Root): its rationality is then decidable, by
         * RootReduce to the canonical form.  A transcendental value (Pi,
         * Log[2]/Log[4] unsimplified) leaves the question open.  The
         * reduction is also applied to every algebraic value before the
         * rationality test below: (3 + 3 Sqrt[2])/(1 + Sqrt[2]) is 3, and the
         * syntactic test alone read it as irrational -- a false certificate
         * found by the hunt during development. */
        for (size_t i = 0; i < m; i++) {
            if (!res[i]) { unique = false; continue; }
            if (!rs_is_algebraic_number(res[i])) { unique = false; continue; }
            if (!rs_is_rational(res[i])) {
                Expr* rr = rs_call1("RootReduce", rs_cp(res[i]));
                if (rr && rs_is_algebraic_number(rr)) { expr_free(res[i]); res[i] = rr; }
                else { if (rr) expr_free(rr); unique = false; }
            }
        }
        /* Free parameters (unconstrained c_i) get pinned to 0; also substitute
         * any residual c_j appearing in another coefficient's value. */
        Expr** subrules = malloc(m * sizeof(Expr*));
        for (size_t i = 0; i < m; i++)
            subrules[i] = expr_new_function(expr_new_symbol(SYM_Rule),
                (Expr*[]){ rs_cp(cs[i]), expr_new_integer(0) }, 2);
        Expr* srlist = expr_new_function(expr_new_symbol(SYM_List), subrules, m);
        free(subrules);

        bool ok = true;
        for (size_t i = 0; i < m; i++) {
            if (!res[i]) res[i] = expr_new_integer(0);
            Expr* v = rs_eval_adopt(expr_new_function(expr_new_symbol(SYM_ReplaceAll),
                (Expr*[]){ res[i], rs_cp(srlist) }, 2));   /* adopts res[i] */
            res[i] = v;
            if (!rs_is_rational(res[i])) ok = false;
        }
        expr_free(srlist);
        if (ok) {
            /* Certify the relation outside the solver: theta - Sum r_i g_i must
             * cancel to the exact 0.  SolveAlways solves for every non-variable
             * atom too (Log[c] -> 0, Sin[x] -> 0) and the rules for those are
             * dropped above, so its r_i alone are not evidence. */
            Expr** ts = malloc((m + 1) * sizeof(Expr*));
            ts[0] = rs_cp(theta);
            for (size_t i = 0; i < m; i++)
                ts[i + 1] = rs_times(expr_new_integer(-1), rs_times(rs_cp(res[i]), rs_cp(gens[i])));
            Expr* chk = rs_call1("Together",
                expr_new_function(expr_new_symbol(SYM_Plus), ts, m + 1));
            free(ts);
            ok = rs_is_zero_mod(chk, mod, mv);
        }
        bool nonrat_proof = false;
        if (!ok && unique) {
            /* Certify the exact (non-rational) point before reading it as a
             * proof: theta - Sum v_i g_i must cancel to 0. */
            Expr** ts = malloc((m + 1) * sizeof(Expr*));
            ts[0] = rs_cp(theta);
            for (size_t i = 0; i < m; i++)
                ts[i + 1] = rs_times(expr_new_integer(-1), rs_times(rs_cp(res[i]), rs_cp(gens[i])));
            Expr* chk = rs_call1("Together", rs_call1("Expand",
                expr_new_function(expr_new_symbol(SYM_Plus), ts, m + 1)));
            free(ts);
            nonrat_proof = rs_is_zero_mod(chk, mod, mv);
        }
        if (ok) {
            result = expr_new_function(expr_new_symbol(SYM_List), res, m);
        } else if (nonrat_proof) {
            /* the unique relation has a non-rational coefficient: False */
            for (size_t i = 0; i < m; i++) expr_free(res[i]);
        } else {
            /* A non-rational particular solution: over a rational coefficient
             * field the affine solution space is defined over Q and its pinned
             * point is rational, so this happens only with algebraic or
             * symbolic constants, where a rational point may still exist.
             * Likewise a solution that fails the certificate above.
             * Undecided, not a proof. */
            for (size_t i = 0; i < m; i++) expr_free(res[i]);
            *failed = true;
        }
        free(res);
    }
    expr_free(sol);
    for (size_t i = 0; i < m; i++) expr_free(cs[i]);
    free(cs);
    return result;
}

/* ------------------------------------------------------------------ */
/* Algebraic constants: the span over Q(theta) (issue #288).           */
/* ------------------------------------------------------------------ */
/*
 * The iota split above makes the decision exact over Q(i): the numerator of
 * the identity, reduced modulo iota^2 + 1, must vanish coefficient-wise, a
 * system over Q.  Any other algebraic constant (Sqrt[2] in a frequency
 * E^(I Sqrt[2] x), 2^(1/3), a Root) left the system over an algebraic field,
 * where a non-unique solution's pinned point need not be rational and a "no"
 * proved nothing -- every parametric log-derivative question of an exponential
 * tower with such a frequency was undecided.  The same split works for every
 * number field: take a primitive element theta of all the constants of the
 * problem (I included), ToNumberField, write each constant as its polynomial in
 * a symbol T, and reduce the numerator modulo the minimal polynomial m(T).
 * 1, T, ..., T^(deg m - 1) are linearly independent over Q(vars), so the
 * identity holds iff every coefficient of the reduced numerator in vars and T
 * vanishes: a system over Q, whose empty solution set is a proof, whose
 * solution space is defined over Q and so has a rational pinned point.  Every
 * zero test of the decision (the final certification included) is taken
 * modulo m.
 */
/* The algebraic atoms of e: numeric radicals Power[rational, Rational] and
 * Root objects (borrowed pointers, deduplicated); *gauss when e carries a
 * non-real Complex. */
static bool rs_sym_is(const Expr* e, const char* name);
static bool rs_head_is(const Expr* e, const char* name);
static void rs_alg_atoms(const Expr* e, const Expr*** out, size_t* n, size_t* cap, bool* gauss) {
    if (!e || e->type != EXPR_FUNCTION) return;
    bool atom = false;
    if (rs_head_is(e, "Complex")) {
        if (e->data.function.arg_count == 2 && !rs_is_zero(e->data.function.args[1])) *gauss = true;
        return;
    }
    if (rs_head_is(e, "Root")) atom = true;
    else if (rs_head_is(e, "Power") && e->data.function.arg_count == 2
             && rs_is_rational(e->data.function.args[0]) && rs_head_is(e->data.function.args[1], "Rational"))
        atom = true;
    if (atom) {
        for (size_t i = 0; i < *n; i++) if (expr_eq((Expr*)(*out)[i], (Expr*)e)) return;
        if (*n == *cap) { *cap = *cap ? 2 * *cap : 4; *out = realloc(*out, *cap * sizeof(Expr*)); }
        (*out)[(*n)++] = e;
        return;
    }
    rs_alg_atoms(e->data.function.head, out, n, cap, gauss);
    for (size_t i = 0; i < e->data.function.arg_count; i++)
        rs_alg_atoms(e->data.function.args[i], out, n, cap, gauss);
}
/* e with every atom replaced by its polynomial in T and every Complex[a, b]
 * by a + b I(T) (owned, unevaluated). */
static Expr* rs_alg_subst(const Expr* e, const Expr* const* atoms, Expr* const* polys, size_t n,
                          const Expr* ipoly) {
    if (!e || e->type != EXPR_FUNCTION) return rs_cp(e);
    for (size_t i = 0; i < n; i++)
        if (expr_eq((Expr*)atoms[i], (Expr*)e)) return rs_cp(polys[i]);
    if (rs_head_is(e, "Complex") && e->data.function.arg_count == 2 && ipoly)
        return expr_new_function(expr_new_symbol(SYM_Plus), (Expr*[]){
            rs_cp(e->data.function.args[0]),
            rs_times(rs_cp(e->data.function.args[1]), rs_cp(ipoly)) }, 2);
    size_t k = e->data.function.arg_count;
    Expr** a = malloc((k ? k : 1) * sizeof(Expr*));
    for (size_t i = 0; i < k; i++) a[i] = rs_alg_subst(e->data.function.args[i], atoms, polys, n, ipoly);
    Expr* r = expr_new_function(rs_alg_subst(e->data.function.head, atoms, polys, n, ipoly), a, k);
    free(a);
    return r;
}
/* The span decision with the algebraic constants split over Q(theta); the
 * plain core when there are none, or the field cannot be built. */
static Expr* rs_span_alg(const Expr* theta, Expr* const* gens, size_t m,
                         const Expr* vars, bool* failed) {
    if (!rs_is_list(vars)) return rs_rational_span_core(theta, gens, m, vars, failed, NULL, NULL);
    const Expr** atoms = NULL; size_t na = 0, cap = 0; bool gauss = false;
    rs_alg_atoms(theta, &atoms, &na, &cap, &gauss);
    for (size_t i = 0; i < m; i++) rs_alg_atoms(gens[i], &atoms, &na, &cap, &gauss);
    if (na == 0) { free(atoms); return rs_rational_span_core(theta, gens, m, vars, failed, NULL, NULL); }
    size_t ng = na + (gauss ? 1 : 0);
    Expr** al = malloc(ng * sizeof(Expr*));
    for (size_t i = 0; i < na; i++) al[i] = rs_cp(atoms[i]);
    if (gauss) al[na] = expr_new_symbol(SYM_I);
    Expr* nf = rs_call1("ToNumberField", expr_new_function(expr_new_symbol(SYM_List), al, ng));
    free(al);
    Expr* T = expr_new_symbol("$RSpanTheta");
    Expr** polys = calloc(ng, sizeof(Expr*));
    Expr* th = NULL;
    bool ok = nf && rs_is_list(nf) && nf->data.function.arg_count == ng;
    for (size_t i = 0; ok && i < ng; i++) {
        Expr* an = nf->data.function.args[i];
        if (!rs_head_is(an, "AlgebraicNumber") || an->data.function.arg_count != 2
            || !rs_is_list(an->data.function.args[1])) { ok = false; break; }
        if (!th) th = rs_cp(an->data.function.args[0]);
        else if (!expr_eq(th, an->data.function.args[0])) { ok = false; break; }
        Expr* cl = an->data.function.args[1];
        size_t nc = cl->data.function.arg_count;
        Expr** ts = malloc((nc ? nc : 1) * sizeof(Expr*));
        for (size_t k = 0; k < nc; k++)
            ts[k] = rs_times(rs_cp(cl->data.function.args[k]), rs_pow(rs_cp(T), (long)k));
        polys[i] = rs_eval_adopt(expr_new_function(expr_new_symbol(SYM_Plus), ts, nc));
        free(ts);
        if (!polys[i]) ok = false;
    }
    if (nf) expr_free(nf);
    Expr* mod = (ok && th) ? rs_call2("MinimalPolynomial", rs_cp(th), rs_cp(T)) : NULL;
    if (mod) {
        Expr* pq = rs_call2("PolynomialQ", rs_cp(mod), rs_cp(T));
        if (!(pq && rs_sym_is(pq, "True"))) ok = false;
        if (pq) expr_free(pq);
    } else ok = false;
    Expr* r = NULL;
    if (ok) {
        Expr* ip = gauss ? polys[na] : NULL;
        Expr* tht = rs_eval_adopt(rs_alg_subst(theta, atoms, polys, na, ip));
        Expr** gs = malloc((m ? m : 1) * sizeof(Expr*));
        for (size_t i = 0; i < m; i++) gs[i] = rs_eval_adopt(rs_alg_subst(gens[i], atoms, polys, na, ip));
        size_t nv = vars->data.function.arg_count;
        Expr** vv = malloc((nv + 1) * sizeof(Expr*));
        for (size_t i = 0; i < nv; i++) vv[i] = rs_cp(vars->data.function.args[i]);
        vv[nv] = rs_cp(T);
        Expr* allv = expr_new_function(expr_new_symbol(SYM_List), vv, nv + 1);
        free(vv);
        r = rs_rational_span_core(tht, gs, m, allv, failed, mod, T);
        expr_free(tht);
        for (size_t i = 0; i < m; i++) expr_free(gs[i]);
        free(gs);
        expr_free(allv);
    } else {
        r = rs_rational_span_core(theta, gens, m, vars, failed, NULL, NULL);
    }
    for (size_t i = 0; i < ng; i++) if (polys[i]) expr_free(polys[i]);
    free(polys); free(atoms);
    if (th) expr_free(th);
    if (mod) expr_free(mod);
    expr_free(T);
    return r;
}

/* ------------------------------------------------------------------ */
/* Transcendental constants: a transcendence basis of the constant     */
/* field (issue #288).                                                 */
/* ------------------------------------------------------------------ */
/*
 * The span decision above matches coefficients over C(vars) and asks for a
 * RATIONAL solution.  That is a decision only when the constants of theta and
 * the gens are algebraic: a unique solution c = Pi (D log of E^(I Pi x) over
 * E^(I x)) was "not an explicit algebraic number, undecided", so every tower
 * holding two trigonometric frequencies with an irrational ratio, Cos[Pi x]
 * beside E^Sin[x], was never certified, and Integrate searched the
 * elementary-only stages for a minute before giving up.
 *
 * The general fix is to treat the transcendental constants as what they are.
 * If the non-algebraic constant atoms tau_1..tau_k of the problem are
 * ALGEBRAICALLY INDEPENDENT over Qbar, then Qbar(tau) is isomorphic to the
 * rational function field Qbar(T_1..T_k), and an identity in
 * Qbar(tau)(vars) holds iff it holds with every tau_j replaced by an
 * indeterminate T_j: a nonzero polynomial over Qbar in the T's cannot vanish
 * at an algebraically independent point.  So the atoms are replaced by fresh
 * symbols that join the identity's variables, the core decision runs over an
 * algebraic constant field again, and its {} is once more a proof.  The
 * rational multipliers r_i cannot depend on the T's, exactly as they cannot
 * depend on the symbolic parameters, which the core already treats this way.
 *
 * Which sets are known to be algebraically independent is mathematics, not
 * code, and the layer applies only the theorems below.  Anything else -- a
 * constant it does not classify (EulerGamma, Catalan, a machine number), an
 * atom inside a non-polynomial position, or a set no theorem covers (Pi with
 * E, whose algebraic independence is an open problem; two logarithms) -- leaves
 * the problem to the core exactly as before, so the layer never decides less.
 *
 *   one atom                 any transcendental number is a basis by itself:
 *                            Pi (Lindemann), E^a for algebraic a != 0
 *                            (Lindemann-Weierstrass), Log[a] for algebraic
 *                            a != 0, 1 (if Log[a] were algebraic then
 *                            a = E^Log[a] would be transcendental);
 *   E^a_1, ..., E^a_k        Lindemann-Weierstrass: algebraically independent
 *                            when the algebraic a_j are linearly independent
 *                            over Q (decided by the core on the a's);
 *   Pi, E^(q Pi Sqrt[d])     Nesterenko (1996): Pi and E^(Pi Sqrt[d]) are
 *                            algebraically independent for every positive
 *                            integer d; E^(q Pi Sqrt[d]), q rational != 0, is
 *                            algebraic over Q(E^(Pi Sqrt[d])) and conversely.
 *
 * An atom is matched only where the identity is polynomial in it (under Plus,
 * Times, an integer Power, List, Equal); E^n for an integer n is the atom E to
 * the n.  A rational power of an atom (Sqrt[Pi]) or an atom inside a
 * variable-dependent function (E^(I Pi x)) makes the layer stand aside:
 * substituting there would treat algebraically dependent quantities as
 * independent and could prove a false independence.
 */
enum { RS_TC_PI = 0, RS_TC_EXP = 1, RS_TC_LOG = 2, RS_TC_EXPPI = 3 };
typedef struct {
    Expr** atom;     /* the constant subexpression replaced (Pi, E, E^a, Log[a]) */
    int*   kind;
    Expr** arg;      /* E^a: a (E: 1);  Log[a]: a;  E^(q Pi Sqrt[d]): d;  Pi: NULL */
    size_t n, cap;
    bool   unknown;  /* a constant or position the layer cannot classify */
    bool   anywhere; /* atoms in any position (an integrand's constants: they
                      * are replaced as parameters, not as indeterminates of
                      * a polynomial identity) */
    bool   exp_base; /* anywhere: an exponential E^(f(x)) was seen */
} RsTc;

static bool rs_sym_is(const Expr* e, const char* name) {
    return e && e->type == EXPR_SYMBOL && e->data.symbol.name == intern_symbol(name);
}
static bool rs_head_is(const Expr* e, const char* name) {
    return e && e->type == EXPR_FUNCTION && rs_sym_is(e->data.function.head, name);
}
/* True when e is free of every variable and symbolic parameter: a number. */
static bool rs_numeric_constant(const Expr* e) {
    Expr* q = rs_call1("NumericQ", rs_cp(e));
    bool ok = q && rs_sym_is(q, "True");
    if (q) expr_free(q);
    return ok;
}
static void rs_tc_add(RsTc* tc, const Expr* atom, int kind, Expr* arg) {
    for (size_t i = 0; i < tc->n; i++)
        if (expr_eq(tc->atom[i], atom)) { if (arg) expr_free(arg); return; }
    if (tc->n == tc->cap) {
        tc->cap = tc->cap ? 2 * tc->cap : 4;
        tc->atom = realloc(tc->atom, tc->cap * sizeof(Expr*));
        tc->kind = realloc(tc->kind, tc->cap * sizeof(int));
        tc->arg  = realloc(tc->arg,  tc->cap * sizeof(Expr*));
    }
    tc->atom[tc->n] = rs_cp(atom);
    tc->kind[tc->n] = kind;
    tc->arg[tc->n]  = arg;
    tc->n++;
}
static void rs_tc_free(RsTc* tc) {
    for (size_t i = 0; i < tc->n; i++) {
        expr_free(tc->atom[i]);
        if (tc->arg[i]) expr_free(tc->arg[i]);
    }
    free(tc->atom); free(tc->kind); free(tc->arg);
}
/* E^(q Pi Sqrt[d]) with q rational != 0 and d a positive integer (d = 1 for
 * q Pi): returns d, or 0 when the exponent has another shape. */
static long rs_exppi_d(const Expr* a) {
    if (rs_sym_is(a, "Pi")) return 1;
    if (!rs_head_is(a, "Times")) return 0;
    bool pi = false; long d = 1;
    for (size_t i = 0; i < a->data.function.arg_count; i++) {
        const Expr* f = a->data.function.args[i];
        if (rs_sym_is(f, "Pi") && !pi) { pi = true; continue; }
        if (rs_is_rational(f) && !rs_is_zero(f)) continue;
        if (rs_head_is(f, "Power") && f->data.function.arg_count == 2 && d == 1
            && f->data.function.args[0]->type == EXPR_INTEGER
            && f->data.function.args[0]->data.integer > 1
            && rs_head_is(f->data.function.args[1], "Rational")
            && f->data.function.args[1]->data.function.args[0]->type == EXPR_INTEGER
            && f->data.function.args[1]->data.function.args[1]->type == EXPR_INTEGER
            && f->data.function.args[1]->data.function.args[0]->data.integer == 1
            && f->data.function.args[1]->data.function.args[1]->data.integer == 2) {
            d = (long)f->data.function.args[0]->data.integer;
            continue;
        }
        return 0;
    }
    return pi ? d : 0;
}
/* Collect the transcendental constant atoms of e.  `poly` is true where the
 * expression is polynomial in its subterms (the positions where an atom may be
 * replaced by an indeterminate). */
static void rs_tc_collect(const Expr* e, bool poly, RsTc* tc) {
    if (!e || tc->unknown) return;
    if (e->type == EXPR_REAL || e->type == EXPR_STRING) {
        if (e->type == EXPR_REAL) tc->unknown = true;
        return;
    }
    if (e->type == EXPR_SYMBOL) {
        if (rs_sym_is(e, "Pi") || rs_sym_is(e, "E")) {
            if (!poly && !tc->anywhere) { tc->unknown = true; return; }
            if (rs_sym_is(e, "Pi")) rs_tc_add(tc, e, RS_TC_PI, NULL);
            else rs_tc_add(tc, e, RS_TC_EXP, expr_new_integer(1));
            return;
        }
        /* I is Complex[0, 1] once evaluated; any other System constant
         * (EulerGamma, Catalan, GoldenRatio, Degree, ...) is not classified */
        SymbolDef* def = symtab_lookup(e->data.symbol.name);
        if (def && (def->attributes & ATTR_CONSTANT)) tc->unknown = true;
        return;
    }
    if (e->type != EXPR_FUNCTION) return;
    size_t n = e->data.function.arg_count;
    if (rs_head_is(e, "Complex") || rs_head_is(e, "Rational")) {
        if (rs_gauss_kind(e) < 0 && rs_head_is(e, "Complex")) tc->unknown = true;
        return;
    }
    if (rs_head_is(e, "Power") && n == 2) {
        const Expr* b = e->data.function.args[0];
        const Expr* ex = e->data.function.args[1];
        bool intexp = ex->type == EXPR_INTEGER || ex->type == EXPR_BIGINT;
        if (rs_sym_is(b, "E") && !intexp && tc->anywhere && !rs_numeric_constant(ex)) {
            /* the monomial E^(f(x)): its base is no constant */
            tc->exp_base = true;
            rs_tc_collect(ex, false, tc);
            return;
        }
        if (rs_sym_is(b, "E") && !intexp && rs_numeric_constant(ex)) {
            if (!poly && !tc->anywhere) { tc->unknown = true; return; }
            long d;
            if (rs_is_algebraic_number(ex)) rs_tc_add(tc, e, RS_TC_EXP, rs_cp(ex));
            else if ((d = rs_exppi_d(ex)) > 0) rs_tc_add(tc, e, RS_TC_EXPPI, expr_new_integer(d));
            else tc->unknown = true;
            return;
        }
        rs_tc_collect(b, poly && intexp, tc);
        /* an algebraic exponent is no atom; anything else in an exponent sits
         * in a non-polynomial position */
        if (!intexp && !rs_is_rational(ex)) rs_tc_collect(ex, false, tc);
        return;
    }
    if (rs_head_is(e, "Log") && n == 1 && rs_numeric_constant(e->data.function.args[0])) {
        const Expr* a = e->data.function.args[0];
        if ((!poly && !tc->anywhere) || !rs_is_algebraic_number(a)) { tc->unknown = true; return; }
        rs_tc_add(tc, e, RS_TC_LOG, rs_cp(a));
        return;
    }
    bool sp = rs_head_is(e, "Plus") || rs_head_is(e, "Times") || rs_head_is(e, "List")
              || rs_head_is(e, "Equal");
    if (!sp && rs_numeric_constant(e)) {
        /* a constant under a head the layer does not know (ArcTan[2], Zeta[3]) */
        if (!rs_is_algebraic_number(e)) tc->unknown = true;
        return;
    }
    rs_tc_collect(e->data.function.head, false, tc);
    for (size_t i = 0; i < n; i++) rs_tc_collect(e->data.function.args[i], poly && sp, tc);
}
/* True when the collected atoms are algebraically independent over Qbar by
 * one of the theorems in the block comment. */
static bool rs_tc_independent(const RsTc* tc) {
    if (tc->n <= 1) return true;
    size_t npi = 0, nexp = 0, nexppi = 0;
    for (size_t i = 0; i < tc->n; i++) {
        if (tc->kind[i] == RS_TC_PI) npi++;
        else if (tc->kind[i] == RS_TC_EXP) nexp++;
        else if (tc->kind[i] == RS_TC_EXPPI) nexppi++;
    }
    if (npi == 1 && nexppi == 1 && tc->n == 2) return true;       /* Nesterenko */
    if (nexp != tc->n) return false;
    /* Lindemann-Weierstrass: the exponents linearly independent over Q */
    /* the a's are numbers: a dummy variable keeps SolveAlways' list non-empty */
    Expr* none = expr_new_function(expr_new_symbol(SYM_List),
        (Expr*[]){ expr_new_symbol("$RSpanConst") }, 1);
    bool ok = true;
    for (size_t k = 1; k < tc->n && ok; k++) {
        bool f = false;
        Expr* co = rs_span_alg(tc->arg[k], tc->arg, k, none, &f);
        if (co || f) ok = false;
        if (co) expr_free(co);
    }
    expr_free(none);
    return ok;
}

/* The same layer under Schanuel's conjecture (campaign II Phase 3, Lemma
 * T25.1): Pi, Log[p] for distinct primes p and E^a for algebraic a are
 * algebraically independent when the a are linearly independent over Q.
 * Proof sketch: z = {I Pi, Log[p_j], a_k} is Q-linearly independent (I Pi and
 * the Log[p_j] by unique factorisation; a Q-relation between the a_k and those
 * logarithms would make E^(Sum q_k a_k) algebraic, so Sum q_k a_k = 0 by
 * Lindemann-Hermite), and E^z = {-1, p_j, E^(a_k)}, so Schanuel gives
 * trdeg Q(Pi, Log[p_j], E^(a_k)) >= |z|.  The logarithms of constants must
 * have been normalised to primes first (Log[12] = 2 Log[2] + Log[3],
 * Log[-3] = Log[3] + I Pi); any other constant makes it stand aside.  The
 * caller states the hypothesis with the verdict. */
bool risch_constant_transcendence_basis_schanuel(const Expr* e, Expr*** atoms, size_t* natoms) {
    *atoms = NULL; *natoms = 0;
    RsTc tc = { NULL, NULL, NULL, 0, 0, false, true, false };
    rs_tc_collect(e, true, &tc);
    for (size_t i = 0; i < tc.n && tc.exp_base; i++)
        if (rs_sym_is(tc.atom[i], "E")) tc.unknown = true;
    bool ok = !tc.unknown;
    size_t npi = 0, nexp = 0;
    Expr** ex = ok && tc.n ? malloc(tc.n * sizeof(Expr*)) : NULL;
    for (size_t i = 0; ok && i < tc.n; i++) {
        if (tc.kind[i] == RS_TC_PI) npi++;
        else if (tc.kind[i] == RS_TC_EXP) ex[nexp++] = tc.arg[i];
        else if (tc.kind[i] == RS_TC_LOG) {
            const Expr* a = tc.arg[i];
            Expr* pq = (a->type == EXPR_INTEGER || a->type == EXPR_BIGINT) ? rs_call1("PrimeQ", rs_cp(a)) : NULL;
            bool prime = pq && rs_sym_is(pq, "True");
            if (pq) expr_free(pq);
            if (!prime) ok = false;               /* not normalised to a prime */
        } else ok = false;                          /* E^(q Pi Sqrt[d]): Nesterenko only */
    }
    if (ok && npi > 1) ok = false;
    if (ok && nexp > 1) {
        /* the exponents linearly independent over Q (as in rs_tc_independent) */
        Expr* none = expr_new_function(expr_new_symbol(SYM_List),
            (Expr*[]){ expr_new_symbol("$RSpanConst") }, 1);
        for (size_t k = 1; k < nexp && ok; k++) {
            bool f = false;
            Expr* co = rs_span_alg(ex[k], ex, k, none, &f);
            if (co || f) ok = false;
            if (co) expr_free(co);
        }
        expr_free(none);
    }
    free(ex);
    if (ok && tc.n) {
        *atoms = malloc(tc.n * sizeof(Expr*));
        for (int pass = 0; pass < 2; pass++)
            for (size_t i = 0; i < tc.n; i++)
                if ((pass == 0) != (tc.atom[i]->type == EXPR_SYMBOL))
                    (*atoms)[(*natoms)++] = rs_cp(tc.atom[i]);
    }
    rs_tc_free(&tc);
    return ok;
}

bool risch_constant_transcendence_basis(const Expr* e, Expr*** atoms, size_t* natoms) {
    *atoms = NULL; *natoms = 0;
    RsTc tc = { NULL, NULL, NULL, 0, 0, false, true, false };
    rs_tc_collect(e, true, &tc);
    /* E itself as an atom beside a monomial E^(f(x)): replacing E would
     * rewrite the monomial's base too */
    for (size_t i = 0; i < tc.n && tc.exp_base; i++)
        if (rs_sym_is(tc.atom[i], "E")) tc.unknown = true;
    bool ok = !tc.unknown && rs_tc_independent(&tc);
    if (ok && tc.n) {
        /* compound atoms first, for the caller's ReplaceAll (see below) */
        *atoms = malloc(tc.n * sizeof(Expr*));
        for (int pass = 0; pass < 2; pass++)
            for (size_t i = 0; i < tc.n; i++)
                if ((pass == 0) != (tc.atom[i]->type == EXPR_SYMBOL))
                    (*atoms)[(*natoms)++] = rs_cp(tc.atom[i]);
    }
    rs_tc_free(&tc);
    return ok;
}

Expr* risch_rational_span(const Expr* theta, Expr* const* gens, size_t m,
                          const Expr* vars, bool* failed) {
    if (!rs_is_list(vars)) return rs_span_alg(theta, gens, m, vars, failed);
    RsTc tc = { NULL, NULL, NULL, 0, 0, false, false, false };
    rs_tc_collect(theta, true, &tc);
    for (size_t i = 0; i < m && !tc.unknown; i++) rs_tc_collect(gens[i], true, &tc);
    if (tc.unknown || tc.n == 0 || !rs_tc_independent(&tc)) {
        rs_tc_free(&tc);
        return rs_span_alg(theta, gens, m, vars, failed);
    }
    /* Replace each atom by a fresh indeterminate T_j, which joins the
     * variables.  The compound atoms (E^a, Log[a]) are listed before E and
     * Pi, and ReplaceAll tries the rules in order at each subterm, top-down,
     * so E^Sqrt[2] is one atom even beside E. */
    Expr** rules = malloc(tc.n * sizeof(Expr*));
    size_t nv = vars->data.function.arg_count;
    Expr** vv = malloc((nv + tc.n) * sizeof(Expr*));
    for (size_t i = 0; i < nv; i++) vv[i] = rs_cp(vars->data.function.args[i]);
    size_t nr = 0;
    for (int pass = 0; pass < 2; pass++)
        for (size_t i = 0; i < tc.n; i++) {
            bool simple = tc.atom[i]->type == EXPR_SYMBOL;
            if ((pass == 0) == simple) continue;
            char name[40];
            snprintf(name, sizeof name, "$RSpanTau$%zu", i);
            rules[nr++] = expr_new_function(expr_new_symbol(SYM_Rule),
                (Expr*[]){ rs_cp(tc.atom[i]), expr_new_symbol(name) }, 2);
            vv[nv + i] = expr_new_symbol(name);
        }
    Expr* rl = expr_new_function(expr_new_symbol(SYM_List), rules, nr);
    free(rules);
    Expr* allv = expr_new_function(expr_new_symbol(SYM_List), vv, nv + tc.n);
    free(vv);
    /* substitute without evaluating the atoms back: ReplaceAll on the held
     * expressions, then one evaluation of the result */
    Expr* th = rs_fn("ReplaceAll", (Expr*[]){ rs_cp(theta), rs_cp(rl) }, 2);
    Expr** gs = (m ? malloc(m * sizeof(Expr*)) : NULL);
    for (size_t i = 0; i < m; i++)
        gs[i] = rs_fn("ReplaceAll", (Expr*[]){ rs_cp(gens[i]), rs_cp(rl) }, 2);
    Expr* r = rs_span_alg(th, gs, m, allv, failed);
    expr_free(th);
    for (size_t i = 0; i < m; i++) expr_free(gs[i]);
    free(gs);
    expr_free(rl);
    expr_free(allv);
    rs_tc_free(&tc);
    return r;
}

/* ------------------------------------------------------------------ */
/* Structure-theorem front-ends.                                       */
/* ------------------------------------------------------------------ */

/* Monomial kinds and their structure-theorem index-set group.  The REAL Risch
 * structure theorem (Bronstein Cor. 9.3.2) partitions the tower monomials into
 * four DISJOINT index sets — E (exponentials), L (logarithms), T (tangents),
 * A (arc-tangents) — and the four reducibility decisions each use only the
 * relevant PAIR of generator sets:
 *   log/exp reducibility (eq. 9.12/9.13):     generators from E u L (group 0);
 *   tan/arctan reducibility (eq. 9.14/9.15):  generators from T u A (group 1).
 * The generator of a monomial t_i is  Dt_i (Log, ArcTan),  Dt_i/t_i (Exp),
 * Dt_i/(t_i^2+1) (Tan).  Lumping all generators (as the complex-only code did)
 * is correct ONLY while no tangent monomials are present; the partitioning below
 * makes the decision faithful to the disjoint-index real theorem. */
enum { RS_LOG = 0, RS_EXP = 1, RS_TAN = 2, RS_ARCTAN = 3 };
static int rs_kind_group(int k) { return (k == RS_TAN || k == RS_ARCTAN) ? 1 : 0; }

/* Target-decision codes (which of the four Cor. 9.3.1/9.3.2 questions to answer). */
enum { RS_LOG_R = 0, RS_EXP_R = 1, RS_TAN_R = 2, RS_ARCTAN_R = 3 };
static int rs_target_group(int t) { return (t == RS_TAN_R || t == RS_ARCTAN_R) ? 1 : 0; }

/* Decode {{t_i, "Exp"|"Log"|"Tan"|"ArcTan", Dt_i [, arg_i]}, ...} into parallel
 * arrays and build the derivation rules {x->1, t_i->Dt_i} and the generator list.
 * Returns the number of monomials, or (size_t)-1 on malformed input.  On success
 * the caller owns *gens (array + elements), *kinds (int array), *vars (List Expr),
 * *deriv_out (List Expr), and — when bases_out != NULL — *bases (array + elements,
 * the witness base for each monomial: the log ARGUMENT arg_i when a 4-tuple gives
 * it, else the monomial t_i itself).  The optional 4th element carries a_i for a
 * logarithm t_i = log(a_i), used only for radical-witness reconstruction. */
static size_t rs_decode_tower(const Expr* x, const Expr* mons,
                              Expr*** gens_out, int** kinds_out, Expr*** bases_out,
                              Expr** vars_out, Expr** deriv_out) {
    if (!rs_is_list(mons)) return (size_t)-1;
    size_t n = mons->data.function.arg_count;

    Expr** gens = (n ? malloc(n * sizeof(Expr*)) : NULL);
    int*   kinds = (n ? malloc(n * sizeof(int)) : NULL);
    Expr** bases = (bases_out && n ? malloc(n * sizeof(Expr*)) : NULL);
    /* derivation rules: {x->1} plus one per monomial. */
    Expr** drules = malloc((n + 1) * sizeof(Expr*));
    Expr** vars = malloc((n + 1) * sizeof(Expr*));
    drules[0] = expr_new_function(expr_new_symbol(SYM_Rule),
        (Expr*[]){ rs_cp(x), expr_new_integer(1) }, 2);
    vars[0] = rs_cp(x);

    size_t done = 0;   /* number of monomials fully processed */
    bool ok = true;
    for (size_t i = 0; i < n; i++) {
        Expr* mi = mons->data.function.args[i];
        if (!rs_is_list(mi) ||
            (mi->data.function.arg_count != 3 && mi->data.function.arg_count != 4)) {
            ok = false; break;
        }
        Expr* ti = mi->data.function.args[0];
        Expr* kind = mi->data.function.args[1];
        Expr* Dti = mi->data.function.args[2];
        Expr* argi = (mi->data.function.arg_count == 4) ? mi->data.function.args[3] : NULL;
        if (kind->type != EXPR_STRING) { ok = false; break; }
        const char* ks = kind->data.string;

        /* generator by kind; group per the disjoint index sets. */
        Expr* g; int kc;
        if (strcmp(ks, "Log") == 0) {
            kc = RS_LOG; g = rs_cp(Dti);
        } else if (strcmp(ks, "Exp") == 0) {
            kc = RS_EXP; g = rs_call1("Cancel", rs_times(rs_cp(Dti), rs_pow(rs_cp(ti), -1)));
        } else if (strcmp(ks, "Tan") == 0) {
            kc = RS_TAN;
            Expr* tsq1 = rs_eval_adopt(expr_new_function(expr_new_symbol(SYM_Plus),
                (Expr*[]){ rs_pow(rs_cp(ti), 2), expr_new_integer(1) }, 2));
            g = rs_call1("Cancel", rs_times(rs_cp(Dti), rs_pow(tsq1, -1)));
        } else if (strcmp(ks, "ArcTan") == 0) {
            kc = RS_ARCTAN; g = rs_cp(Dti);
        } else { ok = false; break; }

        gens[i] = g;
        kinds[i] = kc;
        if (bases) bases[i] = (kc == RS_LOG && argi) ? rs_cp(argi) : rs_cp(ti);
        drules[i + 1] = expr_new_function(expr_new_symbol(SYM_Rule),
            (Expr*[]){ rs_cp(ti), rs_cp(Dti) }, 2);
        vars[i + 1] = rs_cp(ti);
        done++;
    }

    if (!ok) {
        for (size_t i = 0; i < done; i++) { expr_free(gens[i]); if (bases) expr_free(bases[i]); }
        for (size_t i = 0; i <= done; i++) { expr_free(drules[i]); expr_free(vars[i]); }
        free(gens); free(kinds); free(bases); free(drules); free(vars);
        return (size_t)-1;
    }

    *gens_out = gens;
    *kinds_out = kinds;
    if (bases_out) *bases_out = bases;
    *vars_out = expr_new_function(expr_new_symbol(SYM_List), vars, n + 1);
    free(vars);
    *deriv_out = expr_new_function(expr_new_symbol(SYM_List), drules, n + 1);
    free(drules);
    return n;
}

/* Shared body for the four structure-theorem reducibility decisions.  `target`
 * (RS_*_R) selects both the target theta and the generator group:
 *   RS_LOG_R:    theta = Da/a       gens E u L   (Cor. i,   eq. 9.8/9.12)
 *   RS_EXP_R:    theta = Db         gens E u L   (Cor. ii,  eq. 9.9/9.13)
 *   RS_TAN_R:    theta = Db         gens T u A   (Cor. iv,  eq. 9.15)
 *   RS_ARCTAN_R: theta = Db/(b^2+1) gens T u A   (Cor. iii, eq. 9.14)
 * Returns an owned List of rational coefficients in FULL monomial-list order
 * (0 at monomials outside the target's group), or NULL to signal "False". */
static Expr* rs_structure_decide(const Expr* arg, const Expr* x, const Expr* mons,
                                 int target, bool* failed) {
    *failed = true;   /* until the span decision runs, a NULL is not a proof */
    Expr** gens = NULL; int* kinds = NULL; Expr* vars = NULL; Expr* drules = NULL;
    size_t m = rs_decode_tower(x, mons, &gens, &kinds, NULL, &vars, &drules);
    if (m == (size_t)-1) return NULL;

    RischDeriv d;
    if (!risch_deriv_from_rules(drules, &d)) {
        for (size_t i = 0; i < m; i++) expr_free(gens[i]);
        free(gens); free(kinds); expr_free(vars); expr_free(drules);
        return NULL;
    }

    Expr* Darg = risch_field_deriv(arg, &d);   /* D_tower[arg] */
    Expr* theta;
    switch (target) {
        case RS_LOG_R:
            theta = rs_call1("Cancel", rs_times(Darg, rs_pow(rs_cp(arg), -1)));   /* Da/a */
            break;
        case RS_ARCTAN_R: {                                                       /* Db/(b^2+1) */
            Expr* bsq1 = rs_eval_adopt(expr_new_function(expr_new_symbol(SYM_Plus),
                (Expr*[]){ rs_pow(rs_cp(arg), 2), expr_new_integer(1) }, 2));
            theta = rs_call1("Cancel", rs_times(Darg, rs_pow(bsq1, -1)));
            break;
        }
        default: /* RS_EXP_R, RS_TAN_R */
            theta = Darg;                                                         /* Db */
            break;
    }

    /* Restrict to the generators of the target's index-set group. */
    int grp = rs_target_group(target);
    Expr** fg = (m ? malloc(m * sizeof(Expr*)) : NULL);
    size_t* idx = (m ? malloc(m * sizeof(size_t)) : NULL);
    size_t fm = 0;
    for (size_t i = 0; i < m; i++)
        if (rs_kind_group(kinds[i]) == grp) { fg[fm] = gens[i]; idx[fm] = i; fm++; }

    Expr* coeffs = risch_rational_span(theta, fg, fm, vars, failed);

    Expr* result = NULL;
    if (coeffs) {
        Expr** full = (m ? malloc(m * sizeof(Expr*)) : NULL);
        for (size_t i = 0; i < m; i++) full[i] = expr_new_integer(0);
        for (size_t j = 0; j < fm; j++) {
            expr_free(full[idx[j]]);
            full[idx[j]] = rs_cp(coeffs->data.function.args[j]);
        }
        result = expr_new_function(expr_new_symbol(SYM_List), full, m);
        free(full);
        expr_free(coeffs);
    }

    risch_deriv_free(&d);
    expr_free(theta);
    for (size_t i = 0; i < m; i++) expr_free(gens[i]);
    free(gens); free(kinds); free(fg); free(idx);
    expr_free(vars); expr_free(drules);

    return result;
}

/* ------------------------------------------------------------------ */
/* Logarithmic derivative of a radical (Bronstein §5.12 / eq. 7.44).   */
/* ------------------------------------------------------------------ */

/* Decide whether f is the logarithmic derivative of a K-radical over the tower,
 * via the structure-theorem test (Cor. 9.3.1/9.3.2 (ii), eq. 9.13/7.44): f is
 * such a logarithmic derivative iff there are r_i in Q with
 *     f = Sum_{i in L} r_i Dt_i + Sum_{i in E} r_i Dt_i/t_i
 * (only the E u L generators participate).  On success, put the r_i over a common
 * denominator n>0, set e_i = n*r_i in Z, and reconstruct the witness radical
 *     u = Prod base_i^{e_i}     (base_i = arg_i for a logarithm t_i = log(a_i),
 *                                = t_i for an exponential),
 * so that D[u]/u = n*f exactly.  Returns an owned List[n, u], or NULL for "False".
 *
 * This is the exact, complete decision when f = Db is the derivative of a field
 * element (the form arising from integration); the full §5.12 recursive method
 * (which also admits radicals built from the log MONOMIALS themselves, e.g.
 * Bronstein's u = x^5 log(x)) is a strictly broader completeness item. */
static Expr* rs_logderiv_radical(const Expr* f, const Expr* x, const Expr* mons,
                                 bool* failed) {
    *failed = true;   /* until the span decision runs, a NULL is not a proof */
    Expr** gens = NULL; int* kinds = NULL; Expr** bases = NULL;
    Expr* vars = NULL; Expr* drules = NULL;
    size_t m = rs_decode_tower(x, mons, &gens, &kinds, &bases, &vars, &drules);
    if (m == (size_t)-1) return NULL;

    /* E u L generators only (group 0). */
    Expr** fg = (m ? malloc(m * sizeof(Expr*)) : NULL);
    size_t* idx = (m ? malloc(m * sizeof(size_t)) : NULL);
    size_t fm = 0;
    for (size_t i = 0; i < m; i++)
        if (rs_kind_group(kinds[i]) == 0) { fg[fm] = gens[i]; idx[fm] = i; fm++; }

    Expr* coeffs = risch_rational_span(f, fg, fm, vars, failed);

    Expr* result = NULL;
    if (coeffs) {
        /* n = LCM of the coefficient denominators (n = 1 when all integral / empty). */
        Expr* n;
        if (fm == 0) {
            n = expr_new_integer(1);
        } else {
            Expr** ds = malloc(fm * sizeof(Expr*));
            for (size_t j = 0; j < fm; j++)
                ds[j] = rs_call1("Denominator", rs_cp(coeffs->data.function.args[j]));
            Expr* dl = expr_new_function(expr_new_symbol(SYM_List), ds, fm);
            free(ds);
            n = rs_fn("Apply", (Expr*[]){ expr_new_symbol(SYM_LCM), dl }, 2);
        }

        /* u = Prod base_i^{n r_i}, skipping zero exponents. */
        Expr** facs = (fm ? malloc(fm * sizeof(Expr*)) : NULL);
        size_t nf = 0;
        for (size_t j = 0; j < fm; j++) {
            Expr* ej = rs_eval_adopt(rs_times(rs_cp(n), rs_cp(coeffs->data.function.args[j])));
            if (rs_is_zero(ej)) { expr_free(ej); continue; }
            facs[nf++] = expr_new_function(expr_new_symbol(SYM_Power),
                (Expr*[]){ rs_cp(bases[idx[j]]), ej }, 2);
        }
        Expr* u;
        if (nf == 0) u = expr_new_integer(1);
        else if (nf == 1) u = rs_eval_adopt(facs[0]);
        else u = rs_eval_adopt(expr_new_function(expr_new_symbol(SYM_Times), facs, nf));
        free(facs);

        result = expr_new_function(expr_new_symbol(SYM_List),
            (Expr*[]){ n, u }, 2);
    }

    if (coeffs) expr_free(coeffs);
    for (size_t i = 0; i < m; i++) { expr_free(gens[i]); if (bases) expr_free(bases[i]); }
    free(gens); free(kinds); free(bases); free(fg); free(idx);
    expr_free(vars); expr_free(drules);

    return result;
}

/* ------------------------------------------------------------------ */
/* Builtins.                                                           */
/* ------------------------------------------------------------------ */

/* Risch`RationalSpan[theta, {g...}, {vars}] -> {r...} or False. */
static Expr* builtin_risch_rationalspan(Expr* res) {
    if (res->type != EXPR_FUNCTION || res->data.function.arg_count != 3) return NULL;
    Expr* theta = res->data.function.args[0];
    Expr* glist = res->data.function.args[1];
    Expr* vars = res->data.function.args[2];
    if (!rs_is_list(glist) || !rs_is_list(vars)) return NULL;
    size_t m = glist->data.function.arg_count;
    bool failed;
    Expr* r = risch_rational_span(theta, glist->data.function.args, m, vars, &failed);
    return r ? r : expr_new_symbol(failed ? "$Failed" : "False");
}

/* The four structure-theorem reducibility builtins share one shape. */
static Expr* rs_reducible_builtin(Expr* res, int target) {
    if (res->type != EXPR_FUNCTION || res->data.function.arg_count != 3) return NULL;
    bool failed;
    Expr* r = rs_structure_decide(res->data.function.args[0], res->data.function.args[1],
                                  res->data.function.args[2], target, &failed);
    return r ? r : expr_new_symbol(failed ? "$Failed" : "False");
}
/* Risch`LogReducible[a, x, mons] / Risch`ExpReducible[b, x, mons]
 * / Risch`TanReducible[b, x, mons] / Risch`ArcTanReducible[b, x, mons]. */
static Expr* builtin_risch_logreducible(Expr* res)    { return rs_reducible_builtin(res, RS_LOG_R); }
static Expr* builtin_risch_expreducible(Expr* res)    { return rs_reducible_builtin(res, RS_EXP_R); }
static Expr* builtin_risch_tanreducible(Expr* res)    { return rs_reducible_builtin(res, RS_TAN_R); }
static Expr* builtin_risch_arctanreducible(Expr* res) { return rs_reducible_builtin(res, RS_ARCTAN_R); }

/* Risch`LogarithmicDerivativeOfRadical[f, x, mons] -> {n, u} or False. */
static Expr* builtin_risch_logderiv_radical(Expr* res) {
    if (res->type != EXPR_FUNCTION || res->data.function.arg_count != 3) return NULL;
    bool failed;
    Expr* r = rs_logderiv_radical(res->data.function.args[0], res->data.function.args[1],
                                  res->data.function.args[2], &failed);
    return r ? r : expr_new_symbol(failed ? "$Failed" : "False");
}

/* ------------------------------------------------------------------ */
/* Registration.                                                       */
/* ------------------------------------------------------------------ */

static void rs_install(const char* name, Expr* (*fn)(Expr*), const char* doc) {
    symtab_add_builtin(name, fn);
    symtab_get_def(name)->attributes |= ATTR_PROTECTED;
    if (doc) symtab_set_docstring(name, doc);
}

void integrate_risch_structure_init(void) {
    rs_install("Risch`RationalSpan", builtin_risch_rationalspan,
        "Risch`RationalSpan[theta, {g1,...}, {vars}] returns {r1,...} of rational\n"
        "numbers with theta = Sum r_i g_i (coefficients matched over vars), or\n"
        "False if theta is not in the rational span of the generators, or\n"
        " $Failed when the decision could not be made (a malformed tower, the linear\n"
        "solve gave up, or constants whose independence is not known, such as Pi\n"
        "beside E); False is returned only as a proof.  Algebraic constants are\n"
        "decided over a primitive element; Pi, E^a, Log[a] (a algebraic) and the\n"
        "Lindemann-Weierstrass and Nesterenko families are treated as indeterminates.");
    rs_install("Risch`LogReducible", builtin_risch_logreducible,
        "Risch`LogReducible[a, x, {{t, \"Exp\"|\"Log\", Dt}, ...}] applies the Risch\n"
        "structure theorem: returns the rational coefficients expressing Da/a in the\n"
        "monomial generators when Log[a] is reducible over the tower, else False\n"
        "(Log[a] is a new, algebraically independent monomial), or\n"
        " $Failed when the decision could not be made (a malformed tower, or the linear\n"
        "solve gave up); False is returned only as a proof.");
    rs_install("Risch`ExpReducible", builtin_risch_expreducible,
        "Risch`ExpReducible[b, x, {{t, \"Exp\"|\"Log\", Dt}, ...}] applies the Risch\n"
        "structure theorem: returns the rational coefficients expressing Db in the\n"
        "monomial generators when Exp[b] is reducible over the tower, else False\n"
        "(Exp[b] is a new, algebraically independent monomial), or\n"
        " $Failed when the decision could not be made (a malformed tower, or the linear\n"
        "solve gave up); False is returned only as a proof.");
    rs_install("Risch`TanReducible", builtin_risch_tanreducible,
        "Risch`TanReducible[b, x, {{t, \"Tan\"|\"ArcTan\"|\"Exp\"|\"Log\", Dt}, ...}]\n"
        "applies the REAL Risch structure theorem (Cor. 9.3.2 iv, eq. 9.15): returns\n"
        "the rational coefficients over the tangent/arc-tangent generators when Tan[b]\n"
        "is reducible over the tower, else False. Only T u A monomials participate.\n"
        " $Failed when the decision could not be made (a malformed tower, or the linear\n"
        "solve gave up); False is returned only as a proof.");
    rs_install("Risch`ArcTanReducible", builtin_risch_arctanreducible,
        "Risch`ArcTanReducible[b, x, {{t, \"Tan\"|\"ArcTan\"|\"Exp\"|\"Log\", Dt}, ...}]\n"
        "applies the REAL Risch structure theorem (Cor. 9.3.2 iii, eq. 9.14): returns\n"
        "the rational coefficients expressing Db/(b^2+1) over the tangent/arc-tangent\n"
        "generators when ArcTan[b] is reducible over the tower, else False, or\n"
        " $Failed when the decision could not be made (a malformed tower, or the linear\n"
        "solve gave up); False is returned only as a proof.");
    rs_install("Risch`LogarithmicDerivativeOfRadical", builtin_risch_logderiv_radical,
        "Risch`LogarithmicDerivativeOfRadical[f, x, {{t, kind, Dt[, arg]}, ...}]\n"
        "decides whether f is the logarithmic derivative of a K-radical over the tower\n"
        "(Bronstein §5.12, structure-theorem test eq. 7.44/9.13): returns {n, u} with\n"
        "n a positive integer and u the witness radical such that D[u]/u == n f, else\n"
        "False. Only the Exp/Log (E u L) monomials participate; supply the log argument\n"
        "as the optional 4th monomial element for the witness u.\n"
        " $Failed when the decision could not be made (a malformed tower, or the linear\n"
        "solve gave up); False is returned only as a proof.");
}
