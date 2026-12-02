#include "simp.h"
#include "simp_internal.h"
#include "arithmetic.h"
#include "attr.h"
#include "common.h"
#include "eval.h"
#include "expand.h"
#include "facpoly.h"
#include "numeric.h"
#include "parse.h"
#include "print.h"
#include "symtab.h"
#include "expr.h"
#include "rationalize.h"
#include "sym_names.h"
#include "sym_intern.h"
#include "trigrat.h"
#include "qa.h"
#include "qafactor.h"
#include "simp_log.h"

#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>
#include <gmp.h>
#ifdef USE_MPFR
#include <mpfr.h>
#endif


/* ----------------------------------------------------------------------- */
/* PrimeRebase: Power[c, e] -> Power[p, k*e] for c = p^k integer (k >= 2)  */
/* ----------------------------------------------------------------------- */

/* Soundness:  for positive integer c = p^k,
 *     c^e = (p^k)^e = p^(k*e)
 * holds for ALL complex e -- the (a^b)^c = a^(b*c) identity is sound
 * when a > 0, with no branch cut to worry about.
 *
 * Why this is needed:  Mathilda's canonical Power evaluator never rebases
 * composite integer bases ((2^2)^x stays as (2^2)^x), so factors like
 * 4^x and 2^x sit in different Times "base buckets" and the same-base
 * exponent combine in `times.c` cannot cancel them.  After rebasing all
 * such Power factors to a single canonical prime base, evaluate()
 * collapses the combined exponents in a single pass.
 *
 * Coverage in Simplify search:
 *     4^x * 2^(-x) * 2^(-x) - 1     ->  0  (top-level rebase)
 *     f[4^x * 2^(-x) * 2^(-x)] - f[1]  ->  0  (rebase inside f's arg)
 *     2^(2^(2 x) x) - 2^(x*4^x)     ->  0  (rebase inside an exponent)
 *
 * Branch-cut-sensitive shapes -- negative-integer-base split
 * ((-4)^x -> (-1)^x 4^x), constant-positive distribute
 * ((c1 c2)^e -> c1^e c2^e for ci > 0), and integer-exponent distribute
 * ((a b)^n -> a^n b^n for n integer) -- are handled by
 * `transform_power_distribute` (defined just below); see the comment
 * block there for the soundness argument and the dispatch wiring.
 */

/* If n is a perfect prime power p^k with k >= 2, set *p_out = p,
 * *k_out = k and return true.  Otherwise return false (n is < 4, prime,
 * or has at least two distinct prime factors). */
static bool prime_rebase_check(int64_t n, int64_t* p_out, int64_t* k_out) {
    if (n < 4) return false;
    /* n = p^k (k >= 2) iff, for the LARGEST k with an exact integer k-th
     * root r, r is prime: that r is no perfect power itself (64 = 2^6, not
     * 8^2).  Exact roots and a primality test cost microseconds at any size;
     * the trial division this replaces ran to sqrt(n) -- 33M divisions for a
     * 16-digit base, every Simplify pass, on FeynCalc's numeric zero checks. */
    mpz_t m, r;
    mpz_init(m);
    mpz_init(r);
    uint64_t un = (uint64_t)n;
    mpz_import(m, 1, 1, sizeof un, 0, 0, &un);   /* no 64-bit long on LLP64 */
    bool ok = false;
    for (unsigned long k = 63; k >= 2; k--) {
        if (mpz_root(r, m, k)) {
            if (mpz_probab_prime_p(r, 30) > 0) {
                *p_out = (int64_t)mpz_get_ui(r);   /* r <= sqrt(n) < 2^32 */
                *k_out = (int64_t)k;
                ok = true;
            }
            break;
        }
    }
    mpz_clear(m);
    mpz_clear(r);
    return ok;
}

/* Returns true if e contains any Power[c, _] with c an EXPR_INTEGER >= 4
 * that is a perfect prime power.  Cheap structural gate to avoid the full
 * walk + Expand reseed when nothing can fire (the common case). */
static bool has_rebaseable_power(const Expr* e) {
    if (!e || e->type != EXPR_FUNCTION) return false;
    Expr* head = e->data.function.head;
    if (head && head->type == EXPR_SYMBOL && head->data.symbol.name == SYM_Power
        && e->data.function.arg_count == 2) {
        Expr* base = e->data.function.args[0];
        if (base && base->type == EXPR_INTEGER && base->data.integer >= 4) {
            int64_t p, k;
            if (prime_rebase_check(base->data.integer, &p, &k)) return true;
        }
    }
    if (has_rebaseable_power(head)) return true;
    for (size_t i = 0; i < e->data.function.arg_count; i++) {
        if (has_rebaseable_power(e->data.function.args[i])) return true;
    }
    return false;
}

/* Recursive structural copy that rebases every prime-power-base Power.
 * Walks children before checking the current node so nested rebases
 * (e.g. inside an exponent) bubble out.  Caller owns the returned tree. */
static Expr* prime_rebase_copy(const Expr* e) {
    if (!e) return NULL;
    if (e->type != EXPR_FUNCTION) return expr_copy((Expr*)e);

    size_t n = e->data.function.arg_count;
    Expr* new_head = prime_rebase_copy(e->data.function.head);
    Expr** new_args = NULL;
    if (n > 0) {
        new_args = (Expr**)malloc(sizeof(Expr*) * n);
        for (size_t i = 0; i < n; i++) {
            new_args[i] = prime_rebase_copy(e->data.function.args[i]);
        }
    }

    int64_t p_val, k_val;
    if (new_head && new_head->type == EXPR_SYMBOL
        && new_head->data.symbol.name == SYM_Power
        && n == 2 && new_args && new_args[0]
        && new_args[0]->type == EXPR_INTEGER
        && prime_rebase_check(new_args[0]->data.integer, &p_val, &k_val)) {
        /* Build Power[p, Times[k, new_args[1]]] -- new_args[1] is the
         * already-rebased exponent (so nested c'^e' inside the exponent
         * has already been rewritten before we get here). */
        Expr* p_expr = expr_new_integer(p_val);
        Expr* k_expr = expr_new_integer(k_val);
        Expr* times_args[2] = { k_expr, new_args[1] };
        Expr* times_call = expr_new_function(
            expr_new_symbol(SYM_Times), times_args, 2);
        Expr* power_args[2] = { p_expr, times_call };
        Expr* result = expr_new_function(
            expr_new_symbol(SYM_Power), power_args, 2);
        expr_free(new_args[0]);  /* the original integer c */
        free(new_args);
        expr_free(new_head);
        return result;
    }

    Expr* result = expr_new_function(new_head, new_args, n);
    if (new_args) free(new_args);
    return result;
}

static Expr* transform_prime_rebase_impl(const Expr* e) {
    bool dbg = simp_debug_enabled();
    clock_t t0 = dbg ? clock() : 0;

    if (!has_rebaseable_power(e)) {
        Expr* out = expr_copy((Expr*)e);
        if (dbg) simp_debug_log("PrimeRebase", e, out,
                                simp_debug_elapsed_ms(t0));
        return out;
    }

    Expr* rebased = prime_rebase_copy(e);
    if (!rebased) rebased = expr_copy((Expr*)e);

    /* Re-evaluate so canonical Times same-base combine collapses the
     * rebased Power factors (e.g. 2^(2x) * 2^(-x) * 2^(-x) -> 2^0 = 1). */
    Expr* result = eval_and_free(rebased);
    if (!result) result = expr_copy((Expr*)e);

    if (dbg) simp_debug_log("PrimeRebase", e, result,
                            simp_debug_elapsed_ms(t0));
    return result;
}

Expr* transform_prime_rebase(const Expr* e) {
    return simp_memo_wrap(e, "$PrimeRebase", transform_prime_rebase_impl);
}

/* ----------------------------------------------------------------------- */
/* PowerOneify: combine `A * Power[A, e]` -> `Power[A, e+1]` in Times      */
/* ----------------------------------------------------------------------- */

/* Soundness: Power[a, 1] = a holds for ALL a, so
 *     A * Power[A, e] = Power[A, 1] * Power[A, e] = Power[A, e + 1]
 * is universally valid -- no branch cut, no positivity assumption.
 *
 * Why this is needed: Mathilda's Times-canonical-form same-base combine
 * groups factors by the base of any wrapping Power[base, exp].  A bare
 * factor A whose canonical form is itself a Power expression (e.g.
 * Power[x, -1] = 1/x) does NOT get re-bucketed as Power[A, 1] before
 * grouping, so Times[Power[x,-1], Power[Power[x,-1], Log[2]]] keeps the
 * two factors as distinct same-base bucket entries.  This blocks
 *     (1/x)^Log[2] / x - (1/x)^(1 + Log[2])  ->  0
 * from collapsing because the LHS Times can't combine the two (1/x)
 * factors into one.
 *
 * Implementation: walk the tree; in every Times node, look for any pair
 * (i, j) where args[j] = Power[B, e] and args[i] is structurally equal
 * to B.  Replace args[j] with Power[B, e + 1] and drop args[i] (which is
 * the bare A = Power[B, 1] absorbed into the exponent).  Then evaluate so
 * canonical Plus folds the new exponent and so any nested rebase cascades.
 *
 * Inert when no Times node contains an A-and-Power[A,_] pair (the common
 * case): one structural pass, microseconds.
 */

static Expr* power_oneify_walk(const Expr* e) {
    if (!e) return NULL;
    if (e->type != EXPR_FUNCTION) return expr_copy((Expr*)e);

    size_t n = e->data.function.arg_count;
    Expr* new_head = power_oneify_walk(e->data.function.head);
    Expr** new_args = NULL;
    if (n > 0) {
        new_args = (Expr**)malloc(sizeof(Expr*) * n);
        for (size_t i = 0; i < n; i++) {
            new_args[i] = power_oneify_walk(e->data.function.args[i]);
        }
    }

    /* Only Times triggers the implicit-one combine. */
    bool combined = false;
    if (new_head && new_head->type == EXPR_SYMBOL
        && new_head->data.symbol.name == SYM_Times && n >= 2) {
        for (size_t i = 0; i < n; i++) {
            if (!new_args[i]) continue;
            Expr* a = new_args[i];
            for (size_t j = 0; j < n; j++) {
                if (i == j || !new_args[j]) continue;
                Expr* p = new_args[j];
                if (p->type != EXPR_FUNCTION) continue;
                Expr* ph = p->data.function.head;
                if (!(ph && ph->type == EXPR_SYMBOL
                      && ph->data.symbol.name == SYM_Power
                      && p->data.function.arg_count == 2)) continue;
                if (!expr_eq(p->data.function.args[0], a)) continue;
                /* args[i] = A, args[j] = Power[A, e].  Combine. */
                Expr* old_exp = p->data.function.args[1];
                Expr* one = expr_new_integer(1);
                Expr* plus_args[2] = { expr_copy(old_exp), one };
                Expr* new_exp = expr_new_function(
                    expr_new_symbol(SYM_Plus), plus_args, 2);
                Expr* power_args[2] = {
                    expr_copy(p->data.function.args[0]), new_exp };
                Expr* new_power = expr_new_function(
                    expr_new_symbol(SYM_Power), power_args, 2);
                expr_free(new_args[j]);
                new_args[j] = new_power;
                expr_free(new_args[i]);
                new_args[i] = NULL;
                combined = true;
                break;  /* args[i] consumed; move to next i */
            }
        }
    }

    if (combined) {
        /* Compact dropped slots. */
        size_t out_n = 0;
        for (size_t i = 0; i < n; i++) {
            if (new_args[i]) new_args[out_n++] = new_args[i];
        }
        Expr* times_call = expr_new_function(new_head, new_args, out_n);
        free(new_args);
        Expr* result = eval_and_free(times_call);
        if (!result) result = expr_copy((Expr*)e);
        return result;
    }

    Expr* result = expr_new_function(new_head, new_args, n);
    if (new_args) free(new_args);
    return result;
}

static Expr* transform_power_oneify_impl(const Expr* e) {
    bool dbg = simp_debug_enabled();
    clock_t t0 = dbg ? clock() : 0;
    Expr* result = power_oneify_walk(e);
    if (!result) result = expr_copy((Expr*)e);
    if (dbg) simp_debug_log("PowerOneify", e, result,
                            simp_debug_elapsed_ms(t0));
    return result;
}

Expr* transform_power_oneify(const Expr* e) {
    return simp_memo_wrap(e, "$PowerOneify", transform_power_oneify_impl);
}

/* ----------------------------------------------------------------------- */
/* PowerDistribute: distribute Power over Times in three universally       */
/* sound shapes.  Walks the tree once; each shape independently rewrites   */
/* matching nodes in place, then evaluate() is called on the result.       */
/*                                                                         */
/*   (A) Power[neg_int, e]  ->  Power[-1, e] * Power[|neg_int|, e]         */
/*       Soundness: principal-branch identity for any e (real or           */
/*       symbolic).  Mathilda uses principal branches everywhere.           */
/*       Why: lets prime_rebase + Times same-base merge cancel mixed-sign  */
/*       products like (-4)^x * (-2)^(-x) * 2^(-x) -> 1.                   */
/*                                                                         */
/*   (B) Power[Times[c1,...,ck, u1,...,um], e]                             */
/*           ->  Times[c1^e, ..., ck^e, Power[Times[u1,...,um], e]]        */
/*       when each ci is a constant positive (literal positive numeric,    */
/*       or a recognised positive constant symbol like Pi/E/...).          */
/*       Soundness: (a b)^c = a^c b^c whenever a > 0, valid for any b      */
/*       and any c.  Why: collapses identities like                        */
/*           Exp[x] Exp[y] 2^x 2^y - (2 Exp[1])^(x+y) -> 0                 */
/*       which need (2 E)^(x+y) -> 2^(x+y) E^(x+y) to align with the LHS.  */
/*                                                                         */
/*   (C) Power[Times[u1,...,un], e]  ->  Power[u1, e] * ... * Power[un, e] */
/*       and Power[Power[u, p], e]   ->  Power[u, p*e]                     */
/*       when prov_int(ctx, e) (the exponent is provably integer, either   */
/*       as a literal or via an Element[_, Integers] assumption).          */
/*       Soundness: integer exponents distribute through products and      */
/*       through nested Power without branch cuts, for any complex base.   */
/*       Why: handles (y/x)^(-n) - x^n y^(-n) -> 0 under                   */
/*       Element[n, Integers].                                             */
/*                                                                         */
/* All three shapes are inert when no matching node exists.  After any     */
/* rewrite we evaluate() the result so the canonical Times same-base       */
/* merge collapses adjacent Power[u, ?] factors.                           */
/* ----------------------------------------------------------------------- */

static bool is_constant_positive_factor(const Expr* x) {
    if (!x) return false;
    if (numeric_sign(x) == 1) return true;
    /* numeric_sign reads integer and real literals only; a positive Rational
     * (the 1/2 in (z/2)^(4/3)) is just as safe to distribute. */
    int64_t rn, rd;
    if (is_rational((Expr*)x, &rn, &rd) && rn > 0 && rd > 0) return true;
    if (x->type == EXPR_SYMBOL && is_positive_constant_symbol(x->data.symbol.name))
        return true;
    return false;
}

/* A factor (B) may split off: a positive constant, or -- under assumptions --
 * a factor provably positive (la or la^4 given la > 0).  (a b)^c = a^c b^c
 * holds for any b and c once a > 0; without the assumed case
 * Simplify[(-la^4)^s la^(-4 s), Assumptions -> la > 0] stayed as it was
 * where the reference gives (-1)^s, and FeynCalc's projectivity check (a
 * scaling variable surviving Simplify) failed whenever its random primes
 * made the F polynomial negative -- FCFeynmanFindDivergences then reported
 * divergent regions that are not there. */
static bool split_positive_factor(const AssumeCtx* ctx, const Expr* x) {
    if (is_constant_positive_factor(x)) return true;
    return ctx && prov_pos(ctx, x);
}

/* c^e for a split-off positive factor c.  An assumed-positive power b^p
 * (b > 0, p real) goes straight to b^(p e): left as (b^p)^e, the evaluation
 * that follows merges it back with the rest -- (-1)^s (la^4)^s is (-la^4)^s
 * again -- before la^(4 s) can cancel against la^(-4 s). */
static Expr* split_factor_power(const AssumeCtx* ctx, const Expr* c, Expr* e) {
    if (ctx && c->type == EXPR_FUNCTION && c->data.function.head->type == EXPR_SYMBOL &&
        c->data.function.head->data.symbol.name == SYM_Power && c->data.function.arg_count == 2 &&
        prov_pos(ctx, c->data.function.args[0]) && prov_re(ctx, c->data.function.args[1])) {
        Expr* ta[2] = { expr_copy(c->data.function.args[1]), expr_copy(e) };
        Expr* pa[2] = { expr_copy(c->data.function.args[0]),
                        expr_new_function(expr_new_symbol(SYM_Times), ta, 2) };
        return expr_new_function(expr_new_symbol(SYM_Power), pa, 2);
    }
    Expr* pa[2] = { expr_copy((Expr*)c), expr_copy(e) };
    return expr_new_function(expr_new_symbol(SYM_Power), pa, 2);
}

/* ----------------------------------------------------------------------- */
/*   (D) Power[sum, e] -> Product[f_i^(k_i e), f_i > 0] * Power[rest, e]   */
/*       under assumptions, for e not provably an integer.  The sum's      */
/*       rational-function normal form Together[b] = N/D is factored over  */
/*       Q (FactorList): b = c Prod f_i^k_i.  Every factor PROVABLY        */
/*       POSITIVE under the assumptions (prov_pos) is split off as         */
/*       f_i^(k_i e); the others stay together inside one power.           */
/*       A real factor to an even power, f^(2j), is |f|^(2j) >= 0 and      */
/*       splits as |f|^(2j e) (also when the base is f^(2j) itself).        */
/*       Soundness: for P > 0 real, (P R)^e = P^e R^e on the principal     */
/*       branch for every complex R and e, and P^e = Prod f_i^(k_i e)      */
/*       when every f_i > 0 (arguments add, all zero).  Why: a radicand    */
/*       that is a quotient in disguise -- 1 + 1/x^2 = (1 + x^2)/x^2 --    */
/*       is a Plus, out of reach of (B), so                                */
/*           Simplify[(1 + 1/x^2)^(3/2) - (1 + x^2)^(3/2)/x^3, x > 0]       */
/*       stayed as it was; split, the two terms are the same canonical     */
/*       product and cancel.                                               */
/* ----------------------------------------------------------------------- */

/* e mentions a variable: a symbol that is not a known constant (Pi, E, I). */
static bool fs_has_variable(const Expr* e) {
    if (!e) return false;
    if (e->type == EXPR_SYMBOL)
        return e->data.symbol.name != SYM_I && !is_positive_constant_symbol(e->data.symbol.name);
    if (e->type != EXPR_FUNCTION) return false;
    for (size_t i = 0; i < e->data.function.arg_count; i++)
        if (fs_has_variable(e->data.function.args[i])) return true;
    return false;
}

/* The sum base under assumptions: a Plus mentioning a variable (the gate; the
 * factoring happens only in the rewrite). */
static bool factor_split_candidate(const Expr* base, const Expr* exp_, const AssumeCtx* ctx) {
    if (!ctx || !ctx->count || !base || base->type != EXPR_FUNCTION) return false;
    if (base->data.function.head->type != EXPR_SYMBOL) return false;
    const char* h = base->data.function.head->data.symbol.name;
    /* a sum, or an even power f^(2j) of a real f (|f|^(2j)) */
    bool even_pow = h == SYM_Power && base->data.function.arg_count == 2
        && base->data.function.args[1]->type == EXPR_INTEGER
        && base->data.function.args[1]->data.integer % 2 == 0;
    if (h != SYM_Plus && !even_pow) return false;
    if (prov_int(ctx, exp_)) return false;          /* (C) and the polynomial pipeline */
    return fs_has_variable(base);
}

/* Shape (D); a new owned product, or NULL when no factor splits off.  base and
 * exp_ borrowed. */
static Expr* power_factor_split(const Expr* base, const Expr* exp_, const AssumeCtx* ctx) {
    Expr* tg = eval_and_free(expr_new_function(expr_new_symbol(SYM_Together),
                   (Expr*[]){ expr_copy((Expr*)base) }, 1));
    Expr* fl = tg ? eval_and_free(expr_new_function(expr_new_symbol(SYM_FactorList),
                   (Expr*[]){ tg }, 1)) : NULL;
    if (!fl || fl->type != EXPR_FUNCTION || fl->data.function.head->type != EXPR_SYMBOL
        || fl->data.function.head->data.symbol.name != SYM_List) { if (fl) expr_free(fl); return NULL; }
    size_t np = fl->data.function.arg_count;
    Expr** pos = (Expr**)malloc(sizeof(Expr*) * (np + 1));
    Expr** rest = (Expr**)malloc(sizeof(Expr*) * (np + 1));
    size_t npos = 0, nrest = 0, nvar_pos = 0;
    bool ok = true;
    for (size_t i = 0; i < np && ok; i++) {
        const Expr* pr = fl->data.function.args[i];
        if (pr->type != EXPR_FUNCTION || pr->data.function.arg_count != 2
            || pr->data.function.head->type != EXPR_SYMBOL
            || pr->data.function.head->data.symbol.name != SYM_List) { ok = false; break; }
        const Expr* f = pr->data.function.args[0];
        const Expr* k = pr->data.function.args[1];
        if (f->type == EXPR_INTEGER && f->data.integer == 1) continue;
        if (split_positive_factor(ctx, f)) {
            /* f^(k e) */
            Expr* ke = expr_new_function(expr_new_symbol(SYM_Times),
                           (Expr*[]){ expr_copy((Expr*)k), expr_copy((Expr*)exp_) }, 2);
            pos[npos++] = expr_new_function(expr_new_symbol(SYM_Power),
                              (Expr*[]){ expr_copy((Expr*)f), ke }, 2);
            if (fs_has_variable(f)) nvar_pos++;
        } else if (k->type == EXPR_INTEGER && k->data.integer % 2 == 0 && fs_has_variable(f)
                   && prov_re(ctx, f)) {
            /* a real f to an even power is |f|^k >= 0, so it splits as
             * |f|^(k e): (x^6)^(1/3) is x^2 for real x, (x^2 + 2 x y + y^2)^(1/2)
             * is |x + y| */
            Expr* ke = expr_new_function(expr_new_symbol(SYM_Times),
                           (Expr*[]){ expr_copy((Expr*)k), expr_copy((Expr*)exp_) }, 2);
            Expr* af = expr_new_function(expr_new_symbol(SYM_Abs), (Expr*[]){ expr_copy((Expr*)f) }, 1);
            pos[npos++] = expr_new_function(expr_new_symbol(SYM_Power), (Expr*[]){ af, ke }, 2);
            nvar_pos++;
        } else {
            rest[nrest++] = expr_new_function(expr_new_symbol(SYM_Power),
                                (Expr*[]){ expr_copy((Expr*)f), expr_copy((Expr*)k) }, 2);
        }
    }
    expr_free(fl);
    Expr* out = NULL;
    if (ok && nvar_pos > 0) {
        if (nrest > 0) {
            Expr* rb = nrest == 1 ? rest[0] : expr_new_function(expr_new_symbol(SYM_Times), rest, nrest);
            pos[npos++] = expr_new_function(expr_new_symbol(SYM_Power),
                              (Expr*[]){ rb, expr_copy((Expr*)exp_) }, 2);
            nrest = 0;                              /* adopted */
        }
        out = npos == 1 ? pos[0] : expr_new_function(expr_new_symbol(SYM_Times), pos, npos);
        npos = 0;                                   /* adopted */
    }
    for (size_t i = 0; i < npos; i++) expr_free(pos[i]);
    for (size_t i = 0; i < nrest; i++) expr_free(rest[i]);
    free(pos);
    free(rest);
    return out;
}

/* Cheap structural gate for shape (A). */
static bool has_distributable_power(const Expr* e, const AssumeCtx* ctx) {
    if (!e || e->type != EXPR_FUNCTION) return false;
    Expr* head = e->data.function.head;
    if (head && head->type == EXPR_SYMBOL && head->data.symbol.name == SYM_Power
        && e->data.function.arg_count == 2) {
        Expr* base = e->data.function.args[0];
        Expr* exp_  = e->data.function.args[1];
        /* (A) negative integer base */
        if (base && base->type == EXPR_INTEGER && base->data.integer < -1)
            return true;
        /* (B)/(C) Power[Times[...], e] */
        if (base && base->type == EXPR_FUNCTION && base->data.function.head
            && base->data.function.head->type == EXPR_SYMBOL
            && base->data.function.head->data.symbol.name == SYM_Times
            && base->data.function.arg_count > 0) {
            /* (B) any constant-positive factor? */
            for (size_t i = 0; i < base->data.function.arg_count; i++) {
                if (split_positive_factor(ctx, base->data.function.args[i]))
                    return true;
            }
            /* (C) integer exponent triggers full distribute */
            if (prov_int(ctx, exp_)) return true;
        }
        /* (D) a sum base under assumptions */
        if (factor_split_candidate(base, exp_, ctx)) return true;
        /* (C) Power[Power[u, p], e] with e integer */
        if (base && base->type == EXPR_FUNCTION && base->data.function.head
            && base->data.function.head->type == EXPR_SYMBOL
            && base->data.function.head->data.symbol.name == SYM_Power
            && base->data.function.arg_count == 2
            && prov_int(ctx, exp_)) {
            return true;
        }
    }
    if (has_distributable_power(head, ctx)) return true;
    for (size_t i = 0; i < e->data.function.arg_count; i++) {
        if (has_distributable_power(e->data.function.args[i], ctx)) return true;
    }
    return false;
}

static Expr* power_distribute_walk(const Expr* e, const AssumeCtx* ctx) {
    if (!e) return NULL;
    if (e->type != EXPR_FUNCTION) return expr_copy((Expr*)e);

    size_t n = e->data.function.arg_count;
    Expr* new_head = power_distribute_walk(e->data.function.head, ctx);
    Expr** new_args = NULL;
    if (n > 0) {
        new_args = (Expr**)malloc(sizeof(Expr*) * n);
        for (size_t i = 0; i < n; i++) {
            new_args[i] = power_distribute_walk(e->data.function.args[i], ctx);
        }
    }

    /* Only Power[_, _] triggers any rewrite at this level. */
    if (!(new_head && new_head->type == EXPR_SYMBOL
          && new_head->data.symbol.name == SYM_Power
          && n == 2 && new_args && new_args[0] && new_args[1])) {
        Expr* result = expr_new_function(new_head, new_args, n);
        if (new_args) free(new_args);
        return result;
    }

    Expr* base = new_args[0];
    Expr* exp_ = new_args[1];

    /* (A) Power[neg_int, e] -> Power[-1, e] * Power[|neg_int|, e] */
    if (base->type == EXPR_INTEGER && base->data.integer < -1) {
        int64_t v = base->data.integer;
        Expr* p1_args[2] = { expr_new_integer(-1), expr_copy(exp_) };
        Expr* p1 = expr_new_function(expr_new_symbol(SYM_Power), p1_args, 2);
        Expr* p2_args[2] = { expr_new_integer(-v), exp_ };
        Expr* p2 = expr_new_function(expr_new_symbol(SYM_Power), p2_args, 2);
        Expr* tm_args[2] = { p1, p2 };
        Expr* tm = expr_new_function(expr_new_symbol(SYM_Times), tm_args, 2);
        expr_free(base);             /* original neg-int base */
        free(new_args);
        expr_free(new_head);
        return tm;
    }

    /* (B) and (C) Power[Times[args...], e] */
    if (base->type == EXPR_FUNCTION && base->data.function.head
        && base->data.function.head->type == EXPR_SYMBOL
        && base->data.function.head->data.symbol.name == SYM_Times
        && base->data.function.arg_count > 0) {
        size_t bn = base->data.function.arg_count;
        Expr** ba = base->data.function.args;
        bool exp_is_int = prov_int(ctx, exp_);

        /* (C) integer exponent: distribute over every factor. */
        if (exp_is_int) {
            Expr** powers = (Expr**)malloc(sizeof(Expr*) * bn);
            for (size_t i = 0; i < bn; i++) {
                Expr* pa[2] = { expr_copy(ba[i]), expr_copy(exp_) };
                powers[i] = expr_new_function(
                    expr_new_symbol(SYM_Power), pa, 2);
            }
            Expr* tm = expr_new_function(
                expr_new_symbol(SYM_Times), powers, bn);
            free(powers);   /* expr_new_function copies the array; free the heap holder */
            expr_free(base);
            expr_free(exp_);
            free(new_args);
            expr_free(new_head);
            return tm;
        }

        /* (B) split off constant-positive factors. */
        size_t pos_count = 0;
        for (size_t i = 0; i < bn; i++) {
            if (split_positive_factor(ctx, ba[i])) pos_count++;
        }
        if (pos_count > 0 && pos_count < bn) {
            /* Split: pos_count Power[ci, e] factors + Power[Times[rest], e] */
            Expr** out = (Expr**)malloc(sizeof(Expr*) * (pos_count + 1));
            size_t out_i = 0;
            size_t rest_n = bn - pos_count;
            Expr** rest = (Expr**)malloc(sizeof(Expr*) * rest_n);
            size_t rest_i = 0;
            for (size_t i = 0; i < bn; i++) {
                if (split_positive_factor(ctx, ba[i])) {
                    out[out_i++] = split_factor_power(ctx, ba[i], exp_);
                } else {
                    rest[rest_i++] = expr_copy(ba[i]);
                }
            }
            Expr* rest_times;
            if (rest_n == 1) {
                rest_times = rest[0];
                free(rest);
            } else {
                rest_times = expr_new_function(
                    expr_new_symbol(SYM_Times), rest, rest_n);
            }
            Expr* pa[2] = { rest_times, expr_copy(exp_) };
            out[out_i++] = expr_new_function(
                expr_new_symbol(SYM_Power), pa, 2);
            Expr* tm = expr_new_function(
                expr_new_symbol(SYM_Times), out, pos_count + 1);
            free(out);   /* expr_new_function copies the array; free the heap holder */
            expr_free(base);
            expr_free(exp_);
            free(new_args);
            expr_free(new_head);
            return tm;
        }
        if (pos_count == bn) {
            /* All factors constant-positive: full distribute. */
            Expr** powers = (Expr**)malloc(sizeof(Expr*) * bn);
            for (size_t i = 0; i < bn; i++) {
                Expr* pa[2] = { expr_copy(ba[i]), expr_copy(exp_) };
                powers[i] = expr_new_function(
                    expr_new_symbol(SYM_Power), pa, 2);
            }
            Expr* tm = expr_new_function(
                expr_new_symbol(SYM_Times), powers, bn);
            free(powers);   /* expr_new_function copies the array; free the heap holder */
            expr_free(base);
            expr_free(exp_);
            free(new_args);
            expr_free(new_head);
            return tm;
        }
    }

    /* (C) Power[Power[u, p], e] -> Power[u, p*e] when e provably integer. */
    if (base->type == EXPR_FUNCTION && base->data.function.head
        && base->data.function.head->type == EXPR_SYMBOL
        && base->data.function.head->data.symbol.name == SYM_Power
        && base->data.function.arg_count == 2
        && prov_int(ctx, exp_)) {
        Expr* u  = base->data.function.args[0];
        Expr* p  = base->data.function.args[1];
        Expr* tm_args[2] = { expr_copy(p), exp_ };
        Expr* prod = expr_new_function(expr_new_symbol(SYM_Times), tm_args, 2);
        Expr* pa[2] = { expr_copy(u), prod };
        Expr* po = expr_new_function(expr_new_symbol(SYM_Power), pa, 2);
        expr_free(base);
        free(new_args);
        expr_free(new_head);
        return po;
    }

    /* (D) Power[sum, e]: split the provably positive factors of its
     * factored rational normal form */
    if (factor_split_candidate(base, exp_, ctx)) {
        Expr* sp = power_factor_split(base, exp_, ctx);
        if (sp) {
            expr_free(base);
            expr_free(exp_);
            free(new_args);
            expr_free(new_head);
            return sp;
        }
    }

    Expr* result = expr_new_function(new_head, new_args, n);
    if (new_args) free(new_args);
    return result;
}

static Expr* transform_power_distribute_impl(const Expr* e,
                                              const AssumeCtx* ctx) {
    bool dbg = simp_debug_enabled();
    clock_t t0 = dbg ? clock() : 0;

    if (!has_distributable_power(e, ctx)) {
        Expr* out = expr_copy((Expr*)e);
        if (dbg) simp_debug_log("PowerDistribute", e, out,
                                simp_debug_elapsed_ms(t0));
        return out;
    }

    Expr* split = power_distribute_walk(e, ctx);
    if (!split) split = expr_copy((Expr*)e);

    /* Re-evaluate so canonical Times same-base merge collapses the
     * newly-introduced Power[u, e] factors against existing same-base
     * factors elsewhere in the surrounding Times. */
    Expr* result = eval_and_free(split);
    if (!result) result = expr_copy((Expr*)e);

    if (dbg) simp_debug_log("PowerDistribute", e, result,
                            simp_debug_elapsed_ms(t0));
    return result;
}

/* Note: ctx-dependent, so we cannot use simp_memo_wrap (which keys on
 * the input expression alone).  PowerDistribute is invoked at most a
 * few times per Simplify call from simp_dispatch and is structurally
 * cheap (single tree walk, no recursive search), so the caching loss
 * is negligible. */
Expr* transform_power_distribute(const Expr* e,
                                         const AssumeCtx* ctx) {
    return transform_power_distribute_impl(e, ctx);
}

/* ----------------------------------------------------------------------- */
/* PowerContent: (c u)^e -> c^e u^e for the positive content c of a sum    */
/* ----------------------------------------------------------------------- */

/* A sum base with positive rational content c != 1 under a non-integer
 * exponent:
 *      Power[Plus[c t1, ..., c tn], e]  ->  c^e * Power[Plus[t1, ..., tn], e]
 * Soundness: c > 0, so arg(c u) = arg(u) and (c u)^e = c^e u^e on the
 * principal branch for every complex u and e.  The content is the positive
 * gcd of the terms' rational coefficients, so the sign of the sum is left
 * inside: (-4 a - 4 b)^e gives 4^e (-a - b)^e, never (-4)^e (a + b)^e.
 *
 * Why: the content is otherwise invisible inside a power.  Factor and
 * FactorTerms do not run on expressions with non-integer powers, and Times
 * only splits a power of an explicit product, so 4^e (a + b)^e and
 * (4 a + 4 b)^e never met: (4^e (a + b)^e)/(4 a + 4 b)^e stayed as it was
 * (issue #126).  Rewritten, it evaluates to 1, and Sqrt[4 a + 4 b] becomes
 * 2 Sqrt[a + b].  Integer exponents are left to the polynomial pipeline
 * (Factor reaches them there).  Inexact coefficients are left alone. */

/* The coefficient of a term as a rational in q, or false for an inexact /
 * complex coefficient.  A term with no numeric factor has coefficient 1. */
static bool power_content_term_coeff(const Expr* t, mpq_t q) {
    const Expr* c = t;
    if (t->type == EXPR_FUNCTION && t->data.function.head->type == EXPR_SYMBOL &&
        t->data.function.head->data.symbol.name == SYM_Times && t->data.function.arg_count > 0)
        c = t->data.function.args[0];
    if (expr_is_integer_like(c)) {
        mpz_t z; expr_to_mpz(c, z);
        mpq_set_z(q, z); mpz_clear(z);
        return true;
    }
    if (c->type == EXPR_FUNCTION && c->data.function.head->type == EXPR_SYMBOL &&
        c->data.function.head->data.symbol.name == SYM_Rational && c->data.function.arg_count == 2 &&
        expr_is_integer_like(c->data.function.args[0]) && expr_is_integer_like(c->data.function.args[1])) {
        mpz_t n, d;
        expr_to_mpz(c->data.function.args[0], n);
        expr_to_mpz(c->data.function.args[1], d);
        mpq_set_num(q, n); mpq_set_den(q, d); mpq_canonicalize(q);
        mpz_clear(n); mpz_clear(d);
        return true;
    }
    /* any other leading factor: a number we cannot take content from (Real,
     * Complex) or a non-number (coefficient 1) */
    if (c->type == EXPR_REAL || head_is(c, SYM_Complex)) return false;
#ifdef USE_MPFR
    if (c->type == EXPR_MPFR) return false;
#endif
    mpq_set_ui(q, 1, 1);
    return true;
}

/* The positive rational content of the Plus p as an Expr, or NULL when it is
 * 1 or cannot be taken. */
static Expr* power_content_of_sum(const Expr* p) {
    mpz_t g, l;                     /* gcd of numerators, lcm of denominators */
    mpz_init(g); mpz_init(l);
    mpz_set_ui(l, 1);
    mpq_t q; mpq_init(q);
    bool ok = true;
    for (size_t i = 0; i < p->data.function.arg_count && ok; i++) {
        if (!power_content_term_coeff(p->data.function.args[i], q)) { ok = false; break; }
        mpz_gcd(g, g, mpq_numref(q));
        mpz_lcm(l, l, mpq_denref(q));
    }
    Expr* out = NULL;
    if (ok && mpz_sgn(g) != 0 && !(mpz_cmp_ui(g, 1) == 0 && mpz_cmp_ui(l, 1) == 0)) {
        Expr* num = expr_bigint_normalize(expr_new_bigint_from_mpz(g));
        Expr* den = expr_bigint_normalize(expr_new_bigint_from_mpz(l));
        out = eval_and_free(expr_new_function(expr_new_symbol(SYM_Rational),
                                              (Expr*[]){ num, den }, 2));
    }
    mpq_clear(q); mpz_clear(g); mpz_clear(l);
    return out;
}

static bool power_content_candidate(const Expr* e) {
    return head_is(e, SYM_Power) && e->data.function.arg_count == 2 &&
           head_is(e->data.function.args[0], SYM_Plus) &&
           !expr_is_integer_like(e->data.function.args[1]);
}

static bool has_power_content(const Expr* e) {
    if (!e || e->type != EXPR_FUNCTION) return false;
    if (power_content_candidate(e)) {
        Expr* c = power_content_of_sum(e->data.function.args[0]);
        if (c) { expr_free(c); return true; }
    }
    if (has_power_content(e->data.function.head)) return true;
    for (size_t i = 0; i < e->data.function.arg_count; i++)
        if (has_power_content(e->data.function.args[i])) return true;
    return false;
}

static Expr* power_content_walk(const Expr* e) {
    if (!e || e->type != EXPR_FUNCTION) return expr_copy((Expr*)e);
    size_t n = e->data.function.arg_count;
    Expr* head = power_content_walk(e->data.function.head);
    Expr** args = n ? malloc(sizeof(Expr*) * n) : NULL;
    for (size_t i = 0; i < n; i++) args[i] = power_content_walk(e->data.function.args[i]);
    Expr* out = expr_new_function(head, args, n);
    free(args);
    if (!power_content_candidate(out)) return out;
    Expr* sum = out->data.function.args[0];
    Expr* c = power_content_of_sum(sum);
    if (!c) return out;
    /* u = sum / c, term by term (Times does not distribute over Plus) */
    size_t m = sum->data.function.arg_count;
    Expr** terms = malloc(sizeof(Expr*) * m);
    for (size_t i = 0; i < m; i++)
        terms[i] = eval_and_free(expr_new_function(expr_new_symbol(SYM_Times),
            (Expr*[]){ eval_and_free(expr_new_function(expr_new_symbol(SYM_Power),
                           (Expr*[]){ expr_copy(c), expr_new_integer(-1) }, 2)),
                       expr_copy(sum->data.function.args[i]) }, 2));
    Expr* u = eval_and_free(expr_new_function(expr_new_symbol(SYM_Plus), terms, m));
    free(terms);
    Expr* ex = out->data.function.args[1];
    Expr* r = expr_new_function(expr_new_symbol(SYM_Times),
        (Expr*[]){ expr_new_function(expr_new_symbol(SYM_Power), (Expr*[]){ c, expr_copy(ex) }, 2),
                   expr_new_function(expr_new_symbol(SYM_Power), (Expr*[]){ u, expr_copy(ex) }, 2) }, 2);
    expr_free(out);
    return r;
}

/* NULL when no power of a sum carries a content; otherwise the rewritten,
 * evaluated expression. */
Expr* transform_power_content(const Expr* e) {
    bool dbg = simp_debug_enabled();
    clock_t t0 = dbg ? clock() : 0;
    if (!has_power_content(e)) return NULL;
    Expr* result = eval_and_free(power_content_walk(e));
    if (dbg) simp_debug_log("PowerContent", e, result, simp_debug_elapsed_ms(t0));
    return result;
}

/* ----------------------------------------------------------------------- */
/* NegativeBasePower: c^(k + r) -> c^k c^r, c < 0 rational, k exact     */
/* ----------------------------------------------------------------------- */

/* Soundness: c^z is Exp[z Log[c]] on the principal branch, so
 * c^(k + r) = c^k c^r for every c != 0 and every complex k and r.  With k an
 * exact number, c^k evaluates (to a rational, -1, I, ...) or stays a
 * numeric radical:
 *     (-1)^(2 + n) -> (-1)^n,    (-1)^(1 + x) a -> -(-1)^x a,
 *     (-1)^(1/2 + x) -> I (-1)^x,
 *     -(-4)^(-1 + x) 3^x -> (-4)^x 3^x/4 -> (-3)^x 4^(-1 + x).
 * Why: Times writes a split negative power's sign as (-1)^e with e as it
 * came ((-2)^(n + 2) (-4) x is (-1)^(3 + n) 2^(4 + n) x), and nothing else
 * takes the number out of the exponent of a negative base, where Times
 * cannot fold it back in (for a positive base it does: 2 2^x is 2^(1 + x)).
 * The rewrite is score-gated by the caller; (-1)^(3 + 2 x) stays,
 * -(-1)^(2 x) being costlier. */
static bool negative_base_power_split(const Expr* e, Expr** k_out, Expr** r_out) {
    if (!head_is(e, SYM_Power) || e->data.function.arg_count != 2) return false;
    const Expr* b = e->data.function.args[0];
    const Expr* x = e->data.function.args[1];
    int64_t bn, bd;
    bool neg_base = (b->type == EXPR_INTEGER && b->data.integer < 0) ||
                    (is_rational((Expr*)b, &bn, &bd) && bn < 0);
    if (!neg_base || !head_is(x, SYM_Plus)) return false;
    size_t n = x->data.function.arg_count;
    Expr** ks = malloc(sizeof(Expr*) * n);
    Expr** rs = malloc(sizeof(Expr*) * n);
    size_t nk = 0, nr = 0;
    for (size_t i = 0; i < n; i++) {
        Expr* t = x->data.function.args[i];
        if (expr_is_integer_like(t) || is_rational(t, NULL, NULL)) ks[nk++] = expr_copy(t);
        else rs[nr++] = expr_copy(t);
    }
    if (nk == 0 || nr == 0) {
        for (size_t i = 0; i < nk; i++) expr_free(ks[i]);
        for (size_t i = 0; i < nr; i++) expr_free(rs[i]);
        free(ks); free(rs);
        return false;
    }
    *k_out = nk == 1 ? ks[0] : eval_and_free(expr_new_function(expr_new_symbol(SYM_Plus), ks, nk));
    *r_out = nr == 1 ? rs[0] : expr_new_function(expr_new_symbol(SYM_Plus), rs, nr);
    free(ks); free(rs);
    return true;
}

static bool has_negative_base_power(const Expr* e) {
    if (!e || e->type != EXPR_FUNCTION) return false;
    Expr *k, *r;
    if (negative_base_power_split(e, &k, &r)) { expr_free(k); expr_free(r); return true; }
    if (has_negative_base_power(e->data.function.head)) return true;
    for (size_t i = 0; i < e->data.function.arg_count; i++)
        if (has_negative_base_power(e->data.function.args[i])) return true;
    return false;
}

static Expr* negative_base_power_walk(const Expr* e) {
    if (!e || e->type != EXPR_FUNCTION) return expr_copy((Expr*)e);
    size_t n = e->data.function.arg_count;
    Expr* head = negative_base_power_walk(e->data.function.head);
    Expr** args = n ? malloc(sizeof(Expr*) * n) : NULL;
    for (size_t i = 0; i < n; i++) args[i] = negative_base_power_walk(e->data.function.args[i]);
    Expr* out = expr_new_function(head, args, n);
    free(args);
    Expr *k, *r;
    if (!negative_base_power_split(out, &k, &r)) return out;
    Expr* b = out->data.function.args[0];
    Expr* res = expr_new_function(expr_new_symbol(SYM_Times),
        (Expr*[]){ expr_new_function(expr_new_symbol(SYM_Power), (Expr*[]){ expr_copy(b), k }, 2),
                   expr_new_function(expr_new_symbol(SYM_Power), (Expr*[]){ expr_copy(b), r }, 2) }, 2);
    expr_free(out);
    return res;
}

/* NULL when no c^(k + r) with c < 0 occurs; otherwise the rewritten,
 * evaluated expression. */
Expr* transform_negative_base_power(const Expr* e) {
    bool dbg = simp_debug_enabled();
    clock_t t0 = dbg ? clock() : 0;
    if (!has_negative_base_power(e)) return NULL;
    Expr* result = eval_and_free(negative_base_power_walk(e));
    if (dbg) simp_debug_log("NegativeBasePower", e, result, simp_debug_elapsed_ms(t0));
    return result;
}

/* ----------------------------------------------------------------------- */
/* RadicalCanon: split Power[Rational[a,b],q] and rationalise -p/q powers  */
/* ----------------------------------------------------------------------- */

/* Two related canonicalisations that Mathilda's standard Power evaluator
 * does NOT do, and which leave equivalent expressions in distinct shapes:
 *
 * (1)  Power[Rational[a, b], q]                       (a, b positive ints)
 *           ->  Power[a, q] * Power[b, -q]
 *      Soundness: a, b > 0, so (a/b)^q = a^q * b^(-q) for all complex q
 *      with no branch cut.  Worked example:
 *          Sqrt[1/2] = Power[Rational[1,2], 1/2]
 *                    -> Power[1, 1/2] * Power[2, -1/2]
 *                    -> 1/Sqrt[2]                    (after evaluate)
 *
 * (2)  Power[a, q]                          (a positive int >= 2,
 *                                            q rational, q < 0, denom > 1)
 *           ->  Power[a, r] * Rational[1, a^k]
 *      where k = ceil(-q) >= 1, r = q + k in [0, 1).
 *      Soundness: a > 0, so (a)^q = (a)^r / a^k.  Not folded back by
 *      canonical Times because Rational[1, a^k] occupies a distinct base
 *      bucket from Power[a, r].  Worked example:
 *          Power[2, -1/2]  ->  Power[2, 1/2] * Rational[1, 2]
 *                            =  Sqrt[2] / 2
 *
 * Why both: (1) alone pushes Sqrt[1/2] to 1/Sqrt[2] but leaves it in
 * the negative-exponent form; the surrounding additive context still
 * doesn't see it as same-shape with a Sqrt[2]/6 sibling.  (2) finishes
 * the job by rationalising the denominator so additive cancellations
 * fire.
 *
 * Coverage:
 *     Cos[x]/Sqrt[6] + Sin[x]/Sqrt[2] + Cos[y]/(3 Sqrt[6]) +
 *     Sin[y]/(3 Sqrt[2]) - (Sqrt[6]/3) Sin[x+Pi/6] -
 *     (Sqrt[6]/9) Sin[y+Pi/6]                                  ->  0
 *
 * Inert when the input contains no Power[Rational, _] or no
 * Power[positive_int, negative_rational].
 */

/* Compute a^k with overflow-guard.  Returns false on overflow or
 * a, k out of range; the caller falls back to leaving the term alone. */
static bool radical_canon_pow_int(int64_t a, int64_t k, int64_t* out) {
    if (k < 0 || k > 62) return false;
    int64_t v = 1;
    for (int64_t i = 0; i < k; i++) {
        if (a != 0 && v > INT64_MAX / (a > 0 ? a : -a)) return false;
        v *= a;
    }
    *out = v;
    return true;
}

/* Match Rational[num, den] with den > 1, returning num and den.  The
 * canonical evaluator never produces Rational[_, 1] (it folds to a bare
 * integer) so we only see denominator > 1 here. */
static bool radical_canon_get_rational(const Expr* e,
                                        int64_t* num, int64_t* den) {
    if (!e || e->type != EXPR_FUNCTION) return false;
    if (!e->data.function.head ||
        e->data.function.head->type != EXPR_SYMBOL ||
        e->data.function.head->data.symbol.name != SYM_Rational) return false;
    if (e->data.function.arg_count != 2) return false;
    Expr* na = e->data.function.args[0];
    Expr* da = e->data.function.args[1];
    if (na->type != EXPR_INTEGER || da->type != EXPR_INTEGER) return false;
    *num = na->data.integer;
    *den = da->data.integer;
    return true;
}

/* If e = Power[positive_integer_>=2, Rational[num<0, den>1]], rewrite to
 *     Times[Power[a, Rational[r_num, den]], Rational[1, a^k]]
 * Returns NULL when the rule does not apply. */
static Expr* radical_canon_rationalise_negexp(const Expr* e) {
    if (!e || e->type != EXPR_FUNCTION) return NULL;
    if (!e->data.function.head ||
        e->data.function.head->type != EXPR_SYMBOL ||
        e->data.function.head->data.symbol.name != SYM_Power) return NULL;
    if (e->data.function.arg_count != 2) return NULL;
    Expr* base = e->data.function.args[0];
    Expr* exp  = e->data.function.args[1];
    if (base->type != EXPR_INTEGER || base->data.integer < 2) return NULL;
    int64_t num, den;
    if (!radical_canon_get_rational(exp, &num, &den)) return NULL;
    if (num >= 0 || den <= 1) return NULL;

    int64_t a = base->data.integer;
    int64_t neg_num = -num;
    int64_t k = neg_num / den;
    if (neg_num % den != 0) k++;
    int64_t r_num = num + k * den;  /* r_num in [0, den) */

    int64_t a_k;
    if (!radical_canon_pow_int(a, k, &a_k)) return NULL;
    if (a_k < 1) return NULL;

    /* Build Power[a, Rational[r_num, den]].  When r_num == 0, Power
     * evaluates to 1; when r_num == den (impossible here since
     * r_num < den), Power[a, 1] = a. */
    Expr* pow_args[2] = {
        expr_new_integer(a),
        expr_new_function(
            expr_new_symbol(SYM_Rational),
            (Expr*[]){ expr_new_integer(r_num), expr_new_integer(den) }, 2)
    };
    Expr* pow_call = expr_new_function(
        expr_new_symbol(SYM_Power), pow_args, 2);

    /* Rational[1, a^k].  When a^k == 1 (impossible for a >= 2, k >= 1),
     * the evaluator folds to the integer 1. */
    Expr* recip = expr_new_function(
        expr_new_symbol(SYM_Rational),
        (Expr*[]){ expr_new_integer(1), expr_new_integer(a_k) }, 2);

    Expr* times_args[2] = { pow_call, recip };
    Expr* times_call = expr_new_function(
        expr_new_symbol(SYM_Times), times_args, 2);
    Expr* out = evaluate(times_call);
    if (!out) out = expr_copy(times_call);  /* fall back to unevaluated form */
    expr_free(times_call);
    return out;
}

/* If e = Power[Rational[a, b], q] with positive integers a, b > 1,
 * rewrite to Times[Power[a, q], Power[b, -q]].  Returns NULL when not
 * applicable. */
static Expr* radical_canon_split_rational_base(const Expr* e) {
    if (!e || e->type != EXPR_FUNCTION) return NULL;
    if (!e->data.function.head ||
        e->data.function.head->type != EXPR_SYMBOL ||
        e->data.function.head->data.symbol.name != SYM_Power) return NULL;
    if (e->data.function.arg_count != 2) return NULL;
    Expr* base = e->data.function.args[0];
    Expr* exp  = e->data.function.args[1];
    int64_t a, b;
    if (!radical_canon_get_rational(base, &a, &b)) return NULL;
    if (a < 1 || b < 2) return NULL;

    /* Power[a, q] * Power[b, -q].  a may be 1 (Sqrt[1/n] case): then
     * Power[1, q] evaluates to 1 and we're left with Power[b, -q]. */
    Expr* pow_a_args[2] = {
        expr_new_integer(a), expr_copy(exp)
    };
    Expr* pow_a = expr_new_function(
        expr_new_symbol(SYM_Power), pow_a_args, 2);

    Expr* neg_exp_args[2] = {
        expr_new_integer(-1), expr_copy(exp)
    };
    Expr* neg_exp = expr_new_function(
        expr_new_symbol(SYM_Times), neg_exp_args, 2);
    Expr* pow_b_args[2] = {
        expr_new_integer(b), neg_exp
    };
    Expr* pow_b = expr_new_function(
        expr_new_symbol(SYM_Power), pow_b_args, 2);

    Expr* times_args[2] = { pow_a, pow_b };
    Expr* times_call = expr_new_function(
        expr_new_symbol(SYM_Times), times_args, 2);
    Expr* out = eval_and_free(times_call);
    return out;
}

/* Recursive walker: applies both rules at each Power node and recurses
 * into children.  Returns a freshly allocated tree (caller owns). */
static Expr* radical_canon_walk(const Expr* e) {
    if (!e) return NULL;
    if (e->type != EXPR_FUNCTION) return expr_copy((Expr*)e);

    size_t n = e->data.function.arg_count;
    Expr* new_head = radical_canon_walk(e->data.function.head);
    Expr** new_args = NULL;
    if (n > 0) {
        new_args = (Expr**)malloc(sizeof(Expr*) * n);
        for (size_t i = 0; i < n; i++) {
            new_args[i] = radical_canon_walk(e->data.function.args[i]);
        }
    }

    Expr* rebuilt = expr_new_function(new_head, new_args, n);
    if (new_args) free(new_args);

    /* Try Rational-base split first (may produce a Power node that the
     * negative-exponent rule then handles). */
    Expr* split = radical_canon_split_rational_base(rebuilt);
    if (split) {
        expr_free(rebuilt);
        rebuilt = split;
    }
    Expr* rat = radical_canon_rationalise_negexp(rebuilt);
    if (rat) {
        expr_free(rebuilt);
        rebuilt = rat;
    }
    return rebuilt;
}

static Expr* transform_radical_canon_impl(const Expr* e) {
    bool dbg = simp_debug_enabled();
    clock_t t0 = dbg ? clock() : 0;
    Expr* walked = radical_canon_walk(e);
    if (!walked) walked = expr_copy((Expr*)e);
    /* Re-evaluate so canonical Plus/Times fold the rewritten tree --
     * the walker only evaluates at each Power-level rewrite, leaving the
     * surrounding Plus/Times in unevaluated form (e.g. an arg pair like
     * 1/2 Sqrt[2] + -1 (1/2 Sqrt[2]) won't auto-cancel without this).
     * evaluate() does not consume its argument, so `walked` is still ours
     * to release afterwards (refcount-safe even when evaluate returns the
     * same shared node for an already-stable input). */
    Expr* result = evaluate(walked);
    if (!result) result = expr_copy((Expr*)e);
    expr_free(walked);
    if (dbg) simp_debug_log("RadicalCanon", e, result,
                            simp_debug_elapsed_ms(t0));
    return result;
}

Expr* transform_radical_canon(const Expr* e) {
    return simp_memo_wrap(e, "$RadicalCanon", transform_radical_canon_impl);
}

/* ----------------------------------------------------------------------- */
/* PowBaseToExp: Power[base, exp] -> Exp[exp * Log[base]] under positivity */
/* ----------------------------------------------------------------------- */

/* Soundness: for base > 0, base^exp := Exp[exp * Log[base]] on the real
 * principal branch, exactly, for ANY (even complex) exp -- this IS the
 * definition of the principal power, with no branch cut.
 *
 * Why this is needed: Mathilda never normalizes a Power whose exponent
 * carries a Log into Exp form, so the log-power symmetry stays hidden:
 *     x^Log[y]  and  y^Log[x]   (both = Exp[Log[x] Log[y]] for x, y > 0)
 * live in distinct Power buckets and never cancel. After rewriting both to
 * Exp[exp Log[base]], the Orderless Times canonicalizes the exponent and the
 * E^(c Log a) collapse in simplify_exp_log (src/power.c) reverts BOTH to the
 * same canonical representative, so Plus folds x^Log[y] - y^Log[x] -> 0.
 * That reversion is the cancellation mechanism, not a loop: the rewrite is
 * idempotent on the canonical form (E^(Log x Log y) evaluates straight back
 * to the same Power), a fixed point the seed framework drops via expr_eq.
 *
 * The TWO-SIDED gate is required for soundness. The individual rewrite needs
 * only base > 0, but simplify_exp_log's unconditional reversion turns a Log
 * ARGUMENT in the exponent back into a base (y^Log[x] -> ... -> x^Log[y]),
 * which silently asserts x > 0. The identity x^Log[y] = y^Log[x] fails at
 * x = 0 and for x < 0, so we additionally require prov_pos on every single-arg
 * Log argument occurring in exp. Under a one-sided assumption (only y > 0) the
 * gate then declines and the expression correctly stays unsimplified.
 *
 * Gate: base != E, exp contains at least one single-arg Log, prov_pos(base),
 * and prov_pos(a) for every Log[a] in exp. Inert without positivity facts
 * (prov_pos on a free symbol is false), so the seed site runs it only when the
 * assumption set is non-empty. */

/* True iff e contains at least one single-arg Log AND every single-arg Log[a]
 * occurring in e has prov_pos(ctx, a). A Log of any other arity (e.g. a stray
 * two-arg Log) makes us decline conservatively. *saw_log is set when a
 * single-arg Log is seen with a provably-positive argument. */
static bool powexp_log_args_positive(const Expr* e, const AssumeCtx* ctx,
                                     bool* saw_log) {
    if (!e || e->type != EXPR_FUNCTION) return true;
    Expr* head = e->data.function.head;
    if (head && head->type == EXPR_SYMBOL && head->data.symbol.name == SYM_Log) {
        if (e->data.function.arg_count != 1) return false;  /* conservative */
        if (!prov_pos(ctx, e->data.function.args[0])) return false;
        *saw_log = true;
    }
    if (!powexp_log_args_positive(head, ctx, saw_log)) return false;
    for (size_t i = 0; i < e->data.function.arg_count; i++) {
        if (!powexp_log_args_positive(e->data.function.args[i], ctx, saw_log))
            return false;
    }
    return true;
}

/* True iff a Power[base, exp] node anywhere in e passes the PowBaseToExp
 * gate. Cheap structural pre-check so the common (nothing-to-do) case costs a
 * single walk. */
static bool has_powbase_to_exp(const Expr* e, const AssumeCtx* ctx) {
    if (!e || e->type != EXPR_FUNCTION) return false;
    Expr* head = e->data.function.head;
    if (head && head->type == EXPR_SYMBOL && head->data.symbol.name == SYM_Power
        && e->data.function.arg_count == 2) {
        Expr* base = e->data.function.args[0];
        Expr* exp_ = e->data.function.args[1];
        bool base_is_E = base && base->type == EXPR_SYMBOL
                         && base->data.symbol.name == SYM_E;
        if (!base_is_E && prov_pos(ctx, base)) {
            bool saw_log = false;
            if (powexp_log_args_positive(exp_, ctx, &saw_log) && saw_log)
                return true;
        }
    }
    if (has_powbase_to_exp(head, ctx)) return true;
    for (size_t i = 0; i < e->data.function.arg_count; i++) {
        if (has_powbase_to_exp(e->data.function.args[i], ctx)) return true;
    }
    return false;
}

static Expr* powbase_to_exp_walk(const Expr* e, const AssumeCtx* ctx) {
    if (!e) return NULL;
    if (e->type != EXPR_FUNCTION) return expr_copy((Expr*)e);

    size_t n = e->data.function.arg_count;
    Expr* new_head = powbase_to_exp_walk(e->data.function.head, ctx);
    Expr** new_args = NULL;
    if (n > 0) {
        new_args = (Expr**)malloc(sizeof(Expr*) * n);
        for (size_t i = 0; i < n; i++) {
            new_args[i] = powbase_to_exp_walk(e->data.function.args[i], ctx);
        }
    }

    if (new_head && new_head->type == EXPR_SYMBOL
        && new_head->data.symbol.name == SYM_Power
        && n == 2 && new_args && new_args[0] && new_args[1]) {
        Expr* base = new_args[0];
        Expr* exp_ = new_args[1];
        bool base_is_E = base->type == EXPR_SYMBOL
                         && base->data.symbol.name == SYM_E;
        bool saw_log = false;
        if (!base_is_E && prov_pos(ctx, base)
            && powexp_log_args_positive(exp_, ctx, &saw_log) && saw_log) {
            /* Build Power[E, Times[exp, Log[base]]] = Exp[exp Log[base]]. */
            Expr* logbase = expr_new_function(
                expr_new_symbol(SYM_Log), (Expr*[]){ base }, 1);
            Expr* prod = expr_new_function(
                expr_new_symbol(SYM_Times), (Expr*[]){ exp_, logbase }, 2);
            Expr* out = expr_new_function(
                expr_new_symbol(SYM_Power),
                (Expr*[]){ expr_new_symbol(SYM_E), prod }, 2);
            free(new_args);        /* base, exp_ now owned by `out` */
            expr_free(new_head);
            return out;
        }
    }

    Expr* result = expr_new_function(new_head, new_args, n);
    if (new_args) free(new_args);
    return result;
}

static Expr* transform_powbase_to_exp_impl(const Expr* e,
                                           const AssumeCtx* ctx) {
    bool dbg = simp_debug_enabled();
    clock_t t0 = dbg ? clock() : 0;

    if (!has_powbase_to_exp(e, ctx)) {
        Expr* out = expr_copy((Expr*)e);
        if (dbg) simp_debug_log("PowBaseToExp", e, out,
                                simp_debug_elapsed_ms(t0));
        return out;
    }

    Expr* walked = powbase_to_exp_walk(e, ctx);
    if (!walked) walked = expr_copy((Expr*)e);

    /* Re-evaluate so the Orderless Times canonicalizes each Exp exponent and
     * simplify_exp_log reverts to the shared canonical Power -- which is what
     * lets x^Log[y] - y^Log[x] collapse to 0. */
    Expr* result = eval_and_free(walked);
    if (!result) result = expr_copy((Expr*)e);

    if (dbg) simp_debug_log("PowBaseToExp", e, result,
                            simp_debug_elapsed_ms(t0));
    return result;
}

/* ctx-dependent (positivity), so no simp_memo_wrap (which keys on the input
 * expression alone). Invoked at most once per seed phase and structurally
 * cheap (single gated tree walk). */
Expr* transform_powbase_to_exp_assuming(const Expr* e, const AssumeCtx* ctx) {
    return transform_powbase_to_exp_impl(e, ctx);
}

