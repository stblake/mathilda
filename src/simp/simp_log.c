/*
 * simp_log.c -- Log-specific simplifications for Simplify.
 *
 * See simp_log.h for the high-level contract and the two-primitive
 * design (Pass A: Log[positive_rational] prime decomposition;
 * Pass B: Plus[ci Log[ai]] fuser). Wired into both
 * simp_pipeline_logexp and the simp_search seed phase so it fires
 * regardless of whether the input is classified LOGEXP or TRIG.
 */

#include "simp_log.h"
#include "expr.h"
#include "eval.h"
#include "sym_intern.h"
#include "sym_names.h"
#include "arithmetic.h"
#include "simp_internal.h"   /* assume_reduce_entails */
#include <stdlib.h>
#include <string.h>
#include <gmp.h>

/* assume_known_* / simp_default_complexity are exposed via simp.h. */

/* ----------------------------------------------------------------------- */
/* Small helpers                                                           */
/* ----------------------------------------------------------------------- */

static Expr* make_call1(const char* head_name, Expr* a0) {
    Expr* a[1] = { a0 };
    return expr_new_function(expr_new_symbol(head_name), a, 1);
}

static Expr* make_call2(const char* head_name, Expr* a0, Expr* a1) {
    Expr* a[2] = { a0, a1 };
    return expr_new_function(expr_new_symbol(head_name), a, 2);
}

/* Evaluate `owned` and return the result, freeing the input. */
static Expr* eval_take(Expr* owned) {
    Expr* r = evaluate(owned);
    expr_free(owned);
    return r;
}

/* Is e structurally Log[arg] (single arg)? */
static bool is_log1(const Expr* e) {
    return e &&
           e->type == EXPR_FUNCTION &&
           e->data.function.head &&
           e->data.function.head->type == EXPR_SYMBOL &&
           e->data.function.head->data.symbol.name == SYM_Log &&
           e->data.function.arg_count == 1;
}

/* Extract a positive rational p/q from `e` into freshly-init'd num/den.
 * Returns false (and leaves num/den uninitialised) when e isn't a positive
 * rational, an integer, or a bigint > 0. The caller owns num/den on success
 * and must mpz_clear them. */
static bool extract_pos_rational(const Expr* e, mpz_t num, mpz_t den) {
    if (!e) return false;
    if (e->type == EXPR_INTEGER) {
        if (e->data.integer <= 0) return false;
        mth_mpz_init_set_i64(num, e->data.integer);
        mpz_init_set_ui(den, 1);
        return true;
    }
    if (e->type == EXPR_BIGINT) {
        if (mpz_sgn(e->data.bigint) <= 0) return false;
        mpz_init_set(num, e->data.bigint);
        mpz_init_set_ui(den, 1);
        return true;
    }
    /* Rational literal: Rational[p, q] with integer-typed children. */
    if (e->type == EXPR_FUNCTION &&
        e->data.function.head &&
        e->data.function.head->type == EXPR_SYMBOL &&
        e->data.function.head->data.symbol.name == SYM_Rational &&
        e->data.function.arg_count == 2) {
        Expr* p = e->data.function.args[0];
        Expr* q = e->data.function.args[1];
        if (!expr_is_integer_like(p) || !expr_is_integer_like(q)) return false;
        mpz_init(num); mpz_init(den);
        expr_to_mpz(p, num);
        expr_to_mpz(q, den);
        if (mpz_sgn(num) <= 0 || mpz_sgn(den) <= 0) {
            mpz_clear(num); mpz_clear(den);
            return false;
        }
        return true;
    }
    return false;
}

/* ----------------------------------------------------------------------- */
/* Pass A: Log[positive rational] prime decomposition                      */
/* ----------------------------------------------------------------------- */

/*
 * Build the decomposition Sum e_i * Log[p_i] for a single positive
 * integer n > 1 using FactorInteger. Returns NULL for n <= 1, or when the
 * factorisation has only one prime with exponent 1 (which is just
 * Log[p_i] itself -- no decomposition).
 *
 * The returned expression is evaluated (and so canonicalised).
 */
static Expr* decompose_log_integer(const mpz_t n) {
    if (mpz_cmp_ui(n, 1) <= 0) return NULL;

    Expr* n_expr = expr_new_bigint_from_mpz(n);
    Expr* call = make_call1("FactorInteger", n_expr);
    Expr* factors = eval_take(call);
    if (!factors ||
        factors->type != EXPR_FUNCTION ||
        !factors->data.function.head ||
        factors->data.function.head->type != EXPR_SYMBOL ||
        factors->data.function.head->data.symbol.name != SYM_List) {
        if (factors) expr_free(factors);
        return NULL;
    }

    size_t k = factors->data.function.arg_count;
    /* Single prime with exponent 1: no decomposition. */
    if (k == 1) {
        Expr* pair = factors->data.function.args[0];
        if (pair && pair->type == EXPR_FUNCTION &&
            pair->data.function.head &&
            pair->data.function.head->type == EXPR_SYMBOL &&
            pair->data.function.head->data.symbol.name == SYM_List &&
            pair->data.function.arg_count == 2) {
            Expr* e = pair->data.function.args[1];
            if (e && e->type == EXPR_INTEGER && e->data.integer == 1) {
                expr_free(factors);
                return NULL;
            }
        }
    }

    /* Build Plus[Times[e_i, Log[p_i]], ...] */
    Expr** terms = (Expr**)calloc(k ? k : 1, sizeof(Expr*));
    size_t emitted = 0;
    for (size_t i = 0; i < k; i++) {
        Expr* pair = factors->data.function.args[i];
        if (!pair || pair->type != EXPR_FUNCTION ||
            pair->data.function.arg_count != 2) continue;
        Expr* p = expr_copy(pair->data.function.args[0]);
        Expr* e = expr_copy(pair->data.function.args[1]);
        Expr* logp = make_call1("Log", p);
        Expr* term = make_call2("Times", e, logp);
        terms[emitted++] = term;
    }
    expr_free(factors);

    if (emitted == 0) {
        free(terms);
        return NULL;
    }
    Expr* plus = expr_new_function(expr_new_symbol(SYM_Plus), terms, emitted);
    free(terms);
    return eval_take(plus);
}

/*
 * Decompose Log[num/den] = Log[num] - Log[den] into prime logs.
 * Returns NULL when both num and den are 1 (Log[1] = 0; handled by the
 * Log builtin already) or when the decomposition is a no-op (single
 * Log[prime] form).
 */
static Expr* decompose_log_rational(const mpz_t num, const mpz_t den) {
    Expr* part_num = NULL;
    Expr* part_den = NULL;
    bool num_changed = false, den_changed = false;
    bool num_one = (mpz_cmp_ui(num, 1) == 0);
    bool den_one = (mpz_cmp_ui(den, 1) == 0);

    if (!num_one) {
        part_num = decompose_log_integer(num);
        num_changed = (part_num != NULL);
        if (!part_num) {
            /* Single prime: just Log[num]. */
            Expr* n_expr = expr_new_bigint_from_mpz(num);
            part_num = make_call1("Log", n_expr);
            part_num = eval_take(part_num);
        }
    }
    if (!den_one) {
        Expr* dec = decompose_log_integer(den);
        den_changed = (dec != NULL);
        if (!dec) {
            Expr* d_expr = expr_new_bigint_from_mpz(den);
            dec = make_call1("Log", d_expr);
            dec = eval_take(dec);
        }
        /* Negate: -Log[den] */
        part_den = eval_take(make_call2("Times",
                                        expr_new_integer(-1), dec));
    }

    /* Combine. */
    Expr* result;
    if (part_num && part_den) {
        result = eval_take(make_call2("Plus", part_num, part_den));
    } else if (part_num) {
        result = part_num;
    } else if (part_den) {
        result = part_den;
    } else {
        return NULL;
    }

    /* Bail when nothing decomposed: a single Log[prime] / Log[1/prime]
     * with no internal structure. The caller wants NULL for "no change". */
    if (!num_changed && !den_changed) {
        expr_free(result);
        return NULL;
    }
    return result;
}

/*
 * Try to decompose a Log[..] expression. Returns NULL when the argument
 * isn't a positive rational or a Power of one. Otherwise returns the
 * decomposed sum.
 */
static Expr* try_decompose_one_log(const Expr* log_expr) {
    if (!is_log1(log_expr)) return NULL;
    Expr* arg = log_expr->data.function.args[0];

    /* Direct positive-rational arg. */
    mpz_t num, den;
    if (extract_pos_rational(arg, num, den)) {
        Expr* dec = decompose_log_rational(num, den);
        mpz_clear(num); mpz_clear(den);
        return dec;
    }

    /* Log[Power[positive_rational, expt]] -> expt * decomposed Log[r]. */
    if (arg->type == EXPR_FUNCTION &&
        arg->data.function.head &&
        arg->data.function.head->type == EXPR_SYMBOL &&
        arg->data.function.head->data.symbol.name == SYM_Power &&
        arg->data.function.arg_count == 2) {
        Expr* base = arg->data.function.args[0];
        Expr* expt = arg->data.function.args[1];
        mpz_t bp, bq;
        if (extract_pos_rational(base, bp, bq)) {
            Expr* dec = decompose_log_rational(bp, bq);
            mpz_clear(bp); mpz_clear(bq);
            if (!dec) {
                /* Single-prime base: emit expt * Log[base]. */
                Expr* base_log = eval_take(make_call1("Log", expr_copy(base)));
                return eval_take(make_call2("Times",
                                            expr_copy(expt), base_log));
            }
            return eval_take(make_call2("Times", expr_copy(expt), dec));
        }
    }
    return NULL;
}

/*
 * Bottom-up walk applying try_decompose_one_log to every Log[..] subexpr.
 * Returns NULL when nothing changes; otherwise a freshly owned, evaluated
 * tree.
 */
static Expr* pass_a_decompose(const Expr* e) {
    if (!e || e->type != EXPR_FUNCTION) return NULL;

    /* Recurse into children. */
    size_t n = e->data.function.arg_count;
    Expr** new_args = NULL;
    bool any = false;
    for (size_t i = 0; i < n; i++) {
        Expr* r = pass_a_decompose(e->data.function.args[i]);
        if (r) {
            if (!new_args) {
                new_args = (Expr**)calloc(n, sizeof(Expr*));
                for (size_t j = 0; j < i; j++)
                    new_args[j] = expr_copy(e->data.function.args[j]);
            }
            new_args[i] = r;
            any = true;
        } else if (new_args) {
            new_args[i] = expr_copy(e->data.function.args[i]);
        }
    }

    Expr* current = NULL;
    const Expr* target;
    if (any) {
        Expr* head_copy = expr_copy(e->data.function.head);
        Expr* rebuilt = expr_new_function(head_copy, new_args, n);
        free(new_args);
        current = eval_take(rebuilt);
        target = current;
    } else {
        target = e;
    }

    /* Apply decomposition at this level if applicable. */
    Expr* top = try_decompose_one_log(target);
    if (top) {
        if (current) expr_free(current);
        return top;
    }
    return current;
}

/* ----------------------------------------------------------------------- */
/* Content expansion (simp_log_expand_content)                             */
/* ----------------------------------------------------------------------- */

static bool has_log(const Expr* e);

/* The rational coefficient of one term (1 for a term without one); false for an
 * inexact or complex coefficient.  Fills num/den (init'd, den > 0, sign in num). */
static bool term_rational_coeff(const Expr* t, mpz_t num, mpz_t den) {
    const Expr* c = t;
    if (t->type == EXPR_FUNCTION && t->data.function.head->type == EXPR_SYMBOL &&
        t->data.function.head->data.symbol.name == SYM_Times && t->data.function.arg_count > 0)
        c = t->data.function.args[0];
    mpz_init(num); mpz_init_set_ui(den, 1);
    if (expr_is_integer_like(c)) { expr_to_mpz(c, num); return true; }
    if (c->type == EXPR_FUNCTION && c->data.function.head->type == EXPR_SYMBOL &&
        c->data.function.head->data.symbol.name == SYM_Rational && c->data.function.arg_count == 2 &&
        expr_is_integer_like(c->data.function.args[0]) && expr_is_integer_like(c->data.function.args[1])) {
        expr_to_mpz(c->data.function.args[0], num);
        expr_to_mpz(c->data.function.args[1], den);
        return true;
    }
    if (c->type == EXPR_REAL || (c->type == EXPR_FUNCTION && c->data.function.head->type == EXPR_SYMBOL &&
                                 c->data.function.head->data.symbol.name == SYM_Complex)) {
        mpz_clear(num); mpz_clear(den);
        return false;
    }
    mpz_set_ui(num, 1);           /* a term with no numeric factor */
    return true;
}

/* The positive rational content c != 1 of a sum or product u, as an Expr, with u/c
 * in *rest (both owned, evaluated); NULL when there is none.  A product contributes
 * the absolute value of its numeric factor (Log[-2 u] = Log[2] + Log[-u]); a sum the
 * gcd of its numerators over the lcm of its denominators, divided out term by term
 * so the sum keeps its shape. */
static Expr* positive_content(const Expr* u, Expr** rest) {
    if (u->type != EXPR_FUNCTION || u->data.function.head->type != EXPR_SYMBOL) return NULL;
    const char* h = u->data.function.head->data.symbol.name;
    size_t n = u->data.function.arg_count;
    if (h != SYM_Plus && h != SYM_Times) return NULL;
    mpz_t g, l;
    mpz_init_set_ui(g, 0); mpz_init_set_ui(l, 1);
    size_t nterms = h == SYM_Plus ? n : 1;
    bool ok = true;
    for (size_t i = 0; i < nterms && ok; i++) {
        mpz_t num, den;
        if (!term_rational_coeff(h == SYM_Plus ? u->data.function.args[i] : u, num, den)) { ok = false; break; }
        mpz_abs(num, num);
        mpz_gcd(g, g, num);
        mpz_lcm(l, l, den);
        mpz_clear(num); mpz_clear(den);
    }
    Expr* c = NULL;
    if (ok && mpz_sgn(g) > 0 && !(mpz_cmp_ui(g, 1) == 0 && mpz_cmp_ui(l, 1) == 0)) {
        Expr* cn = expr_new_bigint_from_mpz(g);
        Expr* cd = expr_new_bigint_from_mpz(l);
        c = eval_take(make_call2("Times", cn, make_call2("Power", cd, expr_new_integer(-1))));
        Expr* inv = eval_take(make_call2("Power", expr_copy(c), expr_new_integer(-1)));
        if (h == SYM_Plus) {
            Expr** a = (Expr**)malloc(sizeof(Expr*) * n);
            for (size_t i = 0; i < n; i++)
                a[i] = eval_take(make_call2("Times", expr_copy(inv), expr_copy(u->data.function.args[i])));
            *rest = eval_take(expr_new_function(expr_new_symbol(SYM_Plus), a, n));
            free(a);
        } else {
            *rest = eval_take(make_call2("Times", expr_copy(inv), expr_copy((Expr*)u)));
        }
        expr_free(inv);
    }
    mpz_clear(g); mpz_clear(l);
    return c;
}

/* One Log[u] -> its content expansion, or NULL:
 *   Log[c w] = Log[c] + Log[w]   for the positive rational content c of u
 *   Log[w^p] = p Log[w]          for rational -1 < p <= 1
 * Both hold for every complex w != 0 on the principal branch: Arg(c w) = Arg(w) for
 * c > 0, and p Arg(w) lies in (-Pi, Pi] when -1 < p <= 1 (p = -1 fails on the negative
 * axis, |p| > 1 off it).  Log[c] is then prime-decomposed by Pass A. */
static Expr* expand_one_log(const Expr* lg) {
    if (!is_log1(lg)) return NULL;
    const Expr* u = lg->data.function.args[0];
    Expr* rest = NULL;
    Expr* c = positive_content(u, &rest);
    if (c) {
        Expr* lw = eval_take(make_call1("Log", rest));
        Expr* lw2 = expand_one_log(lw);
        if (lw2) { expr_free(lw); lw = lw2; }
        return eval_take(make_call2("Plus", make_call1("Log", c), lw));
    }
    if (u->type == EXPR_FUNCTION && u->data.function.head->type == EXPR_SYMBOL &&
        u->data.function.head->data.symbol.name == SYM_Power && u->data.function.arg_count == 2) {
        const Expr* p = u->data.function.args[1];
        mpz_t num, den;
        bool rat = false;
        if (p->type == EXPR_FUNCTION && p->data.function.head->type == EXPR_SYMBOL &&
            p->data.function.head->data.symbol.name == SYM_Rational && p->data.function.arg_count == 2 &&
            expr_is_integer_like(p->data.function.args[0]) && expr_is_integer_like(p->data.function.args[1])) {
            mpz_init(num); mpz_init(den);
            expr_to_mpz(p->data.function.args[0], num);
            expr_to_mpz(p->data.function.args[1], den);
            /* -1 < num/den <= 1, den > 0 (a Rational is never an integer) */
            mpz_t an; mpz_init(an); mpz_abs(an, num);
            rat = mpz_cmp(an, den) < 0;
            mpz_clear(an); mpz_clear(num); mpz_clear(den);
        }
        if (rat) {
            Expr* lw = eval_take(make_call1("Log", expr_copy(u->data.function.args[0])));
            Expr* lw2 = expand_one_log(lw);
            if (lw2) { expr_free(lw); lw = lw2; }
            return eval_take(make_call2("Times", expr_copy((Expr*)p), lw));
        }
    }
    return NULL;
}

static Expr* expand_content_walk(const Expr* e, bool* changed) {
    if (!e || e->type != EXPR_FUNCTION) return expr_copy((Expr*)e);
    size_t n = e->data.function.arg_count;
    Expr** a = (Expr**)malloc(sizeof(Expr*) * (n ? n : 1));
    bool any = false;
    for (size_t i = 0; i < n; i++) a[i] = expand_content_walk(e->data.function.args[i], &any);
    Expr* cur;
    if (any) {
        cur = eval_take(expr_new_function(expr_copy(e->data.function.head), a, n));  /* adopts a[i] */
        *changed = true;
    } else {
        for (size_t i = 0; i < n; i++) expr_free(a[i]);
        cur = expr_copy((Expr*)e);
    }
    free(a);
    Expr* x = expand_one_log(cur);
    if (x) { expr_free(cur); *changed = true; return x; }
    return cur;
}

Expr* simp_log_expand_content(const Expr* e) {
    if (!e || !has_log(e)) return NULL;
    bool changed = false;
    Expr* r = expand_content_walk(e, &changed);
    if (!changed || expr_eq(r, e)) { expr_free(r); return NULL; }
    /* Log[c] prime-decomposed too, kept only when that is smaller: Log[6 x] - Log[x]
     * is Log[6] (not Log[2] + Log[3]), Log[2] + Log[3] - Log[6 x] + Log[x] needs it */
    Expr* a = pass_a_decompose(r);
    if (a && simp_default_complexity(a) < simp_default_complexity(r)) { expr_free(r); r = a; }
    else if (a) expr_free(a);
    return r;
}

/* ----------------------------------------------------------------------- */
/* Pass B: linear-combination-of-logs fuser                                */
/* ----------------------------------------------------------------------- */

/*
 * If `term` is one of:
 *     Log[a]                       -> coeff = 1, arg = a
 *     Times[c, Log[a]]             -> coeff = c, arg = a (c numeric or symbolic)
 *     Times[c1, c2, ..., Log[a]]   -> coeff = Times[c1, c2, ...], arg = a
 * write the (borrowed) coefficient and argument into *coeff_out / *arg_out
 * and return true. The caller does NOT own *coeff_out -- it's either a
 * freshly built (caller-owned) literal or a freshly built Times node;
 * in either case the caller must eventually free it.
 * Returns false when the term contains zero or multiple Log[..] factors,
 * or when any Log has the wrong arity.
 */
/* a > 0 under ctx: the per-symbol test first, then the reduction-based
 * entailment, which also decides a compound argument -- 1 - x and
 * (1 + x)/(1 - x) under 0 < x < 1, which the per-symbol test cannot. */
/* Every symbol leaf of e (heads excluded) is provably real under ctx. */
static bool symbols_all_real(const AssumeCtx* ctx, const Expr* e) {
    if (!e) return true;
    if (e->type == EXPR_SYMBOL) return prov_re(ctx, e);
    if (e->type != EXPR_FUNCTION) return true;
    /* A complex literal (Complex[-1, 1]) is a non-real leaf: comparing it
     * with 0 is no positivity question (and raised Greater::nord). */
    if (e->data.function.head->type == EXPR_SYMBOL
        && e->data.function.head->data.symbol.name == SYM_Complex) return false;
    for (size_t i = 0; i < e->data.function.arg_count; i++)
        if (!symbols_all_real(ctx, e->data.function.args[i])) return false;
    return true;
}

static bool log_arg_positive(const AssumeCtx* ctx, const Expr* a) {
    if (assume_known_positive(ctx, a)) return true;
    if (!ctx) return false;
    /* The reduction-based entailment and Refine read a > 0 the way Reduce
     * does, with every variable real: with no assumptions they "prove"
     * 2 + x^2 > 0, and Log[2 + x^2] + Log[3 + x^2] fused to
     * Log[6 + 5 x^2 + x^4], 2 Pi I off at x = 1 + 2 I.  They decide
     * positivity only when the variables of a are known to be real. */
    if (!symbols_all_real(ctx, a)) return false;
    if (prov_pos(ctx, a)) return true;      /* Refine's prover: Sin[x], Cos[x] on a box */
    Expr* gt = expr_new_function(expr_new_symbol(SYM_Greater),
                   (Expr*[]){ expr_copy((Expr*)a), expr_new_integer(0) }, 2);
    int r = assume_reduce_entails(ctx, gt);
    if (r == 1) { expr_free(gt); return true; }
    /* Last, Refine itself under the facts: it decides Sin[x] > 0 on
     * 0 < x < Pi/2, which neither test above reaches. */
    if (ctx->count == 0 || ctx->inconsistent) { expr_free(gt); return false; }
    Expr** fs = (Expr**)malloc(sizeof(Expr*) * ctx->count);
    for (size_t i = 0; i < ctx->count; i++) fs[i] = expr_copy(ctx->facts[i]);
    Expr* conj = expr_new_function(expr_new_symbol(SYM_And), fs, ctx->count);
    free(fs);
    Expr* rf = eval_take(make_call2("Refine", gt, conj));
    bool ok = rf && rf->type == EXPR_SYMBOL && rf->data.symbol.name == SYM_True;
    if (rf) expr_free(rf);
    return ok;
}

static bool extract_log_term(const Expr* term, Expr** coeff_out, Expr** arg_out) {
    if (is_log1(term)) {
        *coeff_out = expr_new_integer(1);
        *arg_out   = expr_copy(term->data.function.args[0]);
        return true;
    }
    if (!term || term->type != EXPR_FUNCTION ||
        !term->data.function.head ||
        term->data.function.head->type != EXPR_SYMBOL ||
        term->data.function.head->data.symbol.name != SYM_Times) {
        return false;
    }
    size_t n = term->data.function.arg_count;
    int log_idx = -1;
    for (size_t i = 0; i < n; i++) {
        if (is_log1(term->data.function.args[i])) {
            if (log_idx >= 0) return false; /* more than one Log */
            log_idx = (int)i;
        }
    }
    if (log_idx < 0) return false;

    /* Coefficient is the product of all other factors. */
    Expr** rest = (Expr**)calloc(n > 1 ? n - 1 : 1, sizeof(Expr*));
    size_t emitted = 0;
    for (size_t i = 0; i < n; i++) {
        if ((int)i == log_idx) continue;
        rest[emitted++] = expr_copy(term->data.function.args[i]);
    }
    Expr* coeff;
    if (emitted == 0) {
        coeff = expr_new_integer(1);
        free(rest);
    } else if (emitted == 1) {
        coeff = rest[0];
        free(rest);
    } else {
        coeff = eval_take(expr_new_function(expr_new_symbol(SYM_Times),
                                            rest, emitted));
        free(rest);
    }
    *coeff_out = coeff;
    *arg_out   = expr_copy(term->data.function.args[log_idx]->data.function.args[0]);
    return true;
}

/* True iff `e` has a leaf-count complexity below `cap` -- proxy for
 * "collapsed to a near-atomic form" used to decide whether a fuse
 * is safe to take without provable positivity. */
static bool is_small_constant(const Expr* e, size_t cap) {
    return simp_default_complexity(e) <= cap;
}

/*
 * Try to fuse the log block of a single Plus[t1, ..., tn]. Returns NULL
 * when no useful fuse fires; otherwise a freshly-owned evaluated Plus
 * with the fused Log block in place of the original log terms.
 */
static Expr* try_fuse_plus(const Expr* plus_expr, const AssumeCtx* ctx) {
    if (!plus_expr || plus_expr->type != EXPR_FUNCTION ||
        !plus_expr->data.function.head ||
        plus_expr->data.function.head->type != EXPR_SYMBOL ||
        plus_expr->data.function.head->data.symbol.name != SYM_Plus) {
        return NULL;
    }
    size_t n = plus_expr->data.function.arg_count;
    if (n < 2) return NULL;

    Expr** coeffs = (Expr**)calloc(n, sizeof(Expr*));
    Expr** args   = (Expr**)calloc(n, sizeof(Expr*));
    Expr** rest   = (Expr**)calloc(n, sizeof(Expr*));
    size_t n_log = 0, n_rest = 0;
    bool all_args_positive = true;
    bool all_coeffs_real = true;

    for (size_t i = 0; i < n; i++) {
        Expr* t = plus_expr->data.function.args[i];
        Expr* c = NULL; Expr* a = NULL;
        if (extract_log_term(t, &c, &a)) {
            coeffs[n_log] = c;
            args[n_log]   = a;
            if (all_args_positive && !log_arg_positive(ctx, a)) all_args_positive = false;
            if (all_coeffs_real && !prov_re(ctx, c)) all_coeffs_real = false;
            n_log++;
        } else {
            rest[n_rest++] = expr_copy(t);
        }
    }

    if (n_log < 2) {
        for (size_t i = 0; i < n_log; i++) {
            expr_free(coeffs[i]); expr_free(args[i]);
        }
        for (size_t i = 0; i < n_rest; i++) expr_free(rest[i]);
        free(coeffs); free(args); free(rest);
        return NULL;
    }

    /* Coefficients that are integer multiples r_i of the first, c: fuse
     * c Log[Product[args^r_i]] rather than Log[Product[args^c_i]].
     * Evaluation does not merge Sqrt[a] Sqrt[b], so 1/2 Log[1 - x] +
     * 1/2 Log[(1 + x)/(1 - x)] fused to the unhelpful Log[Sqrt[1 - x]
     * Sqrt[(1 + x)/(1 - x)]] and was rejected, where integer powers cancel to
     * Log[1 + x].  The conditions are the same as for unit coefficients. */
    Expr* common = expr_copy(coeffs[0]);
    Expr** ratio = (Expr**)calloc(n_log, sizeof(Expr*));
    for (size_t i = 0; i < n_log && common; i++) {
        ratio[i] = eval_take(make_call2("Times", expr_copy(coeffs[i]),
                       make_call2("Power", expr_copy(coeffs[0]), expr_new_integer(-1))));
        if (!ratio[i] || ratio[i]->type != EXPR_INTEGER) { expr_free(common); common = NULL; }
    }
    /* A negative numeric common factor is flipped (with every ratio), so
     * Log[2 x] - Log[x] stays Log[2] rather than -Log[1/2]. */
    if (common) {
        Expr* sg = eval_take(make_call1("Sign", expr_copy(common)));
        bool neg = sg && sg->type == EXPR_INTEGER && sg->data.integer == -1;
        if (sg) expr_free(sg);
        if (neg) {
            common = eval_take(make_call2("Times", expr_new_integer(-1), common));
            for (size_t i = 0; i < n_log; i++)
                ratio[i] = eval_take(make_call2("Times", expr_new_integer(-1), ratio[i]));
        }
    }
    if (common && common->type == EXPR_INTEGER && common->data.integer == 1) {
        expr_free(common); common = NULL;          /* already the plain form */
    }

    /* Build product: Product[args[i] ^ coeffs[i]] (or ^ r_i under common). */
    Expr** factors = (Expr**)calloc(n_log, sizeof(Expr*));
    for (size_t i = 0; i < n_log; i++) {
        if (common) {
            factors[i] = make_call2("Power", args[i], ratio[i]);
            ratio[i] = NULL;
            expr_free(coeffs[i]);
        } else {
            factors[i] = make_call2("Power", args[i], coeffs[i]);
        }
    }
    for (size_t i = 0; i < n_log; i++) if (ratio[i]) expr_free(ratio[i]);
    free(ratio);
    /* args[] and coeffs[] are consumed by the factors above. */
    free(coeffs); free(args);
    Expr* prod = expr_new_function(expr_new_symbol(SYM_Times), factors, n_log);
    free(factors);
    Expr* prod_eval = eval_take(prod);

    /* Surface algebraic cancellations inside the fused argument so the
     * gate downstream can recognise a collapsed form.
     *
     *   - Together folds (x^2 - y^2) / ((x-y)(x+y)) -> 1 (algebraic
     *     test cases 6, 8).
     *   - Expand opens (Sec-Tan)(Sec+Tan) into Sec^2 - Tan^2 so the
     *     Pythagorean Simplify pass can fire on it.
     *   - A one-shot Simplify of the inner argument lets identities
     *     like Sec^2 - Tan^2 -> 1 collapse the fused Log to Log[1]=0.
     *     Recursion into Pass B is blocked via simp_log_depth so this
     *     never re-enters the same Plus. */
    Expr* tg = eval_take(make_call1("Together", expr_copy(prod_eval)));
    if (tg && simp_default_complexity(tg) < simp_default_complexity(prod_eval)) {
        expr_free(prod_eval);
        prod_eval = tg;
    } else if (tg) {
        expr_free(tg);
    }
    Expr* ex = eval_take(make_call1("Expand", expr_copy(prod_eval)));
    if (ex && simp_default_complexity(ex) < simp_default_complexity(prod_eval)) {
        expr_free(prod_eval);
        prod_eval = ex;
    } else if (ex) {
        expr_free(ex);
    }
    /* Recursive Simplify on the argument only -- bounded by simp_log_depth
     * (defined in the driver) and by the strict structural decrease from
     * the original Plus to its log-block argument. */
    extern int simp_log_depth; /* see driver below */
    if (simp_log_depth <= 1) {
        Expr* si = eval_take(make_call1("Simplify", expr_copy(prod_eval)));
        if (si &&
            simp_default_complexity(si) < simp_default_complexity(prod_eval)) {
            expr_free(prod_eval);
            prod_eval = si;
        } else if (si) {
            expr_free(si);
        }
    }

    /* Build new Plus[Log[prod_eval], rest...] and evaluate. */
    Expr* fused_log = eval_take(make_call1("Log", prod_eval));
    if (common) fused_log = eval_take(make_call2("Times", common, fused_log));

    Expr** all = (Expr**)calloc(n_rest + 1, sizeof(Expr*));
    all[0] = fused_log;
    for (size_t i = 0; i < n_rest; i++) all[i + 1] = rest[i];
    free(rest);

    Expr* new_plus;
    if (n_rest + 1 == 1) {
        new_plus = all[0];
        free(all);
    } else {
        new_plus = expr_new_function(expr_new_symbol(SYM_Plus), all, n_rest + 1);
        free(all);
        new_plus = eval_take(new_plus);
    }

    /* Decide whether to take the fusion.
     *
     *   - Provably positive args: accept any strict improvement.
     *   - Otherwise sum c_i Log[a_i] and the fused Log differ by 2 Pi I k for
     *     an integer k that depends on the args' branches, so it is taken
     *     only for a NUMERIC constant whose 30-digit difference is 0 -- that
     *     decides k exactly.  The earlier gate ("the result collapsed to a
     *     small constant") was unsound: Log[x] + Log[1/x] -> 0 fails on the
     *     negative axis, and Log[-x] + Log[-1/x] -> 0 under x > 0 is 2 Pi I. */
    size_t old_score = simp_default_complexity(plus_expr);
    size_t new_score = simp_default_complexity(new_plus);
    bool take;
    /* With every a_i > 0, Log[Product[a_i^r_i]] = Sum[r_i Log[a_i]] for
     * integer r_i (the common-factor form), and Log[Product[a_i^c_i]] =
     * Sum[c_i Log[a_i]] only for REAL c_i: x Log[2] + x^2 Log[3] is not
     * Log[2^x 3^x^2] at x = 1 + 2 I. */
    if (all_args_positive && (common || all_coeffs_real)) {
        take = new_score < old_score;
    } else {
        take = false;
        if (new_score < old_score && is_small_constant(new_plus, 4)) {
            Expr* nq = eval_take(make_call1("NumericQ", expr_copy((Expr*)plus_expr)));
            bool numeric = nq && nq->type == EXPR_SYMBOL && nq->data.symbol.name == SYM_True;
            if (nq) expr_free(nq);
            if (numeric) {
                Expr* d = eval_take(make_call2("N",
                              make_call2("Plus", expr_copy((Expr*)plus_expr),
                                  make_call2("Times", expr_new_integer(-1), expr_copy(new_plus))),
                              expr_new_integer(30)));
                Expr* z = eval_take(make_call1("Abs", d));
                Expr* lt = eval_take(make_call2("Less", z, expr_new_integer(1)));
                take = lt && lt->type == EXPR_SYMBOL && lt->data.symbol.name == SYM_True;
                if (lt) expr_free(lt);
            }
        }
    }
    if (!take) {
        expr_free(new_plus);
        return NULL;
    }
    return new_plus;
}

/*
 * Bottom-up walk applying try_fuse_plus to every Plus subexpr.
 */
static Expr* pass_b_fuse(const Expr* e, const AssumeCtx* ctx) {
    if (!e || e->type != EXPR_FUNCTION) return NULL;

    size_t n = e->data.function.arg_count;
    Expr** new_args = NULL;
    bool any = false;
    for (size_t i = 0; i < n; i++) {
        Expr* r = pass_b_fuse(e->data.function.args[i], ctx);
        if (r) {
            if (!new_args) {
                new_args = (Expr**)calloc(n, sizeof(Expr*));
                for (size_t j = 0; j < i; j++)
                    new_args[j] = expr_copy(e->data.function.args[j]);
            }
            new_args[i] = r;
            any = true;
        } else if (new_args) {
            new_args[i] = expr_copy(e->data.function.args[i]);
        }
    }

    Expr* current = NULL;
    const Expr* target;
    if (any) {
        Expr* head_copy = expr_copy(e->data.function.head);
        Expr* rebuilt = expr_new_function(head_copy, new_args, n);
        free(new_args);
        current = eval_take(rebuilt);
        target = current;
    } else {
        target = e;
    }

    Expr* top = try_fuse_plus(target, ctx);
    if (top) {
        if (current) expr_free(current);
        return top;
    }
    return current;
}

/* ----------------------------------------------------------------------- */
/* Driver -- iterate the two passes to a fixed point.                      */
/* ----------------------------------------------------------------------- */

/* Recursion guard. Pass B may call Simplify on the fused argument, which
 * routes back through Simplify -> simp_dispatch -> simp_log_apply. The
 * argument is strictly smaller than the parent Plus so termination is
 * guaranteed structurally, but we cap depth at 2 to avoid unbounded work
 * on pathological inputs. Single-threaded by design (matches the rest of
 * the simp module). */
int simp_log_depth = 0;
/* Registered with tc_register_unwind_counter (simp.c): pass B's nested Simplify
 * can be unwound by a TimeConstrained, and a guard left raised disabled the Log
 * fusion for every later Simplify in the process. */
int* simp_log_depth_counter(void) { return &simp_log_depth; }

/* Cheap pre-check: skip the walker when the input has no Log subexpr. */
static bool has_log(const Expr* e) {
    if (!e) return false;
    if (e->type != EXPR_FUNCTION) return false;
    if (e->data.function.head &&
        e->data.function.head->type == EXPR_SYMBOL &&
        e->data.function.head->data.symbol.name == SYM_Log) return true;
    for (size_t i = 0; i < e->data.function.arg_count; i++) {
        if (has_log(e->data.function.args[i])) return true;
    }
    return false;
}

Expr* simp_log_apply(const Expr* e, const AssumeCtx* ctx) {
    if (!e) return NULL;
    if (!has_log(e)) return NULL;
    if (simp_log_depth >= 2) return NULL;

    simp_log_depth++;
    Expr* cur = expr_copy((Expr*)e);
    bool any_change = false;

    /* Bounded fixed-point loop. Each pass either makes progress or
     * leaves cur unchanged. Typical inputs converge in 1-2 iterations;
     * 6 is a safety cap, not a typical iteration count. */
    for (int iter = 0; iter < 6; iter++) {
        bool changed = false;

        Expr* a = pass_a_decompose(cur);
        if (a) {
            if (!expr_eq(a, cur)) {
                expr_free(cur);
                cur = a;
                changed = true;
                any_change = true;
            } else {
                expr_free(a);
            }
        }

        Expr* b = pass_b_fuse(cur, ctx);
        if (b) {
            if (!expr_eq(b, cur)) {
                expr_free(cur);
                cur = b;
                changed = true;
                any_change = true;
            } else {
                expr_free(b);
            }
        }
        if (!changed) break;
    }

    simp_log_depth--;
    if (!any_change || expr_eq(cur, e)) {
        expr_free(cur);
        return NULL;
    }
    return cur;
}

/* ----------------------------------------------------------------------- */
/* Unconditional fuser for equation solving (see simp_log.h).              */
/* ----------------------------------------------------------------------- */

/* True iff the interned symbol `var` occurs anywhere in `e`. Symbol names
 * are interned pointers, so identity is a pointer compare (the idiom used
 * throughout solve/). */
static bool subtree_contains_sym(const Expr* e, const Expr* var) {
    if (!e || !var || var->type != EXPR_SYMBOL) return false;
    if (e->type == EXPR_SYMBOL)
        return e->data.symbol.name == var->data.symbol.name;
    if (e->type == EXPR_FUNCTION) {
        if (subtree_contains_sym(e->data.function.head, var)) return true;
        for (size_t i = 0; i < e->data.function.arg_count; i++)
            if (subtree_contains_sym(e->data.function.args[i], var)) return true;
    }
    return false;
}

Expr* simp_log_fuse_all(const Expr* e, const Expr* var) {
    if (!e || e->type != EXPR_FUNCTION ||
        !e->data.function.head ||
        e->data.function.head->type != EXPR_SYMBOL ||
        e->data.function.head->data.symbol.name != SYM_Plus) {
        return NULL;
    }
    size_t n = e->data.function.arg_count;
    if (n < 2) return NULL;

    Expr** coeffs = (Expr**)calloc(n, sizeof(Expr*));
    Expr** args   = (Expr**)calloc(n, sizeof(Expr*));
    Expr** rest   = (Expr**)calloc(n, sizeof(Expr*));
    size_t n_log = 0, n_rest = 0;

    for (size_t i = 0; i < n; i++) {
        Expr* t = e->data.function.args[i];
        Expr* c = NULL; Expr* a = NULL;
        bool fusable = false;
        if (extract_log_term(t, &c, &a)) {
            /* Fuse only Log terms that involve the solve variable; var-free
             * logs stay in `rest` as additive constants the isolator shifts
             * to the RHS. With var == NULL every Log term is fused. */
            fusable = (var == NULL) || subtree_contains_sym(a, var);
        }
        if (fusable) {
            coeffs[n_log] = c;
            args[n_log]   = a;
            n_log++;
        } else {
            if (c) expr_free(c);
            if (a) expr_free(a);
            rest[n_rest++] = expr_copy(t);
        }
    }

    if (n_log < 2) {
        for (size_t i = 0; i < n_log; i++) { expr_free(coeffs[i]); expr_free(args[i]); }
        for (size_t i = 0; i < n_rest; i++) expr_free(rest[i]);
        free(coeffs); free(args); free(rest);
        return NULL;
    }

    /* Build the product Product[args[i] ^ coeffs[i]]; the Power factors adopt
     * args[]/coeffs[]. */
    Expr** factors = (Expr**)calloc(n_log, sizeof(Expr*));
    for (size_t i = 0; i < n_log; i++)
        factors[i] = make_call2("Power", args[i], coeffs[i]);
    free(coeffs); free(args);
    Expr* prod = expr_new_function(expr_new_symbol(SYM_Times), factors, n_log);
    free(factors);
    Expr* prod_eval = eval_take(prod);

    /* Together folds to a single fraction; Cancel removes common factors so
     * e.g. (t^2 - x^2)/(t - x) -> t + x, yielding a clean linear inner
     * equation instead of a quadratic with an extraneous root. Both return a
     * valid (never NULL) evaluated tree. */
    Expr* tg = eval_take(make_call1("Together", expr_copy(prod_eval)));
    if (tg) { expr_free(prod_eval); prod_eval = tg; }
    Expr* cn = eval_take(make_call1("Cancel", expr_copy(prod_eval)));
    if (cn) { expr_free(prod_eval); prod_eval = cn; }

    Expr* fused_log = eval_take(make_call1("Log", prod_eval));

    Expr** all = (Expr**)calloc(n_rest + 1, sizeof(Expr*));
    all[0] = fused_log;
    for (size_t i = 0; i < n_rest; i++) all[i + 1] = rest[i];
    free(rest);

    Expr* new_plus;
    if (n_rest + 1 == 1) {
        new_plus = all[0];
        free(all);
    } else {
        new_plus = eval_take(expr_new_function(expr_new_symbol(SYM_Plus),
                                               all, n_rest + 1));
        free(all);
    }
    return new_plus;
}
