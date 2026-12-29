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
/* AssumeCtx -- normalised fact set                                        */
/* ----------------------------------------------------------------------- */

static void ctx_push(AssumeCtx* ctx, const Expr* fact) {
    if (ctx->count >= ctx->capacity) {
        size_t new_cap = ctx->capacity ? ctx->capacity * 2 : 8;
        Expr** np = (Expr**)realloc(ctx->facts, new_cap * sizeof(Expr*));
        if (!np) return;
        ctx->facts = np;
        ctx->capacity = new_cap;
    }
    ctx->facts[ctx->count++] = expr_copy((Expr*)fact);
}

static void ctx_walk(AssumeCtx* ctx, const Expr* a) {
    if (!a) return;
    if (a->type == EXPR_SYMBOL) {
        if (a->data.symbol.name == SYM_True) return;
        if (a->data.symbol.name == SYM_False) {
            ctx->inconsistent = true;
            return;
        }
        ctx_push(ctx, a);
        return;
    }
    if (a->type == EXPR_FUNCTION &&
        a->data.function.head &&
        a->data.function.head->type == EXPR_SYMBOL) {
        const char* h = a->data.function.head->data.symbol.name;
        if (h == SYM_And || h == SYM_List) {
            for (size_t i = 0; i < a->data.function.arg_count; i++) {
                ctx_walk(ctx, a->data.function.args[i]);
            }
            return;
        }
        /* Element[{x1, ..., xN}, dom] and Element[x1|x2|...|xN, dom] are
         * both shorthand for the conjunction of Element[xi, dom]. Split
         * into per-variable facts so prov_re / fact_in_domain see each
         * variable individually. */
        if (h == SYM_Element &&
            a->data.function.arg_count == 2 &&
            a->data.function.args[0]->type == EXPR_FUNCTION &&
            a->data.function.args[0]->data.function.head &&
            a->data.function.args[0]->data.function.head->type == EXPR_SYMBOL &&
            (a->data.function.args[0]->data.function.head->data.symbol.name == SYM_List ||
             a->data.function.args[0]->data.function.head->data.symbol.name == SYM_Alternatives)) {
            const Expr* xs  = a->data.function.args[0];
            const Expr* dom = a->data.function.args[1];
            for (size_t i = 0; i < xs->data.function.arg_count; i++) {
                Expr* sub_args[2] = {
                    expr_copy(xs->data.function.args[i]),
                    expr_copy((Expr*)dom)
                };
                Expr* fact = expr_new_function(expr_new_symbol(SYM_Element),
                                               sub_args, 2);
                ctx_push(ctx, fact);
                expr_free(fact);
            }
            return;
        }
        /* Chained comparisons -- a < b < c, or the mixed a <= b < c which
         * parses to Inequality[a, LessEqual, b, Less, c] -- are shorthand
         * for the conjunction of the pairwise relations. The pairwise 2-arg
         * facts are what every fact_implies_* helper matches on; the chained
         * n-ary / Inequality forms match none of them. Split so a single
         * symbol in the middle picks up both of its bounds. */
        if ((h == SYM_Less || h == SYM_Greater ||
             h == SYM_LessEqual || h == SYM_GreaterEqual) &&
            a->data.function.arg_count >= 3) {
            for (size_t i = 0; i + 1 < a->data.function.arg_count; i++) {
                Expr* pair[2] = { expr_copy(a->data.function.args[i]),
                                  expr_copy(a->data.function.args[i + 1]) };
                Expr* fact = expr_new_function(expr_new_symbol(h), pair, 2);
                ctx_push(ctx, fact);
                expr_free(fact);
            }
            return;
        }
        if (h == SYM_Inequality && a->data.function.arg_count >= 5 &&
            (a->data.function.arg_count % 2) == 1) {
            for (size_t i = 0; i + 2 < a->data.function.arg_count; i += 2) {
                const Expr* op = a->data.function.args[i + 1];
                if (op->type != EXPR_SYMBOL) continue;
                Expr* pair[2] = { expr_copy(a->data.function.args[i]),
                                  expr_copy(a->data.function.args[i + 2]) };
                Expr* fact = expr_new_function(expr_copy((Expr*)op), pair, 2);
                ctx_push(ctx, fact);
                expr_free(fact);
            }
            return;
        }
    }
    ctx_push(ctx, a);
}

static void ctx_saturate_signs(AssumeCtx* ctx);

AssumeCtx* assume_ctx_from_expr(const Expr* assum) {
    AssumeCtx* ctx = (AssumeCtx*)calloc(1, sizeof(AssumeCtx));
    if (!ctx) return NULL;
    ctx_walk(ctx, assum);
    ctx_saturate_signs(ctx);
    return ctx;
}

void assume_ctx_free(AssumeCtx* ctx) {
    if (!ctx) return;
    for (size_t i = 0; i < ctx->count; i++) expr_free(ctx->facts[i]);
    free(ctx->facts);
    free(ctx);
}

/* ----------------------------------------------------------------------- */
/* Domain queries                                                          */
/* ----------------------------------------------------------------------- */

/* Three-valued sign for numeric literals: -1, 0, +1, or 2 (unknown). */
int numeric_sign(const Expr* e) {
    if (!e) return 2;
    if (e->type == EXPR_INTEGER) {
        if (e->data.integer > 0) return 1;
        if (e->data.integer < 0) return -1;
        return 0;
    }
    if (e->type == EXPR_BIGINT) return mpz_sgn(e->data.bigint);
    if (e->type == EXPR_REAL) {
        if (e->data.real > 0) return 1;
        if (e->data.real < 0) return -1;
        return 0;
    }
    return 2;
}

bool fact_is_function(const Expr* f, const char* head, size_t arity) {
    return head_is(f, intern_symbol(head))
        && f->data.function.arg_count == arity;
}

static bool fact_implies_strict_positive(const Expr* f, const Expr* x) {
    if (f->type != EXPR_FUNCTION) return false;
    if (f->data.function.arg_count != 2) return false;
    if (f->data.function.head->type != EXPR_SYMBOL) return false;
    const char* h = f->data.function.head->data.symbol.name;
    Expr* a = f->data.function.args[0];
    Expr* b = f->data.function.args[1];

    /* Greater[x, c] with c >= 0 (any sign with c == 0 still means x > 0). */
    if (h == SYM_Greater) {
        if (expr_eq(a, x)) {
            int s = numeric_sign(b);
            return (s == 0 || s == 1);
        }
    }
    /* Less[c, x] with c >= 0. */
    if (h == SYM_Less) {
        if (expr_eq(b, x)) {
            int s = numeric_sign(a);
            return (s == 0 || s == 1);
        }
    }
    /* GreaterEqual[x, c] with c > 0. */
    if (h == SYM_GreaterEqual) {
        if (expr_eq(a, x)) {
            int s = numeric_sign(b);
            return s == 1;
        }
    }
    /* LessEqual[c, x] with c > 0. */
    if (h == SYM_LessEqual) {
        if (expr_eq(b, x)) {
            int s = numeric_sign(a);
            return s == 1;
        }
    }
    return false;
}

static bool fact_implies_nonneg(const Expr* f, const Expr* x) {
    if (fact_implies_strict_positive(f, x)) return true;
    if (f->type != EXPR_FUNCTION) return false;
    if (f->data.function.arg_count != 2) return false;
    if (f->data.function.head->type != EXPR_SYMBOL) return false;
    const char* h = f->data.function.head->data.symbol.name;
    Expr* a = f->data.function.args[0];
    Expr* b = f->data.function.args[1];
    /* x >= c with c >= 0 ; or c <= x with c >= 0. */
    if (h == SYM_GreaterEqual && expr_eq(a, x)) {
        int s = numeric_sign(b);
        return (s == 0 || s == 1);
    }
    if (h == SYM_LessEqual && expr_eq(b, x)) {
        int s = numeric_sign(a);
        return (s == 0 || s == 1);
    }
    return false;
}

static bool fact_implies_strict_negative(const Expr* f, const Expr* x) {
    if (f->type != EXPR_FUNCTION) return false;
    if (f->data.function.arg_count != 2) return false;
    if (f->data.function.head->type != EXPR_SYMBOL) return false;
    const char* h = f->data.function.head->data.symbol.name;
    Expr* a = f->data.function.args[0];
    Expr* b = f->data.function.args[1];
    /* Less[x, c] with c <= 0. */
    if (h == SYM_Less && expr_eq(a, x)) {
        int s = numeric_sign(b);
        return (s == 0 || s == -1);
    }
    /* Greater[c, x] with c <= 0. */
    if (h == SYM_Greater && expr_eq(b, x)) {
        int s = numeric_sign(a);
        return (s == 0 || s == -1);
    }
    /* LessEqual[x, c] with c < 0. */
    if (h == SYM_LessEqual && expr_eq(a, x)) {
        int s = numeric_sign(b);
        return s == -1;
    }
    /* GreaterEqual[c, x] with c < 0. */
    if (h == SYM_GreaterEqual && expr_eq(b, x)) {
        int s = numeric_sign(a);
        return s == -1;
    }
    return false;
}

static bool fact_implies_nonpos(const Expr* f, const Expr* x) {
    if (fact_implies_strict_negative(f, x)) return true;
    if (f->type != EXPR_FUNCTION) return false;
    if (f->data.function.arg_count != 2) return false;
    if (f->data.function.head->type != EXPR_SYMBOL) return false;
    const char* h = f->data.function.head->data.symbol.name;
    Expr* a = f->data.function.args[0];
    Expr* b = f->data.function.args[1];
    if (h == SYM_LessEqual && expr_eq(a, x)) {
        int s = numeric_sign(b);
        return (s == 0 || s == -1);
    }
    if (h == SYM_GreaterEqual && expr_eq(b, x)) {
        int s = numeric_sign(a);
        return (s == 0 || s == -1);
    }
    return false;
}

/* Element[x, Domain] match. */
bool fact_in_domain(const Expr* f, const Expr* x, const char* dom) {
    if (!fact_is_function(f, "Element", 2)) return false;
    if (!expr_eq(f->data.function.args[0], x)) return false;
    Expr* d = f->data.function.args[1];
    return d->type == EXPR_SYMBOL && strcmp(d->data.symbol.name, dom) == 0;
}

/* Recognise facts that prove `x` is an even integer. The most common form
 * users write is Mod[x, 2] == 0; Equal is Orderless so we accept the args
 * in either order. Element[x, Evens] is also accepted. v1 doesn't try to
 * decompose `x == 2 k` style facts -- those would need a follow-up
 * "k is integer" check that the assumption layer doesn't surface yet. */
static bool fact_implies_even(const Expr* f, const Expr* x) {
    if (fact_in_domain(f, x, "Evens")) return true;
    if (!fact_is_function(f, "Equal", 2)) return false;
    Expr* a = f->data.function.args[0];
    Expr* b = f->data.function.args[1];
    /* Look for Mod[x, 2] on either side, with 0 on the other side. */
    Expr* mod = NULL;
    Expr* zero = NULL;
    if (a->type == EXPR_FUNCTION &&
        a->data.function.head &&
        a->data.function.head->type == EXPR_SYMBOL &&
        a->data.function.head->data.symbol.name == SYM_Mod) {
        mod = a; zero = b;
    } else if (b->type == EXPR_FUNCTION &&
               b->data.function.head &&
               b->data.function.head->type == EXPR_SYMBOL &&
               b->data.function.head->data.symbol.name == SYM_Mod) {
        mod = b; zero = a;
    }
    if (!mod || !zero) return false;
    if (mod->data.function.arg_count != 2) return false;
    if (!expr_eq(mod->data.function.args[0], x)) return false;
    Expr* m = mod->data.function.args[1];
    if (m->type != EXPR_INTEGER || m->data.integer != 2) return false;
    if (zero->type != EXPR_INTEGER || zero->data.integer != 0) return false;
    return true;
}

/* Standard positive real symbols recognised without a fact. */
bool is_positive_constant_symbol(const char* s) {
    return strcmp(s, "Pi") == 0 ||
           strcmp(s, "E") == 0 ||
           strcmp(s, "EulerGamma") == 0 ||
           strcmp(s, "GoldenRatio") == 0 ||
           strcmp(s, "Catalan") == 0 ||
           strcmp(s, "Degree") == 0 ||
           strcmp(s, "Glaisher") == 0 ||
           strcmp(s, "Khinchin") == 0;
}

/* Symbols whose value is always real-valued. */
bool is_real_constant_symbol(const char* s) {
    if (is_positive_constant_symbol(s)) return true;
    return strcmp(s, "MachineEpsilon") == 0;
}

/* Forward declarations for mutual recursion across the predicate family. */
bool prov_pos(const AssumeCtx* ctx, const Expr* x);
bool prov_nn (const AssumeCtx* ctx, const Expr* x);
bool prov_neg(const AssumeCtx* ctx, const Expr* x);
bool prov_np (const AssumeCtx* ctx, const Expr* x);
bool prov_int(const AssumeCtx* ctx, const Expr* x);
bool prov_re (const AssumeCtx* ctx, const Expr* x);

/* Local helper: true iff `e` contains a free (unknown) symbol leaf as
 * an argument position — i.e. a symbol other than the named numeric
 * constants Pi / E / EulerGamma / GoldenRatio / Catalan / Degree /
 * Glaisher / Khinchin appearing somewhere a numeric value would be
 * required. Function heads (Cos, Sin, Log, ...) do NOT count even
 * though they are non-constant symbol leaves: `Cos[2]` is fully
 * numeric. This is the cheap gate before paying for `numericalize`. */
static bool nsf_has_free_symbol(const Expr* e) {
    if (!e) return false;
    if (e->type == EXPR_SYMBOL) {
        return !is_real_constant_symbol(e->data.symbol.name);
    }
    if (e->type != EXPR_FUNCTION) return false;
    /* Skip the head — Cos/Sin/Log/etc. are not "free variables" even
     * though they aren't recognised numeric constants. */
    for (size_t i = 0; i < e->data.function.arg_count; i++) {
        if (nsf_has_free_symbol(e->data.function.args[i])) return true;
    }
    return false;
}

/* Numerical sign fallback used by prov_pos / prov_neg when structural
 * analysis can't decide. Returns +1 / -1 if N[x] is a finite real number
 * whose magnitude is far enough from zero to rule out accumulated MPFR
 * roundoff (we use ~1e-20 with ~100 bits of working precision, leaving
 * a ~5-decade safety margin). Returns 0 ("undecided") when:
 *   - x contains a free symbol (no numeric value to compute),
 *   - numericalize couldn't produce a numeric result,
 *   - the magnitude is within the safety margin (the expression may
 *     algebraically be exactly zero — caller must NOT assume a sign),
 *   - the numeric result isn't a real number (e.g. Complex[2.0, 3.0]).
 *
 * This is critical for Simplify[Sqrt[e^2] - e] when e contains numeric
 * sub-expressions like Cos[2] whose negativity defeats the structural
 * Plus-of-nonneg rule but whose contribution to e is small enough that
 * e is still numerically positive. The reason this is sound: if e is
 * numerically e.g. ~1.24 with 100-bit precision, no rearrangement of
 * the algebraic identity can make it secretly zero. */
static int numeric_sign_fallback(const Expr* x) {
    if (!x) return 0;
    /* Integer / bigint / real / mpfr literals already handled by the
     * inline numeric_sign() in prov_pos / prov_neg; skip to avoid
     * pointless allocation. */
    if (x->type == EXPR_INTEGER || x->type == EXPR_BIGINT ||
        x->type == EXPR_REAL) return 0;
    /* Performance gate: skip if x has any free symbol — numericalize
     * would just rebuild the same tree without producing a numeric
     * result, but the recursive walk is expensive for deep inputs. */
    if (nsf_has_free_symbol(x)) return 0;
#ifdef USE_MPFR
    if (x->type == EXPR_MPFR) return 0;
    NumericSpec spec;
    spec.mode = NUMERIC_MODE_MPFR;
    spec.bits = 100;  /* ~30 decimal digits */
#else
    NumericSpec spec = numeric_machine_spec();
#endif
    Expr* num = numericalize(x, spec);
    if (!num) return 0;
    int sign = 0;
#ifdef USE_MPFR
    if (num->type == EXPR_MPFR) {
        if (mpfr_number_p(num->data.mpfr)) {
            int s = mpfr_sgn(num->data.mpfr);
            if (s != 0) {
                /* |num| > 1e-20 ? */
                mpfr_t thresh;
                mpfr_init2(thresh, 64);
                mpfr_set_str(thresh, "1e-20", 10, MPFR_RNDN);
                if (mpfr_cmpabs(num->data.mpfr, thresh) > 0) {
                    sign = s;
                }
                mpfr_clear(thresh);
            }
        }
    } else
#endif
    if (num->type == EXPR_REAL) {
        double v = num->data.real;
        if (isfinite(v) && fabs(v) > 1e-10) {
            sign = (v > 0) ? 1 : -1;
        }
    } else if (num->type == EXPR_INTEGER) {
        if (num->data.integer > 0) sign = 1;
        else if (num->data.integer < 0) sign = -1;
    } else if (num->type == EXPR_BIGINT) {
        sign = mpz_sgn(num->data.bigint);
    }
    /* Any other shape (symbol, function, Complex, ...) leaves sign at 0. */
    expr_free(num);
    return sign;
}

/* True iff every argument of `e` is provably real-valued. */
static bool all_real(const AssumeCtx* ctx, const Expr* e) {
    if (!e || e->type != EXPR_FUNCTION) return false;
    for (size_t i = 0; i < e->data.function.arg_count; i++) {
        if (!prov_re(ctx, e->data.function.args[i])) return false;
    }
    return true;
}

static bool fact_directly_positive(const AssumeCtx* ctx, const Expr* x) {
    if (!ctx) return false;
    for (size_t i = 0; i < ctx->count; i++) {
        if (fact_implies_strict_positive(ctx->facts[i], x)) return true;
    }
    return false;
}

static bool fact_directly_nonneg(const AssumeCtx* ctx, const Expr* x) {
    if (!ctx) return false;
    for (size_t i = 0; i < ctx->count; i++) {
        if (fact_implies_nonneg(ctx->facts[i], x)) return true;
    }
    return false;
}

static bool fact_directly_negative(const AssumeCtx* ctx, const Expr* x) {
    if (!ctx) return false;
    for (size_t i = 0; i < ctx->count; i++) {
        if (fact_implies_strict_negative(ctx->facts[i], x)) return true;
    }
    return false;
}

static bool fact_directly_nonpos(const AssumeCtx* ctx, const Expr* x) {
    if (!ctx) return false;
    for (size_t i = 0; i < ctx->count; i++) {
        if (fact_implies_nonpos(ctx->facts[i], x)) return true;
    }
    return false;
}

/* True iff `x` is provably an even integer under `ctx`. Recognises
 * Mod[x, 2] == 0 and Element[x, Evens]; integer literals are handled at
 * the leaf level so we don't need a separate fact for them.
 *
 * Times propagation: a product is even when at least one factor is even
 * and every factor is integer-valued — covers `2*n` with `n` integer. */
bool prov_even(const AssumeCtx* ctx, const Expr* x) {
    if (!x) return false;
    if (x->type == EXPR_INTEGER) return (x->data.integer % 2) == 0;
    if (x->type == EXPR_BIGINT) return mpz_even_p(x->data.bigint) != 0;
    if (ctx) {
        for (size_t i = 0; i < ctx->count; i++) {
            if (fact_implies_even(ctx->facts[i], x)) return true;
        }
    }
    /* Times propagation: at least one factor even AND all factors int. */
    if (x->type == EXPR_FUNCTION &&
        x->data.function.head &&
        x->data.function.head->type == EXPR_SYMBOL &&
        x->data.function.head->data.symbol.name == SYM_Times) {
        bool any_even = false;
        bool all_int = true;
        for (size_t i = 0; i < x->data.function.arg_count; i++) {
            const Expr* f = x->data.function.args[i];
            if (!prov_int(ctx, f)) { all_int = false; break; }
            if (prov_even(ctx, f)) any_even = true;
        }
        if (all_int && any_even) return true;
    }
    return false;
}

bool assume_known_even(const AssumeCtx* ctx, const Expr* x) {
    return prov_even(ctx, x);
}

bool prov_pos(const AssumeCtx* ctx, const Expr* x) {
    if (!x) return false;
    if (numeric_sign(x) == 1) return true;
    if (fact_directly_positive(ctx, x)) return true;
    /* Element[x, PositiveIntegers] => x > 0. */
    if (ctx) {
        for (size_t i = 0; i < ctx->count; i++)
            if (fact_in_domain(ctx->facts[i], x, "PositiveIntegers")) return true;
    }
    if (x->type == EXPR_SYMBOL && is_positive_constant_symbol(x->data.symbol.name)) return true;
    if (x->type == EXPR_FUNCTION &&
        x->data.function.head &&
        x->data.function.head->type == EXPR_SYMBOL) {
        const char* h = x->data.function.head->data.symbol.name;
        size_t n = x->data.function.arg_count;
        Expr** a = x->data.function.args;
        /* Times: positive iff every factor positive. We DON'T early-return
         * `false` on a structural mismatch — falling through gives the
         * numerical-sign fallback below a chance to catch expressions that
         * are positive in spite of a locally-unprovable factor (e.g.
         * a product whose net sign is decidable numerically). */
        if (h == SYM_Times && n > 0) {
            bool all_pos = true;
            for (size_t i = 0; i < n; i++) {
                if (!prov_pos(ctx, a[i])) { all_pos = false; break; }
            }
            if (all_pos) return true;
        }
        /* Plus: at least one strictly positive, all others non-negative.
         * Same fall-through-on-failure as Times so the numeric fallback
         * gets a shot — needed for sums like 1 + Cos[2] + ... where one
         * term is locally negative but the total is unambiguously positive. */
        if (h == SYM_Plus && n > 0) {
            bool plus_ok = true;
            bool any = false;
            for (size_t i = 0; i < n; i++) {
                if (prov_pos(ctx, a[i])) { any = true; continue; }
                if (prov_nn(ctx, a[i])) continue;
                plus_ok = false; break;
            }
            if (plus_ok && any) return true;
        }
        /* Power: a positive base to a REAL power is positive (p^q =
         * Exp[q Log[p]] with q Log[p] real). Not to any power: E^(I x) is on
         * the unit circle, and treating E^((2 I) n Pi) as positive made
         * Arg[I E^(2 I n Pi)] = Pi/2 and Simplify[Arg[Exp[I Pi (2 n + 1/2)]]
         * - Pi/2, Element[n, Reals]] = 0, both false for non-integer n. */
        if (h == SYM_Power && n == 2) {
            if (prov_pos(ctx, a[0]) && prov_re(ctx, a[1])) return true;
        }
        /* Exp[real] is strictly positive. */
        if (h == SYM_Exp && n == 1) {
            if (prov_re(ctx, a[0])) return true;
        }
        /* Abs[x] >= 0; strictly > 0 only when x != 0, which we cannot prove
         * from sign alone, so fall back to nonneg here. */
        /* Tan[u], Cot[u] > 0 when Sin[u] and Cos[u] are strictly of one sign
         * (sign_deep has the non-strict version); Log[Tan[x]] needs it. */
        if ((h == SYM_Tan || h == SYM_Cot) && n == 1) {
            Expr* su = expr_new_function(expr_new_symbol(SYM_Sin),
                           (Expr*[]){ expr_copy(a[0]) }, 1);
            Expr* cu = expr_new_function(expr_new_symbol(SYM_Cos),
                           (Expr*[]){ expr_copy(a[0]) }, 1);
            bool r = (prov_pos(ctx, su) && prov_pos(ctx, cu)) ||
                     (prov_neg(ctx, su) && prov_neg(ctx, cu));
            expr_free(su); expr_free(cu);
            if (r) return true;
        }
        /* Cosh[real] >= 1 > 0. */
        if (h == SYM_Cosh && n == 1 && prov_re(ctx, a[0])) return true;
        /* Sech[real] in (0, 1] > 0. */
        if (h == SYM_Sech && n == 1 && prov_re(ctx, a[0])) return true;
        /* The odd hyperbolics are strictly sign-preserving in a real argument:
         * sign(Sinh[u]) = sign(Tanh[u]) = sign(Coth[u]) = sign(Csch[u]) = sign(u).
         * So each is > 0 exactly when the argument is provably > 0 (which already
         * forces the argument real, keeping Coth/Csch away from their u=0 pole). */
        if ((h == SYM_Sinh || h == SYM_Tanh || h == SYM_Coth || h == SYM_Csch) &&
            n == 1 && prov_pos(ctx, a[0])) return true;
        /* Gamma[x] > 0 for x > 0; n! > 0 for n >= 0 (so nested real/positive
         * proofs through a Gamma/Factorial denominator go through). */
        if (h == SYM_Gamma && n == 1 && prov_pos(ctx, a[0])) return true;
        if (h == SYM_Factorial && n == 1 && prov_nn(ctx, a[0])) return true;
        /* Sqrt[positive] is positive (and Sqrt is Power[_, 1/2]; that path
         * handled above already). */
    }
    /* Last resort: numerical sign check. Handles the case where the
     * structural Plus-of-nonneg rule fails because some term (e.g. Cos[2])
     * is locally negative, but the overall expression is still positive
     * — see numeric_sign_fallback for the safety analysis. */
    if (numeric_sign_fallback(x) == 1) return true;
    return false;
}

bool prov_nn(const AssumeCtx* ctx, const Expr* x) {
    if (!x) return false;
    int s = numeric_sign(x);
    if (s == 1 || s == 0) return true;
    if (prov_pos(ctx, x)) return true;
    if (fact_directly_nonneg(ctx, x)) return true;
    /* Element[x, {Positive,Nonnegative}Integers] => x >= 0. */
    if (ctx) {
        for (size_t i = 0; i < ctx->count; i++)
            if (fact_in_domain(ctx->facts[i], x, "PositiveIntegers") ||
                fact_in_domain(ctx->facts[i], x, "NonnegativeIntegers")) return true;
    }
    if (x->type == EXPR_FUNCTION &&
        x->data.function.head &&
        x->data.function.head->type == EXPR_SYMBOL) {
        const char* h = x->data.function.head->data.symbol.name;
        size_t n = x->data.function.arg_count;
        Expr** a = x->data.function.args;
        if (h == SYM_Times && n > 0) {
            for (size_t i = 0; i < n; i++) {
                if (!prov_nn(ctx, a[i])) return false;
            }
            return true;
        }
        if (h == SYM_Plus && n > 0) {
            for (size_t i = 0; i < n; i++) {
                if (!prov_nn(ctx, a[i])) return false;
            }
            return true;
        }
        /* Abs[real] >= 0. */
        if (h == SYM_Abs && n == 1 && prov_re(ctx, a[0])) return true;
        /* x^(2k) is non-negative for real x and integer k -- common case
         * x^2 covered via the integer-2 literal exponent. */
        if (h == SYM_Power && n == 2 && prov_re(ctx, a[0])) {
            if (a[1]->type == EXPR_INTEGER && (a[1]->data.integer % 2) == 0) return true;
        }
    }
    return false;
}

bool prov_neg(const AssumeCtx* ctx, const Expr* x) {
    if (!x) return false;
    if (numeric_sign(x) == -1) return true;
    if (fact_directly_negative(ctx, x)) return true;
    /* Element[x, NegativeIntegers] => x < 0. */
    if (ctx) {
        for (size_t i = 0; i < ctx->count; i++)
            if (fact_in_domain(ctx->facts[i], x, "NegativeIntegers")) return true;
    }
    /* The odd hyperbolics are strictly sign-preserving in a real argument, so
     * Sinh[u]/Tanh[u]/Coth[u]/Csch[u] < 0 exactly when u is provably < 0 (which
     * forces u real and, for Coth/Csch, away from the u=0 pole). Mirrors the
     * positive case in prov_pos. */
    if (x->type == EXPR_FUNCTION &&
        x->data.function.head &&
        x->data.function.head->type == EXPR_SYMBOL) {
        const char* h = x->data.function.head->data.symbol.name;
        size_t n = x->data.function.arg_count;
        Expr** a = x->data.function.args;
        if ((h == SYM_Sinh || h == SYM_Tanh || h == SYM_Coth || h == SYM_Csch) &&
            n == 1 && prov_neg(ctx, a[0])) return true;
    }
    /* Times: even number of negatives among factors, with the rest positive,
     * gives positive (not negative). For "negative" we need an odd number of
     * negative factors and the rest positive. v1 keeps this simple. */
    /* Last resort: numerical sign check — mirrors the fallback in
     * prov_pos. Catches expressions like 1 + Cos[2] + Cos[3] - 3 whose
     * negativity isn't visible structurally. */
    if (numeric_sign_fallback(x) == -1) return true;
    return false;
}

bool prov_np(const AssumeCtx* ctx, const Expr* x) {
    if (!x) return false;
    int s = numeric_sign(x);
    if (s == -1 || s == 0) return true;
    if (prov_neg(ctx, x)) return true;
    if (fact_directly_nonpos(ctx, x)) return true;
    /* Element[x, {Negative,Nonpositive}Integers] => x <= 0. */
    if (ctx) {
        for (size_t i = 0; i < ctx->count; i++)
            if (fact_in_domain(ctx->facts[i], x, "NegativeIntegers") ||
                fact_in_domain(ctx->facts[i], x, "NonpositiveIntegers")) return true;
    }
    return false;
}

bool prov_int(const AssumeCtx* ctx, const Expr* x) {
    if (!x) return false;
    if (x->type == EXPR_INTEGER || x->type == EXPR_BIGINT) return true;
    if (!ctx) return false;
    for (size_t i = 0; i < ctx->count; i++) {
        if (fact_in_domain(ctx->facts[i], x, "Integers") ||
            fact_in_domain(ctx->facts[i], x, "PositiveIntegers") ||
            fact_in_domain(ctx->facts[i], x, "NonnegativeIntegers") ||
            fact_in_domain(ctx->facts[i], x, "NegativeIntegers") ||
            fact_in_domain(ctx->facts[i], x, "NonpositiveIntegers")) return true;
    }
    if (x->type == EXPR_FUNCTION &&
        x->data.function.head &&
        x->data.function.head->type == EXPR_SYMBOL) {
        const char* h = x->data.function.head->data.symbol.name;
        size_t n = x->data.function.arg_count;
        Expr** a = x->data.function.args;
        if ((h == SYM_Times || h == SYM_Plus) && n > 0) {
            for (size_t i = 0; i < n; i++) {
                if (!prov_int(ctx, a[i])) return false;
            }
            return true;
        }
        /* Power[int, nonneg-int] is integer -- including a symbolic exponent
         * proven to be a nonnegative integer (e.g. Floor[x]^k with k > 0). */
        if (h == SYM_Power && n == 2 && prov_int(ctx, a[0]) &&
            prov_int(ctx, a[1]) && prov_nn(ctx, a[1])) return true;
        /* Integer-valued roundings of a real argument are integers. */
        if (n == 1 && prov_re(ctx, a[0]) &&
            (h == SYM_Floor || h == SYM_Ceiling ||
             h == SYM_Round || h == SYM_IntegerPart)) return true;
        /* Mod[a,b] / Quotient[a,b] of integers are integers. */
        if (n == 2 && prov_int(ctx, a[0]) && prov_int(ctx, a[1]) &&
            (h == SYM_Mod || h == SYM_Quotient)) return true;
    }
    return false;
}

/* A relational fact whose truth forces its algebraic operands to be real. Only
 * inequalities do so; an equation (Equal/Unequal) does not (a + b == 0 admits
 * complex a, b). */
static bool fact_is_inequality(const Expr* f) {
    if (!f || f->type != EXPR_FUNCTION || !f->data.function.head ||
        f->data.function.head->type != EXPR_SYMBOL) return false;
    const char* h = f->data.function.head->data.symbol.name;
    return h == SYM_Less || h == SYM_LessEqual ||
           h == SYM_Greater || h == SYM_GreaterEqual ||
           h == SYM_Inequality;
}

/* True iff the interned symbol name appears anywhere within e. */
static bool expr_mentions_symbol(const Expr* e, const char* name) {
    if (!e) return false;
    if (e->type == EXPR_SYMBOL) return e->data.symbol.name == name;
    if (e->type == EXPR_FUNCTION) {
        if (expr_mentions_symbol(e->data.function.head, name)) return true;
        for (size_t i = 0; i < e->data.function.arg_count; i++)
            if (expr_mentions_symbol(e->data.function.args[i], name)) return true;
    }
    return false;
}

/* Does e mention the symbol algebraically -- outside the argument of a
 * real-part head (Re, Im, Abs, Arg, Conjugate)?  Im[x] > 0 says nothing about
 * x being real (it says the opposite); reading it as "x is real" made the
 * context contradictory (Im[x] = 0), and a contradictory context entails
 * everything: Refine[Im[x] < 0, Im[x] > 0] was True. */
static bool mentions_algebraically(const Expr* e, const char* name) {
    if (!e) return false;
    if (e->type == EXPR_SYMBOL) return e->data.symbol.name == name || strcmp(e->data.symbol.name, name) == 0;
    if (e->type != EXPR_FUNCTION) return false;
    const Expr* h = e->data.function.head;
    if (h && h->type == EXPR_SYMBOL &&
        (h->data.symbol.name == SYM_Re || h->data.symbol.name == SYM_Im ||
         h->data.symbol.name == SYM_Abs || h->data.symbol.name == SYM_Arg ||
         h->data.symbol.name == SYM_Conjugate))
        return false;
    for (size_t i = 0; i < e->data.function.arg_count; i++)
        if (mentions_algebraically(e->data.function.args[i], name)) return true;
    return false;
}

bool prov_re(const AssumeCtx* ctx, const Expr* x) {
    if (!x) return false;
    if (x->type == EXPR_INTEGER || x->type == EXPR_BIGINT || x->type == EXPR_REAL) return true;
    /* A Rational literal (Rational[p, q], how 1/2 etc. are stored) is real.
     * Without this a rational coefficient poisons all_real, e.g. prov_re[x/2]
     * fails on the 1/2 factor even when x is real. */
    if (x->type == EXPR_FUNCTION && x->data.function.head &&
        x->data.function.head->type == EXPR_SYMBOL &&
        x->data.function.head->data.symbol.name == SYM_Rational) return true;
    if (prov_int(ctx, x)) return true;
    if (x->type == EXPR_SYMBOL) {
        if (is_real_constant_symbol(x->data.symbol.name)) return true;
    }
    if (ctx) {
        for (size_t i = 0; i < ctx->count; i++) {
            const Expr* f = ctx->facts[i];
            if (fact_in_domain(f, x, "Reals") ||
                fact_in_domain(f, x, "Rationals") ||
                fact_in_domain(f, x, "Integers") ||
                fact_in_domain(f, x, "Algebraics")) return true;
            if (fact_implies_nonneg(f, x) || fact_implies_nonpos(f, x)) return true;
        }
        /* A bare symbol appearing algebraically in an inequality assumption is
         * assumed real ("quantities that appear algebraically in inequalities
         * are always assumed to be real"). */
        if (x->type == EXPR_SYMBOL) {
            for (size_t i = 0; i < ctx->count; i++)
                if (fact_is_inequality(ctx->facts[i]) &&
                    mentions_algebraically(ctx->facts[i], x->data.symbol.name))
                    return true;
        }
    }
    if (x->type == EXPR_FUNCTION &&
        x->data.function.head &&
        x->data.function.head->type == EXPR_SYMBOL) {
        const char* h = x->data.function.head->data.symbol.name;
        size_t n = x->data.function.arg_count;
        Expr** a = x->data.function.args;
        if ((h == SYM_Times || h == SYM_Plus) && n > 0 && all_real(ctx, x)) {
            return true;
        }
        /* Power[positive, real] is real. Power[real, integer] is real. */
        if (h == SYM_Power && n == 2) {
            if (prov_pos(ctx, a[0]) && prov_re(ctx, a[1])) return true;
            if (prov_re(ctx, a[0]) && prov_int(ctx, a[1])) return true;
        }
        /* Real-valued elementary functions of real arguments. */
        if (n == 1 && prov_re(ctx, a[0])) {
            if (h == SYM_Sin || h == SYM_Cos ||
                h == SYM_Tan || h == SYM_Cot ||
                h == SYM_Sec || h == SYM_Csc ||
                h == SYM_Sinh || h == SYM_Cosh ||
                h == SYM_Tanh || h == SYM_Coth ||
                h == SYM_Sech || h == SYM_Csch ||
                h == SYM_Exp || h == SYM_Abs ||
                h == SYM_Floor || h == SYM_Ceiling ||
                h == SYM_Round || h == SYM_Sign) return true;
        }
        /* Log[positive] is real. */
        if (h == SYM_Log && n == 1 && prov_pos(ctx, a[0])) return true;
        /* Gamma / LogGamma / Factorial of a positive argument are real. */
        if (n == 1 && prov_pos(ctx, a[0]) &&
            (h == SYM_Gamma || h == SYM_LogGamma || h == SYM_Factorial)) return true;
        /* Pochhammer[a, b] is real for real a, b. */
        if (h == SYM_Pochhammer && n == 2 &&
            prov_re(ctx, a[0]) && prov_re(ctx, a[1])) return true;
        /* ArcTan[real] is real, ArcSinh[real] real. */
        if (n == 1 && prov_re(ctx, a[0])) {
            if (h == SYM_ArcTan || h == SYM_ArcSinh ||
                h == SYM_ArcCot) return true;
        }
    }
    return false;
}

/* ----------------------------------------------------------------------- */
/* Sign saturation: transitivity over inequality chains                    */
/* ----------------------------------------------------------------------- */

/* Split a 2-arg inequality fact into hi R lo (hi > lo or hi >= lo). Returns
 * false for any other fact, and for a fact with a numeric side (those are
 * already sign facts that the fact_implies_* matchers read directly). */
static bool sat_split(const Expr* f, const Expr** hi, const Expr** lo,
                      bool* strict) {
    if (!f || f->type != EXPR_FUNCTION || f->data.function.arg_count != 2 ||
        !f->data.function.head || f->data.function.head->type != EXPR_SYMBOL)
        return false;
    const char* h = f->data.function.head->data.symbol.name;
    const Expr* a = f->data.function.args[0];
    const Expr* b = f->data.function.args[1];
    if (h == SYM_Greater || h == SYM_GreaterEqual) { *hi = a; *lo = b; }
    else if (h == SYM_Less || h == SYM_LessEqual) { *hi = b; *lo = a; }
    else return false;
    *strict = (h == SYM_Greater || h == SYM_Less);
    return numeric_sign(*hi) == 2 && numeric_sign(*lo) == 2;
}

/* Push the sign fact `x OP 0`. */
static void sat_push_sign(AssumeCtx* ctx, const Expr* x, const char* op) {
    Expr* fact = expr_new_function(expr_new_symbol(op),
        (Expr*[]){ expr_copy((Expr*)x), expr_new_integer(0) }, 2);
    ctx_push(ctx, fact);
    expr_free(fact);
}

/* Close the fact set under sign transitivity. For a fact hi > lo (or
 * hi >= lo) between two non-numeric terms:
 *   lo > 0, or lo >= 0 with a strict relation   =>  hi > 0
 *   lo >= 0                                     =>  hi >= 0
 *   hi < 0, or hi <= 0 with a strict relation   =>  lo < 0
 *   hi <= 0                                     =>  lo <= 0
 * Each derived fact is pushed as a plain `x > 0` / `x >= 0` / `x < 0` /
 * `x <= 0`, which is exactly the shape every sign query already matches, so
 * `a > b && b > 0` (or the chain a > b > 0) proves a > 0 without a Reduce
 * call per query. Runs once, when the context is built: rounds repeat until
 * nothing new is derived (a chain of n links needs n rounds), each round is
 * linear in the inequality facts, and the work is capped by SAT_MAX_INEQ. */
#define SAT_MAX_INEQ 64
static void ctx_saturate_signs(AssumeCtx* ctx) {
    if (!ctx || ctx->inconsistent) return;
    size_t n_ineq = 0;
    for (size_t i = 0; i < ctx->count; i++) {
        const Expr *hi, *lo; bool st;
        if (sat_split(ctx->facts[i], &hi, &lo, &st)) n_ineq++;
    }
    if (n_ineq == 0 || n_ineq > SAT_MAX_INEQ) return;
    size_t base = ctx->count;           /* derived facts are never chain links */
    for (size_t round = 0; round <= n_ineq; round++) {
        bool grew = false;
        for (size_t i = 0; i < base; i++) {
            const Expr *hi, *lo; bool strict;
            if (!sat_split(ctx->facts[i], &hi, &lo, &strict)) continue;
            /* Upward: the lower end's sign bounds the upper end. */
            if (!prov_pos(ctx, hi)) {
                bool lo_pos = prov_pos(ctx, lo);
                bool lo_nn  = lo_pos || prov_nn(ctx, lo);
                if (lo_pos || (strict && lo_nn)) {
                    sat_push_sign(ctx, hi, SYM_Greater); grew = true;
                } else if (lo_nn && !prov_nn(ctx, hi)) {
                    sat_push_sign(ctx, hi, SYM_GreaterEqual); grew = true;
                }
            }
            /* Downward: the upper end's sign bounds the lower end. */
            if (!prov_neg(ctx, lo)) {
                bool hi_neg = prov_neg(ctx, hi);
                bool hi_np  = hi_neg || prov_np(ctx, hi);
                if (hi_neg || (strict && hi_np)) {
                    sat_push_sign(ctx, lo, SYM_Less); grew = true;
                } else if (hi_np && !prov_np(ctx, lo)) {
                    sat_push_sign(ctx, lo, SYM_LessEqual); grew = true;
                }
            }
        }
        if (!grew) break;
    }
}

bool assume_known_positive(const AssumeCtx* ctx, const Expr* x) { return prov_pos(ctx, x); }
bool assume_known_nonneg  (const AssumeCtx* ctx, const Expr* x) { return prov_nn (ctx, x); }
bool assume_known_negative(const AssumeCtx* ctx, const Expr* x) { return prov_neg(ctx, x); }
bool assume_known_nonpos  (const AssumeCtx* ctx, const Expr* x) { return prov_np (ctx, x); }
bool assume_known_integer (const AssumeCtx* ctx, const Expr* x) { return prov_int(ctx, x); }
bool assume_known_real    (const AssumeCtx* ctx, const Expr* x) { return prov_re (ctx, x); }

/* ----------------------------------------------------------------------- */
/* Threshold comparisons                                                   */
/*                                                                         */
/* The provenance predicates above answer only "what is the sign of x?".   */
/* Ordering a parameter against a nonzero constant (a > 1, so Log[a] > 0)  */
/* or against another parameter (n > m, so x^n dominates x^m) needs a      */
/* separate query, because the v1 fact matcher compares a query            */
/* structurally against a fact's LHS: the fact `a > 1` proves              */
/* assume_known_positive(a) but NOT assume_known_positive(a - 1). These    */
/* helpers scan for an inequality directly relating `expr` to a bound,     */
/* staying sound (a decision only on a direct entailment, no transitive    */
/* chaining across facts).                                                 */
/* ----------------------------------------------------------------------- */

/* Numeric value of a literal (Integer / Real / Bigint / positive-or-negative
 * Rational). Returns false when `e` is not a plain numeric literal. */
static bool assume_num_value(const Expr* e, double* out) {
    if (!e) return false;
    if (e->type == EXPR_INTEGER) { *out = (double)e->data.integer; return true; }
    if (e->type == EXPR_REAL)    { *out = e->data.real;            return true; }
    if (e->type == EXPR_BIGINT)  { *out = numeric_mpz_to_double(e->data.bigint); return true; }
    if (head_is((Expr*)e, SYM_Rational) && e->data.function.arg_count == 2) {
        double n, d;
        if (assume_num_value(e->data.function.args[0], &n) &&
            assume_num_value(e->data.function.args[1], &d) && d != 0.0) {
            *out = n / d;
            return true;
        }
    }
    return false;
}

/* Extract a one-sided numeric bound on `expr` from a single 2-arg relation
 * fact. On success sets *bound and *lower (true => expr > / >= bound; false
 * => expr < / <= bound) and *strict, and returns true. Equal[expr, c] yields
 * a pinned value reported as both bounds via two calls at the use sites. */
static bool fact_numeric_bound(const Expr* f, const Expr* expr,
                               double* bound, bool* lower, bool* strict) {
    if (!f || f->type != EXPR_FUNCTION || f->data.function.arg_count != 2) return false;
    if (f->data.function.head->type != EXPR_SYMBOL) return false;
    const char* h = f->data.function.head->data.symbol.name;
    Expr* a = f->data.function.args[0];
    Expr* b = f->data.function.args[1];
    double cv;
    /* expr on the left. */
    if (expr_eq(a, expr) && assume_num_value(b, &cv)) {
        if (h == SYM_Greater)      { *bound = cv; *lower = true;  *strict = true;  return true; }
        if (h == SYM_GreaterEqual) { *bound = cv; *lower = true;  *strict = false; return true; }
        if (h == SYM_Less)         { *bound = cv; *lower = false; *strict = true;  return true; }
        if (h == SYM_LessEqual)    { *bound = cv; *lower = false; *strict = false; return true; }
    }
    /* expr on the right (bound on the left). */
    if (expr_eq(b, expr) && assume_num_value(a, &cv)) {
        if (h == SYM_Less)         { *bound = cv; *lower = true;  *strict = true;  return true; }
        if (h == SYM_LessEqual)    { *bound = cv; *lower = true;  *strict = false; return true; }
        if (h == SYM_Greater)      { *bound = cv; *lower = false; *strict = true;  return true; }
        if (h == SYM_GreaterEqual) { *bound = cv; *lower = false; *strict = false; return true; }
    }
    return false;
}

/* Does the fact set entail expr > k?  (k a numeric literal.) A strict lower
 * bound c with c >= k gives expr > c >= k; a nonstrict bound needs c > k. An
 * Equal[expr, c] with c > k pins it. */
bool assume_known_gt(const AssumeCtx* ctx, const Expr* expr, const Expr* k) {
    if (!ctx || ctx->inconsistent || !expr || !k) return false;
    double kv;
    if (!assume_num_value(k, &kv)) return false;
    for (size_t i = 0; i < ctx->count; i++) {
        const Expr* f = ctx->facts[i];
        double c; bool lower, strict;
        if (fact_numeric_bound(f, expr, &c, &lower, &strict) && lower) {
            if (strict ? (c >= kv) : (c > kv)) return true;
        }
        /* Equal[expr, c] with c > k. */
        if (fact_is_function(f, "Equal", 2)) {
            Expr* a = f->data.function.args[0];
            Expr* b = f->data.function.args[1];
            double cv;
            if ((expr_eq(a, expr) && assume_num_value(b, &cv)) ||
                (expr_eq(b, expr) && assume_num_value(a, &cv))) {
                if (cv > kv) return true;
            }
        }
    }
    return false;
}

/* Does the fact set entail expr < k?  Symmetric with assume_known_gt. */
bool assume_known_lt(const AssumeCtx* ctx, const Expr* expr, const Expr* k) {
    if (!ctx || ctx->inconsistent || !expr || !k) return false;
    double kv;
    if (!assume_num_value(k, &kv)) return false;
    for (size_t i = 0; i < ctx->count; i++) {
        const Expr* f = ctx->facts[i];
        double c; bool lower, strict;
        if (fact_numeric_bound(f, expr, &c, &lower, &strict) && !lower) {
            if (strict ? (c <= kv) : (c < kv)) return true;
        }
        if (fact_is_function(f, "Equal", 2)) {
            Expr* a = f->data.function.args[0];
            Expr* b = f->data.function.args[1];
            double cv;
            if ((expr_eq(a, expr) && assume_num_value(b, &cv)) ||
                (expr_eq(b, expr) && assume_num_value(a, &cv))) {
                if (cv < kv) return true;
            }
        }
    }
    return false;
}

/* Does the fact set entail A > B for two (possibly symbolic) expressions?
 * Matches a direct strict fact Greater[A, B] or Less[B, A] only. */
bool assume_known_gt_expr(const AssumeCtx* ctx, const Expr* A, const Expr* B) {
    if (!ctx || ctx->inconsistent || !A || !B) return false;
    for (size_t i = 0; i < ctx->count; i++) {
        const Expr* f = ctx->facts[i];
        if (f->type != EXPR_FUNCTION || f->data.function.arg_count != 2) continue;
        if (f->data.function.head->type != EXPR_SYMBOL) continue;
        const char* h = f->data.function.head->data.symbol.name;
        Expr* a = f->data.function.args[0];
        Expr* b = f->data.function.args[1];
        if (h == SYM_Greater && expr_eq(a, A) && expr_eq(b, B)) return true;
        if (h == SYM_Less    && expr_eq(a, B) && expr_eq(b, A)) return true;
    }
    return false;
}


/* ----------------------------------------------------------------------- */
/* Reduce/CAD-backed assumption entailment                                 */
/* ----------------------------------------------------------------------- */
/*
 * The hand-coded prov_* family cannot shift bounds (it proves x >= 0 under
 * x > 0 but not x-1 >= 0 under x > 1) nor reason about nonlinear coupling
 * (x y < 1 on a box).  This bridges Simplify's assumption path to the same
 * Reduce/CAD entailment oracle that Refine uses: assumptions A entail predicate
 * P iff `Reduce[A && !P, vars, Reals]` is unsatisfiable (literal False).
 * Budgeted by a hard variable cap (CAD is doubly-exponential) so a wide input
 * declines (-1) rather than hanging; used only on the decline branch of the
 * cheap provers.  Shared by the radical-product combine and the region-identity
 * engine.  SOUND: a `False` from Reduce is a proof, never a sample.
 */
#define AR_MAX_VARS 4

static bool ar_sym_is(const Expr* e, const char* nm) {
    return e && e->type == EXPR_SYMBOL &&
        (e->data.symbol.name == nm || strcmp(e->data.symbol.name, nm) == 0);
}
static bool ar_relational_head(const Expr* f) {
    if (!f || f->type != EXPR_FUNCTION || !f->data.function.head ||
        f->data.function.head->type != EXPR_SYMBOL) return false;
    const char* h = f->data.function.head->data.symbol.name;
    return h == SYM_Less || h == SYM_Greater ||
           h == SYM_LessEqual || h == SYM_GreaterEqual ||
           h == SYM_Equal || h == SYM_Unequal ||
           h == SYM_And || h == SYM_Or || h == SYM_Not ||
           h == SYM_Inequality;
}
static void ar_collect_vars(const Expr* e, const Expr*** v, size_t* n, size_t* cap) {
    if (!e) return;
    if (e->type == EXPR_SYMBOL) {
        if (is_real_constant_symbol(e->data.symbol.name)) return;
        for (size_t i = 0; i < *n; i++)
            if ((*v)[i]->data.symbol.name == e->data.symbol.name) return;
        if (*n == *cap) { *cap = *cap ? *cap * 2 : 8; *v = realloc(*v, *cap * sizeof(Expr*)); }
        (*v)[(*n)++] = e;
        return;
    }
    if (e->type == EXPR_FUNCTION)
        for (size_t i = 0; i < e->data.function.arg_count; i++)
            ar_collect_vars(e->data.function.args[i], v, n, cap);
}
/* Reduce[stmt, vars, Reals] == False ?  `stmt` consumed. */
static int ar_unsat(Expr* stmt) {
    if (ar_sym_is(stmt, "False")) { expr_free(stmt); return 1; }
    if (ar_sym_is(stmt, "True"))  { expr_free(stmt); return 0; }
    const Expr** v = NULL; size_t nv = 0, cap = 0;
    ar_collect_vars(stmt, &v, &nv, &cap);
    if (nv == 0 || nv > AR_MAX_VARS) { free((void*)v); expr_free(stmt); return 0; }
    Expr** vc = malloc(nv * sizeof(Expr*));
    for (size_t i = 0; i < nv; i++) vc[i] = expr_copy((Expr*)v[i]);
    free((void*)v);
    Expr* varlist = expr_new_function(expr_new_symbol(SYM_List), vc, nv);
    free(vc);
    Expr* call = expr_new_function(expr_new_symbol(SYM_Reduce),
        (Expr*[]){ stmt, varlist, expr_new_symbol(SYM_Reals) }, 3);
    Expr* out = eval_and_free(call);
    int unsat = ar_sym_is(out, "False");
    if (out) expr_free(out);
    return unsat;
}
static Expr* ar_conj(const AssumeCtx* ctx) {
    if (!ctx || ctx->count == 0) return expr_new_symbol(SYM_True);
    Expr** kept = calloc(ctx->count, sizeof(Expr*)); size_t nk = 0;
    for (size_t i = 0; i < ctx->count; i++)
        if (ar_relational_head(ctx->facts[i])) kept[nk++] = expr_copy(ctx->facts[i]);
    Expr* out = (nk == 0) ? expr_new_symbol(SYM_True)
              : (nk == 1) ? kept[0]
              : expr_new_function(expr_new_symbol(SYM_And), kept, nk);
    free(kept);
    return out;
}

/* Are the free quantities of `e` real under the assumptions?  Every
 * non-system symbol must be real (prov_re: a Reals / Integers / ... domain,
 * or a symbol the inequality assumptions themselves constrain), and so must
 * every application of a user function (f[x] may be complex for real x).
 * System constants and Protected symbols (Pi, Infinity, True, ...) are not
 * variables.  This is the precondition of any decision by Reduce over the
 * Reals: that domain reads EVERY variable as real, so with an unconstrained
 * complex `a` it "proves" a^2 >= 0 and Im[a] < 1 (Im[a] is 0 for a real a).
 * Assuming p > 0 says nothing about a. */
static bool assume_is_system_symbol(const char* name) {
    if (is_real_constant_symbol(name)) return true;
    SymbolDef* d = symtab_lookup(name);
    return d && (d->attributes & (ATTR_PROTECTED | ATTR_CONSTANT));
}

bool assume_vars_real(const AssumeCtx* ctx, const Expr* e) {
    if (!e) return true;
    if (e->type == EXPR_SYMBOL)
        return assume_is_system_symbol(e->data.symbol.name) || prov_re(ctx, e);
    if (e->type != EXPR_FUNCTION) return true;
    const Expr* h = e->data.function.head;
    if (h->type == EXPR_SYMBOL && !assume_is_system_symbol(h->data.symbol.name))
        return prov_re(ctx, e);                    /* f[x]: an opaque quantity */
    if (h->type != EXPR_SYMBOL && !assume_vars_real(ctx, h)) return false;
    for (size_t i = 0; i < e->data.function.arg_count; i++)
        if (!assume_vars_real(ctx, e->data.function.args[i])) return false;
    return true;
}

/* 1 = assumptions entail pred; 0 = entail its negation; -1 = undecided. */
int assume_reduce_entails(const AssumeCtx* ctx, const Expr* pred) {
    if (!ctx || ctx->inconsistent) return -1;
    /* Reduce runs over the Reals: only sound for real quantities. */
    if (!assume_vars_real(ctx, pred)) return -1;
    Expr* A = ar_conj(ctx);
    Expr* notP = eval_and_free(expr_new_function(expr_new_symbol(SYM_Not),
                     (Expr*[]){ expr_copy((Expr*)pred) }, 1));
    Expr* s1 = expr_new_function(expr_new_symbol(SYM_And),
                   (Expr*[]){ expr_copy(A), notP }, 2);
    if (ar_unsat(eval_and_free(s1))) { expr_free(A); return 1; }
    Expr* s2 = expr_new_function(expr_new_symbol(SYM_And),
                   (Expr*[]){ A, expr_copy((Expr*)pred) }, 2);
    if (ar_unsat(eval_and_free(s2))) return 0;   /* A consumed by s2 */
    return -1;
}

/* 1 iff the assumptions entail `e >= 0`. */
int assume_reduce_nonneg(const AssumeCtx* ctx, const Expr* e) {
    Expr* pred = expr_new_function(expr_new_symbol(SYM_GreaterEqual),
                     (Expr*[]){ expr_copy((Expr*)e), expr_new_integer(0) }, 2);
    int r = assume_reduce_entails(ctx, pred);
    expr_free(pred);
    return r == 1;
}

/* ----------------------------------------------------------------------- */
/* Deep sign oracle for the Abs / Sqrt resolution path                     */
/* ----------------------------------------------------------------------- */
/*
 * assume_sign_{nonneg,nonpos}_deep decide the sign of an ARBITRARY expression
 * g under the assumptions, by layering three strata:
 *   1. the cheap prov_nn / prov_np provers (facts, Cosh, numerics);
 *   2. a STRUCTURAL decomposition of the pole-bearing trig family -- the
 *      Reduce region oracle declines Tan/Cot/Sec/Csc, and handing it a
 *      Sin[u]/Cos[u] ratio is futile because the evaluator re-canonicalises
 *      the ratio back to Tan[u]. So we compute the sign from the single-head
 *      factors directly: sign(Sec)=sign(Cos), sign(Csc)=sign(Sin),
 *      sign(Tan)=sign(Cot)=sign(Sin)*sign(Cos);
 *   3. the Reduce/CAD bridge as the base case, which decides the pole-free
 *      heads (Sin, Cos, and sums/products of them) on a bounded interval.
 *
 * Soundness: Abs needs only nonneg OR nonpos (never strict). Where a
 * pole-bearing head is defined its reciprocal partner (Cos for Tan/Sec,
 * Sin for Cot/Csc) is nonzero, so a Reduce proof of `Cos >= 0` on the region
 * gives `Cos > 0` on the sub-domain where the head exists; at a pole both
 * Abs[g] and +/-g are undefined, so the identity is never violated. An
 * undecided sub-query makes the whole decomposition decline (over-restricting
 * is always safe).
 */

/* Depth guard. The bridge builds Reduce[...] queries and Reduce may call
 * Simplify on its branches; those nested calls are 1-argument (ctx == NULL,
 * so the deep helpers are inert), but we bound the nesting explicitly as a
 * safeguard. The secant decomposition adds at most one structural level
 * (H[u] -> Sin[u]/Cos[u]), so a limit of 3 never clips a legitimate query. */
static int g_sign_bridge_depth = 0;
/* Registered with tc_register_unwind_counter (simp.c): a Reduce query unwound by
 * a TimeConstrained must not leave the bridge closed for the rest of the session. */
int* simp_sign_bridge_depth_counter(void) { return &g_sign_bridge_depth; }

/* True iff `name` appears in some inequality fact -- i.e. the variable is
 * actually constrained, so the bounded-region Reduce oracle has a chance.
 * Avoids firing CAD on an unconstrained symbol where it would only decline. */
static bool sym_in_some_inequality(const AssumeCtx* ctx, const char* name) {
    for (size_t i = 0; i < ctx->count; i++)
        if (fact_is_inequality(ctx->facts[i]) &&
            expr_mentions_symbol(ctx->facts[i], name)) return true;
    return false;
}

/* Every free (non-constant) symbol of e is mentioned in an inequality fact. */
static bool sign_bridge_vars_bounded(const AssumeCtx* ctx, const Expr* e) {
    if (!e) return true;
    if (e->type == EXPR_SYMBOL) {
        if (is_real_constant_symbol(e->data.symbol.name)) return true;
        return sym_in_some_inequality(ctx, e->data.symbol.name);
    }
    if (e->type == EXPR_FUNCTION) {
        for (size_t i = 0; i < e->data.function.arg_count; i++)
            if (!sign_bridge_vars_bounded(ctx, e->data.function.args[i])) return false;
    }
    return true;
}

static bool sign_deep(const AssumeCtx* ctx, const Expr* g, bool want_nonneg) {
    if (!g || !ctx || ctx->count == 0 || ctx->inconsistent) return false;

    /* Stratum 1: cheap structural provers. */
    if (want_nonneg) { if (prov_nn(ctx, g)) return true; }
    else             { if (prov_np(ctx, g)) return true; }

    if (g_sign_bridge_depth >= 3) return false;
    g_sign_bridge_depth++;
    bool result = false;

    /* Stratum 2: pole-bearing trig decomposition into single-head factors. */
    if (g->type == EXPR_FUNCTION && g->data.function.head &&
        g->data.function.head->type == EXPR_SYMBOL &&
        g->data.function.arg_count == 1) {
        const char* h = g->data.function.head->data.symbol.name;
        if (h == SYM_Sec || h == SYM_Csc || h == SYM_Tan || h == SYM_Cot) {
            const Expr* u = g->data.function.args[0];
            Expr* su = expr_new_function(expr_new_symbol(SYM_Sin),
                           (Expr*[]){ expr_copy((Expr*)u) }, 1);
            Expr* cu = expr_new_function(expr_new_symbol(SYM_Cos),
                           (Expr*[]){ expr_copy((Expr*)u) }, 1);
            if (h == SYM_Sec) {
                result = sign_deep(ctx, cu, want_nonneg);
            } else if (h == SYM_Csc) {
                result = sign_deep(ctx, su, want_nonneg);
            } else {  /* Tan or Cot: sign = sign(Sin) * sign(Cos) */
                bool sn = sign_deep(ctx, su, true),  sp = sign_deep(ctx, su, false);
                bool cn = sign_deep(ctx, cu, true),  cp = sign_deep(ctx, cu, false);
                result = want_nonneg ? ((sn && cn) || (sp && cp))
                                     : ((sn && cp) || (sp && cn));
            }
            expr_free(su); expr_free(cu);
            g_sign_bridge_depth--;
            return result;
        }
    }

    /* Stratum 3: Reduce/CAD bridge, only when the variables are bounded.
     * We prove g >= 0 by showing `A && g < 0` is unsatisfiable (and g <= 0 via
     * `A && g > 0`). The DIRECT strict inequality is essential: the trig-region
     * oracle only recognizes a bare `Sin[x] < 0`-shaped atom, and the negated
     * form `Not[g >= 0]` (which assume_reduce_entails would build) does not
     * canonicalize to `g < 0` here, so it falls through to a general Reduce
     * path that returns a spurious `False` on a half-bounded or sign-changing
     * region -- an unsound answer. A bounded region decides correctly; an
     * unbounded one makes the oracle return unevaluated (never False), so the
     * unsat test declines safely. */
    if (sign_bridge_vars_bounded(ctx, g)) {
        Expr* A = ar_conj(ctx);
        Expr* rel = expr_new_function(
            expr_new_symbol(want_nonneg ? "Less" : "Greater"),
            (Expr*[]){ expr_copy((Expr*)g), expr_new_integer(0) }, 2);
        Expr* stmt = expr_new_function(expr_new_symbol(SYM_And),
                         (Expr*[]){ A, rel }, 2);
        result = (ar_unsat(stmt) == 1);  /* ar_unsat consumes stmt */
    }
    g_sign_bridge_depth--;
    return result;
}

bool assume_sign_nonneg_deep(const AssumeCtx* ctx, const Expr* g) {
    return sign_deep(ctx, g, true);
}
bool assume_sign_nonpos_deep(const AssumeCtx* ctx, const Expr* g) {
    return sign_deep(ctx, g, false);
}
