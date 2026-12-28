/*
 * simp_sf_gamma_cond.c -- the conditional relation table of the Gamma family.
 *
 * Each row is an EVALUATION of a Gamma-family call that is valid only on part
 * of the parameter space: the right-hand side is never larger than the left,
 * so a row fires whenever its condition is PROVED from the assumptions (an
 * undecided condition leaves the call alone).  The table is consulted by the
 * bottom-up structural walker of simp_assume_rewrite.c, so it reaches every
 * subterm of every Simplify / FullSimplify / Refine call with assumptions.
 *
 * The equivalences whose best direction depends on context (recurrences,
 * reflection, regularized <-> unregularized, ...) are NOT here: they live in
 * the score-gated special-function engine (simp_sf_gamma.c).
 *
 *   row  relation                                          condition
 *   C1   Gamma[a, 0]               -> Gamma[a]              Re a > 0
 *   C2   GammaRegularized[a, 0]    -> 1                     Re a > 0
 *   C3   GammaRegularized[a, 0, z] -> 1 - GammaRegularized[a, z]   Re a > 0
 *   C4   BetaRegularized[0, a, b]  -> 0                     Re a > 0
 *   C5   BetaRegularized[1, a, b]  -> 1                     Re b > 0
 *   C6   Log[Gamma[x]]             -> LogGamma[x]           x > 0
 *   C7   InverseGammaRegularized[a, GammaRegularized[a, z]] -> z    a > 0, z > 0
 *   C8   InverseBetaRegularized[BetaRegularized[z, a, b], a, b] -> z
 *                                                          0 < z < 1, a, b > 0
 *   C9   GammaRegularized[a, InverseGammaRegularized[a, s]] -> s    (none)
 *        BetaRegularized[InverseBetaRegularized[s, a, b], a, b] -> s (none)
 *   C10  Conjugate[f[args]]        -> f[Conjugate[args]]   every symbol real
 *   C11  Abs[f[w]]^2 -> f[w] f[Conjugate[w]], kept only when the special-
 *        function engine collapses the product      every symbol real
 *        (f: Gamma, Factorial, BarnesG, Pochhammer, Beta, Binomial,
 *         PolyGamma[k, .] with a literal k >= 0)
 *
 * Derivations (docs/design/simp_special_functions.md, section 3.5):
 *   C1  Gamma(a, z) = Int_z^Inf t^(a-1) e^-t dt; at z = 0 this is Euler's
 *       integral for Gamma(a), which converges iff Re a > 0.  (For Re a <= 0
 *       Gamma[a, 0] is infinite or undefined, so the row must not fire.)
 *   C2  Q(a, 0) = Gamma(a, 0)/Gamma(a) = 1 by C1.
 *   C3  Q(a, z0, z1) = Q(a, z0) - Q(a, z1), and Q(a, 0) = 1 by C2.
 *   C4  I_z(a, b) = z^a/(a B(a,b)) 2F1(a, 1-b; a+1; z) -> 0 as z -> 0 iff
 *       Re a > 0.
 *   C5  I_z(a, b) = 1 - I_{1-z}(b, a), and I_0(b, a) = 0 iff Re b > 0 (C4).
 *   C6  Gamma(x) > 0 for real x > 0, and LogGamma is real there and equals
 *       log Gamma(x).  (Off the positive axis LogGamma differs from
 *       Log[Gamma] by a multiple of 2 Pi I, so x > 0 is required.)
 *   C7  For a > 0, z -> Q(a, z) is a strictly decreasing bijection of
 *       (0, Inf) onto (0, 1), so its inverse undoes it there.
 *   C8  For a, b > 0, z -> I_z(a, b) is a strictly increasing bijection of
 *       (0, 1) onto (0, 1).
 *   C9  The inverse functions are defined as right inverses: forward of
 *       inverse is the identity wherever the inverse is defined.
 *   C10 Each f is meromorphic and real on the real axis, so f(conj z) =
 *       conj f(z) off its poles by the Schwarz reflection principle.
 *       LogGamma and the incomplete Gamma are excluded: their branch cuts
 *       lie on the real axis, where the reflection fails.
 *   C11 |f(w)|^2 = f(w) conj f(w) = f(w) f(conj w) by C10.
 */

#include <stdlib.h>
#include <string.h>
#include "expr.h"
#include "eval.h"
#include "sym_names.h"
#include "simp.h"
#include "simp_internal.h"
#include "simp_sf_engine.h"

/* ---- conditions ------------------------------------------------------------ */

/* Is x provably > 0?  The cheap structural prover first, then the Reduce/CAD
 * bridge (which shifts bounds: 3 + 2 a > 0 from a > -1). */
bool gamma_cond_pos(const AssumeCtx* ctx, const Expr* x) {
    if (prov_pos(ctx, x)) return true;
    if (!ctx || ctx->count == 0) return false;
    Expr* p = expr_new_function(expr_new_symbol(SYM_Greater),
                  (Expr*[]){ expr_copy((Expr*)x), expr_new_integer(0) }, 2);
    int r = assume_reduce_entails(ctx, p);
    expr_free(p);
    return r == 1;
}

/* Is x - s a provably nonnegative real number (a numeric constant)? */
static bool gc_offset_nonneg(const Expr* x, const Expr* s) {
    Expr* d = sf_mk1("Expand", sf_minus(sf_cp(x), sf_cp(s)));
    bool lit = d->type == EXPR_INTEGER || d->type == EXPR_REAL ||
               sf_is_call(d, SYM_Rational, 2);
    bool ok = lit && numeric_sign(d) >= 0;
    expr_free(d);
    return ok;
}

/* Is Re x provably > 0?  x > 0 suffices; otherwise look for a fact
 * Re[s] > c (c >= 0) or Re[s] >= c (c > 0) with x - s a nonnegative
 * constant. */
static bool gc_re_pos(const AssumeCtx* ctx, const Expr* x) {
    if (gamma_cond_pos(ctx, x)) return true;
    if (!ctx) return false;
    for (size_t i = 0; i < ctx->count; i++) {
        const Expr* f = ctx->facts[i];
        if (f->type != EXPR_FUNCTION || f->data.function.arg_count != 2) continue;
        const Expr* h = f->data.function.head;
        if (h->type != EXPR_SYMBOL) continue;
        const char* hn = h->data.symbol.name;
        const Expr* lhs = f->data.function.args[0];
        const Expr* rhs = f->data.function.args[1];
        bool strict;
        if (hn == SYM_Greater) strict = true;
        else if (hn == SYM_GreaterEqual) strict = false;
        else continue;
        if (!sf_is_call(lhs, SYM_Re, 1)) continue;
        int sg = numeric_sign(rhs);
        if (!(sg == 1 || (sg == 0 && strict &&
                          rhs->type == EXPR_INTEGER && rhs->data.integer == 0)))
            continue;
        if (gc_offset_nonneg(x, lhs->data.function.args[0])) return true;
    }
    return false;
}

/* ---- the table ------------------------------------------------------------- */

static bool is_int_lit(const Expr* e, int64_t v) {
    return e->type == EXPR_INTEGER && e->data.integer == v;
}

typedef Expr* (*GcRow)(const Expr* const* a, size_t n, const AssumeCtx* ctx);

/* C1 */
static Expr* row_gamma_inc0(const Expr* const* a, size_t n, const AssumeCtx* ctx) {
    if (n != 2 || !is_int_lit(a[1], 0) || !gc_re_pos(ctx, a[0])) return NULL;
    return sf_mk1(SYM_Gamma, sf_cp(a[0]));
}

/* C2, C3, C9 (GammaRegularized) */
static Expr* row_gamma_reg(const Expr* const* a, size_t n, const AssumeCtx* ctx) {
    if (n == 2 && is_int_lit(a[1], 0) && gc_re_pos(ctx, a[0])) return sf_int(1);
    if (n == 3 && is_int_lit(a[1], 0) && gc_re_pos(ctx, a[0]))
        return sf_minus(sf_int(1), sf_mk2(SYM_GammaRegularized, sf_cp(a[0]), sf_cp(a[2])));
    if (n == 2 && sf_is_call(a[1], SYM_InverseGammaRegularized, 2) &&
        expr_eq(a[1]->data.function.args[0], a[0]))
        return sf_cp(a[1]->data.function.args[1]);
    return NULL;
}

/* C4, C5, C9 (BetaRegularized) */
static Expr* row_beta_reg(const Expr* const* a, size_t n, const AssumeCtx* ctx) {
    if (n != 3) return NULL;
    if (is_int_lit(a[0], 0) && gc_re_pos(ctx, a[1])) return sf_int(0);
    if (is_int_lit(a[0], 1) && gc_re_pos(ctx, a[2])) return sf_int(1);
    if (sf_is_call(a[0], SYM_InverseBetaRegularized, 3) &&
        expr_eq(a[0]->data.function.args[1], a[1]) &&
        expr_eq(a[0]->data.function.args[2], a[2]))
        return sf_cp(a[0]->data.function.args[0]);
    return NULL;
}

/* C6 */
static Expr* row_log(const Expr* const* a, size_t n, const AssumeCtx* ctx) {
    if (n != 1 || !sf_is_call(a[0], SYM_Gamma, 1)) return NULL;
    const Expr* x = a[0]->data.function.args[0];
    if (!gamma_cond_pos(ctx, x)) return NULL;
    return sf_mk1(SYM_LogGamma, sf_cp(x));
}

/* C7 */
static Expr* row_inv_gamma_reg(const Expr* const* a, size_t n, const AssumeCtx* ctx) {
    if (n != 2 || !sf_is_call(a[1], SYM_GammaRegularized, 2)) return NULL;
    const Expr* g = a[1];
    if (!expr_eq(g->data.function.args[0], a[0])) return NULL;
    const Expr* z = g->data.function.args[1];
    if (!gamma_cond_pos(ctx, a[0]) || !gamma_cond_pos(ctx, z)) return NULL;
    return sf_cp(z);
}

/* C8 */
static Expr* row_inv_beta_reg(const Expr* const* a, size_t n, const AssumeCtx* ctx) {
    if (n != 3 || !sf_is_call(a[0], SYM_BetaRegularized, 3)) return NULL;
    const Expr* g = a[0];
    if (!expr_eq(g->data.function.args[1], a[1]) ||
        !expr_eq(g->data.function.args[2], a[2])) return NULL;
    const Expr* z = g->data.function.args[0];
    if (!gamma_cond_pos(ctx, a[1]) || !gamma_cond_pos(ctx, a[2]) || !gamma_cond_pos(ctx, z)) return NULL;
    Expr* omz = sf_minus(sf_int(1), sf_cp(z));
    bool lt1 = gamma_cond_pos(ctx, omz);
    expr_free(omz);
    return lt1 ? sf_cp(z) : NULL;
}

/* ---- mirror symmetry (C10, C11) ------------------------------------------- */

/* Collect the distinct free symbols of e (named real constants excluded). */
static void gc_syms(const Expr* e, const Expr*** out, size_t* n, size_t* cap) {
    if (e->type == EXPR_SYMBOL) {
        if (is_real_constant_symbol(e->data.symbol.name)) return;
        for (size_t i = 0; i < *n; i++)
            if ((*out)[i]->data.symbol.name == e->data.symbol.name) return;
        if (*n == *cap) { *cap = *cap ? *cap * 2 : 8; *out = realloc(*out, *cap * sizeof(Expr*)); }
        (*out)[(*n)++] = e;
        return;
    }
    if (e->type == EXPR_FUNCTION)
        for (size_t i = 0; i < e->data.function.arg_count; i++)
            gc_syms(e->data.function.args[i], out, n, cap);
}

/* Is every free symbol of every argument of `call` provably real? */
static bool gc_args_real(const Expr* call, const AssumeCtx* ctx) {
    const Expr** syms = NULL; size_t n = 0, cap = 0;
    for (size_t i = 0; i < call->data.function.arg_count; i++)
        gc_syms(call->data.function.args[i], &syms, &n, &cap);
    bool ok = n > 0;
    for (size_t i = 0; i < n && ok; i++) ok = prov_re(ctx, syms[i]);
    free(syms);
    return ok;
}

/* A meromorphic Gamma-family head that is real on the real axis, so that
 * f(conj z) = conj f(z) (Schwarz reflection) off its poles.  LogGamma and the
 * incomplete Gamma are excluded: their branch cut lies on the real axis. */
static bool gc_mirror_head(const Expr* e) {
    if (e->type != EXPR_FUNCTION || e->data.function.head->type != EXPR_SYMBOL) return false;
    const char* h = e->data.function.head->data.symbol.name;
    size_t n = e->data.function.arg_count;
    if ((h == SYM_Gamma || h == SYM_Factorial || h == SYM_BarnesG) && n == 1) return true;
    if ((h == SYM_Pochhammer || h == SYM_Beta || h == SYM_Binomial) && n == 2) return true;
    if (h == SYM_PolyGamma && n == 2) {
        const Expr* k = e->data.function.args[0];
        return k->type == EXPR_INTEGER && k->data.integer >= 0;
    }
    return false;
}

/* call with every argument conjugated (real symbols: ComplexExpand). */
static Expr* gc_mirror(const Expr* call) {
    size_t n = call->data.function.arg_count;
    Expr** a = malloc(sizeof(Expr*) * n);
    for (size_t i = 0; i < n; i++)
        a[i] = sf_mk1(SYM_ComplexExpand, sf_mk1(SYM_Conjugate, sf_cp(call->data.function.args[i])));
    Expr* r = eval_and_free(expr_new_function(sf_cp(call->data.function.head), a, n));
    free(a);
    return r;
}

/* C10  Conjugate[f[args]] -> f[Conjugate[args]]  (args over real symbols) */
static Expr* row_conjugate(const Expr* const* a, size_t n, const AssumeCtx* ctx) {
    if (n != 1 || !gc_mirror_head(a[0]) || !gc_args_real(a[0], ctx)) return NULL;
    return gc_mirror(a[0]);
}

/* C11  Abs[f[w]]^(2k) -> (f[w] f[conj w])^k, kept only when the special-
 * function engine then collapses the product below the input's score:
 * Abs[Gamma[I y]]^2 -> Gamma[I y] Gamma[-I y] -> Pi Csch[Pi y]/y. */
static Expr* row_abs_square(const Expr* const* a, size_t n, const AssumeCtx* ctx) {
    if (n != 2 || !sf_is_call(a[0], SYM_Abs, 1) || a[1]->type != EXPR_INTEGER ||
        a[1]->data.integer < 2 || a[1]->data.integer % 2 != 0) return NULL;
    const Expr* f = a[0]->data.function.args[0];
    if (!gc_mirror_head(f) || !gc_args_real(f, ctx)) return NULL;
    Expr* prod = sf_pow(sf_times(sf_cp(f), gc_mirror(f)), sf_int(a[1]->data.integer / 2));
    Expr* best = simp_special_functions(prod, ctx, NULL);
    if (!best) { expr_free(prod); return NULL; }
    expr_free(prod);
    /* The engine's own acceptance rule (sf_improves): strictly simpler, or
     * every kernel eliminated within twice the score (Pi Csch[Pi y]/y has no
     * Gamma left and scores 9 against the input's 7). */
    Expr* orig = sf_pow(sf_cp(a[0]), sf_cp(a[1]));
    size_t sb = score_with_func(best, NULL), so = score_with_func(orig, NULL);
    const char* kernel = f->data.function.head->data.symbol.name;
    bool keep = !sf_contains_head(best, SYM_Abs) &&
                (sb < so || (!sf_contains_head(best, kernel) && sb <= 2 * so + 4));
    expr_free(orig);
    if (!keep) { expr_free(best); return NULL; }
    return best;
}

typedef struct { const char** head; GcRow row; } GcEntry;

static const GcEntry GC_TABLE[] = {
    { &SYM_Gamma,                   row_gamma_inc0    },
    { &SYM_GammaRegularized,        row_gamma_reg     },
    { &SYM_BetaRegularized,         row_beta_reg      },
    { &SYM_Log,                     row_log           },
    { &SYM_InverseGammaRegularized, row_inv_gamma_reg },
    { &SYM_InverseBetaRegularized,  row_inv_beta_reg  },
    { &SYM_Conjugate,               row_conjugate     },
};

/* Is `node` a call some row of the table could rewrite?  (Head match only,
 * Log narrowed to Log[Gamma[_]] so ordinary logarithms stay cheap.)  Lets
 * Simplify's final assumption pass know that a bare input such as
 * GammaRegularized[a, 0] has a structural rewrite the search may drop. */
bool gamma_cond_relevant(const Expr* node) {
    if (!node || node->type != EXPR_FUNCTION ||
        node->data.function.head->type != EXPR_SYMBOL) return false;
    const char* h = node->data.function.head->data.symbol.name;
    if (h == SYM_Log)
        return node->data.function.arg_count == 1 &&
               sf_is_call(node->data.function.args[0], SYM_Gamma, 1);
    if (h == SYM_Power)
        return node->data.function.arg_count == 2 &&
               sf_is_call(node->data.function.args[0], SYM_Abs, 1) &&
               gc_mirror_head(node->data.function.args[0]->data.function.args[0]);
    if (h == SYM_Conjugate)
        return node->data.function.arg_count == 1 &&
               gc_mirror_head(node->data.function.args[0]);
    for (size_t i = 0; i < sizeof(GC_TABLE) / sizeof(GC_TABLE[0]); i++)
        if (*GC_TABLE[i].head == h) return true;
    return false;
}

/* The rows that must see a node BEFORE its children are rewritten: the
 * walker's complex-part rewrite would otherwise expand the inner
 * Abs[Gamma[I y]] into Sqrt[Re[..]^2 + Im[..]^2] first.  Only C11. */
Expr* gamma_cond_rewrite_pre(const Expr* node, const AssumeCtx* ctx) {
    if (!sf_is_call(node, SYM_Power, 2)) return NULL;
    return row_abs_square((const Expr* const*)node->data.function.args, 2, ctx);
}

Expr* gamma_cond_rewrite(const Expr* node, const AssumeCtx* ctx) {
    if (!node || node->type != EXPR_FUNCTION ||
        node->data.function.head->type != EXPR_SYMBOL) return NULL;
    const char* h = node->data.function.head->data.symbol.name;
    for (size_t i = 0; i < sizeof(GC_TABLE) / sizeof(GC_TABLE[0]); i++) {
        if (*GC_TABLE[i].head != h) continue;
        return GC_TABLE[i].row((const Expr* const*)node->data.function.args,
                               node->data.function.arg_count, ctx);
    }
    return NULL;
}
