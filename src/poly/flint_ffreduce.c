/*
 * flint_ffreduce.c
 * ----------------
 * FLINT`FiniteFieldReduce[e, Modulus -> p]  and
 * FLINT`FiniteFieldReduce[e, Modulus -> p, Extension -> {t, mu}]:
 * the canonical form of a polynomial expression over GF(p), or over
 * GF(p^f) = GF(p)[t]/(mu).
 *
 * WHY.  The Trager integration package (src/internal/trager/Field.m) reduces
 * every scalar of its divisor-class arithmetic modulo p (kc, gfModQ), and over
 * a residue field GF(p^f) also modulo mu(t).  Written in the package language
 * that is a ReplaceAll over the rationals, an Expand, a PolynomialRemainder
 * over Q and a PolynomialMod -- about 270 us per call over GF(p^f), 100 us
 * over GF(p), and tens of thousands of calls per torsion order (a profile of
 * the Jacobian arithmetic at GF(7^2) put 12 of its 20 s in kc).  Here the same
 * reduction is one pass into an fmpq_mpoly, coefficients reduced into an
 * nmod_mpoly, and (with mu) one division by the monic univariate mu(t) under
 * the lexicographic order with t the most significant variable, whose
 * remainder has t-degree < deg mu.
 *
 * CONTRACT.  The result equals the package's reference
 *     PolynomialMod[Expand[e /. r_Rational :> Mod[...]], p]      (no mu)
 *     PolynomialMod[PolynomialRemainder[that, mu, t], p]          (with mu)
 * as an expression: an expanded polynomial with integer coefficients in
 * [0, p) and, with mu, t-degree < deg mu.  Every other symbol is a variable.
 * Out of scope -- e not a polynomial over Q in symbols (a radical, I, a Root,
 * a real, a negative power), a denominator divisible by p, p not a word-size
 * prime, mu not a polynomial in t alone of degree >= 1 with leading
 * coefficient prime to p -- leaves the call unevaluated, so the caller's
 * reference route runs.  mu need not be irreducible: the remainder is defined
 * for any mu with an invertible leading coefficient.
 */
#include "flint_polymat.h"

#include <stdlib.h>
#include <string.h>

#include "expr.h"
#include "eval.h"
#include "symtab.h"
#include "attr.h"
#include "sym_names.h"

#ifdef USE_FLINT

#include <flint/flint.h>
#include <flint/fmpz.h>
#include <flint/fmpq.h>
#include <flint/fmpq_mpoly.h>
#include <flint/nmod_mpoly.h>
#include <flint/ulong_extras.h>

#include "flint_bridge_internal.h"

static int ffr_is_head(const Expr* e, const char* name) {
    return e && e->type == EXPR_FUNCTION && e->data.function.head &&
           e->data.function.head->type == EXPR_SYMBOL &&
           e->data.function.head->data.symbol.name == name;
}

/* fmpq_mpoly over Q -> nmod_mpoly over GF(p), same exponent vectors.
 * 0 when a denominator vanishes modulo p. */
static int ffr_to_nmod(nmod_mpoly_t out, const fmpq_mpoly_t A, const fmpq_mpoly_ctx_struct* qctx,
                       const nmod_mpoly_ctx_t nctx, slong nv, ulong p) {
    slong len = fmpq_mpoly_length(A, qctx);
    ulong* exps = flint_malloc(sizeof(ulong) * (size_t)(nv > 0 ? nv : 1));
    fmpq_t c; fmpq_init(c);
    int ok = 1;
    nmod_mpoly_zero(out, nctx);
    for (slong i = 0; i < len; i++) {
        fmpq_mpoly_get_term_coeff_fmpq(c, A, i, qctx);
        ulong d = fmpz_fdiv_ui(fmpq_denref(c), p);
        if (d == 0) { ok = 0; break; }
        ulong a = fmpz_fdiv_ui(fmpq_numref(c), p);
        if (a == 0) continue;
        if (d != 1) a = n_mulmod2(a, n_invmod(d, p), p);
        fmpq_mpoly_get_term_exp_ui(exps, A, i, qctx);
        nmod_mpoly_push_term_ui_ui(out, a, exps, nctx);
    }
    if (ok) {
        nmod_mpoly_sort_terms(out, nctx);
        nmod_mpoly_combine_like_terms(out, nctx);
    }
    fmpq_clear(c);
    flint_free(exps);
    return ok;
}

/* ------------------------------------------------------------------ */
/*  Direct reduction: Expr -> nmod_mpoly without the detour over Q      */
/* ------------------------------------------------------------------ */

/* The route above expands e over Q first (fb_to_mpoly) and reduces the
 * coefficients afterwards.  For the package's typical argument -- a product
 * of powers of polynomials, Ep^d f(N Y/Ep) G^q in factorIdeal, (h)^k in the
 * Hensel lifts, written unexpanded -- the expansion over Q is the whole cost:
 * coefficients of hundreds of digits and every power of t up to k deg mu
 * kept until the end (16 ms a call on the 3-torsion integrand of
 * docs/notes/TRAGER_PLAN.md, "Fast ideal and divisor arithmetic").
 *
 * Here every leaf is mapped into GF(p) at once (Z_(p) -> GF(p) is a ring
 * homomorphism, so reducing before or after the ring operations gives the
 * same image) and, with mu, every product and power is reduced modulo the
 * monic mu(t) on the way (reduction modulo the ideal (mu) is a homomorphism
 * onto GF(p)[t]/(mu) x ..., and the remainder by a monic univariate mu under
 * lex with t most significant is the unique normal form of t-degree
 * < deg mu).  The result is therefore the reference result identically.
 *
 * A leaf whose denominator is divisible by p is no element of Z_(p): the
 * direct route returns 0 with *pden set, and the caller takes the former
 * route (which may still succeed when the denominators cancel over Q). */

typedef struct {
    const nmod_mpoly_ctx_struct* ctx;
    const VarSet* vs;
    ulong p;
    const nmod_mpoly_struct* mu;   /* monic in variable 0, or NULL */
    slong mudeg;
    int pden;                      /* a leaf denominator divisible by p */
} FfrDirect;

static int ffr_var_index(const VarSet* vs, const char* name) {
    for (size_t i = 0; i < vs->count; i++)
        if (strcmp(vs->names[i], name) == 0) return (int)i;
    return -1;
}

/* A rational-like leaf -> GF(p).  0 when not a leaf, or a denominator
 * divisible by p (D->pden set). */
static int ffr_leaf(const Expr* e, ulong* out, FfrDirect* D) {
    ulong p = D->p;
    if (e->type == EXPR_INTEGER) {
        int64_t a = e->data.integer % (int64_t)p;
        if (a < 0) a += (int64_t)p;
        *out = (ulong)a;
        return 1;
    }
    if (e->type == EXPR_BIGINT || ffr_is_head(e, SYM_Rational)) {
        fmpq_t q; fmpq_init(q);
        int ok = fb_expr_to_fmpq(e, q);
        if (ok) {
            ulong d = fmpz_fdiv_ui(fmpq_denref(q), p);
            if (d == 0) { D->pden = 1; ok = 0; }
            else {
                ulong a = fmpz_fdiv_ui(fmpq_numref(q), p);
                *out = (d == 1) ? a : n_mulmod2(a, n_invmod(d, p), p);
            }
        }
        fmpq_clear(q);
        return ok;
    }
    return 0;
}

/* A monomial c x1^k1 ... (number, variable, variable^k, Times of those)
 * into (c, exps).  0 when e is anything else (or a p-divisible leaf). */
static int ffr_monomial(const Expr* e, ulong* c, ulong* exps, FfrDirect* D) {
    ulong a;
    if (ffr_leaf(e, &a, D)) { *c = n_mulmod2(*c, a, D->p); return 1; }
    if (D->pden) return 0;
    if (e->type == EXPR_SYMBOL) {
        int idx = ffr_var_index(D->vs, e->data.symbol.name);
        if (idx < 0) return 0;
        exps[idx] += 1;
        return 1;
    }
    if (ffr_is_head(e, SYM_Power) && e->data.function.arg_count == 2) {
        const Expr* b = e->data.function.args[0];
        const Expr* k = e->data.function.args[1];
        if (b->type != EXPR_SYMBOL || k->type != EXPR_INTEGER || k->data.integer < 0) return 0;
        int idx = ffr_var_index(D->vs, b->data.symbol.name);
        if (idx < 0) return 0;
        exps[idx] += (ulong)k->data.integer;
        return 1;
    }
    if (ffr_is_head(e, SYM_Times)) {
        for (size_t i = 0; i < e->data.function.arg_count; i++)
            if (!ffr_monomial(e->data.function.args[i], c, exps, D)) return 0;
        return 1;
    }
    return 0;
}

/* out = out mod mu (when there is a mu and the t-degree reaches it). */
static void ffr_reduce_mu(nmod_mpoly_t out, FfrDirect* D) {
    if (!D->mu || nmod_mpoly_degree_si(out, 0, D->ctx) < D->mudeg) return;
    nmod_mpoly_t Q, R;
    nmod_mpoly_init(Q, D->ctx); nmod_mpoly_init(R, D->ctx);
    nmod_mpoly_divrem(Q, R, out, D->mu, D->ctx);
    nmod_mpoly_swap(out, R, D->ctx);
    nmod_mpoly_clear(Q, D->ctx); nmod_mpoly_clear(R, D->ctx);
}

static int ffr_direct(const Expr* e, nmod_mpoly_t out, FfrDirect* D) {
    const nmod_mpoly_ctx_struct* ctx = D->ctx;
    ulong a;
    if (ffr_leaf(e, &a, D)) { nmod_mpoly_set_ui(out, a, ctx); return 1; }
    if (D->pden) return 0;
    if (e->type == EXPR_SYMBOL) {
        int idx = ffr_var_index(D->vs, e->data.symbol.name);
        if (idx < 0) return 0;
        nmod_mpoly_gen(out, idx, ctx);
        ffr_reduce_mu(out, D);
        return 1;
    }
    if (e->type != EXPR_FUNCTION) return 0;
    size_t n = e->data.function.arg_count;
    if (ffr_is_head(e, SYM_Plus)) {
        /* monomial summands pushed unsorted and combined once (an expanded
         * sum of many terms stays linear); the others added */
        slong nv = (slong)D->vs->count;
        ulong* exps = calloc((size_t)(nv > 0 ? nv : 1), sizeof(ulong));
        nmod_mpoly_t part; nmod_mpoly_init(part, ctx);
        nmod_mpoly_t rest; nmod_mpoly_init(rest, ctx);
        nmod_mpoly_zero(out, ctx);
        int ok = exps != NULL, pushed = 0;
        for (size_t i = 0; i < n && ok; i++) {
            const Expr* s = e->data.function.args[i];
            ulong c = 1;
            memset(exps, 0, sizeof(ulong) * (size_t)(nv > 0 ? nv : 1));
            if (ffr_monomial(s, &c, exps, D)) {
                if (c != 0) { nmod_mpoly_push_term_ui_ui(out, c, exps, ctx); pushed = 1; }
                continue;
            }
            if (D->pden) { ok = 0; break; }
            ok = ffr_direct(s, part, D);
            if (ok) nmod_mpoly_add(rest, rest, part, ctx);
        }
        if (ok && pushed) {
            nmod_mpoly_sort_terms(out, ctx);
            nmod_mpoly_combine_like_terms(out, ctx);
            ffr_reduce_mu(out, D);
        }
        if (ok) nmod_mpoly_add(out, out, rest, ctx);
        nmod_mpoly_clear(part, ctx); nmod_mpoly_clear(rest, ctx);
        free(exps);
        return ok;
    }
    if (ffr_is_head(e, SYM_Times)) {
        nmod_mpoly_t f; nmod_mpoly_init(f, ctx);
        nmod_mpoly_one(out, ctx);
        int ok = 1;
        for (size_t i = 0; i < n && ok; i++) {
            ok = ffr_direct(e->data.function.args[i], f, D);
            if (ok) { nmod_mpoly_mul(out, out, f, ctx); ffr_reduce_mu(out, D); }
        }
        nmod_mpoly_clear(f, ctx);
        return ok;
    }
    if (ffr_is_head(e, SYM_Power) && n == 2) {
        const Expr* k = e->data.function.args[1];
        if (k->type != EXPR_INTEGER || k->data.integer < 0) return 0;
        nmod_mpoly_t b; nmod_mpoly_init(b, ctx);
        int ok = ffr_direct(e->data.function.args[0], b, D);
        if (ok) {
            ulong ek = (ulong)k->data.integer;
            if (!D->mu) {
                ok = nmod_mpoly_pow_ui(out, b, ek, ctx);
            } else {
                /* square and multiply, reduced modulo mu at every step */
                nmod_mpoly_one(out, ctx);
                while (ek > 0) {
                    if (ek & 1) { nmod_mpoly_mul(out, out, b, ctx); ffr_reduce_mu(out, D); }
                    ek >>= 1;
                    if (ek) { nmod_mpoly_mul(b, b, b, ctx); ffr_reduce_mu(b, D); }
                }
            }
        }
        nmod_mpoly_clear(b, ctx);
        return ok;
    }
    return 0;
}

/* nmod_mpoly -> expanded Expr (the evaluator canonicalises the sum). */
static Expr* ffr_to_expr(const nmod_mpoly_t P, const nmod_mpoly_ctx_t ctx, const VarSet* vs) {
    slong len = nmod_mpoly_length(P, ctx);
    if (len == 0) return expr_new_integer(0);
    slong nv = (slong)vs->count;
    ulong* exps = flint_malloc(sizeof(ulong) * (size_t)(nv > 0 ? nv : 1));
    Expr** terms = malloc(sizeof(Expr*) * (size_t)len);
    Expr** factors = malloc(sizeof(Expr*) * (size_t)(nv + 1));
    for (slong i = 0; i < len; i++) {
        ulong c = nmod_mpoly_get_term_coeff_ui(P, i, ctx);
        nmod_mpoly_get_term_exp_ui(exps, P, i, ctx);
        size_t nf = 0;
        if (c != 1) factors[nf++] = expr_new_integer((int64_t)c);
        for (slong v = 0; v < nv; v++) {
            if (exps[v] == 0) continue;
            Expr* var = expr_new_symbol(vs->names[v]);
            if (exps[v] == 1) factors[nf++] = var;
            else {
                Expr* pa[2] = { var, expr_new_integer((int64_t)exps[v]) };
                factors[nf++] = expr_new_function(expr_new_symbol(SYM_Power), pa, 2);
            }
        }
        if (nf == 0) terms[i] = expr_new_integer(1);
        else if (nf == 1) terms[i] = factors[0];
        else terms[i] = expr_new_function(expr_new_symbol(SYM_Times), factors, nf);
    }
    free(factors);
    flint_free(exps);
    Expr* r = (len == 1) ? terms[0]
                         : expr_new_function(expr_new_symbol(SYM_Plus), terms, (size_t)len);
    free(terms);
    return r;
}

static Expr* builtin_flint_finitefieldreduce(Expr* res) {
    size_t n = res->data.function.arg_count;
    if (n < 2) return NULL;
    Expr* const* args = res->data.function.args;
    const Expr* e = args[0];
    ulong p = 0;
    const Expr* ext = NULL;
    int direct = 1;
    for (size_t i = 1; i < n; i++) {
        const Expr* r = args[i];
        if (!ffr_is_head(r, SYM_Rule) || r->data.function.arg_count != 2) return NULL;
        const Expr* k = r->data.function.args[0];
        const Expr* v = r->data.function.args[1];
        if (k->type == EXPR_SYMBOL && k->data.symbol.name == SYM_Modulus) {
            if (v->type != EXPR_INTEGER || v->data.integer < 2 ||
                !n_is_prime((ulong)v->data.integer)) return NULL;
            p = (ulong)v->data.integer;
        } else if (k->type == EXPR_STRING && strcmp(k->data.string, "Direct") == 0) {
            /* "Direct" -> False: the former route only (a differential oracle) */
            if (v->type != EXPR_SYMBOL) return NULL;
            if (v->data.symbol.name == SYM_False) direct = 0;
            else if (v->data.symbol.name != SYM_True) return NULL;
        } else if (k->type == EXPR_SYMBOL && k->data.symbol.name == SYM_Extension) {
            if (!ffr_is_head(v, SYM_List) || v->data.function.arg_count != 2 ||
                v->data.function.args[0]->type != EXPR_SYMBOL) return NULL;
            ext = v;
        } else {
            return NULL;
        }
    }
    if (p == 0) return NULL;

    /* fast path: an integer (a large share of the package's calls) */
    if (e->type == EXPR_INTEGER && !ext) {
        int64_t a = e->data.integer % (int64_t)p;
        if (a < 0) a += (int64_t)p;
        return expr_new_integer(a);
    }

    VarSet vs = {0};
    const char* tname = ext ? ext->data.function.args[0]->data.symbol.name : NULL;
    if (!fb_collect_vars(e, &vs)) { fb_varset_free(&vs); return NULL; }
    if (ext && !fb_collect_vars(ext->data.function.args[1], &vs)) { fb_varset_free(&vs); return NULL; }
    slong ti = -1;
    if (tname) {
        for (size_t i = 0; i < vs.count; i++)
            if (strcmp(vs.names[i], tname) == 0) { ti = (slong)i; break; }
        if (ti < 0) { fb_varset_free(&vs); return NULL; }   /* mu free of t */
        /* t first: the most significant variable of the lex order */
        char* tmp = vs.names[0]; vs.names[0] = vs.names[ti]; vs.names[ti] = tmp;
        ti = 0;
    }
    slong nv = (slong)vs.count;
    if (nv == 0) {
        /* a rational number */
        fmpq_t q; fmpq_init(q);
        Expr* out = NULL;
        if (fb_expr_to_fmpq(e, q)) {
            ulong d = fmpz_fdiv_ui(fmpq_denref(q), p);
            if (d != 0) {
                ulong a = fmpz_fdiv_ui(fmpq_numref(q), p);
                if (d != 1) a = n_mulmod2(a, n_invmod(d, p), p);
                out = expr_new_integer((int64_t)a);
            }
        }
        fmpq_clear(q);
        fb_varset_free(&vs);
        return out;
    }

    const fmpq_mpoly_ctx_struct* qctx = fb_ctx_lex(nv);
    nmod_mpoly_ctx_t nctx;
    nmod_mpoly_ctx_init(nctx, nv, ORD_LEX, p);
    fmpq_mpoly_t A; fmpq_mpoly_init(A, qctx);
    nmod_mpoly_t An; nmod_mpoly_init(An, nctx);
    Expr* out = NULL;
    int ok = 0;
    if (direct) {
        /* mu first (small), then e reduced on the way (see ffr_direct) */
        nmod_mpoly_t Mn; nmod_mpoly_init(Mn, nctx);
        int mok = 1;
        FfrDirect D = { nctx, &vs, p, NULL, 0, 0 };
        if (ext) {
            fmpq_mpoly_t M; fmpq_mpoly_init(M, qctx);
            mok = fb_to_mpoly(ext->data.function.args[1], M, qctx, &vs) &&
                  ffr_to_nmod(Mn, M, qctx, nctx, nv, p);
            fmpq_mpoly_clear(M, qctx);
            if (mok) {
                slong* degs = flint_malloc(sizeof(slong) * (size_t)nv);
                nmod_mpoly_degrees_si(degs, Mn, nctx);
                for (slong v = 1; v < nv && mok; v++) if (degs[v] > 0) mok = 0;
                if (degs[0] < 1) mok = 0;
                flint_free(degs);
            }
            if (mok) {
                nmod_mpoly_make_monic(Mn, Mn, nctx);
                D.mu = Mn; D.mudeg = nmod_mpoly_degree_si(Mn, 0, nctx);
            }
        }
        if (mok && ffr_direct(e, An, &D)) {
            ffr_reduce_mu(An, &D);
            ok = 2;                      /* done: skip the former route */
        }
        nmod_mpoly_clear(Mn, nctx);
        if (!mok) direct = 0, ok = 0;    /* the former route decides (and declines) */
    }
    if (ok != 2) ok = fb_to_mpoly(e, A, qctx, &vs) && ffr_to_nmod(An, A, qctx, nctx, nv, p);
    else ok = 1, ext = NULL;             /* already reduced modulo mu */
    if (ok && ext) {
        fmpq_mpoly_t M; fmpq_mpoly_init(M, qctx);
        nmod_mpoly_t Mn, Q, R;
        nmod_mpoly_init(Mn, nctx); nmod_mpoly_init(Q, nctx); nmod_mpoly_init(R, nctx);
        ok = fb_to_mpoly(ext->data.function.args[1], M, qctx, &vs) &&
             ffr_to_nmod(Mn, M, qctx, nctx, nv, p);
        if (ok) {
            /* mu: a polynomial in t alone, of degree >= 1 (its leading
             * coefficient survived the reduction, so it is a unit) */
            slong* degs = flint_malloc(sizeof(slong) * (size_t)nv);
            nmod_mpoly_degrees_si(degs, Mn, nctx);
            for (slong v = 1; v < nv && ok; v++) if (degs[v] > 0) ok = 0;
            if (degs[0] < 1) ok = 0;
            flint_free(degs);
        }
        if (ok && nmod_mpoly_degree_si(An, 0, nctx) >= nmod_mpoly_degree_si(Mn, 0, nctx)) {
            nmod_mpoly_make_monic(Mn, Mn, nctx);
            nmod_mpoly_divrem(Q, R, An, Mn, nctx);
            nmod_mpoly_swap(An, R, nctx);
        }
        nmod_mpoly_clear(Mn, nctx); nmod_mpoly_clear(Q, nctx); nmod_mpoly_clear(R, nctx);
        fmpq_mpoly_clear(M, qctx);
    }
    if (ok) out = ffr_to_expr(An, nctx, &vs);
    nmod_mpoly_clear(An, nctx);
    fmpq_mpoly_clear(A, qctx);
    nmod_mpoly_ctx_clear(nctx);
    fb_varset_free(&vs);
    (void)ti;
    return out;
}

void flint_ffreduce_init(void) {
    symtab_add_builtin(SYM_FLINT_FiniteFieldReduce, builtin_flint_finitefieldreduce);
    symtab_get_def(SYM_FLINT_FiniteFieldReduce)->attributes |= ATTR_PROTECTED;
    symtab_set_docstring(SYM_FLINT_FiniteFieldReduce,
        "FLINT`FiniteFieldReduce[e, Modulus -> p] gives the polynomial expression e "
        "over GF(p): expanded, every coefficient in {0, ..., p-1} (rational "
        "coefficients map through the inverse of their denominators). With "
        "Extension -> {t, mu} it also reduces modulo mu(t), giving the canonical "
        "form over GF(p)[t]/(mu) (t-degree < deg mu). Every other symbol is a "
        "variable. Every leaf is mapped into GF(p) and products and powers are "
        "reduced (modulo mu too) as they are formed; \"Direct\" -> False expands "
        "over Q first and reduces once (the same result). "
        "Returns unevaluated if e is not a polynomial over Q in symbols, "
        "a denominator is divisible by p, p is not a word-size prime, or mu is "
        "not a polynomial in t of positive degree.");
}

#else /* !USE_FLINT */

void flint_ffreduce_init(void) {}

#endif /* USE_FLINT */
