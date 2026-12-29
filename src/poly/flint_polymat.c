/*
 * flint_polymat.c
 * ---------------
 * Polynomial matrices over K[x], K in {Q, GF(p), Q(theta)}, on FLINT's generic
 * rings: one implementation for the three coefficient fields (see
 * flint_polymat.h for the FLINT` builtins and their options).
 *
 * WHY.  The Trager integration package (src/internal/trager/) does its divisor
 * class arithmetic on ideals stored as Hermite forms of polynomial matrices
 * over K[x]: the reduced divisor classes of Jacobian.m, the torsion searches
 * over GF(p) of TorsionModP.m and the characteristic-0 arithmetic over the
 * residue field Q(theta).  Written in the package language those kernels pay an
 * expression-level Expand / PolynomialRemainder per coefficient operation; a
 * profile of the slow stress cases put 67% of every GF(p) class addition in the
 * Hermite form and ~40 ms per Q(theta) division.  Here the same algorithms run
 * on gr_poly with nmod / fmpq / nf coefficients.
 *
 * CONTRACT.  The results are exactly the canonical forms the package computes
 * (its routines remain the reference and the fallback):
 *   - Hermite form: upper triangular, monic pivots, every entry above a pivot
 *     of lower degree than the pivot, zero rows dropped; the module must have
 *     full column rank.  It is unique, so the native and the reference forms
 *     agree identically.  With "DeterminantMultiple" -> D (a multiple of the
 *     determinant of the module) the rows D e_k are adjoined and entries are
 *     reduced modulo D during the elimination, which bounds their degree.
 *   - Output entries are expanded polynomials in x (and t) with canonical
 *     coefficients: rationals over Q and Q(theta) (t-degree < deg mu),
 *     integers in [0, p) over GF(p).
 * Anything out of scope (a non-polynomial entry, another symbol, a rank-
 * deficient module, a non-prime or huge modulus, a reducible mu, a zero
 * divisor) leaves the call unevaluated, so the caller's fallback runs.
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
#include <flint/fmpz_poly.h>
#include <flint/fmpz_poly_factor.h>
#include <flint/fmpq_poly.h>
#include <flint/fmpq_mpoly.h>
#include <flint/ulong_extras.h>
#include <flint/nf.h>
#include <flint/nf_elem.h>
#include <flint/gr.h>
#include <flint/gr_poly.h>
#include "flint_compat.h"
#include <flint/gr_mat.h>
#include <flint/nmod_poly.h>
#include <flint/nmod_poly_factor.h>
#include <flint/fq_nmod.h>
#include <flint/fmpz_poly_mat.h>
#include <flint/nmod_poly_mat.h>
#include <flint/acb.h>
#include <flint/acb_mat.h>
#include <flint/arb_fmpz_poly.h>
#include <flint/mag.h>

#include "flint_bridge_internal.h"
#include "ffield/ff_fnx.h"
#include "ffield/ff_expr.h"
#include "ffield/ff_hnf.h"
#include "ffield/ff_wpopov.h"
#include "ffield/ff_xgcd.h"

/* gr_poly_xgcd arrived in FLINT 3.2 (see flint_bridge.c). */
#if defined(__FLINT_RELEASE) && __FLINT_RELEASE >= 30200
#define PM_GR_POLY_XGCD gr_poly_xgcd
#else
#define PM_GR_POLY_XGCD gr_poly_xgcd_euclidean
#endif

/* ------------------------------------------------------------------ */
/*  The coefficient field                                              */
/* ------------------------------------------------------------------ */

/* PM_FN: the rational function field Q(p_1..p_r), with an optional algebraic
 * extension Q(theta)(p) = Q(p)[t]/(mu) -- Trager's fieldFn -- as the ffield
 * ring of src/poly/ffield/ff_fnx.h (Phase 4.5, 2026-11-15). */
/* PM_FQ: the finite field GF(p^f) = GF(p)[t]/(mu) (Modulus -> p together
 * with Extension -> {t, mu}, mu irreducible modulo p): the residue fields of
 * Trager's general torsion at a prime of degree f (fieldGFq of the package,
 * Trager completeness round 3), as FLINT's fq_nmod through the gr layer. */
enum { PM_Q, PM_GF, PM_NF, PM_FN, PM_FQ };

typedef struct {
    int kind;
    gr_ctx_t K;             /* the field                                     */
    int K_ready;
    ulong p;                /* GF(p)                                         */
    nf_t nf;                /* Q(theta): for element conversions only        */
    fmpq_poly_t mu;         /* Q(theta): the minimal polynomial              */
    slong n;                /* [K : prime field]                             */
    const char* tname;      /* Q(theta): the generator symbol                */
    const char* xname;      /* the polynomial variable                       */
    VarSet vs;              /* {x} or {x, t}: the fmpq_mpoly generators      */
    const fmpq_mpoly_ctx_struct* mctx;
    slong sz;               /* sizeof an element of K                        */
    const char** pnames;    /* PM_FN: the parameters                         */
    ff_names fnames;        /* PM_FN: x, t, parameters for ff_expr           */
    fq_nmod_ctx_struct* fq; /* PM_FQ: GF(p)[t]/(mu), owned by the gr context K
                               (_gr_ctx_init_fq_nmod_from_ref: gr_ctx_clear
                               clears and frees it) */
} PmField;

static const char* pm_head(const Expr* e) {
    if (!e || e->type != EXPR_FUNCTION || !e->data.function.head ||
        e->data.function.head->type != EXPR_SYMBOL) return NULL;
    return e->data.function.head->data.symbol.name;
}

static int pm_is_head(const Expr* e, const char* name) {
    const char* h = pm_head(e);
    return h && strcmp(h, name) == 0;
}

static int pm_varset_push(VarSet* vs, const char* name) {
    char** np = realloc(vs->names, (vs->count + 1) * sizeof(char*));
    if (!np) return 0;
    vs->names = np;
    vs->names[vs->count] = mathilda_strdup(name);
    if (!vs->names[vs->count]) return 0;
    vs->count++;
    vs->cap = vs->count;
    return 1;
}

/* mu irreducible over Q?  The last answer is cached: a caller works over one
 * residue field for many calls. */
static fmpq_poly_t g_pm_irred_mu;
static int g_pm_irred_ready = 0, g_pm_irred_ans = 0;

static int pm_irreducible(const fmpq_poly_t mu) {
    if (g_pm_irred_ready && fmpq_poly_equal(mu, g_pm_irred_mu)) return g_pm_irred_ans;
    fmpz_poly_t z; fmpz_poly_init(z);
    fmpq_poly_get_numerator(z, mu);
    fmpz_poly_factor_t f; fmpz_poly_factor_init(f);
    fmpz_poly_factor(f, z);
    int ans = (f->num == 1 && f->exp[0] == 1 &&
               fmpz_poly_degree(f->p + 0) == fmpz_poly_degree(z));
    fmpz_poly_factor_clear(f);
    fmpz_poly_clear(z);
    if (!g_pm_irred_ready) { fmpq_poly_init(g_pm_irred_mu); g_pm_irred_ready = 1; }
    fmpq_poly_set(g_pm_irred_mu, mu);
    g_pm_irred_ans = ans;
    return ans;
}

static void pm_field_clear(PmField* F) {
    if (F->K_ready) gr_ctx_clear(F->K);
    if (F->kind == PM_NF && F->K_ready) nf_clear(F->nf);
    if (F->kind == PM_NF || (F->kind == PM_FN && F->tname)) fmpq_poly_clear(F->mu);
    free(F->pnames);
    fb_varset_free(&F->vs);
}

/* The Hermite form's own options (string keys); NULL when absent. */
typedef struct {
    const Expr* D;          /* "DeterminantMultiple" -> D                    */
    const Expr* den;        /* "Denominator" -> den                          */
    const Expr* products;   /* "Products" -> {gens, table}                   */
    int modular;            /* "Modular" -> True/False (default True)        */
} PmOpts;

/* PM_FN with a minimal polynomial over Q(p) (Trager's residue fields over
 * Q(params): Q(a)[t]/(t^6 - a)).  mu is read as a polynomial in t over the
 * base field Q(p) and the ring is ff_fnx_ctx_init_param; F->mu stays the zero
 * polynomial (initialised, cleared as usual) and every modular route, which
 * needs mu over Q, declines on such a field (pm_elem_to_qt).  1 with F->K set,
 * 0 out of scope (F->K untouched). */
static int pm_param_mu_ctx(PmField* F, const Expr* mu, slong np) {
    gr_ctx_t K0;
    if (ff_fnx_ctx_init(K0, np, NULL) != GR_SUCCESS) return 0;
    ff_fnx_data* D0 = FF_FNX_DATA(K0);
    ff_names nm;
    nm.x = F->tname; nm.t = NULL; nm.p = F->pnames; nm.np = np;
    gr_poly_t P; gr_poly_init(P, K0);
    int ok = ff_fnx_poly_from_expr(P, mu, &nm, K0) && P->length >= 3;
    if (ok) {
        slong n = P->length - 1, sz0 = gr_ctx_sizeof_elem(K0);
        fmpz_mpoly_q_struct* cs = flint_malloc((size_t)(n + 1) * sizeof(fmpz_mpoly_q_struct));
        for (slong j = 0; j <= n; j++) {
            fmpz_mpoly_q_init(cs + j, D0->mctx);
            fmpz_mpoly_q_set(cs + j, FF_FNX_COEFF((char*)P->coeffs + j * sz0, 0), D0->mctx);
        }
        ok = ff_fnx_ctx_init_param(F->K, np, n, cs) == GR_SUCCESS;
        for (slong j = 0; j <= n; j++) fmpz_mpoly_q_clear(cs + j, D0->mctx);
        flint_free(cs);
    }
    gr_poly_clear(P, K0);
    gr_ctx_clear(K0);
    return ok;
}

/* Read the options (Rule[...] arguments) and set up the field.  String-keyed
 * options are accepted only when `xo` is given (the Hermite form).  Returns 1
 * on success; on failure everything is released. */
static int pm_field_init(PmField* F, const Expr* x, Expr* const* opts, size_t nopts,
                         PmOpts* xo) {
    memset(F, 0, sizeof *F);
    F->kind = PM_Q; F->n = 1;
    if (!x || x->type != EXPR_SYMBOL) return 0;
    F->xname = x->data.symbol.name;
    const Expr* ext = NULL;
    const Expr* params = NULL;
    if (xo) { memset(xo, 0, sizeof *xo); xo->modular = 1; }
    for (size_t i = 0; i < nopts; i++) {
        const Expr* r = opts[i];
        if (!pm_is_head(r, "Rule") || r->data.function.arg_count != 2) return 0;
        const Expr* k = r->data.function.args[0];
        const Expr* v = r->data.function.args[1];
        if (k->type == EXPR_SYMBOL && k->data.symbol.name == SYM_Modulus) {
            if (v->type != EXPR_INTEGER) return 0;
            if (v->data.integer == 0) continue;          /* Modulus -> 0: over Q */
            if (v->data.integer < 2 || !n_is_prime((ulong)v->data.integer)) return 0;
            F->kind = PM_GF; F->p = (ulong)v->data.integer;
        } else if (k->type == EXPR_SYMBOL && k->data.symbol.name == SYM_Extension) {
            if (!pm_is_head(v, "List") || v->data.function.arg_count != 2) return 0;
            ext = v;
        } else if (k->type == EXPR_STRING && strcmp(k->data.string, "Parameters") == 0) {
            if (!pm_is_head(v, "List")) return 0;
            params = v;
        } else if (k->type == EXPR_STRING && xo &&
                   strcmp(k->data.string, "DeterminantMultiple") == 0) {
            xo->D = v;
        } else if (k->type == EXPR_STRING && xo &&
                   strcmp(k->data.string, "Denominator") == 0) {
            xo->den = v;
        } else if (k->type == EXPR_STRING && xo &&
                   strcmp(k->data.string, "Products") == 0) {
            xo->products = v;
        } else if (k->type == EXPR_STRING && xo &&
                   strcmp(k->data.string, "Modular") == 0) {
            if (v->type != EXPR_SYMBOL) return 0;
            if (v->data.symbol.name == SYM_True) xo->modular = 1;
            else if (v->data.symbol.name == SYM_False) xo->modular = 0;
            else return 0;
        } else {
            return 0;
        }
    }
    if (params && F->kind == PM_GF) return 0;
    if (ext && F->kind == PM_GF) {
        /* GF(p)[t]/(mu): mu with rational coefficients (denominators prime to
         * p), irreducible of degree >= 1 modulo p */
        const Expr* t = ext->data.function.args[0];
        if (t->type != EXPR_SYMBOL || strcmp(t->data.symbol.name, F->xname) == 0) return 0;
        if (!pm_varset_push(&F->vs, F->xname)) { fb_varset_free(&F->vs); return 0; }
        if (!pm_varset_push(&F->vs, t->data.symbol.name)) { fb_varset_free(&F->vs); return 0; }
        F->tname = t->data.symbol.name;
        const fmpq_mpoly_ctx_struct* c1 = fb_ctx_lex(1);
        VarSet tv = {0};
        int ok = pm_varset_push(&tv, F->tname);
        fmpq_mpoly_t m; fmpq_mpoly_init(m, c1);
        fmpq_poly_t mq; fmpq_poly_init(mq);
        ok = ok && fb_to_mpoly(ext->data.function.args[1], m, c1, &tv);
        if (ok) ok = fmpq_mpoly_get_fmpq_poly(mq, m, 0, c1);
        fmpq_mpoly_clear(m, c1);
        fb_varset_free(&tv);
        nmod_poly_t mp; nmod_poly_init(mp, F->p);
        if (ok) {
            /* reduce the coefficients modulo p */
            fmpz_t num, den; fmpz_init(num); fmpz_init(den);
            fmpq_t q; fmpq_init(q);
            for (slong j = 0; ok && j <= fmpq_poly_degree(mq); j++) {
                fmpq_poly_get_coeff_fmpq(q, mq, j);
                if (fmpz_fdiv_ui(fmpq_denref(q), F->p) == 0) { ok = 0; break; }
                ulong a = fmpz_fdiv_ui(fmpq_numref(q), F->p);
                ulong b = n_invmod(fmpz_fdiv_ui(fmpq_denref(q), F->p), F->p);
                nmod_poly_set_coeff_ui(mp, j, n_mulmod2_preinv(a, b, F->p, n_preinvert_limb(F->p)));
            }
            fmpq_clear(q); fmpz_clear(num); fmpz_clear(den);
        }
        fmpq_poly_clear(mq);
        ok = ok && nmod_poly_degree(mp) >= 1;
        if (ok) nmod_poly_make_monic(mp, mp);
        ok = ok && nmod_poly_is_irreducible(mp);
        if (!ok) { nmod_poly_clear(mp); fb_varset_free(&F->vs); return 0; }
        F->fq = flint_malloc(sizeof(fq_nmod_ctx_struct));
        fq_nmod_ctx_init_modulus(F->fq, mp, "t");
        nmod_poly_clear(mp);
        F->kind = PM_FQ;
        F->n = fq_nmod_ctx_degree(F->fq);
        _gr_ctx_init_fq_nmod_from_ref(F->K, F->fq);
        F->K_ready = 1;
        F->mctx = fb_ctx_lex((slong)F->vs.count);
        F->sz = gr_ctx_sizeof_elem(F->K);
        return 1;
    }
    if (!pm_varset_push(&F->vs, F->xname)) { fb_varset_free(&F->vs); return 0; }
    if (params && params->data.function.arg_count > 0) {
        /* Q(p)[t]/(mu): every entry is read by ff_expr over {x, t, p} */
        slong np = (slong)params->data.function.arg_count;
        F->pnames = malloc((size_t)np * sizeof(const char*));
        for (slong i = 0; i < np; i++) {
            const Expr* pi = params->data.function.args[i];
            if (pi->type != EXPR_SYMBOL || strcmp(pi->data.symbol.name, F->xname) == 0) {
                free(F->pnames); F->pnames = NULL; fb_varset_free(&F->vs); return 0;
            }
            F->pnames[i] = pi->data.symbol.name;
        }
        F->kind = PM_FN;
        F->tname = NULL;
        int have_mu = 0;
        if (ext) {
            const Expr* t = ext->data.function.args[0];
            if (t->type != EXPR_SYMBOL || strcmp(t->data.symbol.name, F->xname) == 0) {
                free(F->pnames); F->pnames = NULL; fb_varset_free(&F->vs); return 0;
            }
            F->tname = t->data.symbol.name;
            fmpq_poly_init(F->mu);
            const fmpq_mpoly_ctx_struct* c1 = fb_ctx_lex(1);
            VarSet tv = {0};
            int ok = pm_varset_push(&tv, F->tname);
            fmpq_mpoly_t m; fmpq_mpoly_init(m, c1);
            ok = ok && fb_to_mpoly(ext->data.function.args[1], m, c1, &tv);
            if (ok) ok = fmpq_mpoly_get_fmpq_poly(F->mu, m, 0, c1);
            fmpq_mpoly_clear(m, c1);
            fb_varset_free(&tv);
            if (ok && fmpq_poly_degree(F->mu) >= 1) {
                fmpq_poly_make_monic(F->mu, F->mu);
                ok = pm_irreducible(F->mu);
                have_mu = 1;
            } else if (!ok) {
                /* mu with coefficients in the parameters (a residue field
                 * over Q(params)): Q(p)[t]/(mu) with mu over Q(p) */
                ok = pm_param_mu_ctx(F, ext->data.function.args[1], np);
                if (ok) have_mu = 2;
            } else ok = 0;
            if (!ok) { fmpq_poly_clear(F->mu); free(F->pnames); F->pnames = NULL; fb_varset_free(&F->vs); return 0; }
        }
        if (have_mu != 2 && ff_fnx_ctx_init(F->K, np, have_mu ? F->mu : NULL) != GR_SUCCESS) {
            if (have_mu) fmpq_poly_clear(F->mu);
            free(F->pnames); F->pnames = NULL; fb_varset_free(&F->vs); return 0;
        }
        F->n = have_mu == 2 ? FF_FNX_DATA(F->K)->n : have_mu ? fmpq_poly_degree(F->mu) : 1;
        F->fnames.x = F->xname; F->fnames.t = F->tname;
        F->fnames.p = F->pnames; F->fnames.np = np;
        F->K_ready = 1;
        F->mctx = fb_ctx_lex((slong)F->vs.count);
        F->sz = gr_ctx_sizeof_elem(F->K);
        return 1;
    }
    if (ext) {
        const Expr* t = ext->data.function.args[0];
        if (t->type != EXPR_SYMBOL || strcmp(t->data.symbol.name, F->xname) == 0 ||
            !pm_varset_push(&F->vs, t->data.symbol.name)) {
            fb_varset_free(&F->vs); return 0;
        }
        F->tname = t->data.symbol.name;
        F->kind = PM_NF;
        fmpq_poly_init(F->mu);
        /* mu as a univariate polynomial in t */
        const fmpq_mpoly_ctx_struct* c1 = fb_ctx_lex(1);
        VarSet tv = {0};
        int ok = pm_varset_push(&tv, F->tname);
        fmpq_mpoly_t m; fmpq_mpoly_init(m, c1);
        ok = ok && fb_to_mpoly(ext->data.function.args[1], m, c1, &tv);
        if (ok) ok = fmpq_mpoly_get_fmpq_poly(F->mu, m, 0, c1);
        fmpq_mpoly_clear(m, c1);
        fb_varset_free(&tv);
        F->n = fmpq_poly_degree(F->mu);
        if (!ok || F->n < 1 || !pm_irreducible(F->mu)) {
            fmpq_poly_clear(F->mu); fb_varset_free(&F->vs); return 0;
        }
        /* The gr context owns its own copy of Q[t]/(mu) (a context made "from
         * a reference" still frees it on clear); F->nf, built from the same mu
         * and so of the same element layout, serves the conversions
         * nf_elem <-> fmpq_poly only. */
        nf_init(F->nf, F->mu);
        gr_ctx_init_nf(F->K, F->mu);
    } else if (F->kind == PM_GF) {
        /* p is a checked prime >= 2.  gr_ctx_init_nmod returns void before FLINT
         * 3.3 and int (failing only for p == 0) after, so its result is unused. */
        gr_ctx_init_nmod(F->K, F->p);
    } else {
        gr_ctx_init_fmpq(F->K);
    }
    F->K_ready = 1;
    F->mctx = fb_ctx_lex((slong)F->vs.count);
    F->sz = gr_ctx_sizeof_elem(F->K);
    return 1;
}

#define PM_ENTRY(ptr, i, F) ((gr_ptr)((char*)(ptr) + (i) * (F)->sz))

/* ------------------------------------------------------------------ */
/*  Expr <-> K[x]                                                      */
/* ------------------------------------------------------------------ */

/* Set the K-element `c` from the t-polynomial `tp` (Q(theta)) or the rational
 * constant term of `tp` (Q, GF(p)). */
static int pm_set_elem(gr_ptr c, const fmpq_poly_t tp, PmField* F) {
    if (F->kind == PM_FQ) {
        /* the t-polynomial reduced modulo p, then modulo mu */
        nmod_poly_t a; nmod_poly_init(a, F->p);
        fmpq_t q; fmpq_init(q);
        int ok = 1;
        for (slong j = 0; ok && j < fmpq_poly_length(tp); j++) {
            fmpq_poly_get_coeff_fmpq(q, tp, j);
            if (fmpq_is_zero(q)) continue;
            ulong dn = fmpz_fdiv_ui(fmpq_denref(q), F->p);
            if (dn == 0) { ok = 0; break; }
            ulong v = n_mulmod2_preinv(fmpz_fdiv_ui(fmpq_numref(q), F->p), n_invmod(dn, F->p),
                                       F->p, n_preinvert_limb(F->p));
            nmod_poly_set_coeff_ui(a, j, v);
        }
        if (ok) fq_nmod_set_nmod_poly((fq_nmod_struct*)c, a, F->fq);
        fmpq_clear(q);
        nmod_poly_clear(a);
        return ok;
    }
    if (F->kind == PM_NF) {
        fmpq_poly_t r; fmpq_poly_init(r);
        fmpq_poly_rem(r, tp, F->mu);
        nf_elem_set_fmpq_poly((nf_elem_struct*)c, r, F->nf);
        fmpq_poly_clear(r);
        return 1;
    }
    fmpq_t q; fmpq_init(q);
    fmpq_poly_get_coeff_fmpq(q, tp, 0);
    int ok = gr_set_fmpq(c, q, F->K) == GR_SUCCESS;
    fmpq_clear(q);
    return ok;
}

/* Expr polynomial in x (and t) -> gr_poly over K.  0 when out of scope. */
static int pm_from_expr(gr_poly_t P, const Expr* e, PmField* F) {
    if (F->kind == PM_FN) return ff_fnx_poly_from_expr(P, e, &F->fnames, F->K);
    fmpq_mpoly_t A; fmpq_mpoly_init(A, F->mctx);
    int ok = fb_to_mpoly(e, A, F->mctx, &F->vs);
    if (ok) ok = gr_poly_zero(P, F->K) == GR_SUCCESS;
    if (ok && !fmpq_mpoly_is_zero(A, F->mctx)) {
        slong nv = (slong)F->vs.count;
        slong dx = fmpq_mpoly_degree_si(A, 0, F->mctx);
        if (F->kind != PM_NF && F->kind != PM_FQ && nv > 1) ok = 0;
        fmpq_poly_struct* tp = NULL;
        if (ok) {
            tp = malloc((size_t)(dx + 1) * sizeof(fmpq_poly_struct));
            if (!tp) ok = 0;
        }
        if (ok) {
            for (slong d = 0; d <= dx; d++) fmpq_poly_init(tp + d);
            slong exps[2] = {0, 0};
            fmpq_t c; fmpq_init(c);
            for (slong i = 0; i < fmpq_mpoly_length(A, F->mctx); i++) {
                fmpq_mpoly_get_term_exp_si(exps, A, i, F->mctx);
                fmpq_mpoly_get_term_coeff_fmpq(c, A, i, F->mctx);
                fmpq_t old; fmpq_init(old);
                slong tj = nv > 1 ? exps[1] : 0;
                fmpq_poly_get_coeff_fmpq(old, tp + exps[0], tj);
                fmpq_add(old, old, c);
                fmpq_poly_set_coeff_fmpq(tp + exps[0], tj, old);
                fmpq_clear(old);
            }
            fmpq_clear(c);
            gr_ptr cf = gr_heap_init(F->K);
            for (slong d = 0; d <= dx && ok; d++) {
                if (fmpq_poly_is_zero(tp + d)) continue;
                ok = pm_set_elem(cf, tp + d, F) &&
                     gr_poly_set_coeff_scalar(P, d, cf, F->K) == GR_SUCCESS;
            }
            gr_heap_clear(cf, F->K);
            for (slong d = 0; d <= dx; d++) fmpq_poly_clear(tp + d);
            free(tp);
        }
    }
    fmpq_mpoly_clear(A, F->mctx);
    return ok;
}

static Expr* pm_mono(const char* v, slong k) {
    if (k == 1) return expr_new_symbol(v);
    return expr_new_function(expr_new_symbol(SYM_Power),
        (Expr*[]){ expr_new_symbol(v), expr_new_integer((int64_t)k) }, 2);
}

/* Terms of the coefficient c of x^d, appended to terms[*nt]. */
static int pm_push_terms(Expr*** terms, size_t* nt, size_t* cap, gr_srcptr c, slong d,
                         PmField* F) {
    fmpq_poly_t tp; fmpq_poly_init(tp);
    if (F->kind == PM_NF) {
        nf_elem_get_fmpq_poly(tp, (const nf_elem_struct*)c, F->nf);
    } else if (F->kind == PM_FQ) {
        nmod_poly_t a; nmod_poly_init(a, F->p);
        fq_nmod_get_nmod_poly(a, (const fq_nmod_struct*)c, F->fq);
        for (slong j = 0; j <= nmod_poly_degree(a); j++)
            fmpq_poly_set_coeff_ui(tp, j, nmod_poly_get_coeff_ui(a, j));
        nmod_poly_clear(a);
    } else if (F->kind == PM_GF) {
        fmpz_t z; fmpz_init_set_ui(z, *(const ulong*)c);
        fmpq_poly_set_fmpz(tp, z);
        fmpz_clear(z);
    } else {
        fmpq_poly_set_fmpq(tp, (const fmpq *)c);
    }
    fmpq_t q; fmpq_init(q);
    for (slong j = 0; j < fmpq_poly_length(tp); j++) {
        fmpq_poly_get_coeff_fmpq(q, tp, j);
        if (fmpq_is_zero(q)) continue;
        Expr* parts[3]; size_t np = 0;
        parts[np++] = fb_fmpq_to_expr(q);
        if (j > 0) parts[np++] = pm_mono(F->tname, j);
        if (d > 0) parts[np++] = pm_mono(F->xname, d);
        Expr* term = np == 1 ? parts[0]
                   : expr_new_function(expr_new_symbol(SYM_Times), parts, np);
        if (*nt == *cap) {
            size_t nc = *cap ? 2 * *cap : 16;
            Expr** g = realloc(*terms, nc * sizeof(Expr*));
            if (!g) { expr_free(term); fmpq_clear(q); fmpq_poly_clear(tp); return 0; }
            *terms = g; *cap = nc;
        }
        (*terms)[(*nt)++] = term;
    }
    fmpq_clear(q);
    fmpq_poly_clear(tp);
    return 1;
}

static Expr* pm_eval_free(Expr* e) {
    Expr* r = evaluate(e);
    expr_free(e);
    return r;
}

/* gr_poly over K -> canonical expanded Expr. */
static Expr* pm_to_expr(const gr_poly_t P, PmField* F) {
    if (F->kind == PM_FN) return pm_eval_free(ff_fnx_poly_to_expr(P, &F->fnames, F->K));
    Expr** terms = NULL; size_t nt = 0, cap = 0;
    for (slong d = 0; d < P->length; d++) {
        gr_srcptr c = PM_ENTRY(P->coeffs, d, F);
        if (gr_is_zero(c, F->K) == T_TRUE) continue;
        if (!pm_push_terms(&terms, &nt, &cap, c, d, F)) {
            for (size_t i = 0; i < nt; i++) expr_free(terms[i]);
            free(terms);
            return NULL;
        }
    }
    Expr* r;
    if (nt == 0) r = expr_new_integer(0);
    else if (nt == 1) r = terms[0];
    else r = expr_new_function(expr_new_symbol(SYM_Plus), terms, nt);
    free(terms);
    return pm_eval_free(r);
}

static Expr* pm_list(Expr** items, size_t n) {
    return expr_new_function(expr_new_symbol(SYM_List), items, n);
}

/* ---- bulk conversion into a gr_poly ------------------------------------ */
/* gr_poly_set_coeff_* sets the length and normalises on every call, so a     */
/* coefficient-at-a-time copy of a long result degrades badly -- a zero       */
/* coefficient past the length makes the normalisation scan back over the     */
/* run of zeros before it.  The 3 x 3 adjugate of Trager's Jacobian reduction */
/* over GF(17) (entries of length 186448) spent over five minutes copying its */
/* result back, unreachable by a TimeConstrained (no evaluator step, no GMP   */
/* allocation).  These fit the length once, write every coefficient in place,  */
/* and normalise once: linear in the length. */
static int pm_poly_set_nmod(gr_poly_struct* e, const nmod_poly_struct* z, PmField* F) {
    slong L = z->length;
    int st = GR_SUCCESS;
    gr_poly_fit_length(e, L, F->K);
    for (slong k = 0; k < L && st == GR_SUCCESS; k++)
        st |= gr_set_ui(PM_ENTRY(e->coeffs, k, F), z->coeffs[k], F->K);
    if (st != GR_SUCCESS) return st;
    _gr_poly_set_length(e, L, F->K);
    _gr_poly_normalise(e, F->K);
    return GR_SUCCESS;
}

/* z = e over GF(p), in bulk (the input side of the same conversion). */
static void pm_nmod_set_poly(nmod_poly_struct* z, const gr_poly_struct* e, PmField* F) {
    slong L = e->length;
    nmod_poly_fit_length(z, L);
    for (slong k = 0; k < L; k++) z->coeffs[k] = *(const ulong*)PM_ENTRY(e->coeffs, k, F);
    _nmod_poly_set_length(z, L);
    _nmod_poly_normalise(z);
}

/* e = sgn * z / Dk coefficientwise, over Q (F->K is the rationals). */
static int pm_poly_set_fmpz_frac(gr_poly_struct* e, const fmpz_poly_struct* z, const fmpz_t Dk, int sgn, PmField* F) {
    slong L = z->length;
    int st = GR_SUCCESS;
    gr_poly_fit_length(e, L, F->K);
    fmpq_t q;
    fmpq_init(q);
    for (slong k = 0; k < L && st == GR_SUCCESS; k++) {
        fmpq_set_fmpz_frac(q, z->coeffs + k, Dk);
        if (sgn < 0) fmpq_neg(q, q);
        st |= gr_set_fmpq(PM_ENTRY(e->coeffs, k, F), q, F->K);
    }
    fmpq_clear(q);
    if (st != GR_SUCCESS) return st;
    _gr_poly_set_length(e, L, F->K);
    _gr_poly_normalise(e, F->K);
    return GR_SUCCESS;
}

/* ------------------------------------------------------------------ */
/*  Matrices of gr_poly                                                */
/* ------------------------------------------------------------------ */

typedef struct {
    slong r, c;
    gr_poly_struct* e;      /* row-major, r*c entries */
} PmMat;

#define PM_AT(M, i, j) ((M)->e + (i) * (M)->c + (j))

static void pm_mat_init(PmMat* M, slong r, slong c, PmField* F) {
    M->r = r; M->c = c;
    M->e = malloc((size_t)(r * c > 0 ? r * c : 1) * sizeof(gr_poly_struct));
    for (slong i = 0; i < r * c; i++) gr_poly_init(M->e + i, F->K);
}

static void pm_mat_clear(PmMat* M, PmField* F) {
    for (slong i = 0; i < M->r * M->c; i++) gr_poly_clear(M->e + i, F->K);
    free(M->e);
}

/* A List of equal-length Lists of polynomials -> PmMat with `extra` zero rows
 * appended.  0 when out of scope. */
static int pm_mat_from_expr(PmMat* M, const Expr* m, slong extra, PmField* F) {
    if (!pm_is_head(m, "List") || m->data.function.arg_count == 0) return 0;
    slong r = (slong)m->data.function.arg_count;
    const Expr* r0 = m->data.function.args[0];
    if (!pm_is_head(r0, "List") || r0->data.function.arg_count == 0) return 0;
    slong c = (slong)r0->data.function.arg_count;
    pm_mat_init(M, r + extra, c, F);
    for (slong i = 0; i < r; i++) {
        const Expr* row = m->data.function.args[i];
        if (!pm_is_head(row, "List") || (slong)row->data.function.arg_count != c) {
            pm_mat_clear(M, F); return 0;
        }
        for (slong j = 0; j < c; j++)
            if (!pm_from_expr(PM_AT(M, i, j), row->data.function.args[j], F)) {
                pm_mat_clear(M, F); return 0;
            }
    }
    return 1;
}

static Expr* pm_mat_to_expr(const PmMat* M, slong rows, PmField* F) {
    Expr** R = malloc((size_t)(rows > 0 ? rows : 1) * sizeof(Expr*));
    for (slong i = 0; i < rows; i++) {
        Expr** row = malloc((size_t)M->c * sizeof(Expr*));
        for (slong j = 0; j < M->c; j++) {
            row[j] = pm_to_expr(PM_AT(M, i, j), F);
            if (!row[j]) {
                for (slong k = 0; k < j; k++) expr_free(row[k]);
                free(row);
                for (slong k = 0; k < i; k++) expr_free(R[k]);
                free(R);
                return NULL;
            }
        }
        R[i] = pm_list(row, (size_t)M->c);
        free(row);
    }
    Expr* out = pm_list(R, (size_t)rows);
    free(R);
    return out;
}

/* ------------------------------------------------------------------ */
/*  Hermite normal form                                                */
/* ------------------------------------------------------------------ */

/* The algorithm of the package's hnf / hnfModDet (src/internal/trager/
 * Normalize.m): the generic elimination of the ffield library (ff_hnf_gr,
 * src/poly/ffield/ff_hnf.c).  With a modulus D (monic, deg >= 1) the rows
 * D e_k have been appended.  Returns 1 with the form in the first c rows, 0 on
 * rank deficiency or a FLINT failure. */
static int pm_hnf(PmMat* M, const gr_poly_t D, PmField* F) {
    return ff_hnf_gr(M->e, M->r, M->c, D, F->K);
}

/* K-element -> its t-polynomial over Q (Q, Q(theta), or Q(theta)(p) with an
 * element free of the parameters).  0 when a parameter occurs. */
static int pm_elem_to_qt(fmpq_poly_t tp, gr_srcptr c, PmField* F) {
    fmpq_poly_zero(tp);
    if (F->kind == PM_NF) { nf_elem_get_fmpq_poly(tp, (const nf_elem_struct*)c, F->nf); return 1; }
    if (F->kind == PM_Q) { fmpq_poly_set_fmpq(tp, (const fmpq*)c); return 1; }
    if (F->kind != PM_FN) return 0;
    ff_fnx_data* Dd = FF_FNX_DATA(F->K);
    /* mu over Q(p): the modular kernels need mu over Q */
    if (Dd->muq) return 0;
    fmpz_t a, b; fmpz_init(a); fmpz_init(b);
    fmpq_t q; fmpq_init(q);
    int ok = 1;
    for (slong j = 0; j < Dd->n && ok; j++) {
        const fmpz_mpoly_q_struct* x = FF_FNX_COEFF((gr_ptr)c, j);
        if (!fmpz_mpoly_q_is_fmpq(x, Dd->mctx)) { ok = 0; break; }
        fmpz_mpoly_get_fmpz(a, fmpz_mpoly_q_numref(x), Dd->mctx);
        fmpz_mpoly_get_fmpz(b, fmpz_mpoly_q_denref(x), Dd->mctx);
        if (fmpz_is_zero(a)) continue;
        fmpq_set_fmpz_frac(q, a, b);
        fmpq_poly_set_coeff_fmpq(tp, j, q);
    }
    fmpq_clear(q); fmpz_clear(a); fmpz_clear(b);
    return ok;
}

static int pm_elem_from_qt(gr_ptr c, const fmpq_poly_t tp, PmField* F) {
    if (F->kind != PM_FN) return pm_set_elem(c, tp, F);
    ff_fnx_data* Dd = FF_FNX_DATA(F->K);
    if (gr_zero(c, F->K) != GR_SUCCESS) return 0;
    fmpq_t q; fmpq_init(q);
    for (slong j = 0; j < Dd->n; j++) {
        fmpq_poly_get_coeff_fmpq(q, tp, j);
        if (!fmpq_is_zero(q)) fmpz_mpoly_q_set_fmpq(FF_FNX_COEFF(c, j), q, Dd->mctx);
    }
    fmpq_clear(q);
    return 1;
}

static int pm_poly_to_qt(ff_qtpoly_struct* a, const gr_poly_struct* P, PmField* F) {
    ff_qtpoly_set_length(a, P->length);
    for (slong d = 0; d < P->length; d++)
        if (!pm_elem_to_qt(a->c + d, PM_ENTRY(P->coeffs, d, F), F)) return 0;
    return 1;
}

/* Hermite form modulo D by the certified multi-modular kernel (ff_hnf_modular)
 * over Q, Q(theta), and Q(theta)(p) when no entry involves a parameter (the
 * form over Q(theta) is then the form over Q(theta)(p)).  The rows of M are
 * the given rows (reduced mod D) followed by the c rows D e_k.  Returns 1 with
 * the form in the first c rows of M; 0 leaves M untouched (the caller runs the
 * direct elimination).  "Modular" -> False switches it off (tests). */
static int g_pm_modular = 1;
static int pm_try_modular_q(PmMat* M, const gr_poly_t D, PmField* F);
/* Over Q(theta)(a) with entries that involve the parameter: the form by
 * specialisation and reconstruction, certified over K (ff_hnf_param). */
static int pm_try_modular(PmMat* M, const gr_poly_t D, PmField* F) {
    int r = pm_try_modular_q(M, D, F);
    if (r != 0 || !g_pm_modular || F->kind != PM_FN) return r;
    slong c = M->c, nr = M->r - c;
    if (nr < 1) return 0;
    gr_poly_struct* H = malloc((size_t)(c * c) * sizeof(gr_poly_struct));
    for (slong i = 0; i < c * c; i++) gr_poly_init(H + i, F->K);
    int ok = ff_hnf_param(H, M->e, nr, c, D, F->K);
    if (ok) {
        int st = GR_SUCCESS;
        for (slong i = 0; i < M->r * c; i++) st |= gr_poly_zero(M->e + i, F->K);
        for (slong i = 0; i < c * c; i++) gr_poly_swap(M->e + i, H + i, F->K);
        if (st != GR_SUCCESS) ok = -1;
    }
    for (slong i = 0; i < c * c; i++) gr_poly_clear(H + i, F->K);
    free(H);
    return ok;
}
static int pm_try_modular_q(PmMat* M, const gr_poly_t D, PmField* F) {
    if (!g_pm_modular || F->kind == PM_GF || F->kind == PM_FQ) return 0;
    slong c = M->c, nr = M->r - c;
    if (nr < 1) return 0;
    slong nent = nr * c;
    ff_qtpoly_struct* rows = malloc((size_t)nent * sizeof(ff_qtpoly_struct));
    ff_qtpoly_struct* H = malloc((size_t)(c * c) * sizeof(ff_qtpoly_struct));
    ff_qtpoly_struct Dq;
    for (slong i = 0; i < nent; i++) ff_qtpoly_init(rows + i);
    for (slong i = 0; i < c * c; i++) ff_qtpoly_init(H + i);
    ff_qtpoly_init(&Dq);
    int ok = pm_poly_to_qt(&Dq, D, F);
    for (slong i = 0; i < nent && ok; i++) ok = pm_poly_to_qt(rows + i, M->e + i, F);
    const fmpq_poly_struct* mu = (F->kind == PM_NF || (F->kind == PM_FN && F->tname)) ? F->mu : NULL;
    ok = ok && ff_hnf_modular(H, rows, nr, c, &Dq, mu, NULL);
    if (ok) {
        int st = GR_SUCCESS;
        gr_ptr e = gr_heap_init(F->K);
        for (slong i = 0; i < M->r * c; i++) st |= gr_poly_zero(M->e + i, F->K);
        for (slong i = 0; i < c * c && st == GR_SUCCESS; i++) {
            gr_poly_struct* P = M->e + i;
            for (slong d = 0; d < H[i].len && ok; d++) {
                ok = pm_elem_from_qt(e, H[i].c + d, F);
                st |= gr_poly_set_coeff_scalar(P, d, e, F->K);
            }
        }
        gr_heap_clear(e, F->K);
        /* M was overwritten: a failure here cannot fall back */
        ok = ok && st == GR_SUCCESS;
        if (!ok) ok = -1;
    }
    for (slong i = 0; i < nent; i++) ff_qtpoly_clear(rows + i);
    for (slong i = 0; i < c * c; i++) ff_qtpoly_clear(H + i);
    ff_qtpoly_clear(&Dq);
    free(rows); free(H);
    return ok;
}

/* "Products" -> {gens, table}: the module spanned by the products r g (r a
 * row of A, g in gens) in the K[x]-algebra with basis w_0..w_{m-1}.  The
 * structure constants table[[i+1, j+1]] are, per (i, j), either one term
 * {k_ij, f_ij} (w_i w_j = f_ij w_{k_ij}: a simple radical curve) or a SPARSE
 * list {{k, c}, ...} of terms (w_i w_j = Sum c w_k: a general curve,
 * src/internal/trager/CurveGeneral.m; {} for zero).  Replaces A by those
 * products.  0 when out of scope. */
typedef struct { slong k; gr_poly_struct f; } PmTerm;

/* Always initialises t->f (the caller clears it, success or not). */
static int pm_parse_term(PmTerm* t, const Expr* kf, slong m, PmField* F) {
    gr_poly_init(&t->f, F->K);
    t->k = -1;
    if (!pm_is_head(kf, "List") || kf->data.function.arg_count != 2 ||
        kf->data.function.args[0]->type != EXPR_INTEGER) return 0;
    t->k = (slong)kf->data.function.args[0]->data.integer;
    if (t->k < 0 || t->k >= m) return 0;
    return pm_from_expr(&t->f, kf->data.function.args[1], F);
}

/* The structure constants table (m x m, see above) as terms: those of (i, j)
 * are T[off[i m + j] .. off[i m + j + 1] - 1].  Returns 1 with *offp, *Tp,
 * *ntp set (the caller frees them with pm_table_clear), 0 when malformed
 * (nothing to free). */
static void pm_table_clear(slong* off, PmTerm* T, slong nt, PmField* F) {
    for (slong q = 0; q < nt; q++) gr_poly_clear(&T[q].f, F->K);
    free(T); free(off);
}

static int pm_parse_table(slong** offp, PmTerm** Tp, slong* ntp, const Expr* tb, slong m, PmField* F) {
    if (!pm_is_head(tb, "List") || (slong)tb->data.function.arg_count != m) return 0;
    slong* off = calloc((size_t)(m * m + 1), sizeof(slong));
    slong cap = m * m, nt = 0;
    PmTerm* T = malloc((size_t)(cap > 0 ? cap : 1) * sizeof(PmTerm));
    int ok = 1;
    for (slong i = 0; i < m && ok; i++) {
        const Expr* row = tb->data.function.args[i];
        if (!pm_is_head(row, "List") || (slong)row->data.function.arg_count != m) { ok = 0; break; }
        for (slong j = 0; j < m && ok; j++) {
            const Expr* kf = row->data.function.args[j];
            off[i * m + j] = nt;
            if (!pm_is_head(kf, "List")) { ok = 0; break; }
            int single = kf->data.function.arg_count == 2 &&
                         kf->data.function.args[0]->type == EXPR_INTEGER;
            size_t cnt = single ? 1 : kf->data.function.arg_count;
            if (nt + (slong)cnt > cap) {
                cap = 2 * (nt + (slong)cnt);
                T = realloc(T, (size_t)cap * sizeof(PmTerm));
            }
            for (size_t u = 0; u < cnt && ok; u++) {
                ok = pm_parse_term(T + nt, single ? kf : kf->data.function.args[u], m, F);
                nt++;                     /* initialised either way: cleared below */
            }
        }
    }
    off[m * m] = nt;
    if (!ok) { pm_table_clear(off, T, nt, F); return 0; }
    *offp = off; *Tp = T; *ntp = nt;
    return 1;
}

static int pm_apply_products(PmMat* A, const Expr* spec, PmField* F) {
    if (!pm_is_head(spec, "List") || spec->data.function.arg_count != 2) return 0;
    const Expr* gl = spec->data.function.args[0];
    const Expr* tb = spec->data.function.args[1];
    slong m = A->c;
    if (!pm_is_head(tb, "List") || (slong)tb->data.function.arg_count != m) return 0;
    PmMat G;
    if (!pm_mat_from_expr(&G, gl, 0, F)) return 0;
    if (G.c != m) { pm_mat_clear(&G, F); return 0; }
    slong* off = NULL;
    PmTerm* T = NULL;
    slong nt = 0;
    int ok = pm_parse_table(&off, &T, &nt, tb, m, F);
    if (ok) {
        PmMat P; pm_mat_init(&P, A->r * G.r, m, F);
        gr_poly_t u, v; gr_poly_init(u, F->K); gr_poly_init(v, F->K);
        int st = GR_SUCCESS;
        for (slong r = 0; r < A->r; r++)
            for (slong g = 0; g < G.r; g++) {
                slong row = r * G.r + g;
                for (slong i = 0; i < m; i++) {
                    if (PM_AT(A, r, i)->length == 0) continue;
                    for (slong j = 0; j < m; j++) {
                        if (PM_AT(&G, g, j)->length == 0 || off[i * m + j] == off[i * m + j + 1]) continue;
                        /* the product of the coordinates once, then each term */
                        st |= gr_poly_mul(u, PM_AT(A, r, i), PM_AT(&G, g, j), F->K);
                        for (slong q = off[i * m + j]; q < off[i * m + j + 1]; q++) {
                            st |= gr_poly_mul(v, u, &T[q].f, F->K);
                            st |= gr_poly_add(PM_AT(&P, row, T[q].k), PM_AT(&P, row, T[q].k), v, F->K);
                        }
                    }
                }
            }
        gr_poly_clear(u, F->K);
        gr_poly_clear(v, F->K);
        pm_mat_clear(A, F);
        *A = P;
        ok = st == GR_SUCCESS;
        pm_table_clear(off, T, nt, F);
    }
    pm_mat_clear(&G, F);
    return ok;
}

/* The polynomial over the PRIME field (Q or GF(p)) of the K-polynomial P:
 * fails over Q(theta) when a coefficient is not rational. */
static int pm_prime_poly(fmpq_poly_t out, const gr_poly_t P, PmField* F) {
    fmpq_poly_zero(out);
    fmpq_t q; fmpq_init(q);
    int ok = 1;
    for (slong d = 0; d < P->length && ok; d++) {
        gr_srcptr c = PM_ENTRY(P->coeffs, d, F);
        if (F->kind == PM_GF) {
            fmpz_t z; fmpz_init_set_ui(z, *(const ulong*)c);
            fmpq_set_fmpz(q, z); fmpz_clear(z);
        } else if (F->kind == PM_FQ) {
            nmod_poly_t a; nmod_poly_init(a, F->p);
            fq_nmod_get_nmod_poly(a, (const fq_nmod_struct*)c, F->fq);
            ok = nmod_poly_degree(a) <= 0;
            if (ok) { fmpz_t z; fmpz_init_set_ui(z, nmod_poly_get_coeff_ui(a, 0)); fmpq_set_fmpz(q, z); fmpz_clear(z); }
            nmod_poly_clear(a);
        } else if (F->kind == PM_NF) {
            /* rational iff the t-polynomial is constant */
            fmpq_poly_t tp; fmpq_poly_init(tp);
            nf_elem_get_fmpq_poly(tp, (const nf_elem_struct*)c, F->nf);
            ok = fmpq_poly_degree(tp) <= 0;
            if (ok) fmpq_poly_get_coeff_fmpq(q, tp, 0);
            fmpq_poly_clear(tp);
        } else {
            fmpq_set(q, (const fmpq *)c);
        }
        if (ok) fmpq_poly_set_coeff_fmpq(out, d, q);
    }
    fmpq_clear(q);
    return ok;
}

/* The largest factor g of den (a prime-field polynomial, as a K-polynomial)
 * dividing every entry of the first `rows` rows of M, monic, as a K-polynomial.
 * Over Q and GF(p) a gcd over K; over Q(theta) a gcd over Q of den and every
 * t-coefficient of every entry (a prime-field factor q divides an entry
 * Sum e_j(x) t^j exactly when it divides every e_j). */
/* PM_FN with an extension: den lies over the base field Q(p) (every
 * coefficient free of t), as in the package (commonDenFactorFn). */
static int pm_fn_base_poly(const gr_poly_t P, PmField* F) {
    ff_fnx_data* D = FF_FNX_DATA(F->K);
    for (slong d = 0; d < P->length; d++) {
        gr_srcptr c = PM_ENTRY(P->coeffs, d, F);
        for (slong j = 1; j < D->n; j++)
            if (!fmpz_mpoly_q_is_zero(FF_FNX_COEFF((gr_ptr)c, j), D->mctx)) return 0;
    }
    return 1;
}

/* Over Q(theta)(p) (PM_FN with an extension) the common factor of den, a
 * polynomial over the base field Q(p), and the entries is the gcd over Q(p)[x]
 * of den and every t-coefficient of every entry -- the package's
 * commonDenFactorFn.  A gcd over the whole field could contain t, and the
 * package's denominators are free of t (found by the Phase 4.5 A/B). */
static int pm_fn_common_factor(gr_poly_t g, const gr_poly_t den, const PmMat* M, slong rows, PmField* F) {
    ff_fnx_data* D = FF_FNX_DATA(F->K);
    gr_ctx_t K0;
    if (ff_fnx_ctx_init(K0, D->nvars, NULL) != GR_SUCCESS) return 0;
    ff_fnx_data* D0 = FF_FNX_DATA(K0);
    slong sz0 = gr_ctx_sizeof_elem(K0);
    int st = GR_SUCCESS;
    gr_poly_t G, E; gr_poly_init(G, K0); gr_poly_init(E, K0);
    /* den over the base */
    gr_poly_fit_length(G, den->length, K0);
    for (slong d = 0; d < den->length; d++)
        fmpz_mpoly_q_set(FF_FNX_COEFF((char*)G->coeffs + d * sz0, 0),
                         FF_FNX_COEFF(PM_ENTRY(den->coeffs, d, F), 0), D0->mctx);
    _gr_poly_set_length(G, den->length, K0);
    _gr_poly_normalise(G, K0);
    for (slong i = 0; i < rows * M->c && G->length > 1 && st == GR_SUCCESS; i++) {
        const gr_poly_struct* Ei = M->e + i;
        if (Ei->length == 0) continue;
        for (slong j = 0; j < D->n && G->length > 1; j++) {
            gr_poly_fit_length(E, Ei->length, K0);
            for (slong d = 0; d < Ei->length; d++)
                fmpz_mpoly_q_set(FF_FNX_COEFF((char*)E->coeffs + d * sz0, 0),
                                 FF_FNX_COEFF(PM_ENTRY(Ei->coeffs, d, F), j), D0->mctx);
            _gr_poly_set_length(E, Ei->length, K0);
            _gr_poly_normalise(E, K0);
            if (E->length > 0) st |= gr_poly_gcd(G, G, E, K0);
        }
    }
    if (G->length > 0) st |= gr_poly_make_monic(G, G, K0);
    /* lift to K: component 0 */
    st |= gr_poly_zero(g, F->K);
    gr_ptr c = gr_heap_init(F->K);
    for (slong d = 0; d < G->length && st == GR_SUCCESS; d++) {
        st |= gr_zero(c, F->K);
        fmpz_mpoly_q_set(FF_FNX_COEFF(c, 0), FF_FNX_COEFF((char*)G->coeffs + d * sz0, 0), D->mctx);
        st |= gr_poly_set_coeff_scalar(g, d, c, F->K);
    }
    gr_heap_clear(c, F->K);
    gr_poly_clear(G, K0); gr_poly_clear(E, K0);
    gr_ctx_clear(K0);
    return st == GR_SUCCESS;
}

/* Over GF(p^f) (PM_FQ) the common factor of den, a GF(p)-polynomial, and the
 * entries is the gcd over GF(p) of den and every t-coefficient of every entry,
 * as the package's idealReduce does for fieldGFq: a gcd over GF(p^f) could
 * leave GF(p). */
static int pm_fq_common_factor(gr_poly_t g, const gr_poly_t den, const PmMat* M, slong rows, PmField* F) {
    nmod_poly_t G, e, a; nmod_poly_init(G, F->p); nmod_poly_init(e, F->p); nmod_poly_init(a, F->p);
    int ok = 1, st = GR_SUCCESS;
    for (slong d = 0; d < den->length && ok; d++) {
        fq_nmod_get_nmod_poly(a, (const fq_nmod_struct*)PM_ENTRY(den->coeffs, d, F), F->fq);
        if (nmod_poly_degree(a) > 0) ok = 0;
        else nmod_poly_set_coeff_ui(G, d, nmod_poly_get_coeff_ui(a, 0));
    }
    for (slong i = 0; ok && i < rows * M->c && nmod_poly_degree(G) > 0; i++) {
        const gr_poly_struct* E = M->e + i;
        if (E->length == 0) continue;
        for (slong j = 0; j < F->n && nmod_poly_degree(G) > 0; j++) {
            nmod_poly_zero(e);
            for (slong d = 0; d < E->length; d++) {
                fq_nmod_get_nmod_poly(a, (const fq_nmod_struct*)PM_ENTRY(E->coeffs, d, F), F->fq);
                ulong v = nmod_poly_get_coeff_ui(a, j);
                if (v) nmod_poly_set_coeff_ui(e, d, v);
            }
            if (!nmod_poly_is_zero(e)) nmod_poly_gcd(G, G, e);
        }
    }
    if (ok) {
        if (!nmod_poly_is_zero(G)) nmod_poly_make_monic(G, G);
        st |= gr_poly_zero(g, F->K);
        gr_ptr c = gr_heap_init(F->K);
        for (slong d = 0; d <= nmod_poly_degree(G); d++) {
            st |= gr_set_ui(c, nmod_poly_get_coeff_ui(G, d), F->K);
            st |= gr_poly_set_coeff_scalar(g, d, c, F->K);
        }
        gr_heap_clear(c, F->K);
    }
    nmod_poly_clear(G); nmod_poly_clear(e); nmod_poly_clear(a);
    return ok && st == GR_SUCCESS;
}

static int pm_common_factor(gr_poly_t g, const gr_poly_t den, const PmMat* M, slong rows,
                            PmField* F) {
    int st = GR_SUCCESS;
    if (F->kind == PM_FN && F->tname) return pm_fn_common_factor(g, den, M, rows, F);
    if (F->kind == PM_FQ) return pm_fq_common_factor(g, den, M, rows, F);
    if (F->kind != PM_NF) {
        st |= gr_poly_set(g, den, F->K);
        for (slong i = 0; i < rows * M->c && g->length > 1; i++)
            if (M->e[i].length > 0) st |= gr_poly_gcd(g, g, M->e + i, F->K);
        if (g->length > 0) st |= gr_poly_make_monic(g, g, F->K);
        return st == GR_SUCCESS;
    }
    fmpq_poly_t G, e, tp; fmpq_poly_init(G); fmpq_poly_init(e); fmpq_poly_init(tp);
    int ok = pm_prime_poly(G, den, F);
    fmpq_t q; fmpq_init(q);
    for (slong i = 0; ok && i < rows * M->c && fmpq_poly_degree(G) > 0; i++) {
        const gr_poly_struct* E = M->e + i;
        if (E->length == 0) continue;
        /* t-coefficients of the entry: e_j(x) = Sum_d coeff_t^j(c_d) x^d */
        for (slong j = 0; j < F->n && fmpq_poly_degree(G) > 0; j++) {
            fmpq_poly_zero(e);
            for (slong d = 0; d < E->length; d++) {
                nf_elem_get_fmpq_poly(tp, (const nf_elem_struct*)PM_ENTRY(E->coeffs, d, F), F->nf);
                fmpq_poly_get_coeff_fmpq(q, tp, j);
                if (!fmpq_is_zero(q)) fmpq_poly_set_coeff_fmpq(e, d, q);
            }
            if (!fmpq_poly_is_zero(e)) fmpq_poly_gcd(G, G, e);
        }
    }
    if (ok) {
        if (!fmpq_poly_is_zero(G)) fmpq_poly_make_monic(G, G);
        st |= gr_poly_zero(g, F->K);
        gr_ptr c = gr_heap_init(F->K);
        for (slong d = 0; d <= fmpq_poly_degree(G); d++) {
            fmpq_poly_get_coeff_fmpq(q, G, d);
            st |= gr_set_fmpq(c, q, F->K);
            st |= gr_poly_set_coeff_scalar(g, d, c, F->K);
        }
        gr_heap_clear(c, F->K);
    }
    fmpq_clear(q);
    fmpq_poly_clear(G); fmpq_poly_clear(e); fmpq_poly_clear(tp);
    return ok && st == GR_SUCCESS;
}

/* FLINT`PolynomialHermiteForm[M, x, opts]
 *   "Products" -> {gens, table}  the module of the products (pm_apply_products)
 *   "DeterminantMultiple" -> D  entries reduced modulo D during the elimination
 *   "Denominator" -> den        the module M/den: common factors of den and
 *                               every entry are divided out and {H, den'} is
 *                               returned (den' monic over the prime field).
 *                               A Hermite form divided by a monic common factor
 *                               is again one, so no second pass is needed. */
static Expr* builtin_flint_polynomialhermiteform(Expr* res) {
    if (res->type != EXPR_FUNCTION || res->data.function.arg_count < 2) return NULL;
    Expr** a = res->data.function.args;
    PmField F;
    PmOpts xo;
    if (!pm_field_init(&F, a[1], a + 2, res->data.function.arg_count - 2, &xo))
        return NULL;
    Expr* out = NULL;
    gr_poly_t D, den, g; gr_poly_init(D, F.K); gr_poly_init(den, F.K); gr_poly_init(g, F.K);
    int haveD = 0, ok = 1;
    if (xo.D) {
        ok = pm_from_expr(D, xo.D, &F);
        if (ok && D->length >= 2) {          /* deg D >= 1: a usable modulus */
            haveD = gr_poly_make_monic(D, D, F.K) == GR_SUCCESS;
            ok = haveD;
        }
    }
    if (ok && xo.den) {
        ok = pm_from_expr(den, xo.den, &F) && den->length > 0;
        if (ok) ok = gr_poly_make_monic(den, den, F.K) == GR_SUCCESS;
        if (ok && (F.kind == PM_NF || F.kind == PM_FQ)) {   /* den over the prime field */
            fmpq_poly_t chk; fmpq_poly_init(chk);
            ok = pm_prime_poly(chk, den, &F);
            fmpq_poly_clear(chk);
        }
        if (ok && F.kind == PM_FN && F.tname) ok = pm_fn_base_poly(den, &F);   /* over Q(p) */
    }
    PmMat M;
    if (ok && pm_mat_from_expr(&M, a[0], 0, &F)) {
        if (xo.products) ok = pm_apply_products(&M, xo.products, &F);
        slong c = M.c;
        if (ok && haveD) {
            /* append D e_k, reducing the given rows mod D first */
            slong r0 = M.r;
            PmMat W; pm_mat_init(&W, r0 + c, c, &F);
            int st = GR_SUCCESS;
            for (slong i = 0; i < r0; i++)
                for (slong k = 0; k < c; k++)
                    st |= gr_poly_rem(PM_AT(&W, i, k), PM_AT(&M, i, k), D, F.K);
            for (slong k = 0; k < c; k++) st |= gr_poly_set(PM_AT(&W, r0 + k, k), D, F.K);
            pm_mat_clear(&M, &F);
            M = W;
            ok = st == GR_SUCCESS;
        }
        if (ok && M.r >= c) {
            /* modulo D over Q and Q(theta): the certified multi-modular form
             * first (it declines with M untouched, or fails after writing M) */
            int mm = 0;
            if (haveD && xo.modular) {
                g_pm_modular = 1;
                mm = pm_try_modular(&M, D, &F);
            }
            if (mm < 0) ok = 0;
            else if (mm == 0) ok = pm_hnf(&M, haveD ? D : NULL, &F);
        } else ok = 0;
        if (ok && xo.den) {
            /* divide out the common factors (repeatedly: a square in den) */
            int st = GR_SUCCESS;
            while (ok && den->length > 1) {
                if (!pm_common_factor(g, den, &M, c, &F)) { ok = 0; break; }
                if (g->length <= 1) break;
                for (slong i = 0; i < c * c; i++)
                    if (M.e[i].length > 0) st |= gr_poly_divexact(M.e + i, M.e + i, g, F.K);
                st |= gr_poly_divexact(den, den, g, F.K);
                if (st != GR_SUCCESS) ok = 0;
            }
        }
        if (ok) {
            Expr* H = pm_mat_to_expr(&M, c, &F);
            if (H && xo.den) {
                Expr* de = pm_to_expr(den, &F);
                if (de) out = pm_list((Expr*[]){ H, de }, 2);
                else expr_free(H);
            } else {
                out = H;
            }
        }
        pm_mat_clear(&M, &F);
    }
    gr_poly_clear(D, F.K); gr_poly_clear(den, F.K); gr_poly_clear(g, F.K);
    pm_field_clear(&F);
    return out;
}

/* det and adjugate over Q or GF(p) by FLINT's specialised polynomial
 * matrices (fmpz_poly_mat / nmod_poly_mat: determinant by evaluation and
 * interpolation, inverse by fraction-free solving), instead of the generic
 * cofactor expansion over gr_poly -- n^2 determinants of (n-1) x (n-1)
 * matrices with rational coefficients (3.3 s on an 8 x 8 multiplication
 * matrix of a general curve, Trager's afDivide).  Over Q the denominators are
 * cleared first: with A = Az / D, det A = det Az / D^n and adj A = adj Az /
 * D^(n-1).  FLINT's inverse is Ainv / den with den = +-det, so adj Az =
 * +-Ainv; anything else (a singular matrix) returns 0 and the generic route
 * runs.  The result is the same (det and adj are unique). */
static int pm_det_adjugate_special(gr_poly_t det, PmMat* Adj, const PmMat* M, PmField* F) {
    slong n = M->r;
    if (n < 2 || M->c != n || (F->kind != PM_Q && F->kind != PM_GF)) return 0;
    int ok = 0, st = GR_SUCCESS;
    if (F->kind == PM_Q) {
        fmpz_t D, Dk;
        fmpz_init(D); fmpz_init(Dk);
        fmpz_one(D);
        for (slong i = 0; i < n * n; i++) {
            const gr_poly_struct* e = M->e + i;
            for (slong k = 0; k < e->length; k++)
                fmpz_lcm(D, D, fmpq_denref((const fmpq*)PM_ENTRY(e->coeffs, k, F)));
        }
        fmpz_poly_mat_t A, Ai;
        fmpz_poly_mat_init(A, n, n); fmpz_poly_mat_init(Ai, n, n);
        fmpz_poly_t dz, den;
        fmpz_poly_init(dz); fmpz_poly_init(den);
        fmpz_t c;
        fmpz_init(c);
        for (slong i = 0; i < n; i++)
            for (slong j = 0; j < n; j++) {
                const gr_poly_struct* e = PM_AT(M, i, j);
                fmpz_poly_struct* z = fmpz_poly_mat_entry(A, i, j);
                for (slong k = 0; k < e->length; k++) {
                    const fmpq* q = (const fmpq*)PM_ENTRY(e->coeffs, k, F);
                    fmpz_divexact(c, D, fmpq_denref(q));
                    fmpz_mul(c, c, fmpq_numref(q));
                    fmpz_poly_set_coeff_fmpz(z, k, c);
                }
            }
        fmpz_poly_mat_det(dz, A);
        if (!fmpz_poly_is_zero(dz) && fmpz_poly_mat_inv(Ai, den, A)) {
            int sgn = fmpz_poly_equal(den, dz) ? 1 : 0;
            if (!sgn) { fmpz_poly_neg(den, den); if (fmpz_poly_equal(den, dz)) sgn = -1; }
            if (sgn) {
                fmpq_t q;
                fmpq_init(q);
                /* adj A = sgn Ai / D^(n-1) */
                fmpz_pow_ui(Dk, D, (ulong)(n - 1));
                for (slong i = 0; i < n; i++)
                    for (slong j = 0; j < n; j++) {
                        st |= pm_poly_set_fmpz_frac(PM_AT(Adj, i, j), fmpz_poly_mat_entry(Ai, i, j), Dk, sgn, F);
                    }
                /* det A = dz / D^n */
                fmpz_mul(Dk, Dk, D);
                st |= pm_poly_set_fmpz_frac(det, dz, Dk, 1, F);
                fmpq_clear(q);
                ok = st == GR_SUCCESS;
            }
        }
        fmpz_clear(c);
        fmpz_poly_clear(dz); fmpz_poly_clear(den);
        fmpz_poly_mat_clear(A); fmpz_poly_mat_clear(Ai);
        fmpz_clear(D); fmpz_clear(Dk);
        return ok;
    }
    /* GF(p): the nmod elements are ulongs */
    nmod_poly_mat_t A, Ai;
    nmod_poly_mat_init(A, n, n, F->p); nmod_poly_mat_init(Ai, n, n, F->p);
    nmod_poly_t dz, den;
    nmod_poly_init(dz, F->p); nmod_poly_init(den, F->p);
    for (slong i = 0; i < n; i++)
        for (slong j = 0; j < n; j++) {
            pm_nmod_set_poly(nmod_poly_mat_entry(A, i, j), PM_AT(M, i, j), F);
        }
    nmod_poly_mat_det(dz, A);
    if (!nmod_poly_is_zero(dz) && nmod_poly_mat_inv(Ai, den, A)) {
        int sgn = nmod_poly_equal(den, dz) ? 1 : 0;
        if (!sgn) { nmod_poly_neg(den, den); if (nmod_poly_equal(den, dz)) sgn = -1; }
        if (sgn) {
            if (sgn < 0)
                for (slong i = 0; i < n; i++)
                    for (slong j = 0; j < n; j++)
                        nmod_poly_neg(nmod_poly_mat_entry(Ai, i, j), nmod_poly_mat_entry(Ai, i, j));
            for (slong i = 0; i < n; i++)
                for (slong j = 0; j < n; j++) {
                    st |= pm_poly_set_nmod(PM_AT(Adj, i, j), nmod_poly_mat_entry(Ai, i, j), F);
                }
            st |= pm_poly_set_nmod(det, dz, F);
            ok = st == GR_SUCCESS;
        }
    }
    nmod_poly_clear(dz); nmod_poly_clear(den);
    nmod_poly_mat_clear(A); nmod_poly_mat_clear(Ai);
    return ok;
}

/* det and adjugate over a ring K[x] the specialised matrices do not cover
 * (a number field, Q(params), GF(q)) by fraction-free elimination: det by
 * gr_mat_det, then A X = den Id by FFLU (X / den = A^(-1)), and adj =
 * X det / den, an exact division since X det = adj den.  O(n^3) ring
 * operations where the cofactor expansion takes n^2 minor determinants: the
 * 20 x 20 multiplication matrix of a two-term element over Q(i)[x] (Trager's
 * residual check on (x + 1)^(1/20)/x, C03) went from 4.5 s to milliseconds.
 * Returns 0 -- the caller then expands cofactors -- on a singular matrix or
 * any operation the ring declines; det and adj are unique, so the answer is
 * the same either way. */
/* Below this size the cofactor expansion is the faster route: on dense random
 * matrices over Q(zeta_12)[x], 20 calls took 0.03 s (cofactor) against 0.05 s
 * (FFLU) at n = 3 and 0.12 s against 0.23 s at n = 4, while at n = 6 it was
 * 2.9 s against 1.3 s and at n = 8 22.5 s against 6.4 s. */
#define PM_ADJ_FFLU_MIN 5
static int pm_adjugate_fflu(gr_mat_t adj, gr_poly_t det, const gr_mat_t A, gr_ctx_t Rx, gr_ctx_t K) {
    slong n = A->r;
    if (n < 2 || A->c != n) return 0;
    int st = gr_mat_det(det, A, Rx);
    if (st != GR_SUCCESS || gr_poly_is_zero(det, K) != T_FALSE) return 0;
    gr_mat_t I, X;
    gr_poly_t den, t;
    gr_mat_init(I, n, n, Rx); gr_mat_init(X, n, n, Rx);
    gr_poly_init(den, K); gr_poly_init(t, K);
    st |= gr_mat_one(I, Rx);
    if (st == GR_SUCCESS) st |= gr_mat_nonsingular_solve_den_fflu(X, den, A, I, Rx);
    if (st == GR_SUCCESS && gr_poly_is_zero(den, K) != T_FALSE) st = GR_UNABLE;
    for (slong i = 0; i < n && st == GR_SUCCESS; i++)
        for (slong j = 0; j < n && st == GR_SUCCESS; j++) {
            st |= gr_poly_mul(t, (const gr_poly_struct*)gr_mat_entry_srcptr(X, i, j, Rx), det, K);
            if (st == GR_SUCCESS)
                st |= gr_poly_divexact((gr_poly_struct*)gr_mat_entry_ptr(adj, i, j, Rx), t, den, K);
        }
    gr_poly_clear(den, K); gr_poly_clear(t, K);
    gr_mat_clear(I, Rx); gr_mat_clear(X, Rx);
    return st == GR_SUCCESS;
}

/* FLINT`PolynomialDetAdjugate[M, x, opts] -> {det, adj} (adj . M = det Id). */
static Expr* builtin_flint_polynomialdetadjugate(Expr* res) {
    if (res->type != EXPR_FUNCTION || res->data.function.arg_count < 2) return NULL;
    Expr** a = res->data.function.args;
    PmField F;
    PmOpts xo;
    if (!pm_field_init(&F, a[1], a + 2, res->data.function.arg_count - 2, &xo)) return NULL;
    Expr* out = NULL;
    PmMat M;
    if (xo.D || xo.den) { pm_field_clear(&F); return NULL; }
    if (pm_mat_from_expr(&M, a[0], 0, &F)) {
        int prod_ok = !xo.products || pm_apply_products(&M, xo.products, &F);
        PmMat Sp;
        int special = 0;
        if (prod_ok && M.r == M.c && M.r >= 2) {
            gr_poly_t sdet; gr_poly_init(sdet, F.K);
            pm_mat_init(&Sp, M.r, M.r, &F);
            special = pm_det_adjugate_special(sdet, &Sp, &M, &F);
            if (special) {
                Expr* de = pm_to_expr(sdet, &F);
                Expr* ae = de ? pm_mat_to_expr(&Sp, M.r, &F) : NULL;
                if (de && ae) out = pm_list((Expr*[]){ de, ae }, 2);
                else { if (de) expr_free(de); if (ae) expr_free(ae); special = 0; }
            }
            pm_mat_clear(&Sp, &F);
            gr_poly_clear(sdet, F.K);
        }
        if (!special && prod_ok && M.r == M.c) {
            slong n = M.r;
            gr_ctx_t Rx; gr_ctx_init_gr_poly(Rx, F.K);
            gr_mat_t A, adj;
            gr_mat_init(A, n, n, Rx); gr_mat_init(adj, n, n, Rx);
            gr_poly_t det; gr_poly_init(det, F.K);
            int st = GR_SUCCESS;
            for (slong i = 0; i < n; i++)
                for (slong j = 0; j < n; j++)
                    st |= gr_poly_set((gr_poly_struct*)gr_mat_entry_ptr(A, i, j, Rx),
                                      PM_AT(&M, i, j), F.K);
            if (n == 1) {
                st |= gr_poly_set(det, PM_AT(&M, 0, 0), F.K);
                st |= gr_poly_one((gr_poly_struct*)gr_mat_entry_ptr(adj, 0, 0, Rx), F.K);
            } else if (st != GR_SUCCESS || n < PM_ADJ_FFLU_MIN || !pm_adjugate_fflu(adj, det, A, Rx, F.K)) {
                st |= gr_mat_adjugate_cofactor(adj, det, A, Rx);
            }
            if (st == GR_SUCCESS) {
                PmMat Adj; pm_mat_init(&Adj, n, n, &F);
                for (slong i = 0; i < n; i++)
                    for (slong j = 0; j < n; j++)
                        st |= gr_poly_set(PM_AT(&Adj, i, j),
                              (const gr_poly_struct*)gr_mat_entry_ptr(adj, i, j, Rx), F.K);
                Expr* de = st == GR_SUCCESS ? pm_to_expr(det, &F) : NULL;
                Expr* ae = de ? pm_mat_to_expr(&Adj, n, &F) : NULL;
                if (de && ae) out = pm_list((Expr*[]){ de, ae }, 2);
                else { if (de) expr_free(de); if (ae) expr_free(ae); }
                pm_mat_clear(&Adj, &F);
            }
            gr_poly_clear(det, F.K);
            gr_mat_clear(A, Rx); gr_mat_clear(adj, Rx);
            gr_ctx_clear(Rx);
        }
        pm_mat_clear(&M, &F);
    }
    pm_field_clear(&F);
    return out;
}

/* FLINT`PolynomialQuotientRemainder[a, b, x, opts] -> {q, r}. */
static Expr* builtin_flint_polynomialquotientremainder(Expr* res) {
    if (res->type != EXPR_FUNCTION || res->data.function.arg_count < 3) return NULL;
    Expr** a = res->data.function.args;
    PmField F;
    if (!pm_field_init(&F, a[2], a + 3, res->data.function.arg_count - 3, NULL)) return NULL;
    Expr* out = NULL;
    gr_poly_t A, B, Q, R;
    gr_poly_init(A, F.K); gr_poly_init(B, F.K); gr_poly_init(Q, F.K); gr_poly_init(R, F.K);
    if (pm_from_expr(A, a[0], &F) && pm_from_expr(B, a[1], &F) && B->length > 0 &&
        gr_poly_divrem(Q, R, A, B, F.K) == GR_SUCCESS) {
        Expr* qe = pm_to_expr(Q, &F);
        Expr* re = qe ? pm_to_expr(R, &F) : NULL;
        if (qe && re) out = pm_list((Expr*[]){ qe, re }, 2);
        else if (qe) expr_free(qe);
    }
    gr_poly_clear(A, F.K); gr_poly_clear(B, F.K); gr_poly_clear(Q, F.K); gr_poly_clear(R, F.K);
    pm_field_clear(&F);
    return out;
}

/* FLINT`PolynomialExtendedGCD[a, b, x, opts] -> {g, {s, t}}, g monic (0 when
 * a = b = 0), s a + t b = g. */
/* The extended gcd by the certified multi-modular kernel (ff_xgcd_modular)
 * over Q, Q(theta), and Q(theta)(p) when a and b are free of the parameters.
 * 1 with G, S, T set (g monic); 0 to decline (the caller runs gr_poly_xgcd). */
static int pm_try_modular_xgcd(gr_poly_t G, gr_poly_t S, gr_poly_t T, const gr_poly_t A,
                               const gr_poly_t B, PmField* F) {
    if (F->kind == PM_GF || F->kind == PM_FQ || A->length == 0 || B->length == 0) return 0;
    ff_qtpoly_struct a, b, g, s, t;
    ff_qtpoly_init(&a); ff_qtpoly_init(&b); ff_qtpoly_init(&g); ff_qtpoly_init(&s); ff_qtpoly_init(&t);
    const fmpq_poly_struct* mu = (F->kind == PM_NF || (F->kind == PM_FN && F->tname)) ? F->mu : NULL;
    int ok = pm_poly_to_qt(&a, A, F) && pm_poly_to_qt(&b, B, F) &&
             ff_xgcd_modular(&g, &s, &t, &a, &b, mu, NULL);
    gr_ptr e = gr_heap_init(F->K);
    ff_qtpoly_struct* src[3] = { &g, &s, &t };
    gr_poly_struct* dst[3] = { G, S, T };
    for (int k = 0; k < 3 && ok; k++) {
        ok = gr_poly_zero(dst[k], F->K) == GR_SUCCESS;
        for (slong d = 0; d < src[k]->len && ok; d++)
            ok = pm_elem_from_qt(e, src[k]->c + d, F) &&
                 gr_poly_set_coeff_scalar(dst[k], d, e, F->K) == GR_SUCCESS;
    }
    gr_heap_clear(e, F->K);
    ff_qtpoly_clear(&a); ff_qtpoly_clear(&b); ff_qtpoly_clear(&g); ff_qtpoly_clear(&s); ff_qtpoly_clear(&t);
    return ok;
}

static Expr* builtin_flint_polynomialextendedgcd(Expr* res) {
    if (res->type != EXPR_FUNCTION || res->data.function.arg_count < 3) return NULL;
    Expr** a = res->data.function.args;
    PmField F;
    PmOpts xo;
    if (!pm_field_init(&F, a[2], a + 3, res->data.function.arg_count - 3, &xo)) return NULL;
    if (xo.D || xo.den || xo.products) { pm_field_clear(&F); return NULL; }
    Expr* out = NULL;
    gr_poly_t A, B, G, S, T;
    gr_poly_init(A, F.K); gr_poly_init(B, F.K); gr_poly_init(G, F.K);
    gr_poly_init(S, F.K); gr_poly_init(T, F.K);
    if (pm_from_expr(A, a[0], &F) && pm_from_expr(B, a[1], &F)) {
        int st = GR_SUCCESS;
        if (A->length == 0 && B->length == 0) {
            st |= gr_poly_zero(G, F.K); st |= gr_poly_zero(S, F.K); st |= gr_poly_zero(T, F.K);
        } else if (xo.modular && pm_try_modular_xgcd(G, S, T, A, B, &F)) {
            /* the certified multi-modular answer (normalised: g monic) */
        } else {
            st |= PM_GR_POLY_XGCD(G, S, T, A, B, F.K);
            /* normalise: g monic (FLINT already does; make it a contract) */
            gr_ptr lc = gr_heap_init(F.K);
            st |= gr_inv(lc, PM_ENTRY(G->coeffs, G->length - 1, &F), F.K);
            st |= gr_poly_mul_scalar(G, G, lc, F.K);
            st |= gr_poly_mul_scalar(S, S, lc, F.K);
            st |= gr_poly_mul_scalar(T, T, lc, F.K);
            gr_heap_clear(lc, F.K);
        }
        if (st == GR_SUCCESS) {
            Expr* ge = pm_to_expr(G, &F);
            Expr* se = ge ? pm_to_expr(S, &F) : NULL;
            Expr* te = se ? pm_to_expr(T, &F) : NULL;
            if (ge && se && te)
                out = pm_list((Expr*[]){ ge, pm_list((Expr*[]){ se, te }, 2) }, 2);
            else { if (ge) expr_free(ge); if (se) expr_free(se); }
        }
    }
    gr_poly_clear(A, F.K); gr_poly_clear(B, F.K); gr_poly_clear(G, F.K);
    gr_poly_clear(S, F.K); gr_poly_clear(T, F.K);
    pm_field_clear(&F);
    return out;
}

/* ------------------------------------------------------------------ */
/*  Shifted weak Popov form                                            */
/* ------------------------------------------------------------------ */

/* The package's reducedRows (src/internal/trager/Jacobian.m), step for step:
 * while two rows share a leading column, take the FIRST such pair (i < j in
 * lexicographic order, as Subsets[Range[n], {2}] lists them), and cancel the
 * leading term of the row of greater key (lo) by f x^s times the other (hi),
 * s = (key_lo - key_hi)/scale, f the ratio of the leading coefficients.  The
 * form is not unique; following the same sequence makes the result identical
 * to the package's.  The reduction itself is ff_wpopov_gr (ffield library),
 * shared with the multi-modular kernel's images.  Returns 0 past `cap` steps
 * or on a FLINT failure. */
static int pm_weak_popov(PmMat* M, slong scale, const slong* shift, slong cap, PmField* F) {
    return ff_wpopov_gr(M->e, M->r, M->c, scale, shift, cap, F->K);
}

/* The same form by the certified multi-modular kernel (ff_wpopov_modular)
 * over Q and Q(theta), for a square upper triangular input with nonzero
 * diagonal (a Hermite form) and scale 1.  The images follow the same step
 * sequence, so the result is the direct reduction's; it is certified to be a
 * weak Popov form of the input module (ff_wpopov.h).  Returns 1 with M
 * replaced, 0 leaves M untouched (the caller reduces directly), -1 when M was
 * overwritten and a conversion failed (no fallback possible). */
static int pm_try_modular_wpopov(PmMat* M, const slong* shift, slong cap, PmField* F) {
    if (F->kind != PM_Q && F->kind != PM_NF) return 0;
    slong n = M->r;
    if (n < 2 || M->c != n) return 0;
    for (slong i = 0; i < n; i++) {
        if (PM_AT(M, i, i)->length == 0) return 0;
        for (slong k = 0; k < i; k++) if (PM_AT(M, i, k)->length != 0) return 0;
    }
    slong nn = n * n;
    ff_qtpoly_struct* in = malloc((size_t)nn * sizeof(ff_qtpoly_struct));
    ff_qtpoly_struct* R = malloc((size_t)nn * sizeof(ff_qtpoly_struct));
    for (slong i = 0; i < nn; i++) { ff_qtpoly_init(in + i); ff_qtpoly_init(R + i); }
    int ok = 1;
    for (slong i = 0; i < nn && ok; i++) ok = pm_poly_to_qt(in + i, M->e + i, F);
    const fmpq_poly_struct* mu = F->kind == PM_NF ? F->mu : NULL;
    ok = ok && ff_wpopov_modular(R, in, n, shift, cap, mu, NULL);
    if (ok) {
        int st = GR_SUCCESS;
        gr_ptr e = gr_heap_init(F->K);
        for (slong i = 0; i < nn && st == GR_SUCCESS && ok; i++) {
            gr_poly_struct* P = M->e + i;
            st |= gr_poly_zero(P, F->K);
            for (slong d = 0; d < R[i].len && ok; d++) {
                ok = pm_elem_from_qt(e, R[i].c + d, F);
                st |= gr_poly_set_coeff_scalar(P, d, e, F->K);
            }
        }
        gr_heap_clear(e, F->K);
        ok = ok && st == GR_SUCCESS;
        if (!ok) ok = -1;
    }
    for (slong i = 0; i < nn; i++) { ff_qtpoly_clear(in + i); ff_qtpoly_clear(R + i); }
    free(in); free(R);
    return ok;
}

/* FLINT`PolynomialWeakPopovForm[M, x, shifts, opts] */
static Expr* builtin_flint_polynomialweakpopovform(Expr* res) {
    if (res->type != EXPR_FUNCTION || res->data.function.arg_count < 3) return NULL;
    Expr** a = res->data.function.args;
    const Expr* sh = a[2];
    if (!pm_is_head(sh, "List")) return NULL;
    /* split our own option ("DegreeScale" -> k) from the field options */
    size_t no = res->data.function.arg_count - 3;
    Expr** fo = malloc((no ? no : 1) * sizeof(Expr*));
    size_t nfo = 0;
    slong scale = 1;
    int modular = 0;            /* "Modular" -> True: opt in (normalizeAtInfinity) */
    for (size_t i = 0; i < no; i++) {
        Expr* r = a[3 + i];
        if (pm_is_head(r, "Rule") && r->data.function.arg_count == 2 &&
            r->data.function.args[0]->type == EXPR_STRING &&
            strcmp(r->data.function.args[0]->data.string, "DegreeScale") == 0) {
            const Expr* v = r->data.function.args[1];
            if (v->type != EXPR_INTEGER || v->data.integer < 1) { free(fo); return NULL; }
            scale = (slong)v->data.integer;
        } else if (pm_is_head(r, "Rule") && r->data.function.arg_count == 2 &&
                   r->data.function.args[0]->type == EXPR_STRING &&
                   strcmp(r->data.function.args[0]->data.string, "Modular") == 0) {
            const Expr* v = r->data.function.args[1];
            if (v->type != EXPR_SYMBOL) { free(fo); return NULL; }
            if (v->data.symbol.name == SYM_True) modular = 1;
            else if (v->data.symbol.name == SYM_False) modular = 0;
            else { free(fo); return NULL; }
        } else {
            fo[nfo++] = r;
        }
    }
    PmField F;
    int okf = pm_field_init(&F, a[1], fo, nfo, NULL);
    free(fo);
    if (!okf) return NULL;
    Expr* out = NULL;
    PmMat M;
    if (pm_mat_from_expr(&M, a[0], 0, &F)) {
        slong c = M.c;
        slong* shift = malloc((size_t)c * sizeof(slong));
        int ok = (slong)sh->data.function.arg_count == c;
        slong degsum = 0;
        for (slong j = 0; ok && j < c; j++) {
            const Expr* v = sh->data.function.args[j];
            if (v->type != EXPR_INTEGER) ok = 0;
            else shift[j] = (slong)v->data.integer;
        }
        for (slong i = 0; ok && i < M.r * c; i++)
            if (M.e[i].length > 0) degsum += M.e[i].length - 1;
        /* the package's cap: 4 (total degree + rows) + 200 */
        slong cap = 4 * (degsum + M.r) + 200;
        int mm = 0;
        if (ok && modular && scale == 1) {
            mm = pm_try_modular_wpopov(&M, shift, cap, &F);
            if (mm < 0) ok = 0;
        }
        if (ok && (mm > 0 || pm_weak_popov(&M, scale, shift, cap, &F)))
            out = pm_mat_to_expr(&M, M.r, &F);
        free(shift);
        pm_mat_clear(&M, &F);
    }
    pm_field_clear(&F);
    return out;
}

/* FLINT`PolynomialPrincipalRow[M, x, shifts, den, opts] decides whether the
 * row module of M (an ideal basis in Hermite form: square, upper triangular)
 * has a nonzero element v with deg v_j + shifts_j <= deg den -- for a
 * degree-0 divisor with ideal M/den, whether it is principal -- and finds the
 * row of the weak Popov form that is one.  Over Q and Q(theta) only.
 *   - None: the keys of a weak Popov form of M modulo one prime of K all
 *     exceed deg den, which proves there is no such v over K
 *     (ff_wpopov_keys_modp, certificate in ff_wpopov.h);
 *   - {i, v}: v is row i of FLINT`PolynomialWeakPopovForm[M, x, shifts] (the
 *     first row with key <= deg den), reconstructed alone from images mod
 *     primes and certified to lie in L(M) with that key
 *     (ff_wpopov_row_modular);
 *   - unevaluated: no conclusion (the caller takes the full form). */
static Expr* builtin_flint_polynomialprincipalrow(Expr* res) {
    if (res->type != EXPR_FUNCTION || res->data.function.arg_count < 4) return NULL;
    Expr** a = res->data.function.args;
    const Expr* sh = a[2];
    if (!pm_is_head(sh, "List")) return NULL;
    PmField F;
    if (!pm_field_init(&F, a[1], a + 4, res->data.function.arg_count - 4, NULL)) return NULL;
    if (F.kind != PM_Q && F.kind != PM_NF) { pm_field_clear(&F); return NULL; }
    Expr* out = NULL;
    PmMat M;
    if (pm_mat_from_expr(&M, a[0], 0, &F)) {
        slong n = M.r;
        int ok = n >= 1 && M.c == n && (slong)sh->data.function.arg_count == n;
        slong* shift = malloc((size_t)(n > 0 ? n : 1) * sizeof(slong));
        slong* keys = malloc((size_t)(n > 0 ? n : 1) * sizeof(slong));
        slong degsum = 0;
        for (slong j = 0; ok && j < n; j++) {
            const Expr* v = sh->data.function.args[j];
            if (v->type != EXPR_INTEGER) ok = 0;
            else shift[j] = (slong)v->data.integer;
        }
        for (slong i = 0; ok && i < n * n; i++)
            if (M.e[i].length > 0) degsum += M.e[i].length - 1;
        slong cap = 4 * (degsum + n) + 200;
        gr_poly_t D; gr_poly_init(D, F.K);
        ok = ok && pm_from_expr(D, a[3], &F) && D->length > 0;
        slong nn = ok ? n * n : 0;
        ff_qtpoly_struct* in = malloc((size_t)(nn > 0 ? nn : 1) * sizeof(ff_qtpoly_struct));
        ff_qtpoly_struct* v = malloc((size_t)(n > 0 ? n : 1) * sizeof(ff_qtpoly_struct));
        for (slong i = 0; i < nn; i++) ff_qtpoly_init(in + i);
        for (slong i = 0; i < n; i++) ff_qtpoly_init(v + i);
        ff_qtpoly_struct dq; ff_qtpoly_init(&dq);
        for (slong i = 0; i < nn && ok; i++) ok = pm_poly_to_qt(in + i, M.e + i, &F);
        ok = ok && pm_poly_to_qt(&dq, D, &F);
        const fmpq_poly_struct* mu = F.kind == PM_NF ? F.mu : NULL;
        slong bound = ok ? D->length - 1 : 0, mink = WORD_MAX, idx = -1;
        ulong p = 0;
        if (ok && ff_wpopov_keys_modp(keys, &p, in, n, shift, cap, &dq, mu)) {
            for (slong i = 0; i < n; i++) if (keys[i] < mink) mink = keys[i];
            if (mink > bound) out = expr_new_symbol(SYM_None);
        }
        if (ok && !out && ff_wpopov_row_modular(v, &idx, in, n, shift, cap, bound, mu, NULL)) {
            Expr** ve = malloc((size_t)n * sizeof(Expr*));
            gr_ptr e = gr_heap_init(F.K);
            gr_poly_t P; gr_poly_init(P, F.K);
            int okc = 1;
            for (slong k = 0; k < n; k++) ve[k] = NULL;
            for (slong k = 0; k < n && okc; k++) {
                int st = gr_poly_zero(P, F.K);
                for (slong d = 0; d < v[k].len && okc; d++) {
                    okc = pm_elem_from_qt(e, v[k].c + d, &F);
                    st |= gr_poly_set_coeff_scalar(P, d, e, F.K);
                }
                okc = okc && st == GR_SUCCESS && (ve[k] = pm_to_expr(P, &F)) != NULL;
            }
            if (okc)
                out = pm_list((Expr*[]){ expr_new_integer((int64_t)idx + 1), pm_list(ve, (size_t)n) }, 2);
            else
                for (slong k = 0; k < n; k++) if (ve[k]) expr_free(ve[k]);
            free(ve);
            gr_poly_clear(P, F.K);
            gr_heap_clear(e, F.K);
        }
        for (slong i = 0; i < nn; i++) ff_qtpoly_clear(in + i);
        for (slong i = 0; i < n; i++) ff_qtpoly_clear(v + i);
        ff_qtpoly_clear(&dq);
        free(in); free(v);
        gr_poly_clear(D, F.K);
        free(shift); free(keys);
        pm_mat_clear(&M, &F);
    }
    pm_field_clear(&F);
    return out;
}

/* FLINT`PolynomialPowerPrincipalRow[M, x, {Nmin, Nmax}, shifts, den, table, opts]:
 * the least N in [Nmin, Nmax] for which the ideal I^N (I = rows(M)/den over
 * the algebra with structure constants `table`, as for "Products") has an
 * element regular at infinity, and that element's row of the weak Popov form
 * of HNF(I^N) -- read from images modulo primes, NOT certified
 * (ff_wpopov_power_row): {N, v} (the element is v/den^N), None when two
 * primes show no such N, unevaluated otherwise.  Over Q and Q(theta). */
static Expr* builtin_flint_polynomialpowerprincipalrow(Expr* res) {
    if (res->type != EXPR_FUNCTION || res->data.function.arg_count < 6) return NULL;
    Expr** a = res->data.function.args;
    const Expr* nr = a[2];
    const Expr* sh = a[3];
    if (!pm_is_head(nr, "List") || nr->data.function.arg_count != 2 ||
        nr->data.function.args[0]->type != EXPR_INTEGER ||
        nr->data.function.args[1]->type != EXPR_INTEGER || !pm_is_head(sh, "List")) return NULL;
    slong Nmin = (slong)nr->data.function.args[0]->data.integer;
    slong Nmax = (slong)nr->data.function.args[1]->data.integer;
    if (Nmin < 2 || Nmax < Nmin || Nmax > 64) return NULL;
    PmField F;
    if (!pm_field_init(&F, a[1], a + 6, res->data.function.arg_count - 6, NULL)) return NULL;
    if (F.kind != PM_Q && F.kind != PM_NF) { pm_field_clear(&F); return NULL; }
    Expr* out = NULL;
    PmMat M;
    if (pm_mat_from_expr(&M, a[0], 0, &F)) {
        slong n = M.r, nn = n * n;
        int ok = n >= 1 && M.c == n && (slong)sh->data.function.arg_count == n;
        slong* shift = malloc((size_t)(n > 0 ? n : 1) * sizeof(slong));
        for (slong j = 0; ok && j < n; j++) {
            const Expr* v = sh->data.function.args[j];
            if (v->type != EXPR_INTEGER) ok = 0;
            else shift[j] = (slong)v->data.integer;
        }
        gr_poly_t D; gr_poly_init(D, F.K);
        ok = ok && pm_from_expr(D, a[4], &F) && D->length > 0;
        slong* off = NULL; PmTerm* T = NULL; slong nt = 0;
        int have_t = ok && pm_parse_table(&off, &T, &nt, a[5], n, &F);
        ok = ok && have_t;
        slong nin = ok ? nn + nt : 0;
        ff_qtpoly_struct* in = malloc((size_t)(nin > 0 ? nin : 1) * sizeof(ff_qtpoly_struct));
        ff_qtpoly_struct* v = malloc((size_t)(n > 0 ? n : 1) * sizeof(ff_qtpoly_struct));
        slong* tk = malloc((size_t)(nt > 0 ? nt : 1) * sizeof(slong));
        for (slong i = 0; i < nin; i++) ff_qtpoly_init(in + i);
        for (slong i = 0; i < n; i++) ff_qtpoly_init(v + i);
        for (slong i = 0; i < nn && ok; i++) ok = pm_poly_to_qt(in + i, M.e + i, &F);
        for (slong q = 0; q < nt && ok; q++) {
            tk[q] = T[q].k;
            ok = pm_poly_to_qt(in + nn + q, &T[q].f, &F);
        }
        /* the cap of the weak Popov reduction: a bound on its steps, for the
         * largest power's degrees */
        slong degsum = 0;
        for (slong i = 0; ok && i < nn; i++) if (M.e[i].length > 0) degsum += M.e[i].length - 1;
        slong cap = 4 * (Nmax * degsum + n) + 200;
        slong Nout = 0;
        if (ok && ff_wpopov_power_row(v, &Nout, in, n, nt, off, tk, Nmin, Nmax, shift, cap,
                                      D->length - 1, F.kind == PM_NF ? F.mu : NULL, NULL)) {
            if (Nout == 0) out = expr_new_symbol(SYM_None);
            else {
                Expr** ve = malloc((size_t)n * sizeof(Expr*));
                gr_ptr e = gr_heap_init(F.K);
                gr_poly_t P; gr_poly_init(P, F.K);
                int okc = 1;
                for (slong k = 0; k < n; k++) ve[k] = NULL;
                for (slong k = 0; k < n && okc; k++) {
                    int st = gr_poly_zero(P, F.K);
                    for (slong d = 0; d < v[k].len && okc; d++) {
                        okc = pm_elem_from_qt(e, v[k].c + d, &F);
                        st |= gr_poly_set_coeff_scalar(P, d, e, F.K);
                    }
                    okc = okc && st == GR_SUCCESS && (ve[k] = pm_to_expr(P, &F)) != NULL;
                }
                if (okc)
                    out = pm_list((Expr*[]){ expr_new_integer((int64_t)Nout), pm_list(ve, (size_t)n) }, 2);
                else
                    for (slong k = 0; k < n; k++) if (ve[k]) expr_free(ve[k]);
                free(ve);
                gr_poly_clear(P, F.K);
                gr_heap_clear(e, F.K);
            }
        }
        for (slong i = 0; i < nin; i++) ff_qtpoly_clear(in + i);
        for (slong i = 0; i < n; i++) ff_qtpoly_clear(v + i);
        free(in); free(v); free(tk);
        if (have_t) pm_table_clear(off, T, nt, &F);
        gr_poly_clear(D, F.K);
        free(shift);
        pm_mat_clear(&M, &F);
    }
    pm_field_clear(&F);
    return out;
}

/* ------------------------------------------------------------------ */
/*  The general-curve record: structure constants, coordinates         */
/* ------------------------------------------------------------------ */

/* A List of polynomials -> n gr_polys (initialised here).  0 when out of
 * scope (the vector is then cleared). */
static int pm_vec_from_expr(gr_poly_struct** out, slong* n, const Expr* v, PmField* F) {
    if (!pm_is_head(v, "List")) return 0;
    slong m = (slong)v->data.function.arg_count;
    gr_poly_struct* p = malloc((size_t)(m > 0 ? m : 1) * sizeof(gr_poly_struct));
    for (slong i = 0; i < m; i++) gr_poly_init(p + i, F->K);
    for (slong i = 0; i < m; i++)
        if (!pm_from_expr(p + i, v->data.function.args[i], F)) {
            for (slong k = 0; k < m; k++) gr_poly_clear(p + k, F->K);
            free(p);
            return 0;
        }
    *out = p; *n = m;
    return 1;
}

static void pm_vec_clear(gr_poly_struct* p, slong n, PmField* F) {
    for (slong i = 0; i < n; i++) gr_poly_clear(p + i, F->K);
    free(p);
}

/* FLINT`PolynomialStructureConstants[R, Winv, gl, L, x, opts]: the structure
 * constants of the integral basis w_i = (Sum_j R[[i, j]] y^(j-1)) / L of the
 * curve g = Sum_j gl[[j]] y^(j-1) = 0 (monic up to a constant: gl[[n+1]] a
 * nonzero element of K), with Winv[[a]] the (polynomial) coordinates of
 * y^(a-1) on the basis.  w_i w_j = R_i R_j / L^2 in the power basis, reduced
 * mod g, times Winv, divided by L^2 exactly: an n x n x n array T with
 * w_i w_j = Sum_k T[[i, j, k]] w_k.  Unevaluated when out of scope or when a
 * division is not exact (then the caller's reference code decides). */
static Expr* builtin_flint_polynomialstructureconstants(Expr* res) {
    if (res->type != EXPR_FUNCTION || res->data.function.arg_count < 5) return NULL;
    Expr** a = res->data.function.args;
    PmField F;
    if (!pm_field_init(&F, a[4], a + 5, res->data.function.arg_count - 5, NULL)) return NULL;
    gr_ctx_struct* K = F.K;
    Expr* out = NULL;
    PmMat R, Wi;
    memset(&R, 0, sizeof R); memset(&Wi, 0, sizeof Wi);
    int haveR = pm_mat_from_expr(&R, a[0], 0, &F);
    int haveW = haveR && pm_mat_from_expr(&Wi, a[1], 0, &F);
    gr_poly_struct* gl = NULL;
    slong ng = 0;
    int haveG = haveW && pm_vec_from_expr(&gl, &ng, a[2], &F);
    gr_poly_t L, L2, q, r, tmp, acc;
    gr_poly_init(L, K); gr_poly_init(L2, K); gr_poly_init(q, K); gr_poly_init(r, K);
    gr_poly_init(tmp, K); gr_poly_init(acc, K);
    int haveL = haveG && pm_from_expr(L, a[3], &F);
    slong n = haveR ? R.r : 0;
    int ok = haveL && n >= 1 && R.c == n && Wi.r == n && Wi.c == n && ng == n + 1 &&
             gl[n].length == 1 && L->length >= 1;
    gr_poly_struct* P = NULL;
    gr_poly_struct* T = NULL;             /* T[(i n + j) n + k] */
    gr_ptr inv = gr_heap_init(K), f = gr_heap_init(K);
    int st = GR_SUCCESS;
    if (ok) {
        st |= gr_inv(inv, gl[n].coeffs, K);
        st |= gr_poly_mul(L2, L, L, K);
        P = malloc((size_t)(2 * n - 1) * sizeof(gr_poly_struct));
        for (slong k = 0; k < 2 * n - 1; k++) gr_poly_init(P + k, K);
        T = malloc((size_t)(n * n * n) * sizeof(gr_poly_struct));
        for (slong k = 0; k < n * n * n; k++) gr_poly_init(T + k, K);
    }
    for (slong i = 0; ok && i < n; i++)
        for (slong j = i; ok && j < n; j++) {
            /* the power-basis product R_i R_j */
            for (slong k = 0; k < 2 * n - 1; k++) {
                st |= gr_poly_zero(P + k, K);
                for (slong u = FLINT_MAX(0, k - n + 1); u <= FLINT_MIN(k, n - 1); u++) {
                    const gr_poly_struct* x1 = PM_AT(&R, i, u);
                    const gr_poly_struct* x2 = PM_AT(&R, j, k - u);
                    if (x1->length == 0 || x2->length == 0) continue;
                    st |= gr_poly_mul(tmp, x1, x2, K);
                    st |= gr_poly_add(P + k, P + k, tmp, K);
                }
            }
            /* reduced mod g: y^k = -(Sum_(u<n) gl_u y^(k-n+u)) / gl_n */
            for (slong k = 2 * n - 2; k >= n; k--) {
                if (P[k].length == 0) continue;
                st |= gr_poly_mul_scalar(acc, P + k, inv, K);
                for (slong u = 0; u < n; u++) {
                    if (gl[u].length == 0) continue;
                    st |= gr_poly_mul(tmp, acc, gl + u, K);
                    st |= gr_poly_sub(P + k - n + u, P + k - n + u, tmp, K);
                }
                st |= gr_poly_zero(P + k, K);
            }
            /* back to the basis, divided by L^2 */
            for (slong k = 0; ok && k < n; k++) {
                st |= gr_poly_zero(acc, K);
                for (slong u = 0; u < n; u++) {
                    if (P[u].length == 0 || PM_AT(&Wi, u, k)->length == 0) continue;
                    st |= gr_poly_mul(tmp, P + u, PM_AT(&Wi, u, k), K);
                    st |= gr_poly_add(acc, acc, tmp, K);
                }
                st |= gr_poly_divrem(q, r, acc, L2, K);
                if (st != GR_SUCCESS || r->length != 0) { ok = 0; break; }
                st |= gr_poly_set(T + (i * n + j) * n + k, q, K);
                st |= gr_poly_set(T + (j * n + i) * n + k, q, K);
            }
            if (st != GR_SUCCESS) ok = 0;
        }
    if (ok) {
        Expr** rows = malloc((size_t)n * sizeof(Expr*));
        for (slong i = 0; ok && i < n; i++) {
            Expr** cols = malloc((size_t)n * sizeof(Expr*));
            for (slong j = 0; j < n; j++) {
                Expr** ks = malloc((size_t)n * sizeof(Expr*));
                for (slong k = 0; k < n; k++) {
                    ks[k] = pm_to_expr(T + (i * n + j) * n + k, &F);
                    if (!ks[k]) { ks[k] = expr_new_integer(0); ok = 0; }
                }
                cols[j] = pm_list(ks, (size_t)n);
                free(ks);
            }
            rows[i] = pm_list(cols, (size_t)n);
            free(cols);
        }
        out = pm_list(rows, (size_t)n);
        free(rows);
        if (!ok) { expr_free(out); out = NULL; }
    }
    if (P) { for (slong k = 0; k < 2 * n - 1; k++) gr_poly_clear(P + k, K); free(P); }
    if (T) { for (slong k = 0; k < n * n * n; k++) gr_poly_clear(T + k, K); free(T); }
    gr_heap_clear(inv, K); gr_heap_clear(f, K);
    gr_poly_clear(L, K); gr_poly_clear(L2, K); gr_poly_clear(q, K); gr_poly_clear(r, K);
    gr_poly_clear(tmp, K); gr_poly_clear(acc, K);
    if (haveG) pm_vec_clear(gl, ng, &F);
    if (haveW) pm_mat_clear(&Wi, &F);
    if (haveR) pm_mat_clear(&R, &F);
    pm_field_clear(&F);
    return out;
}

/* key and leading vector at infinity of a row: key = max_j (deg e_j + s_j)
 * (-1 flag for the zero row), lead[j] the leading coefficient where attained,
 * 0 elsewhere. */
static int pm_row_lead(const gr_poly_struct* row, slong c, const slong* sh, slong* key,
                       gr_ptr lead, PmField* F) {
    int any = 0;
    slong best = 0;
    for (slong j = 0; j < c; j++) {
        if (row[j].length == 0) continue;
        slong k = row[j].length - 1 + sh[j];
        if (!any || k > best) best = k;
        any = 1;
    }
    int st = GR_SUCCESS;
    for (slong j = 0; j < c; j++) {
        gr_ptr e = PM_ENTRY(lead, j, F);
        if (any && row[j].length > 0 && row[j].length - 1 + sh[j] == best)
            st |= gr_set(e, PM_ENTRY(row[j].coeffs, row[j].length - 1, F), F->K);
        else
            st |= gr_zero(e, F->K);
    }
    *key = best;
    return any ? (st == GR_SUCCESS ? 1 : -1) : 0;
}

/* FLINT`PolynomialReducedCoordinates[R, shifts, V, x, opts]: the coordinates
 * over K[x] of the rows of V on the rows of the square matrix R, when R is
 * reduced at infinity for the column shifts (its leading vectors are
 * independent over K).  By the predictable-degree property v = Sum p_i R_i
 * has key max(deg p_i + key_i) and leading vector Sum lc(p_i) N_i over the
 * rows attaining it; the coordinates come by division at infinity:
 * c = N(v) N^(-1), v -= Sum c_i x^(key(v) - key_i) R_i.  Unevaluated when R is
 * not reduced or a row of V is not in the module (the package's
 * reducedCoordinates, Trager CurveGeneral.m, is the reference). */
static Expr* builtin_flint_polynomialreducedcoordinates(Expr* res) {
    if (res->type != EXPR_FUNCTION || res->data.function.arg_count < 4) return NULL;
    Expr** a = res->data.function.args;
    const Expr* sh = a[1];
    if (!pm_is_head(sh, "List")) return NULL;
    PmField F;
    if (!pm_field_init(&F, a[3], a + 4, res->data.function.arg_count - 4, NULL)) return NULL;
    gr_ctx_struct* K = F.K;
    Expr* out = NULL;
    PmMat R, V;
    memset(&R, 0, sizeof R); memset(&V, 0, sizeof V);
    int haveR = pm_mat_from_expr(&R, a[0], 0, &F);
    int haveV = haveR && pm_mat_from_expr(&V, a[2], 0, &F);
    slong n = haveR ? R.r : 0;
    int ok = haveV && R.c == n && V.c == n && (slong)sh->data.function.arg_count == n;
    slong* shift = malloc((size_t)(n > 0 ? n : 1) * sizeof(slong));
    slong* keys = malloc((size_t)(n > 0 ? n : 1) * sizeof(slong));
    for (slong j = 0; ok && j < n; j++) {
        const Expr* s = sh->data.function.args[j];
        if (s->type != EXPR_INTEGER) ok = 0; else shift[j] = (slong)s->data.integer;
    }
    gr_mat_t Nm, Ni;
    gr_ptr lead = gr_heap_init_vec(n > 0 ? n : 1, K);
    gr_ptr cv = gr_heap_init_vec(n > 0 ? n : 1, K);
    gr_ptr tmpc = gr_heap_init(K);
    int mats = ok, haveC = 0;
    if (mats) { gr_mat_init(Nm, n, n, K); gr_mat_init(Ni, n, n, K); }
    int st = GR_SUCCESS;
    for (slong i = 0; ok && i < n; i++) {
        if (pm_row_lead(PM_AT(&R, i, 0), n, shift, keys + i, lead, &F) != 1) { ok = 0; break; }
        for (slong j = 0; j < n; j++) st |= gr_set(gr_mat_entry_ptr(Nm, i, j, K), PM_ENTRY(lead, j, &F), K);
    }
    if (ok && (st != GR_SUCCESS || gr_mat_inv(Ni, Nm, K) != GR_SUCCESS)) ok = 0;
    PmMat C;
    memset(&C, 0, sizeof C);
    if (ok) { pm_mat_init(&C, V.r, n, &F); haveC = 1; }
    gr_poly_t mono, tmp;
    gr_poly_init(mono, K); gr_poly_init(tmp, K);
    for (slong r = 0; ok && r < V.r; r++) {
        gr_poly_struct* v = PM_AT(&V, r, 0);
        slong prev = 0;
        int first = 1;
        for (;;) {
            slong kv;
            int lr = pm_row_lead(v, n, shift, &kv, lead, &F);
            if (lr == 0) break;                         /* v = 0: done */
            if (lr < 0 || (!first && kv >= prev)) { ok = 0; break; }
            first = 0; prev = kv;
            /* c = N(v) . N^(-1) */
            for (slong i = 0; i < n; i++) {
                gr_ptr ci = PM_ENTRY(cv, i, &F);
                st |= gr_zero(ci, K);
                for (slong u = 0; u < n; u++) {
                    st |= gr_mul(tmpc, PM_ENTRY(lead, u, &F), gr_mat_entry_ptr(Ni, u, i, K), K);
                    st |= gr_add(ci, ci, tmpc, K);
                }
            }
            for (slong i = 0; ok && i < n; i++) {
                gr_ptr ci = PM_ENTRY(cv, i, &F);
                if (gr_is_zero(ci, K) == T_TRUE) continue;
                slong s = kv - keys[i];
                if (s < 0) { ok = 0; break; }
                /* p_i += c_i x^s ;  v -= c_i x^s R_i */
                st |= gr_poly_zero(mono, K);
                st |= gr_poly_set_coeff_scalar(mono, s, ci, K);
                st |= gr_poly_add(PM_AT(&C, r, i), PM_AT(&C, r, i), mono, K);
                for (slong j = 0; j < n; j++) {
                    if (PM_AT(&R, i, j)->length == 0) continue;
                    st |= gr_poly_mul(tmp, PM_AT(&R, i, j), mono, K);
                    st |= gr_poly_sub(v + j, v + j, tmp, K);
                }
            }
            if (st != GR_SUCCESS) ok = 0;
            if (!ok) break;
        }
    }
    if (ok) out = pm_mat_to_expr(&C, V.r, &F);
    if (haveC) pm_mat_clear(&C, &F);
    if (mats) { gr_mat_clear(Nm, K); gr_mat_clear(Ni, K); }
    gr_poly_clear(mono, K); gr_poly_clear(tmp, K);
    gr_heap_clear_vec(lead, n > 0 ? n : 1, K);
    gr_heap_clear_vec(cv, n > 0 ? n : 1, K);
    gr_heap_clear(tmpc, K);
    free(shift); free(keys);
    if (haveV) pm_mat_clear(&V, &F);
    if (haveR) pm_mat_clear(&R, &F);
    pm_field_clear(&F);
    return out;
}

/* Clear the denominators of a polynomial matrix over Q: Az = D M with D the
 * lcm of the coefficient denominators. */
static void pm_mat_clear_den_q(fmpz_poly_mat_t Az, fmpz_t D, const PmMat* M, PmField* F) {
    fmpz_one(D);
    for (slong i = 0; i < M->r * M->c; i++) {
        const gr_poly_struct* e = M->e + i;
        for (slong k = 0; k < e->length; k++)
            fmpz_lcm(D, D, fmpq_denref((const fmpq*)PM_ENTRY(e->coeffs, k, F)));
    }
    fmpz_t c;
    fmpz_init(c);
    for (slong i = 0; i < M->r; i++)
        for (slong j = 0; j < M->c; j++) {
            const gr_poly_struct* e = PM_AT(M, i, j);
            fmpz_poly_struct* z = fmpz_poly_mat_entry(Az, i, j);
            fmpz_poly_zero(z);
            for (slong k = 0; k < e->length; k++) {
                const fmpq* q = (const fmpq*)PM_ENTRY(e->coeffs, k, F);
                fmpz_divexact(c, D, fmpq_denref(q));
                fmpz_mul(c, c, fmpq_numref(q));
                fmpz_poly_set_coeff_fmpz(z, k, c);
            }
        }
    fmpz_clear(c);
}

/* FLINT`PolynomialLinearSolve[A, B, x, opts] gives {X, d}: polynomial X and a
 * nonzero polynomial d with A . X == d B, for A square and nonsingular over
 * K[x], K = Q or GF(p), by FLINT's fraction-free solving (fmpz_poly_mat /
 * nmod_poly_mat).  One right-hand side costs a fraction of the adjugate, which
 * Trager's afDivide took (with a separate determinant) to divide two
 * function-field elements: 2 s on an 8 x 8 multiplication matrix whose
 * determinant has degree 216.  Unevaluated when singular or out of scope. */
static Expr* builtin_flint_polynomiallinearsolve(Expr* res) {
    if (res->type != EXPR_FUNCTION || res->data.function.arg_count < 3) return NULL;
    Expr** a = res->data.function.args;
    PmField F;
    if (!pm_field_init(&F, a[2], a + 3, res->data.function.arg_count - 3, NULL)) return NULL;
    Expr* out = NULL;
    if (F.kind != PM_Q && F.kind != PM_GF) { pm_field_clear(&F); return NULL; }
    PmMat A, B;
    memset(&A, 0, sizeof A); memset(&B, 0, sizeof B);
    int haveA = pm_mat_from_expr(&A, a[0], 0, &F);
    int haveB = haveA && pm_mat_from_expr(&B, a[1], 0, &F);
    if (haveB && A.r == A.c && B.r == A.r && A.r >= 1) {
        slong n = A.r, m = B.c;
        PmMat Xm;
        pm_mat_init(&Xm, n, m, &F);
        gr_poly_t d;
        gr_poly_init(d, F.K);
        int ok = 0, st = GR_SUCCESS;
        if (F.kind == PM_Q) {
            fmpz_poly_mat_t Az, Bz, Xz;
            fmpz_poly_mat_init(Az, n, n); fmpz_poly_mat_init(Bz, n, m); fmpz_poly_mat_init(Xz, n, m);
            fmpz_t DA, DB;
            fmpz_init(DA); fmpz_init(DB);
            fmpz_poly_t den;
            fmpz_poly_init(den);
            pm_mat_clear_den_q(Az, DA, &A, &F);
            pm_mat_clear_den_q(Bz, DB, &B, &F);
            /* Az Xz = den Bz  =>  A Xz = (den DB / DA) B */
            if (fmpz_poly_mat_solve(Xz, den, Az, Bz) && !fmpz_poly_is_zero(den)) {
                fmpq_t q;
                fmpq_init(q);
                for (slong i = 0; i < n; i++)
                    for (slong j = 0; j < m; j++) {
                        const fmpz_poly_struct* z = fmpz_poly_mat_entry(Xz, i, j);
                        gr_poly_struct* e = PM_AT(&Xm, i, j);
                        for (slong k = 0; k < z->length; k++)
                            if (!fmpz_is_zero(z->coeffs + k)) {
                                fmpq_set_fmpz(q, z->coeffs + k);
                                st |= gr_poly_set_coeff_scalar(e, k, q, F.K);
                            }
                    }
                for (slong k = 0; k < den->length; k++) {
                    fmpz_mul(fmpq_numref(q), den->coeffs + k, DB);
                    fmpz_set(fmpq_denref(q), DA);
                    fmpq_canonicalise(q);
                    if (!fmpq_is_zero(q)) st |= gr_poly_set_coeff_scalar(d, k, q, F.K);
                }
                fmpq_clear(q);
                ok = st == GR_SUCCESS;
            }
            fmpz_poly_clear(den);
            fmpz_clear(DA); fmpz_clear(DB);
            fmpz_poly_mat_clear(Az); fmpz_poly_mat_clear(Bz); fmpz_poly_mat_clear(Xz);
        } else {
            nmod_poly_mat_t Az, Bz, Xz;
            nmod_poly_mat_init(Az, n, n, F.p); nmod_poly_mat_init(Bz, n, m, F.p); nmod_poly_mat_init(Xz, n, m, F.p);
            nmod_poly_t den;
            nmod_poly_init(den, F.p);
            for (slong i = 0; i < n; i++)
                for (slong j = 0; j < n; j++) {
                    pm_nmod_set_poly(nmod_poly_mat_entry(Az, i, j), PM_AT(&A, i, j), &F);
                }
            for (slong i = 0; i < n; i++)
                for (slong j = 0; j < m; j++) {
                    pm_nmod_set_poly(nmod_poly_mat_entry(Bz, i, j), PM_AT(&B, i, j), &F);
                }
            if (nmod_poly_mat_solve(Xz, den, Az, Bz) && !nmod_poly_is_zero(den)) {
                for (slong i = 0; i < n; i++)
                    for (slong j = 0; j < m; j++)
                        st |= pm_poly_set_nmod(PM_AT(&Xm, i, j), nmod_poly_mat_entry(Xz, i, j), &F);
                st |= pm_poly_set_nmod(d, den, &F);
                ok = st == GR_SUCCESS;
            }
            nmod_poly_clear(den);
            nmod_poly_mat_clear(Az); nmod_poly_mat_clear(Bz); nmod_poly_mat_clear(Xz);
        }
        if (ok) {
            Expr* xe = pm_mat_to_expr(&Xm, n, &F);
            Expr* de = xe ? pm_to_expr(d, &F) : NULL;
            if (xe && de) out = pm_list((Expr*[]){ xe, de }, 2);
            else { if (xe) expr_free(xe); if (de) expr_free(de); }
        }
        gr_poly_clear(d, F.K);
        pm_mat_clear(&Xm, &F);
    }
    if (haveB) pm_mat_clear(&B, &F);
    if (haveA) pm_mat_clear(&A, &F);
    pm_field_clear(&F);
    return out;
}

/* FLINT`PolynomialCharacteristicPolynomial[M, x, opts]: the coefficient list
 * {c_0, ..., c_n} of det(T Id - M) = Sum_k c_k T^k for the square matrix M
 * over K[x] (c_n = 1), by Berkowitz's division-free algorithm over the ring
 * K[x].  Trager's residue norm Norm(Z D' - G) is det(Z D' Id - Mult(G)) =
 * chi(Z D'): the bivariate determinant cost 6 s of a 13 s general-curve
 * integrand (8 x 8). */
static Expr* builtin_flint_polynomialcharacteristicpolynomial(Expr* res) {
    if (res->type != EXPR_FUNCTION || res->data.function.arg_count < 2) return NULL;
    Expr** a = res->data.function.args;
    PmField F;
    if (!pm_field_init(&F, a[1], a + 2, res->data.function.arg_count - 2, NULL)) return NULL;
    Expr* out = NULL;
    PmMat M;
    memset(&M, 0, sizeof M);
    if (pm_mat_from_expr(&M, a[0], 0, &F)) {
        if (M.r == M.c) {
            slong n = M.r;
            gr_ctx_t Rx; gr_ctx_init_gr_poly(Rx, F.K);
            gr_mat_t A; gr_mat_init(A, n, n, Rx);
            gr_poly_t cp; gr_poly_init(cp, Rx);
            int st = GR_SUCCESS;
            for (slong i = 0; i < n; i++)
                for (slong j = 0; j < n; j++)
                    st |= gr_poly_set((gr_poly_struct*)gr_mat_entry_ptr(A, i, j, Rx), PM_AT(&M, i, j), F.K);
            st |= gr_mat_charpoly_berkowitz(cp, A, Rx);
            if (st == GR_SUCCESS && cp->length == n + 1) {
                Expr** cs = malloc((size_t)(n + 1) * sizeof(Expr*));
                int ok = 1;
                for (slong k = 0; k <= n; k++) {
                    cs[k] = pm_to_expr((const gr_poly_struct*)mth_gr_poly_coeff_srcptr(cp, k, Rx), &F);
                    if (!cs[k]) { cs[k] = expr_new_integer(0); ok = 0; }
                }
                out = pm_list(cs, (size_t)(n + 1));
                free(cs);
                if (!ok) { expr_free(out); out = NULL; }
            }
            gr_poly_clear(cp, Rx);
            gr_mat_clear(A, Rx);
            gr_ctx_clear(Rx);
        }
        pm_mat_clear(&M, &F);
    }
    pm_field_clear(&F);
    return out;
}

/* ------------------------------------------------------------------ */
/*  gcd over K[x]: modular over Q(theta)                               */
/* ------------------------------------------------------------------ */

/* The Euclidean gcd over a number field is fraction-based: its remainders'
 * coefficients explode with the field degree (a gcd of a sextic and a degree-36
 * polynomial over a degree-36 field took seconds).  The bridge's certified
 * modular engine (Encarnacion; fb_field_mpoly_gcd) does not, but wants an
 * algebraic INTEGER generator: theta' = d theta with d the lcm of the
 * denominators of mu, whose minimal polynomial d^n mu(T/d) is monic integral.
 * A, B are mapped t -> T/d, the gcd taken in Q[x, T]/(mu_d), and mapped back.
 * Returns 1 with G monic, 0 on decline (the caller falls back). */
static int pm_nf_modular_gcd(gr_poly_t G, const gr_poly_t A, const gr_poly_t B, PmField* F) {
    slong n = F->n;
    fmpz_t d; fmpz_init(d);
    fmpz_one(d);
    for (slong i = 0; i <= n; i++) {
        fmpq_t c; fmpq_init(c);
        fmpq_poly_get_coeff_fmpq(c, F->mu, i);
        fmpz_lcm(d, d, fmpq_denref(c));
        fmpq_clear(c);
    }
    /* mu_d(T) = d^n mu(T/d): coefficient of T^i is c_i d^(n-i) (c_n = 1) */
    Expr** cs = malloc((size_t)(n + 1) * sizeof(Expr*));
    fmpz_t z, dp; fmpz_init(z); fmpz_init(dp);
    fmpq_t c, w; fmpq_init(c); fmpq_init(w);
    int ok = 1;
    for (slong i = 0; i <= n; i++) {
        fmpq_poly_get_coeff_fmpq(c, F->mu, i);
        fmpz_pow_ui(dp, d, (ulong)(n - i));
        fmpq_mul_fmpz(w, c, dp);
        if (!fmpz_is_one(fmpq_denref(w))) ok = 0;
        fmpq_t one; fmpq_init(one); fmpq_set_fmpz(one, fmpq_numref(w));
        cs[i] = fb_fmpq_to_expr(one);
        fmpq_clear(one);
    }
    Expr* mp = expr_new_function(expr_new_symbol(SYM_List), cs, (size_t)(n + 1));
    free(cs);
    const fmpq_mpoly_ctx_struct* ctx2 = fb_ctx_lex(2);    /* gen0 = x, gen1 = T */
    fmpq_mpoly_t M, Am, Bm, Gm;
    fmpq_mpoly_init(M, ctx2); fmpq_mpoly_init(Am, ctx2);
    fmpq_mpoly_init(Bm, ctx2); fmpq_mpoly_init(Gm, ctx2);
    ok = ok && fb_field_build_minpoly(M, mp, ctx2, 2, 1);
    /* K-poly -> Q[x, T]: t^j = T^j / d^j */
    fmpq_poly_t tp; fmpq_poly_init(tp);
    for (int which = 0; ok && which < 2; which++) {
        const gr_poly_struct* P = which ? B : A;
        fmpq_mpoly_struct* Q = which ? Bm : Am;
        ulong ex[2];
        for (slong k = 0; k < P->length; k++) {
            nf_elem_get_fmpq_poly(tp, (const nf_elem_struct*)PM_ENTRY(P->coeffs, k, F), F->nf);
            for (slong j = 0; j < fmpq_poly_length(tp); j++) {
                fmpq_poly_get_coeff_fmpq(c, tp, j);
                if (fmpq_is_zero(c)) continue;
                fmpz_pow_ui(dp, d, (ulong)j);
                fmpq_div_fmpz(w, c, dp);
                ex[0] = (ulong)k; ex[1] = (ulong)j;
                /* pushed, then sorted once: set_coeff re-canonicalised the
                 * rational content on every term (quadratic; 30 of 45 ms on a
                 * degree-26 pair with 3000-digit coefficients) */
                fmpq_mpoly_push_term_fmpq_ui(Q, w, ex, ctx2);
            }
        }
        fmpq_mpoly_sort_terms(Q, ctx2);
        fmpq_mpoly_combine_like_terms(Q, ctx2);
        if (fmpq_mpoly_is_zero(Q, ctx2)) ok = 0;
    }
    ok = ok && fb_field_mpoly_gcd(Gm, Am, Bm, M, ctx2, mp, 1, 1, n);
    if (ok) {
        /* back: T^j = d^j t^j, coefficient of x^k collected per k */
        slong dx = fmpq_mpoly_degree_si(Gm, 0, ctx2);
        fmpq_poly_struct* cf = malloc((size_t)(dx + 1) * sizeof(fmpq_poly_struct));
        for (slong k = 0; k <= dx; k++) fmpq_poly_init(cf + k);
        ulong ex[2];
        for (slong i = 0; i < fmpq_mpoly_length(Gm, ctx2); i++) {
            fmpq_mpoly_get_term_exp_ui(ex, Gm, i, ctx2);
            fmpq_mpoly_get_term_coeff_fmpq(c, Gm, i, ctx2);
            fmpz_pow_ui(dp, d, ex[1]);
            fmpq_mul_fmpz(w, c, dp);
            fmpq_poly_set_coeff_fmpq(cf + ex[0], (slong)ex[1], w);
        }
        int st = gr_poly_zero(G, F->K);
        gr_ptr e = gr_heap_init(F->K);
        for (slong k = 0; k <= dx; k++) {
            if (fmpq_poly_is_zero(cf + k)) continue;
            pm_set_elem(e, cf + k, F);
            st |= gr_poly_set_coeff_scalar(G, k, e, F->K);
        }
        gr_heap_clear(e, F->K);
        for (slong k = 0; k <= dx; k++) fmpq_poly_clear(cf + k);
        free(cf);
        if (G->length > 0) st |= gr_poly_make_monic(G, G, F->K);
        ok = st == GR_SUCCESS && G->length > 0;
    }
    fmpq_poly_clear(tp);
    fmpq_mpoly_clear(M, ctx2); fmpq_mpoly_clear(Am, ctx2);
    fmpq_mpoly_clear(Bm, ctx2); fmpq_mpoly_clear(Gm, ctx2);
    expr_free(mp);
    fmpq_clear(c); fmpq_clear(w); fmpz_clear(z); fmpz_clear(dp); fmpz_clear(d);
    return ok;
}

/* The monic gcd by ff_gcd_modular; 1 with G set, 0 to decline. */
static int pm_try_modular_gcd(gr_poly_t G, const gr_poly_t A, const gr_poly_t B, PmField* F) {
    ff_qtpoly_struct a, b, g;
    ff_qtpoly_init(&a); ff_qtpoly_init(&b); ff_qtpoly_init(&g);
    const fmpq_poly_struct* mu = (F->kind == PM_NF || (F->kind == PM_FN && F->tname)) ? F->mu : NULL;
    int ok = pm_poly_to_qt(&a, A, F) && pm_poly_to_qt(&b, B, F) && ff_gcd_modular(&g, &a, &b, mu, NULL);
    if (ok) {
        gr_ptr e = gr_heap_init(F->K);
        ok = gr_poly_zero(G, F->K) == GR_SUCCESS;
        for (slong d = 0; d < g.len && ok; d++)
            ok = pm_elem_from_qt(e, g.c + d, F) && gr_poly_set_coeff_scalar(G, d, e, F->K) == GR_SUCCESS;
        gr_heap_clear(e, F->K);
    }
    ff_qtpoly_clear(&a); ff_qtpoly_clear(&b); ff_qtpoly_clear(&g);
    return ok;
}

/* FLINT`PolynomialFieldGCD[a, b, x, opts] -> the monic gcd over K[x] (0 when
 * a = b = 0).  Over Q(theta) the certified modular engine when both operands
 * have positive degree; the Euclidean gcd otherwise or on its decline. */
static Expr* builtin_flint_polynomialfieldgcd(Expr* res) {
    if (res->type != EXPR_FUNCTION || res->data.function.arg_count < 3) return NULL;
    Expr** a = res->data.function.args;
    PmField F;
    if (!pm_field_init(&F, a[2], a + 3, res->data.function.arg_count - 3, NULL)) return NULL;
    Expr* out = NULL;
    gr_poly_t A, B, G;
    gr_poly_init(A, F.K); gr_poly_init(B, F.K); gr_poly_init(G, F.K);
    if (pm_from_expr(A, a[0], &F) && pm_from_expr(B, a[1], &F)) {
        int ok = 0;
        /* the certified multi-modular gcd of the ffield driver first (over Q,
         * Q(theta), and parameter-free Q(theta)(p)): its certificate is two
         * exact divisions, where the field engine's was an ideal division
         * (fmpq_mpoly_divrem_ideal, 90% of a degree-48 gcd over Q(Sqrt[2] +
         * Sqrt[3])) */
        if (F.kind != PM_GF && F.kind != PM_FQ && A->length > 1 && B->length > 1)
            ok = pm_try_modular_gcd(G, A, B, &F);
        if (!ok && F.kind == PM_NF && A->length > 1 && B->length > 1)
            ok = pm_nf_modular_gcd(G, A, B, &F);
        if (!ok) {
            ok = gr_poly_gcd(G, A, B, F.K) == GR_SUCCESS;
            if (ok && G->length > 0) ok = gr_poly_make_monic(G, G, F.K) == GR_SUCCESS;
        }
        if (ok) out = pm_to_expr(G, &F);
    }
    gr_poly_clear(A, F.K); gr_poly_clear(B, F.K); gr_poly_clear(G, F.K);
    pm_field_clear(&F);
    return out;
}

/* ------------------------------------------------------------------ */
/*  resultant over K[x]: multimodular over Q(theta)                    */
/* ------------------------------------------------------------------ */

/* The Euclidean resultant over a number field has the fraction growth of the
 * Euclidean gcd (0.64 s for x-degrees 75 and 26 over Q(Sqrt[2]), a 9-leaf
 * result: R5-D04).  Multimodular instead, with a proven stopping bound:
 *   theta' = d theta (d the lcm of mu's denominators) has the monic integral
 *   minimal polynomial mu_d(T) = d^n mu(T/d); A, B are written in T and their
 *   denominators cleared, A' = DA A, B' = DB B in Z[T][x].  The Sylvester
 *   determinant r' = Res(A', B') is in Z[T]/(mu_d) (integer entries, monic
 *   modulus), r' = sum_j c_j T^j with c_j integers, and
 *   Res(A, B) = r' / (DA^deg B DB^deg A).
 *   Bound: at each complex root rho_k of mu_d, |sigma_k(r')| <= H_k =
 *   ||A'(rho_k)||_2^deg B ||B'(rho_k)||_2^deg A (Hadamard on the rows), and
 *   c = V^-1 (sigma_k(r'))_k with V the Vandermonde of the rho_k, so
 *   |c_j| <= sum_k |V^-1_jk| H_k =: C (balls: arb_fmpz_poly_complex_roots,
 *   acb_mat_inv; magnitudes rounded up).
 *   Images: at a prime p where mu_d has n distinct roots and the leading
 *   coefficients of A', B' vanish at none of them, r'(rho) mod p is the
 *   resultant of the images (degrees kept), and r' mod p is the interpolant
 *   of those n values.  CRT (symmetric) until the modulus exceeds 2 C.
 * Returns 1 with r set, 0 to decline (the caller computes it otherwise). */
static int pm_nf_modular_resultant(gr_ptr r, const gr_poly_t A, const gr_poly_t B, PmField* F) {
    slong n = F->n, la = A->length, lb = B->length;
    if (F->kind != PM_NF || n < 1 || la < 2 || lb < 2) return 0;
    int ok = 1;
    fmpz_t d, dp, DA, DB, M, Cb, twoC;
    fmpz_init(d); fmpz_init(dp); fmpz_init(DA); fmpz_init(DB);
    fmpz_init(M); fmpz_init(Cb); fmpz_init(twoC);
    fmpq_t c, w; fmpq_init(c); fmpq_init(w);
    fmpq_poly_t tp; fmpq_poly_init(tp);
    fmpz_poly_t mud; fmpz_poly_init(mud);
    fmpz_one(d);
    for (slong i = 0; i <= n; i++) {
        fmpq_poly_get_coeff_fmpq(c, F->mu, i);
        fmpz_lcm(d, d, fmpq_denref(c));
    }
    for (slong i = 0; i <= n && ok; i++) {          /* mu_d, monic integral */
        fmpq_poly_get_coeff_fmpq(c, F->mu, i);
        fmpz_pow_ui(dp, d, (ulong)(n - i));
        fmpq_mul_fmpz(w, c, dp);
        fmpq_t lc; fmpq_init(lc);
        fmpq_poly_get_coeff_fmpq(lc, F->mu, n);
        fmpq_div(w, w, lc);
        fmpq_clear(lc);
        if (!fmpz_is_one(fmpq_denref(w))) ok = 0;
        else fmpz_poly_set_coeff_fmpz(mud, i, fmpq_numref(w));
    }
    /* A', B': coefficient k of x a polynomial in T over Z */
    fmpz_poly_struct* Ap = malloc((size_t)la * sizeof(fmpz_poly_struct));
    fmpz_poly_struct* Bp = malloc((size_t)lb * sizeof(fmpz_poly_struct));
    fmpq_poly_struct* Aq = malloc((size_t)la * sizeof(fmpq_poly_struct));
    fmpq_poly_struct* Bq = malloc((size_t)lb * sizeof(fmpq_poly_struct));
    for (slong k = 0; k < la; k++) { fmpz_poly_init(Ap + k); fmpq_poly_init(Aq + k); }
    for (slong k = 0; k < lb; k++) { fmpz_poly_init(Bp + k); fmpq_poly_init(Bq + k); }
    for (int which = 0; which < 2 && ok; which++) {
        const gr_poly_struct* P = which ? B : A;
        fmpq_poly_struct* Q = which ? Bq : Aq;
        fmpz_poly_struct* Z = which ? Bp : Ap;
        fmpz* D = which ? DB : DA;
        slong len = which ? lb : la;
        fmpz_one(D);
        for (slong k = 0; k < len; k++) {
            nf_elem_get_fmpq_poly(tp, (const nf_elem_struct*)PM_ENTRY(P->coeffs, k, F), F->nf);
            for (slong j = 0; j < fmpq_poly_length(tp); j++) {   /* t^j = T^j / d^j */
                fmpq_poly_get_coeff_fmpq(c, tp, j);
                fmpz_pow_ui(dp, d, (ulong)j);
                fmpq_div_fmpz(w, c, dp);
                fmpq_poly_set_coeff_fmpq(Q + k, j, w);
            }
            fmpz_lcm(D, D, fmpq_poly_denref(Q + k));
        }
        for (slong k = 0; k < len; k++) {
            fmpq_poly_scalar_mul_fmpz(Q + k, Q + k, D);
            fmpq_poly_get_numerator(Z + k, Q + k);
        }
    }
    /* the bound C on the integer coordinates c_j of r' */
    if (ok) {
        slong prec = 128;
        acb_ptr rho = _acb_vec_init(n);
        arb_fmpz_poly_complex_roots(rho, mud, 0, prec);
        acb_mat_t V, Vi; acb_mat_init(V, n, n); acb_mat_init(Vi, n, n);
        for (slong k = 0; k < n; k++)
            for (slong j = 0; j < n; j++) acb_pow_ui(acb_mat_entry(V, k, j), rho + k, (ulong)j, prec);
        int inv = 0;
        for (int tries = 0; tries < 4 && !(inv = acb_mat_inv(Vi, V, prec)); tries++) {
            prec *= 4;
            arb_fmpz_poly_complex_roots(rho, mud, 0, prec);
            for (slong k = 0; k < n; k++)
                for (slong j = 0; j < n; j++) acb_pow_ui(acb_mat_entry(V, k, j), rho + k, (ulong)j, prec);
        }
        if (!inv) ok = 0;
        mag_t Ctot, Hk, h, e, rk, tm; mag_init(Ctot); mag_init(Hk); mag_init(h); mag_init(e); mag_init(rk); mag_init(tm);
        mag_zero(Ctot);
        for (slong k = 0; k < n && ok; k++) {
            acb_get_mag(rk, rho + k);
            mag_one(Hk);
            for (int which = 0; which < 2; which++) {
                const fmpz_poly_struct* Z = which ? Bp : Ap;
                slong len = which ? lb : la;
                mag_zero(h);                         /* ||P'(rho_k)||_2^2 */
                for (slong i = 0; i < len; i++) {
                    mag_zero(e);                     /* |P'_i(rho_k)| <= sum |z_j| |rho_k|^j */
                    for (slong j = fmpz_poly_length(Z + i) - 1; j >= 0; j--) {
                        mag_mul(e, e, rk);
                        mag_set_fmpz(tm, (Z + i)->coeffs + j);
                        mag_add(e, e, tm);
                    }
                    mag_mul(e, e, e);
                    mag_add(h, h, e);
                }
                mag_sqrt(h, h);
                mag_pow_ui(h, h, (ulong)((which ? la : lb) - 1));
                mag_mul(Hk, Hk, h);
            }
            mag_zero(e);                             /* max_j |V^-1_jk| */
            for (slong j = 0; j < n; j++) { acb_get_mag(tm, acb_mat_entry(Vi, j, k)); mag_max(e, e, tm); }
            mag_mul(Hk, Hk, e);
            mag_add(Ctot, Ctot, Hk);
        }
        if (ok) { mag_get_fmpz(Cb, Ctot); fmpz_mul_2exp(twoC, Cb, 1); fmpz_add_ui(twoC, twoC, 1); }
        mag_clear(Ctot); mag_clear(Hk); mag_clear(h); mag_clear(e); mag_clear(rk); mag_clear(tm);
        acb_mat_clear(V); acb_mat_clear(Vi);
        _acb_vec_clear(rho, n);
    }
    /* images and CRT */
    fmpz_poly_t R; fmpz_poly_init(R);
    fmpz_zero(M);
    if (ok) {
        ulong p = UWORD(1) << (FLINT_BITS - 2);
        nmod_poly_t mp, ap, bp, rp, cp; nmod_poly_factor_t fac;
        ulong* xs = malloc((size_t)n * sizeof(ulong));
        ulong* ys = malloc((size_t)n * sizeof(ulong));
        slong primes = 0, tried = 0;
        while (fmpz_cmp(M, twoC) <= 0 && ok) {
            p = n_nextprime(p, 1);
            if (++tried > 200000) { ok = 0; break; }
            nmod_poly_init(mp, p); nmod_poly_init(ap, p); nmod_poly_init(bp, p);
            nmod_poly_init(rp, p); nmod_poly_init(cp, p);
            nmod_poly_factor_init(fac);
            fmpz_poly_get_nmod_poly(mp, mud);
            nmod_poly_roots(fac, mp, 0);
            int good = fac->num == n;
            for (slong k = 0; k < n && good; k++) {
                /* a root factor is x - rho (monic, degree 1) */
                xs[k] = n_negmod(nmod_poly_get_coeff_ui(fac->p + k, 0), p);
                nmod_poly_zero(ap); nmod_poly_zero(bp);
                for (int which = 0; which < 2; which++) {
                    const fmpz_poly_struct* Z = which ? Bp : Ap;
                    slong len = which ? lb : la;
                    nmod_poly_struct* T = which ? bp : ap;
                    for (slong i = 0; i < len; i++) {
                        fmpz_poly_get_nmod_poly(cp, Z + i);
                        nmod_poly_set_coeff_ui(T, i, nmod_poly_evaluate_nmod(cp, xs[k]));
                    }
                }
                if (nmod_poly_length(ap) != la || nmod_poly_length(bp) != lb) good = 0;
                else ys[k] = nmod_poly_resultant(ap, bp);
            }
            if (good) {
                nmod_poly_interpolate_nmod_vec(rp, xs, ys, n);
                if (fmpz_is_zero(M)) { fmpz_poly_set_nmod_poly(R, rp); fmpz_set_ui(M, p); }
                else { fmpz_poly_CRT_ui(R, R, M, rp, 1); fmpz_mul_ui(M, M, p); }
                primes++;
            }
            nmod_poly_factor_clear(fac);
            nmod_poly_clear(mp); nmod_poly_clear(ap); nmod_poly_clear(bp);
            nmod_poly_clear(rp); nmod_poly_clear(cp);
        }
        free(xs); free(ys);
        (void)primes;
    }
    if (ok) {
        /* Res(A, B) = r'(d t) / (DA^(lb-1) DB^(la-1)) */
        fmpz_t den; fmpz_init(den);
        fmpz_pow_ui(den, DA, (ulong)(lb - 1));
        fmpz_pow_ui(dp, DB, (ulong)(la - 1));
        fmpz_mul(den, den, dp);
        fmpq_poly_zero(tp);
        for (slong j = 0; j < fmpz_poly_length(R); j++) {
            fmpz_pow_ui(dp, d, (ulong)j);
            fmpq_set_fmpz_frac(w, (R->coeffs + j), den);
            fmpq_mul_fmpz(w, w, dp);
            fmpq_poly_set_coeff_fmpq(tp, j, w);
        }
        ok = pm_set_elem(r, tp, F);
        fmpz_clear(den);
    }
    fmpz_poly_clear(R);
    for (slong k = 0; k < la; k++) { fmpz_poly_clear(Ap + k); fmpq_poly_clear(Aq + k); }
    for (slong k = 0; k < lb; k++) { fmpz_poly_clear(Bp + k); fmpq_poly_clear(Bq + k); }
    free(Ap); free(Bp); free(Aq); free(Bq);
    fmpz_poly_clear(mud); fmpq_poly_clear(tp);
    fmpq_clear(c); fmpq_clear(w);
    fmpz_clear(d); fmpz_clear(dp); fmpz_clear(DA); fmpz_clear(DB);
    fmpz_clear(M); fmpz_clear(Cb); fmpz_clear(twoC);
    return ok;
}

/* FLINT`PolynomialFieldResultant[a, b, x, opts] gives the resultant of a and b
 * in K[x] (an element of K), K and opts as for FLINT`PolynomialFieldGCD.  WHY:
 * the Trager residue polynomial over a number field (residueResultantInterpolate,
 * src/internal/trager/GeneralPipeline.m) is a product of univariate resultants
 * over Q(theta); spelled as a resultant in Q[t, x] reduced modulo mu, one of
 * x-degrees 75 and 26 over Q(Sqrt[2]) cost 2.4 s (R5-D04).  Here the field is
 * native: over Q(theta) multimodular with a proven bound
 * (pm_nf_modular_resultant), else gr_poly_resultant.  The
 * resultant of a zero polynomial is 0; unevaluated when out of scope. */
static Expr* builtin_flint_polynomialfieldresultant(Expr* res) {
    if (res->type != EXPR_FUNCTION || res->data.function.arg_count < 3) return NULL;
    Expr** a = res->data.function.args;
    PmField F;
    if (!pm_field_init(&F, a[2], a + 3, res->data.function.arg_count - 3, NULL)) return NULL;
    Expr* out = NULL;
    gr_poly_t A, B, R;
    gr_poly_init(A, F.K); gr_poly_init(B, F.K); gr_poly_init(R, F.K);
    if (pm_from_expr(A, a[0], &F) && pm_from_expr(B, a[1], &F)) {
        if (A->length == 0 || B->length == 0) {
            out = expr_new_integer(0);
        } else {
            gr_ptr r = gr_heap_init(F.K);
            if ((pm_nf_modular_resultant(r, A, B, &F) ||
                 gr_poly_resultant(r, A, B, F.K) == GR_SUCCESS) &&
                gr_poly_set_scalar(R, r, F.K) == GR_SUCCESS)
                out = pm_to_expr(R, &F);
            gr_heap_clear(r, F.K);
        }
    }
    gr_poly_clear(A, F.K); gr_poly_clear(B, F.K); gr_poly_clear(R, F.K);
    pm_field_clear(&F);
    return out;
}

/* FLINT`FieldRowReduce[A, x, opts] gives {R, pivots}: R the reduced row
 * echelon form of the scalar matrix A over the field K (rows, zero rows last;
 * the same number of rows as A) and pivots the 1-based pivot columns.  K and
 * opts as for FLINT`PolynomialHermiteForm (x names no variable of A; it is the
 * polynomial variable of the shared field parser).  The reduced row echelon
 * form is unique, so R is identically the form of the package's kRowEchelon
 * (src/internal/trager/Field.m).  WHY: Round 2's idealiser kernels over
 * Q(params)[t]/(q) (ParamBasis.m) ran the elimination in the package at
 * ~30 ms per field operation -- 83 of the 85 s of the integral basis of
 * 1/((x - c) Sqrt[a + Sqrt[x^3 + b]]) (TRAGER_PARAMETERS section 28).  Here
 * it runs on the ffield ring (gr_mat_rref_fflu).  Unevaluated when an entry is
 * not a constant of K or FLINT reports a failure. */
static Expr* builtin_flint_fieldrowreduce(Expr* res) {
    if (res->type != EXPR_FUNCTION || res->data.function.arg_count < 2) return NULL;
    Expr** a = res->data.function.args;
    if (a[1]->type != EXPR_SYMBOL) return NULL;
    PmField F;
    if (!pm_field_init(&F, a[1], a + 2, res->data.function.arg_count - 2, NULL)) return NULL;
    Expr* out = NULL;
    PmMat A;
    memset(&A, 0, sizeof A);
    if (!pm_mat_from_expr(&A, a[0], 0, &F)) { pm_field_clear(&F); return NULL; }
    slong m = A.r, n = A.c;
    int ok = 1;
    for (slong i = 0; ok && i < m * n; i++)
        if (A.e[i].length > 1) ok = 0;          /* an entry that involves x */
    if (ok) {
        gr_mat_t M, R;
        gr_mat_init(M, m, n, F.K);
        gr_mat_init(R, m, n, F.K);
        int st = GR_SUCCESS;
        for (slong i = 0; i < m; i++)
            for (slong j = 0; j < n; j++) {
                const gr_poly_struct* e = PM_AT(&A, i, j);
                if (e->length == 1) st |= gr_set(gr_mat_entry_ptr(M, i, j, F.K), e->coeffs, F.K);
                else st |= gr_zero(gr_mat_entry_ptr(M, i, j, F.K), F.K);
            }
        slong rank = 0;
        /* fraction-free elimination: over Q(p)[t]/(mu) every division is a
         * gcd of multivariate polynomials, and FFLU defers them to the end
         * (13.2 s -> 1.5 s on the Round 2 systems of mp-05/abc against the
         * default LU); the reduced form is unique either way */
        if (st == GR_SUCCESS) st = gr_mat_rref_fflu(&rank, R, M, F.K);
        if (st == GR_SUCCESS) {
            Expr** rows = malloc((size_t)m * sizeof(Expr*));
            Expr** piv = malloc((size_t)(rank > 0 ? rank : 1) * sizeof(Expr*));
            slong np = 0;
            gr_poly_t c;
            gr_poly_init(c, F.K);
            for (slong i = 0; ok && i < m; i++) {
                Expr** row = malloc((size_t)n * sizeof(Expr*));
                int found = 0;
                for (slong j = 0; j < n; j++) {
                    gr_srcptr v = gr_mat_entry_srcptr(R, i, j, F.K);
                    if (!found && gr_is_zero(v, F.K) != T_TRUE) {
                        found = 1;
                        if (np < rank) piv[np++] = expr_new_integer((int64_t)(j + 1));
                    }
                    st |= gr_poly_set_scalar(c, v, F.K);
                    row[j] = st == GR_SUCCESS ? pm_to_expr(c, &F) : NULL;
                    if (!row[j]) {
                        for (slong k = 0; k < j; k++) expr_free(row[k]);
                        free(row); row = NULL; ok = 0; break;
                    }
                }
                if (row) { rows[i] = pm_list(row, (size_t)n); free(row); }
                else { for (slong k = 0; k < i; k++) expr_free(rows[k]); }
            }
            gr_poly_clear(c, F.K);
            if (ok && np == rank) {
                Expr* re = pm_list(rows, (size_t)m);
                Expr* pe = pm_list(piv, (size_t)np);
                out = pm_list((Expr*[]){ re, pe }, 2);
            } else {
                if (ok) for (slong i = 0; i < m; i++) expr_free(rows[i]);
                for (slong k = 0; k < np; k++) expr_free(piv[k]);
            }
            free(rows); free(piv);
        }
        gr_mat_clear(R, F.K);
        gr_mat_clear(M, F.K);
    }
    pm_mat_clear(&A, &F);
    pm_field_clear(&F);
    return out;
}

static void pm_cleanup(void) {
    if (g_pm_irred_ready) { fmpq_poly_clear(g_pm_irred_mu); g_pm_irred_ready = 0; }
}

void flint_polymat_init(void) {
    atexit(pm_cleanup);
    flint_ffreduce_init();

    symtab_add_builtin(SYM_FLINT_PolynomialHermiteForm, builtin_flint_polynomialhermiteform);
    symtab_get_def(SYM_FLINT_PolynomialHermiteForm)->attributes |= ATTR_PROTECTED;
    symtab_set_docstring(SYM_FLINT_PolynomialHermiteForm,
        "FLINT`PolynomialHermiteForm[m, x, opts] gives the Hermite normal form of "
        "the module over K[x] spanned by the rows of the polynomial matrix m: "
        "upper triangular, monic pivots, entries above each pivot of lower "
        "degree, zero rows dropped (the module must have full column rank). "
        "K is Q, GF(p) with Modulus -> p, or Q[t]/(mu) with Extension -> {t, mu}; "
        "\"DeterminantMultiple\" -> D (a multiple of the determinant of the "
        "module) reduces entries modulo D during the elimination; \"Products\" -> "
        "{gens, table} takes the module spanned by the products of the rows with "
        "gens in the algebra with basis w_0..w_(m-1) and w_i w_j = f w_k "
        "(table[[i+1, j+1]] = {k, f}); \"Denominator\" -> den gives {H, den'} "
        "for the module m/den in lowest terms (factors of den, over the prime "
        "field, dividing every entry removed). Computed via FLINT gr_poly. "
        "Returns unevaluated if out of scope.");

    symtab_add_builtin(SYM_FLINT_PolynomialPowerPrincipalRow, builtin_flint_polynomialpowerprincipalrow);
    symtab_get_def(SYM_FLINT_PolynomialPowerPrincipalRow)->attributes |= ATTR_PROTECTED;
    symtab_set_docstring(SYM_FLINT_PolynomialPowerPrincipalRow,
        "FLINT`PolynomialPowerPrincipalRow[m, x, {nmin, nmax}, shifts, den, table, opts] is "
        "{n, v}: the least n in nmin..nmax for which the ideal I^n, I = rows(m)/den in the "
        "algebra with structure constants table (as for \"Products\"), has an element "
        "regular at infinity, and the row v of the weak Popov form of its Hermite form "
        "that is one (the element v/den^n), computed from images modulo primes and NOT "
        "certified; None when two primes show no such n; unevaluated otherwise. "
        "Over Q and Q(theta) (Extension -> {t, mu}).");
    symtab_add_builtin(SYM_FLINT_PolynomialPrincipalRow, builtin_flint_polynomialprincipalrow);
    symtab_get_def(SYM_FLINT_PolynomialPrincipalRow)->attributes |= ATTR_PROTECTED;
    symtab_set_docstring(SYM_FLINT_PolynomialPrincipalRow,
        "FLINT`PolynomialPrincipalRow[m, x, shifts, den, opts] decides, for the square "
        "upper triangular m over K[x] (K = Q, or Q(theta) by Extension -> {t, mu}), "
        "whether its row module has a nonzero v with deg v_j + shifts[[j]] <= deg den: "
        "None when a reduction modulo one prime of K proves there is none, {i, v} with "
        "v row i of FLINT`PolynomialWeakPopovForm[m, x, shifts] (the first such row, "
        "reconstructed alone by the certified multi-modular kernel), unevaluated when "
        "neither applies.");
    symtab_add_builtin(SYM_FLINT_PolynomialWeakPopovForm, builtin_flint_polynomialweakpopovform);
    symtab_get_def(SYM_FLINT_PolynomialWeakPopovForm)->attributes |= ATTR_PROTECTED;
    symtab_set_docstring(SYM_FLINT_PolynomialWeakPopovForm,
        "FLINT`PolynomialWeakPopovForm[m, x, shifts, opts] reduces the rows of "
        "the polynomial matrix m over K[x] (same module) until their leading "
        "columns are distinct: the leading column of a row maximises "
        "k deg(e_j) + shifts[[j]], k given by \"DegreeScale\" -> k (default 1), "
        "and two rows with the same leading column are reduced by cancelling the "
        "leading term of the one of greater key against x^s times the other. "
        "K and the field opts as for FLINT`PolynomialHermiteForm. Over Q and "
        "Q(theta), with \"Modular\" -> True, a square upper triangular m (a Hermite form) "
        "and \"DegreeScale\" -> 1 is reduced by the certified multi-modular kernel "
        "(the same form, from images mod primes; default False: the direct reduction). "
        "Computed via FLINT gr_poly. Returns unevaluated if out of scope.");

    symtab_add_builtin(SYM_FLINT_PolynomialDetAdjugate, builtin_flint_polynomialdetadjugate);
    symtab_get_def(SYM_FLINT_PolynomialDetAdjugate)->attributes |= ATTR_PROTECTED;
    symtab_set_docstring(SYM_FLINT_PolynomialDetAdjugate,
        "FLINT`PolynomialDetAdjugate[m, x, opts] gives {det, adj} for the square "
        "polynomial matrix m over K[x]: its determinant and its adjugate, with "
        "adj . m == det IdentityMatrix. K and the field opts as for "
        "FLINT`PolynomialHermiteForm, and \"Products\" -> {gens, table} as there "
        "(m replaced by the products of its rows with gens). Computed via FLINT "
        "gr_mat. Returns unevaluated if out of scope.");

    symtab_add_builtin(SYM_FLINT_PolynomialQuotientRemainder,
                       builtin_flint_polynomialquotientremainder);
    symtab_get_def(SYM_FLINT_PolynomialQuotientRemainder)->attributes |= ATTR_PROTECTED;
    symtab_set_docstring(SYM_FLINT_PolynomialQuotientRemainder,
        "FLINT`PolynomialQuotientRemainder[a, b, x, opts] gives {q, r} with "
        "a == q b + r and deg r < deg b, over K[x]: K is Q, GF(p) with "
        "Modulus -> p, or Q[t]/(mu) with Extension -> {t, mu} (coefficients "
        "polynomials in t, reduced modulo mu). Computed via FLINT gr_poly. "
        "Returns unevaluated if out of scope.");

    symtab_add_builtin(SYM_FLINT_PolynomialStructureConstants, builtin_flint_polynomialstructureconstants);
    symtab_get_def(SYM_FLINT_PolynomialStructureConstants)->attributes |= ATTR_PROTECTED;
    symtab_set_docstring(SYM_FLINT_PolynomialStructureConstants,
        "FLINT`PolynomialStructureConstants[R, Winv, gl, L, x, opts] gives the "
        "structure constants T of the basis w_i = Sum_j R[[i, j]] y^(j-1) / L of "
        "the curve Sum_j gl[[j]] y^(j-1) = 0 (gl[[-1]] a nonzero constant), with "
        "Winv[[a]] the polynomial coordinates of y^(a-1) on the basis: "
        "w_i w_j = Sum_k T[[i, j, k]] w_k, the T polynomials in x. K and the "
        "field opts as for FLINT`PolynomialHermiteForm. Computed via FLINT "
        "gr_poly. Returns unevaluated if out of scope or not integral.");

    symtab_add_builtin(SYM_FLINT_PolynomialReducedCoordinates, builtin_flint_polynomialreducedcoordinates);
    symtab_get_def(SYM_FLINT_PolynomialReducedCoordinates)->attributes |= ATTR_PROTECTED;
    symtab_set_docstring(SYM_FLINT_PolynomialReducedCoordinates,
        "FLINT`PolynomialReducedCoordinates[R, shifts, V, x, opts] gives the "
        "coordinates over K[x] of the rows of V on the rows of the square "
        "polynomial matrix R, R reduced at infinity for the column shifts (the "
        "leading coefficient vectors of its rows, at the greatest "
        "deg + shift, independent over K), by division at infinity. K and the "
        "field opts as for FLINT`PolynomialHermiteForm. Returns unevaluated if "
        "R is not reduced or a row of V is not in its row module.");

    symtab_add_builtin(SYM_FLINT_PolynomialCharacteristicPolynomial, builtin_flint_polynomialcharacteristicpolynomial);
    symtab_get_def(SYM_FLINT_PolynomialCharacteristicPolynomial)->attributes |= ATTR_PROTECTED;
    symtab_set_docstring(SYM_FLINT_PolynomialCharacteristicPolynomial,
        "FLINT`PolynomialCharacteristicPolynomial[m, x, opts] gives the "
        "coefficient list {c_0, ..., c_n} of det(T IdentityMatrix[n] - m) = "
        "Sum_k c_k T^k for the square polynomial matrix m over K[x], by "
        "Berkowitz's division-free algorithm. K and the field opts as for "
        "FLINT`PolynomialHermiteForm. Returns unevaluated if out of scope.");

    symtab_add_builtin(SYM_FLINT_PolynomialLinearSolve, builtin_flint_polynomiallinearsolve);
    symtab_get_def(SYM_FLINT_PolynomialLinearSolve)->attributes |= ATTR_PROTECTED;
    symtab_set_docstring(SYM_FLINT_PolynomialLinearSolve,
        "FLINT`PolynomialLinearSolve[a, b, x, opts] gives {X, d} with "
        "a . X == d b, X a polynomial matrix and d a nonzero polynomial, for "
        "the square nonsingular polynomial matrix a over K[x], K = Q or GF(p) "
        "(Modulus -> p), by fraction-free solving. Returns unevaluated if a is "
        "singular or out of scope.");

    symtab_add_builtin(SYM_FLINT_FieldRowReduce, builtin_flint_fieldrowreduce);
    symtab_get_def(SYM_FLINT_FieldRowReduce)->attributes |= ATTR_PROTECTED;
    symtab_set_docstring(SYM_FLINT_FieldRowReduce,
        "FLINT`FieldRowReduce[a, x, opts] gives {r, pivots}: r the reduced row "
        "echelon form of the scalar matrix a over the field K (zero rows last) "
        "and pivots its 1-based pivot columns. K and opts as for "
        "FLINT`PolynomialHermiteForm, including \"Parameters\" -> {p1, ...} "
        "for Q(p1, ...)[t]/(mu); x names no variable of a. Computed via FLINT "
        "gr_mat_rref_fflu. Returns unevaluated if out of scope.");

    symtab_add_builtin(SYM_FLINT_PolynomialFieldGCD, builtin_flint_polynomialfieldgcd);
    symtab_get_def(SYM_FLINT_PolynomialFieldGCD)->attributes |= ATTR_PROTECTED;
    symtab_set_docstring(SYM_FLINT_PolynomialFieldGCD,
        "FLINT`PolynomialFieldGCD[a, b, x, opts] gives the monic greatest common "
        "divisor of a and b over K[x]. K and opts as for "
        "FLINT`PolynomialQuotientRemainder; over Q[t]/(mu) the certified modular "
        "algorithm is used (no coefficient growth with the field degree). "
        "Computed via FLINT. Returns unevaluated if out of scope.");

    symtab_add_builtin(SYM_FLINT_PolynomialFieldResultant, builtin_flint_polynomialfieldresultant);
    symtab_get_def(SYM_FLINT_PolynomialFieldResultant)->attributes |= ATTR_PROTECTED;
    symtab_set_docstring(SYM_FLINT_PolynomialFieldResultant,
        "FLINT`PolynomialFieldResultant[a, b, x, opts] gives the resultant of a and "
        "b in K[x], an element of K. K and opts as for "
        "FLINT`PolynomialQuotientRemainder (Q, GF(p) with Modulus -> p, Q[t]/(mu) "
        "with Extension -> {t, mu}). 0 when a or b is 0. Computed via FLINT "
        "gr_poly_resultant. Returns unevaluated if out of scope.");

    symtab_add_builtin(SYM_FLINT_PolynomialExtendedGCD, builtin_flint_polynomialextendedgcd);
    symtab_get_def(SYM_FLINT_PolynomialExtendedGCD)->attributes |= ATTR_PROTECTED;
    symtab_set_docstring(SYM_FLINT_PolynomialExtendedGCD,
        "FLINT`PolynomialExtendedGCD[a, b, x, opts] gives {g, {s, t}} with g the "
        "monic greatest common divisor of a and b over K[x] and s a + t b == g. "
        "K and opts as for FLINT`PolynomialQuotientRemainder. Computed via FLINT "
        "gr_poly. Returns unevaluated if out of scope.");
}

#else /* !USE_FLINT */

void flint_polymat_init(void) { flint_ffreduce_init(); }

#endif /* USE_FLINT */
