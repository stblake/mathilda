/*
 * nsolve_system.c — numerical solver for zero-dimensional polynomial systems.
 *
 * Implements nsolve_polynomial_system() (see nsolve_system.h) for systems
 * f_1 == ... == f_m == 0 in variables x_1..x_n.  Three engines, chosen by the
 * structure of the system (not by its size):
 *
 *   Total-degree homotopy (square systems with no solutions at infinity).
 *      When the top-degree forms of f_1..f_n have only the trivial common
 *      zero, Bezout's theorem says the system has exactly prod deg f_i
 *      solutions counted with multiplicity, all finite.  That is checked
 *      exactly and cheaply: a Gröbner basis of the top forms modulo one large
 *      prime is zero-dimensional (a zero resultant over Q stays zero mod p,
 *      so the test never passes wrongly).  Then every path of the gamma-trick
 *      homotopy  H = (1-t) gamma (x_i^d_i - 1) + t f  ends at a finite
 *      solution, and the tracker (double precision, RK4 predictor, Newton
 *      corrector, adaptive step) needs no Gröbner basis and no exact
 *      arithmetic at all.  The answer is complete when the distinct verified
 *      endpoints number prod deg f_i; anything short (a path that jumped or
 *      failed, a multiple root) hands over to the eigenvalue engine.  Katsura
 *      and dense random systems are of this kind; their Gröbner bases over Q
 *      carry coefficients of hundreds to thousands of digits.
 *
 *   Polyhedral (BKK) homotopy (nsolve_polyhedral.c), square systems with
 *      solutions at infinity whose mixed volume is below the Bezout number
 *      (eco-n, cyclic-n, sparse systems): one path per unit of mixed
 *      volume, complete when that many distinct roots verify; any shortfall
 *      goes on to the eigenvalue engine.
 *
 *   Eigenvalue / multiplication-matrix method (Möller–Stetter), every other
 *      zero-dimensional system, and every shortfall of the homotopies.  The
 *      certified reduced DRL basis over Q gives
 *      the quotient ring A = Q[x]/I, a d-dimensional vector space on the
 *      standard monomials B.  For a generic linear form l the map
 *      M_l : g -> l g mod I has eigenvalues l(p) over the solutions p and
 *      eigenvectors from which each coordinate is read off.  The
 *      multiplication matrices are built in floating point (double for the
 *      LAPACK attempt, MPFR for the rescue attempts) by the border recursion
 *      NF(x_w m'') = sum_j a_j NF(x_w b_j) (nsys_nf_*), not by exact normal
 *      forms over Q, which were most of the cost of a solve.  Every
 *      eigenvector seed is polished by Newton on the original system and
 *      verified by its relative residual; seeds from several random linear
 *      forms are merged until the count reaches d.
 *
 * A positive-dimensional system is reported through *dim_out so the caller
 * can slice it (NSolve::infsolns).  The caller (nsolve.c) selects the
 * elimination / triangular method separately (Method -> "Symbolic"); see
 * nsolve_system_eliminate().
 *
 * Long loops poll TimeConstrained (tc_deadline_passed) under AbortProtect and
 * return cleanly; nothing is capped by size.
 *
 * Memory: returns a freshly owned List of rule-lists  {{x->r, ...}, ...},
 * or NULL when the system is outside the supported envelope (not a numeric
 * polynomial system, positive-dimensional, or the engines could not finish),
 * so the caller can fall back or leave NSolve unevaluated.
 */

#include "nsolve_system.h"

#include <stdbool.h>
#include <stddef.h>
#include <stdint.h>
#include <stdlib.h>
#include <string.h>
#include <stdio.h>
#include <math.h>
#ifndef M_PI
#define M_PI 3.14159265358979323846
#endif

#include <gmp.h>
#ifdef USE_MPFR
#include <mpfr.h>
#endif

#include "expr.h"
#include "eval.h"
#include "core.h"             /* tc_deadline_passed, tc_note_deadline */
#include "funcprog.h"         /* abort_protect_push / pop */
#include "sym_names.h"
#include "numeric.h"
#include "numeric_complex.h"
#include "arithmetic.h"
#include "poly/groebner.h"
#include "poly/gb_flint.h"    /* gb_flint_quotient, gb_flint_buchberger_mod */
#include "poly/poly.h"        /* is_polynomial, get_degree_poly */
#include "linalg/eigen.h"
#include "linalg/lapack.h"    /* mat_lapack_dgeev: double eigenvector seeds */
#include "nroots.h"           /* builtin_nroots */
#include "nsolve_polyhedral.h" /* nsph_solve: the polyhedral homotopy */

#ifdef USE_MPFR
/* Total degree (max over terms of the exponent sum) of a GBPoly. */
static int gbpoly_total_degree(const GBPoly* p) {
    int best = 0;
    for (size_t t = 0; t < p->n_terms; t++) {
        const int* e = p->exps + t * (size_t)p->n_vars;
        int s = 0;
        for (int k = 0; k < p->n_vars; k++) s += e[k];
        if (s > best) best = s;
    }
    return best;
}
#endif

/* ================================================================== *
 *  Monomial helpers (exponent vectors are int[nvar]).
 * ================================================================== */

/* These monomial helpers serve only the MPFR polynomial-system solver below, so
 * they are compiled with MPFR only; otherwise they are unused
 * (-Werror=unused-function). */
#ifdef USE_MPFR
/* A hash table of exponent vectors: the standard monomials, the leading
 * monomials of the basis, and the memoised border normal forms are all looked
 * up by exponent (a linear scan of a 924-monomial staircase per lookup was the
 * shape of the old code). */
typedef struct { int nv, n, cap, tcap; int* ex; int* tab; } MonoTab;

static uint64_t mono_hash(const int* e, int nv) {
    uint64_t h = UINT64_C(1469598103934665603);
    for (int k = 0; k < nv; k++) h = (h ^ (uint64_t)(uint32_t)e[k]) * UINT64_C(1099511628211);
    return h;
}
static void mt_init(MonoTab* T, int nv) {
    memset(T, 0, sizeof *T);
    T->nv = nv; T->tcap = 64;
    T->tab = (int*)calloc((size_t)T->tcap, sizeof(int));
}
static void mt_clear(MonoTab* T) { free(T->ex); free(T->tab); memset(T, 0, sizeof *T); }
static int mt_find(const MonoTab* T, const int* e) {
    size_t m = (size_t)T->tcap - 1, h = (size_t)mono_hash(e, T->nv) & m;
    while (T->tab[h]) {
        int k = T->tab[h] - 1;
        if (memcmp(T->ex + (size_t)k * T->nv, e, sizeof(int) * (size_t)T->nv) == 0) return k;
        h = (h + 1) & m;
    }
    return -1;
}
static void mt_slot(MonoTab* T, int k) {
    size_t m = (size_t)T->tcap - 1;
    size_t h = (size_t)mono_hash(T->ex + (size_t)k * T->nv, T->nv) & m;
    while (T->tab[h]) h = (h + 1) & m;
    T->tab[h] = k + 1;
}
/* Index of e, inserting it when absent. */
static int mt_add(MonoTab* T, const int* e) {
    int k = mt_find(T, e);
    if (k >= 0) return k;
    if (T->n == T->cap) {
        T->cap = T->cap ? 2 * T->cap : 64;
        T->ex = (int*)realloc(T->ex, sizeof(int) * (size_t)T->cap * (size_t)T->nv);
    }
    memcpy(T->ex + (size_t)T->n * T->nv, e, sizeof(int) * (size_t)T->nv);
    k = T->n++;
    if (2 * T->n > T->tcap) {
        free(T->tab);
        T->tcap *= 2;
        T->tab = (int*)calloc((size_t)T->tcap, sizeof(int));
        for (int i = 0; i < T->n; i++) mt_slot(T, i);
    } else {
        mt_slot(T, k);
    }
    return k;
}

/* The dimension of K[x]/<lms> for a monomial ideal (nl generators of nv
 * exponents): the largest set U of variables with no generator supported
 * inside U (depth-first, pruned).  Used when the FLINT route is unavailable;
 * gb_flint_quotient reports the same number itself. */
static int mono_dim_rec(const int* lms, int nl, int nv, int v, char* inU, int size, int best) {
    if (size + (nv - v) <= best) return best;
    if (v == nv) return size;
    inU[v] = 1;
    bool ok = true;
    for (int i = 0; i < nl && ok; i++) {
        const int* l = lms + (size_t)i * nv;
        if (!l[v]) continue;
        bool inside = true;
        for (int w = 0; w < nv && inside; w++)
            if (l[w] && (w > v || !inU[w])) inside = false;
        if (inside) ok = false;
    }
    if (ok) best = mono_dim_rec(lms, nl, nv, v + 1, inU, size + 1, best);
    inU[v] = 0;
    return mono_dim_rec(lms, nl, nv, v + 1, inU, size, best);
}
#endif

/* ================================================================== *
 *  Verification: max |f_i(point)| over the residual polynomials.
 *  `vals` holds the candidate coordinates (ncpx, length nvar).  Uses the
 *  evaluation engine (ReplaceAll + numericalize), returning the residual
 *  magnitude as a double (verification only — precision is not critical).
 * ================================================================== */

static double value_magnitude(const Expr* e) {
    if (!e) return INFINITY;
    if (e->type == EXPR_INTEGER) return fabs((double)e->data.integer);
    if (e->type == EXPR_REAL)    return fabs(e->data.real);
    if (e->type == EXPR_BIGINT)  return fabs(mpz_get_d(e->data.bigint));
#ifdef USE_MPFR
    if (e->type == EXPR_MPFR)    return fabs(mpfr_get_d(e->data.mpfr, MPFR_RNDN));
#endif
    if (e->type == EXPR_FUNCTION
        && e->data.function.head->type == EXPR_SYMBOL
        && e->data.function.head->data.symbol.name == SYM_Complex
        && e->data.function.arg_count == 2) {
        double re = value_magnitude(e->data.function.args[0]);
        double im = value_magnitude(e->data.function.args[1]);
        return hypot(re, im);
    }
    return INFINITY; /* unevaluated / symbolic -> treat as non-zero */
}



/* Max |f_i| after applying the rule-list `rulelist` (borrowed) to each poly. */
static double residual_with_rules(Expr** polys, int npoly, Expr* rulelist) {
    double worst = 0.0;
    NumericSpec spec = numeric_machine_spec();
    for (int p = 0; p < npoly; p++) {
        Expr* ra = expr_new_function(expr_new_symbol(SYM_ReplaceAll),
                       (Expr*[]){ expr_copy(polys[p]), expr_copy(rulelist) }, 2);
        Expr* sub = eval_and_free(ra);
        Expr* num = eval_and_free(numericalize(sub, spec));
        expr_free(sub);
        double m = value_magnitude(num);
        expr_free(num);
        if (m > worst) worst = m;
    }
    return worst;
}

#ifdef USE_MPFR

/* Deterministic small pseudo-random coefficient stream (seeded). A 64-bit
 * LCG, so the state is uint64_t: `unsigned long` is only 32 bits on LLP64
 * Windows, where the `>> 33` would overflow (issue #92). */
static long nsys_rand(uint64_t* state) {
    *state = *state * UINT64_C(6364136223846793005) + UINT64_C(1442695040888963407);
    /* small nonzero coefficient in [1, 9] with alternating sign */
    long v = (long)((*state >> 33) % 9u) + 1;
    return ((*state >> 17) & 1u) ? v : -v;
}

/* ------------------------------------------------------------------ *
 *  The original system in evaluation form, for the Newton polish and the
 *  verification of each eigenvector candidate.
 * ------------------------------------------------------------------ */
/* cd: |c_t| as a double (the residual scale); cv: c_t rounded to a double
 * (the double-precision polish, sys_polish_d). */
typedef struct { int nt; int* ex; double* cd; double* cv; mpq_t* c; } SysP;

static SysP* sys_build(GBPoly* const* F, int nF, int nvar) {
    SysP* S = (SysP*)malloc(sizeof(SysP) * (size_t)(nF ? nF : 1));
    for (int i = 0; i < nF; i++) {
        size_t nt = F[i]->n_terms;
        S[i].nt = (int)nt;
        S[i].ex = (int*)malloc(sizeof(int) * (nt ? nt : 1) * (size_t)nvar);
        S[i].c = (mpq_t*)malloc(sizeof(mpq_t) * (nt ? nt : 1));
        S[i].cd = (double*)malloc(sizeof(double) * (nt ? nt : 1));
        S[i].cv = (double*)malloc(sizeof(double) * (nt ? nt : 1));
        memcpy(S[i].ex, F[i]->exps, sizeof(int) * nt * (size_t)nvar);
        for (size_t t = 0; t < nt; t++) {
            mpq_init(S[i].c[t]);
            mpq_set(S[i].c[t], F[i]->coefs[t]);
            S[i].cv[t] = mpq_get_d(F[i]->coefs[t]);
            S[i].cd[t] = fabs(S[i].cv[t]);
        }
    }
    return S;
}

static void sys_free(SysP* S, int nF) {
    for (int i = 0; i < nF; i++) {
        for (int t = 0; t < S[i].nt; t++) mpq_clear(S[i].c[t]);
        free(S[i].c); free(S[i].ex); free(S[i].cd); free(S[i].cv);
    }
    free(S);
}

/* f_i(x) and (J != NULL) the Jacobian J[i*nv + k] at x, in MPFR complex at
 * wp; scale[i] = sum |c_t| |x^e_t| (double), the size of the terms whose
 * cancellation f_i is. */
static void sys_eval(const SysP* S, int np, int nv, const ncpx* x, mpfr_prec_t wp,
                     ncpx* f, ncpx* J, double* scale) {
    int maxd = 0;
    for (int i = 0; i < np; i++)
        for (int t = 0; t < S[i].nt; t++)
            for (int k = 0; k < nv; k++)
                if (S[i].ex[(size_t)t * nv + k] > maxd) maxd = S[i].ex[(size_t)t * nv + k];
    int W = maxd + 1;
    ncpx* pw = (ncpx*)malloc(sizeof(ncpx) * (size_t)nv * (size_t)W);
    double* ax = (double*)malloc(sizeof(double) * (size_t)nv);
    for (int k = 0; k < nv; k++) {
        ncpx_init(&pw[k * W], wp);
        ncpx_set_ui(&pw[k * W], 1);
        for (int e = 1; e < W; e++) {
            ncpx_init(&pw[k * W + e], wp);
            ncpx_mul(&pw[k * W + e], &pw[k * W + e - 1], &x[k], wp);
        }
        /* |x_k| floored at 1: a coordinate that vanishes at the solution makes
         * every term of some equation vanish (Katsura: u1 = ... = u5 = 0), and
         * |f| / sum |terms| is then ~1 however accurate the point is.  The
         * floor measures such coordinates absolutely, as the duplicate test
         * does. */
        ax[k] = hypot(mpfr_get_d(x[k].re, MPFR_RNDN), mpfr_get_d(x[k].im, MPFR_RNDN));
        if (ax[k] < 1.0) ax[k] = 1.0;
    }
    ncpx m, cm; ncpx_init(&m, wp); ncpx_init(&cm, wp);
    mpfr_t cq; mpfr_init2(cq, wp);
    for (int i = 0; i < np; i++) {
        ncpx_set_ui(&f[i], 0);
        if (J) for (int k = 0; k < nv; k++) ncpx_set_ui(&J[(size_t)i * nv + k], 0);
        double sc = 0.0;
        for (int t = 0; t < S[i].nt; t++) {
            const int* e = S[i].ex + (size_t)t * nv;
            mpfr_set_q(cq, S[i].c[t], MPFR_RNDN);
            ncpx_set_ui(&m, 1);
            double am = S[i].cd[t];
            for (int k = 0; k < nv; k++) {
                if (e[k]) ncpx_mul(&m, &m, &pw[k * W + e[k]], wp);
                am *= pow(ax[k], (double)e[k]);
            }
            sc += am;
            mpfr_mul(cm.re, m.re, cq, MPFR_RNDN);
            mpfr_mul(cm.im, m.im, cq, MPFR_RNDN);
            ncpx_add(&f[i], &f[i], &cm);
            if (!J) continue;
            for (int k = 0; k < nv; k++) {
                if (!e[k]) continue;
                /* d/dx_k: e_k c x_k^(e_k-1) prod_{j != k} x_j^e_j */
                ncpx_set_ui(&m, 1);
                for (int j = 0; j < nv; j++) {
                    int ej = (j == k) ? e[j] - 1 : e[j];
                    if (ej) ncpx_mul(&m, &m, &pw[j * W + ej], wp);
                }
                mpfr_mul(cm.re, m.re, cq, MPFR_RNDN);
                mpfr_mul(cm.im, m.im, cq, MPFR_RNDN);
                mpfr_mul_si(cm.re, cm.re, e[k], MPFR_RNDN);
                mpfr_mul_si(cm.im, cm.im, e[k], MPFR_RNDN);
                ncpx_add(&J[(size_t)i * nv + k], &J[(size_t)i * nv + k], &cm);
            }
        }
        scale[i] = sc;
    }
    ncpx_clear(&m); ncpx_clear(&cm); mpfr_clear(cq);
    for (int k = 0; k < nv * W; k++) ncpx_clear(&pw[k]);
    free(pw); free(ax);
}

/* max_i |f_i| / scale_i from an evaluation. */
static double sys_relres(const ncpx* f, const double* scale, int np) {
    double worst = 0.0;
    for (int i = 0; i < np; i++) {
        double a = hypot(mpfr_get_d(f[i].re, MPFR_RNDN), mpfr_get_d(f[i].im, MPFR_RNDN));
        double r = scale[i] > 0.0 ? a / scale[i] : a;
        if (!(r == r)) return INFINITY;
        if (r > worst) worst = r;
    }
    return worst;
}

/* Solve J d = f (n x n complex) in place by partial-pivot elimination; the
 * solution overwrites f.  false when J is singular. */
static bool cpx_solve(ncpx* J, ncpx* f, int n, mpfr_prec_t wp) {
    ncpx t, q; ncpx_init(&t, wp); ncpx_init(&q, wp);
    mpfr_t a, b; mpfr_init2(a, wp); mpfr_init2(b, wp);
    bool ok = true;
    for (int c = 0; c < n && ok; c++) {
        int pr = c;
        ncpx_abs(a, &J[(size_t)c * n + c]);
        for (int r = c + 1; r < n; r++) {
            ncpx_abs(b, &J[(size_t)r * n + c]);
            if (mpfr_cmp(b, a) > 0) { mpfr_set(a, b, MPFR_RNDN); pr = r; }
        }
        if (mpfr_zero_p(a)) { ok = false; break; }
        if (pr != c) {
            for (int k = 0; k < n; k++) {
                ncpx_set(&t, &J[(size_t)pr * n + k]);
                ncpx_set(&J[(size_t)pr * n + k], &J[(size_t)c * n + k]);
                ncpx_set(&J[(size_t)c * n + k], &t);
            }
            ncpx_set(&t, &f[pr]); ncpx_set(&f[pr], &f[c]); ncpx_set(&f[c], &t);
        }
        for (int r = c + 1; r < n; r++) {
            ncpx_div(&q, &J[(size_t)r * n + c], &J[(size_t)c * n + c], wp);
            for (int k = c; k < n; k++) {
                ncpx_mul(&t, &q, &J[(size_t)c * n + k], wp);
                ncpx_sub(&J[(size_t)r * n + k], &J[(size_t)r * n + k], &t);
            }
            ncpx_mul(&t, &q, &f[c], wp);
            ncpx_sub(&f[r], &f[r], &t);
        }
    }
    for (int c = n - 1; c >= 0 && ok; c--) {
        for (int k = c + 1; k < n; k++) {
            ncpx_mul(&t, &J[(size_t)c * n + k], &f[k], wp);
            ncpx_sub(&f[c], &f[c], &t);
        }
        ncpx_div(&f[c], &f[c], &J[(size_t)c * n + c], wp);
    }
    ncpx_clear(&t); ncpx_clear(&q); mpfr_clear(a); mpfr_clear(b);
    return ok;
}

/* Newton on the original (square) system from the eigenvector estimate x,
 * in place, at wp.  Returns the final relative residual.  At a multiple
 * solution Newton only creeps; the residual then decides. */
static double sys_polish(const SysP* S, int n, ncpx* x, mpfr_prec_t wp) {
    ncpx* f = (ncpx*)malloc(sizeof(ncpx) * (size_t)n);
    ncpx* J = (ncpx*)malloc(sizeof(ncpx) * (size_t)n * (size_t)n);
    double* sc = (double*)malloc(sizeof(double) * (size_t)n);
    for (int i = 0; i < n; i++) ncpx_init(&f[i], wp);
    for (int i = 0; i < n * n; i++) ncpx_init(&J[i], wp);
    double floor_rel = pow(2.0, -(double)wp + 8.0);
    double rr = INFINITY;
    for (int it = 0; it < 12; it++) {
        sys_eval(S, n, n, x, wp, f, J, sc);
        rr = sys_relres(f, sc, n);
        if (rr <= floor_rel) break;
        if (!cpx_solve(J, f, n, wp)) break;
        double step = 0.0, xs = 1.0;
        for (int k = 0; k < n; k++) {
            ncpx_sub(&x[k], &x[k], &f[k]);
            double dk = hypot(mpfr_get_d(f[k].re, MPFR_RNDN), mpfr_get_d(f[k].im, MPFR_RNDN));
            double xk = hypot(mpfr_get_d(x[k].re, MPFR_RNDN), mpfr_get_d(x[k].im, MPFR_RNDN));
            if (dk > step) step = dk;
            if (xk > xs) xs = xk;
        }
        if (!(step == step)) { rr = INFINITY; break; }
        if (step <= floor_rel * xs) {
            sys_eval(S, n, n, x, wp, f, NULL, sc);
            rr = sys_relres(f, sc, n);
            break;
        }
    }
    for (int i = 0; i < n; i++) ncpx_clear(&f[i]);
    for (int i = 0; i < n * n; i++) ncpx_clear(&J[i]);
    free(f); free(J); free(sc);
    return rr;
}

/* ------------------------------------------------------------------ *
 *  Double-precision polish of a double seed
 * ------------------------------------------------------------------ *
 *
 * The LAPACK eigenvectors are double-precision seeds; polishing them in MPFR
 * from the start pays every Newton step at the working precision, with an
 * allocation per complex product, although only the last step needs it (a
 * quadratically convergent step from a double-accurate point lands at the
 * working precision).  So the seed is polished in double first: for a
 * machine-precision result that is the whole polish (the answer is rounded to
 * a double anyway, and the verification threshold 2^-26.5 is far above the
 * double residual floor); for a higher target the MPFR polish then starts
 * one step from its floor.  Complex numbers are re/im pairs. */

/* f_i(x) and J (n x n, row-major) at x; scale[i] as in sys_eval. */
static void sys_eval_d(const SysP* S, int n, const double* xr, const double* xi,
                       double* fr, double* fi, double* Jr, double* Ji,
                       double* scale, double* pwr, double* pwi, int W) {
    for (int k = 0; k < n; k++) {
        pwr[k * W] = 1.0; pwi[k * W] = 0.0;
        for (int e = 1; e < W; e++) {
            double ar = pwr[k * W + e - 1], ai = pwi[k * W + e - 1];
            pwr[k * W + e] = ar * xr[k] - ai * xi[k];
            pwi[k * W + e] = ar * xi[k] + ai * xr[k];
        }
    }
    for (int i = 0; i < n; i++) {
        double sr = 0.0, si = 0.0, sc = 0.0;
        for (int k = 0; k < n; k++) { Jr[i * n + k] = 0.0; Ji[i * n + k] = 0.0; }
        for (int t = 0; t < S[i].nt; t++) {
            const int* e = S[i].ex + (size_t)t * n;
            double mr = 1.0, mi = 0.0, am = S[i].cd[t];
            for (int k = 0; k < n; k++) {
                if (!e[k]) continue;
                double pr = pwr[k * W + e[k]], pi = pwi[k * W + e[k]];
                double tr = mr * pr - mi * pi;
                mi = mr * pi + mi * pr; mr = tr;
                double ax = hypot(xr[k], xi[k]);
                am *= pow(ax < 1.0 ? 1.0 : ax, (double)e[k]);
            }
            double c = S[i].cv[t];
            sr += c * mr; si += c * mi; sc += am;
            for (int k = 0; k < n; k++) {
                if (!e[k]) continue;
                double dr = 1.0, di = 0.0;
                for (int j = 0; j < n; j++) {
                    int ej = (j == k) ? e[j] - 1 : e[j];
                    if (!ej) continue;
                    double pr = pwr[j * W + ej], pi = pwi[j * W + ej];
                    double tr = dr * pr - di * pi;
                    di = dr * pi + di * pr; dr = tr;
                }
                Jr[i * n + k] += c * e[k] * dr;
                Ji[i * n + k] += c * e[k] * di;
            }
        }
        fr[i] = sr; fi[i] = si; scale[i] = sc;
    }
}

/* Solve J d = f in place (partial pivoting); false when J is singular. */
static bool cpx_solve_d(double* Jr, double* Ji, double* fr, double* fi, int n) {
    for (int c = 0; c < n; c++) {
        int pr = c;
        double best = hypot(Jr[c * n + c], Ji[c * n + c]);
        for (int r = c + 1; r < n; r++) {
            double a = hypot(Jr[r * n + c], Ji[r * n + c]);
            if (a > best) { best = a; pr = r; }
        }
        if (!(best > 0.0)) return false;
        if (pr != c) {
            for (int k = 0; k < n; k++) {
                double t = Jr[pr * n + k]; Jr[pr * n + k] = Jr[c * n + k]; Jr[c * n + k] = t;
                t = Ji[pr * n + k]; Ji[pr * n + k] = Ji[c * n + k]; Ji[c * n + k] = t;
            }
            double t = fr[pr]; fr[pr] = fr[c]; fr[c] = t;
            t = fi[pr]; fi[pr] = fi[c]; fi[c] = t;
        }
        double pr_ = Jr[c * n + c], pi_ = Ji[c * n + c], den = pr_ * pr_ + pi_ * pi_;
        for (int r = c + 1; r < n; r++) {
            double ar = Jr[r * n + c], ai = Ji[r * n + c];
            double qr = (ar * pr_ + ai * pi_) / den, qi = (ai * pr_ - ar * pi_) / den;
            for (int k = c; k < n; k++) {
                double br = Jr[c * n + k], bi = Ji[c * n + k];
                Jr[r * n + k] -= qr * br - qi * bi;
                Ji[r * n + k] -= qr * bi + qi * br;
            }
            fr[r] -= qr * fr[c] - qi * fi[c];
            fi[r] -= qr * fi[c] + qi * fr[c];
        }
    }
    for (int c = n - 1; c >= 0; c--) {
        double sr = fr[c], si = fi[c];
        for (int k = c + 1; k < n; k++) {
            sr -= Jr[c * n + k] * fr[k] - Ji[c * n + k] * fi[k];
            si -= Jr[c * n + k] * fi[k] + Ji[c * n + k] * fr[k];
        }
        double pr_ = Jr[c * n + c], pi_ = Ji[c * n + c], den = pr_ * pr_ + pi_ * pi_;
        fr[c] = (sr * pr_ + si * pi_) / den;
        fi[c] = (si * pr_ - sr * pi_) / den;
    }
    return true;
}

/* Newton in double from (xr, xi), in place; returns the final relative
 * residual (INFINITY on breakdown).  Stops at the double floor: a residual or
 * a step of a few ulps, or a step that no longer shrinks. */
static double sys_polish_d(const SysP* S, int n, double* xr, double* xi) {
    int maxd = 0;
    for (int i = 0; i < n; i++)
        for (int t = 0; t < S[i].nt; t++)
            for (int k = 0; k < n; k++)
                if (S[i].ex[(size_t)t * n + k] > maxd) maxd = S[i].ex[(size_t)t * n + k];
    int W = maxd + 1;
    size_t nn = (size_t)n * (size_t)n;
    double* buf = (double*)malloc(sizeof(double) * (5 * (size_t)n + 2 * nn + 2 * (size_t)n * W));
    double *fr = buf, *fi = fr + n, *sc = fi + n, *Jr = sc + n, *Ji = Jr + nn;
    double *pwr = Ji + nn, *pwi = pwr + (size_t)n * W;
    double floor_rel = 0x1p-50;
    double rr = INFINITY, prev_step = INFINITY;
    for (int it = 0; it < 16; it++) {
        sys_eval_d(S, n, xr, xi, fr, fi, Jr, Ji, sc, pwr, pwi, W);
        rr = 0.0;
        for (int i = 0; i < n; i++) {
            double a = hypot(fr[i], fi[i]);
            double r = sc[i] > 0.0 ? a / sc[i] : a;
            if (!(r == r)) { rr = INFINITY; break; }
            if (r > rr) rr = r;
        }
        if (rr <= floor_rel || rr == INFINITY) break;
        if (!cpx_solve_d(Jr, Ji, fr, fi, n)) break;
        double step = 0.0, xs = 1.0;
        for (int k = 0; k < n; k++) {
            xr[k] -= fr[k]; xi[k] -= fi[k];
            double dk = hypot(fr[k], fi[k]), xk = hypot(xr[k], xi[k]);
            if (dk > step) step = dk;
            if (xk > xs) xs = xk;
        }
        if (!(step == step)) { rr = INFINITY; break; }
        /* at the floor, or stagnating (a multiple root creeps linearly):
         * one last evaluation gives the residual of the final point */
        if (step <= floor_rel * xs || (it >= 4 && step >= 0.5 * prev_step)) {
            sys_eval_d(S, n, xr, xi, fr, fi, Jr, Ji, sc, pwr, pwi, W);
            rr = 0.0;
            for (int i = 0; i < n; i++) {
                double a = hypot(fr[i], fi[i]);
                double r = sc[i] > 0.0 ? a / sc[i] : a;
                if (!(r == r)) { rr = INFINITY; break; }
                if (r > rr) rr = r;
            }
            break;
        }
        prev_step = step;
    }
    free(buf);
    return rr;
}

/* ================================================================== *
 *  Multiplication matrices in floating point: the border recursion
 * ================================================================== *
 *
 * With S the standard monomials of the reduced DRL basis G, every column of
 * M_v is NF(x_v b_c): the unit vector of x_v b_c when that is standard, else
 * the normal form of a border monomial m.  Either m is the leading monomial
 * of an element g of G, and NF(m) = -(g - lc m) / lc is read off g (its tail
 * is standard: G is reduced); or m is not a minimal generator of the leading
 * ideal, so some m'' = m / x_w is non-standard -- a border monomial of lower
 * degree -- and
 *
 *      NF(m) = x_w NF(m'') = sum_j a_j NF(x_w b_j),   NF(m'') = sum_j a_j b_j,
 *
 * where every x_w b_j is standard or a border monomial smaller than m in the
 * order (b_j < m'').  The recursion is memoised per monomial and costs a
 * vector combination per border monomial that is not a leading monomial, in
 * place of an exact normal form over Q whose coefficients for Katsura-9 or
 * cyclic-7 run to hundreds of digits.  It runs in double for the LAPACK seeds
 * and in MPFR at the working precision for the rescue attempts.  A cycle (an
 * order surprise), a tail term outside S or a non-finite value fails the
 * build, and the caller declines. */
typedef struct {
    int nv, d;
    const int* B;              /* d standard monomials                   */
    const MonoTab* S;          /* their table (index = row)              */
    MonoTab L;                 /* leading monomials of G -> element      */
    GBPoly* const* G;
    MonoTab N;                 /* memoised non-standard monomials        */
    double** vd;               /* N entry -> normal form, double         */
    mpfr_t** vf;               /*                    ... or MPFR (prec)   */
    char* state;               /* 0 new, 1 in progress, 2 done           */
    int ncap;
    mpfr_prec_t prec;          /* 0: double                              */
    bool fail;
} NfCtx;

static void nf_ctx_init(NfCtx* c, const int* B, int d, int nv, const MonoTab* S,
                        GBPoly* const* G, size_t nG, mpfr_prec_t prec) {
    memset(c, 0, sizeof *c);
    c->nv = nv; c->d = d; c->B = B; c->S = S; c->G = G; c->prec = prec;
    mt_init(&c->L, nv);
    for (size_t i = 0; i < nG; i++) {
        const int* lm = gb_poly_lm(G[i]);
        if (lm) mt_add(&c->L, lm);     /* index == i: reduced, distinct lms */
        if (c->L.n != (int)i + 1) c->fail = true;
    }
    mt_init(&c->N, nv);
}

static void nf_ctx_clear(NfCtx* c) {
    for (int k = 0; k < c->N.n; k++) {
        if (c->prec == 0) { free(c->vd[k]); continue; }
        if (!c->vf[k]) continue;
        for (int j = 0; j < c->d; j++) mpfr_clear(c->vf[k][j]);
        free(c->vf[k]);
    }
    free(c->vd); free(c->vf); free(c->state);
    mt_clear(&c->L); mt_clear(&c->N);
}

/* Index of NF(m) in c->N (m non-standard, m = x_u s with s standard), or -1
 * on failure (c->fail set). */
static int nf_get(NfCtx* c, const int* m) {
    if (c->fail) return -1;
    int k = mt_find(&c->N, m);
    if (k >= 0) {
        if (c->state[k] == 2) return k;
        c->fail = true;                    /* a cycle: not a monomial order */
        return -1;
    }
    if (tc_deadline_passed()) { c->fail = true; return -1; }
    const int d = c->d, nv = c->nv;
    k = mt_add(&c->N, m);
    if (k >= c->ncap) {
        int nc = c->ncap ? 2 * c->ncap : 256;
        if (c->prec == 0) c->vd = (double**)realloc(c->vd, sizeof(double*) * (size_t)nc);
        else              c->vf = (mpfr_t**)realloc(c->vf, sizeof(mpfr_t*) * (size_t)nc);
        c->state = (char*)realloc(c->state, (size_t)nc);
        c->ncap = nc;
    }
    c->state[k] = 1;
    double* vd = NULL; mpfr_t* vf = NULL;
    if (c->prec == 0) {
        vd = (double*)calloc((size_t)d, sizeof(double));
        c->vd[k] = vd;
    } else {
        vf = (mpfr_t*)malloc(sizeof(mpfr_t) * (size_t)d);
        for (int j = 0; j < d; j++) { mpfr_init2(vf[j], c->prec); mpfr_set_zero(vf[j], 1); }
        c->vf[k] = vf;
    }

    int g = mt_find(&c->L, m);
    if (g >= 0) {
        /* m = lm(g): NF(m) = -tail(g) / lc(g) */
        const GBPoly* p = c->G[g];
        const int* lm = gb_poly_lm(p);
        const mpq_t* lc = gb_poly_lc(p);
        mpq_t q; mpq_init(q);
        for (size_t t = 0; t < p->n_terms && !c->fail; t++) {
            const int* e = p->exps + t * (size_t)nv;
            if (memcmp(e, lm, sizeof(int) * (size_t)nv) == 0) continue;
            int r = mt_find(c->S, e);
            if (r < 0) { c->fail = true; break; }       /* G not reduced */
            mpq_div(q, p->coefs[t], *lc);
            mpq_neg(q, q);
            if (c->prec == 0) vd[r] = mpq_get_d(q);
            else              mpfr_set_q(vf[r], q, MPFR_RNDN);
        }
        mpq_clear(q);
    } else {
        /* m = x_w m'' with m'' non-standard: NF(m) = sum_j a_j NF(x_w b_j) */
        int* e = (int*)malloc(sizeof(int) * (size_t)nv);
        int w = -1;
        for (int v = 0; v < nv && w < 0; v++) {
            if (!m[v]) continue;
            memcpy(e, m, sizeof(int) * (size_t)nv);
            e[v]--;
            if (mt_find(c->S, e) < 0) w = v;
        }
        int k2 = -1;
        if (w < 0) c->fail = true;
        else {
            memcpy(e, m, sizeof(int) * (size_t)nv);
            e[w]--;
            k2 = nf_get(c, e);
        }
        if (k2 >= 0) {
            const double* ad = (c->prec == 0) ? c->vd[k2] : NULL;
            mpfr_t* af = (c->prec == 0) ? NULL : c->vf[k2];
            mpfr_t tmp; if (c->prec) mpfr_init2(tmp, c->prec);
            for (int j = 0; j < d && !c->fail; j++) {
                if (c->prec == 0 ? ad[j] == 0.0 : mpfr_zero_p(af[j])) continue;
                memcpy(e, c->B + (size_t)j * nv, sizeof(int) * (size_t)nv);
                e[w]++;
                int r = mt_find(c->S, e);
                if (r >= 0) {
                    if (c->prec == 0) vd[r] += ad[j];
                    else mpfr_add(vf[r], vf[r], af[j], MPFR_RNDN);
                    continue;
                }
                int kc = nf_get(c, e);
                if (kc < 0) break;
                if (c->prec == 0) {
                    const double* col = c->vd[kc];
                    const double a = ad[j];
                    for (int i = 0; i < d; i++) vd[i] += a * col[i];
                } else {
                    mpfr_t* col = c->vf[kc];
                    for (int i = 0; i < d; i++) {
                        if (mpfr_zero_p(col[i])) continue;
                        mpfr_mul(tmp, af[j], col[i], MPFR_RNDN);
                        mpfr_add(vf[i], vf[i], tmp, MPFR_RNDN);
                    }
                }
            }
            if (c->prec) mpfr_clear(tmp);
        }
        free(e);
    }
    if (!c->fail && c->prec == 0)
        for (int i = 0; i < d; i++) if (!isfinite(vd[i])) { c->fail = true; break; }
    if (!c->fail && c->prec)
        for (int i = 0; i < d; i++) if (!mpfr_number_p(vf[i])) { c->fail = true; break; }
    if (c->fail) return -1;
    c->state[k] = 2;
    return k;
}

/* The nv multiplication matrices on the staircase B (d monomials), row-major
 * per variable: M[(v d + r) d + c] = coefficient of b_r in NF(x_v b_c).
 * prec 0 fills *MxD (double), else *MxF (MPFR at prec).  false on failure
 * (nothing is returned then). */
static bool nsys_build_matrices(const int* B, int d, int nv, const MonoTab* S,
                                GBPoly* const* G, size_t nG, mpfr_prec_t prec,
                                double** MxD, mpfr_t** MxF) {
    NfCtx c;
    nf_ctx_init(&c, B, d, nv, S, G, nG, prec);
    const size_t dd = (size_t)d * (size_t)d;
    double* MD = NULL; mpfr_t* MF = NULL;
    if (prec == 0) MD = (double*)calloc((size_t)nv * dd, sizeof(double));
    else {
        MF = (mpfr_t*)malloc(sizeof(mpfr_t) * (size_t)nv * dd);
        for (size_t t = 0; t < (size_t)nv * dd; t++) { mpfr_init2(MF[t], prec); mpfr_set_zero(MF[t], 1); }
    }
    int* e = (int*)malloc(sizeof(int) * (size_t)nv);
    for (int v = 0; v < nv && !c.fail; v++)
        for (int col = 0; col < d && !c.fail; col++) {
            memcpy(e, B + (size_t)col * nv, sizeof(int) * (size_t)nv);
            e[v]++;
            int r = mt_find(S, e);
            if (r >= 0) {
                if (prec == 0) MD[(size_t)v * dd + (size_t)r * d + col] = 1.0;
                else mpfr_set_ui(MF[(size_t)v * dd + (size_t)r * d + col], 1, MPFR_RNDN);
                continue;
            }
            int k = nf_get(&c, e);
            if (k < 0) break;
            for (int i = 0; i < d; i++) {
                if (prec == 0) MD[(size_t)v * dd + (size_t)i * d + col] = c.vd[k][i];
                else mpfr_set(MF[(size_t)v * dd + (size_t)i * d + col], c.vf[k][i], MPFR_RNDN);
            }
        }
    free(e);
    bool ok = !c.fail;
    nf_ctx_clear(&c);
    if (!ok) {
        free(MD);
        if (MF) { for (size_t t = 0; t < (size_t)nv * dd; t++) mpfr_clear(MF[t]); free(MF); }
        return false;
    }
    if (prec == 0) *MxD = MD; else *MxF = MF;
    return true;
}

static void nsys_free_mpfr_matrices(mpfr_t* MF, int nv, int d) {
    if (!MF) return;
    for (size_t t = 0; t < (size_t)nv * d * d; t++) mpfr_clear(MF[t]);
    free(MF);
}

/* ================================================================== *
 *  Accepted solutions
 * ================================================================== */

/* Distinct verified solutions (coordinates n x nvar ncpx) with their
 * multiplicities; `total` is the sum of the multiplicities. */
typedef struct { int n, cap, nvar, total; ncpx* x; int* mult; } SolSet;

static void solset_clear(SolSet* s) {
    for (int i = 0; i < s->n * s->nvar; i++) ncpx_clear(&s->x[i]);
    free(s->x); free(s->mult);
    int nvar = s->nvar;
    memset(s, 0, sizeof *s);
    s->nvar = nvar;
}

/* Index of the solution within relative distance same_tol of coord, or -1. */
static int solset_find(const SolSet* s, const ncpx* coord, double same_tol) {
    for (int k = 0; k < s->n; k++) {
        double worst = 0.0;
        for (int i = 0; i < s->nvar && worst <= same_tol; i++) {
            const ncpx* y = s->x + (size_t)k * s->nvar + i;
            double dr = mpfr_get_d(coord[i].re, MPFR_RNDN) - mpfr_get_d(y->re, MPFR_RNDN);
            double di = mpfr_get_d(coord[i].im, MPFR_RNDN) - mpfr_get_d(y->im, MPFR_RNDN);
            double sy = hypot(mpfr_get_d(y->re, MPFR_RNDN), mpfr_get_d(y->im, MPFR_RNDN));
            double rel = hypot(dr, di) / (sy > 1.0 ? sy : 1.0);
            if (rel > worst) worst = rel;
        }
        if (worst <= same_tol) return k;
    }
    return -1;
}

static int solset_add(SolSet* s, const ncpx* coord, int mult, mpfr_prec_t wp) {
    if (s->n == s->cap) {
        s->cap = s->cap ? 2 * s->cap : 16;
        s->x = (ncpx*)realloc(s->x, sizeof(ncpx) * (size_t)s->cap * (size_t)s->nvar);
        s->mult = (int*)realloc(s->mult, sizeof(int) * (size_t)s->cap);
    }
    int k = s->n++;
    for (int i = 0; i < s->nvar; i++) {
        ncpx_init(&s->x[(size_t)k * s->nvar + i], wp);
        ncpx_set(&s->x[(size_t)k * s->nvar + i], &coord[i]);
    }
    s->mult[k] = mult;
    s->total += mult;
    return k;
}

/* ================================================================== *
 *  Total-degree homotopy continuation (double precision)
 * ================================================================== */

/* The system in a form for fast evaluation of f and its Jacobian: each term
 * is a coefficient and its factors x_v^e (only the variables it contains), so
 * the gradient of a term is a prefix/suffix product over its few factors.
 * Each equation is scaled to max |c| = 1 (the roots are unchanged). */
typedef struct {
    int n, W;                  /* variables = equations; powers 0 .. W-1   */
    int* deg;                  /* total degree of each equation            */
    int* ts;                   /* terms of equation i: [ts[i], ts[i+1])    */
    double* c;                 /* coefficient of each term                 */
    int* fs;                   /* factors of term t: [fs[t], fs[t+1])      */
    int* fv; int* fe;          /* factor variable and exponent             */
} HcSys;

static void hc_free(HcSys* H) {
    free(H->deg); free(H->ts); free(H->c); free(H->fs); free(H->fv); free(H->fe);
    memset(H, 0, sizeof *H);
}

static bool hc_build(GBPoly* const* F, int n, HcSys* H) {
    memset(H, 0, sizeof *H);
    H->n = n;
    size_t nt = 0, nf = 0;
    int maxe = 0;
    for (int i = 0; i < n; i++) {
        nt += F[i]->n_terms;
        for (size_t t = 0; t < F[i]->n_terms; t++)
            for (int k = 0; k < n; k++) {
                int ek = F[i]->exps[t * (size_t)n + k];
                if (ek) { nf++; if (ek > maxe) maxe = ek; }
            }
    }
    H->deg = (int*)malloc(sizeof(int) * (size_t)n);
    H->ts = (int*)malloc(sizeof(int) * (size_t)(n + 1));
    H->c = (double*)malloc(sizeof(double) * (nt ? nt : 1));
    H->fs = (int*)malloc(sizeof(int) * (nt + 1));
    H->fv = (int*)malloc(sizeof(int) * (nf ? nf : 1));
    H->fe = (int*)malloc(sizeof(int) * (nf ? nf : 1));
    int t0 = 0, f0 = 0, maxdeg = 0;
    for (int i = 0; i < n; i++) {
        H->deg[i] = gbpoly_total_degree(F[i]);
        if (H->deg[i] > maxdeg) maxdeg = H->deg[i];
        double big = 0.0;
        for (size_t t = 0; t < F[i]->n_terms; t++) {
            double a = fabs(mpq_get_d(F[i]->coefs[t]));
            if (a > big) big = a;
        }
        if (!(big > 0.0) || !isfinite(big)) { hc_free(H); return false; }
        H->ts[i] = t0;
        for (size_t t = 0; t < F[i]->n_terms; t++) {
            double ct = mpq_get_d(F[i]->coefs[t]) / big;
            if (!isfinite(ct)) { hc_free(H); return false; }
            H->c[t0] = ct;
            H->fs[t0] = f0;
            for (int k = 0; k < n; k++) {
                int ek = F[i]->exps[t * (size_t)n + k];
                if (ek) { H->fv[f0] = k; H->fe[f0] = ek; f0++; }
            }
            t0++;
        }
    }
    H->ts[n] = t0;
    H->fs[t0] = f0;
    H->W = (maxe > maxdeg ? maxe : maxdeg) + 1;
    return true;
}

/* Work buffers of one tracker (complex values as re/im pairs). */
typedef struct {
    double *pr, *pi;           /* powers x_k^e at k W + e                  */
    double *Fr, *Fi, *Jr, *Ji; /* f, its Jacobian (row-major)              */
    double *Ar, *Ai, *br, *bi; /* the linear system of a step              */
    double *Htr, *Hti;         /* dH/dt                                    */
    double *kr, *ki;           /* RK stages, 4 x n                         */
    double *yr, *yi;           /* a stage / corrector point                */
    double *qr, *qi;           /* prefix products (n + 1)                  */
    double* buf;
} HcWork;

static void hc_work_init(HcWork* w, const HcSys* H) {
    size_t n = (size_t)H->n, W = (size_t)H->W;
    size_t total = 2 * n * W + 2 * n + 2 * n * n + 2 * n * n + 2 * n + 2 * n
                 + 8 * n + 2 * n + 2 * (n + 1);
    w->buf = (double*)malloc(sizeof(double) * total);
    double* p = w->buf;
    w->pr = p; p += n * W;  w->pi = p; p += n * W;
    w->Fr = p; p += n;      w->Fi = p; p += n;
    w->Jr = p; p += n * n;  w->Ji = p; p += n * n;
    w->Ar = p; p += n * n;  w->Ai = p; p += n * n;
    w->br = p; p += n;      w->bi = p; p += n;
    w->Htr = p; p += n;     w->Hti = p; p += n;
    w->kr = p; p += 4 * n;  w->ki = p; p += 4 * n;
    w->yr = p; p += n;      w->yi = p; p += n;
    w->qr = p; p += n + 1;  w->qi = p;
}

/* f and its Jacobian at x (into w->F*, w->J*). */
static void hc_eval_f(const HcSys* H, HcWork* w, const double* xr, const double* xi) {
    const int n = H->n, W = H->W;
    for (int k = 0; k < n; k++) {
        double* pr = w->pr + (size_t)k * W; double* pi = w->pi + (size_t)k * W;
        pr[0] = 1.0; pi[0] = 0.0;
        for (int e = 1; e < W; e++) {
            pr[e] = pr[e - 1] * xr[k] - pi[e - 1] * xi[k];
            pi[e] = pr[e - 1] * xi[k] + pi[e - 1] * xr[k];
        }
    }
    memset(w->Jr, 0, sizeof(double) * (size_t)n * n);
    memset(w->Ji, 0, sizeof(double) * (size_t)n * n);
    for (int i = 0; i < n; i++) {
        double sr = 0.0, si = 0.0;
        double* Jr = w->Jr + (size_t)i * n; double* Ji = w->Ji + (size_t)i * n;
        for (int t = H->ts[i]; t < H->ts[i + 1]; t++) {
            const int a = H->fs[t], s = H->fs[t + 1] - a;
            const double c = H->c[t];
            w->qr[0] = 1.0; w->qi[0] = 0.0;
            for (int j = 0; j < s; j++) {
                const int v = H->fv[a + j], e = H->fe[a + j];
                const double fr = w->pr[(size_t)v * W + e], fi = w->pi[(size_t)v * W + e];
                w->qr[j + 1] = w->qr[j] * fr - w->qi[j] * fi;
                w->qi[j + 1] = w->qr[j] * fi + w->qi[j] * fr;
            }
            sr += c * w->qr[s]; si += c * w->qi[s];
            double ur = c, ui = 0.0;                 /* c * suffix product */
            for (int j = s - 1; j >= 0; j--) {
                const int v = H->fv[a + j], e = H->fe[a + j];
                const double dr = e * w->pr[(size_t)v * W + e - 1];
                const double di = e * w->pi[(size_t)v * W + e - 1];
                const double gr = ur * w->qr[j] - ui * w->qi[j];
                const double gi = ur * w->qi[j] + ui * w->qr[j];
                Jr[v] += gr * dr - gi * di;
                Ji[v] += gr * di + gi * dr;
                const double fr = w->pr[(size_t)v * W + e], fi = w->pi[(size_t)v * W + e];
                const double tr = ur * fr - ui * fi;
                ui = ur * fi + ui * fr; ur = tr;
            }
        }
        w->Fr[i] = sr; w->Fi[i] = si;
    }
}

/* H = (1-t) gamma g + t f with g_i = x_i^d_i - 1, at x: H into w->b*, H_x
 * into w->A*, and H_t = f - gamma g into w->Ht*. */
static void hc_eval_h(const HcSys* H, HcWork* w, const double* xr, const double* xi,
                      double t, double gr, double gi) {
    const int n = H->n, W = H->W;
    hc_eval_f(H, w, xr, xi);
    const double s = 1.0 - t;
    for (int i = 0; i < n; i++) {
        const int d = H->deg[i];
        const double* pr = w->pr + (size_t)i * W; const double* pi = w->pi + (size_t)i * W;
        const double Gr = pr[d] - 1.0, Gi = pi[d];
        const double dGr = d * pr[d - 1], dGi = d * pi[d - 1];
        const double yGr = gr * Gr - gi * Gi, yGi = gr * Gi + gi * Gr;   /* gamma g */
        w->br[i] = s * yGr + t * w->Fr[i];
        w->bi[i] = s * yGi + t * w->Fi[i];
        w->Htr[i] = w->Fr[i] - yGr;
        w->Hti[i] = w->Fi[i] - yGi;
        for (int k = 0; k < n; k++) {
            w->Ar[(size_t)i * n + k] = t * w->Jr[(size_t)i * n + k];
            w->Ai[(size_t)i * n + k] = t * w->Ji[(size_t)i * n + k];
        }
        w->Ar[(size_t)i * n + i] += s * (gr * dGr - gi * dGi);
        w->Ai[(size_t)i * n + i] += s * (gr * dGi + gi * dGr);
    }
}

/* The path velocity dx/dt = -H_x^{-1} H_t at (x, t), into (vr, vi). */
static bool hc_velocity(const HcSys* H, HcWork* w, const double* xr, const double* xi,
                        double t, double gr, double gi, double* vr, double* vi) {
    hc_eval_h(H, w, xr, xi, t, gr, gi);
    for (int i = 0; i < H->n; i++) { vr[i] = -w->Htr[i]; vi[i] = -w->Hti[i]; }
    return cpx_solve_d(w->Ar, w->Ai, vr, vi, H->n);
}

static double hc_norm(const double* r, const double* i, int n) {
    double m = 0.0;
    for (int k = 0; k < n; k++) { double a = hypot(r[k], i[k]); if (a > m) m = a; }
    return m;
}

/* Track one path from t = 0 to 1, x in place: 1 at t = 1, 0 when the step
 * size collapsed (a near-singular or diverging path), -1 on timeout.  RK4
 * predictor; Newton corrector (at most three steps, which must contract and
 * reach `tol` relative); the step halves on failure and doubles after three
 * successes, up to hmax. */
static int hc_track(const HcSys* H, HcWork* w, double* xr, double* xi,
                    double gr, double gi, double tol, double hmax) {
    const int n = H->n;
    double t = 0.0, h = 0.25 * hmax;
    int succ = 0;
    long steps = 0;
    double* k0r = w->kr;         double* k0i = w->ki;
    double* k1r = w->kr + n;     double* k1i = w->ki + n;
    double* k2r = w->kr + 2 * n; double* k2i = w->ki + 2 * n;
    double* k3r = w->kr + 3 * n; double* k3i = w->ki + 3 * n;
    double* yr = w->yr; double* yi = w->yi;
    while (t < 1.0) {
        if ((++steps & 31) == 0 && tc_deadline_passed()) return -1;
        const double h1 = (t + h >= 1.0) ? 1.0 - t : h;
        const double t1 = (t + h >= 1.0) ? 1.0 : t + h1;
        bool ok = hc_velocity(H, w, xr, xi, t, gr, gi, k0r, k0i);
        if (ok) {
            for (int i = 0; i < n; i++) { yr[i] = xr[i] + 0.5 * h1 * k0r[i]; yi[i] = xi[i] + 0.5 * h1 * k0i[i]; }
            ok = hc_velocity(H, w, yr, yi, t + 0.5 * h1, gr, gi, k1r, k1i);
        }
        if (ok) {
            for (int i = 0; i < n; i++) { yr[i] = xr[i] + 0.5 * h1 * k1r[i]; yi[i] = xi[i] + 0.5 * h1 * k1i[i]; }
            ok = hc_velocity(H, w, yr, yi, t + 0.5 * h1, gr, gi, k2r, k2i);
        }
        if (ok) {
            for (int i = 0; i < n; i++) { yr[i] = xr[i] + h1 * k2r[i]; yi[i] = xi[i] + h1 * k2i[i]; }
            ok = hc_velocity(H, w, yr, yi, t1, gr, gi, k3r, k3i);
        }
        bool conv = false;
        if (ok) {
            for (int i = 0; i < n; i++) {
                yr[i] = xr[i] + h1 / 6.0 * (k0r[i] + 2.0 * k1r[i] + 2.0 * k2r[i] + k3r[i]);
                yi[i] = xi[i] + h1 / 6.0 * (k0i[i] + 2.0 * k1i[i] + 2.0 * k2i[i] + k3i[i]);
            }
            double prev = INFINITY;
            for (int it = 0; it < 3; it++) {
                hc_eval_h(H, w, yr, yi, t1, gr, gi);
                if (!cpx_solve_d(w->Ar, w->Ai, w->br, w->bi, n)) break;
                for (int i = 0; i < n; i++) { yr[i] -= w->br[i]; yi[i] -= w->bi[i]; }
                const double nd = hc_norm(w->br, w->bi, n);
                const double xs = 1.0 + hc_norm(yr, yi, n);
                if (!(nd == nd)) break;
                if (it == 0 && nd > 0.1 * xs) break;    /* predictor far off  */
                if (it > 0 && nd > 0.5 * prev) break;   /* not contracting    */
                prev = nd;
                if (nd <= tol * xs) { conv = true; break; }
            }
        }
        if (conv) {
            memcpy(xr, yr, sizeof(double) * (size_t)n);
            memcpy(xi, yi, sizeof(double) * (size_t)n);
            t = t1;
            if (++succ >= 3) { h = 2.0 * h; if (h > hmax) h = hmax; succ = 0; }
        } else {
            h *= 0.5; succ = 0;
            if (h < 1e-14) return 0;
        }
    }
    return 1;
}

/* No solutions at infinity: the top-degree forms of the square system F have
 * only the trivial common zero, i.e. their ideal is zero-dimensional.
 * Decided modulo the prime 2^61 - 1 (a zero resultant over Q stays zero mod
 * p, so a pass is never wrong; an unlucky prime only costs the fast route),
 * or over Q when the FLINT engine is absent. */
static bool nsys_no_roots_at_infinity(GBPoly* const* F, int n) {
    GBPoly** T = (GBPoly**)malloc(sizeof(GBPoly*) * (size_t)n);
    for (int i = 0; i < n; i++) {
        int dg = gbpoly_total_degree(F[i]);
        T[i] = gb_poly_new(F[i]->n_vars, F[i]->order, F[i]->elim_pivot);
        for (size_t t = 0; t < F[i]->n_terms; t++) {
            const int* e = F[i]->exps + t * (size_t)n;
            int s = 0;
            for (int k = 0; k < n; k++) s += e[k];
            if (s == dg) gb_poly_push_term(T[i], e, F[i]->coefs[t]);
        }
        gb_poly_normalize(T[i]);
    }
    bool ok = false;
    for (int i = 0; i < n; i++) if (gbpoly_total_degree(T[i]) < 1) goto done;  /* a constant */
    {
        GBPoly** G = NULL; size_t nG = 0;
        if (!gb_flint_buchberger_mod(T, (size_t)n, UINT64_C(2305843009213693951), &G, &nG)) {
            if (tc_deadline_passed()) goto done;
            G = gb_buchberger(T, (size_t)n, &nG);
        }
        if (!G) goto done;
        ok = true;
        for (int v = 0; v < n && ok; v++) {
            bool pure = false;
            for (size_t i = 0; i < nG && !pure; i++) {
                const int* lm = gb_poly_lm(G[i]);
                if (!lm || lm[v] == 0) continue;
                pure = true;
                for (int w = 0; w < n && pure; w++) if (w != v && lm[w]) pure = false;
            }
            if (!pure) ok = false;
        }
        gb_basis_free(G, nG);
    }
done:
    for (int i = 0; i < n; i++) gb_poly_free(T[i]);
    free(T);
    return ok;
}

/* Every Newton polytope is the full simplex d_i Delta: each f_i has a
 * constant term and every pure power x_k^d_i (d_i its total degree).  Its
 * mixed volume is then the Bezout number. */
static bool nsys_full_simplices(GBPoly* const* F, int n) {
    for (int i = 0; i < n; i++) {
        int dg = gbpoly_total_degree(F[i]);
        bool has_c = false;
        int npure = 0;
        for (size_t t = 0; t < F[i]->n_terms; t++) {
            const int* e = F[i]->exps + t * (size_t)n;
            int nz = 0, at = -1;
            for (int k = 0; k < n; k++) if (e[k]) { nz++; at = k; }
            if (nz == 0) has_c = true;
            else if (nz == 1 && e[at] == dg) npure++;
        }
        if (!has_c || npure != n) return false;
    }
    return true;
}

/* Union-find root of a path's endpoint cluster. */
static int hc_find(int* par, int a) {
    while (par[a] != a) { par[a] = par[par[a]]; a = par[a]; }
    return a;
}

typedef struct { double key; int p; } HcKey;
static int hc_key_cmp(const void* a, const void* b) {
    double x = ((const HcKey*)a)->key, y = ((const HcKey*)b)->key;
    return (x > y) - (x < y);
}

/* Every solution of the square system F (no solutions at infinity, so
 * exactly Bc = prod deg f_i of them with multiplicity) by the total-degree
 * homotopy.  Endpoints are polished by Newton on f (sys_polish_d) and
 * verified; endpoints closer than same_tol are one cluster.  A path that
 * failed, or shares its cluster, is tracked again with tighter tolerances
 * (both members of a collision: either may be the one that jumped), as long
 * as a round adds clusters.  Returns 1 with Bc distinct solutions in *out,
 * 0 when that count is not reached (a multiple root, or paths that would not
 * converge: the eigenvalue engine takes over), -1 on timeout. */
static int nsys_homotopy(GBPoly* const* F, int n, const SysP* SP, int64_t Bc,
                         uint64_t* st, double same_tol, SolSet* out) {
    HcSys H;
    if (!hc_build(F, n, &H)) return 0;
    HcWork w; hc_work_init(&w, &H);
    const size_t P = (size_t)Bc;
    double* er = (double*)malloc(sizeof(double) * P * (size_t)n);
    double* ei = (double*)malloc(sizeof(double) * P * (size_t)n);
    char* ok = (char*)calloc(P, 1);
    char* redo = (char*)malloc(P);
    int* par = (int*)malloc(sizeof(int) * P);
    HcKey* key = (HcKey*)malloc(sizeof(HcKey) * P);
    int* idx = (int*)malloc(sizeof(int) * (size_t)n);
    memset(redo, 1, P);
    /* gamma: a random point on the unit circle */
    double ang = 2.0 * M_PI * (double)((*st = *st * UINT64_C(6364136223846793005)
                                         + UINT64_C(1442695040888963407)) >> 11) * 0x1p-53;
    const double gr = cos(ang), gi = sin(ang);
    int status = 0, clusters = 0, prev_clusters = -1;
    double tol = 1e-8, hmax = 0.1;
    for (;;) {
        /* track the paths marked redo from their start points */
        for (size_t p = 0; p < P; p++) {
            if (!redo[p]) continue;
            size_t q = p;
            for (int i = 0; i < n; i++) {
                int d = H.deg[i];
                idx[i] = (int)(q % (size_t)d); q /= (size_t)d;
                double a = 2.0 * M_PI * idx[i] / d;
                er[p * n + i] = cos(a); ei[p * n + i] = sin(a);
            }
            int r = hc_track(&H, &w, er + p * n, ei + p * n, gr, gi, tol, hmax);
            if (r < 0) { status = -1; goto out; }
            ok[p] = 0;
            if (r == 1) {
                double rr = sys_polish_d(SP, n, er + p * n, ei + p * n);
                ok[p] = rr <= 0x1p-40;
            }
        }
        /* cluster the endpoints: sorted by Re x_0, a neighbour is within the
         * window that a same_tol-close point must lie in */
        size_t nk = 0;
        for (size_t p = 0; p < P; p++) {
            par[p] = (int)p;
            if (ok[p]) { key[nk].key = er[p * n]; key[nk].p = (int)p; nk++; }
        }
        qsort(key, nk, sizeof(HcKey), hc_key_cmp);
        for (size_t a = 0; a < nk; a++) {
            int pa = key[a].p;
            double sa = hypot(er[(size_t)pa * n], ei[(size_t)pa * n]);
            double win = 2.0 * same_tol * (sa > 1.0 ? sa : 1.0) + 1e-300;
            for (size_t b = a + 1; b < nk && key[b].key - key[a].key <= win; b++) {
                int pb = key[b].p;
                double worst = 0.0;
                for (int i = 0; i < n && worst <= same_tol; i++) {
                    double dr = er[(size_t)pa * n + i] - er[(size_t)pb * n + i];
                    double di = ei[(size_t)pa * n + i] - ei[(size_t)pb * n + i];
                    double sy = hypot(er[(size_t)pb * n + i], ei[(size_t)pb * n + i]);
                    double rel = hypot(dr, di) / (sy > 1.0 ? sy : 1.0);
                    if (rel > worst) worst = rel;
                }
                if (worst <= same_tol) par[hc_find(par, pa)] = hc_find(par, pb);
            }
        }
        /* clusters, and the paths to track again */
        int* size = (int*)calloc(P, sizeof(int));
        for (size_t p = 0; p < P; p++) if (ok[p]) size[hc_find(par, (int)p)]++;
        clusters = 0;
        for (size_t p = 0; p < P; p++) if (ok[p] && hc_find(par, (int)p) == (int)p) clusters++;
        for (size_t p = 0; p < P; p++)
            redo[p] = !ok[p] || size[hc_find(par, (int)p)] > 1;
        free(size);
        if ((int64_t)clusters == Bc) { status = 1; break; }
        if (clusters <= prev_clusters) break;          /* no progress */
        prev_clusters = clusters;
        tol *= 0.01; hmax *= 0.25;                     /* tighter round */
    }
    if (status == 1) {
        mpfr_prec_t wp = 64;
        ncpx* coord = (ncpx*)malloc(sizeof(ncpx) * (size_t)n);
        for (int i = 0; i < n; i++) ncpx_init(&coord[i], wp);
        for (size_t p = 0; p < P; p++) {
            for (int i = 0; i < n; i++) ncpx_set_d(&coord[i], er[p * n + i], ei[p * n + i]);
            solset_add(out, coord, 1, wp);
        }
        for (int i = 0; i < n; i++) ncpx_clear(&coord[i]);
        free(coord);
    }
out:
    free(er); free(ei); free(ok); free(redo); free(par); free(key); free(idx);
    free(w.buf);
    hc_free(&H);
    return status;
}

/* ================================================================== *
 *  Eigenvalue attempts
 * ================================================================== */

/* A square system for the Newton polish of an over-determined one: the
 * first n equations plus random combinations of the rest,
 *     s_i = f_i + sum_{j >= n} r_ij f_j.
 * The solutions of F are solutions of s; the polish starts at an eigenvector
 * estimate and every result is verified against all of F. */
static GBPoly** nsys_square_up(GBPoly* const* F, int nF, int n, uint64_t* st) {
    GBPoly** S = (GBPoly**)malloc(sizeof(GBPoly*) * (size_t)n);
    mpq_t r; mpq_init(r);
    for (int i = 0; i < n; i++) {
        GBPoly* acc = gb_poly_copy(F[i]);
        for (int j = n; j < nF; j++) {
            mpq_set_si(r, nsys_rand(st), 1);
            GBPoly* t = gb_poly_scale(F[j], r);
            GBPoly* s = gb_poly_add(acc, t);
            gb_poly_free(t); gb_poly_free(acc);
            acc = s;
        }
        S[i] = acc;
    }
    mpq_clear(r);
    return S;
}

/* One eigenvalue attempt with a fresh random linear form l: eigenvectors of
 * M_l (LAPACK in double when MxD is given, else MPFR at wp from MxF), the
 * coordinates read off them, Newton polish on Ssq (square, n = nvar), and
 * verification by the relative residual on Sfull (nfull equations).  Within
 * the attempt two candidates on one point are a multiple solution when their
 * eigenvalues cluster (else a solution was lost to a neighbour); the
 * distinct points are then merged into acc, a known point keeping the larger
 * multiplicity.  Returns the progress made (new points plus multiplicity
 * gained), -1 when the eigen solver failed, -2 on timeout. */
static int nsys_attempt(const double* MxD, mpfr_t* MxF, int d, int nvar,
                        mpfr_prec_t wp, uint64_t* st, const SysP* Ssq,
                        const SysP* Sfull, int nfull, int verify,
                        long target_bits, SolSet* acc) {
    const bool use_lapack = (MxD != NULL);
    long* cform = (long*)malloc(sizeof(long) * (size_t)nvar);
    /* Coefficients with ~30 random bits: small integers make l(p) = l(q) for
     * distinct solutions of a structured system (Katsura, cyclic) far too
     * likely, and a repeated eigenvalue of M_l has no reliable eigenvectors. */
    for (int i = 0; i < nvar; i++) {
        long a = nsys_rand(st), b = nsys_rand(st), c = nsys_rand(st);
        cform[i] = a * 100000000L + b * 10000L + c;   /* |cform| < 2^30 */
    }
    const size_t dd = (size_t)d * (size_t)d;
    double* Vd = NULL;          /* lapack: eigenvector k = Vd[2(k d + j)..] */
    double* wr = NULL; double* wi = NULL;
    mpfr_t *ev_re = NULL, *ev_im = NULL, *V_re = NULL, *V_im = NULL;
    int est = -1;
    if (use_lapack) {
        double* A = (double*)malloc(sizeof(double) * dd);
        wr = (double*)malloc(sizeof(double) * (size_t)d);
        wi = (double*)malloc(sizeof(double) * (size_t)d);
        double* VR = (double*)malloc(sizeof(double) * dd);
        for (int r = 0; r < d; r++)
            for (int c = 0; c < d; c++) {
                double s = 0.0;
                for (int v = 0; v < nvar; v++)
                    s += ((double)cform[v] * 1e-9) * MxD[(size_t)v * dd + (size_t)r * d + c];
                A[(size_t)r + (size_t)c * d] = s;        /* column-major */
            }
        if (mat_lapack_dgeev(d, A, d, wr, wi, VR, d) == 0) {
            est = 0;
            Vd = (double*)malloc(sizeof(double) * 2 * dd);
            for (int k = 0; k < d; k++) {
                if (wi[k] == 0.0) {
                    for (int j = 0; j < d; j++) {
                        Vd[2 * ((size_t)k * d + j)] = VR[(size_t)j + (size_t)k * d];
                        Vd[2 * ((size_t)k * d + j) + 1] = 0.0;
                    }
                } else if (k + 1 < d && wi[k] > 0.0) {
                    /* a conjugate pair: columns k (real) and k+1 (imaginary) */
                    for (int j = 0; j < d; j++) {
                        double re = VR[(size_t)j + (size_t)k * d];
                        double im = VR[(size_t)j + (size_t)(k + 1) * d];
                        Vd[2 * ((size_t)k * d + j)] = re;
                        Vd[2 * ((size_t)k * d + j) + 1] = im;
                        Vd[2 * ((size_t)(k + 1) * d + j)] = re;
                        Vd[2 * ((size_t)(k + 1) * d + j) + 1] = -im;
                    }
                    k++;
                } else {
                    est = -1; break;                     /* unpaired: give up */
                }
            }
        }
        free(A); free(VR);
    } else {
        mpfr_t* Ml = (mpfr_t*)malloc(sizeof(mpfr_t) * dd);
        mpfr_t cf, tmp; mpfr_init2(cf, wp); mpfr_init2(tmp, wp);
        for (size_t t = 0; t < dd; t++) { mpfr_init2(Ml[t], wp); mpfr_set_zero(Ml[t], 1); }
        for (int v = 0; v < nvar; v++) {
            mpfr_set_si(cf, cform[v], MPFR_RNDN);
            mpfr_div_ui(cf, cf, 1000000000UL, MPFR_RNDN);
            for (size_t t = 0; t < dd; t++) {
                if (mpfr_zero_p(MxF[(size_t)v * dd + t])) continue;
                mpfr_mul(tmp, cf, MxF[(size_t)v * dd + t], MPFR_RNDN);
                mpfr_add(Ml[t], Ml[t], tmp, MPFR_RNDN);
            }
        }
        mpfr_clear(cf); mpfr_clear(tmp);
        ev_re = (mpfr_t*)malloc(sizeof(mpfr_t) * (size_t)d);
        ev_im = (mpfr_t*)malloc(sizeof(mpfr_t) * (size_t)d);
        V_re  = (mpfr_t*)malloc(sizeof(mpfr_t) * dd);
        V_im  = (mpfr_t*)malloc(sizeof(mpfr_t) * dd);
        for (int i = 0; i < d; i++) { mpfr_init2(ev_re[i], wp); mpfr_init2(ev_im[i], wp); }
        for (size_t t = 0; t < dd; t++) { mpfr_init2(V_re[t], wp); mpfr_init2(V_im[t], wp); }
        est = eigen_all_eigenvectors_real_mpfr(Ml, (size_t)d, wp, ev_re, ev_im, V_re, V_im);
        for (size_t t = 0; t < dd; t++) mpfr_clear(Ml[t]);
        free(Ml);
    }
    free(cform);
    if (est != 0) {
        free(Vd); free(wr); free(wi);
        if (ev_re) {
            for (int i = 0; i < d; i++) { mpfr_clear(ev_re[i]); mpfr_clear(ev_im[i]); }
            for (size_t t = 0; t < dd; t++) { mpfr_clear(V_re[t]); mpfr_clear(V_im[t]); }
            free(ev_re); free(ev_im); free(V_re); free(V_im);
        }
        return -1;
    }

    double tol = pow(2.0, -0.5 * (double)target_bits);   /* relative residual */
    double same_tol = 4.0 * tol;                          /* duplicate point  */

    /* this attempt's distinct points, their eigenvalues and multiplicities */
    SolSet loc; memset(&loc, 0, sizeof loc); loc.nvar = nvar;
    double* lre = (double*)malloc(sizeof(double) * (size_t)d);
    double* lim = (double*)malloc(sizeof(double) * (size_t)d);
    int timed_out = 0;

    ncpx* vk = (ncpx*)malloc(sizeof(ncpx) * (size_t)d);
    if (!use_lapack) for (int t = 0; t < d; t++) ncpx_init(&vk[t], wp);
    ncpx* coord = (ncpx*)malloc(sizeof(ncpx) * (size_t)nvar);
    for (int i = 0; i < nvar; i++) ncpx_init(&coord[i], wp);
    ncpx prod, pivot, num;
    ncpx_init(&prod, wp); ncpx_init(&pivot, wp); ncpx_init(&num, wp);
    mpfr_t bestm, mag; mpfr_init2(bestm, wp); mpfr_init2(mag, wp);
    double* xdr = (double*)malloc(sizeof(double) * 2 * (size_t)nvar);
    double* xdi = xdr + nvar;
    double* fsc = (double*)malloc(sizeof(double) * (size_t)(nfull ? nfull : 1));
    ncpx* fv = (ncpx*)malloc(sizeof(ncpx) * (size_t)(nfull ? nfull : 1));
    for (int i = 0; i < nfull; i++) ncpx_init(&fv[i], wp);

    for (int k = 0; k < d; k++) {
        if ((k & 15) == 0 && tc_deadline_passed()) { timed_out = 1; break; }
        /* x_i(p_k) = (M_{x_i} v_k)[j*] / v_k[j*], j* the largest component */
        if (use_lapack) {
            const double* v = Vd + 2 * (size_t)k * d;
            int jstar = 0; double best = -1.0;
            for (int j = 0; j < d; j++) {
                double m = hypot(v[2 * j], v[2 * j + 1]);
                if (m > best) { best = m; jstar = j; }
            }
            double pr = v[2 * jstar], pi = v[2 * jstar + 1], den = pr * pr + pi * pi;
            for (int i = 0; i < nvar; i++) {
                const double* row = MxD + (size_t)i * dd + (size_t)jstar * d;
                double nr = 0.0, ni = 0.0;
                for (int m = 0; m < d; m++) { nr += row[m] * v[2 * m]; ni += row[m] * v[2 * m + 1]; }
                xdr[i] = (nr * pr + ni * pi) / den;
                xdi[i] = (ni * pr - nr * pi) / den;
                mpfr_set_d(coord[i].re, xdr[i], MPFR_RNDN);
                mpfr_set_d(coord[i].im, xdi[i], MPFR_RNDN);
            }
        } else {
            int jstar = 0;
            mpfr_set_si(bestm, -1, MPFR_RNDN);
            for (int j = 0; j < d; j++) {
                mpfr_set(vk[j].re, V_re[(size_t)k * d + j], MPFR_RNDN);
                mpfr_set(vk[j].im, V_im[(size_t)k * d + j], MPFR_RNDN);
                mpfr_hypot(mag, vk[j].re, vk[j].im, MPFR_RNDN);
                if (mpfr_cmp(mag, bestm) > 0) { mpfr_set(bestm, mag, MPFR_RNDN); jstar = j; }
            }
            mpfr_set(pivot.re, vk[jstar].re, MPFR_RNDN);
            mpfr_set(pivot.im, vk[jstar].im, MPFR_RNDN);
            for (int i = 0; i < nvar; i++) {
                mpfr_set_zero(num.re, 1); mpfr_set_zero(num.im, 1);
                const mpfr_t* Mi = MxF + (size_t)i * dd;
                for (int m = 0; m < d; m++) {
                    mpfr_mul(prod.re, Mi[(size_t)jstar * d + m], vk[m].re, MPFR_RNDN);
                    mpfr_mul(prod.im, Mi[(size_t)jstar * d + m], vk[m].im, MPFR_RNDN);
                    mpfr_add(num.re, num.re, prod.re, MPFR_RNDN);
                    mpfr_add(num.im, num.im, prod.im, MPFR_RNDN);
                }
                ncpx_div(&coord[i], &num, &pivot, wp);
            }
        }

        /* Polish on the (squared-up) original equations, then verify: the
         * relative residual (the size of f against the terms it cancels). */
        double rr = INFINITY;
        bool done = false;
        if (use_lapack) {
            /* a double seed: polish it in double first (sys_polish_d) */
            double rd = sys_polish_d(Ssq, nvar, xdr, xdi);
            if (rd <= 0x1p-40) {
                for (int i = 0; i < nvar; i++) {
                    mpfr_set_d(coord[i].re, xdr[i], MPFR_RNDN);
                    mpfr_set_d(coord[i].im, xdi[i], MPFR_RNDN);
                }
                /* a machine result: the double polish is the polish */
                if (target_bits <= 53) { rr = rd; done = true; }
            }
        }
        if (!done) rr = sys_polish(Ssq, nvar, coord, wp);
        if (Sfull != Ssq) {                 /* over-determined: all of F */
            sys_eval(Sfull, nfull, nvar, coord, wp, fv, NULL, fsc);
            double rf = sys_relres(fv, fsc, nfull);
            if (rf > rr) rr = rf;
        }
        bool pass = !verify || rr <= tol;
        if (!pass) continue;

        double lr = use_lapack ? wr[k] : mpfr_get_d(ev_re[k], MPFR_RNDN);
        double li = use_lapack ? wi[k] : mpfr_get_d(ev_im[k], MPFR_RNDN);
        int dup = solset_find(&loc, coord, same_tol);
        if (dup >= 0) {
            /* A multiple solution: its eigenvalues cluster.  Two
             * well-separated eigenvalues on one point: a solution lost. */
            double dl = hypot(lr - lre[dup], li - lim[dup]);
            double sl = hypot(lr, li);
            if (dl <= 0x1p-16 * (1.0 + sl)) { loc.mult[dup]++; loc.total++; }
            continue;
        }
        int s = solset_add(&loc, coord, 1, wp);
        lre[s] = lr; lim[s] = li;
    }

    /* merge into acc */
    int progress = 0;
    for (int s = 0; s < loc.n; s++) {
        const ncpx* x = loc.x + (size_t)s * nvar;
        int g = solset_find(acc, x, same_tol);
        if (g < 0) { solset_add(acc, x, loc.mult[s], wp); progress += loc.mult[s]; }
        else if (loc.mult[s] > acc->mult[g]) {
            progress += loc.mult[s] - acc->mult[g];
            acc->total += loc.mult[s] - acc->mult[g];
            acc->mult[g] = loc.mult[s];
        }
    }
    solset_clear(&loc);
    free(lre); free(lim);

    for (int i = 0; i < nfull; i++) ncpx_clear(&fv[i]);
    free(fv); free(fsc);
    mpfr_clear(bestm); mpfr_clear(mag);
    free(xdr);
    if (!use_lapack) for (int t = 0; t < d; t++) ncpx_clear(&vk[t]);
    free(vk);
    for (int i = 0; i < nvar; i++) ncpx_clear(&coord[i]);
    free(coord);
    ncpx_clear(&prod); ncpx_clear(&pivot); ncpx_clear(&num);
    free(Vd); free(wr); free(wi);
    if (ev_re) {
        for (int i = 0; i < d; i++) { mpfr_clear(ev_re[i]); mpfr_clear(ev_im[i]); }
        for (size_t t = 0; t < dd; t++) { mpfr_clear(V_re[t]); mpfr_clear(V_im[t]); }
        free(ev_re); free(ev_im); free(V_re); free(V_im);
    }
    return timed_out ? -2 : progress;
}

/* The standard monomials of a reduced basis G (nv variables) by breadth
 * first search from 1: a monomial is standard when no leading monomial
 * divides it; the staircase of a zero-dimensional ideal is finite.  Used on
 * the gb_buchberger route (no FLINT). */
static int nsys_staircase(GBPoly* const* G, size_t nG, int nv, int** B_out) {
    MonoTab T; mt_init(&T, nv);
    int* e = (int*)calloc((size_t)nv, sizeof(int));
    mt_add(&T, e);
    for (int i = 0; i < T.n; i++) {
        if ((i & 255) == 0 && tc_deadline_passed()) { free(e); mt_clear(&T); return -1; }
        for (int v = 0; v < nv; v++) {
            memcpy(e, T.ex + (size_t)i * nv, sizeof(int) * (size_t)nv);
            e[v]++;
            bool standard = true;
            for (size_t g = 0; g < nG && standard; g++) {
                const int* lm = gb_poly_lm(G[g]);
                if (!lm) continue;
                bool div = true;
                for (int k = 0; k < nv && div; k++) if (lm[k] > e[k]) div = false;
                if (div) standard = false;
            }
            if (standard) mt_add(&T, e);
        }
    }
    free(e);
    int d = T.n;
    *B_out = (int*)malloc(sizeof(int) * (size_t)d * (size_t)nv);
    memcpy(*B_out, T.ex, sizeof(int) * (size_t)d * (size_t)nv);
    mt_clear(&T);
    return d;
}

/* The rule-lists of the accepted solutions (reals_only drops the non-real
 * ones; max_roots < 0 keeps all; a multiple solution repeats). */
static Expr* nsys_solutions_expr(const SolSet* best, Expr** vars, int nvar,
                                 bool reals_only, bool want_machine,
                                 long target_bits, long max_roots) {
    double verify_tol = pow(2.0, -0.5 * (double)target_bits);
    Expr** sols = (Expr**)malloc(sizeof(Expr*) * (size_t)(best->total ? best->total : 1));
    int nsol = 0;
    for (int s = 0; s < best->n && (max_roots < 0 || nsol < max_roots); s++) {
        const ncpx* coord = best->x + (size_t)s * nvar;
        if (reals_only) {
            bool real_ok = true;
            for (int i = 0; i < nvar; i++) {
                double im = fabs(mpfr_get_d(coord[i].im, MPFR_RNDN));
                double re = fabs(mpfr_get_d(coord[i].re, MPFR_RNDN));
                if (im > verify_tol * (1.0 + re)) { real_ok = false; break; }
            }
            if (!real_ok) continue;
        }
        for (int rep = 0; rep < best->mult[s] && (max_roots < 0 || nsol < max_roots); rep++) {
            Expr** rules = (Expr**)malloc(sizeof(Expr*) * (size_t)nvar);
            for (int i = 0; i < nvar; i++) {
                Expr* val;
                double re = mpfr_get_d(coord[i].re, MPFR_RNDN);
                double im = mpfr_get_d(coord[i].im, MPFR_RNDN);
                bool is_real = reals_only || fabs(im) <= verify_tol * (1.0 + fabs(re));
                /* a real part below the value's own last bit (|re| < 2^-p |z|)
                 * is rounding noise of the polish: a purely imaginary value */
                bool is_imag = !is_real && fabs(re) <= ldexp(fabs(im), -(int)target_bits);
                if (want_machine) {
                    if (is_imag) re = 0.0;
                    if (is_real) val = expr_new_real(re);
                    else val = expr_new_function(expr_new_symbol(SYM_Complex),
                                  (Expr*[]){ expr_new_real(re), expr_new_real(im) }, 2);
                } else {
                    mpfr_t rr, ii; mpfr_init2(rr, target_bits); mpfr_init2(ii, target_bits);
                    if (is_imag) mpfr_set_zero(rr, 1);
                    else         mpfr_set(rr, coord[i].re, MPFR_RNDN);
                    if (is_real) mpfr_set_zero(ii, 1);
                    else         mpfr_set(ii, coord[i].im, MPFR_RNDN);
                    val = numeric_mpfr_make_complex(rr, ii);
                    mpfr_clear(rr); mpfr_clear(ii);
                }
                rules[i] = expr_new_function(expr_new_symbol(SYM_Rule),
                               (Expr*[]){ expr_copy(vars[i]), val }, 2);
            }
            sols[nsol++] = expr_new_function(expr_new_symbol(SYM_List), rules, (size_t)nvar);
            free(rules);
        }
    }
    Expr* out = expr_new_function(expr_new_symbol(SYM_List), sols, (size_t)nsol);
    free(sols);
    return out;
}

/* Raise every accepted solution to the working precision: Newton at wp on
 * the square system from its (double) value, verified to the target.  false
 * when one does not verify. */
static bool nsys_refine_all(SolSet* s, const SysP* S, int nvar, mpfr_prec_t wp,
                            long target_bits) {
    double tol = pow(2.0, -0.5 * (double)target_bits);
    ncpx* x = (ncpx*)malloc(sizeof(ncpx) * (size_t)nvar);
    for (int i = 0; i < nvar; i++) ncpx_init(&x[i], wp);
    bool ok = true;
    for (int k = 0; k < s->n && ok; k++) {
        if ((k & 15) == 0 && tc_deadline_passed()) { ok = false; break; }
        ncpx* y = s->x + (size_t)k * nvar;
        for (int i = 0; i < nvar; i++) ncpx_set(&x[i], &y[i]);
        double rr = sys_polish(S, nvar, x, wp);
        if (!(rr <= tol)) { ok = false; break; }
        for (int i = 0; i < nvar; i++) {
            ncpx_clear(&y[i]); ncpx_init(&y[i], wp); ncpx_set(&y[i], &x[i]);
        }
    }
    for (int i = 0; i < nvar; i++) ncpx_clear(&x[i]);
    free(x);
    return ok;
}

Expr* nsolve_polynomial_system(Expr** polys, int npoly, Expr** vars, int nvar,
                               NSysMethod method, bool reals_only,
                               bool want_machine, long bits, long max_roots,
                               int verify, unsigned long seed, int* dim_out) {
    if (dim_out) *dim_out = 0;
    if (npoly < 1 || nvar < 1) return NULL;

    GBOrder order = GB_ORDER_GREVLEX;

    /* 1. Convert each polynomial to a GBPoly over Q. */
    GBPoly** F = (GBPoly**)malloc(sizeof(GBPoly*) * (size_t)npoly);
    int nF = 0;
    bool conv_ok = true;
    for (int i = 0; i < npoly; i++) {
        GBPoly* g = gb_from_expr(polys[i], vars, nvar, order, 0, NULL);
        if (!g) { conv_ok = false; break; }
        if (!gb_poly_is_zero(g)) F[nF++] = g;
        else gb_poly_free(g);
    }
    if (!conv_ok || nF == 0) {
        for (int i = 0; i < nF; i++) gb_poly_free(F[i]);
        free(F);
        return NULL;
    }

    long target_bits = want_machine ? 53 : bits;
    long guard = target_bits / 2; if (guard < 32) guard = 32;
    mpfr_prec_t wp = (mpfr_prec_t)(target_bits + guard);
    uint64_t st = seed ? (uint64_t)seed : 1234u;
    double same_tol = 4.0 * pow(2.0, -0.5 * (double)target_bits);

    /* The system for the Newton polish (square) and for verification. */
    SysP* Sfull = sys_build(F, nF, nvar);
    SysP* Ssq = NULL;
    GBPoly** Fsq = NULL;
    if (nF == nvar) Ssq = Sfull;
    else if (nF > nvar) {
        Fsq = nsys_square_up(F, nF, nvar, &st);
        Ssq = sys_build(Fsq, nvar, nvar);
    }

    SolSet acc; memset(&acc, 0, sizeof acc); acc.nvar = nvar;
    Expr* result = NULL;
    bool timed_out = false, have = false;
    int d = -1;
    int* B = NULL;
    GBPoly** G = NULL; size_t nG = 0;
    double* MxD = NULL;
    mpfr_t* MxF = NULL;
    MonoTab Stab; memset(&Stab, 0, sizeof Stab);

    abort_protect_push();

    /* 2. Square systems: the homotopy engines, chosen by structure.
     *
     *   - Total-degree homotopy when the top-degree forms have only the
     *     trivial common zero: no solutions at infinity, the Bezout number
     *     is the exact count, and the test is one Groebner basis of the top
     *     forms modulo a prime (cheap next to anything below).
     *   - Otherwise there are solutions at infinity and the Bezout number
     *     overcounts.  The polyhedral homotopy tracks one path per unit of
     *     mixed volume MV instead -- unless MV cannot be below the Bezout
     *     number: when every Newton polytope is the full simplex d_i Delta
     *     (MV = Bezout exactly, checked without computing MV), or when the
     *     computed MV equals it.  Then the true count is below MV and
     *     tracking could only come up short, so nothing is tracked.
     * Either homotopy returns only an answer it has proved complete;
     * anything else goes to the certified Groebner/eigenvalue engine. */
    bool square = method != NSYS_ENDOMORPHISM && nF == nvar;
    if (square && nsys_no_roots_at_infinity(F, nF)) {
        int64_t Bc = 1;
        bool fits = true;
        for (int i = 0; i < nF && fits; i++) {
            int dg = gbpoly_total_degree(F[i]);
            if (Bc > INT32_MAX / dg) fits = false; else Bc *= dg;
        }
        if (fits) {
            int r = nsys_homotopy(F, nF, Ssq, Bc, &st, same_tol, &acc);
            if (r < 0) timed_out = true;
            else if (r == 1 && (target_bits <= 53 || nsys_refine_all(&acc, Ssq, nvar, wp, target_bits))) {
                have = true; d = (int)Bc;
            } else {
                solset_clear(&acc);
                if (tc_deadline_passed()) timed_out = true;
            }
        }
    } else if (square && !nsys_full_simplices(F, nF)) {
        if (tc_deadline_passed()) { timed_out = true; goto finish; }
        int64_t bez = 1;
        for (int i = 0; i < nF; i++) {
            int dg = gbpoly_total_degree(F[i]);
            if (dg < 1 || bez > INT64_MAX / dg) { bez = INT64_MAX; break; }
            bez *= dg;
        }
        double* roots = NULL; int nr = 0;
        int r = nsph_solve(F, nF, &st, same_tol, bez, &roots, &nr);
        if (r < 0) timed_out = true;
        else if (r == 1) {
            mpfr_prec_t wp0 = 64;
            ncpx* coord = (ncpx*)malloc(sizeof(ncpx) * (size_t)nvar);
            for (int i = 0; i < nvar; i++) ncpx_init(&coord[i], wp0);
            for (int k = 0; k < nr; k++) {
                for (int i = 0; i < nvar; i++)
                    ncpx_set_d(&coord[i], roots[2 * ((size_t)k * nvar + i)],
                               roots[2 * ((size_t)k * nvar + i) + 1]);
                solset_add(&acc, coord, 1, wp0);
            }
            for (int i = 0; i < nvar; i++) ncpx_clear(&coord[i]);
            free(coord);
            if (target_bits <= 53 || nsys_refine_all(&acc, Ssq, nvar, wp, target_bits)) {
                have = true; d = nr;
            } else {
                solset_clear(&acc);
                if (tc_deadline_passed()) timed_out = true;
            }
        }
        free(roots);
    }
    if (have || timed_out) goto finish;
    if (tc_deadline_passed()) { timed_out = true; goto finish; }

    /* 3. The quotient ring: certified reduced DRL basis and staircase. */
    {
        int dim = 0;
        int q = gb_flint_quotient(F, (size_t)nF, &B, &d, &G, &nG, &dim);
        if (q == 2) {                                 /* positive-dimensional */
            if (dim_out) *dim_out = dim;
            goto finish;
        }
        if (q == 0) {
            if (tc_deadline_passed()) { timed_out = true; goto finish; }
            /* the gb_buchberger route (no FLINT) */
            long exp_ov0 = gb_exp_overflow_count();
            G = gb_buchberger(F, (size_t)nF, &nG);
            if (G && gb_exp_overflow_count() != exp_ov0) { gb_basis_free(G, nG); G = NULL; nG = 0; }
            if (!G || nG == 0) { if (G) gb_basis_free(G, nG); G = NULL; nG = 0; goto finish; }
            bool unit = false;
            for (size_t i = 0; i < nG; i++)
                if (gb_poly_is_constant(G[i]) && !gb_poly_is_zero(G[i])) unit = true;
            if (unit) { d = 0; }
            else {
                int* lms = (int*)malloc(sizeof(int) * nG * (size_t)nvar);
                for (size_t i = 0; i < nG; i++)
                    memcpy(lms + i * (size_t)nvar, gb_poly_lm(G[i]), sizeof(int) * (size_t)nvar);
                char* inU = (char*)calloc((size_t)nvar, 1);
                int dm = mono_dim_rec(lms, (int)nG, nvar, 0, inU, 0, -1);
                free(inU); free(lms);
                if (dm > 0) { if (dim_out) *dim_out = dm; goto finish; }
                d = nsys_staircase(G, nG, nvar, &B);
                if (d < 0) { timed_out = true; goto finish; }
            }
        }
    }
    if (d == 0) {                                     /* <1>: no solutions */
        result = expr_new_function(expr_new_symbol(SYM_List), NULL, 0);
        goto finish;
    }
    if (!Ssq) goto finish;      /* fewer equations than variables: not zero-dim */

    /* 4. Eigenvalue attempts.  LAPACK seeds from double matrices first, with
     * a fresh linear form each time, as long as one adds solutions; then
     * MPFR eigenvectors at the working precision, doubled when an attempt
     * gains nothing.  The quotient dimension d is the solution count with
     * multiplicity, so completeness is known. */
    mt_init(&Stab, nvar);
    for (int j = 0; j < d; j++) mt_add(&Stab, B + (size_t)j * nvar);
    if (nsys_build_matrices(B, d, nvar, &Stab, G, nG, 0, &MxD, NULL)) {
        for (;;) {
            int r = nsys_attempt(MxD, NULL, d, nvar, wp, &st, Ssq, Sfull, nF, verify,
                                 target_bits, &acc);
            if (r == -2) { timed_out = true; break; }
            if (r <= 0 || acc.total >= d) break;
        }
    }
    if (!timed_out && acc.total < d && tc_deadline_passed()) timed_out = true;
    if (!timed_out && acc.total < d) {
        int stall = 0;
        mpfr_prec_t mwp = wp;
        while (acc.total < d) {
            if (tc_deadline_passed()) { timed_out = true; break; }
            if (!MxF && !nsys_build_matrices(B, d, nvar, &Stab, G, nG, mwp, NULL, &MxF)) {
                if (tc_deadline_passed()) timed_out = true;
                break;
            }
            int r = nsys_attempt(NULL, MxF, d, nvar, mwp, &st, Ssq, Sfull, nF, verify,
                                 target_bits, &acc);
            if (r == -2) { timed_out = true; break; }
            if (r > 0) { stall = 0; continue; }
            if (++stall >= 2) break;
            nsys_free_mpfr_matrices(MxF, nvar, d); MxF = NULL;
            mwp *= 2;
        }
    }
    /* No accepted solution though the quotient ring is non-trivial: signal
     * failure (NULL) so the caller can fall back to the elimination method
     * (rather than reporting a false empty set). */
    if (!timed_out && acc.n > 0) have = true;

finish:
    abort_protect_pop();
    if (timed_out) tc_note_deadline();
    if (have && !timed_out)
        result = nsys_solutions_expr(&acc, vars, nvar, reals_only, want_machine,
                                     target_bits, max_roots);
    solset_clear(&acc);
    free(MxD);
    nsys_free_mpfr_matrices(MxF, nvar, d);
    if (Stab.tab) mt_clear(&Stab);
    free(B);
    if (G) gb_basis_free(G, nG);
    if (Ssq && Ssq != Sfull) sys_free(Ssq, nvar);
    sys_free(Sfull, nF);
    if (Fsq) { for (int i = 0; i < nvar; i++) gb_poly_free(Fsq[i]); free(Fsq); }
    for (int i = 0; i < nF; i++) gb_poly_free(F[i]);
    free(F);
    return result;
}
#else /* !USE_MPFR */
/* Without MPFR the ncpx (arbitrary-precision complex) eigenvalue engine is
 * unavailable; return NULL so the caller falls back to the elimination method. */
Expr* nsolve_polynomial_system(Expr** polys, int npoly, Expr** vars, int nvar,
                               NSysMethod method, bool reals_only,
                               bool want_machine, long bits, long max_roots,
                               int verify, unsigned long seed, int* dim_out) {
    (void)polys; (void)npoly; (void)vars; (void)nvar; (void)method;
    (void)reals_only; (void)want_machine; (void)bits; (void)max_roots;
    (void)verify; (void)seed;
    if (dim_out) *dim_out = 0;
    return NULL;
}
#endif /* USE_MPFR */

/* ================================================================== *
 *  Elimination / triangular method (Method -> "Symbolic"; also the
 *  eigenvalue method's fallback).  A lexicographic Gröbner basis is
 *  triangular for a shape-position ideal: solve the univariate generator
 *  in the last variable with NRoots, back-substitute, and recurse,
 *  verifying every completed tuple against the original residuals.
 * ================================================================== */

/* Numeric roots of a univariate residual `uni` in `var` via NRoots.  Returns
 * a freshly malloc'd array of value Exprs (owned); count in *out_n.  NULL/0
 * when NRoots cannot reduce `uni` (e.g. it is constant). */
static Expr** elim_nroots(Expr* uni, Expr* var, bool want_machine,
                          long target_bits, int* out_n) {
    *out_n = 0;
    Expr* eqn = expr_new_function(expr_new_symbol(SYM_Equal),
                    (Expr*[]){ expr_copy(uni), expr_new_integer(0) }, 2);
    Expr* call;
    if (!want_machine) {
        Expr* pg = expr_new_function(expr_new_symbol(SYM_Rule),
                       (Expr*[]){ expr_new_symbol(SYM_PrecisionGoal),
                                  expr_new_real(numeric_bits_to_digits(target_bits)) }, 2);
        call = expr_new_function(expr_new_symbol(SYM_NRoots),
                   (Expr*[]){ eqn, expr_copy(var), pg }, 3);
    } else {
        call = expr_new_function(expr_new_symbol(SYM_NRoots),
                   (Expr*[]){ eqn, expr_copy(var) }, 2);
    }
    Expr* r = builtin_nroots(call);
    expr_free(call);
    if (!r) return NULL;
    if (r->type == EXPR_SYMBOL) { expr_free(r); return NULL; } /* True / False */

    Expr** vals = NULL; int n = 0, cap = 0;
    Expr** eqs; size_t neq; Expr* single[1];
    if (r->type == EXPR_FUNCTION && r->data.function.head->type == EXPR_SYMBOL
        && r->data.function.head->data.symbol.name == SYM_Or) {
        eqs = r->data.function.args; neq = r->data.function.arg_count;
    } else { single[0] = r; eqs = single; neq = 1; }
    for (size_t i = 0; i < neq; i++) {
        Expr* e = eqs[i];
        if (e->type == EXPR_FUNCTION && e->data.function.head->type == EXPR_SYMBOL
            && e->data.function.head->data.symbol.name == SYM_Equal
            && e->data.function.arg_count == 2) {
            if (n == cap) { cap = cap ? cap * 2 : 4; vals = realloc(vals, sizeof(Expr*) * (size_t)cap); }
            vals[n++] = expr_copy(e->data.function.args[1]);
        }
    }
    expr_free(r);
    *out_n = n;
    return vals;
}

typedef struct {
    Expr** orig; int norig;
    Expr** gb;   int ngb;
    Expr** vars; int nvar;
    bool   reals_only, want_machine;
    long   target_bits, max_roots;
    long   work_bits;  /* NRoots / back-substitution precision of this pass */
    double tol;
    Expr** sols; int nsol, solcap;
    bool failed;       /* a branch could not be completed: decline        */
    long counted;      /* verified complete tuples (real or not)          */
    void* pol;         /* ElimPolish (MPFR builds), or NULL               */
} ElimCtx;

#ifdef USE_MPFR
/* Newton polish of each completed tuple on the original system: the
 * back-substituted values carry the error of every NRoots call above them,
 * and a residual test of the raw values dropped correct solutions (quads-5
 * returned 16 of its 32). */
typedef struct { SysP* Ssq; SysP* Sfull; int nfull; GBPoly** Fsq; mpfr_prec_t wp; } ElimPolish;

/* A numeric value into z; false when it is not a number. */
static bool elim_value_to_ncpx(const Expr* v, ncpx* z) {
    if (v->type == EXPR_FUNCTION && v->data.function.head->type == EXPR_SYMBOL
        && v->data.function.head->data.symbol.name == SYM_Complex
        && v->data.function.arg_count == 2) {
        ncpx a, b; ncpx_init(&a, mpfr_get_prec(z->re)); ncpx_init(&b, mpfr_get_prec(z->re));
        bool ok = elim_value_to_ncpx(v->data.function.args[0], &a)
               && elim_value_to_ncpx(v->data.function.args[1], &b);
        if (ok) { mpfr_set(z->re, a.re, MPFR_RNDN); mpfr_set(z->im, b.re, MPFR_RNDN); }
        ncpx_clear(&a); ncpx_clear(&b);
        return ok;
    }
    mpfr_set_zero(z->im, 1);
    switch (v->type) {
    case EXPR_INTEGER: mpfr_set_si(z->re, (long)v->data.integer, MPFR_RNDN); return true;
    case EXPR_BIGINT:  mpfr_set_z(z->re, v->data.bigint, MPFR_RNDN); return true;
    case EXPR_REAL:    mpfr_set_d(z->re, v->data.real, MPFR_RNDN); return true;
    case EXPR_MPFR:    mpfr_set(z->re, v->data.mpfr, MPFR_RNDN); return true;
    default: break;
    }
    if (v->type == EXPR_FUNCTION && v->data.function.head->type == EXPR_SYMBOL
        && v->data.function.head->data.symbol.name == SYM_Rational
        && v->data.function.arg_count == 2) {
        mpq_t q; mpq_init(q);
        mpz_t a; mpz_init(a);
        bool ok = expr_is_integer_like(v->data.function.args[0])
               && expr_is_integer_like(v->data.function.args[1]);
        if (ok) {
            expr_to_mpz(v->data.function.args[0], a); mpq_set_num(q, a);
            expr_to_mpz(v->data.function.args[1], a);
        }
        if (ok && mpz_sgn(a) != 0) { mpq_set_den(q, a); mpq_canonicalize(q); mpfr_set_q(z->re, q, MPFR_RNDN); }
        else ok = false;
        mpz_clear(a); mpq_clear(q);
        return ok;
    }
    return false;
}
#endif

/* A machine or arbitrary-precision number, possibly Complex / Rational. */
static bool elim_value_is_number(const Expr* v) {
    if (!v) return false;
    if (v->type == EXPR_INTEGER || v->type == EXPR_BIGINT || v->type == EXPR_REAL) return true;
#ifdef USE_MPFR
    if (v->type == EXPR_MPFR) return true;
#endif
    if (v->type == EXPR_FUNCTION && v->data.function.head->type == EXPR_SYMBOL
        && (v->data.function.head->data.symbol.name == SYM_Complex
            || v->data.function.head->data.symbol.name == SYM_Rational)) {
        for (size_t i = 0; i < v->data.function.arg_count; i++)
            if (!elim_value_is_number(v->data.function.args[i])) return false;
        return true;
    }
    return false;
}

/* True iff e is a polynomial expression in `var` whose coefficients are all
 * numbers: its only symbol is var, under Plus / Times / Power.  An Overflow[]
 * or Indeterminate coefficient (a substitution into a basis with enormous
 * coefficients) is not, and must not reach NRoots (NRoots::nnum). */
static bool elim_numeric_poly(const Expr* e, const Expr* var) {
    if (elim_value_is_number(e)) return true;
    if (e->type == EXPR_SYMBOL) return expr_eq((Expr*)e, (Expr*)var);
    if (e->type != EXPR_FUNCTION || e->data.function.head->type != EXPR_SYMBOL) return false;
    const char* h = e->data.function.head->data.symbol.name;
    if (h != SYM_Plus && h != SYM_Times && h != SYM_Power) return false;
    for (size_t i = 0; i < e->data.function.arg_count; i++)
        if (!elim_numeric_poly(e->data.function.args[i], var)) return false;
    return true;
}

static bool value_is_complex(const Expr* v) {
    return v->type == EXPR_FUNCTION
        && v->data.function.head->type == EXPR_SYMBOL
        && v->data.function.head->data.symbol.name == SYM_Complex;
}

/* `assigned` is a List of rules (x->val) for the last `depth` variables. */
static void elim_rec(ElimCtx* c, Expr* assigned, int depth) {
    if (c->failed) return;
    if (c->max_roots >= 0 && c->nsol >= c->max_roots) return;
    if (tc_deadline_passed()) { c->failed = true; return; }

    if (depth == c->nvar) {
        /* the values in variable order (borrowed) */
        Expr** val = (Expr**)calloc((size_t)c->nvar + 1, sizeof(Expr*));
        for (int i = 0; i < c->nvar; i++)
            for (size_t a = 0; a < assigned->data.function.arg_count; a++) {
                Expr* rule = assigned->data.function.args[a];
                if (expr_eq(rule->data.function.args[0], c->vars[i])) {
                    val[i] = rule->data.function.args[1]; break;
                }
            }
        Expr** out = (Expr**)calloc((size_t)c->nvar + 1, sizeof(Expr*));
        bool verified = false, is_real = true;
        double vt = pow(2.0, -0.5 * (double)c->target_bits);
        (void)vt;                               /* the MPFR polish only */
#ifdef USE_MPFR
        if (c->pol) {
            ElimPolish* P = (ElimPolish*)c->pol;
            ncpx* x = (ncpx*)malloc(sizeof(ncpx) * ((size_t)c->nvar + 1));
            bool conv = true;
            for (int i = 0; i < c->nvar; i++) {
                ncpx_init(&x[i], P->wp);
                if (!val[i] || !elim_value_to_ncpx(val[i], &x[i])) conv = false;
            }
            if (conv) {
                double rr = sys_polish(P->Ssq, c->nvar, x, P->wp);
                if (P->Sfull != P->Ssq) {
                    ncpx* f = (ncpx*)malloc(sizeof(ncpx) * (size_t)P->nfull);
                    double* sc = (double*)malloc(sizeof(double) * (size_t)P->nfull);
                    for (int i = 0; i < P->nfull; i++) ncpx_init(&f[i], P->wp);
                    sys_eval(P->Sfull, P->nfull, c->nvar, x, P->wp, f, NULL, sc);
                    double rf = sys_relres(f, sc, P->nfull);
                    if (rf > rr) rr = rf;
                    for (int i = 0; i < P->nfull; i++) ncpx_clear(&f[i]);
                    free(f); free(sc);
                }
                verified = rr <= vt;
                for (int i = 0; i < c->nvar && verified; i++) {
                    double re = mpfr_get_d(x[i].re, MPFR_RNDN), im = mpfr_get_d(x[i].im, MPFR_RNDN);
                    bool real = fabs(im) <= vt * (1.0 + fabs(re));
                    if (!real) is_real = false;
                    if (c->want_machine) {
                        out[i] = real ? expr_new_real(re)
                               : expr_new_function(expr_new_symbol(SYM_Complex),
                                     (Expr*[]){ expr_new_real(re), expr_new_real(im) }, 2);
                    } else {
                        mpfr_t rr2, ii; mpfr_init2(rr2, c->target_bits); mpfr_init2(ii, c->target_bits);
                        mpfr_set(rr2, x[i].re, MPFR_RNDN);
                        if (real) mpfr_set_zero(ii, 1); else mpfr_set(ii, x[i].im, MPFR_RNDN);
                        out[i] = numeric_mpfr_make_complex(rr2, ii);
                        mpfr_clear(rr2); mpfr_clear(ii);
                    }
                }
            }
            for (int i = 0; i < c->nvar; i++) ncpx_clear(&x[i]);
            free(x);
        }
#endif
        if (!verified) {
            /* not polishable (or the polish stalled at a multiple root):
             * the raw values against the original residuals */
            for (int i = 0; i < c->nvar; i++) if (out[i]) { expr_free(out[i]); out[i] = NULL; }
            is_real = true;
            verified = c->work_bits == c->target_bits
                    && residual_with_rules(c->orig, c->norig, assigned) <= c->tol;
            for (int i = 0; i < c->nvar && verified; i++) {
                out[i] = val[i] ? expr_copy(val[i]) : expr_new_integer(0);
                if (value_is_complex(out[i])) is_real = false;
            }
        }
        free(val);
        if (verified) c->counted++;
        if (!verified || (c->reals_only && !is_real)) {
            for (int i = 0; i < c->nvar; i++) if (out[i]) expr_free(out[i]);
            free(out);
            return;
        }
        Expr** rules = (Expr**)malloc(sizeof(Expr*) * (size_t)c->nvar);
        for (int i = 0; i < c->nvar; i++)
            rules[i] = expr_new_function(expr_new_symbol(SYM_Rule),
                          (Expr*[]){ expr_copy(c->vars[i]), out[i] }, 2);
        free(out);
        if (c->nsol == c->solcap) {
            c->solcap = c->solcap ? c->solcap * 2 : 8;
            c->sols = realloc(c->sols, sizeof(Expr*) * (size_t)c->solcap);
        }
        c->sols[c->nsol++] = expr_new_function(expr_new_symbol(SYM_List),
                                               rules, (size_t)c->nvar);
        free(rules);
        return;
    }

    Expr* tvar = c->vars[c->nvar - 1 - depth];
    /* Lowest-degree generator that, after substituting the assigned (higher)
     * variables, is a non-constant polynomial in tvar ALONE — i.e. free of
     * the other still-unassigned variables vars[0 .. nvar-2-depth].  (Without
     * the freeness check, is_polynomial treats a remaining variable as a
     * symbolic coefficient, and NRoots then chokes on it.) */
    Expr* best = NULL; int bestdeg = 0;
    for (int g = 0; g < c->ngb; g++) {
        Expr* ra = expr_new_function(expr_new_symbol(SYM_ReplaceAll),
                       (Expr*[]){ expr_copy(c->gb[g]), expr_copy(assigned) }, 2);
        Expr* sub = eval_and_free(ra);
        bool usable = is_polynomial(sub, &tvar, 1)
                   && get_degree_poly(sub, tvar) >= 1
                   && elim_numeric_poly(sub, tvar);
        for (int j = 0; usable && j <= c->nvar - 2 - depth; j++)
            if (contains_any_symbol_from(sub, c->vars[j])) usable = false;
        if (usable) {
            int dg = get_degree_poly(sub, tvar);
            if (best == NULL || dg < bestdeg) {
                if (best) expr_free(best);
                best = sub; bestdeg = dg; continue;
            }
        }
        expr_free(sub);
    }
    /* No triangular generator on this branch: its solutions cannot be
     * enumerated, so the whole answer would be incomplete -- decline. */
    if (!best) { c->failed = true; return; }

    int nv = 0;
    Expr** vals = elim_nroots(best, tvar, c->work_bits <= 53, c->work_bits, &nv);
    expr_free(best);
    if (!vals) { c->failed = true; return; }
    for (int i = 0; i < nv; i++)
        if (!elim_value_is_number(vals[i])) c->failed = true;
    /* every branch, real or not: completeness is counted on all of them,
     * and a real solution may pass through a complex partial value only
     * by rounding (the polish decides) */
    for (int i = 0; i < nv && !c->failed; i++) {
        {
            size_t na = assigned->data.function.arg_count;
            Expr** na2 = (Expr**)malloc(sizeof(Expr*) * (na + 1));
            for (size_t a = 0; a < na; a++) na2[a] = expr_copy(assigned->data.function.args[a]);
            na2[na] = expr_new_function(expr_new_symbol(SYM_Rule),
                          (Expr*[]){ expr_copy(tvar), expr_copy(vals[i]) }, 2);
            Expr* na_list = expr_new_function(expr_new_symbol(SYM_List), na2, na + 1);
            free(na2);
            elim_rec(c, na_list, depth + 1);
            expr_free(na_list);
        }
    }
    for (int i = 0; i < nv; i++) expr_free(vals[i]);
    free(vals);
}

Expr* nsolve_system_eliminate(Expr** polys, int npoly, Expr** vars, int nvar,
                              bool reals_only, bool want_machine, long bits,
                              long max_roots, int verify) {
    (void)verify;
    if (npoly < 1 || nvar < 1) return NULL;

    GBPoly** F = (GBPoly**)malloc(sizeof(GBPoly*) * (size_t)npoly);
    int nF = 0; bool ok = true;
    for (int i = 0; i < npoly; i++) {
        GBPoly* g = gb_from_expr(polys[i], vars, nvar, GB_ORDER_LEX, 0, NULL);
        if (!g) { ok = false; break; }
        if (!gb_poly_is_zero(g)) F[nF++] = g; else gb_poly_free(g);
    }
    if (!ok || nF == 0) {
        for (int i = 0; i < nF; i++) gb_poly_free(F[i]);
        free(F);
        return NULL;
    }

    size_t nG = 0;
    GBPoly** G = gb_groebner_walk(F, (size_t)nF, GB_ORDER_LEX, NULL, &nG);
#define ELIM_FREE_F() do { for (int i_ = 0; i_ < nF; i_++) gb_poly_free(F[i_]); free(F); } while (0)
    if (!G || nG == 0) { if (G) gb_basis_free(G, nG); ELIM_FREE_F(); return NULL; }

    for (size_t i = 0; i < nG; i++)
        if (gb_poly_is_constant(G[i]) && !gb_poly_is_zero(G[i])) {
            gb_basis_free(G, nG);
            ELIM_FREE_F();
            return expr_new_function(expr_new_symbol(SYM_List), NULL, 0);
        }

    /* Zero-dimensional?  Each variable needs a pure-power leading monomial.
     * A positive-dimensional (e.g. underdetermined) ideal is not handled
     * here -> NULL so the caller can fall back to symbolic Solve. */
    {
        int* haspp = (int*)calloc((size_t)nvar, sizeof(int));
        for (size_t i = 0; i < nG; i++) {
            const int* lm = gb_poly_lm(G[i]);
            if (!lm) continue;
            int nz = -1, cnt = 0;
            for (int k = 0; k < nvar; k++) if (lm[k] > 0) { nz = k; cnt++; }
            if (cnt == 1) haspp[nz] = 1;
        }
        bool zerodim = true;
        for (int k = 0; k < nvar; k++) if (!haspp[k]) { zerodim = false; break; }
        free(haspp);
        if (!zerodim) { gb_basis_free(G, nG); ELIM_FREE_F(); return NULL; }
    }

    long target_bits = want_machine ? 53 : bits;
    /* The solution count with multiplicity (the staircase of the Lex basis),
     * and the polish on the original system. */
    long dstair = 0;
#ifdef USE_MPFR
    ElimPolish pol; memset(&pol, 0, sizeof pol);
    bool have_pol = false;
    {
        int* Bst = NULL;
        int dd = nsys_staircase(G, nG, nvar, &Bst);
        free(Bst);
        if (dd > 0) dstair = dd;
        if (nF >= nvar) {
            long guard = target_bits / 2; if (guard < 32) guard = 32;
            pol.wp = (mpfr_prec_t)(target_bits + guard);
            pol.nfull = nF;
            pol.Sfull = sys_build(F, nF, nvar);
            if (nF == nvar) pol.Ssq = pol.Sfull;
            else {
                uint64_t st = 1234u;
                pol.Fsq = nsys_square_up(F, nF, nvar, &st);
                pol.Ssq = sys_build(pol.Fsq, nvar, nvar);
            }
            have_pol = true;
        }
    }
#endif

    Expr** gbE = (Expr**)malloc(sizeof(Expr*) * nG);
    for (size_t i = 0; i < nG; i++) gbE[i] = gb_to_expr(G[i], vars);
    gb_basis_free(G, nG);

    double tol = pow(10.0, -0.5 * numeric_bits_to_digits(target_bits));
    if (tol < 1e-6) tol = 1e-6;

    ElimCtx c;
    c.orig = polys; c.norig = npoly; c.gb = gbE; c.ngb = (int)nG;
    c.vars = vars; c.nvar = nvar; c.reals_only = reals_only;
    c.want_machine = want_machine; c.target_bits = target_bits;
    c.max_roots = max_roots; c.tol = tol;
    c.pol = NULL;
#ifdef USE_MPFR
    if (have_pol) c.pol = &pol;
#endif

    /* Back-substitution passes.  The Lex basis of a dense system has
     * coefficients of hundreds of digits, so machine-precision NRoots and
     * substitution lose solutions (or overflow); a pass short of the
     * staircase count is redone at twice the precision, as long as a pass
     * verifies more solutions than the one before. */
    long score_prev = -2;
    c.work_bits = target_bits;
    for (;;) {
        c.sols = NULL; c.nsol = 0; c.solcap = 0;
        c.failed = false; c.counted = 0;
        Expr* empty = expr_new_function(expr_new_symbol(SYM_List), NULL, 0);
        abort_protect_push();
        elim_rec(&c, empty, 0);
        abort_protect_pop();
        expr_free(empty);
        bool capped_ = c.max_roots >= 0 && c.nsol >= c.max_roots;
        if (!c.failed && c.counted > 0 && (capped_ || c.counted >= dstair)) break;
        long score = c.failed ? -1 : c.counted;
        if (dstair == 0 || score <= score_prev || tc_deadline_passed()) break;
        score_prev = score;
        for (int i = 0; i < c.nsol; i++) expr_free(c.sols[i]);
        free(c.sols);
        c.work_bits *= 2;
    }

    for (size_t i = 0; i < nG; i++) expr_free(gbE[i]);
    free(gbE);

    /* A branch that failed, or no solution at all from a non-unit ideal
     * (every tuple lost to the residual check, not proven absent), or fewer
     * verified solutions than the Lex staircase counts: decline rather than
     * return an incomplete or empty set as if it were the answer. */
#ifdef USE_MPFR
    if (have_pol) {
        if (pol.Ssq != pol.Sfull) sys_free(pol.Ssq, nvar);
        sys_free(pol.Sfull, nF);
        if (pol.Fsq) { for (int i = 0; i < nvar; i++) gb_poly_free(pol.Fsq[i]); free(pol.Fsq); }
    }
#endif
    ELIM_FREE_F();
#undef ELIM_FREE_F
    bool capped = c.max_roots >= 0 && c.nsol >= c.max_roots;
    if (c.failed || c.counted == 0 || (!capped && c.counted < dstair)) {
        if (tc_deadline_passed()) tc_note_deadline();
        for (int i = 0; i < c.nsol; i++) expr_free(c.sols[i]);
        free(c.sols);
        return NULL;
    }

    Expr* out = expr_new_function(expr_new_symbol(SYM_List), c.sols, (size_t)c.nsol);
    free(c.sols);
    return out;
}
