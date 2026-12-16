/*
 * ac_tuitman.c
 * ------------
 * The L-polynomial of a GENERAL plane curve f(X, y) = 0 over GF(p) by p-adic
 * cohomology: Tuitman's algorithm (J. Tuitman, "Counting points on curves
 * using a map to P^1", Math. Comp. 85 (2016) 961-981; "... II", Finite Fields
 * Appl. 45 (2017) 301-322; the design of his pcc_p), in the variant below.
 * It serves c["LPolynomial", Modulus -> p] for every curve that ac_kedlaya.c
 * does not take (neither of degree 2 in y nor a binomial in y with a model of
 * exponents prime to m), and c["LPolynomial", Modulus -> p, "Tuitman"] for any
 * curve (the cross-check against Kedlaya's algorithm).  The result is
 * {a_0 = 1, ..., a_2g}, L(T) = Prod (1 - alpha_i T), #Jac(GF(p)) = L(1).
 *
 * WHY.  Trager's general torsion (src/internal/trager/TorsionGeneral.m) needs
 * the class number h = L(1) at a first good prime.  The place counts
 * (ac_zeta.c) cost about p^g, so above genus 13 at p = 5 a general plane
 * curve had no first prime.  This algorithm costs polynomial time in g and
 * linear time in p.
 *
 * 1. THE MODEL.  The map x : C -> P^1 is moved so that its fibre over
 * infinity is unramified.  Pick a in Z, |a| < p, with f(a, y) of degree
 * n = deg_y f and squarefree mod p.  Put X = a + 1/x and
 *   F(x, y) = x^D f(a + 1/x, y) = Sum_i F_i(x) y^i   (D = deg_X f),
 *   Y = u(x) y,  Q(x, Y) = Y^n + Sum_(i<n) (F_i u^(n-i) / F_n) Y^i,
 * u = c Prod pi^(k_pi) the least scaling with F_n | F_i u^(n-i) (c the content
 * of F_n, pi its prime factors).  Q is monic in Y, in Z[x][Y], birational to f
 * over Q and over GF(p).  The n points over x = infinity are the points over
 * X = a: unramified, and y^k = Y^k / u^k (k < n) is a basis of their
 * semi-local ring over Z_p (the Vandermonde of the roots of f(a, y) mod p).
 *
 * 2. INTEGRAL BASIS.  b_0 = 1, b_1, .., b_(n-1), b_m = Sum_k A_mk Y^k / del_m:
 * a basis of the integral closure of Z_(p)[x] (van Hoeij, ac_intbasis.c, over
 * Q), made NORMAL AT INFINITY by Trager's reduction (while the leading matrix
 * of the b_m in the local basis y^k is singular, a combination
 * Sum_d c_d x^(rho_i - rho_d) b_d replaces the row of largest rho_i).  Then
 * e_m = x^(-rho_m) b_m is a basis of the semi-local ring at infinity, b_0 = 1
 * is the only row of weight 0, and Sum_m rho_m = g + n - 1 (Riemann-Roch).
 * Y^k = Sum_m Winv_km b_m with Winv polynomial; b_i b_j = Sum_k c_ijk b_k.
 *
 * 3. U AND ITS COHOMOLOGY.  r = the squarefree part of disc_Y(Q); U is the
 * curve minus the fibres over the roots of r and over infinity, O(U) the
 * Z_p[x, 1/r]-span of b.  The connection matrix M = r G (d b_j/dx = Sum_k
 * (M_jk / r) b_k) is polynomial: at a point of ramification index e over a
 * root x0, x - x0 = t^e, (x - x0) d/dx t^i = (i/e) t^i.  Every 1-form on U is
 * cohomologous to w . b dx/r, w in Q_p[x]^n (finite reduction, 5), and the
 * exact forms of that shape are exactly phi(v) . b dx/r, phi(v) = r v' + v M,
 * v in Q_p[x]^n (a function with a pole above a root of r has a differential
 * with a pole of order >= 2 there; b dx/r has simple poles).  With the
 * weights wt(w) = max_m (deg w_m + rho_m), the top of phi(v) at weight
 * wt(v) + deg r - 1 is lc(r) wt(v) top(v) (normality; checked exactly on M:
 * deg M_jk + rho_k <= rho_j + deg r - 1 with top coefficient lc(r) rho_j
 * [j = k]).  So every class is represented in
 *   E_red = { w : deg w_m <= deg r - 2 } + Q_p x^(deg r - 1) e_0,
 * which meets the exact forms only in 0: H^1(U) = E_red, of dimension
 * n (deg r - 1) + 1 = 2g + #(removed points) - 1 (Riemann-Hurwitz).
 *
 * 4. H^1(X') BY RESIDUES.  Over a root x0 of r the residue matrix
 * A = M (r')^(-1) mod (x - x0) acts on the fibre of the integral closure,
 * diagonalisably, with eigenvalues i/e in [0, 1); its 0-eigenspace is the
 * value part.  So w . b dx/r has zero residues at every point over every root
 * of r iff (w mod r) E_0 = 0 mod r, E_lam the spectral projectors.  The
 * eigenvalues are found exactly over Q for each irreducible factor r_t of r
 * (lam occurs iff r_t | det(e M - i r' I)); E_lam = Sum_t e_t Prod_(mu over
 * r_t, mu != lam) (A - mu)/(lam - mu), e_t the idempotents of Z_p[x]/(r).  The
 * kernel of the condition in E_red is H^1(X'), X' = X minus the n points at
 * infinity, of dimension 2g + n - 1 (checked), a saturated lattice taken in
 * reduced echelon form with unit pivots.  It is stable under Frobenius, and
 * H^1(X')/H^1(X) is the space of residue vectors of sum zero at infinity, on
 * which Frobenius acts as p times the permutation of the n points, so
 *   charpoly(Frob | H^1(X')) = P(T) Prod_(phi | f(a, y) mod p) (T^d - p^d)/(T - p),
 * d = deg phi, P(T) = T^(2g) L(1/T): an exact division by a monic integer
 * polynomial.
 *
 * 5. FROBENIUS.  sigma(x) = x^p; sigma(Y) is the root of Q(x^p, .) congruent
 * to Y^p, by Newton's iteration Y <- Y - Q(x^p, Y) Z, Z <- Z (2 - Q_Y(x^p, Y) Z),
 * Z_0 = (1/Q_Y)^p, in the basis b over Z_p[x, 1/r]: elements P(x) / r^L at one
 * common depth L, products by the structure constants, the r-adic digits
 * deeper than L dropped (they are p-adically small: a digit of depth l of an
 * overconvergent function on U has valuation >= l/p - O(1)).  The depth rises
 * with the precision, p (q + kappa + 3) at precision q.  Then
 *   sigma(b_m) = (Sum_l A_ml(x^p) sigma(Y)^l) / del_m(x^p)
 * by EXACT POLYNOMIAL DIVISION of the representative (the true quotient has
 * the depth of the integral basis, so the remainder is p-adically small:
 * checked) -- multiplying by r(x^p)^(-kappa) instead costs p kappa levels, and
 *   1/r(x^p) = Sum_(k<K) (-p s)^k r^(-p(k+1)),  p s = r(x^p) - r^p,
 *   sigma(w . b dx/r) = Sum_j w_j(x^p) sigma(b_j) p x^(p-1) r / r(x^p) . dx/r.
 * The r-adic digits of Phi_jk = p x^(p-1) r sigma(b_j)_k / r(x^p) are
 * expanded once (divide and conquer, preinverted per level); those of
 * x^(tp) Phi_jk follow by a carry shift, one small division per digit.
 *
 * 6. FINITE REDUCTION.  z . b dx/r^s (s >= 2, deg z < deg r) is cohomologous to
 *   (-quo(v M, r) + k quo(v r', r) - v') . b dx/r^(s-1),  k = s - 1,
 *   v = Sum_lam (z P_lam)/(lam - k) mod r,  P_lam = (r')^(-1) E_lam,
 * since d(v . b / r^k) = (r v' + v (M - k r')) . b dx/r^s and v (M - k r') = z
 * mod r.  All basis forms together, one matrix product per pole order:
 * Z -> Z (Sum_lam c_lam (k P_lam QR - P_lam QMD) + p^a Quo).
 * INFINITE REDUCTION.  A coefficient c of x^e in w_m, e >= deg r - 1 (not the
 * slot of e_0), mu = e + rho_m - deg r + 1 > 0: subtract
 * phi(c/(lc(r) mu) x^(mu - rho_m) e_m); the top of w_m at x^e cancels
 * (checked).
 *
 * 7. EXACTNESS AND PRECISION.  Arithmetic is exact modulo p^W.  A division by
 * p^a u (u a unit; the lam - k and mu above) scales the state by p^a, tracked
 * per form, and the content of the state is divided out as it appears (as in
 * ac_kedlaya.c: by Kedlaya's lemmas, extended by Tuitman (2016, Props 3.4-3.6)
 * to these reductions, the partial reductions of an integral form of pole
 * order s have denominators at most p^floor(log_p(e s)), e <= n, and at
 * infinity p^floor(log_p(mu))).  The characteristic polynomial is exact from
 * the integer matrix; its coefficients are conjugation invariant, so an error
 * of valuation P in the matrix on the basis lattice changes them by valuation
 * >= P - e only, e the index of the crystalline lattice.  Nt makes
 * p^Nt > 2 |a_i| (Weil) for i <= g; P = Nt + a margin; K and the depth are
 * chosen above P.  Two levels: lean margins first (a few digits); a failed
 * check, or a scale above the budget, repeats the run with generous margins.
 *
 * HYPOTHESES (any failure: no answer, the caller declines; Tuitman 2016,
 * Assumption 1, in this model):
 *   - p > n, p odd; f(a, y) of degree n and squarefree mod p for some |a| < p;
 *   - the integral basis has p-integral data, its leading matrix at infinity
 *     is a unit mod p, its row denominators have unit leading coefficients,
 *     and it reduces to the integral basis mod p (the index degrees agree
 *     with IntegralBasis Modulus -> p);
 *   - r has a unit leading coefficient and is squarefree mod p (the removed
 *     points stay distinct: this is the assumption most often violated, by
 *     branch points that collide mod p; another prime is then needed);
 *   - over each factor of r the eigenvalue differences are p-units (always for
 *     p > n^2), and the projectors check (Sum E = 1, A E_lam = lam E_lam);
 *   - the reduction mod p is absolutely irreducible (the caller's good-prime
 *     test; here through the checks below).
 * CHECKS (any failure voids the answer).  The structure of M at infinity
 * (exact); Sum rho = g + n - 1, the dimension of H^1(X'); Newton's residual
 * Q(x^p, sigma(Y)) = 0 mod p^P on the kept digits; the remainders of the
 * divisions by del_m(x^p); the reduced Frobenius images lie in H^1(X'); every
 * coefficient p-integral; the division by the factor at infinity exact; the
 * functional equation and the Weil bounds; N_1, and N_2 when p^2 <= 4*10^4,
 * against a direct count of places (ac_place_counts).  The CALLER's soundness
 * does not rest on these: the general torsion asserts h cl = 0 (Lagrange)
 * before reading an order off h = L(1), and the order it reads is exact for
 * any multiple h of it.
 */
#include "ac_internal.h"
#include "alg_curves.h"

#include "sym_names.h"
#ifdef USE_FLINT

#include <math.h>
#include <stdlib.h>
#include <string.h>

#include <flint/fmpz.h>
#include <flint/fmpz_vec.h>
#include <flint/fmpq.h>
#include <flint/fmpq_poly.h>
#include <flint/fmpq_mat.h>
#include <flint/fmpq_vec.h>
#include <flint/fmpz_poly.h>
#include <flint/fmpz_poly_mat.h>
#include <flint/fmpz_poly_factor.h>
#include <flint/fmpz_mat.h>
#include <flint/nmod_mat.h>
#include <flint/fmpz_mod.h>
#include <flint/fmpz_mod_poly.h>
#include <flint/nmod_poly.h>
#include <flint/nmod_poly_factor.h>
#include <flint/ulong_extras.h>

#include "eval.h"
#include "core.h"
#include "checked_alloc.h"   /* mth_x*alloc: internal buffers never NULL */

/* compile with -DTM_PROFILE for phase timings on stderr (a development aid) */
#ifdef TM_PROFILE
#include <stdio.h>
#include <time.h>
#define TMPROF(label) fprintf(stderr, "TMPROF %s %.3f\n", label, (double)clock() / CLOCKS_PER_SEC)
#else
#define TMPROF(label) ((void)0)
#endif
/* a failed step or check: no answer (the line is kept for a debugger) */
static int tm_last_fail = 0;
static int tm_fail(int line) { tm_last_fail = line; return 0; }

/* ceil(log_p(v)) for v >= 1 */
static slong tm_clog(double v, ulong p) {
    if (v <= 1.0) return 0;
    slong k = (slong)ceil(log(v) / log((double)p) - 1e-12);
    return k < 0 ? 0 : k;
}

/* v_p(m) for m != 0 */
static slong tm_val(slong m, ulong p) {
    slong v = 0;
    if (m < 0) m = -m;
    while (m != 0 && (ulong)m % p == 0) { m /= (slong)p; v++; }
    return v;
}

/* ================================================================== */
/*  The exact data over Q (depend on the shift a only)                 */
/* ================================================================== */

typedef struct TmData {
    slong a;                  /* X = a + 1/x                                   */
    slong n;                  /* deg_Y Q                                       */
    int ok;                   /* the data were built                            */
    ac_bpoly_t Q;             /* the monic model Q(x, Y)                        */
    fmpz_poly_t C;            /* C_n(x): Y = C_n y                              */
    fmpq_poly_struct* A;      /* n x n: b_d = Sum_k A[d n + k] Y^k / del[d]     */
    fmpz_poly_struct* del;    /* n row denominators (primitive, lc > 0)         */
    slong sumdeg_vh;          /* Sum deg D_d of the van Hoeij basis (the index) */
    fmpq_poly_struct* Winv;   /* n x n: Y^k = Sum_m Winv[k n + m] b_m           */
    slong* rho;               /* the weights at infinity                        */
    fmpz_poly_t r;            /* squarefree part of disc_Y Q, primitive         */
    fmpq_poly_struct* cst;    /* n^3: b_i b_j = Sum_k cst[(i n + j) n + k] b_k  */
    fmpq_poly_struct* M;      /* n x n: r db_j/dx = Sum_k M[j n + k] b_k        */
    fmpq_poly_struct* gnum;   /* 1/Q_Y = Sum_m gnum[m] / gden[m] b_m            */
    fmpz_poly_struct* gden;
    slong nlam;               /* the eigenvalues i/e of the residue matrices    */
    slong* lam_i;
    slong* lam_e;
    slong nfac;               /* the irreducible factors r_t of r over Q, and   */
    fmpz_poly_struct* rfac;   /* lmask[t nlam + l]: lam_l occurs over a root of */
    char* lmask;              /* r_t (the projectors are built per factor)      */
    slong genus;
    int pinned;               /* the shift of c["TuitmanBadPrimes"]: tried first */
    /* data SUPPLIED as images in Z/p^Nvalid (c["TuitmanLPolynomialData"]: the
     * record of a curve over a number field K at a degree-1 prime, theta
     * mapped to its Hensel root).  The exact divisibility r^k / del_j of
     * tm_run is not available on images, so the exponents and quotients come
     * with the data; 0 / NULL for a record built here over Q. */
    slong Nvalid;             /* the precision of the images (0: exact)        */
    slong* kd_given;          /* del_j | r^kd_given[j], quotient rkd_given[j]  */
    slong* kg_given;          /* gden_j | r^kg_given[j], quotient rkg_given[j] */
    fmpz_poly_struct* rkd_given;
    fmpz_poly_struct* rkg_given;
    struct TmData* next;
} TmData;

/* the precision a supplied record needs (tm_run returned -2) */
static slong tm_need_W = 0;

static void tm_data_free(TmData* T) {
    while (T) {
        TmData* nx = T->next;
        slong n = T->n;
        ac_bpoly_clear(T->Q);
        fmpz_poly_clear(T->C);
        fmpz_poly_clear(T->r);
        if (T->A) { for (slong i = 0; i < n * n; i++) fmpq_poly_clear(T->A + i); flint_free(T->A); }
        if (T->del) { for (slong i = 0; i < n; i++) fmpz_poly_clear(T->del + i); flint_free(T->del); }
        if (T->Winv) { for (slong i = 0; i < n * n; i++) fmpq_poly_clear(T->Winv + i); flint_free(T->Winv); }
        if (T->cst) { for (slong i = 0; i < n * n * n; i++) fmpq_poly_clear(T->cst + i); flint_free(T->cst); }
        if (T->M) { for (slong i = 0; i < n * n; i++) fmpq_poly_clear(T->M + i); flint_free(T->M); }
        if (T->gnum) { for (slong i = 0; i < n; i++) fmpq_poly_clear(T->gnum + i); flint_free(T->gnum); }
        if (T->gden) { for (slong i = 0; i < n; i++) fmpz_poly_clear(T->gden + i); flint_free(T->gden); }
        flint_free(T->rho);
        flint_free(T->lam_i);
        flint_free(T->lam_e);
        if (T->rfac) { for (slong i = 0; i < T->nfac; i++) fmpz_poly_clear(T->rfac + i); flint_free(T->rfac); }
        flint_free(T->lmask);
        flint_free(T->kd_given);
        flint_free(T->kg_given);
        if (T->rkd_given) { for (slong i = 0; i < n; i++) fmpz_poly_clear(T->rkd_given + i); flint_free(T->rkd_given); }
        if (T->rkg_given) { for (slong i = 0; i < n; i++) fmpz_poly_clear(T->rkg_given + i); flint_free(T->rkg_given); }
        flint_free(T);
        T = nx;
    }
}

static void tm_data_free_v(void* p) { tm_data_free((TmData*)p); }

static fmpq_poly_struct* tm_qvec(slong len) {
    fmpq_poly_struct* v = flint_malloc(sizeof(fmpq_poly_struct) * (size_t)(len > 0 ? len : 1));
    for (slong i = 0; i < len; i++) fmpq_poly_init(v + i);
    return v;
}

static void tm_qvec_clear(fmpq_poly_struct* v, slong len) {
    for (slong i = 0; i < len; i++) fmpq_poly_clear(v + i);
    flint_free(v);
}

/* x^D f(a + 1/x, y) and the monic model; 0 when lc_y f(a) = 0 */
static int tm_model(TmData* T, const ac_bpoly_t f, slong a) {
    slong n = f->len - 1, D = ac_bpoly_deg_x(f);
    fmpz_t fa;
    fmpz_init_set_si(fa, a);
    fmpz_poly_struct* Ci = flint_malloc(sizeof(fmpz_poly_struct) * (size_t)(n + 1));
    fmpz_poly_t s, pw;
    fmpz_poly_init(s); fmpz_poly_init(pw);
    for (slong i = 0; i <= n; i++) {
        fmpz_poly_init(Ci + i);
        fmpz_poly_taylor_shift(s, f->c + i, fa);
        fmpz_poly_reverse(Ci + i, s, D + 1);
    }
    int ok = fmpz_poly_degree(Ci + n) == D;
    if (ok) {
        /* the least scaling u = c Prod pi^k_pi (c the content of F_n, pi its
         * prime factors) with F_n | F_i u^(n-i) for every i < n: Y = u y is
         * integral and the model Y^n + Sum (F_i u^(n-i) / F_n) Y^i has the
         * least index (the monic model Y = F_n y inflates the denominators
         * of the integral basis, and every power of them costs depth p) */
        fmpz_poly_factor_t fac;
        fmpz_poly_factor_init(fac);
        fmpz_poly_factor(fac, Ci + n);
        fmpz_poly_t u, q, rr, t;
        fmpz_poly_init(u); fmpz_poly_init(q); fmpz_poly_init(rr); fmpz_poly_init(t);
        fmpz_poly_set_fmpz(u, &fac->c);
        if (fmpz_sgn(&fac->c) < 0) fmpz_poly_neg(u, u);
        for (slong j = 0; j < fac->num; j++) {
            const fmpz_poly_struct* pi = fac->p + j;
            slong vn = fac->exp[j], k = 0;
            for (slong i = 0; i < n; i++) {
                slong vi = 0;
                if (fmpz_poly_is_zero(Ci + i)) continue;
                fmpz_poly_set(t, Ci + i);
                while (vi < vn && fmpz_poly_divides(q, t, pi)) {
                    fmpz_poly_swap(t, q);
                    vi++;
                }
                if (vi < vn) {
                    slong need = (vn - vi + (n - i) - 1) / (n - i);
                    if (need > k) k = need;
                }
            }
            fmpz_poly_pow(t, pi, (ulong)k);
            fmpz_poly_mul(u, u, t);
        }
        fmpz_poly_set(T->C, u);
        ac_bpoly_zero(T->Q);
        ac_bpoly_fit_length(T->Q, n + 1);
        for (slong i = 0; ok && i < n; i++) {
            fmpz_poly_pow(pw, u, (ulong)(n - i));
            fmpz_poly_mul(t, Ci + i, pw);
            if (!fmpz_poly_divides(T->Q->c + i, t, Ci + n)) ok = 0;
        }
        fmpz_poly_one(T->Q->c + n);
        T->Q->len = n + 1;
        ac_bpoly_normalise(T->Q);
        fmpz_poly_clear(u); fmpz_poly_clear(q); fmpz_poly_clear(rr); fmpz_poly_clear(t);
        fmpz_poly_factor_clear(fac);
    }
    for (slong i = 0; i <= n; i++) fmpz_poly_clear(Ci + i);
    flint_free(Ci);
    fmpz_poly_clear(s); fmpz_poly_clear(pw);
    fmpz_clear(fa);
    return ok;
}

/* c = a * b mod Q in Y-coordinates (vectors of n fmpq_poly); c may not alias */
static void tm_ymul(fmpq_poly_struct* c, const fmpq_poly_struct* a, const fmpq_poly_struct* b,
                    const ac_bpoly_t Q, slong n) {
    fmpq_poly_struct* t = tm_qvec(2 * n - 1);
    fmpq_poly_t u, q;
    fmpq_poly_init(u); fmpq_poly_init(q);
    for (slong i = 0; i < n; i++) {
        if (fmpq_poly_is_zero(a + i)) continue;
        for (slong j = 0; j < n; j++) {
            if (fmpq_poly_is_zero(b + j)) continue;
            fmpq_poly_mul(u, a + i, b + j);
            fmpq_poly_add(t + i + j, t + i + j, u);
        }
    }
    for (slong k = 2 * n - 2; k >= n; k--) {
        if (fmpq_poly_is_zero(t + k)) continue;
        for (slong i = 0; i < n; i++) {
            if (fmpz_poly_is_zero(Q->c + i)) continue;
            fmpq_poly_set_fmpz_poly(q, Q->c + i);
            fmpq_poly_mul(u, t + k, q);
            fmpq_poly_sub(t + k - n + i, t + k - n + i, u);
        }
        fmpq_poly_zero(t + k);
    }
    for (slong i = 0; i < n; i++) fmpq_poly_set(c + i, t + i);
    fmpq_poly_clear(u); fmpq_poly_clear(q);
    tm_qvec_clear(t, 2 * n - 1);
}

/* the integral basis of Q (van Hoeij, ac_intbasis.c), read into A / del */
static int tm_intbasis(TmData* T, const AcCurve* c) {
    slong n = T->n;
    const char* H = ac_call_head(SYM_AlgebraicCurve);
    Expr* fe = ac_bpoly_to_expr(T->Q, c->x, c->y);
    Expr* vars = ac_fn(SYM_List, 2, expr_copy((Expr*)c->x), expr_copy((Expr*)c->y));
    Expr* canon = ac_canonicalize(H, fe, vars);
    expr_free(fe);
    expr_free(vars);
    if (!canon) return tm_fail(__LINE__);
    AcCurve* c2 = ac_curve_lookup(canon);
    expr_free(canon);
    if (!c2) return tm_fail(__LINE__);
    Expr* data = ac_apply_property(c2, "IntegralBasisData");
    ac_curve_release(c2);
    if (!data) return tm_fail(__LINE__);
    int ok = ac_is_head(data, SYM_List) && (slong)data->data.function.arg_count == n;
    ac_bpoly_t B;
    ac_bpoly_init(B);
    fmpq_t q, qd;
    fmpq_init(q); fmpq_init(qd);
    T->sumdeg_vh = 0;
    for (slong d = 0; ok && d < n; d++) {
        Expr* pr = data->data.function.args[d];
        if (!ac_is_head(pr, SYM_List) || pr->data.function.arg_count != 2) { ok = 0; break; }
        if (!ac_bpoly_from_expr_content(B, pr->data.function.args[1], c->x, c->y, qd) || B->len != 1) { ok = 0; break; }
        fmpz_poly_set(T->del + d, B->c + 0);
        T->sumdeg_vh += fmpz_poly_degree(B->c + 0);
        if (!ac_bpoly_from_expr_content(B, pr->data.function.args[0], c->x, c->y, q) || B->len > n) { ok = 0; break; }
        fmpq_div(q, q, qd);
        for (slong k = 0; k < B->len; k++) {
            fmpq_poly_set_fmpz_poly(T->A + d * n + k, B->c + k);
            fmpq_poly_scalar_mul_fmpq(T->A + d * n + k, T->A + d * n + k, q);
        }
    }
    fmpq_clear(q); fmpq_clear(qd);
    ac_bpoly_clear(B);
    expr_free(data);
    return ok ? 1 : tm_fail(__LINE__);
}

/* the degree and leading coefficient at infinity of row d in the local basis
 * y^k = Y^k / C^k: T_dk = A_dk C^k / del_d */
static slong tm_row_inf(fmpq* L, const TmData* T, slong d) {
    slong n = T->n, best = WORD_MIN;
    slong dc = fmpz_poly_degree(T->C), dd = fmpz_poly_degree(T->del + d);
    fmpq_t t;
    fmpq_init(t);
    for (slong k = 0; k < n; k++) {
        const fmpq_poly_struct* a = T->A + d * n + k;
        if (fmpq_poly_is_zero(a)) continue;
        slong dg = fmpq_poly_degree(a) + k * dc - dd;
        if (dg > best) best = dg;
    }
    for (slong k = 0; k < n; k++) {
        const fmpq_poly_struct* a = T->A + d * n + k;
        fmpq_zero(L + k);
        if (fmpq_poly_is_zero(a)) continue;
        slong dg = fmpq_poly_degree(a) + k * dc - dd;
        if (dg != best) continue;
        fmpq_poly_get_coeff_fmpq(L + k, a, fmpq_poly_degree(a));
        fmpz_set(fmpq_numref(t), T->C->coeffs + dc);
        fmpz_one(fmpq_denref(t));
        fmpq_pow_si(t, t, k);
        fmpq_mul(L + k, L + k, t);
        fmpz_set(fmpq_numref(t), T->del[d].coeffs + dd);
        fmpz_one(fmpq_denref(t));
        fmpq_div(L + k, L + k, t);
    }
    fmpq_clear(t);
    return best;
}

/* make the row (A_d, del_d) reduced: cancel the common factor of the
 * numerators and the denominator, del primitive with lc > 0 */
static void tm_row_reduce(TmData* T, slong d) {
    slong n = T->n;
    fmpq_poly_t g, dq, rem, qq;
    fmpq_poly_init(g); fmpq_poly_init(dq); fmpq_poly_init(rem); fmpq_poly_init(qq);
    fmpq_poly_set_fmpz_poly(dq, T->del + d);
    fmpq_poly_set(g, dq);
    for (slong k = 0; k < n; k++) fmpq_poly_gcd(g, g, T->A + d * n + k);
    if (fmpq_poly_degree(g) > 0) {
        fmpq_poly_divrem(qq, rem, dq, g);
        fmpq_poly_set(dq, qq);
        for (slong k = 0; k < n; k++) {
            fmpq_poly_divrem(qq, rem, T->A + d * n + k, g);
            fmpq_poly_set(T->A + d * n + k, qq);
        }
    }
    /* del = c * prim: move c into the numerators */
    fmpz_poly_t num;
    fmpz_poly_init(num);
    fmpq_t c;
    fmpq_init(c);
    fmpq_poly_get_numerator(num, dq);
    fmpz_poly_content(fmpq_numref(c), num);
    if (fmpz_sgn(num->coeffs + fmpz_poly_degree(num)) < 0) fmpz_neg(fmpq_numref(c), fmpq_numref(c));
    fmpz_set(fmpq_denref(c), fmpq_poly_denref(dq));
    fmpq_canonicalise(c);
    fmpq_poly_scalar_div_fmpq(dq, dq, c);
    fmpq_poly_get_numerator(T->del + d, dq);
    for (slong k = 0; k < n; k++) fmpq_poly_scalar_div_fmpq(T->A + d * n + k, T->A + d * n + k, c);
    fmpq_clear(c);
    fmpz_poly_clear(num);
    fmpq_poly_clear(g); fmpq_poly_clear(dq); fmpq_poly_clear(rem); fmpq_poly_clear(qq);
}

/* Trager's normalisation at infinity: rho, and a basis whose leading matrix
 * at infinity is nonsingular */
static int tm_normalize(TmData* T) {
    slong n = T->n;
    fmpq_mat_t L;
    fmpq_mat_init(L, n, n);
    fmpq* row = _fmpq_vec_init(n);
    int ok = 1;
    for (slong iter = 0; ok; iter++) {
        if (iter > 64 * n + 1000 || tc_deadline_passed()) { ok = tm_fail(__LINE__); break; }
        for (slong d = 0; d < n; d++) {
            T->rho[d] = tm_row_inf(row, T, d);
            for (slong k = 0; k < n; k++) fmpq_set(fmpq_mat_entry(L, d, k), row + k);
        }
        {
            fmpq_mat_t Rr;
            fmpq_mat_init(Rr, n, n);
            slong rk = fmpq_mat_rref(Rr, L);
            fmpq_mat_clear(Rr);
            if (rk == n) break;
        }
        /* a left kernel vector: Sum_d c_d L[d] = 0 */
        fmpz_mat_t Lt, ns;
        fmpz_mat_init(Lt, n, n);
        fmpz_mat_init(ns, n, n);
        {
            fmpq_mat_t Ltq;
            fmpq_mat_init(Ltq, n, n);
            fmpq_mat_transpose(Ltq, L);
            fmpq_mat_get_fmpz_mat_rowwise(Lt, NULL, Ltq);
            fmpq_mat_clear(Ltq);
        }
        slong nul = fmpz_mat_nullspace(ns, Lt);
        if (nul < 1) { ok = tm_fail(__LINE__); fmpz_mat_clear(Lt); fmpz_mat_clear(ns); break; }
        slong piv = -1;
        for (slong d = 0; d < n; d++)
            if (!fmpz_is_zero(fmpz_mat_entry(ns, d, 0)) && (piv < 0 || T->rho[d] > T->rho[piv])) piv = d;
        /* new row piv = Sum_d (c_d / c_piv) x^(rho_piv - rho_d) b_d */
        fmpz_poly_t lcm;
        fmpz_poly_init(lcm);
        fmpz_poly_one(lcm);
        for (slong d = 0; d < n; d++) {
            if (fmpz_is_zero(fmpz_mat_entry(ns, d, 0))) continue;
            fmpz_poly_t g, t;
            fmpz_poly_init(g); fmpz_poly_init(t);
            fmpz_poly_gcd(g, lcm, T->del + d);
            fmpz_poly_mul(t, lcm, T->del + d);
            fmpz_poly_div(lcm, t, g);
            fmpz_poly_clear(g); fmpz_poly_clear(t);
        }
        fmpq_poly_struct* nw = tm_qvec(n);
        fmpq_poly_t f, xs, qq, rr;
        fmpq_poly_init(f); fmpq_poly_init(xs); fmpq_poly_init(qq); fmpq_poly_init(rr);
        fmpq_t cc;
        fmpq_init(cc);
        for (slong d = 0; d < n; d++) {
            if (fmpz_is_zero(fmpz_mat_entry(ns, d, 0))) continue;
            fmpq_set_fmpz_frac(cc, fmpz_mat_entry(ns, d, 0), fmpz_mat_entry(ns, piv, 0));
            /* (lcm / del_d) x^(rho_piv - rho_d) cc */
            fmpq_poly_set_fmpz_poly(f, lcm);
            fmpq_poly_set_fmpz_poly(xs, T->del + d);
            fmpq_poly_divrem(qq, rr, f, xs);
            fmpq_poly_shift_left(qq, qq, T->rho[piv] - T->rho[d]);
            fmpq_poly_scalar_mul_fmpq(qq, qq, cc);
            for (slong k = 0; k < n; k++) {
                fmpq_poly_mul(f, qq, T->A + d * n + k);
                fmpq_poly_add(nw + k, nw + k, f);
            }
        }
        for (slong k = 0; k < n; k++) fmpq_poly_set(T->A + piv * n + k, nw + k);
        fmpz_poly_set(T->del + piv, lcm);
        tm_row_reduce(T, piv);
        fmpq_clear(cc);
        fmpq_poly_clear(f); fmpq_poly_clear(xs); fmpq_poly_clear(qq); fmpq_poly_clear(rr);
        tm_qvec_clear(nw, n);
        fmpz_poly_clear(lcm);
        fmpz_mat_clear(Lt); fmpz_mat_clear(ns);
    }
    /* b_0 = 1 is the only row of weight 0 (absolute irreducibility: L(0) = Q) */
    slong z = -1, nz = 0;
    for (slong d = 0; ok && d < n; d++) {
        if (T->rho[d] < 0) ok = tm_fail(__LINE__);
        if (T->rho[d] == 0) { z = d; nz++; }
    }
    if (ok && nz != 1) ok = tm_fail(__LINE__);
    if (ok && z != 0) {
        for (slong k = 0; k < n; k++) fmpq_poly_swap(T->A + k, T->A + z * n + k);
        fmpz_poly_swap(T->del + 0, T->del + z);
        slong t = T->rho[0]; T->rho[0] = T->rho[z]; T->rho[z] = t;
    }
    if (ok) {
        /* the row of weight 0 is a constant: make it 1 */
        if (fmpz_poly_degree(T->del + 0) != 0) ok = tm_fail(__LINE__);
        for (slong k = 1; ok && k < n; k++) if (!fmpq_poly_is_zero(T->A + k)) ok = tm_fail(__LINE__);
        if (ok && fmpq_poly_degree(T->A + 0) != 0) ok = tm_fail(__LINE__);
        if (ok) { fmpq_poly_one(T->A + 0); fmpz_poly_one(T->del + 0); }
    }
    _fmpq_vec_clear(row, n);
    fmpq_mat_clear(L);
    return ok;
}

/* W^(-1): Y^k = Sum_m Winv[k n + m] b_m (polynomial, checked) */
static int tm_winv(TmData* T) {
    slong n = T->n;
    fmpz_poly_mat_t Am, Ai;
    fmpz_poly_mat_init(Am, n, n);
    fmpz_poly_mat_init(Ai, n, n);
    fmpz* den = _fmpz_vec_init(n);
    fmpz_poly_t D, t;
    fmpz_poly_init(D); fmpz_poly_init(t);
    for (slong d = 0; d < n; d++) {
        fmpz_one(den + d);
        for (slong k = 0; k < n; k++) fmpz_lcm(den + d, den + d, fmpq_poly_denref(T->A + d * n + k));
        for (slong k = 0; k < n; k++) {
            fmpq_poly_t s;
            fmpq_poly_init(s);
            fmpq_poly_scalar_mul_fmpz(s, T->A + d * n + k, den + d);
            fmpq_poly_get_numerator(fmpz_poly_mat_entry(Am, d, k), s);
            fmpq_poly_clear(s);
        }
    }
    int ok = fmpz_poly_mat_inv(Ai, D, Am);
    fmpq_poly_t q, rr, dq;
    fmpq_poly_init(q); fmpq_poly_init(rr); fmpq_poly_init(dq);
    fmpq_poly_set_fmpz_poly(dq, D);
    /* b = diag(1/(den del)) Am Y  =>  Y = Am^(-1) diag(den del) b */
    for (slong k = 0; ok && k < n; k++)
        for (slong m = 0; ok && m < n; m++) {
            fmpz_poly_mul(t, fmpz_poly_mat_entry(Ai, k, m), T->del + m);
            fmpz_poly_scalar_mul_fmpz(t, t, den + m);
            fmpq_poly_set_fmpz_poly(q, t);
            fmpq_poly_divrem(T->Winv + k * n + m, rr, q, dq);
            if (!fmpq_poly_is_zero(rr)) ok = tm_fail(__LINE__);
        }
    fmpq_poly_clear(q); fmpq_poly_clear(rr); fmpq_poly_clear(dq);
    fmpz_poly_clear(D); fmpz_poly_clear(t);
    _fmpz_vec_clear(den, n);
    fmpz_poly_mat_clear(Am); fmpz_poly_mat_clear(Ai);
    return ok;
}

/* the b-coordinates of a Y-vector V divided by the polynomial dv: exact */
static int tm_to_b(fmpq_poly_struct* out, const fmpq_poly_struct* V, const fmpq_poly_t dv, const TmData* T) {
    slong n = T->n;
    fmpq_poly_t s, u, rr;
    fmpq_poly_init(s); fmpq_poly_init(u); fmpq_poly_init(rr);
    int ok = 1;
    for (slong m = 0; ok && m < n; m++) {
        fmpq_poly_zero(s);
        for (slong k = 0; k < n; k++) {
            if (fmpq_poly_is_zero(V + k)) continue;
            fmpq_poly_mul(u, V + k, T->Winv + k * n + m);
            fmpq_poly_add(s, s, u);
        }
        fmpq_poly_divrem(out + m, rr, s, dv);
        if (!fmpq_poly_is_zero(rr)) ok = 0;
    }
    fmpq_poly_clear(s); fmpq_poly_clear(u); fmpq_poly_clear(rr);
    return ok;
}

/* the structure constants, the connection matrix M, 1/Q_Y in the basis b,
 * r; checks the structure of M at infinity */

/* The squarefree part of f, as f / gcd(f, f').   fmpz_poly_squarefree_part
 * is newer than FLINT 3.4.0, which distributions still ship
 * (Ubuntu's apt libflint-dev in CI), so it is spelled out here.  The result is
 * not normalised: the caller takes the primitive part and fixes the sign. */
static void tm_squarefree_part(fmpz_poly_t res, const fmpz_poly_t f) {
    if (fmpz_poly_degree(f) < 1) { fmpz_poly_set(res, f); return; }
    fmpz_poly_t d, g;
    fmpz_poly_init(d);
    fmpz_poly_init(g);
    fmpz_poly_derivative(d, f);
    fmpz_poly_gcd(g, f, d);
    fmpz_poly_div(res, f, g);   /* exact: g divides f */
    fmpz_poly_clear(d);
    fmpz_poly_clear(g);
}

static int tm_connection(TmData* T) {
    slong n = T->n;
    int ok = 1;
    /* the multiplication matrix of Q_Y and its inverse: h = Q_Y^(-1) = Hi[., 0] / hd */
    ac_bpoly_t QY, QX;
    ac_bpoly_init(QY); ac_bpoly_init(QX);
    ac_bpoly_deriv_y(QY, T->Q);
    ac_bpoly_deriv_x(QX, T->Q);
    fmpq_poly_struct* e = tm_qvec(n);
    fmpq_poly_struct* qy = tm_qvec(n);
    fmpq_poly_struct* col = tm_qvec(n);
    for (slong k = 0; k < QY->len && k < n; k++) fmpq_poly_set_fmpz_poly(qy + k, QY->c + k);
    fmpz_poly_mat_t MQ, Hi;
    fmpz_poly_mat_init(MQ, n, n);
    fmpz_poly_mat_init(Hi, n, n);
    fmpz_poly_t hd;
    fmpz_poly_init(hd);
    for (slong k = 0; k < n; k++) {
        for (slong i = 0; i < n; i++) fmpq_poly_zero(e + i);
        fmpq_poly_one(e + k);
        tm_ymul(col, qy, e, T->Q, n);
        for (slong i = 0; i < n; i++) fmpq_poly_get_numerator(fmpz_poly_mat_entry(MQ, i, k), col + i);
    }
    ok = fmpz_poly_mat_inv(Hi, hd, MQ);
    /* r = the squarefree part of the denominator (disc_Y Q up to a constant) */
    if (ok) {
        tm_squarefree_part(T->r, hd);
        fmpz_poly_primitive_part(T->r, T->r);
        if (fmpz_poly_degree(T->r) < 1) ok = tm_fail(__LINE__);
        else if (fmpz_sgn(T->r->coeffs + fmpz_poly_degree(T->r)) < 0) fmpz_poly_neg(T->r, T->r);
    }
    fmpq_poly_struct* hnum = tm_qvec(n);
    fmpq_poly_t dh;
    fmpq_poly_init(dh);
    fmpq_poly_set_fmpz_poly(dh, hd);
    for (slong k = 0; ok && k < n; k++) fmpq_poly_set_fmpz_poly(hnum + k, fmpz_poly_mat_entry(Hi, k, 0));
    /* g = h in the basis b, each coordinate a reduced fraction */
    if (ok) {
        fmpq_poly_struct* gb = tm_qvec(n);
        fmpq_poly_t one, gc, qq, rr;
        fmpq_poly_init(one); fmpq_poly_init(gc); fmpq_poly_init(qq); fmpq_poly_init(rr);
        fmpq_poly_one(one);
        ok = tm_to_b(gb, hnum, one, T);
        for (slong m = 0; ok && m < n; m++) {
            fmpq_poly_gcd(gc, gb + m, dh);
            if (fmpq_poly_is_zero(gb + m)) fmpq_poly_one(gc);
            fmpq_poly_divrem(T->gnum + m, rr, gb + m, gc);
            fmpq_poly_divrem(qq, rr, dh, gc);
            /* den = c * prim: c moves into the numerator */
            fmpz_poly_t num;
            fmpz_poly_init(num);
            fmpq_t c;
            fmpq_init(c);
            fmpq_poly_get_numerator(num, qq);
            fmpz_poly_content(fmpq_numref(c), num);
            if (fmpz_sgn(num->coeffs + fmpz_poly_degree(num)) < 0) fmpz_neg(fmpq_numref(c), fmpq_numref(c));
            fmpz_set(fmpq_denref(c), fmpq_poly_denref(qq));
            fmpq_canonicalise(c);
            fmpq_poly_scalar_div_fmpq(qq, qq, c);
            fmpq_poly_get_numerator(T->gden + m, qq);
            fmpq_poly_scalar_div_fmpq(T->gnum + m, T->gnum + m, c);
            fmpq_clear(c);
            fmpz_poly_clear(num);
        }
        fmpq_poly_clear(one); fmpq_poly_clear(gc); fmpq_poly_clear(qq); fmpq_poly_clear(rr);
        tm_qvec_clear(gb, n);
    }
    /* Y' = -(Q_x h) = ypn / hd;  P_k = Y^(k-1) ypn mod Q */
    fmpq_poly_struct* qx = tm_qvec(n);
    fmpq_poly_struct* ypn = tm_qvec(n);
    fmpq_poly_struct* Pk = tm_qvec(n * n);
    fmpq_poly_struct* ypow = tm_qvec(n);
    if (ok) {
        for (slong k = 0; k < QX->len && k < n; k++) fmpq_poly_set_fmpz_poly(qx + k, QX->c + k);
        tm_ymul(ypn, qx, hnum, T->Q, n);
        for (slong k = 0; k < n; k++) fmpq_poly_neg(ypn + k, ypn + k);
        /* ypow = Y^(k-1) */
        fmpq_poly_one(ypow + 0);
        for (slong k = 1; k < n; k++) {
            fmpq_poly_struct* tmp = tm_qvec(n);
            if (k == 1) fmpq_poly_one(tmp + 0);
            else {
                for (slong i = 0; i < n; i++) fmpq_poly_zero(e + i);
                fmpq_poly_one(e + k - 1);
                for (slong i = 0; i < n; i++) fmpq_poly_set(tmp + i, e + i);
            }
            tm_ymul(Pk + k * n, tmp, ypn, T->Q, n);
            tm_qvec_clear(tmp, n);
        }
    }
    /* M: row d = r d b_d/dx in the basis b */
    fmpq_poly_struct* V = tm_qvec(n);
    fmpq_poly_t dq, ddq, u, w, rq, den;
    fmpq_poly_init(dq); fmpq_poly_init(ddq); fmpq_poly_init(u); fmpq_poly_init(w);
    fmpq_poly_init(rq); fmpq_poly_init(den);
    fmpq_poly_set_fmpz_poly(rq, T->r);
    for (slong d = 0; ok && d < n; d++) {
        if (tc_deadline_passed()) { ok = tm_fail(__LINE__); break; }
        fmpq_poly_set_fmpz_poly(dq, T->del + d);
        fmpq_poly_derivative(ddq, dq);
        for (slong k = 0; k < n; k++) fmpq_poly_zero(V + k);
        for (slong k = 0; k < n; k++) {
            const fmpq_poly_struct* a = T->A + d * n + k;
            if (fmpq_poly_is_zero(a)) continue;
            /* del dh A' Y^k - dh del' A Y^k */
            fmpq_poly_derivative(u, a);
            fmpq_poly_mul(u, u, dq);
            fmpq_poly_mul(w, a, ddq);
            fmpq_poly_sub(u, u, w);
            fmpq_poly_mul(u, u, dh);
            fmpq_poly_add(V + k, V + k, u);
            /* del A k Y^(k-1) ypn */
            if (k >= 1) {
                fmpq_poly_mul(u, a, dq);
                fmpq_poly_scalar_mul_si(u, u, k);
                for (slong i = 0; i < n; i++) {
                    if (fmpq_poly_is_zero(Pk + k * n + i)) continue;
                    fmpq_poly_mul(w, u, Pk + k * n + i);
                    fmpq_poly_add(V + i, V + i, w);
                }
            }
        }
        for (slong k = 0; k < n; k++) fmpq_poly_mul(V + k, V + k, rq);
        fmpq_poly_mul(den, dq, dq);
        fmpq_poly_mul(den, den, dh);
        if (!tm_to_b(T->M + d * n, V, den, T)) ok = tm_fail(__LINE__);
    }
    /* the structure at infinity: deg M_jk + rho_k <= rho_j + deg r - 1, with
     * top coefficient lc(r) rho_j [j == k]; M_0 = 0 */
    slong dr = fmpz_poly_degree(T->r);
    fmpq_t tq, lr;
    fmpq_init(tq); fmpq_init(lr);
    fmpz_set(fmpq_numref(lr), T->r->coeffs + dr);
    for (slong j = 0; ok && j < n; j++)
        for (slong k = 0; ok && k < n; k++) {
            const fmpq_poly_struct* m = T->M + j * n + k;
            slong bound = T->rho[j] + dr - 1 - T->rho[k];
            if (j == 0 && !fmpq_poly_is_zero(m)) { ok = tm_fail(__LINE__); break; }
            if (fmpq_poly_degree(m) > bound) { ok = tm_fail(__LINE__); break; }
            if (bound >= 0) {
                fmpq_poly_get_coeff_fmpq(tq, m, bound);
                if (j == k) {
                    fmpq_t want;
                    fmpq_init(want);
                    fmpq_mul_si(want, lr, T->rho[j]);
                    if (!fmpq_equal(tq, want)) ok = tm_fail(__LINE__);
                    fmpq_clear(want);
                } else if (!fmpq_is_zero(tq)) ok = tm_fail(__LINE__);
            }
        }
    fmpq_clear(tq); fmpq_clear(lr);
    /* structure constants */
    fmpq_poly_struct* Pij = tm_qvec(n);
    for (slong i = 0; ok && i < n; i++)
        for (slong j = i; ok && j < n; j++) {
            tm_ymul(Pij, T->A + i * n, T->A + j * n, T->Q, n);
            fmpq_poly_set_fmpz_poly(dq, T->del + i);
            fmpq_poly_set_fmpz_poly(u, T->del + j);
            fmpq_poly_mul(dq, dq, u);
            if (!tm_to_b(T->cst + (i * n + j) * n, Pij, dq, T)) ok = tm_fail(__LINE__);
            for (slong k = 0; ok && k < n; k++) fmpq_poly_set(T->cst + (j * n + i) * n + k, T->cst + (i * n + j) * n + k);
        }
    tm_qvec_clear(Pij, n);
    fmpq_poly_clear(dq); fmpq_poly_clear(ddq); fmpq_poly_clear(u); fmpq_poly_clear(w);
    fmpq_poly_clear(rq); fmpq_poly_clear(den);
    tm_qvec_clear(V, n);
    tm_qvec_clear(qx, n); tm_qvec_clear(ypn, n); tm_qvec_clear(Pk, n * n); tm_qvec_clear(ypow, n);
    fmpq_poly_clear(dh);
    tm_qvec_clear(hnum, n);
    fmpz_poly_clear(hd);
    fmpz_poly_mat_clear(MQ); fmpz_poly_mat_clear(Hi);
    tm_qvec_clear(e, n); tm_qvec_clear(qy, n); tm_qvec_clear(col, n);
    ac_bpoly_clear(QY); ac_bpoly_clear(QX);
    return ok;
}

/* the eigenvalues lam = i/e (0 <= i < e <= n, gcd(i, e) = 1) of the residue
 * matrices, per irreducible factor r_t of r: lam occurs over the roots of r_t
 * iff r_t divides det(e M - i r' I) (exact, over Q).  Eigenvalues over
 * different factors never meet in one projector, so only the differences
 * within one factor need to be p-units. */
static int tm_eigen(TmData* T) {
    slong n = T->n;
    fmpz_t dM;
    fmpz_init(dM);
    fmpz_one(dM);
    for (slong i = 0; i < n * n; i++) fmpz_lcm(dM, dM, fmpq_poly_denref(T->M + i));
    fmpz_poly_factor_t fac;
    fmpz_poly_factor_init(fac);
    fmpz_poly_factor(fac, T->r);
    T->nfac = fac->num;
    T->rfac = flint_malloc(sizeof(fmpz_poly_struct) * (size_t)(fac->num > 0 ? fac->num : 1));
    for (slong t = 0; t < fac->num; t++) { fmpz_poly_init(T->rfac + t); fmpz_poly_set(T->rfac + t, fac->p + t); }
    slong ncand = 0;
    for (slong e = 1; e <= n; e++)
        for (slong i = 0; i < e; i++) if (n_gcd((ulong)i, (ulong)e) == 1) ncand++;
    T->lam_i = flint_malloc(sizeof(slong) * (size_t)ncand);
    T->lam_e = flint_malloc(sizeof(slong) * (size_t)ncand);
    char* mask = flint_calloc((size_t)(ncand * (fac->num > 0 ? fac->num : 1)), 1);
    fmpz_poly_mat_t B;
    fmpz_poly_mat_init(B, n, n);
    fmpz_poly_t rd, det, t, q, rr;
    fmpz_poly_init(rd); fmpz_poly_init(det); fmpz_poly_init(t); fmpz_poly_init(q); fmpz_poly_init(rr);
    fmpz_poly_derivative(rd, T->r);
    fmpq_poly_t s;
    fmpq_poly_init(s);
    slong c = 0;
    for (slong e = 1; e <= n; e++)
        for (slong i = 0; i < e; i++) {
            if (n_gcd((ulong)i, (ulong)e) != 1) continue;
            T->lam_i[c] = i;
            T->lam_e[c] = e;
            for (slong j = 0; j < n; j++)
                for (slong k = 0; k < n; k++) {
                    fmpq_poly_scalar_mul_fmpz(s, T->M + j * n + k, dM);
                    fmpq_poly_scalar_mul_si(s, s, e);
                    fmpq_poly_get_numerator(fmpz_poly_mat_entry(B, j, k), s);
                    if (j == k) {
                        fmpz_poly_scalar_mul_fmpz(t, rd, dM);
                        fmpz_poly_scalar_mul_si(t, t, i);
                        fmpz_poly_sub(fmpz_poly_mat_entry(B, j, k), fmpz_poly_mat_entry(B, j, k), t);
                    }
                }
            fmpz_poly_mat_det(det, B);
            for (slong f = 0; f < fac->num; f++) {
                /* r_t | det over Q (r_t primitive: over Z) */
                if (fmpz_poly_is_zero(det)) { mask[f * ncand + c] = 1; continue; }
                fmpz_poly_pseudo_rem_cohen(rr, det, fac->p + f);
                if (fmpz_poly_is_zero(rr)) mask[f * ncand + c] = 1;
            }
            c++;
        }
    /* keep the eigenvalues that occur somewhere */
    slong nl = 0;
    for (slong l = 0; l < ncand; l++) {
        int occ = 0;
        for (slong f = 0; f < fac->num; f++) if (mask[f * ncand + l]) occ = 1;
        if (!occ) continue;
        T->lam_i[nl] = T->lam_i[l];
        T->lam_e[nl] = T->lam_e[l];
        for (slong f = 0; f < fac->num; f++) mask[f * ncand + nl] = mask[f * ncand + l];
        nl++;
    }
    T->nlam = nl;
    T->lmask = flint_calloc((size_t)(nl * (fac->num > 0 ? fac->num : 1) + 1), 1);
    for (slong f = 0; f < fac->num; f++)
        for (slong l = 0; l < nl; l++) T->lmask[f * nl + l] = mask[f * ncand + l];
    int ok = nl >= 1 && T->lam_i[0] == 0;
    /* every factor carries the eigenvalue 0 (the values at its points) */
    for (slong f = 0; ok && f < fac->num; f++) if (!T->lmask[f * nl + 0]) ok = 0;
    flint_free(mask);
    fmpq_poly_clear(s);
    fmpz_poly_clear(rd); fmpz_poly_clear(det); fmpz_poly_clear(t); fmpz_poly_clear(q); fmpz_poly_clear(rr);
    fmpz_poly_mat_clear(B);
    fmpz_poly_factor_clear(fac);
    fmpz_clear(dM);
    return ok ? 1 : tm_fail(__LINE__);
}

static TmData* tm_data_build(const AcCurve* c, slong a) {
    slong n = c->f->len - 1;
    TmData* T = flint_calloc(1, sizeof(TmData));
    T->a = a;
    T->n = n;
    ac_bpoly_init(T->Q);
    fmpz_poly_init(T->C);
    fmpz_poly_init(T->r);
    T->A = tm_qvec(n * n);
    T->del = flint_malloc(sizeof(fmpz_poly_struct) * (size_t)n);
    for (slong i = 0; i < n; i++) fmpz_poly_init(T->del + i);
    T->Winv = tm_qvec(n * n);
    T->cst = tm_qvec(n * n * n);
    T->M = tm_qvec(n * n);
    T->gnum = tm_qvec(n);
    T->gden = flint_malloc(sizeof(fmpz_poly_struct) * (size_t)n);
    for (slong i = 0; i < n; i++) fmpz_poly_init(T->gden + i);
    T->rho = flint_calloc((size_t)n, sizeof(slong));
    int ok = tm_model(T, c->f, a);
    if (ok) ok = tm_intbasis(T, c);
    if (ok) ok = tm_normalize(T);
    if (ok) ok = tm_winv(T);
    if (ok) ok = tm_connection(T);
    if (ok) ok = tm_eigen(T);
    if (ok) {
        slong s = 0;
        for (slong d = 0; d < n; d++) s += T->rho[d];
        T->genus = s - n + 1;
        if (T->genus < 0) ok = tm_fail(__LINE__);
    }
    T->ok = ok;
    return T;
}

/* the record for shift a, built once per curve (c->ext[1]) */
static TmData* tm_data_get(AcCurve* c, slong a) {
    TmData* T = c->ext[1];
    for (; T; T = T->next) if (T->a == a) return T;
    T = tm_data_build(c, a);
    if (!c->ext[1]) c->ext_free[1] = tm_data_free_v;
    T->next = c->ext[1];
    c->ext[1] = T;
    return T;
}

/* ================================================================== */
/*  p-adic arithmetic                                                  */
/* ================================================================== */

typedef struct {
    ulong p;
    slong W, n, dr, Lc;
    fmpz_t pw;
    fmpz_mod_ctx_t ctx;
    fmpz_mod_poly_t r, rL;           /* r, r^Lc                                */
    fmpz_mod_poly_t rLinv;           /* inverse series of rev(r^Lc)            */
    slong rLinvlen;
    fmpz_mod_poly_struct* cst;       /* n^3                                    */
} TmP;

/* fmpq_poly -> Z/p^W[x]; 0 when a denominator is not a p-unit */
static int tm_q2p(fmpz_mod_poly_t out, const fmpq_poly_t a, const TmP* P) {
    fmpz_t d;
    fmpz_init(d);
    int ok = 1;
    if (fmpz_fdiv_ui(fmpq_poly_denref(a), P->p) == 0) ok = 0;
    else {
        fmpz_mod_poly_zero(out, P->ctx);
        fmpz_invmod(d, fmpq_poly_denref(a), P->pw);
        slong len = fmpq_poly_length(a);
        fmpz_t t;
        fmpz_init(t);
        for (slong i = 0; i < len; i++) {
            fmpz_mul(t, a->coeffs + i, d);
            fmpz_mod(t, t, P->pw);
            fmpz_mod_poly_set_coeff_fmpz(out, i, t, P->ctx);
        }
        fmpz_clear(t);
    }
    fmpz_clear(d);
    return ok;
}

static void tm_z2p(fmpz_mod_poly_t out, const fmpz_poly_t a, const TmP* P) {
    fmpz_mod_poly_set_fmpz_poly(out, a, P->ctx);
}

/* a(x) -> a(x^p) */
static void tm_frob_x(fmpz_mod_poly_t out, const fmpz_mod_poly_t a, const TmP* P) {
    fmpz_mod_poly_t t;
    fmpz_mod_poly_init(t, P->ctx);
    fmpz_t c;
    fmpz_init(c);
    slong len = fmpz_mod_poly_length(a, P->ctx);
    for (slong i = 0; i < len; i++) {
        fmpz_mod_poly_get_coeff_fmpz(c, a, i, P->ctx);
        if (!fmpz_is_zero(c)) fmpz_mod_poly_set_coeff_fmpz(t, i * (slong)P->p, c, P->ctx);
    }
    fmpz_mod_poly_swap(out, t, P->ctx);
    fmpz_mod_poly_clear(t, P->ctx);
    fmpz_clear(c);
}

/* P := quo(P, r^Lc): an element of depth 2 Lc brought to depth Lc, the
 * deeper r-adic digits dropped */
static void tm_trunc(fmpz_mod_poly_t A, TmP* P) {
    slong la = fmpz_mod_poly_length(A, P->ctx), lb = fmpz_mod_poly_length(P->rL, P->ctx);
    if (la < lb) { fmpz_mod_poly_zero(A, P->ctx); return; }
    slong lq = la - lb + 1;
    if (lq > P->rLinvlen) {
        slong want = lq > 2 * P->rLinvlen ? lq : 2 * P->rLinvlen;
        fmpz_mod_poly_t rev;
        fmpz_mod_poly_init(rev, P->ctx);
        fmpz_mod_poly_reverse(rev, P->rL, lb, P->ctx);
        fmpz_mod_poly_inv_series(P->rLinv, rev, want, P->ctx);
        P->rLinvlen = want;
        fmpz_mod_poly_clear(rev, P->ctx);
    }
    fmpz_mod_poly_t ra;
    fmpz_mod_poly_init(ra, P->ctx);
    fmpz_mod_poly_reverse(ra, A, la, P->ctx);
    fmpz_mod_poly_truncate(ra, lq, P->ctx);
    fmpz_mod_poly_mullow(ra, ra, P->rLinv, lq, P->ctx);
    fmpz_mod_poly_reverse(A, ra, lq, P->ctx);
    fmpz_mod_poly_clear(ra, P->ctx);
}

/* elements of the ring of U in the basis b: n polynomials, value P / r^Lc */
static fmpz_mod_poly_struct* tm_rnew(const TmP* P) {
    fmpz_mod_poly_struct* v = flint_malloc(sizeof(fmpz_mod_poly_struct) * (size_t)P->n);
    for (slong i = 0; i < P->n; i++) fmpz_mod_poly_init(v + i, P->ctx);
    return v;
}

static void tm_rfree(fmpz_mod_poly_struct* v, const TmP* P) {
    if (!v) return;
    for (slong i = 0; i < P->n; i++) fmpz_mod_poly_clear(v + i, P->ctx);
    flint_free(v);
}

static void tm_rset(fmpz_mod_poly_struct* a, const fmpz_mod_poly_struct* b, const TmP* P) {
    for (slong i = 0; i < P->n; i++) fmpz_mod_poly_set(a + i, b + i, P->ctx);
}

/* the common depth: P->Lc = L (the representatives of live elements are
 * rescaled by the caller, tm_rdepth) */
static void tm_set_depth(TmP* P, slong L) {
    P->Lc = L;
    fmpz_mod_poly_pow(P->rL, P->r, (ulong)L, P->ctx);
    P->rLinvlen = 0;
}

/* an element of depth L0 written at depth L1 >= L0 */
static void tm_rdepth(fmpz_mod_poly_struct* a, slong L0, slong L1, const TmP* P) {
    if (L1 == L0) return;
    fmpz_mod_poly_t t;
    fmpz_mod_poly_init(t, P->ctx);
    fmpz_mod_poly_pow(t, P->r, (ulong)(L1 - L0), P->ctx);
    for (slong i = 0; i < P->n; i++) fmpz_mod_poly_mul(a + i, a + i, t, P->ctx);
    fmpz_mod_poly_clear(t, P->ctx);
}

/* a = the scalar polynomial s (in b_0) */
static void tm_rscalar(fmpz_mod_poly_struct* a, const fmpz_mod_poly_t s, const TmP* P) {
    for (slong i = 1; i < P->n; i++) fmpz_mod_poly_zero(a + i, P->ctx);
    fmpz_mod_poly_mul(a + 0, s, P->rL, P->ctx);
}

/* z = a b (z may alias a or b).  t_ij = a_i b_j + a_j b_i (i < j) from
 * (a_i + a_j)(b_i + b_j) - a_i b_i - a_j b_j: n (n + 1)/2 products (squares
 * when a = b), each truncated, then the structure constants */
static void tm_rmul(fmpz_mod_poly_struct* z, const fmpz_mod_poly_struct* a, const fmpz_mod_poly_struct* b, TmP* P) {
    slong n = P->n;
    int sq = (a == b);
    fmpz_mod_poly_struct* acc = tm_rnew(P);
    fmpz_mod_poly_struct* dia = tm_rnew(P);        /* a_i b_i, untruncated */
    fmpz_mod_poly_t t, u, sa, sb;
    fmpz_mod_poly_init(t, P->ctx); fmpz_mod_poly_init(u, P->ctx);
    fmpz_mod_poly_init(sa, P->ctx); fmpz_mod_poly_init(sb, P->ctx);
    for (slong i = 0; i < n; i++) {
        if (fmpz_mod_poly_is_zero(a + i, P->ctx) || fmpz_mod_poly_is_zero(b + i, P->ctx)) continue;
        if (sq) fmpz_mod_poly_sqr(dia + i, a + i, P->ctx);
        else fmpz_mod_poly_mul(dia + i, a + i, b + i, P->ctx);
    }
    for (slong i = 0; i < n; i++) {
        for (slong j = i; j < n; j++) {
            if (j == i) fmpz_mod_poly_set(t, dia + i, P->ctx);
            else if (sq) {
                if (fmpz_mod_poly_is_zero(a + i, P->ctx) || fmpz_mod_poly_is_zero(a + j, P->ctx)) continue;
                fmpz_mod_poly_mul(t, a + i, a + j, P->ctx);
                fmpz_mod_poly_add(t, t, t, P->ctx);
            } else {
                int zi = fmpz_mod_poly_is_zero(a + i, P->ctx) && fmpz_mod_poly_is_zero(b + i, P->ctx);
                int zj = fmpz_mod_poly_is_zero(a + j, P->ctx) && fmpz_mod_poly_is_zero(b + j, P->ctx);
                if (zi || zj) continue;
                fmpz_mod_poly_add(sa, a + i, a + j, P->ctx);
                fmpz_mod_poly_add(sb, b + i, b + j, P->ctx);
                fmpz_mod_poly_mul(t, sa, sb, P->ctx);
                fmpz_mod_poly_sub(t, t, dia + i, P->ctx);
                fmpz_mod_poly_sub(t, t, dia + j, P->ctx);
            }
            if (fmpz_mod_poly_is_zero(t, P->ctx)) continue;
            tm_trunc(t, P);
            for (slong k = 0; k < n; k++) {
                const fmpz_mod_poly_struct* cc = P->cst + (i * n + j) * n + k;
                if (fmpz_mod_poly_is_zero(cc, P->ctx)) continue;
                fmpz_mod_poly_mul(u, t, cc, P->ctx);
                fmpz_mod_poly_add(acc + k, acc + k, u, P->ctx);
            }
        }
    }
    for (slong k = 0; k < n; k++) fmpz_mod_poly_swap(z + k, acc + k, P->ctx);
    tm_rfree(acc, P);
    tm_rfree(dia, P);
    fmpz_mod_poly_clear(t, P->ctx); fmpz_mod_poly_clear(u, P->ctx);
    fmpz_mod_poly_clear(sa, P->ctx); fmpz_mod_poly_clear(sb, P->ctx);
}

/* one coordinate element times another element of depth Lc (truncated) */
static void tm_emul(fmpz_mod_poly_t z, const fmpz_mod_poly_t a, const fmpz_mod_poly_t b, TmP* P) {
    fmpz_mod_poly_mul(z, a, b, P->ctx);
    tm_trunc(z, P);
}

/* the r-adic digits of R (deg R < nd deg r): out[off..off+nd-1], divide and
 * conquer with rpow[e] = r^(2^e) and rinv[e] the inverse series of its
 * reversal (one Newton division per node, the divisor inverted once per
 * level) */
static void tm_radic(fmpz_mod_poly_struct* out, slong off, slong nd, const fmpz_mod_poly_t R,
                     const fmpz_mod_poly_struct* rpow, const fmpz_mod_poly_struct* rinv, slong e, const TmP* P) {
    if (nd <= 0) return;
    if (e == 0 || nd == 1) {
        fmpz_mod_poly_set(out + off, R, P->ctx);
        return;
    }
    slong half = (slong)1 << (e - 1);
    if (half >= nd) { tm_radic(out, off, nd, R, rpow, rinv, e - 1, P); return; }
    const fmpz_mod_poly_struct* B = rpow + (e - 1);
    if (fmpz_mod_poly_length(R, P->ctx) < fmpz_mod_poly_length(B, P->ctx)) {
        tm_radic(out, off, half, R, rpow, rinv, e - 1, P);
        return;
    }
    fmpz_mod_poly_t hi, lo;
    fmpz_mod_poly_init(hi, P->ctx); fmpz_mod_poly_init(lo, P->ctx);
    fmpz_mod_poly_divrem_newton_n_preinv(hi, lo, R, B, rinv + (e - 1), P->ctx);
    tm_radic(out, off, half, lo, rpow, rinv, e - 1, P);
    tm_radic(out, off + half, nd - half, hi, rpow, rinv, e - 1, P);
    fmpz_mod_poly_clear(hi, P->ctx); fmpz_mod_poly_clear(lo, P->ctx);
}

/* The digits of x^p R from those of R = Sum_l d_l r^l (deg d_l < deg r), in
 * place: x^p d_l + carry = c r + d'_l, low to high (deg carry < p), one small
 * division per digit (ac_kedlaya.c, kd_shift_digits).  0 when the digits
 * overflow nd. */
static int tm_shift_digits(fmpz_mod_poly_struct* dig, slong nd, const TmP* P) {
    fmpz_mod_poly_t carry, t, q;
    fmpz_mod_poly_init(carry, P->ctx); fmpz_mod_poly_init(t, P->ctx); fmpz_mod_poly_init(q, P->ctx);
    for (slong l = 0; l < nd; l++) {
        if (fmpz_mod_poly_is_zero(dig + l, P->ctx) && fmpz_mod_poly_is_zero(carry, P->ctx)) continue;
        fmpz_mod_poly_shift_left(t, dig + l, (slong)P->p, P->ctx);
        fmpz_mod_poly_add(t, t, carry, P->ctx);
        fmpz_mod_poly_divrem(q, dig + l, t, P->r, P->ctx);
        fmpz_mod_poly_swap(carry, q, P->ctx);
    }
    int ok = fmpz_mod_poly_is_zero(carry, P->ctx);
    fmpz_mod_poly_clear(carry, P->ctx); fmpz_mod_poly_clear(t, P->ctx); fmpz_mod_poly_clear(q, P->ctx);
    return ok;
}

/* (x^i mod r) for i < len, as dr-coefficient rows of out (fmpz, len x dr) */
static void tm_xpow_mod_r(fmpz* out, slong len, const TmP* P) {
    slong dr = P->dr;
    fmpz_t lcinv, c, t;
    fmpz_init(lcinv); fmpz_init(c); fmpz_init(t);
    fmpz_mod_poly_get_coeff_fmpz(lcinv, P->r, dr, P->ctx);
    fmpz_invmod(lcinv, lcinv, P->pw);
    fmpz* cur = _fmpz_vec_init(dr + 1);
    for (slong i = 0; i < len; i++) {
        if (i < dr) { _fmpz_vec_zero(cur, dr + 1); fmpz_one(cur + i); }
        else {
            /* cur = x cur mod r */
            for (slong k = dr; k >= 1; k--) fmpz_set(cur + k, cur + k - 1);
            fmpz_zero(cur + 0);
            fmpz_mul(c, cur + dr, lcinv);
            fmpz_mod(c, c, P->pw);
            for (slong k = 0; k < dr; k++) {
                fmpz_mod_poly_get_coeff_fmpz(t, P->r, k, P->ctx);
                fmpz_submul(cur + k, c, t);
                fmpz_mod(cur + k, cur + k, P->pw);
            }
            fmpz_zero(cur + dr);
        }
        for (slong k = 0; k < dr; k++) fmpz_set(out + i * dr + k, cur + k);
    }
    _fmpz_vec_clear(cur, dr + 1);
    fmpz_clear(lcinv); fmpz_clear(c); fmpz_clear(t);
}

/* v / p^c for the largest c <= maxv dividing every entry; returns c */
static slong tm_content(fmpz* v, slong len, ulong p, slong maxv) {
    slong c = maxv;
    fmpz_t t;
    fmpz_init(t);
    for (slong i = 0; i < len && c > 0; i++) {
        if (fmpz_is_zero(v + i)) continue;
        slong k = 0;
        fmpz_set(t, v + i);
        while (k < c && fmpz_divisible_si(t, (slong)p)) { fmpz_divexact_ui(t, t, p); k++; }
        c = k;
    }
    if (c > 0) {
        fmpz_set_ui(t, p);
        fmpz_pow_ui(t, t, (ulong)c);
        for (slong i = 0; i < len; i++) if (!fmpz_is_zero(v + i)) fmpz_divexact(v + i, v + i, t);
    }
    fmpz_clear(t);
    return c;
}

/* ================================================================== */
/*  The left kernel over Z/p^W (a DVR elimination) and its echelon    */
/* ================================================================== */

static slong tm_valz(const fmpz_t a, ulong p, slong W) {
    if (fmpz_is_zero(a)) return W;
    slong v = 0;
    fmpz_t t;
    fmpz_init_set(t, a);
    while (v < W && fmpz_divisible_si(t, (slong)p)) { fmpz_divexact_ui(t, t, p); v++; }
    fmpz_clear(t);
    return v;
}

/* a saturated basis K (expect x rows) of {w : w C = 0}, C rows x cols over
 * Z/p^W, in reduced echelon form with unit pivots (piv[q] its pivot column);
 * 0 when the kernel does not have rank expect */
static int tm_kernel(fmpz_mat_t K, slong* piv, const fmpz_mat_t C, slong expect, const TmP* P, slong tol) {
    slong rows = fmpz_mat_nrows(C), cols = fmpz_mat_ncols(C), W = P->W;
    ulong p = P->p;
    fmpz_mat_t A;
    fmpz_mat_init(A, rows, cols + rows);
    for (slong i = 0; i < rows; i++) {
        for (slong j = 0; j < cols; j++) fmpz_mod(fmpz_mat_entry(A, i, j), fmpz_mat_entry(C, i, j), P->pw);
        fmpz_one(fmpz_mat_entry(A, i, cols + i));
    }
    char* used = flint_calloc((size_t)rows, 1);
    fmpz_t f, u, pv;
    fmpz_init(f); fmpz_init(u); fmpz_init(pv);
    int ok = 1;
    slong loss = 0;
    for (slong step = 0; ok && step < rows - expect; step++) {
        slong bi = -1, bj = -1, bv = W;
        for (slong i = 0; i < rows && bv > 0; i++) {
            if (used[i]) continue;
            for (slong j = 0; j < cols; j++) {
                slong v = tm_valz(fmpz_mat_entry(A, i, j), p, W);
                if (v < bv) { bv = v; bi = i; bj = j; if (v == 0) break; }
            }
        }
        if (bi < 0 || bv >= W - tol) { ok = 0; break; }
        loss += bv;
        used[bi] = 1;
        fmpz_set_ui(pv, p);
        fmpz_pow_ui(pv, pv, (ulong)bv);
        fmpz_divexact(u, fmpz_mat_entry(A, bi, bj), pv);
        fmpz_invmod(u, u, P->pw);
        for (slong i = 0; i < rows; i++) {
            if (used[i] || fmpz_is_zero(fmpz_mat_entry(A, i, bj))) continue;
            fmpz_divexact(f, fmpz_mat_entry(A, i, bj), pv);
            fmpz_mul(f, f, u);
            fmpz_mod(f, f, P->pw);
            for (slong j = 0; j < cols + rows; j++) {
                if (fmpz_is_zero(fmpz_mat_entry(A, bi, j))) continue;
                fmpz_submul(fmpz_mat_entry(A, i, j), f, fmpz_mat_entry(A, bi, j));
                fmpz_mod(fmpz_mat_entry(A, i, j), fmpz_mat_entry(A, i, j), P->pw);
            }
        }
    }
    /* the remaining rows: C-part zero to the precision left */
    slong q = 0;
    for (slong i = 0; ok && i < rows; i++) {
        if (used[i]) continue;
        for (slong j = 0; j < cols && ok; j++)
            if (tm_valz(fmpz_mat_entry(A, i, j), p, W) < W - loss - tol) ok = 0;
        if (!ok) break;
        if (q >= expect) { ok = 0; break; }
        for (slong j = 0; j < rows; j++) fmpz_set(fmpz_mat_entry(K, q, j), fmpz_mat_entry(A, i, cols + j));
        q++;
    }
    if (ok && q != expect) ok = 0;
    /* reduced echelon form with unit pivots */
    char* pc = flint_calloc((size_t)rows, 1);
    for (slong i = 0; ok && i < expect; i++) {
        slong j0 = -1;
        for (slong j = 0; j < rows; j++)
            if (!pc[j] && fmpz_fdiv_ui(fmpz_mat_entry(K, i, j), p) != 0) { j0 = j; break; }
        if (j0 < 0) { ok = 0; break; }
        pc[j0] = 1;
        piv[i] = j0;
        fmpz_invmod(u, fmpz_mat_entry(K, i, j0), P->pw);
        for (slong j = 0; j < rows; j++) {
            fmpz_mul(fmpz_mat_entry(K, i, j), fmpz_mat_entry(K, i, j), u);
            fmpz_mod(fmpz_mat_entry(K, i, j), fmpz_mat_entry(K, i, j), P->pw);
        }
        for (slong i2 = 0; i2 < expect; i2++) {
            if (i2 == i || fmpz_is_zero(fmpz_mat_entry(K, i2, j0))) continue;
            fmpz_set(f, fmpz_mat_entry(K, i2, j0));
            for (slong j = 0; j < rows; j++) {
                fmpz_submul(fmpz_mat_entry(K, i2, j), f, fmpz_mat_entry(K, i, j));
                fmpz_mod(fmpz_mat_entry(K, i2, j), fmpz_mat_entry(K, i2, j), P->pw);
            }
        }
    }
    flint_free(pc);
    fmpz_clear(f); fmpz_clear(u); fmpz_clear(pv);
    flint_free(used);
    fmpz_mat_clear(A);
    return ok;
}

/* ================================================================== */
/*  Small matrices over (Z/p^W)[x]/(r)                                 */
/* ================================================================== */

static void tm_pmat_mul(fmpz_mod_poly_struct* C, const fmpz_mod_poly_struct* A, const fmpz_mod_poly_struct* B,
                        slong n, const TmP* P) {
    fmpz_mod_poly_struct* t = flint_malloc(sizeof(fmpz_mod_poly_struct) * (size_t)(n * n));
    fmpz_mod_poly_t u;
    fmpz_mod_poly_init(u, P->ctx);
    for (slong i = 0; i < n * n; i++) fmpz_mod_poly_init(t + i, P->ctx);
    for (slong i = 0; i < n; i++)
        for (slong k = 0; k < n; k++) {
            if (fmpz_mod_poly_is_zero(A + i * n + k, P->ctx)) continue;
            for (slong j = 0; j < n; j++) {
                if (fmpz_mod_poly_is_zero(B + k * n + j, P->ctx)) continue;
                fmpz_mod_poly_mulmod(u, A + i * n + k, B + k * n + j, P->r, P->ctx);
                fmpz_mod_poly_add(t + i * n + j, t + i * n + j, u, P->ctx);
            }
        }
    for (slong i = 0; i < n * n; i++) { fmpz_mod_poly_swap(C + i, t + i, P->ctx); fmpz_mod_poly_clear(t + i, P->ctx); }
    flint_free(t);
    fmpz_mod_poly_clear(u, P->ctx);
}

static fmpz_mod_poly_struct* tm_pmat_new(slong len, const TmP* P) {
    fmpz_mod_poly_struct* v = flint_malloc(sizeof(fmpz_mod_poly_struct) * (size_t)(len > 0 ? len : 1));
    for (slong i = 0; i < len; i++) fmpz_mod_poly_init(v + i, P->ctx);
    return v;
}

static void tm_pmat_free(fmpz_mod_poly_struct* v, slong len, const TmP* P) {
    if (!v) return;
    for (slong i = 0; i < len; i++) fmpz_mod_poly_clear(v + i, P->ctx);
    flint_free(v);
}

/* the residue i/e mod p^W */
static void tm_lam_mod(fmpz_t out, slong i, slong e, const TmP* P) {
    fmpz_t t;
    fmpz_init_set_si(t, e);
    fmpz_invmod(t, t, P->pw);
    fmpz_mul_si(out, t, i);
    fmpz_mod(out, out, P->pw);
    fmpz_clear(t);
}

/* ================================================================== */
/*  The finish: charpoly, the factor at infinity, the checks           */
/* ================================================================== */

static int tm_finish(fmpz_mat_t G, const slong* scol, slong nb, slong g, slong Nt, const fmpz* Einf, slong ne,
                     const ac_bpoly_t f, ulong p, const TmP* P, fmpz* L) {
    slong W = P->W;
    int ok = 1;
    fmpz_t tmp, tmp2, pa;
    fmpz_init(tmp); fmpz_init(tmp2); fmpz_init(pa);
    slong S = 0;
    for (slong i = 0; i < nb; i++) if (scol[i] > S) S = scol[i];
    if (W - S < Nt + 1) ok = tm_fail(__LINE__);
    for (slong i = 0; ok && i < nb; i++) {
        fmpz_set_ui(pa, p);
        fmpz_pow_ui(pa, pa, (ulong)(S - scol[i]));
        for (slong rr = 0; rr < nb; rr++) fmpz_mul(fmpz_mat_entry(G, rr, i), fmpz_mat_entry(G, rr, i), pa);
    }
    if (ok) fmpz_mat_scalar_smod(G, G, P->pw);
    fmpz_poly_t cp;
    fmpz_poly_init(cp);
    if (ok) fmpz_mat_charpoly(cp, G);
    fmpz_t pn, pnh, ps;
    fmpz_init(pn); fmpz_init(pnh); fmpz_init(ps);
    fmpz_set_ui(pn, p);
    fmpz_pow_ui(pn, pn, (ulong)Nt);
    fmpz_fdiv_q_2exp(pnh, pn, 1);
    fmpz* e = _fmpz_vec_init(nb + 1);
    for (slong i = 0; ok && i <= nb; i++) {
        fmpz_poly_get_coeff_fmpz(tmp, cp, nb - i);
        fmpz_set_ui(ps, p);
        fmpz_pow_ui(ps, ps, (ulong)(i * S));
        fmpz_fdiv_qr(tmp, tmp2, tmp, ps);
        if (!fmpz_is_zero(tmp2)) { ok = tm_fail(__LINE__); break; }   /* not p-integral */
        fmpz_mod(e + i, tmp, pn);
    }
    /* divide by the factor at infinity, Einf = 1 + Einf[1] T^-1 + ... (degree ne) */
    fmpz* c = _fmpz_vec_init(nb + 1);
    for (slong i = 0; ok && i <= nb; i++) {
        fmpz_set(tmp, e + i);
        for (slong j = 1; j <= ne && j <= i; j++) {
            if (i - j > 2 * g) continue;
            fmpz_submul(tmp, Einf + j, c + i - j);
        }
        fmpz_mod(tmp, tmp, pn);
        if (i <= 2 * g) fmpz_set(c + i, tmp);
        else if (!fmpz_is_zero(tmp)) ok = tm_fail(__LINE__);          /* not divisible */
    }
    if (ok && nb != 2 * g + ne) ok = tm_fail(__LINE__);
    for (slong i = 0; ok && i <= g; i++) {
        fmpz_set(L + i, c + i);
        if (fmpz_cmp(L + i, pnh) > 0) fmpz_sub(L + i, L + i, pn);
        double lb = lgamma(2.0 * g + 1) - lgamma(i + 1.0) - lgamma(2.0 * g - i + 1) + (i / 2.0) * log((double)p);
        double av2 = fmpz_get_d(L + i);
        if (av2 < 0) av2 = -av2;
        if (av2 > 0 && log(av2) > lb + 1e-9) ok = tm_fail(__LINE__);
    }
    if (ok && !fmpz_is_one(L + 0)) ok = tm_fail(__LINE__);
    for (slong i = 1; ok && i <= g; i++) {
        fmpz_set_ui(ps, p);
        fmpz_pow_ui(ps, ps, (ulong)(g - i));
        fmpz_mul(L + 2 * g - i, L + i, ps);
        fmpz_mod(tmp, L + 2 * g - i, pn);
        if (!fmpz_equal(tmp, c + 2 * g - i)) ok = tm_fail(__LINE__);
    }
    if (ok) {
        fmpz_set_ui(ps, p);
        fmpz_pow_ui(ps, ps, (ulong)g);
        fmpz_set(L + 2 * g, ps);
        fmpz_mod(tmp, L + 2 * g, pn);
        if (!fmpz_equal(tmp, c + 2 * g)) ok = tm_fail(__LINE__);
    }
    /* N_1 (and N_2) against a direct count of places */
    if (ok) {
        slong rmax = ((double)p * (double)p <= 4.0e4) ? 2 : 1;
        if (rmax > g) rmax = g;
        slong N[2] = {0, 0};
        if (!ac_place_counts(f, p, rmax, N)) ok = tm_fail(__LINE__);
        if (ok && fmpz_cmp_si(L + 1, N[0] - (slong)p - 1) != 0) ok = tm_fail(__LINE__);
        if (ok && rmax >= 2) {
            /* N_2 = p^2 + 1 - (a_1^2 - 2 a_2) */
            fmpz_mul(tmp, L + 1, L + 1);
            fmpz_submul_ui(tmp, L + 2, 2);
            fmpz_set_ui(tmp2, p);
            fmpz_mul_ui(tmp2, tmp2, p);
            fmpz_add_ui(tmp2, tmp2, 1);
            fmpz_sub(tmp2, tmp2, tmp);
            if (fmpz_cmp_si(tmp2, N[1]) != 0) ok = tm_fail(__LINE__);
        }
    }
    _fmpz_vec_clear(c, nb + 1);
    _fmpz_vec_clear(e, nb + 1);
    fmpz_clear(pn); fmpz_clear(pnh); fmpz_clear(ps);
    fmpz_poly_clear(cp);
    fmpz_clear(tmp); fmpz_clear(tmp2); fmpz_clear(pa);
    return ok;
}

/* ================================================================== */
/*  The algorithm at one prime                                         */
/* ================================================================== */

/* the factor at infinity: Prod_(phi | f(a, y) mod p) (T^deg phi - p^deg phi) / (T - p),
 * as the coefficients of T^(ne - i), i = 0..ne (ne = n - 1); 0 unless f(a, y)
 * is squarefree of degree n mod p */
static int tm_einf(fmpz* Einf, const ac_bpoly_t f, slong a, ulong p) {
    slong n = f->len - 1;
    nmod_poly_t fa;
    nmod_poly_init(fa, p);
    ulong am = (ulong)(((a % (slong)p) + (slong)p) % (slong)p);
    nmod_poly_t ci;
    nmod_poly_init(ci, p);
    for (slong i = 0; i <= n; i++) {
        fmpz_poly_get_nmod_poly(ci, f->c + i);
        nmod_poly_set_coeff_ui(fa, i, nmod_poly_evaluate_nmod(ci, am));
    }
    nmod_poly_clear(ci);
    int ok = nmod_poly_degree(fa) == n;
    if (ok) {
        nmod_poly_t d, g;
        nmod_poly_init(d, p); nmod_poly_init(g, p);
        nmod_poly_derivative(d, fa);
        nmod_poly_gcd(g, fa, d);
        ok = nmod_poly_degree(g) == 0;
        nmod_poly_clear(d); nmod_poly_clear(g);
    }
    if (ok && Einf) {
        nmod_poly_factor_t fac;
        nmod_poly_factor_init(fac);
        nmod_poly_factor(fac, fa);
        fmpz_poly_t pr, t;
        fmpz_poly_init(pr); fmpz_poly_init(t);
        fmpz_poly_one(pr);
        fmpz_t pk;
        fmpz_init(pk);
        for (slong i = 0; i < fac->num; i++) {
            slong dg = nmod_poly_degree(fac->p + i);
            for (slong m = 0; m < fac->exp[i]; m++) {
                fmpz_poly_zero(t);
                fmpz_poly_set_coeff_ui(t, dg, 1);
                fmpz_set_ui(pk, p);
                fmpz_pow_ui(pk, pk, (ulong)dg);
                fmpz_neg(pk, pk);
                fmpz_poly_set_coeff_fmpz(t, 0, pk);
                fmpz_poly_mul(pr, pr, t);
            }
        }
        /* divide by T - p (synthetic) */
        fmpz_poly_zero(t);
        fmpz_poly_set_coeff_ui(t, 1, 1);
        fmpz_set_ui(pk, p);
        fmpz_neg(pk, pk);
        fmpz_poly_set_coeff_fmpz(t, 0, pk);
        fmpz_poly_t q, rr;
        fmpz_poly_init(q); fmpz_poly_init(rr);
        fmpz_poly_divrem(q, rr, pr, t);
        if (!fmpz_poly_is_zero(rr) || fmpz_poly_degree(q) != n - 1) ok = 0;
        for (slong i = 0; ok && i <= n - 1; i++) fmpz_poly_get_coeff_fmpz(Einf + i, q, n - 1 - i);
        fmpz_poly_clear(q); fmpz_poly_clear(rr);
        fmpz_clear(pk);
        fmpz_poly_clear(pr); fmpz_poly_clear(t);
        nmod_poly_factor_clear(fac);
    }
    nmod_poly_clear(fa);
    return ok;
}

/* the index degree of the integral basis of Q mod p (ac_intbasis_modp.c), or -1 */
static slong tm_index_mod_p(const TmData* T, const AcCurve* c, ulong p) {
    Expr* fe = ac_bpoly_to_expr(T->Q, c->x, c->y);
    Expr* vars = ac_fn(SYM_List, 2, expr_copy((Expr*)c->x), expr_copy((Expr*)c->y));
    int oq = ac_quiet;
    ac_quiet = 1;
    Expr* canon = ac_canonicalize(SYM_AlgebraicCurve, fe, vars);
    expr_free(fe);
    expr_free(vars);
    slong s = -1;
    if (canon) {
        AcCurve* c2 = ac_curve_lookup(canon);
        expr_free(canon);
        if (c2) {
            Expr* data = ac_integral_basis_data_mod(c2, p, SYM_AlgebraicCurve);
            ac_curve_release(c2);
            if (data && ac_is_head(data, SYM_List) && (slong)data->data.function.arg_count == T->n) {
                ac_bpoly_t B;
                ac_bpoly_init(B);
                fmpq_t q;
                fmpq_init(q);
                s = 0;
                for (slong d = 0; d < T->n; d++) {
                    Expr* pr = data->data.function.args[d];
                    if (!ac_is_head(pr, SYM_List) || pr->data.function.arg_count != 2 ||
                        !ac_bpoly_from_expr_content(B, pr->data.function.args[1], c->x, c->y, q) || B->len != 1) {
                        s = -1;
                        break;
                    }
                    s += fmpz_poly_degree(B->c + 0);
                }
                fmpq_clear(q);
                ac_bpoly_clear(B);
            }
            if (data) expr_free(data);
        }
    }
    ac_quiet = oq;
    return s;
}

/* the run at one prime with the record T; sbud the scale budget.  L has
 * 2g + 1 entries.  Returns 1 with L filled, -1 when the scale budget was
 * exceeded (retry with more), 0 otherwise. */
static int tm_run(const TmData* T, const AcCurve* c, ulong p, int level, slong sbud_extra, fmpz* L) {
    slong n = T->n, g = T->genus, dr = fmpz_poly_degree(T->r);
    if (g < 1) return tm_fail(__LINE__);
    slong m = 2 * g + n - 1;                 /* dim H^1(X') */
    slong NU = n * (dr - 1) + 1;             /* dim H^1(U) = E_red */
    if (NU - m < 0) return tm_fail(__LINE__);
    slong rhomax = 0;
    for (slong d = 0; d < n; d++) if (T->rho[d] > rhomax) rhomax = T->rho[d];
    /* depths of the denominators: del_m | r^kd, gden_m | r^kg */
    slong* kd = flint_calloc((size_t)n, sizeof(slong));
    slong* kg = flint_calloc((size_t)n, sizeof(slong));
    fmpz_poly_struct* rkd = flint_malloc(sizeof(fmpz_poly_struct) * (size_t)n);
    fmpz_poly_struct* rkg = flint_malloc(sizeof(fmpz_poly_struct) * (size_t)n);
    int ok = 1, prec_fail = 0;
    slong kmax = 0, kgmax = 0;
    for (slong j = 0; j < n; j++) {
        fmpz_poly_init(rkd + j); fmpz_poly_init(rkg + j);
        if (T->kd_given) {
            /* a supplied record: the exponents and the quotients r^k / den
             * were computed exactly over K and come as images */
            kd[j] = T->kd_given[j]; kg[j] = T->kg_given[j];
            fmpz_poly_set(rkd + j, T->rkd_given + j);
            fmpz_poly_set(rkg + j, T->rkg_given + j);
        }
        for (int pass = 0; pass < 2 && ok && !T->kd_given; pass++) {
            const fmpz_poly_struct* den = pass == 0 ? T->del + j : T->gden + j;
            fmpz_poly_struct* out = pass == 0 ? rkd + j : rkg + j;
            slong* kk = pass == 0 ? kd + j : kg + j;
            fmpz_poly_t pw;
            fmpz_poly_init(pw);
            fmpz_poly_one(pw);
            for (slong k = 0; k <= 64; k++) {
                if (fmpz_poly_divides(out, pw, den)) { *kk = k; break; }
                if (k == 64) ok = tm_fail(__LINE__);
                fmpz_poly_mul(pw, pw, T->r);
            }
            fmpz_poly_clear(pw);
        }
        if (kd[j] > kmax) kmax = kd[j];
        if (kg[j] > kgmax) kgmax = kg[j];
    }
    /* ---- precision ------------------------------------------------- */
    slong Nt = 1;
    for (slong i = 1; i <= g; i++) {
        double lb = lgamma(2.0 * g + 1) - lgamma(i + 1.0) - lgamma(2.0 * g - i + 1) + log(2.0);
        slong ni = (slong)ceil(lb / log((double)p) + i / 2.0) + 1;
        if (ni > Nt) Nt = ni;
    }
    /* level 0 (lean): margins of a few digits over the logarithmic losses;
     * level 1: the generous margins (a failed check at level 0 repeats the
     * run there) */
    slong emarg = level == 0 ? 2 + tm_clog(2.0 * n * dr, p)
                             : 2 * tm_clog(4.0 * n * dr, p) + 2 * tm_clog(2.0 * n * p * (Nt + 10), p) + 4;
    slong Pp = Nt + emarg;
    slong K = Pp + 2 + (level == 0 ? 1 : 2) * tm_clog(4.0 * n * p * (Pp + 10), p);
    slong Lc = (slong)p * (K + kgmax + (level == 0 ? 2 : 4 + kmax));
    slong lam_f = tm_clog((double)n * (Lc + 2.0), p);
    slong lam_i = tm_clog(4.0 * (double)p * (double)(dr + rhomax + 2) * (double)(n + 1) * (kmax + 2), p);
    slong sbud = lam_f + lam_i + 4 + sbud_extra;
    slong W = Pp + lam_f + lam_i + sbud + 2;
    /* images valid only modulo p^Nvalid: the caller must supply them at the
     * precision this run needs (the code -2, with tm_need_W) */
    if (T->Nvalid > 0 && W > T->Nvalid) {
        tm_need_W = W;
        for (slong j = 0; j < n; j++) { fmpz_poly_clear(rkd + j); fmpz_poly_clear(rkg + j); }
        flint_free(rkd); flint_free(rkg);
        flint_free(kd); flint_free(kg);
        return -2;
    }
#ifdef TM_PROFILE
    fprintf(stderr, "TMPAR g=%ld n=%ld dr=%ld Nt=%ld Pp=%ld K=%ld Lc=%ld W=%ld m=%ld NU=%ld kmax=%ld kg=%ld nlam=%ld\n", (long)g,(long)n,(long)dr,(long)Nt,(long)Pp,(long)K,(long)Lc,(long)W,(long)m,(long)NU,(long)kmax,(long)kgmax,(long)T->nlam);
#endif

    TmP Pd;
    TmP* P = &Pd;
    P->p = p; P->W = W; P->n = n; P->dr = dr; P->Lc = Lc;
    fmpz_init(P->pw);
    fmpz_set_ui(P->pw, p);
    fmpz_pow_ui(P->pw, P->pw, (ulong)W);
    fmpz_mod_ctx_init(P->ctx, P->pw);
    fmpz_mod_poly_init(P->r, P->ctx);
    fmpz_mod_poly_init(P->rL, P->ctx);
    fmpz_mod_poly_init(P->rLinv, P->ctx);
    P->rLinvlen = 0;
    P->cst = tm_pmat_new(n * n * n, P);
    tm_z2p(P->r, T->r, P);
    if (fmpz_fdiv_ui(T->r->coeffs + dr, p) == 0) ok = tm_fail(__LINE__);
    fmpz_mod_poly_pow(P->rL, P->r, (ulong)Lc, P->ctx);
    for (slong i = 0; ok && i < n * n * n; i++) if (!tm_q2p(P->cst + i, T->cst + i, P)) ok = tm_fail(__LINE__);

    fmpz_t tmp, tmp2, pa;
    fmpz_init(tmp); fmpz_init(tmp2); fmpz_init(pa);
    /* ---- r squarefree mod p; inv(r') mod r over Z/p^W ---------------- */
    fmpz_mod_poly_t rd, rdinv;
    fmpz_mod_poly_init(rd, P->ctx); fmpz_mod_poly_init(rdinv, P->ctx);
    fmpz_mod_poly_derivative(rd, P->r, P->ctx);
    if (ok) {
        nmod_poly_t rp, rdp, ti;
        nmod_poly_init(rp, p); nmod_poly_init(rdp, p); nmod_poly_init(ti, p);
        fmpz_poly_get_nmod_poly(rp, T->r);
        nmod_poly_derivative(rdp, rp);
        if (!nmod_poly_invmod(ti, rdp, rp)) ok = tm_fail(__LINE__);
        for (slong i = 0; ok && i <= nmod_poly_degree(ti); i++) {
            fmpz_set_ui(tmp, nmod_poly_get_coeff_ui(ti, i));
            fmpz_mod_poly_set_coeff_fmpz(rdinv, i, tmp, P->ctx);
        }
        nmod_poly_clear(rp); nmod_poly_clear(rdp); nmod_poly_clear(ti);
        fmpz_mod_poly_t u, two;
        fmpz_mod_poly_init(u, P->ctx); fmpz_mod_poly_init(two, P->ctx);
        fmpz_mod_poly_set_ui(two, 2, P->ctx);
        for (slong prec = 1; ok && prec < W; prec *= 2) {
            fmpz_mod_poly_mulmod(u, rdinv, rd, P->r, P->ctx);
            fmpz_mod_poly_sub(u, two, u, P->ctx);
            fmpz_mod_poly_mulmod(rdinv, rdinv, u, P->r, P->ctx);
        }
        fmpz_mod_poly_clear(u, P->ctx); fmpz_mod_poly_clear(two, P->ctx);
    }
    /* ---- the eigenvalue differences over one factor are p-units ------- */
    for (slong f = 0; ok && f < T->nfac; f++)
        for (slong i = 0; ok && i < T->nlam; i++)
            for (slong j = i + 1; ok && j < T->nlam; j++) {
                if (!T->lmask[f * T->nlam + i] || !T->lmask[f * T->nlam + j]) continue;
                slong num = T->lam_i[i] * T->lam_e[j] - T->lam_i[j] * T->lam_e[i];
                if (num % (slong)p == 0) ok = tm_fail(__LINE__);
            }
    /* ---- M, A = M inv(r') mod r, the projectors ---------------------- */
    slong nl = T->nlam;
    fmpz_mod_poly_struct* Mp = tm_pmat_new(n * n, P);
    fmpz_mod_poly_struct* Am = tm_pmat_new(n * n, P);
    fmpz_mod_poly_struct* E = tm_pmat_new(nl * n * n, P);       /* E_lam */
    fmpz_mod_poly_struct* Pl = tm_pmat_new(nl * n * n, P);      /* inv(r') E_lam */
    for (slong i = 0; ok && i < n * n; i++) {
        if (!tm_q2p(Mp + i, T->M + i, P)) ok = tm_fail(__LINE__);
        else fmpz_mod_poly_mulmod(Am + i, Mp + i, rdinv, P->r, P->ctx);
    }
    {
        fmpz_mod_poly_struct* F = tm_pmat_new(n * n, P);
        fmpz_mod_poly_struct* H = tm_pmat_new(n * n, P);
        /* the idempotents e_t of Z/p^W[x]/(r) for the factors r_t: mod p by
         * CRT, lifted by e <- 3 e^2 - 2 e^3 */
        fmpz_mod_poly_struct* idem = tm_pmat_new(T->nfac, P);
        {
            nmod_poly_t rp, ft, co, iv, e;
            nmod_poly_init(rp, p); nmod_poly_init(ft, p); nmod_poly_init(co, p);
            nmod_poly_init(iv, p); nmod_poly_init(e, p);
            fmpz_poly_get_nmod_poly(rp, T->r);
            fmpz_mod_poly_t u2, u3;
            fmpz_mod_poly_init(u2, P->ctx); fmpz_mod_poly_init(u3, P->ctx);
            for (slong f = 0; ok && f < T->nfac; f++) {
                fmpz_poly_get_nmod_poly(ft, T->rfac + f);
                nmod_poly_div(co, rp, ft);
                if (!nmod_poly_invmod(iv, co, ft)) { ok = tm_fail(__LINE__); break; }
                nmod_poly_mulmod(e, co, iv, rp);
                for (slong i = 0; i <= nmod_poly_degree(e); i++) {
                    fmpz_set_ui(tmp, nmod_poly_get_coeff_ui(e, i));
                    fmpz_mod_poly_set_coeff_fmpz(idem + f, i, tmp, P->ctx);
                }
                for (slong prec = 1; prec < W; prec *= 2) {
                    fmpz_mod_poly_mulmod(u2, idem + f, idem + f, P->r, P->ctx);
                    fmpz_mod_poly_mulmod(u3, u2, idem + f, P->r, P->ctx);
                    fmpz_mod_poly_scalar_mul_ui(u2, u2, 3, P->ctx);
                    fmpz_mod_poly_scalar_mul_ui(u3, u3, 2, P->ctx);
                    fmpz_mod_poly_sub(idem + f, u2, u3, P->ctx);
                }
            }
            fmpz_mod_poly_clear(u2, P->ctx); fmpz_mod_poly_clear(u3, P->ctx);
            nmod_poly_clear(rp); nmod_poly_clear(ft); nmod_poly_clear(co);
            nmod_poly_clear(iv); nmod_poly_clear(e);
        }
        /* E_lam = Sum_(t : lam over r_t) e_t Prod_(mu over r_t, mu != lam) (A - mu)/(lam - mu) */
        for (slong l = 0; ok && l < nl; l++) {
            fmpz_mod_poly_struct* El = E + l * n * n;
            for (slong f = 0; ok && f < T->nfac; f++) {
                if (!T->lmask[f * nl + l]) continue;
                for (slong i = 0; i < n * n; i++) fmpz_mod_poly_zero(H + i, P->ctx);
                for (slong i = 0; i < n; i++) fmpz_mod_poly_set(H + i * n + i, idem + f, P->ctx);
                for (slong mu = 0; ok && mu < nl; mu++) {
                    if (mu == l || !T->lmask[f * nl + mu]) continue;
                    fmpz_t lm, mm, dd;
                    fmpz_init(lm); fmpz_init(mm); fmpz_init(dd);
                    tm_lam_mod(lm, T->lam_i[l], T->lam_e[l], P);
                    tm_lam_mod(mm, T->lam_i[mu], T->lam_e[mu], P);
                    fmpz_sub(dd, lm, mm);
                    fmpz_mod(dd, dd, P->pw);
                    if (!fmpz_invmod(dd, dd, P->pw)) ok = tm_fail(__LINE__);
                    for (slong i = 0; i < n * n; i++) fmpz_mod_poly_set(F + i, Am + i, P->ctx);
                    for (slong i = 0; i < n; i++) {
                        fmpz_mod_poly_get_coeff_fmpz(tmp, F + i * n + i, 0, P->ctx);
                        fmpz_sub(tmp, tmp, mm);
                        fmpz_mod(tmp, tmp, P->pw);
                        fmpz_mod_poly_set_coeff_fmpz(F + i * n + i, 0, tmp, P->ctx);
                    }
                    for (slong i = 0; i < n * n; i++) fmpz_mod_poly_scalar_mul_fmpz(F + i, F + i, dd, P->ctx);
                    tm_pmat_mul(H, H, F, n, P);
                    fmpz_clear(lm); fmpz_clear(mm); fmpz_clear(dd);
                }
                for (slong i = 0; i < n * n; i++) fmpz_mod_poly_add(El + i, El + i, H + i, P->ctx);
            }
        }
        tm_pmat_free(H, n * n, P);
        tm_pmat_free(idem, T->nfac, P);
        /* checks: Sum E = I, A E_lam = lam E_lam */
        for (slong i = 0; ok && i < n * n; i++) {
            fmpz_mod_poly_zero(F + i, P->ctx);
            for (slong l = 0; l < nl; l++) fmpz_mod_poly_add(F + i, F + i, E + l * n * n + i, P->ctx);
            if (i % (n + 1) == 0) {
                fmpz_mod_poly_t one;
                fmpz_mod_poly_init(one, P->ctx);
                fmpz_mod_poly_set_ui(one, 1, P->ctx);
                if (!fmpz_mod_poly_equal(F + i, one, P->ctx)) ok = tm_fail(__LINE__);
                fmpz_mod_poly_clear(one, P->ctx);
            } else if (!fmpz_mod_poly_is_zero(F + i, P->ctx)) ok = tm_fail(__LINE__);
        }
        for (slong l = 0; ok && l < nl; l++) {
            fmpz_t lm;
            fmpz_init(lm);
            tm_lam_mod(lm, T->lam_i[l], T->lam_e[l], P);
            tm_pmat_mul(F, E + l * n * n, Am, n, P);
            for (slong i = 0; ok && i < n * n; i++) {
                fmpz_mod_poly_t u;
                fmpz_mod_poly_init(u, P->ctx);
                fmpz_mod_poly_scalar_mul_fmpz(u, E + l * n * n + i, lm, P->ctx);
                if (!fmpz_mod_poly_equal(u, F + i, P->ctx)) ok = tm_fail(__LINE__);
                fmpz_mod_poly_clear(u, P->ctx);
            }
            for (slong i = 0; i < n * n; i++)
                fmpz_mod_poly_mulmod(Pl + l * n * n + i, E + l * n * n + i, rdinv, P->r, P->ctx);
            fmpz_clear(lm);
        }
        tm_pmat_free(F, n * n, P);
    }
    TMPROF("projectors");
    /* ---- H^1(X'): the residue condition on E_red, its kernel ------------ */
    fmpz_mat_t Kb;
    fmpz_mat_init(Kb, m, NU);
    slong* piv = flint_calloc((size_t)(m > 0 ? m : 1), sizeof(slong));
    if (ok) {
        fmpz_mat_t Cond;
        fmpz_mat_init(Cond, NU, n * dr);
        fmpz_mod_poly_t xi, u;
        fmpz_mod_poly_init(xi, P->ctx); fmpz_mod_poly_init(u, P->ctx);
        for (slong j = 0; j < n; j++)
            for (slong i = 0; i <= dr - 1; i++) {
                if (i == dr - 1 && j != 0) continue;
                slong row = (i == dr - 1) ? n * (dr - 1) : j * (dr - 1) + i;
                fmpz_mod_poly_zero(xi, P->ctx);
                fmpz_mod_poly_set_coeff_ui(xi, i, 1, P->ctx);
                for (slong k = 0; k < n; k++) {
                    fmpz_mod_poly_mulmod(u, xi, E + j * n + k, P->r, P->ctx);    /* E_0[j][k], lam_0 = 0 */
                    for (slong t = 0; t < dr; t++) {
                        fmpz_mod_poly_get_coeff_fmpz(tmp, u, t, P->ctx);
                        fmpz_set(fmpz_mat_entry(Cond, row, k * dr + t), tmp);
                    }
                }
            }
        if (!tm_kernel(Kb, piv, Cond, m, P, 2)) ok = tm_fail(__LINE__);
        fmpz_mod_poly_clear(xi, P->ctx); fmpz_mod_poly_clear(u, P->ctx);
        fmpz_mat_clear(Cond);
    }

    TMPROF("kernel");
    /* ---- the Frobenius lift ------------------------------------------ */
    /* 1/r(x^p) = Sum_(k<K) (-p s)^k r^(-p(k+1)), as R (value R / r^Lc) */
    fmpz_mod_poly_t Rinv;
    fmpz_mod_poly_init(Rinv, P->ctx);
    if (ok) {
        fmpz_poly_t rxp, rp, s;
        fmpz_poly_init(rxp); fmpz_poly_init(rp); fmpz_poly_init(s);
        for (slong i = 0; i <= dr; i++) fmpz_poly_set_coeff_fmpz(rxp, i * (slong)p, T->r->coeffs + i);
        fmpz_poly_pow(rp, T->r, p);
        fmpz_poly_sub(s, rxp, rp);
        fmpz_poly_scalar_divexact_ui(s, s, p);
        fmpz_poly_neg(s, s);
        fmpz_mod_poly_t us, v, U, Sm, t;
        fmpz_mod_poly_init(us, P->ctx); fmpz_mod_poly_init(v, P->ctx); fmpz_mod_poly_init(U, P->ctx);
        fmpz_mod_poly_init(Sm, P->ctx); fmpz_mod_poly_init(t, P->ctx);
        tm_z2p(us, s, P);
        fmpz_set_ui(tmp, p);
        fmpz_mod_poly_scalar_mul_fmpz(us, us, tmp, P->ctx);     /* u = -p s */
        fmpz_mod_poly_pow(v, P->r, p, P->ctx);                   /* v = r^p */
        fmpz_mod_poly_set_ui(U, 1, P->ctx);
        slong KK = K < W ? K : W;
        /* S_K = Sum_(k<K) u^k v^(K-1-k): S <- v S + u^k */
        for (slong k = 0; k < KK; k++) {
            fmpz_mod_poly_mul(Sm, Sm, v, P->ctx);
            fmpz_mod_poly_add(Sm, Sm, U, P->ctx);
            fmpz_mod_poly_mul(U, U, us, P->ctx);
        }
        /* value S / r^(p K): times r^(Lc - p K) */
        if (Lc < (slong)p * KK) ok = tm_fail(__LINE__);
        else {
            fmpz_mod_poly_pow(t, P->r, (ulong)(Lc - (slong)p * KK), P->ctx);
            fmpz_mod_poly_mul(Rinv, Sm, t, P->ctx);
        }
        fmpz_mod_poly_clear(us, P->ctx); fmpz_mod_poly_clear(v, P->ctx); fmpz_mod_poly_clear(U, P->ctx);
        fmpz_mod_poly_clear(Sm, P->ctx); fmpz_mod_poly_clear(t, P->ctx);
        fmpz_poly_clear(rxp); fmpz_poly_clear(rp); fmpz_poly_clear(s);
    }
    /* Y, Y^p, Z_0 = g^p, Newton */
    fmpz_mod_poly_struct* Ys = tm_rnew(P);
    fmpz_mod_poly_struct* Zs = tm_rnew(P);
    fmpz_mod_poly_struct* acc = tm_rnew(P);
    fmpz_mod_poly_struct* tr = tm_rnew(P);
    fmpz_mod_poly_struct* qp = tm_pmat_new(n + 1, P);          /* q_i(x^p) */
    fmpz_mod_poly_t ux, uy;
    fmpz_mod_poly_init(ux, P->ctx); fmpz_mod_poly_init(uy, P->ctx);
    for (slong i = 0; ok && i <= n; i++) {
        tm_z2p(qp + i, T->Q->c + i, P);
        tm_frob_x(qp + i, qp + i, P);
    }
    /* Newton runs at the depth its precision needs: p (q + kg + 3) at
     * precision q, raised as q doubles, up to Nn (the precision the
     * reductions need, not W) */
    slong Nn = Pp + lam_f + lam_i + 4;
    if (Nn > W) Nn = W;
    slong Lcur = (slong)p * (kgmax + 3);
    if (Lcur > Lc) Lcur = Lc;
    if (ok) {
        tm_set_depth(P, Lcur);
        /* Y = Sum_m Winv[1][m] b_m (depth 0) */
        fmpz_mod_poly_struct* Y1 = tm_rnew(P);
        for (slong mm = 0; ok && mm < n; mm++) {
            if (!tm_q2p(ux, T->Winv + 1 * n + mm, P)) { ok = tm_fail(__LINE__); break; }
            fmpz_mod_poly_mul(Y1 + mm, ux, P->rL, P->ctx);
        }
        /* Ys = Y^p, square and multiply */
        fmpz_mod_poly_set_ui(ux, 1, P->ctx);
        tm_rscalar(Ys, ux, P);
        for (slong bit = FLINT_BIT_COUNT(p) - 1; ok && bit >= 0; bit--) {
            tm_rmul(Ys, Ys, Ys, P);
            if ((p >> bit) & 1) tm_rmul(Ys, Ys, Y1, P);
        }
        /* g = 1/Q_Y in b: gnum (r^kg/gden) / r^kg */
        fmpz_mod_poly_struct* G1 = tm_rnew(P);
        for (slong mm = 0; ok && mm < n; mm++) {
            if (!tm_q2p(ux, T->gnum + mm, P)) { ok = tm_fail(__LINE__); break; }
            if (fmpz_fdiv_ui(T->gden[mm].coeffs + fmpz_poly_degree(T->gden + mm), p) == 0) { ok = tm_fail(__LINE__); break; }
            tm_z2p(uy, rkg + mm, P);
            fmpz_mod_poly_mul(ux, ux, uy, P->ctx);
            fmpz_mod_poly_pow(uy, P->r, (ulong)(Lcur - kg[mm]), P->ctx);
            fmpz_mod_poly_mul(G1 + mm, ux, uy, P->ctx);
        }
        fmpz_mod_poly_set_ui(ux, 1, P->ctx);
        tm_rscalar(Zs, ux, P);
        for (slong bit = FLINT_BIT_COUNT(p) - 1; ok && bit >= 0; bit--) {
            tm_rmul(Zs, Zs, Zs, P);
            if ((p >> bit) & 1) tm_rmul(Zs, Zs, G1, P);
        }
        tm_rfree(G1, P);
        tm_rfree(Y1, P);
    }
    for (slong prec = 1; ok && prec < Nn; prec *= 2) {
        if (tc_deadline_passed()) { ok = tm_fail(__LINE__); break; }
        slong q = 2 * prec < Nn ? 2 * prec : Nn;
        slong Lq = (slong)p * (q + kgmax + 3);
        if (Lq > Lc) Lq = Lc;
        if (Lq > Lcur) {
            tm_rdepth(Ys, Lcur, Lq, P);
            tm_rdepth(Zs, Lcur, Lq, P);
            tm_set_depth(P, Lq);
            Lcur = Lq;
        }
        /* acc = Q(x^p, Ys) */
        tm_rscalar(acc, qp + n, P);
        for (slong i = n - 1; i >= 0; i--) {
            tm_rmul(acc, acc, Ys, P);
            fmpz_mod_poly_mul(ux, qp + i, P->rL, P->ctx);
            fmpz_mod_poly_add(acc + 0, acc + 0, ux, P->ctx);
        }
        tm_rmul(acc, acc, Zs, P);
        for (slong i = 0; i < n; i++) fmpz_mod_poly_sub(Ys + i, Ys + i, acc + i, P->ctx);
        if (q >= Nn) break;          /* Z is not needed further */
        /* acc = Q_Y(x^p, Ys) */
        fmpz_mod_poly_scalar_mul_ui(ux, qp + n, (ulong)n, P->ctx);
        tm_rscalar(acc, ux, P);
        for (slong i = n - 1; i >= 1; i--) {
            tm_rmul(acc, acc, Ys, P);
            fmpz_mod_poly_scalar_mul_ui(ux, qp + i, (ulong)i, P->ctx);
            fmpz_mod_poly_mul(ux, ux, P->rL, P->ctx);
            fmpz_mod_poly_add(acc + 0, acc + 0, ux, P->ctx);
        }
        /* Z = Z (2 - acc Z) */
        tm_rmul(acc, acc, Zs, P);
        for (slong i = 0; i < n; i++) fmpz_mod_poly_neg(acc + i, acc + i, P->ctx);
        fmpz_mod_poly_set_ui(ux, 2, P->ctx);
        fmpz_mod_poly_mul(ux, ux, P->rL, P->ctx);
        fmpz_mod_poly_add(acc + 0, acc + 0, ux, P->ctx);
        tm_rmul(Zs, Zs, acc, P);
    }
    if (ok && Lcur < Lc) {
        tm_rdepth(Ys, Lcur, Lc, P);
        tm_set_depth(P, Lc);
        Lcur = Lc;
    }
    TMPROF("newton");
    /* the residual Q(x^p, Ys): digits of depth <= Lc - p (kmax + kgmax + 2) vanish mod p^Pp */
    if (ok) {
        tm_rscalar(acc, qp + n, P);
        for (slong i = n - 1; i >= 0; i--) {
            tm_rmul(acc, acc, Ys, P);
            fmpz_mod_poly_mul(ux, qp + i, P->rL, P->ctx);
            fmpz_mod_poly_add(acc + 0, acc + 0, ux, P->ctx);
        }
        slong keep = Lc - (slong)p * (kgmax + 2);
        if (keep < 0) keep = 0;
        fmpz_t pp;
        fmpz_init(pp);
        fmpz_set_ui(pp, p);
        fmpz_pow_ui(pp, pp, (ulong)Pp);
        fmpz_mod_poly_t rk, q, rem;
        fmpz_mod_poly_init(rk, P->ctx); fmpz_mod_poly_init(q, P->ctx); fmpz_mod_poly_init(rem, P->ctx);
        fmpz_mod_poly_pow(rk, P->r, (ulong)(Lc - keep), P->ctx);
        for (slong i = 0; ok && i < n; i++) {
            fmpz_mod_poly_divrem(q, rem, acc + i, rk, P->ctx);
            for (slong t = 0; ok && t < fmpz_mod_poly_length(q, P->ctx); t++) {
                fmpz_mod_poly_get_coeff_fmpz(tmp, q, t, P->ctx);
                if (!fmpz_divisible(tmp, pp)) { prec_fail = 1; ok = tm_fail(__LINE__); }
            }
        }
        fmpz_mod_poly_clear(rk, P->ctx); fmpz_mod_poly_clear(q, P->ctx); fmpz_mod_poly_clear(rem, P->ctx);
        fmpz_clear(pp);
    }
    /* sigma(b_j) = (r^kd/del)(x^p) Rinv^kd Sum_l A_jl(x^p) Ys^l, and
     * Phi_j = p x^(p-1) r Rinv sigma(b_j) */
    fmpz_mod_poly_struct* Phi = tm_pmat_new(n * n, P);
    if (ok) {
        fmpz_mod_poly_struct* Ypow = tm_pmat_new(n * n, P);
        fmpz_mod_poly_set_ui(ux, 1, P->ctx);
        tm_rscalar(Ypow, ux, P);
        if (n > 1) tm_rset(Ypow + n, Ys, P);
        for (slong l = 2; l < n; l++) tm_rmul(Ypow + l * n, Ypow + (l - 1) * n, Ys, P);
        fmpz_t pchk;
        fmpz_init(pchk);
        fmpz_set_ui(pchk, p);
        fmpz_pow_ui(pchk, pchk, (ulong)Pp);
        fmpz_mod_poly_t pre;
        fmpz_mod_poly_init(pre, P->ctx);
        fmpz_mod_poly_set_coeff_ui(pre, (slong)p - 1, p, P->ctx);
        fmpz_mod_poly_mul(pre, pre, P->r, P->ctx);                  /* p x^(p-1) r */
        for (slong j = 0; ok && j < n; j++) {
            if (tc_deadline_passed()) { ok = tm_fail(__LINE__); break; }
            fmpz_mod_poly_struct* sb = tm_rnew(P);
            for (slong l = 0; ok && l < n; l++) {
                if (fmpq_poly_is_zero(T->A + j * n + l)) continue;
                if (!tm_q2p(ux, T->A + j * n + l, P)) { ok = tm_fail(__LINE__); break; }
                tm_frob_x(ux, ux, P);
                for (slong k = 0; k < n; k++) {
                    fmpz_mod_poly_mul(uy, ux, Ypow + l * n + k, P->ctx);
                    fmpz_mod_poly_add(sb + k, sb + k, uy, P->ctx);
                }
            }
            /* divided by del_j(x^p), exactly: the true sigma(b_j) has the
             * depth of the integral basis, so the polynomial division of the
             * representative leaves a p-adically small remainder (checked)
             * -- where multiplying by 1/del_j(x^p) = (r^kd/del_j)(x^p)
             * r(x^p)^(-kd) would cost p kd more levels of depth */
            if (ok && fmpz_fdiv_ui(T->del[j].coeffs + fmpz_poly_degree(T->del + j), p) == 0) ok = tm_fail(__LINE__);
            if (ok && fmpz_poly_degree(T->del + j) > 0) {
                tm_z2p(ux, T->del + j, P);
                tm_frob_x(ux, ux, P);
                fmpz_mod_poly_t qq, rm;
                fmpz_mod_poly_init(qq, P->ctx); fmpz_mod_poly_init(rm, P->ctx);
                for (slong k = 0; ok && k < n; k++) {
                    fmpz_mod_poly_divrem(qq, rm, sb + k, ux, P->ctx);
                    for (slong t = 0; ok && t < fmpz_mod_poly_length(rm, P->ctx); t++) {
                        fmpz_mod_poly_get_coeff_fmpz(tmp, rm, t, P->ctx);
                        if (!fmpz_divisible(tmp, pchk)) { prec_fail = 1; ok = tm_fail(__LINE__); }
                    }
                    fmpz_mod_poly_swap(sb + k, qq, P->ctx);
                }
                fmpz_mod_poly_clear(qq, P->ctx); fmpz_mod_poly_clear(rm, P->ctx);
            }
            for (slong k = 0; ok && k < n; k++) {
                tm_emul(sb + k, sb + k, Rinv, P);
                fmpz_mod_poly_mul(Phi + j * n + k, sb + k, pre, P->ctx);
            }
            tm_rfree(sb, P);
        }
        fmpz_mod_poly_clear(pre, P->ctx);
        fmpz_clear(pchk);
        tm_pmat_free(Ypow, n * n, P);
    }
    tm_rfree(Ys, P); tm_rfree(Zs, P); tm_rfree(acc, P); tm_rfree(tr, P);
    tm_pmat_free(qp, n + 1, P);
    fmpz_mod_poly_clear(Rinv, P->ctx);

    TMPROF("sigma-b");
    /* ---- the reduction maps ------------------------------------------ */
    slong degM = 0;
    for (slong i = 0; i < n * n; i++) {
        slong dgi = fmpz_mod_poly_degree(Mp + i, P->ctx);
        if (dgi > degM) degM = dgi;
    }
    slong dz = dr > degM ? dr : degM;      /* the state: n coordinates of degree < dz */
    slong Sd = n * dz, Vd = n * dr;
    fmpz_mat_t Quo, QR, QMD;
    fmpz_mat_init(Quo, Sd, Sd);
    fmpz_mat_init(QR, Vd, Sd); fmpz_mat_init(QMD, Vd, Sd);
    fmpz_mat_struct* Plm = flint_malloc(sizeof(fmpz_mat_struct) * (size_t)(nl > 0 ? nl : 1));
    for (slong l = 0; l < nl; l++) fmpz_mat_init(Plm + l, Sd, Vd);
    if (ok) {
        fmpz* xp = _fmpz_vec_init(dz * dr);
        tm_xpow_mod_r(xp, dz, P);
        fmpz_mod_poly_t xi, u, q, rem;
        fmpz_mod_poly_init(xi, P->ctx); fmpz_mod_poly_init(u, P->ctx);
        fmpz_mod_poly_init(q, P->ctx); fmpz_mod_poly_init(rem, P->ctx);
        for (slong j = 0; j < n; j++)
            for (slong i = 0; i < dz; i++) {
                slong row = j * dz + i;
                /* Plam: (x^i mod r) P_lam[j][.] mod r */
                fmpz_mod_poly_zero(xi, P->ctx);
                for (slong t = 0; t < dr; t++) fmpz_mod_poly_set_coeff_fmpz(xi, t, xp + i * dr + t, P->ctx);
                for (slong l = 0; l < nl; l++)
                    for (slong k = 0; k < n; k++) {
                        fmpz_mod_poly_mulmod(u, xi, Pl + l * n * n + j * n + k, P->r, P->ctx);
                        for (slong t = 0; t < dr; t++)
                            fmpz_mod_poly_get_coeff_fmpz(fmpz_mat_entry(Plm + l, row, k * dr + t), u, t, P->ctx);
                    }
                /* Quo: quo(x^i, r) in coordinate j */
                fmpz_mod_poly_zero(xi, P->ctx);
                fmpz_mod_poly_set_coeff_ui(xi, i, 1, P->ctx);
                fmpz_mod_poly_divrem(q, rem, xi, P->r, P->ctx);
                for (slong t = 0; t < fmpz_mod_poly_length(q, P->ctx) && t < dz; t++)
                    fmpz_mod_poly_get_coeff_fmpz(fmpz_mat_entry(Quo, row, j * dz + t), q, t, P->ctx);
            }
        for (slong j = 0; j < n; j++)
            for (slong i = 0; i < dr; i++) {
                slong row = j * dr + i;
                fmpz_mod_poly_zero(xi, P->ctx);
                fmpz_mod_poly_set_coeff_ui(xi, i, 1, P->ctx);
                /* QR: quo(x^i r', r) in coordinate j */
                fmpz_mod_poly_mul(u, xi, rd, P->ctx);
                fmpz_mod_poly_divrem(q, rem, u, P->r, P->ctx);
                for (slong t = 0; t < fmpz_mod_poly_length(q, P->ctx); t++)
                    fmpz_mod_poly_get_coeff_fmpz(fmpz_mat_entry(QR, row, j * dz + t), q, t, P->ctx);
                /* QMD: quo(x^i M_jk, r) in coordinate k, + (x^i)' in j */
                for (slong k = 0; k < n; k++) {
                    fmpz_mod_poly_mul(u, xi, Mp + j * n + k, P->ctx);
                    fmpz_mod_poly_divrem(q, rem, u, P->r, P->ctx);
                    for (slong t = 0; t < fmpz_mod_poly_length(q, P->ctx); t++) {
                        if (t >= dz) { ok = tm_fail(__LINE__); break; }
                        fmpz_mod_poly_get_coeff_fmpz(fmpz_mat_entry(QMD, row, k * dz + t), q, t, P->ctx);
                    }
                }
                if (i >= 1) {
                    fmpz_add_ui(fmpz_mat_entry(QMD, row, j * dz + i - 1), fmpz_mat_entry(QMD, row, j * dz + i - 1), (ulong)i);
                }
            }
        fmpz_mod_poly_clear(xi, P->ctx); fmpz_mod_poly_clear(u, P->ctx);
        fmpz_mod_poly_clear(q, P->ctx); fmpz_mod_poly_clear(rem, P->ctx);
        _fmpz_vec_clear(xp, dz * dr);
    }

    fmpz_mat_t Mst;
    fmpz_mat_init(Mst, Sd, Sd);
    fmpz_mat_struct* Alm = flint_malloc(sizeof(fmpz_mat_struct) * (size_t)(nl > 0 ? nl : 1));
    fmpz_mat_struct* Blm = flint_malloc(sizeof(fmpz_mat_struct) * (size_t)(nl > 0 ? nl : 1));
    for (slong l = 0; l < nl; l++) {
        fmpz_mat_init(Alm + l, Sd, Sd);
        fmpz_mat_init(Blm + l, Sd, Sd);
        if (!ok) continue;
        fmpz_mat_mul(Alm + l, Plm + l, QR);
        fmpz_mat_scalar_smod(Alm + l, Alm + l, P->pw);
        fmpz_mat_mul(Blm + l, Plm + l, QMD);
        fmpz_mat_scalar_smod(Blm + l, Blm + l, P->pw);
    }
    TMPROF("maps");
    /* ---- Frobenius of the basis forms: the digits ----------------------- */
    fmpz_mat_t Z, Zn;
    fmpz_mat_init(Z, m, Sd); fmpz_mat_init(Zn, m, Sd);
    fmpz** dig = flint_calloc((size_t)(m > 0 ? m : 1), sizeof(fmpz*));       /* dig[i][l n dr + k dr + t] */
    fmpz_mod_poly_struct* Tpol = tm_pmat_new(m * n, P);                       /* the polynomial parts */
    slong* sc = flint_calloc((size_t)(m > 0 ? m : 1), sizeof(slong));
    if (ok) {
        /* the forms are combinations of the monomials x^t e_j: expand each
         * Phi_jk once into r-adic digits (covering x^((dr-1)p) Phi_jk), get
         * the digits of x^(tp) Phi_jk by the carry shift (tm_shift_digits),
         * and accumulate them with the coefficients of the kernel basis.
         * Levels l < Lc are the poles of order Lc + 1 - l >= 2; the levels
         * l >= Lc are the polynomial part, recombined by Horner */
        slong maxlen = 0;
        for (slong i = 0; i < n * n; i++) {
            slong li = fmpz_mod_poly_length(Phi + i, P->ctx);
            if (li > maxlen) maxlen = li;
        }
        slong Ltot = (maxlen + (slong)p * dr + dr - 1) / dr + 2;
        if (Ltot < Lc + 1) Ltot = Lc + 1;
        slong Lhi = Ltot - Lc;
        slong ebits = 0;
        while (((slong)1 << ebits) < Ltot) ebits++;
        fmpz_mod_poly_struct* rpow = tm_pmat_new(ebits + 1, P);
        fmpz_mod_poly_struct* rinv = tm_pmat_new(ebits + 1, P);
        fmpz_mod_poly_set(rpow + 0, P->r, P->ctx);
        for (slong e2 = 1; e2 <= ebits; e2++) fmpz_mod_poly_mul(rpow + e2, rpow + e2 - 1, rpow + e2 - 1, P->ctx);
        {
            fmpz_mod_poly_t rev;
            fmpz_mod_poly_init(rev, P->ctx);
            for (slong e2 = 0; e2 <= ebits; e2++) {
                slong len = fmpz_mod_poly_length(rpow + e2, P->ctx);
                fmpz_mod_poly_reverse(rev, rpow + e2, len, P->ctx);
                fmpz_mod_poly_inv_series(rinv + e2, rev, len, P->ctx);
            }
            fmpz_mod_poly_clear(rev, P->ctx);
        }
        fmpz** hig = flint_calloc((size_t)(m > 0 ? m : 1), sizeof(fmpz*));
        for (slong i = 0; i < m; i++) {
            dig[i] = _fmpz_vec_init(Lc * n * dr);
            hig[i] = _fmpz_vec_init(Lhi * n * dr);
        }
        fmpz_mod_poly_struct* cur = tm_pmat_new(Ltot, P);
        for (slong j = 0; ok && j < n; j++)
            for (slong k = 0; ok && k < n; k++) {
                if (tc_deadline_passed()) { ok = tm_fail(__LINE__); break; }
                for (slong l = 0; l < Ltot; l++) fmpz_mod_poly_zero(cur + l, P->ctx);
                if (fmpz_mod_poly_length(Phi + j * n + k, P->ctx) > Ltot * dr) { ok = tm_fail(__LINE__); break; }
                tm_radic(cur, 0, Ltot, Phi + j * n + k, rpow, rinv, ebits, P);
                for (slong t = 0; ok && t <= dr - 1; t++) {
                    if (t == dr - 1 && j != 0) continue;
                    if (t > 0 && !tm_shift_digits(cur, Ltot, P)) { ok = tm_fail(__LINE__); break; }
                    slong col = (t == dr - 1) ? n * (dr - 1) : j * (dr - 1) + t;
                    for (slong i = 0; i < m; i++) {
                        const fmpz* cc = fmpz_mat_entry(Kb, i, col);
                        if (fmpz_is_zero(cc)) continue;
                        for (slong l = 0; l < Ltot; l++) {
                            const fmpz_mod_poly_struct* d = cur + l;
                            fmpz* tg = (l < Lc ? dig[i] + l * n * dr : hig[i] + (l - Lc) * n * dr) + k * dr;
                            for (slong q2 = 0; q2 < d->length; q2++)
                                if (!fmpz_is_zero(d->coeffs + q2)) fmpz_addmul(tg + q2, cc, d->coeffs + q2);
                        }
                    }
                }
            }
        tm_pmat_free(cur, Ltot, P);
        fmpz_mod_poly_t acc2, dd;
        fmpz_mod_poly_init(acc2, P->ctx); fmpz_mod_poly_init(dd, P->ctx);
        for (slong i = 0; ok && i < m; i++) {
            _fmpz_vec_scalar_mod_fmpz(dig[i], dig[i], Lc * n * dr, P->pw);
            _fmpz_vec_scalar_mod_fmpz(hig[i], hig[i], Lhi * n * dr, P->pw);
            for (slong k = 0; k < n; k++) {
                fmpz_mod_poly_zero(acc2, P->ctx);
                for (slong l = Lhi - 1; l >= 0; l--) {
                    fmpz_mod_poly_mul(acc2, acc2, P->r, P->ctx);
                    fmpz_mod_poly_zero(dd, P->ctx);
                    for (slong q2 = 0; q2 < dr; q2++) fmpz_mod_poly_set_coeff_fmpz(dd, q2, hig[i] + l * n * dr + k * dr + q2, P->ctx);
                    fmpz_mod_poly_add(acc2, acc2, dd, P->ctx);
                }
                fmpz_mod_poly_swap(Tpol + i * n + k, acc2, P->ctx);
            }
        }
        fmpz_mod_poly_clear(acc2, P->ctx); fmpz_mod_poly_clear(dd, P->ctx);
        for (slong i = 0; i < m; i++) _fmpz_vec_clear(hig[i], Lhi * n * dr);
        flint_free(hig);
        tm_pmat_free(rpow, ebits + 1, P);
        tm_pmat_free(rinv, ebits + 1, P);
    }
    tm_pmat_free(Phi, n * n, P);

    TMPROF("digits");
    /* ---- finite reduction: pole order Lc + 1 (digit 0) down to 1 ---------- */
    int over = 0;
    if (ok) {
        for (slong i = 0; i < m; i++)
            for (slong k = 0; k < n; k++)
                for (slong t = 0; t < dr; t++)
                    fmpz_set(fmpz_mat_entry(Z, i, k * dz + t), dig[i] + 0 * n * dr + k * dr + t);
        fmpz* cl = _fmpz_vec_init(nl);
        for (slong s = Lc + 1; ok && s >= 2; s--) {
            if (tc_deadline_passed()) { ok = tm_fail(__LINE__); break; }
            slong k = s - 1, a = 0;
            slong* al = flint_calloc((size_t)(nl > 0 ? nl : 1), sizeof(slong));
            for (slong l = 0; l < nl; l++) {
                al[l] = tm_val(T->lam_i[l] - T->lam_e[l] * k, p);
                if (al[l] > a) a = al[l];
            }
            /* c_lam = e p^(a - a_lam) / u_lam, (i - e k) = p^a_lam u_lam; the
             * step is Z -> Z (Sum_lam c_lam (k A_lam - B_lam) + p^a Quo),
             * A_lam = Plam QR, B_lam = Plam QMD precomputed */
            fmpz_set_ui(pa, p);
            fmpz_pow_ui(pa, pa, (ulong)a);
            fmpz_mat_scalar_mul_fmpz(Mst, Quo, pa);
            for (slong l = 0; l < nl; l++) {
                slong num = T->lam_i[l] - T->lam_e[l] * k;
                for (slong q2 = 0; q2 < al[l]; q2++) num /= (slong)p;
                fmpz_set_si(tmp, num);
                fmpz_invmod(tmp, tmp, P->pw);
                fmpz_mul_si(tmp, tmp, T->lam_e[l]);
                fmpz_set_ui(pa, p);
                fmpz_pow_ui(pa, pa, (ulong)(a - al[l]));
                fmpz_mul(cl + l, tmp, pa);
                fmpz_mod(cl + l, cl + l, P->pw);
                fmpz_mul_si(tmp, cl + l, k);
                fmpz_mod(tmp, tmp, P->pw);
                fmpz_mat_scalar_addmul_fmpz(Mst, Alm + l, tmp);
                fmpz_mat_scalar_submul_fmpz(Mst, Blm + l, cl + l);
            }
            flint_free(al);
            fmpz_mat_scalar_smod(Mst, Mst, P->pw);
            fmpz_mat_mul(Zn, Z, Mst);
            fmpz_mat_scalar_smod(Zn, Zn, P->pw);
            for (slong i = 0; i < m; i++) {
                sc[i] += a;
                if (s - 1 >= 2) {
                    slong l = Lc + 2 - s;
                    fmpz_set_ui(pa, p);
                    fmpz_pow_ui(pa, pa, (ulong)sc[i]);
                    for (slong kk = 0; kk < n; kk++)
                        for (slong t = 0; t < dr; t++) {
                            fmpz* d = dig[i] + l * n * dr + kk * dr + t;
                            if (fmpz_is_zero(d)) continue;
                            fmpz_addmul(fmpz_mat_entry(Zn, i, kk * dz + t), d, pa);
                            fmpz_smod(fmpz_mat_entry(Zn, i, kk * dz + t), fmpz_mat_entry(Zn, i, kk * dz + t), P->pw);
                        }
                }
                if (sc[i] > 0) {
                    /* the content: the row of Zn and the scale */
                    sc[i] -= tm_content(fmpz_mat_entry(Zn, i, 0), Sd, p, sc[i]);
                    if (sc[i] > sbud) { over = 1; ok = tm_fail(__LINE__); break; }
                }
            }
            fmpz_mat_swap(Z, Zn);
        }
        _fmpz_vec_clear(cl, nl);
    }
    for (slong i = 0; i < m; i++) if (dig[i]) _fmpz_vec_clear(dig[i], Lc * n * dr);
    flint_free(dig);

    TMPROF("finite");
    /* ---- infinite reduction per form, the coordinates ------------------ */
    fmpz_mat_t G;
    fmpz_mat_init(G, m, m);
    if (ok) {
        fmpz_t lcr, coef;
        fmpz_init(lcr); fmpz_init(coef);
        fmpz_mod_poly_get_coeff_fmpz(lcr, P->r, dr, P->ctx);
        fmpz** Mz = flint_malloc(sizeof(fmpz*) * (size_t)(n * n));
        slong* Ml = flint_malloc(sizeof(slong) * (size_t)(n * n));
        for (slong i = 0; i < n * n; i++) {
            Ml[i] = fmpz_mod_poly_length(Mp + i, P->ctx);
            Mz[i] = _fmpz_vec_init(Ml[i] > 0 ? Ml[i] : 1);
            for (slong t = 0; t < Ml[i]; t++) fmpz_mod_poly_get_coeff_fmpz(Mz[i] + t, Mp + i, t, P->ctx);
        }
        fmpz* rz = _fmpz_vec_init(dr + 1);
        for (slong t = 0; t <= dr; t++) fmpz_mod_poly_get_coeff_fmpz(rz + t, P->r, t, P->ctx);
        fmpz_t pchk;
        fmpz_init(pchk);
        for (slong i = 0; ok && i < m; i++) {
            if (tc_deadline_passed()) { ok = tm_fail(__LINE__); break; }
            /* T = Z row + p^sc Tpol */
            slong len = dz;
            for (slong k = 0; k < n; k++) {
                slong lk = fmpz_mod_poly_length(Tpol + i * n + k, P->ctx);
                if (lk > len) len = lk;
            }
            len += degM + 2;
            fmpz** Tv = flint_malloc(sizeof(fmpz*) * (size_t)n);
            fmpz_set_ui(pa, p);
            fmpz_pow_ui(pa, pa, (ulong)sc[i]);
            for (slong k = 0; k < n; k++) {
                Tv[k] = _fmpz_vec_init(len);
                for (slong t = 0; t < dz; t++) fmpz_set(Tv[k] + t, fmpz_mat_entry(Z, i, k * dz + t));
                slong lk = fmpz_mod_poly_length(Tpol + i * n + k, P->ctx);
                for (slong t = 0; t < lk; t++) {
                    fmpz_mod_poly_get_coeff_fmpz(tmp, Tpol + i * n + k, t, P->ctx);
                    fmpz_addmul(Tv[k] + t, tmp, pa);
                    fmpz_mod(Tv[k] + t, Tv[k] + t, P->pw);
                }
            }
            slong s = sc[i];
            slong dmax = 0;
            for (slong k = 0; k < n; k++) if (len - 1 + T->rho[k] > dmax) dmax = len - 1 + T->rho[k];
            for (slong dl = dmax; ok && dl >= dr - 1; dl--) {
                for (slong j = 0; ok && j < n; j++) {
                    slong e = dl - T->rho[j];
                    if (e < dr - 1 || e >= len) continue;
                    if (e == dr - 1 && T->rho[j] == 0) continue;     /* the slot of e_0 */
                    fmpz_mod(Tv[j] + e, Tv[j] + e, P->pw);
                    if (fmpz_is_zero(Tv[j] + e)) continue;
                    slong mu = dl - dr + 1, mexp = e - dr + 1;
                    slong a = tm_val(mu, p);
                    slong uu = mu;
                    for (slong q2 = 0; q2 < a; q2++) uu /= (slong)p;
                    fmpz_set_si(tmp2, uu);
                    fmpz_mul(tmp2, tmp2, lcr);
                    fmpz_invmod(tmp2, tmp2, P->pw);
                    fmpz_mul(coef, tmp2, Tv[j] + e);
                    fmpz_mod(coef, coef, P->pw);
                    if (a > 0) {
                        fmpz_set_ui(pa, p);
                        fmpz_pow_ui(pa, pa, (ulong)a);
                        for (slong k = 0; k < n; k++)
                            for (slong t = 0; t < len; t++) {
                                if (fmpz_is_zero(Tv[k] + t)) continue;
                                fmpz_mul(Tv[k] + t, Tv[k] + t, pa);
                                fmpz_mod(Tv[k] + t, Tv[k] + t, P->pw);
                            }
                        s += a;
                    }
                    /* T -= coef [ mexp x^(mexp-1) r e_j + x^mexp M_j ] */
                    if (mexp >= 1) {
                        fmpz_mul_si(tmp, coef, mexp);
                        for (slong t = 0; t <= dr; t++) {
                            if (fmpz_is_zero(rz + t)) continue;
                            fmpz_submul(Tv[j] + mexp - 1 + t, tmp, rz + t);
                            fmpz_mod(Tv[j] + mexp - 1 + t, Tv[j] + mexp - 1 + t, P->pw);
                        }
                    }
                    for (slong k = 0; k < n; k++)
                        for (slong t = 0; t < Ml[j * n + k]; t++) {
                            if (fmpz_is_zero(Mz[j * n + k] + t)) continue;
                            if (mexp + t >= len) { ok = tm_fail(__LINE__); break; }
                            fmpz_submul(Tv[k] + mexp + t, coef, Mz[j * n + k] + t);
                            fmpz_mod(Tv[k] + mexp + t, Tv[k] + mexp + t, P->pw);
                        }
                    if (ok && !fmpz_is_zero(Tv[j] + e)) ok = tm_fail(__LINE__);
                    if (ok && a > 0 && s > 0) {
                        slong cc = s;
                        for (slong k = 0; k < n && cc > 0; k++) {
                            fmpz* v = Tv[k];
                            for (slong t = 0; t < len && cc > 0; t++) {
                                if (fmpz_is_zero(v + t)) continue;
                                slong vv = tm_valz(v + t, p, cc);
                                if (vv < cc) cc = vv;
                            }
                        }
                        if (cc > 0) {
                            fmpz_set_ui(pa, p);
                            fmpz_pow_ui(pa, pa, (ulong)cc);
                            for (slong k = 0; k < n; k++)
                                for (slong t = 0; t < len; t++)
                                    if (!fmpz_is_zero(Tv[k] + t)) fmpz_divexact(Tv[k] + t, Tv[k] + t, pa);
                            s -= cc;
                        }
                        if (s > sbud) { over = 1; ok = tm_fail(__LINE__); }
                    }
                }
            }
            /* E_red coordinates; every other coefficient is 0; the image lies
             * in H^1(X') (the residual against the basis vanishes) */
            fmpz* wv = _fmpz_vec_init(NU);
            for (slong k = 0; ok && k < n; k++)
                for (slong t = 0; t < len; t++) {
                    fmpz_mod(Tv[k] + t, Tv[k] + t, P->pw);
                    if (t <= dr - 2) fmpz_set(wv + k * (dr - 1) + t, Tv[k] + t);
                    else if (t == dr - 1 && k == 0) fmpz_set(wv + n * (dr - 1), Tv[k] + t);
                    else if (!fmpz_is_zero(Tv[k] + t)) { ok = tm_fail(__LINE__); break; }
                }
            if (ok) {
                fmpz_set_ui(pchk, p);
                fmpz_pow_ui(pchk, pchk, (ulong)(s + Nt));
                for (slong q2 = 0; q2 < m; q2++) fmpz_set(fmpz_mat_entry(G, q2, i), wv + piv[q2]);
                for (slong col = 0; ok && col < NU; col++) {
                    fmpz_set(tmp, wv + col);
                    for (slong q2 = 0; q2 < m; q2++) fmpz_submul(tmp, fmpz_mat_entry(G, q2, i), fmpz_mat_entry(Kb, q2, col));
                    fmpz_mod(tmp, tmp, P->pw);
                    if (!fmpz_divisible(tmp, pchk)) { prec_fail = 1; ok = tm_fail(__LINE__); }
                }
            }
            sc[i] = s;
            _fmpz_vec_clear(wv, NU);
            for (slong k = 0; k < n; k++) _fmpz_vec_clear(Tv[k], len);
            flint_free(Tv);
        }
        fmpz_clear(pchk);
        _fmpz_vec_clear(rz, dr + 1);
        for (slong i = 0; i < n * n; i++) _fmpz_vec_clear(Mz[i], Ml[i] > 0 ? Ml[i] : 1);
        flint_free(Mz); flint_free(Ml);
        fmpz_clear(lcr); fmpz_clear(coef);
    }

    TMPROF("infinite");
    /* ---- the characteristic polynomial and the checks ------------------ */
    if (ok) {
        fmpz* Einf = _fmpz_vec_init(n);
        if (!tm_einf(Einf, c->f, T->a, p)) ok = tm_fail(__LINE__);
        if (ok) { ok = tm_finish(G, sc, m, g, Nt, Einf, n - 1, c->f, p, P, L); if (!ok) prec_fail = 1; }
        _fmpz_vec_clear(Einf, n);
    }

    fmpz_mat_clear(G);
    tm_pmat_free(Tpol, m * n, P);
    flint_free(sc);
    fmpz_mat_clear(Z); fmpz_mat_clear(Zn);
    for (slong l = 0; l < nl; l++) { fmpz_mat_clear(Plm + l); fmpz_mat_clear(Alm + l); fmpz_mat_clear(Blm + l); }
    flint_free(Plm); flint_free(Alm); flint_free(Blm);
    fmpz_mat_clear(Mst);
    fmpz_mat_clear(Quo); fmpz_mat_clear(QR); fmpz_mat_clear(QMD);
    fmpz_mod_poly_clear(ux, P->ctx); fmpz_mod_poly_clear(uy, P->ctx);
    flint_free(piv);
    fmpz_mat_clear(Kb);
    tm_pmat_free(Mp, n * n, P); tm_pmat_free(Am, n * n, P);
    tm_pmat_free(E, nl * n * n, P); tm_pmat_free(Pl, nl * n * n, P);
    fmpz_mod_poly_clear(rd, P->ctx); fmpz_mod_poly_clear(rdinv, P->ctx);
    fmpz_clear(tmp); fmpz_clear(tmp2); fmpz_clear(pa);
    tm_pmat_free(P->cst, n * n * n, P);
    fmpz_mod_poly_clear(P->r, P->ctx); fmpz_mod_poly_clear(P->rL, P->ctx); fmpz_mod_poly_clear(P->rLinv, P->ctx);
    fmpz_mod_ctx_clear(P->ctx);
    fmpz_clear(P->pw);
    for (slong j = 0; j < n; j++) { fmpz_poly_clear(rkd + j); fmpz_poly_clear(rkg + j); }
    flint_free(rkd); flint_free(rkg);
    flint_free(kd); flint_free(kg);
    if (!ok && (over || prec_fail)) return -1;
    return ok;
}

/* the hypotheses of the data at p that do not need the p-adic run */
static int tm_good_at(const TmData* T, const AcCurve* c, ulong p) {
    slong n = T->n, dr = fmpz_poly_degree(T->r);
    if (!T->ok) return tm_fail(__LINE__);
    if ((ulong)n >= p) return tm_fail(__LINE__);
    /* r: same degree, squarefree mod p */
    if (fmpz_fdiv_ui(T->r->coeffs + dr, p) == 0) return tm_fail(__LINE__);
    {
        nmod_poly_t rp, d, g;
        nmod_poly_init(rp, p); nmod_poly_init(d, p); nmod_poly_init(g, p);
        fmpz_poly_get_nmod_poly(rp, T->r);
        nmod_poly_derivative(d, rp);
        nmod_poly_gcd(g, rp, d);
        int sq = nmod_poly_degree(g) == 0;
        nmod_poly_clear(rp); nmod_poly_clear(d); nmod_poly_clear(g);
        if (!sq) return tm_fail(__LINE__);
    }
    /* the leading matrix at infinity is a unit mod p */
    {
        fmpq* row = _fmpq_vec_init(n);
        nmod_mat_t Lm;
        nmod_mat_init(Lm, n, n, p);
        int good = 1;
        for (slong d = 0; d < n && good; d++) {
            tm_row_inf(row, T, d);
            for (slong k = 0; k < n; k++) {
                if (fmpz_fdiv_ui(fmpq_denref(row + k), p) == 0) { good = 0; break; }
                ulong num = fmpz_fdiv_ui(fmpq_numref(row + k), p);
                ulong den = fmpz_fdiv_ui(fmpq_denref(row + k), p);
                nmod_mat_entry(Lm, d, k) = n_mulmod2_preinv(num, n_invmod(den, p), p, n_preinvert_limb(p));
            }
        }
        if (good && nmod_mat_rank(Lm) != n) good = 0;
        nmod_mat_clear(Lm);
        _fmpq_vec_clear(row, n);
        if (!good) return tm_fail(__LINE__);
    }
    /* the integral basis reduces to the integral basis mod p */
    if (tm_index_mod_p(T, c, p) != T->sumdeg_vh) return tm_fail(__LINE__);
    return 1;
}

/* c's L-polynomial mod p by Tuitman's algorithm: a vector of 2g + 1 fmpz
 * (owned: _fmpz_vec_clear(L, 2g + 1)) and *g_out, or NULL */
fmpz* ac_tuitman_lpoly(AcCurve* c, ulong p, slong* g_out) {
    slong n = c->f->len - 1;
    if (n < 2 || p < 3 || !n_is_prime(p) || (ulong)n >= p) return NULL;
    /* the shift a: |a| < p with f(a, y) squarefree of degree n mod p; a
     * record already built first */
    slong cand[8];
    slong nc = 0;
    /* the pinned shift first: c["TuitmanBadPrimes"] proves that its record
     * meets every hypothesis at each p > n outside its bad set, so it must be
     * tried whatever other records were cached since */
    for (TmData* T = c->ext[1]; T; T = T->next)
        if (T->pinned && T->ok && tm_einf(NULL, c->f, T->a, p)) { cand[nc++] = T->a; break; }
    for (TmData* T = c->ext[1]; T && nc < 4; T = T->next) {
        int seen = 0;
        for (slong i = 0; i < nc; i++) if (cand[i] == T->a) seen = 1;
        if (!seen && T->ok && tm_einf(NULL, c->f, T->a, p)) cand[nc++] = T->a;
    }
    for (slong k = 0; nc < 6 && k < (slong)p; k++) {
        slong a = (k % 2 == 0) ? k / 2 : -(k + 1) / 2;
        int seen = 0;
        for (slong i = 0; i < nc; i++) if (cand[i] == a) seen = 1;
        if (!seen && tm_einf(NULL, c->f, a, p)) cand[nc++] = a;
    }
    fmpz* out = NULL;
    int built = 0;
    for (slong i = 0; i < nc && !out && built < 2; i++) {
        if (tc_deadline_passed()) break;
        int had = 0;
        for (TmData* T = c->ext[1]; T; T = T->next) if (T->a == cand[i]) had = 1;
        if (!had) built++;
        TmData* T = tm_data_get(c, cand[i]);
        if (!T->ok || !tm_good_at(T, c, p)) continue;
        slong g = T->genus;
        fmpz* L = _fmpz_vec_init(2 * g + 1);
        /* lean precision first; a failed check or an exceeded scale budget
         * repeats the run with the generous margins */
        int r = 0;
        for (int level = 0; level <= 1; level++) {
            if (level > 0 && tc_deadline_passed()) break;
            r = tm_run(T, c, p, level, level == 0 ? 0 : 8, L);
            if (r != -1) break;
        }
        if (r == 1) { out = L; *g_out = g; }
        else _fmpz_vec_clear(L, 2 * g + 1);
    }
    return out;
}

/* ================================================================== */
/*  The bad primes of one record (c["TuitmanBadPrimes"])               */
/* ================================================================== */
/*
 * For the record T of the shift a, a list of nonzero integers q_1..q_k such
 * that every prime p > n dividing none of them satisfies every hypothesis
 * tm_good_at and tm_run test at p (docs/notes/TRAGER_PLAN.md, "The good-prime
 * bound", Theorem T):
 *   - lc_y f(a) and disc_y f(a, y): f(a, y) of degree n and squarefree mod p
 *     (tm_einf; the fibre over X = a, the points at infinity of the model);
 *   - lc(r) and disc(r): r of the same degree and squarefree mod p (the removed
 *     points stay distinct), so r' is invertible mod r and the factors r_t of r
 *     stay coprime (the idempotents);
 *   - the denominators of A, cst, M, Winv, gnum and the leading coefficients
 *     of del and gden (every tm_q2p and leading-coefficient test);
 *   - the denominators and the determinant of the leading matrix at infinity
 *     (a unit mod p);
 *   - lc(disc_Y Q): with r's roots distinct mod p and p > n the cover x has
 *     good reduction (Beckmann), hence the same genus mod p; by Riemann-Hurwitz
 *     (tame, infinity unramified) deg disc(O_p) = 2g - 2 + 2n = deg disc(O), and
 *     deg disc_Y(Q mod p) = deg disc_Y(Q), so the index degrees agree
 *     (tm_index_mod_p == sumdeg_vh);
 *   - the eigenvalue differences i_l e_j - i_j e_l over one factor of r.
 * The remaining checks of tm_run (Newton, the divisions, the residues, the
 * functional equation, Weil, N_1) hold whenever the computation is right: a
 * failure at such a prime is a bug of the kernel, and the caller reports it
 * as one.  The record is pinned, so ac_tuitman_lpoly tries it first.
 */
static void tm_bad_push(fmpz** v, slong* len, slong* cap, const fmpz_t q) {
    if (fmpz_is_zero(q) || fmpz_is_pm1(q)) return;
    if (*len == *cap) {
        *cap = *cap ? 2 * *cap : 16;
        *v = flint_realloc(*v, sizeof(fmpz) * (size_t)*cap);
    }
    fmpz_init(*v + *len);
    fmpz_abs(*v + *len, q);
    (*len)++;
}

/* the p-independent conditions of tm_run on the record (they fail at every
 * prime, so such a record is useless): del_m, gden_m | r^64, genus >= 1, and
 * dim H^1(U) >= dim H^1(X') */
static int tm_record_usable(const TmData* T) {
    slong n = T->n, dr = fmpz_poly_degree(T->r);
    if (!T->ok || T->genus < 1) return 0;
    if (n * (dr - 1) + 1 < 2 * T->genus + n - 1) return 0;
    int ok = 1;
    fmpz_poly_t pw, q;
    fmpz_poly_init(pw); fmpz_poly_init(q);
    for (slong j = 0; ok && j < n; j++)
        for (int pass = 0; pass < 2 && ok; pass++) {
            const fmpz_poly_struct* den = pass == 0 ? T->del + j : T->gden + j;
            fmpz_poly_one(pw);
            int found = 0;
            for (slong k = 0; k <= 64 && !found; k++) {
                if (fmpz_poly_divides(q, pw, den)) found = 1;
                else fmpz_poly_mul(pw, pw, T->r);
            }
            if (!found) ok = 0;
        }
    fmpz_poly_clear(pw); fmpz_poly_clear(q);
    return ok;
}

/* the bad-prime list of the record T (NULL when a quantity that must be
 * nonzero vanishes over Q: the record is then not used) */
static fmpz* tm_bad_list(const TmData* T, const AcCurve* c, slong* out_len) {
    slong n = T->n, len = 0, cap = 0;
    fmpz* v = NULL;
    int ok = 1;
    fmpz_t q, L;
    fmpz_init(q); fmpz_init_set_ui(L, 1);
    /* f(a, y): degree n, squarefree */
    {
        fmpz_t fa;
        fmpz_init_set_si(fa, T->a);
        fmpz_poly_t fy;
        fmpz_poly_init(fy);
        for (slong i = 0; i <= n; i++) {
            fmpz_poly_evaluate_fmpz(q, c->f->c + i, fa);
            fmpz_poly_set_coeff_fmpz(fy, i, q);
        }
        if (fmpz_poly_degree(fy) != n) ok = 0;
        else {
            tm_bad_push(&v, &len, &cap, fy->coeffs + n);
            fmpz_poly_discriminant(q, fy);
            if (fmpz_is_zero(q)) ok = 0;
            else tm_bad_push(&v, &len, &cap, q);
        }
        fmpz_poly_clear(fy);
        fmpz_clear(fa);
    }
    /* r */
    if (ok) {
        slong dr = fmpz_poly_degree(T->r);
        tm_bad_push(&v, &len, &cap, T->r->coeffs + dr);
        fmpz_poly_discriminant(q, T->r);
        if (fmpz_is_zero(q)) ok = 0;
        else tm_bad_push(&v, &len, &cap, q);
    }
    /* the denominators of the exact data, and the leading coefficients of
     * the row denominators (one lcm, one product) */
    if (ok) {
        for (slong i = 0; i < n * n; i++) {
            fmpz_lcm(L, L, fmpq_poly_denref(T->A + i));
            fmpz_lcm(L, L, fmpq_poly_denref(T->M + i));
            fmpz_lcm(L, L, fmpq_poly_denref(T->Winv + i));
        }
        for (slong i = 0; i < n * n * n; i++) fmpz_lcm(L, L, fmpq_poly_denref(T->cst + i));
        for (slong i = 0; i < n; i++) {
            fmpz_lcm(L, L, fmpq_poly_denref(T->gnum + i));
            tm_bad_push(&v, &len, &cap, T->del[i].coeffs + fmpz_poly_degree(T->del + i));
            tm_bad_push(&v, &len, &cap, T->gden[i].coeffs + fmpz_poly_degree(T->gden + i));
        }
    }
    /* the leading matrix at infinity: p-integral and invertible mod p */
    if (ok) {
        fmpq* row = _fmpq_vec_init(n);
        fmpq_mat_t Lm;
        fmpq_mat_init(Lm, n, n);
        for (slong d = 0; d < n; d++) {
            tm_row_inf(row, T, d);
            for (slong k = 0; k < n; k++) {
                fmpz_lcm(L, L, fmpq_denref(row + k));
                fmpq_set(fmpq_mat_entry(Lm, d, k), row + k);
            }
        }
        fmpq_t det;
        fmpq_init(det);
        fmpq_mat_det(det, Lm);
        if (fmpq_is_zero(det)) ok = 0;
        else {
            tm_bad_push(&v, &len, &cap, fmpq_numref(det));
            tm_bad_push(&v, &len, &cap, fmpq_denref(det));
        }
        fmpq_clear(det);
        fmpq_mat_clear(Lm);
        _fmpq_vec_clear(row, n);
    }
    tm_bad_push(&v, &len, &cap, L);
    /* lc(disc_Y Q): the index degree mod p (Riemann-Hurwitz, above) */
    if (ok) {
        fmpz_poly_t d;
        fmpz_poly_init(d);
        if (!ac_bpoly_disc_y(d, T->Q) || fmpz_poly_is_zero(d)) ok = 0;
        else tm_bad_push(&v, &len, &cap, d->coeffs + fmpz_poly_degree(d));
        fmpz_poly_clear(d);
    }
    /* the eigenvalue differences over one factor of r */
    for (slong f = 0; ok && f < T->nfac; f++)
        for (slong i = 0; i < T->nlam; i++)
            for (slong j = i + 1; j < T->nlam; j++) {
                if (!T->lmask[f * T->nlam + i] || !T->lmask[f * T->nlam + j]) continue;
                fmpz_set_si(q, T->lam_i[i] * T->lam_e[j] - T->lam_i[j] * T->lam_e[i]);
                if (fmpz_is_zero(q)) ok = 0;
                else tm_bad_push(&v, &len, &cap, q);
            }
    fmpz_clear(q); fmpz_clear(L);
    if (!ok) {
        for (slong i = 0; i < len; i++) fmpz_clear(v + i);
        flint_free(v);
        return NULL;
    }
    *out_len = len;
    if (!v) v = flint_malloc(sizeof(fmpz));
    return v;
}

static Expr* tm_fmpz_expr(const fmpz_t z) {
    if (fmpz_fits_si(z)) return expr_new_integer((int64_t)fmpz_get_si(z));
    mpz_t m;
    mpz_init(m);
    fmpz_get_mpz(m, z);
    Expr* e = expr_new_bigint_from_mpz(m);
    mpz_clear(m);
    return e;
}

/* c["TuitmanBadPrimes"]: {a, {q_1, ..., q_k}} for the first shift a (0, -1,
 * 1, -2, ...) whose record is usable, pinned for ac_tuitman_lpoly; every
 * prime p > n dividing no q_i meets Tuitman's hypotheses on that record.
 * Unevaluated when no usable record is found among the first shifts. */
static Expr* prop_tm_bad_primes(AcCurve* c, Expr* const* r, size_t nr) {
    (void)r; (void)nr;
    slong n = c->f->len - 1;
    if (n < 2) return NULL;
    int builds = 0;
    for (slong k = 0; k < 64 && builds < 6; k++) {
        if (tc_deadline_passed()) return NULL;
        slong a = (k % 2 == 0) ? k / 2 : -(k + 1) / 2;
        /* f(a, y) of degree n and squarefree over Q before any build */
        {
            fmpz_t fa, q;
            fmpz_init_set_si(fa, a); fmpz_init(q);
            fmpz_poly_t fy;
            fmpz_poly_init(fy);
            for (slong i = 0; i <= n; i++) {
                fmpz_poly_evaluate_fmpz(q, c->f->c + i, fa);
                fmpz_poly_set_coeff_fmpz(fy, i, q);
            }
            int sq = fmpz_poly_degree(fy) == n;
            if (sq) { fmpz_poly_discriminant(q, fy); sq = !fmpz_is_zero(q); }
            fmpz_poly_clear(fy);
            fmpz_clear(fa); fmpz_clear(q);
            if (!sq) continue;
        }
        int had = 0;
        for (TmData* T = c->ext[1]; T; T = T->next) if (T->a == a) had = 1;
        if (!had) builds++;
        TmData* T = tm_data_get(c, a);
        if (!tm_record_usable(T)) continue;
        slong len = 0;
        fmpz* v = tm_bad_list(T, c, &len);
        if (!v) continue;
        for (TmData* U = c->ext[1]; U; U = U->next) U->pinned = 0;
        T->pinned = 1;
        Expr** items = mth_xmalloc(sizeof(Expr*) * (size_t)(len > 0 ? len : 1));
        for (slong i = 0; i < len; i++) items[i] = tm_fmpz_expr(v + i);
        Expr* qs = ac_list(items, (size_t)len);
        free(items);
        for (slong i = 0; i < len; i++) fmpz_clear(v + i);
        flint_free(v);
        return ac_fn(SYM_List, 2, expr_new_integer((int64_t)a), qs);
    }
    return NULL;
}

/* ================================================================== */
/*  A record supplied as images (c["TuitmanLPolynomialData"])          */
/* ================================================================== */
/*
 * Tuitman's algorithm over a number field K at a degree-1 prime P above p
 * (docs/notes/TRAGER_PLAN.md, Theorem T').  The exact half of this file builds
 * its record over Q; a curve whose equation carries algebraic constants has
 * no model over Q to which Theorem T applies (every integer lift of a special
 * member of a family has a larger genus).  The record over K is built by the
 * general engine (src/internal/trager/TuitmanK.m): the same model (X = a +
 * 1/x, a monic Y), an integral basis normal at infinity, the connection, r,
 * the eigenvalues over the factors of r, the exponents and quotients r^k/den.
 * Every K-element is then mapped to Z/p^N by theta -> its Hensel root at P,
 * and the images, integers, are supplied here.  The p-adic half (tm_good_at,
 * tm_run) reads its record only through maps to Z/p^W and mod p, so it runs
 * unchanged on them as long as W <= N (tm_run returns -2 with tm_need_W
 * otherwise, and the caller supplies more digits).  The curve c is an integer
 * lift of the reduction mod P: tm_einf, tm_index_mod_p and the place-count
 * checks read only its reduction, which is the curve mod P.
 *
 * data = {a, n, genus, sumdeg_vh, Q, A, del, Winv, rho, r, cst, M, gnum,
 *         gden, lam_i, lam_e, rfac, lmask, kd, kg, rkd, rkg, kinf}
 * with every polynomial a list of integer coefficients (low degree first):
 * Q the n + 1 coefficients of Y^i, A and Winv n x n row-major, cst n^3, M
 * n x n, del, gnum, gden, rkd, rkg n each, rfac one list per factor of r,
 * lmask nfac x nlam row-major (0/1).
 */
static int tm_expr_ilist(const Expr* e, slong len, slong* out) {
    if (!ac_is_head(e, SYM_List) || (len >= 0 && (slong)e->data.function.arg_count != len)) return 0;
    for (size_t i = 0; i < e->data.function.arg_count; i++) {
        const Expr* a = e->data.function.args[i];
        if (a->type != EXPR_INTEGER) return 0;
        out[i] = (slong)a->data.integer;
    }
    return 1;
}

static int tm_expr_zpoly(fmpz_poly_t out, const Expr* e) {
    if (!ac_is_head(e, SYM_List)) return 0;
    fmpz_poly_zero(out);
    fmpq_t q;
    fmpq_init(q);
    int ok = 1;
    for (size_t i = 0; ok && i < e->data.function.arg_count; i++) {
        if (!ac_expr_to_fmpq(e->data.function.args[i], q) || !fmpz_is_one(fmpq_denref(q))) ok = 0;
        else fmpz_poly_set_coeff_fmpz(out, (slong)i, fmpq_numref(q));
    }
    fmpq_clear(q);
    return ok;
}

static int tm_expr_qpoly(fmpq_poly_t out, const Expr* e) {
    fmpz_poly_t z;
    fmpz_poly_init(z);
    int ok = tm_expr_zpoly(z, e);
    if (ok) fmpq_poly_set_fmpz_poly(out, z);
    fmpz_poly_clear(z);
    return ok;
}

/* a list of len polynomials into the vector v (fmpz or fmpq) */
static int tm_expr_zvec(fmpz_poly_struct* v, slong len, const Expr* e) {
    if (!ac_is_head(e, SYM_List) || (slong)e->data.function.arg_count != len) return 0;
    for (slong i = 0; i < len; i++) if (!tm_expr_zpoly(v + i, e->data.function.args[i])) return 0;
    return 1;
}
static int tm_expr_qvec(fmpq_poly_struct* v, slong len, const Expr* e) {
    if (!ac_is_head(e, SYM_List) || (slong)e->data.function.arg_count != len) return 0;
    for (slong i = 0; i < len; i++) if (!tm_expr_qpoly(v + i, e->data.function.args[i])) return 0;
    return 1;
}

/* the TmData of a supplied record, or NULL when the data are malformed */
static TmData* tm_data_from_expr(const Expr* D, slong N) {
    if (!ac_is_head(D, SYM_List) || D->data.function.arg_count != 23) return NULL;
    Expr* const* a = D->data.function.args;
    for (int i = 0; i < 4; i++) if (a[i]->type != EXPR_INTEGER) return NULL;
    slong n = (slong)a[1]->data.integer;
    if (n < 2 || n > 64) return NULL;
    if (a[22]->type != EXPR_INTEGER || a[22]->data.integer < 0 || a[22]->data.integer > 4096) return NULL;
    TmData* T = flint_calloc(1, sizeof(TmData));
    T->a = (slong)a[0]->data.integer;
    T->n = n;
    T->genus = (slong)a[2]->data.integer;
    T->sumdeg_vh = (slong)a[3]->data.integer;
    T->Nvalid = N;
    ac_bpoly_init(T->Q);
    /* Y = C y with C = x^kinf: the local basis at infinity is Y^k / x^(k kinf) */
    fmpz_poly_init(T->C);
    fmpz_poly_set_coeff_ui(T->C, (slong)a[22]->data.integer, 1);
    fmpz_poly_init(T->r);
    T->A = tm_qvec(n * n);
    T->del = flint_malloc(sizeof(fmpz_poly_struct) * (size_t)n);
    for (slong i = 0; i < n; i++) fmpz_poly_init(T->del + i);
    T->Winv = tm_qvec(n * n);
    T->cst = tm_qvec(n * n * n);
    T->M = tm_qvec(n * n);
    T->gnum = tm_qvec(n);
    T->gden = flint_malloc(sizeof(fmpz_poly_struct) * (size_t)n);
    for (slong i = 0; i < n; i++) fmpz_poly_init(T->gden + i);
    T->rho = flint_calloc((size_t)n, sizeof(slong));
    T->kd_given = flint_calloc((size_t)n, sizeof(slong));
    T->kg_given = flint_calloc((size_t)n, sizeof(slong));
    T->rkd_given = flint_malloc(sizeof(fmpz_poly_struct) * (size_t)n);
    T->rkg_given = flint_malloc(sizeof(fmpz_poly_struct) * (size_t)n);
    for (slong i = 0; i < n; i++) { fmpz_poly_init(T->rkd_given + i); fmpz_poly_init(T->rkg_given + i); }
    int ok = 1;
    /* Q: the coefficients of Y^0 .. Y^n */
    if (!ac_is_head(a[4], SYM_List) || (slong)a[4]->data.function.arg_count != n + 1) ok = 0;
    if (ok) {
        ac_bpoly_fit_length(T->Q, n + 1);
        T->Q->len = n + 1;
        for (slong i = 0; ok && i <= n; i++) ok = tm_expr_zpoly(T->Q->c + i, a[4]->data.function.args[i]);
        if (ok) ac_bpoly_normalise(T->Q);
        if (ok && T->Q->len != n + 1) ok = 0;
    }
    ok = ok && tm_expr_qvec(T->A, n * n, a[5]) && tm_expr_zvec(T->del, n, a[6]) &&
         tm_expr_qvec(T->Winv, n * n, a[7]) && tm_expr_ilist(a[8], n, T->rho) &&
         tm_expr_zpoly(T->r, a[9]) && tm_expr_qvec(T->cst, n * n * n, a[10]) &&
         tm_expr_qvec(T->M, n * n, a[11]) && tm_expr_qvec(T->gnum, n, a[12]) &&
         tm_expr_zvec(T->gden, n, a[13]);
    /* the eigenvalues and the factors of r */
    if (ok && ac_is_head(a[14], SYM_List) && ac_is_head(a[15], SYM_List) &&
        a[14]->data.function.arg_count == a[15]->data.function.arg_count && ac_is_head(a[16], SYM_List)) {
        T->nlam = (slong)a[14]->data.function.arg_count;
        T->nfac = (slong)a[16]->data.function.arg_count;
        T->lam_i = flint_calloc((size_t)(T->nlam > 0 ? T->nlam : 1), sizeof(slong));
        T->lam_e = flint_calloc((size_t)(T->nlam > 0 ? T->nlam : 1), sizeof(slong));
        ok = tm_expr_ilist(a[14], T->nlam, T->lam_i) && tm_expr_ilist(a[15], T->nlam, T->lam_e);
        T->rfac = flint_malloc(sizeof(fmpz_poly_struct) * (size_t)(T->nfac > 0 ? T->nfac : 1));
        for (slong i = 0; i < T->nfac; i++) fmpz_poly_init(T->rfac + i);
        if (ok) ok = tm_expr_zvec(T->rfac, T->nfac, a[16]);
        T->lmask = flint_calloc((size_t)(T->nfac * T->nlam > 0 ? T->nfac * T->nlam : 1), 1);
        if (ok) {
            slong* lm = flint_calloc((size_t)(T->nfac * T->nlam > 0 ? T->nfac * T->nlam : 1), sizeof(slong));
            ok = tm_expr_ilist(a[17], T->nfac * T->nlam, lm);
            for (slong i = 0; ok && i < T->nfac * T->nlam; i++) T->lmask[i] = lm[i] != 0;
            flint_free(lm);
        }
        for (slong i = 0; ok && i < T->nlam; i++) if (T->lam_e[i] < 1 || T->lam_i[i] < 0 || T->lam_i[i] >= T->lam_e[i]) ok = 0;
    } else ok = 0;
    ok = ok && tm_expr_ilist(a[18], n, T->kd_given) && tm_expr_ilist(a[19], n, T->kg_given) &&
         tm_expr_zvec(T->rkd_given, n, a[20]) && tm_expr_zvec(T->rkg_given, n, a[21]);
    /* nonzero denominators and exponents in range (R5-C02, C03: a zero del
     * read a coefficient of degree -1; kd, kg unbounded ran away) */
    for (slong j = 0; ok && j < n; j++) {
        if (fmpz_poly_is_zero(T->del + j) || fmpz_poly_is_zero(T->gden + j)) ok = 0;
        else if (T->kd_given[j] < 0 || T->kd_given[j] > 64 || T->kg_given[j] < 0 || T->kg_given[j] > 64) ok = 0;
    }
    for (slong i = 0; ok && i < T->nfac; i++) if (fmpz_poly_degree(T->rfac + i) < 1) ok = 0;
    /* the weights: Sum rho = g + n - 1 */
    if (ok) {
        slong s = 0;
        for (slong d = 0; d < n; d++) s += T->rho[d];
        if (T->genus < 1 || s - n + 1 != T->genus || fmpz_poly_degree(T->r) < 1) ok = 0;
    }
    if (!ok) { tm_data_free(T); return NULL; }
    T->ok = 1;
    return T;
}

/* c["TuitmanLPolynomialData", data, p, N]: the L-polynomial of the curve mod
 * p from a supplied record whose images are valid modulo p^N (above); c is
 * an integer lift of the reduction.  {a_0, ..., a_2g}; {"Precision", W} when
 * the run needs the images modulo p^W, W > N; unevaluated when the data are
 * malformed or a hypothesis or check fails at p (c["TuitmanLastFail"] names
 * the step). */
static Expr* prop_tm_data(AcCurve* c, Expr* const* r, size_t nr) {
    if (nr != 3 || r[1]->type != EXPR_INTEGER || r[2]->type != EXPR_INTEGER) return NULL;
    int64_t pp = r[1]->data.integer, NN = r[2]->data.integer;
    if (pp < 3 || pp >= ((int64_t)1 << 31) || !n_is_prime((ulong)pp) || NN < 1 || NN > 100000) return NULL;
    ulong p = (ulong)pp;
    TmData* T = tm_data_from_expr(r[0], (slong)NN);
    if (!T) { tm_fail(__LINE__); return NULL; }
    if (c->f->len - 1 != T->n || (ulong)T->n >= p) { tm_data_free(T); tm_fail(__LINE__); return NULL; }
    Expr* out = NULL;
    if (tm_good_at(T, c, p)) {
        slong g = T->genus;
        fmpz* L = _fmpz_vec_init(2 * g + 1);
        int rr = 0;
        for (int level = 0; level <= 1; level++) {
            if (level > 0 && tc_deadline_passed()) break;
            rr = tm_run(T, c, p, level, level == 0 ? 0 : 8, L);
            if (rr != -1) break;
        }
        if (rr == 1) {
            Expr** items = mth_xmalloc(sizeof(Expr*) * (size_t)(2 * g + 1));
            for (slong i = 0; i <= 2 * g; i++) items[i] = tm_fmpz_expr(L + i);
            out = ac_list(items, (size_t)(2 * g + 1));
            free(items);
        } else if (rr == -2) {
            out = ac_fn(SYM_List, 2, expr_new_string("Precision"), expr_new_integer((int64_t)tm_need_W));
        }
        _fmpz_vec_clear(L, 2 * g + 1);
    }
    tm_data_free(T);
    return out;
}

/* the line of the last failed step (a debugging aid for the test suite) */
int ac_tuitman_last_fail(void) { return tm_last_fail; }

/* c["TuitmanLastFail"]: that line, as an integer (0: none) */
static Expr* prop_tm_last_fail(AcCurve* c, Expr* const* r, size_t n) {
    (void)c; (void)r; (void)n;
    return expr_new_integer((int64_t)tm_last_fail);
}

void ac_tuitman_register(void) {
    ac_register_property("TuitmanLastFail", NULL, prop_tm_last_fail, 0, 0, NULL);
    ac_register_property("TuitmanBadPrimes", NULL, prop_tm_bad_primes, 0, 0, NULL);
    ac_register_property("TuitmanLPolynomialData", NULL, prop_tm_data, 3, 3, NULL);
}

#else

int ac_tuitman_last_fail(void) { return 0; }
void ac_tuitman_register(void) {}

#endif /* USE_FLINT */
