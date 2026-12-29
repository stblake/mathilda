/*
 * gb_flint.c -- Buchberger's algorithm on FLINT arithmetic.
 *
 * The engine behind GroebnerBasis, Eliminate, Solve's and NSolve's
 * polynomial systems, and the GF(p) Modulus path.  gb_buchberger,
 * gb_groebner_walk (groebner.c, groebnerwalk.c) and gfp_buchberger (gbmod.c)
 * try it first and keep their own engines for what it declines, so every
 * caller of those gets it without a change of its own.
 *
 * Polynomials are fmpz_mpoly (over Q, kept primitive with a positive leading
 * coefficient: no rational coefficient growth) or nmod_mpoly (over GF(p),
 * kept monic) in a FLINT context of the order -- ORD_LEX, ORD_DEGLEX,
 * ORD_DEGREVLEX, variable 0 most significant, which are exactly the
 * GBPoly orders Lexicographic, DegreeLexicographic (the weight matrix the
 * named order builds) and DegreeReverseLexicographic.  Elimination block
 * orders and other weight matrices decline.
 *
 * The algorithm:
 *  - the inputs are reduced against the basis as they are added;
 *  - pairs are chosen by the SUGAR strategy (smallest sugar degree, then the
 *    smallest lcm in the order), which is what keeps Lex on katsura from the
 *    intermediate degree blow-up that the normal strategy suffers;
 *  - the pair set is maintained with the Gebauer-Moeller criteria (the chain
 *    criterion on the new pairs, the product criterion, and criterion B on
 *    the old ones), and a basis element whose leading monomial the new one
 *    divides leaves the reducer set;
 *  - every S-polynomial is brought to full normal form by the reducer set,
 *    the shortest applicable reducer first: over Z fraction-free with the
 *    content divided out as the coefficients grow (gf_reduce_z), over GF(p)
 *    in one heap division (nmod_mpoly_divrem_ideal); then made primitive
 *    (monic);
 *  - the final reducer set is minimal, so one pass of tail reduction makes
 *    it the reduced basis; it is returned primitive over Z (monic over
 *    GF(p)), sorted ascending by leading monomial -- the form gb_buchberger
 *    and gfp_buchberger return.
 *
 * TimeConstrained: the deadline is polled once per pair with the
 * non-jumping tc_deadline_passed; on expiry the FLINT state is freed and only
 * then tc_note_deadline() records the timeout and the route returns -- no
 * later (slower) route is tried, and nothing jumps out of a caller still
 * holding its state -- so an aborted run leaks nothing.
 *
 * MATHILDA_GB_FLINT=off makes every entry decline (A/B against the classical
 * engines).
 */
#include "gb_flint.h"
#include "eval.h"           /* eval_builtin_depth: the unproven request's scope */

/* ------------------------------------------------------------------ */
/*  Method -> {..., "Certify" -> False}: the request and its scope     */
/* ------------------------------------------------------------------ */

/* eval_builtin_depth() + 1 of the user call that asked for the unproven
 * lift, 0 when none did (or the request was withdrawn after failed input
 * checks).  Set and restored only by gb_flint_unproven_enter / _leave; an int
 * the TimeConstrained unwind restores (groebner_init registers it). */
static int gf_unproven_at = 0;
static long gf_unproven_hits = 0;
static int gf_unproven_fail_inject = 0;

void gb_flint_unproven_enter(int on, int* saved) {
    *saved = gf_unproven_at;
    gf_unproven_at = on ? eval_builtin_depth() + 1 : 0;
}
void gb_flint_unproven_leave(int saved) { gf_unproven_at = saved; }
int* gb_flint_unproven_counter(void) { return &gf_unproven_at; }
/* In force only at the depth of the call that asked: an engine run reached
 * through a nested evaluate() (one more non-transparent builtin on the stack)
 * is somebody else's computation and is certified. */
int gb_flint_unproven_active(void) {
    return gf_unproven_at > 0 && gf_unproven_at == eval_builtin_depth() + 1;
}
long gb_flint_unproven_hits(void) { return gf_unproven_hits; }
void gb_flint_unproven_inject_failures(int n) { gf_unproven_fail_inject = n > 0 ? n : 0; }

#ifdef USE_FLINT
/* The input check of an unproven candidate failed for the last time: the rest
 * of this call is certified (leave restores the caller's state). */
static void gf_unproven_withdraw(void) { gf_unproven_at = 0; }
/* The test fault injection: consume one forced failure. */
static int gf_unproven_injected_failure(void) {
    if (gf_unproven_fail_inject <= 0) return 0;
    gf_unproven_fail_inject--;
    return 1;
}
/* Failed input checks a route tolerates before it withdraws the request. */
#define GF_UNPROVEN_MAX_FAILS 3

#include <stdlib.h>
#include <limits.h>
#include <string.h>

#include <gmp.h>
#include <flint/flint.h>
#include <flint/fmpz.h>
#include <flint/fmpz_vec.h>
#include <flint/fmpz_mpoly.h>
#include <flint/mpoly.h>
#include <flint/fmpq.h>
#include <flint/fmpq_mpoly.h>
#include <flint/nmod_vec.h>
#include <flint/nmod.h>
#include <flint/nmod_mpoly.h>
#include <flint/nmod_poly.h>
#include <flint/fmpq_poly.h>
#include <flint/fmpz_poly.h>
#include <flint/ulong_extras.h>

#include "core.h"           /* tc_deadline_passed, tc_note_deadline */
#include "gb_f4.h"
#include "gb_f5.h"           /* Method -> "F5": the per-prime engine */
#include "mp_parallel.h"     /* mp_parallel_for */
#include "mtime.h"           /* mth_cpu_seconds: the direct attempt's budget */
#include "gb_prof.h"         /* MATHILDA_GB_PROFILE: the phase switches */
#include "gb_fglm_sparse.h"   /* G3.7: sparse FGLM in shape position */

/* Phase timings of the modular routes on stderr: build with
 * -DGB_FLINT_TRACE and set GBDBG (development only). */
#ifdef GB_FLINT_TRACE
#include <stdio.h>
#define GF_TRACE(...) do { if (getenv("GBDBG")) fprintf(stderr, __VA_ARGS__); } while (0)
#define GF_CLOCK() mth_mono_seconds()
#else
#define GF_TRACE(...) do { } while (0)
#define GF_CLOCK() 0.0
#endif

/* MATHILDA_GB_PROFILE: one image of the Q routes (inclusive wall time; its
 * inner phases are charged by the engines' own switches). */
static void gf_prof_image(int64_t t0, ulong p) {
    if (!gbp_on) return;
    int64_t dt = gbp_now_ns() - t0;
    gbp_cnt[GBC_IMAGES]++;
    gbp_cnt[GBC_IMAGE_NS] += dt;
    if (dt < gbp_cnt[GBC_IMAGE_MIN_NS]) gbp_cnt[GBC_IMAGE_MIN_NS] = dt;
    gbp_cnt[GBC_PRIME_BITS] = FLINT_BIT_COUNT(p);
}

/* MATHILDA_GB_PROFILE: the lifted basis C (primitive) at acceptance, M the
 * CRT modulus it was reconstructed from.  gf_rr_poly reconstructs an element
 * with the common denominator d = its leading coefficient, so element i needs
 * 2 max(bits(c), bits(d)) + 2 < bits(M): the modulus a perfect lift (no prime
 * wasted) would stop at. */
static void gf_prof_lifted(const fmpz_mpoly_struct* C, slong nc, const fmpz_mpoly_ctx_t Z,
                           const fmpz_t M, ulong p) {
    (void)Z;
    int64_t cb = 0, terms = 0;
    for (slong i = 0; i < nc; i++) {
        terms += C[i].length;
        for (slong t = 0; t < C[i].length; t++) {
            int64_t b = (int64_t)fmpz_bits(C[i].coeffs + t);
            if (b > cb) cb = b;
        }
    }
    if (nc > gbp_cnt[GBC_LIFT_ELEMS] || terms > gbp_cnt[GBC_LIFT_TERMS]) {
        gbp_cnt[GBC_LIFT_ELEMS] = nc; gbp_cnt[GBC_LIFT_TERMS] = terms;
    }
    if (cb > gbp_cnt[GBC_COEF_BITS]) gbp_cnt[GBC_COEF_BITS] = cb;
    if (2 * cb + 3 > gbp_cnt[GBC_RR_NEED_BITS]) gbp_cnt[GBC_RR_NEED_BITS] = 2 * cb + 3;
    gbp_cnt[GBC_M_BITS] = (int64_t)fmpz_bits(M);
    gbp_cnt[GBC_PRIME_BITS] = FLINT_BIT_COUNT(p);
}

static int gf_enabled(void) {
    static int on = -1;
    if (on < 0) {
        const char* e = getenv("MATHILDA_GB_FLINT");
        on = !(e && strcmp(e, "off") == 0);
    }
    return on;
}

/* ------------------------------------------------------------------ */
/*  The monomial order                                                 */
/* ------------------------------------------------------------------ */

/* The FLINT ordering of a GBPoly order, or -1 when there is none. */
static int gf_flint_order(GBOrder order, const GBWeightMatrix* wmat, int n_vars) {
    if (order == GB_ORDER_LEX) return ORD_LEX;
    if (order == GB_ORDER_GREVLEX) return ORD_DEGREVLEX;
    if (order != GB_ORDER_MATRIX || !wmat || wmat->n_vars != n_vars) return -1;
    /* DegreeLexicographic reaches the engine as the weight matrix the named
     * order builds; recognise exactly that matrix. */
    int ds, rev, nl; GBOrder hint;
    if (!gb_classify_named_order("DegreeLexicographic", &ds, &rev, &nl, &hint)) return -1;
    int rows = 0;
    int64_t* w = gb_build_order_matrix(n_vars, ds, rev, nl, &rows);
    int same = w && rows == wmat->n_rows &&
               memcmp(w, wmat->w, (size_t)rows * (size_t)n_vars * sizeof(int64_t)) == 0;
    free(w);
    return same ? ORD_DEGLEX : -1;
}

/* Descending comparison of exponent vectors in the order: < 0 when a is the
 * larger monomial (FLINT's term order). */
static int gf_cmp(const ulong* a, const ulong* b, slong nv, int ord) {
    if (ord != ORD_LEX) {
        ulong da = 0, db = 0;
        for (slong v = 0; v < nv; v++) { da += a[v]; db += b[v]; }
        if (da != db) return da > db ? -1 : 1;
    }
    if (ord == ORD_DEGREVLEX) {
        for (slong v = nv - 1; v >= 0; v--)
            if (a[v] != b[v]) return a[v] < b[v] ? -1 : 1;
        return 0;
    }
    for (slong v = 0; v < nv; v++)
        if (a[v] != b[v]) return a[v] > b[v] ? -1 : 1;
    return 0;
}

static int gf_divides(const ulong* a, const ulong* b, slong nv) {     /* a | b */
    for (slong v = 0; v < nv; v++) if (a[v] > b[v]) return 0;
    return 1;
}

/* The variables of e, one bit each (mod 64): a divisibility filter. */
static ulong gf_mask(const ulong* e, slong nv) {
    ulong m = 0;
    for (slong v = 0; v < nv; v++) if (e[v]) m |= UWORD(1) << (v & (FLINT_BITS - 1));
    return m;
}

static int gf_coprime(const ulong* a, const ulong* b, slong nv) {
    for (slong v = 0; v < nv; v++) if (a[v] && b[v]) return 0;
    return 1;
}

static void gf_lcm(ulong* l, const ulong* a, const ulong* b, slong nv) {
    for (slong v = 0; v < nv; v++) l[v] = a[v] > b[v] ? a[v] : b[v];
}

static ulong gf_deg(const ulong* a, slong nv) {
    ulong d = 0;
    for (slong v = 0; v < nv; v++) d += a[v];
    return d;
}

/* ------------------------------------------------------------------ */
/*  The engine state                                                   */
/* ------------------------------------------------------------------ */

typedef struct {
    slong i, j;         /* basis indices, i < j */
    ulong* lcm;         /* nv exponents (owned) */
    ulong sugar;
    ulong mask;         /* the lcm's variables (gf_mask), for criterion B */
    ulong deg;          /* the lcm's total degree */
    ulong seq;          /* order of creation: the tie-break of gf_pick */
    int dead;
} GfPair;

typedef struct {
    int mod;                    /* 0: Q (fmpz_mpoly), 1: GF(p) (nmod_mpoly) */
    slong nv;
    int ord;
    fmpz_mpoly_ctx_t Z;
    nmod_mpoly_ctx_t M;
    /* basis: every element ever added (pairs refer to them by index) */
    fmpz_mpoly_struct* zb;
    nmod_mpoly_struct* mb;
    ulong* lm;                  /* nb * nv */
    ulong* lmk; slong lmkn;     /* gf_mask of lm, filled for elements 0..lmkn (gf_add) */
    char* divr;                 /* by element (0..lmkn): its lm properly divides the lm
                                 * of an element added after it while it was active */
    ulong* sugar;
    char* active;               /* still in the reducer set */
    slong nb, cap;
    /* a work budget (0: none): gf_run gives up -- `over` -- past this many
     * pairs or once a new element's coefficients exceed this many bits */
    slong budget_pairs; flint_bitcnt_t budget_bits; int over;
    double budget_seconds;      /* and a CPU-time budget (0: none) */
    int expired;                /* the deadline passed inside a reduction */
    GfPair* P;          /* a min-heap in gf_pop's order (gf_pair_less); pairs
                         * criterion B kills stay in it, marked dead, until
                         * they reach the top or outnumber the live ones */
    slong np, capp;
    slong ndead;        /* dead pairs among P[0..np) */
    ulong pseq;         /* pairs created so far */
    /* GF(p) heap-division workspace: a pointer per reducer, the quotients */
    nmod_mpoly_struct** mq; nmod_mpoly_struct** mr;
    slong nq;                   /* quotient slots initialised */
    ulong* tmp;                 /* 2 nv scratch exponents */
} Gf;

static void gf_init(Gf* G, int mod, ulong p, slong nv, int ord) {
    memset(G, 0, sizeof *G);
    G->mod = mod; G->nv = nv; G->ord = ord;
    if (mod) nmod_mpoly_ctx_init(G->M, nv, (ordering_t)ord, p);
    else     fmpz_mpoly_ctx_init(G->Z, nv, (ordering_t)ord);
    G->tmp = flint_malloc(2 * (size_t)nv * sizeof(ulong));
}

static void gf_clear(Gf* G) {
    for (slong k = 0; k < G->nb; k++) {
        if (G->mod) nmod_mpoly_clear(G->mb + k, G->M);
        else        fmpz_mpoly_clear(G->zb + k, G->Z);
    }
    for (slong k = 0; k < G->nq; k++) { nmod_mpoly_clear(G->mq[k], G->M); flint_free(G->mq[k]); }
    for (slong k = 0; k < G->np; k++) flint_free(G->P[k].lcm);
    flint_free(G->zb); flint_free(G->mb); flint_free(G->lm); flint_free(G->sugar);
    flint_free(G->lmk); flint_free(G->divr);
    flint_free(G->active); flint_free(G->P);
    flint_free(G->mq); flint_free(G->mr);
    flint_free(G->tmp);
    if (G->mod) nmod_mpoly_ctx_clear(G->M);
    else        fmpz_mpoly_ctx_clear(G->Z);
}

static int gf_is_zero(const Gf* G, const void* p) {
    return G->mod ? nmod_mpoly_is_zero((const nmod_mpoly_struct*)p, G->M)
                  : fmpz_mpoly_is_zero((const fmpz_mpoly_struct*)p, G->Z);
}

/* Room for one more basis element (and its quotient slot). */
static void gf_grow(Gf* G) {
    if (G->nb < G->cap) return;
    slong nc = G->cap ? 2 * G->cap : 16;
    if (G->mod) G->mb = flint_realloc(G->mb, (size_t)nc * sizeof(nmod_mpoly_struct));
    else        G->zb = flint_realloc(G->zb, (size_t)nc * sizeof(fmpz_mpoly_struct));
    G->lm = flint_realloc(G->lm, (size_t)(nc * G->nv) * sizeof(ulong));
    G->lmk = flint_realloc(G->lmk, (size_t)nc * sizeof(ulong));
    G->divr = flint_realloc(G->divr, (size_t)nc);
    G->sugar = flint_realloc(G->sugar, (size_t)nc * sizeof(ulong));
    G->active = flint_realloc(G->active, (size_t)nc);
    if (G->mod) {
        G->mq = flint_realloc(G->mq, (size_t)nc * sizeof(nmod_mpoly_struct*));
        G->mr = flint_realloc(G->mr, (size_t)nc * sizeof(nmod_mpoly_struct*));
    }
    G->cap = nc;
}

/* Make p primitive with a positive leading coefficient (Q), or monic. */
static void gf_normalise(Gf* G, void* p) {
    if (G->mod) {
        nmod_mpoly_struct* q = p;
        if (!nmod_mpoly_is_zero(q, G->M)) nmod_mpoly_make_monic(q, q, G->M);
        return;
    }
    fmpz_mpoly_struct* q = p;
    if (q->length == 0) return;
    fmpz_t c; fmpz_init(c);
    _fmpz_vec_content(c, q->coeffs, q->length);
    if (fmpz_sgn(q->coeffs + 0) < 0) fmpz_neg(c, c);
    if (!fmpz_is_one(c)) fmpz_mpoly_scalar_divexact_fmpz(q, q, c, G->Z);
    fmpz_clear(c);
}

/* The GF(p) reducers -- every basis element (the active ones when
 * only_active) except `skip` -- as the pointer array the heap division
 * takes, shortest first (it reduces by the first divisor that applies; see
 * gf_divisor), with a quotient slot per reducer.  Returns their number. */
static int gf_len_cmp(const void* a, const void* b) {
    slong la = (*(nmod_mpoly_struct* const*)a)->length, lb = (*(nmod_mpoly_struct* const*)b)->length;
    return la < lb ? -1 : la > lb;
}

static slong gf_reducers(Gf* G, slong skip, int only_active) {
    slong n = 0;
    for (slong k = 0; k < G->nb; k++) {
        if ((only_active && !G->active[k]) || k == skip) continue;
        if (n == G->nq) {
            G->mq[n] = flint_malloc(sizeof(nmod_mpoly_struct));
            nmod_mpoly_init(G->mq[n], G->M);
            G->nq++;
        }
        G->mr[n] = G->mb + k;
        n++;
    }
    qsort(G->mr, (size_t)n, sizeof(nmod_mpoly_struct*), gf_len_cmp);
    return n;
}

/* The reducer whose leading monomial divides ex: one whose leading
 * coefficient divides the term's (no scaling: cyclic-6 over Q 3.9 -> 3.0 s),
 * else the SHORTEST one.  Every
 * basis element may reduce -- an element leaves the reducer set of the pair
 * criteria (`active`) when a later one's leading monomial divides its own,
 * but it is still in the ideal, and it is usually the shorter of the two
 * (the inputs, the early elements).  Reducing by the minimal set alone made
 * the remainders snowball (50 000 terms where ~270 suffice on a Lex basis of
 * two quintics).  The final tail reduction (`only_active`) uses the minimal
 * set, which the reduced basis is made of.  -1 when none divides. */
static slong gf_divisor(const Gf* G, const ulong* ex, const fmpz_t coeff, slong skip, int only_active) {
    slong best = -1, nv = G->nv;
    int best_unit = 0;
    ulong em = gf_mask(ex, nv);
    for (slong k = 0; k < G->nb; k++) {
        if ((only_active && !G->active[k]) || k == skip) continue;
        if (k < G->lmkn && (G->lmk[k] & ~em)) continue;
        if (!gf_divides(G->lm + k * nv, ex, nv)) continue;
        /* a reducer whose leading coefficient divides the term's needs no
         * scaling of the remainder (a = 1): preferred, then the shortest */
        int unit = fmpz_divisible(coeff, G->zb[k].coeffs + 0);
        if (best < 0 || unit > best_unit ||
            (unit == best_unit && G->zb[k].length < G->zb[best].length)) { best = k; best_unit = unit; }
    }
    return best;
}

/* The fraction-free normal form over Z.  The irreducible terms collect in
 * `done` (always above everything left in `rest`, so pushing keeps it
 * sorted); one step is rest <- a t - b m g in a single fused pass, a = lc(g)/c
 * and b = lc(t)/c for c their gcd, and multiplies `done` by a.  After every
 * step that scaled (a != 1) the joint content of done and rest is divided out,
 * as a rational engine's fractions are reduced after every operation -- so the
 * coefficients stay the size of the answer.  With `scale`, the factor the
 * result carries is tracked: the true normal form is h / scale.  (FLINT's quasidivrem_ideal
 * scales the whole dividend by every leading coefficient it meets and takes
 * the content only at the end: its coefficients exploded on a Lex basis the
 * rational engine finishes in 0.35 s.)
 *
 * G is only read: the scratch (2 nv words) and the expiry flag are the
 * caller's, so the membership certificate runs it on worker threads. */
static void gf_reduce_z_ws(const Gf* G, fmpz_mpoly_struct* h, slong skip, int only_active, fmpq* scale,
                           ulong* ws, int* expired) {
    const fmpz_mpoly_ctx_struct* Z = G->Z;
    slong nv = G->nv;
    ulong* ex = ws; ulong* me = ws + nv;
    fmpz_mpoly_t done, rest, t, mg; fmpz_mpoly_init(done, Z); fmpz_mpoly_init(rest, Z);
    fmpz_mpoly_init(t, Z); fmpz_mpoly_init(mg, Z);
    fmpz_t a, b, c, one; fmpz_init(a); fmpz_init(b); fmpz_init(c); fmpz_init_set_ui(one, 1);
    fmpz_mpoly_swap(rest, h, Z);
    slong steps = 0;
    while (rest->length) {
        /* one normal form over Q can run for seconds; TimeConstrained must
         * not wait for it (the caller sees `expired` and unwinds) */
        if ((++steps & 63) == 0 && tc_deadline_passed()) { *expired = 1; break; }
        slong k, d = -1;
        for (k = 0; k < rest->length; k++) {
            fmpz_mpoly_get_term_exp_ui(ex, rest, k, Z);
            if ((d = gf_divisor(G, ex, rest->coeffs + k, skip, only_active)) >= 0) break;
        }
        for (slong i = 0; i < k; i++) {                    /* irreducible: done */
            fmpz_mpoly_get_term_exp_ui(me, rest, i, Z);
            fmpz_mpoly_push_term_fmpz_ui(done, rest->coeffs + i, me, Z);
        }
        if (d < 0) { fmpz_mpoly_zero(rest, Z); break; }
        fmpz_mpoly_zero(t, Z);
        for (slong i = k; i < rest->length; i++) {
            fmpz_mpoly_get_term_exp_ui(me, rest, i, Z);
            fmpz_mpoly_push_term_fmpz_ui(t, rest->coeffs + i, me, Z);
        }
        const fmpz_mpoly_struct* g = G->zb + d;
        for (slong v = 0; v < nv; v++) me[v] = ex[v] - G->lm[d * nv + v];
        fmpz_mpoly_zero(mg, Z);
        fmpz_mpoly_set_coeff_fmpz_ui(mg, one, me, Z);           /* the monomial m */
        fmpz_mpoly_mul(mg, mg, g, Z);
        fmpz_gcd(c, g->coeffs + 0, t->coeffs + 0);
        fmpz_divexact(a, g->coeffs + 0, c);
        fmpz_divexact(b, t->coeffs + 0, c);
        fmpz_neg(b, b);
        fmpz_mpoly_scalar_fmma(rest, t, a, mg, b, Z);            /* a t - b m g */
        if (fmpz_is_one(a)) continue;                /* nothing was scaled */
        if (scale) fmpq_mul_fmpz(scale, scale, a);
        fmpz_mpoly_scalar_mul_fmpz(done, done, a, Z);
        /* the joint content, with an early exit at 1 */
        fmpz_zero(c);
        for (slong i = 0; i < rest->length && !fmpz_is_one(c); i++) fmpz_gcd(c, c, rest->coeffs + i);
        for (slong i = 0; i < done->length && !fmpz_is_one(c); i++) fmpz_gcd(c, c, done->coeffs + i);
        if (!fmpz_is_one(c) && !fmpz_is_zero(c)) {
            if (scale) fmpq_div_fmpz(scale, scale, c);
            fmpz_mpoly_scalar_divexact_fmpz(rest, rest, c, Z);
            fmpz_mpoly_scalar_divexact_fmpz(done, done, c, Z);
        }
    }
    fmpz_mpoly_swap(h, done, Z);
    fmpz_clear(a); fmpz_clear(b); fmpz_clear(c); fmpz_clear(one);
    fmpz_mpoly_clear(done, Z); fmpz_mpoly_clear(rest, Z); fmpz_mpoly_clear(t, Z); fmpz_mpoly_clear(mg, Z);
}

static void gf_reduce_z(Gf* G, fmpz_mpoly_struct* h, slong skip, int only_active, fmpq* scale) {
    gf_reduce_z_ws(G, h, skip, only_active, scale, G->tmp, &G->expired);
}

/* h = its normal form by the reducers (all but `skip`), normalised.  Over
 * GF(p) one heap division (no coefficient growth there); over Z the
 * fraction-free loop above. */
static void gf_reduce(Gf* G, void* h, slong skip, int only_active) {
    if (!G->mod) {
        gf_reduce_z(G, (fmpz_mpoly_struct*)h, skip, only_active, NULL);
        gf_normalise(G, h);
        return;
    }
    slong n = gf_reducers(G, skip, only_active);
    if (n > 0) {
        nmod_mpoly_t R; nmod_mpoly_init(R, G->M);
        nmod_mpoly_divrem_ideal(G->mq, R, (nmod_mpoly_struct*)h, G->mr, n, G->M);
        nmod_mpoly_swap((nmod_mpoly_struct*)h, R, G->M);
        nmod_mpoly_clear(R, G->M);
    }
    gf_normalise(G, h);
}

/* The S-polynomial of basis elements i, j into s (initialised). */
static void gf_spoly(Gf* G, void* s, slong i, slong j, const ulong* lcm) {
    slong nv = G->nv;
    ulong* mi = G->tmp; ulong* mj = G->tmp + nv;
    for (slong v = 0; v < nv; v++) {
        mi[v] = lcm[v] - G->lm[i * nv + v];
        mj[v] = lcm[v] - G->lm[j * nv + v];
    }
    if (G->mod) {
        /* monic elements: s = m_i f_i - m_j f_j */
        nmod_mpoly_t a, b, t; nmod_mpoly_init(a, G->M); nmod_mpoly_init(b, G->M); nmod_mpoly_init(t, G->M);
        nmod_mpoly_set_coeff_ui_ui(a, 1, mi, G->M);
        nmod_mpoly_set_coeff_ui_ui(b, 1, mj, G->M);
        nmod_mpoly_mul(t, G->mb + i, a, G->M);
        nmod_mpoly_mul(a, G->mb + j, b, G->M);
        nmod_mpoly_sub((nmod_mpoly_struct*)s, t, a, G->M);
        nmod_mpoly_clear(a, G->M); nmod_mpoly_clear(b, G->M); nmod_mpoly_clear(t, G->M);
        return;
    }
    /* primitive elements: s = (lc_j/c) m_i f_i - (lc_i/c) m_j f_j, c = gcd */
    const fmpz* li = G->zb[i].coeffs + 0;
    const fmpz* lj = G->zb[j].coeffs + 0;
    fmpz_t c, ci, cj; fmpz_init(c); fmpz_init(ci); fmpz_init(cj);
    fmpz_gcd(c, li, lj);
    fmpz_divexact(ci, lj, c);
    fmpz_divexact(cj, li, c);
    fmpz_mpoly_t a, b, t; fmpz_mpoly_init(a, G->Z); fmpz_mpoly_init(b, G->Z); fmpz_mpoly_init(t, G->Z);
    fmpz_mpoly_set_coeff_fmpz_ui(a, ci, mi, G->Z);
    fmpz_mpoly_set_coeff_fmpz_ui(b, cj, mj, G->Z);
    fmpz_mpoly_mul(t, G->zb + i, a, G->Z);
    fmpz_mpoly_mul(a, G->zb + j, b, G->Z);
    fmpz_mpoly_sub((fmpz_mpoly_struct*)s, t, a, G->Z);
    fmpz_mpoly_clear(a, G->Z); fmpz_mpoly_clear(b, G->Z); fmpz_mpoly_clear(t, G->Z);
    fmpz_clear(c); fmpz_clear(ci); fmpz_clear(cj);
}

/* ------------------------------------------------------------------ */
/*  Pairs: Gebauer-Moeller                                             */
/* ------------------------------------------------------------------ */

static void gf_push_pair(Gf* G, slong i, slong j, ulong* lcm, ulong sugar) {
    if (G->np == G->capp) {
        G->capp = G->capp ? 2 * G->capp : 64;
        G->P = flint_realloc(G->P, (size_t)G->capp * sizeof(GfPair));
    }
    GfPair* q = G->P + G->np++;
    q->i = i; q->j = j; q->lcm = lcm; q->sugar = sugar; q->dead = 0;
    q->deg = gf_deg(lcm, G->nv); q->seq = G->pseq++;
    q->mask = ~UWORD(0);            /* none known: every test runs */
}

/* The sugar of the pair (i, j) with lcm l. */
static ulong gf_pair_sugar(const Gf* G, slong i, slong j, const ulong* l) {
    ulong dl = gf_deg(l, G->nv);
    ulong si = G->sugar[i] + dl - gf_deg(G->lm + i * G->nv, G->nv);
    ulong sj = G->sugar[j] + dl - gf_deg(G->lm + j * G->nv, G->nv);
    return si > sj ? si : sj;
}

/* Register basis element h (already stored, its lm set): the Gebauer-Moeller
 * UPDATE of the pair set and of the reducer set.
 *
 * The chain criterion keeps a candidate (g, h) exactly when no other
 * candidate's lcm properly divides its lcm and it has the smallest g of its
 * equal-lcm group.  The candidates are taken by increasing lcm degree (then
 * g) and each is tested only against the survivors before it: a proper
 * divisor has a smaller degree, an equal lcm of smaller g comes first, and a
 * dead divisor has a surviving divisor of its own.  lcm(b, h) | lcm(a, h) is
 * tested as lm(b) | lcm(a, h).  Masks (one bit per variable, mod 64: the
 * variable occurs) filter every divisibility test, and the old pairs carry
 * their lcm's mask for criterion B.  The certificate (a) builds the pair set
 * of a whole candidate basis this way, one element at a time: with the
 * quadratic all-against-all test this was cubic in the basis. */

typedef struct { ulong deg; slong a; } GfCand;
static int gf_cand_cmp(const void* x, const void* y) {
    const GfCand* p = x; const GfCand* q = y;
    if (p->deg != q->deg) return p->deg < q->deg ? -1 : 1;
    return p->a < q->a ? -1 : (p->a > q->a);
}

static void gf_heapify(Gf* G);
static void gf_sift_up(Gf* G, slong i);

static void gf_update(Gf* G, slong h) {
    slong nv = G->nv;
    const ulong* t = G->lm + h * nv;
    ulong tmask = gf_mask(t, nv);
    /* the candidates (g, h), g active, by increasing g */
    slong nc = 0;
    slong* cg = flint_malloc((size_t)(G->nb + 1) * sizeof(slong));
    ulong* cl = flint_malloc((size_t)((G->nb + 1) * nv) * sizeof(ulong));
    ulong* cm = flint_malloc((size_t)(G->nb + 1) * sizeof(ulong));     /* lcm masks */
    ulong* gm = flint_malloc((size_t)(G->nb + 1) * sizeof(ulong));     /* lm(g) masks */
    char* keep = flint_malloc((size_t)(G->nb + 1));
    GfCand* ord = flint_malloc((size_t)(G->nb + 1) * sizeof(GfCand));
    slong* surv = flint_malloc((size_t)(G->nb + 1) * sizeof(slong));
    /* A candidate whose leading monomials are coprime is not formed unless
     * lm(g) divides another active lm (divr): it is dropped itself, and it
     * kills no other candidate (as in F4's f4_update) */
    ulong dt = gf_deg(t, nv);
    for (slong g = 0; g < h; g++) {
        if (!G->active[g]) continue;
        int skipcop = !G->divr[g];
        if (skipcop && !(G->lmk[g] & tmask) && G->lmk[g]) continue;          /* coprime */
        const ulong* eg = G->lm + g * nv;
        ulong* l = cl + nc * nv;
        ulong d = 0, dg = 0;
        for (slong v = 0; v < nv; v++) { l[v] = eg[v] > t[v] ? eg[v] : t[v]; d += l[v]; dg += eg[v]; }
        if (d == dt && dg < dt) G->divr[g] = 1;          /* lm(g) properly divides t */
        if (skipcop && dg > 0 && d == dg + dt) continue;                      /* coprime */
        cg[nc] = g;
        gm[nc] = G->lmk[g];
        cm[nc] = gm[nc] | tmask;
        ord[nc].deg = d; ord[nc].a = nc;
        keep[nc] = 0;
        nc++;
    }
    qsort(ord, (size_t)nc, sizeof(GfCand), gf_cand_cmp);
    /* chain criterion */
    slong ns = 0;
    for (slong i = 0; i < nc; i++) {
        slong a = ord[i].a;
        const ulong* la = cl + a * nv;
        ulong ma = cm[a];
        int k = 1;
        for (slong s = 0; s < ns && k; s++) {
            slong b = surv[s];
            if (gm[b] & ~ma) continue;
            if (gf_divides(G->lm + cg[b] * nv, la, nv)) k = 0;
        }
        if (k) { keep[a] = 1; surv[ns++] = a; }
    }
    /* product criterion: an equal-lcm group with a coprime member goes
     * (equal lcms have equal degrees: a run of ord) */
    for (slong i = 0; i < nc; i++) {
        slong a = ord[i].a;
        if (!keep[a]) continue;
        const ulong* la = cl + a * nv;
        int coprime = gf_coprime(G->lm + cg[a] * nv, t, nv);
        for (slong j = i + 1; j < nc && ord[j].deg == ord[i].deg && !coprime; j++) {
            slong b = ord[j].a;
            if (cm[b] == cm[a] && memcmp(la, cl + b * nv, (size_t)nv * sizeof(ulong)) == 0 &&
                gf_coprime(G->lm + cg[b] * nv, t, nv))
                coprime = 1;
        }
        for (slong j = i - 1; j >= 0 && ord[j].deg == ord[i].deg && !coprime; j--) {
            slong b = ord[j].a;
            if (cm[b] == cm[a] && memcmp(la, cl + b * nv, (size_t)nv * sizeof(ulong)) == 0 &&
                gf_coprime(G->lm + cg[b] * nv, t, nv))
                coprime = 1;
        }
        if (coprime) keep[a] = 0;
    }
    /* criterion B on the old pairs */
    ulong* l1 = G->tmp; ulong* l2 = G->tmp + nv;
    for (slong k = 0; k < G->np; k++) {
        GfPair* q = G->P + k;
        if (q->dead || (tmask & ~q->mask) || !gf_divides(t, q->lcm, nv)) continue;
        gf_lcm(l1, G->lm + q->i * nv, t, nv);
        gf_lcm(l2, G->lm + q->j * nv, t, nv);
        if (memcmp(l1, q->lcm, (size_t)nv * sizeof(ulong)) != 0 &&
            memcmp(l2, q->lcm, (size_t)nv * sizeof(ulong)) != 0) {
            q->dead = 1;
            G->ndead++;
        }
    }
    /* the dead pairs stay in the heap (gf_pop drops them) until they are
     * the majority: then the heap is compacted and rebuilt */
    if (2 * G->ndead > G->np) {
        slong w = 0;
        for (slong k = 0; k < G->np; k++) {
            if (G->P[k].dead) { flint_free(G->P[k].lcm); continue; }
            G->P[w++] = G->P[k];
        }
        G->np = w; G->ndead = 0;
        gf_heapify(G);
    }
    /* the new pairs (by increasing g, as before) */
    for (slong a = 0; a < nc; a++) {
        if (!keep[a]) continue;
        ulong* l = flint_malloc((size_t)nv * sizeof(ulong));
        memcpy(l, cl + a * nv, (size_t)nv * sizeof(ulong));
        gf_push_pair(G, cg[a], h, l, gf_pair_sugar(G, cg[a], h, l));
        G->P[G->np - 1].mask = cm[a];
        gf_sift_up(G, G->np - 1);
    }
    flint_free(cg); flint_free(cl); flint_free(cm); flint_free(gm); flint_free(keep);
    flint_free(ord); flint_free(surv);
    /* the reducer set: h replaces every element whose lm it divides */
    for (slong g = 0; g < h; g++)
        if (G->active[g] && gf_divides(t, G->lm + g * nv, nv)) G->active[g] = 0;
    G->active[h] = 1;
}

/* The pair order: smallest sugar, then smallest lcm, then the older pair. */
static int gf_pair_less(const Gf* G, const GfPair* a, const GfPair* b) {
    if (a->sugar != b->sugar) return a->sugar < b->sugar;
    if (G->ord != ORD_LEX && a->deg != b->deg) return a->deg < b->deg;
    int c = gf_cmp(a->lcm, b->lcm, G->nv, G->ord);
    if (c) return c > 0;
    return a->seq < b->seq;
}

static void gf_sift_down(Gf* G, slong i) {
    GfPair x = G->P[i];
    for (;;) {
        slong l = 2 * i + 1, r = l + 1, b = i;
        const GfPair* bv = &x;
        if (l < G->np && gf_pair_less(G, G->P + l, bv)) { b = l; bv = G->P + l; }
        if (r < G->np && gf_pair_less(G, G->P + r, bv)) { b = r; bv = G->P + r; }
        if (b == i) break;
        G->P[i] = G->P[b]; i = b;
    }
    G->P[i] = x;
}

static void gf_sift_up(Gf* G, slong i) {
    GfPair x = G->P[i];
    while (i > 0) {
        slong u = (i - 1) / 2;
        if (!gf_pair_less(G, &x, G->P + u)) break;
        G->P[i] = G->P[u]; i = u;
    }
    G->P[i] = x;
}

/* The pairs into heap order (after a compaction). */
static void gf_heapify(Gf* G) {
    for (slong i = G->np / 2 - 1; i >= 0; i--) gf_sift_down(G, i);
}

/* The next pair, removed: the heap's top.  It was a linear scan of every
 * pair, the larger part of the fraction-free engine's time on systems with
 * many pairs (brent-223 over Q, whose basis is {1}).  The ties of equal sugar
 * and lcm now go to the older pair; the scan took the first in the array,
 * which the removals reorder.  The reduced basis does not depend on it. */
static int gf_pop(Gf* G, GfPair* out) {
    while (G->np > 0) {
        GfPair top = G->P[0];
        G->P[0] = G->P[--G->np];
        if (G->np) gf_sift_down(G, 0);
        if (top.dead) { flint_free(top.lcm); G->ndead--; continue; }
        *out = top;
        return 1;
    }
    return 0;
}

/* Store the (nonzero, normalised) polynomial *h as a new basis element with
 * the given sugar, moving it in, and update the pairs. */
static void gf_add(Gf* G, void* h, ulong sugar) {
    gf_grow(G);
    slong k = G->nb;
    if (G->mod) {
        nmod_mpoly_init(G->mb + k, G->M);
        nmod_mpoly_swap(G->mb + k, (nmod_mpoly_struct*)h, G->M);
        nmod_mpoly_get_term_exp_ui(G->lm + k * G->nv, G->mb + k, 0, G->M);
    } else {
        fmpz_mpoly_init(G->zb + k, G->Z);
        fmpz_mpoly_swap(G->zb + k, (fmpz_mpoly_struct*)h, G->Z);
        fmpz_mpoly_get_term_exp_ui(G->lm + k * G->nv, G->zb + k, 0, G->Z);
    }
    G->sugar[k] = sugar;
    G->active[k] = 0;
    G->nb++;
    for (; G->lmkn < G->nb; G->lmkn++) {
        G->lmk[G->lmkn] = gf_mask(G->lm + G->lmkn * G->nv, G->nv);
        G->divr[G->lmkn] = 0;
    }
    gf_update(G, k);
}

/* Run to completion.  0 when the deadline passed (the caller unwinds). */
static int gf_run(Gf* G) {
    nmod_mpoly_t ms; fmpz_mpoly_t zs;
    if (G->mod) nmod_mpoly_init(ms, G->M); else fmpz_mpoly_init(zs, G->Z);
    void* s = G->mod ? (void*)ms : (void*)zs;
    int ok = 1;
    slong done_pairs = 0;
    /* CPU time, not wall clock: the attempt must not fail just because the
     * machine is busy.  mth_cpu_seconds rather than clock(), which is elapsed
     * time on Windows. */
    double t_start = G->budget_seconds > 0 ? mth_cpu_seconds() : 0.0;
    while (G->np > G->ndead) {
        if (tc_deadline_passed()) { ok = 0; break; }
        ++done_pairs;
        if (G->budget_pairs && done_pairs > G->budget_pairs) { G->over = 1; ok = 0; break; }
        if (G->budget_seconds > 0 && (done_pairs & 7) == 0 &&
            mth_cpu_seconds() - t_start > G->budget_seconds) { G->over = 1; ok = 0; break; }
        GfPair q;
        if (!gf_pop(G, &q)) break;
        gf_spoly(G, s, q.i, q.j, q.lcm);
        flint_free(q.lcm);
        gf_reduce(G, s, -1, 0);
        if (G->expired) { ok = 0; break; }
        if (!gf_is_zero(G, s)) {
            /* a reduction step m g can raise the degree past the pair's sugar
             * (not in a degree order, but in Lex); the sugar is at least the
             * remainder's own degree */
            ulong d = G->mod ? (ulong)nmod_mpoly_total_degree_si((nmod_mpoly_struct*)s, G->M)
                             : (ulong)fmpz_mpoly_total_degree_si((fmpz_mpoly_struct*)s, G->Z);
            if (G->budget_bits && !G->mod) {
                const fmpz_mpoly_struct* z = s;
                slong b = _fmpz_vec_max_bits(z->coeffs, z->length);
                if ((flint_bitcnt_t)(b < 0 ? -b : b) > G->budget_bits) { G->over = 1; ok = 0; break; }
            }
            gf_add(G, s, d > q.sugar ? d : q.sugar);
            /* a nonzero constant: the ideal is the whole ring, and the
             * constant alone is its reduced basis -- every other element is
             * now inactive, and no pair can change that */
            if (d == 0) break;
        }
    }
    GF_TRACE("[run] mod %d ord %d pairs %ld elements %ld ok %d over %d\n", G->mod, G->ord, (long)done_pairs, (long)G->nb, ok, G->over);
    if (G->mod) nmod_mpoly_clear(ms, G->M); else fmpz_mpoly_clear(zs, G->Z);
    return ok;
}

/* The reduced basis: tail-reduce each reducer by the others (one pass: the
 * set is minimal, so reducibility depends only on the fixed leading
 * monomials), then the indices sorted ascending by leading monomial. */
typedef struct { const ulong* lm; slong nv; int ord; slong k; } GfSort;

static int gf_sort_cmp(const void* pa, const void* pb) {
    const GfSort* a = pa; const GfSort* b = pb;
    return -gf_cmp(a->lm, b->lm, a->nv, a->ord);     /* ascending */
}

static slong gf_final(Gf* G, slong* idx) {
    slong n = 0;
    for (slong k = 0; k < G->nb; k++) {
        if (!G->active[k]) continue;
        gf_reduce(G, G->mod ? (void*)(G->mb + k) : (void*)(G->zb + k), k, 1);
        idx[n++] = k;
    }
    GfSort* S = flint_malloc((size_t)(n ? n : 1) * sizeof(GfSort));
    for (slong i = 0; i < n; i++) {
        S[i].lm = G->lm + idx[i] * G->nv; S[i].nv = G->nv; S[i].ord = G->ord; S[i].k = idx[i];
    }
    qsort(S, (size_t)n, sizeof(GfSort), gf_sort_cmp);
    for (slong i = 0; i < n; i++) idx[i] = S[i].k;
    flint_free(S);
    return n;
}

/* ------------------------------------------------------------------ */
/*  Conversions                                                        */
/* ------------------------------------------------------------------ */

/* A rational GBPoly into Q (denominators cleared, primitive) or GF(p).  0
 * when a denominator is divisible by p. */
static int gf_from_gbpoly(Gf* G, void* out, const GBPoly* g, ulong p) {
    slong nv = G->nv;
    ulong* ex = G->tmp;
    if (G->mod) {
        nmod_mpoly_struct* o = out;
        nmod_mpoly_zero(o, G->M);
        nmod_t mod; nmod_init(&mod, p);
        for (size_t t = 0; t < g->n_terms; t++) {
            ulong d = mpz_fdiv_ui(mpq_denref(g->coefs[t]), p);
            if (d == 0) return 0;
            ulong c = nmod_mul(mpz_fdiv_ui(mpq_numref(g->coefs[t]), p), n_invmod(d, p), mod);
            if (!c) continue;
            for (slong v = 0; v < nv; v++) ex[v] = (ulong)g->exps[t * (size_t)nv + v];
            nmod_mpoly_push_term_ui_ui(o, c, ex, G->M);
        }
        nmod_mpoly_sort_terms(o, G->M);
        nmod_mpoly_combine_like_terms(o, G->M);
        return 1;
    }
    fmpz_mpoly_struct* o = out;
    fmpz_mpoly_zero(o, G->Z);
    mpz_t L, k; mpz_init_set_ui(L, 1); mpz_init(k);
    for (size_t t = 0; t < g->n_terms; t++) mpz_lcm(L, L, mpq_denref(g->coefs[t]));
    fmpz_t c; fmpz_init(c);
    for (size_t t = 0; t < g->n_terms; t++) {
        mpz_divexact(k, L, mpq_denref(g->coefs[t]));
        mpz_mul(k, k, mpq_numref(g->coefs[t]));
        fmpz_set_mpz(c, k);
        for (slong v = 0; v < nv; v++) ex[v] = (ulong)g->exps[t * (size_t)nv + v];
        fmpz_mpoly_push_term_fmpz_ui(o, c, ex, G->Z);
    }
    fmpz_clear(c); mpz_clear(L); mpz_clear(k);
    fmpz_mpoly_sort_terms(o, G->Z);
    fmpz_mpoly_combine_like_terms(o, G->Z);
    return 1;
}

static GBPoly* gf_to_gbpoly(const Gf* G, slong k, const GBPoly* like) {
    GBPoly* r = gb_poly_new(like->n_vars, like->order, like->elim_pivot);
    if (like->wmat) gb_poly_set_wmat(r, like->wmat);
    ulong* ex = G->tmp;
    slong len = G->mod ? G->mb[k].length : G->zb[k].length;
    gb_poly_reserve(r, (size_t)len);
    /* Straight into the reserved rows and coefficients (an mpoly's terms are
     * nonzero), not through a temporary and gb_poly_push_term's copy. */
    int rv = r->n_vars;                   /* <= nv (G may carry a homogenising variable) */
    for (slong t = 0; t < len; t++) {
        int* ie = r->exps + (size_t)t * (size_t)rv;
        if (G->mod) {
            nmod_mpoly_get_term_exp_ui(ex, G->mb + k, t, G->M);
            mpq_set_ui(r->coefs[t], G->mb[k].coeffs[t], 1);
        } else {
            fmpz_mpoly_get_term_exp_ui(ex, G->zb + k, t, G->Z);
            fmpz_get_mpz(mpq_numref(r->coefs[t]), G->zb[k].coeffs + t);
            mpz_set_ui(mpq_denref(r->coefs[t]), 1);
        }
        for (int v = 0; v < rv; v++) ie[v] = gb_exp_from_u64(ex[v]);
    }
    r->n_terms = (size_t)len;
    gb_poly_normalize(r);
    return r;
}

/* A GBPoly of the unit ideal's basis {1}, shaped like `like`. */
static GBPoly* gf_one_gbpoly(const GBPoly* like) {
    GBPoly* r = gb_poly_new(like->n_vars, like->order, like->elim_pivot);
    if (like->wmat) gb_poly_set_wmat(r, like->wmat);
    int* z = calloc((size_t)like->n_vars, sizeof(int));
    gb_poly_push_term_si(r, z, 1, 1);
    free(z);
    gb_poly_normalize(r);
    return r;
}

/* The basis elements G->mb[idx[0..nr)] (GF(p)) as one GBWordBasis of rv
 * variables (rv <= G->nv), or {1} when unit.  The rows come straight off the
 * packed exponents (mpoly_get_monomial_ui with the element's word count read
 * once), saturated and counted by gb_exp_from_u64 as gf_to_gbpoly does; the
 * terms keep the mpoly's order, which is the engine's (descending), as
 * gf_to_gbpoly's gb_poly_normalize leaves them. */
static GBWordBasis* gf_word_basis(const Gf* G, const slong* idx, slong nr, int unit, int rv) {
    GBWordBasis* W = malloc(sizeof(GBWordBasis));
    if (unit) nr = 1;
    W->n_vars = rv;
    W->n = (size_t)nr;
    W->start = malloc(((size_t)nr + 1) * sizeof(size_t));
    size_t tot = 0;
    for (slong i = 0; i < nr; i++) {
        W->start[i] = tot;
        tot += unit ? 1 : (size_t)G->mb[idx[i]].length;
    }
    W->start[nr] = tot;
    W->exps = malloc((tot ? tot : 1) * (size_t)(rv ? rv : 1) * sizeof(int));
    W->coefs = malloc((tot ? tot : 1) * sizeof(uint64_t));
    if (unit) {
        for (int v = 0; v < rv; v++) W->exps[v] = 0;
        W->coefs[0] = 1;
        return W;
    }
    ulong* ex = G->tmp;
    size_t o = 0;
    for (slong i = 0; i < nr; i++) {
        const nmod_mpoly_struct* g = G->mb + idx[i];
        flint_bitcnt_t bits = g->bits;
        slong N = mpoly_words_per_exp(bits, G->M->minfo);
        for (slong t = 0; t < g->length; t++, o++) {
            mpoly_get_monomial_ui(ex, g->exps + N * t, bits, G->M->minfo);
            int* ie = W->exps + o * (size_t)rv;
            for (int v = 0; v < rv; v++) ie[v] = gb_exp_from_u64(ex[v]);
            W->coefs[o] = g->coeffs[t];
        }
    }
    return W;
}

/* Load F into G and run it to the reduced basis: idx[0..*nr) the basis
 * elements in ascending order (idx sized G->nb by the caller after the run:
 * it is allocated here).  0 on a denominator divisible by p or an expired
 * deadline (*timed_out). */
/* GF(p): the inputs in[0..n) (consumed: cleared and freed here) into the
 * reduced basis of G -- by F4 (gb_f4.c), or by the signature-based F5
 * (gb_f5.c) under Method -> "F5", whose reduced basis becomes the reducer
 * set as it is; by Buchberger below when both decline.  As gf_engine. */
/* MATHILDA_GB_HYBRID=off: Automatic runs F4 alone (A/B switch).  Read per
 * call, not cached: this runs on the multimodular worker threads. */
static int gf_hybrid_enabled(void) {
    const char* e = getenv("MATHILDA_GB_HYBRID");
    return !(e && strcmp(e, "off") == 0);
}

static int gf_engine_mod_polys(Gf* G, nmod_mpoly_struct* in, slong n, slong** idx, slong* nr,
                               int* timed_out) {
    nmod_mpoly_struct* B = NULL; slong nbas = 0; int exp = 0;
    int ok = 1, reduced = 0;
    /* Method -> "F5": the signature engine; "F4": F4; Automatic: the hybrid
     * (matrix F5 while the inputs behave as a regular sequence, then F4 from
     * the finished indices: gb_f5_nmod_hybrid), unless F4 is switched off */
    int engine;
    if (*gb_f5_counter() > 0) engine = gb_f5_nmod(in, n, G->M, &B, &nbas, &exp);
    else if (*gb_flint_force_modular_counter() > 0 || !gb_f4_active() || !gf_hybrid_enabled())
        engine = gb_f4_nmod(in, n, G->M, &B, &nbas, &exp);
    else engine = gb_f5_nmod_hybrid(in, n, G->M, &B, &nbas, &exp, NULL);
    int ph = gbp_switch(GBP_CONV);
    if (engine) {
        reduced = 1;                    /* F4's basis is reduced and sorted */
        for (slong i = 0; i < nbas; i++) {
            gf_grow(G);
            slong k = G->nb++;
            nmod_mpoly_init(G->mb + k, G->M);
            nmod_mpoly_swap(G->mb + k, B + i, G->M);
            nmod_mpoly_clear(B + i, G->M);
            nmod_mpoly_get_term_exp_ui(G->lm + k * G->nv, G->mb + k, 0, G->M);
            G->sugar[k] = 0;
            G->active[k] = 1;
        }
        flint_free(B);
    } else if (exp) {
        ok = 0;
    } else {
        for (slong i = 0; i < n && ok; i++) {
            if (nmod_mpoly_is_zero(in + i, G->M)) continue;
            ulong sugar = (ulong)nmod_mpoly_total_degree_si(in + i, G->M);
            gf_reduce(G, in + i, -1, 0);
            if (G->expired) { ok = 0; break; }
            if (nmod_mpoly_is_zero(in + i, G->M)) continue;
            gf_add(G, in + i, sugar);
        }
        if (ok) ok = gf_run(G);
    }
    for (slong i = 0; i < n; i++) nmod_mpoly_clear(in + i, G->M);
    flint_free(in);
    gbp_switch(ph);
    if (ok && reduced) {
        *idx = flint_malloc((size_t)(G->nb ? G->nb : 1) * sizeof(slong));
        for (slong i = 0; i < G->nb; i++) (*idx)[i] = i;
        *nr = G->nb;
    } else if (ok) {
        *idx = flint_malloc((size_t)(G->nb ? G->nb : 1) * sizeof(slong));
        *nr = gf_final(G, *idx);
        if (G->expired) { ok = 0; flint_free(*idx); *idx = NULL; *nr = 0; }
    }
    *timed_out = !ok && tc_deadline_passed();
    return ok;
}

static int gf_engine(Gf* G, GBPoly* const* F, size_t n, ulong p, slong** idx, slong* nr,
                     int* timed_out) {
    if (G->mod) {
        int ph = gbp_switch(GBP_CONV_GB);
        nmod_mpoly_struct* in = flint_malloc((size_t)(n ? n : 1) * sizeof(nmod_mpoly_struct));
        slong m = 0;
        for (size_t i = 0; i < n; i++) {
            if (!F[i]->n_terms) continue;
            nmod_mpoly_init(in + m, G->M);
            if (!gf_from_gbpoly(G, in + m, F[i], p)) {
                for (slong k = 0; k <= m; k++) nmod_mpoly_clear(in + k, G->M);
                flint_free(in);
                *timed_out = 0;
                gbp_switch(ph);
                return 0;
            }
            m++;
        }
        gbp_switch(ph);
        return gf_engine_mod_polys(G, in, m, idx, nr, timed_out);
    }
    nmod_mpoly_t mh; fmpz_mpoly_t zh;
    if (G->mod) nmod_mpoly_init(mh, G->M); else fmpz_mpoly_init(zh, G->Z);
    void* h = G->mod ? (void*)mh : (void*)zh;
    int ok = 1;
    for (size_t i = 0; i < n && ok; i++) {
        if (!F[i]->n_terms) continue;
        if (!(ok = gf_from_gbpoly(G, h, F[i], p))) break;
        ulong sugar = G->mod ? (ulong)nmod_mpoly_total_degree_si(mh, G->M)
                             : (ulong)fmpz_mpoly_total_degree_si(zh, G->Z);
        gf_reduce(G, h, -1, 0);
        if (G->expired) { ok = 0; break; }
        if (gf_is_zero(G, h)) continue;
        gf_add(G, h, sugar);
    }
    if (G->mod) nmod_mpoly_clear(mh, G->M); else fmpz_mpoly_clear(zh, G->Z);
    if (ok) ok = gf_run(G);
    if (ok) {
        *idx = flint_malloc((size_t)(G->nb ? G->nb : 1) * sizeof(slong));
        *nr = gf_final(G, *idx);
        if (G->expired) { ok = 0; flint_free(*idx); *idx = NULL; *nr = 0; }
    }
    *timed_out = !ok && tc_deadline_passed();
    return ok;
}

static int gf_is_unit(const Gf* G, slong k) {
    return G->mod ? nmod_mpoly_is_ui(G->mb + k, G->M) : fmpz_mpoly_is_fmpz(G->zb + k, G->Z);
}

/* ------------------------------------------------------------------ */
/*  Lex over Q, zero-dimensional: DRL, then FGLM                       */
/* ------------------------------------------------------------------ */

/* Lex over Q is where Buchberger's coefficients explode: cyclic-5 does not
 * finish in minutes on fraction-free arithmetic, while its DRL basis takes
 * 4 ms.  For a zero-dimensional ideal the Lex basis is instead read off the
 * quotient Q[X]/I (dimension D, the standard monomials of the DRL basis):
 *
 *  1. the multiplication matrices M_v (x_v times each standard monomial, as a
 *     normal form), exactly over Q;
 *  2. FGLM modulo 62-bit primes: the monomials in increasing Lex order, each
 *     NF vector M_v NF(m') reduced against the accepted ones; a dependency is
 *     a basis element (its leading monomial, coefficients on the accepted
 *     monomials), an independent vector a new standard monomial.  A prime
 *     whose staircase differs from the first is unlucky and dropped;
 *  3. the coefficients combined by CRT and rationally reconstructed, until two
 *     consecutive reconstructions agree;
 *  4. CERTIFIED exactly: every element reduces to 0 by the DRL basis (so it is
 *     in I), and its leading monomials leave exactly D standard monomials.  Then
 *     LT(I) contains <LM(G)> and both have codimension D, so they are equal:
 *     G is the reduced Lex basis of I.  No probabilistic step.
 *
 * Declines (the Lex engine runs directly) for a positive-dimensional ideal,
 * D > GF_FGLM_MAXD, or no agreement within GF_FGLM_PRIMES primes. */
#define GF_FGLM_MAXD   600
/* The word-size FGLM (gf_fglm_mod) holds (nv + 3) D^2 words: the nv
 * multiplication matrices and three D x D work arrays.  Its staircase cap is
 * set by that memory -- 2^24 words (128 MB) per prime, the images running up
 * to four at a time -- and never below GF_FGLM_MAXD, the cap of the exact
 * FGLM over Q, whose fmpz matrices it was sized for.  With 600 for both,
 * cyclic-7 (D = 924) went from FGLM to a direct Lex run: Lex mod p timed out
 * at 60 s where the DRL basis takes 0.4 s.  (Since G3.7 the routes mod p
 * hold the border normal forms instead of the nv matrices: at most nv D^2
 * words, usually a few D^2.  The cap is kept as it was.) */
static slong gf_fglm_mod_maxd(slong nv) {
    slong d = (slong)n_sqrt((ulong)((WORD(1) << 24) / (nv + 3)));
    return d > GF_FGLM_MAXD ? d : GF_FGLM_MAXD;
}
/* G3.7: set when the shape route over Q found the ideal not in shape
 * position mod p; the later per-prime images of the same call then skip the
 * sparse FGLM (gf_fglm_sparse_try), which would only decline again.  A speed
 * hint, never a result: the dense run computes the same image.  Written in
 * serial code only (gf_basis, gf_lex_shape), read by the image workers. */
static int gf_sfglm_skip = 0;
#define GF_LEX_BUDGET_PAIRS 64        /* the direct Lex attempt first (gf_basis) */
#define GF_LEX_BUDGET_BITS  256
#define GF_FGLM_PRIMES 400
/* The direct DRL/DegLex attempt (gf_basis): small systems -- noon-4, cyclic-5,
 * four dense quadrics -- finish in a few ms there, where the modular route's
 * fixed costs (the Hilbert check, the exact verification) are larger.  The
 * attempt stops at whichever budget it meets first; on katsura-6 an attempt
 * bounded by pairs alone burned most of the 240 ms the exact run takes. */
#define GF_DEG_BUDGET_PAIRS   256
#define GF_DEG_BUDGET_BITS    1024
#define GF_DEG_BUDGET_SECONDS 0.004

/* A set of exponent vectors with their indices (open addressing). */
typedef struct { ulong* ex; slong nv, n, cap; slong* tab; slong tcap; } GfMon;

static ulong gf_mon_hash(const ulong* e, slong nv) {
    ulong h = UWORD(1469598103934665603);
    for (slong v = 0; v < nv; v++) h = (h ^ e[v]) * UWORD(1099511628211);
    return h;
}
static void gfm_init(GfMon* S, slong nv) {
    memset(S, 0, sizeof *S); S->nv = nv;
    S->tcap = 64; S->tab = flint_calloc((size_t)S->tcap, sizeof(slong));
}
static void gfm_clear(GfMon* S) { flint_free(S->ex); flint_free(S->tab); }
static slong gfm_find(const GfMon* S, const ulong* e) {
    ulong h = gf_mon_hash(e, S->nv) & (ulong)(S->tcap - 1);
    while (S->tab[h]) {
        slong k = S->tab[h] - 1;
        if (memcmp(S->ex + k * S->nv, e, (size_t)S->nv * sizeof(ulong)) == 0) return k;
        h = (h + 1) & (ulong)(S->tcap - 1);
    }
    return -1;
}
static slong gfm_add(GfMon* S, const ulong* e) {          /* index; new or old */
    slong k = gfm_find(S, e);
    if (k >= 0) return k;
    if (S->n == S->cap) {
        S->cap = S->cap ? 2 * S->cap : 64;
        S->ex = flint_realloc(S->ex, (size_t)(S->cap * S->nv) * sizeof(ulong));
    }
    memcpy(S->ex + S->n * S->nv, e, (size_t)S->nv * sizeof(ulong));
    k = S->n++;
    if (2 * S->n > S->tcap) {                             /* rehash */
        flint_free(S->tab);
        S->tcap *= 2;
        S->tab = flint_calloc((size_t)S->tcap, sizeof(slong));
        for (slong i = 0; i < S->n; i++) {
            ulong h = gf_mon_hash(S->ex + i * S->nv, S->nv) & (ulong)(S->tcap - 1);
            while (S->tab[h]) h = (h + 1) & (ulong)(S->tcap - 1);
            S->tab[h] = i + 1;
        }
    } else {
        ulong h = gf_mon_hash(e, S->nv) & (ulong)(S->tcap - 1);
        while (S->tab[h]) h = (h + 1) & (ulong)(S->tcap - 1);
        S->tab[h] = k + 1;
    }
    return k;
}

static int gf_divisible_by_any(const Gf* G, const slong* idx, slong ng, const ulong* e) {
    for (slong i = 0; i < ng; i++) if (gf_divides(G->lm + idx[i] * G->nv, e, G->nv)) return 1;
    return 0;
}

/* The standard monomials of the reduced basis idx[0..ng) (index 0 is 1), or 0
 * when the ideal is not zero-dimensional or D > maxd. */
static int gf_staircase(const Gf* G, const slong* idx, slong ng, GfMon* S, slong maxd) {
    slong nv = G->nv;
    for (slong v = 0; v < nv; v++) {                      /* a pure power per variable */
        int pure = 0;
        for (slong i = 0; i < ng && !pure; i++) {
            const ulong* l = G->lm + idx[i] * nv;
            pure = l[v] > 0;
            for (slong w = 0; w < nv && pure; w++) if (w != v && l[w]) pure = 0;
        }
        if (!pure) return 0;
    }
    ulong* e = flint_calloc((size_t)nv, sizeof(ulong));
    gfm_add(S, e);
    for (slong i = 0; i < S->n; i++) {
        for (slong v = 0; v < nv; v++) {
            memcpy(e, S->ex + i * nv, (size_t)nv * sizeof(ulong));
            e[v]++;
            if (gf_divisible_by_any(G, idx, ng, e) || gfm_find(S, e) >= 0) continue;
            gfm_add(S, e);
            if (S->n > maxd) { flint_free(e); return 0; }
        }
    }
    flint_free(e);
    return 1;
}

/* The multiplication matrices over Q: column c of matrix v is NF(x_v b_c) on
 * the standard monomials, as numerators num[(v D + c) D + r] over the column
 * denominator den[v D + c]. */
static int gf_mult_matrices(Gf* G, const slong* idx, slong ng, const GfMon* S, fmpz* num, fmpz* den) {
    slong nv = G->nv, D = S->n;
    ulong* e = flint_malloc((size_t)nv * sizeof(ulong));
    ulong* te = flint_malloc((size_t)nv * sizeof(ulong));
    fmpz_mpoly_t m; fmpz_mpoly_init(m, G->Z);
    fmpq_t sc; fmpq_init(sc);
    fmpz_t one; fmpz_init_set_ui(one, 1);
    int ok = 1;
    for (slong v = 0; v < nv && ok; v++) {
        for (slong c = 0; c < D && ok; c++) {
            fmpz* col = num + (v * D + c) * D;
            fmpz* dc = den + v * D + c;
            memcpy(e, S->ex + c * nv, (size_t)nv * sizeof(ulong));
            e[v]++;
            slong k = gfm_find(S, e);
            if (k >= 0) { fmpz_one(col + k); fmpz_one(dc); continue; }
            /* a border monomial: the leading monomial of a basis element is
             * x_v b_c - g / lc(g); anything else is reduced */
            slong b = -1;
            for (slong i = 0; i < ng && b < 0; i++)
                if (memcmp(G->lm + idx[i] * nv, e, (size_t)nv * sizeof(ulong)) == 0) b = idx[i];
            if (b >= 0) {
                const fmpz_mpoly_struct* g = G->zb + b;
                fmpz_set(dc, g->coeffs + 0);
                for (slong t = 1; t < g->length && ok; t++) {
                    fmpz_mpoly_get_term_exp_ui(te, g, t, G->Z);
                    slong r = gfm_find(S, te);
                    if (r < 0) { ok = 0; break; }             /* not reduced: impossible */
                    fmpz_neg(col + r, g->coeffs + t);
                }
                continue;
            }
            fmpz_mpoly_zero(m, G->Z);
            fmpz_mpoly_set_coeff_fmpz_ui(m, one, e, G->Z);
            fmpq_one(sc);
            gf_reduce_z(G, m, -1, 1, sc);                   /* NF = m / sc */
            for (slong t = 0; t < m->length && ok; t++) {
                fmpz_mpoly_get_term_exp_ui(te, m, t, G->Z);
                slong r = gfm_find(S, te);
                if (r < 0) { ok = 0; break; }
                fmpz_mul(col + r, m->coeffs + t, fmpq_denref(sc));
            }
            fmpz_set(dc, fmpq_numref(sc));
        }
    }
    fmpz_clear(one); fmpq_clear(sc);
    fmpz_mpoly_clear(m, G->Z);
    flint_free(e); flint_free(te);
    return ok;
}

/* One FGLM run modulo p.  Out: the accepted (standard) monomials in Lex order
 * (stair, nstair), and the relations: leading monomial rel_ex[k], the
 * coefficients rel_c[k][0..rel_n[k]) on stair[0..rel_n[k]) (LM = sum c s). */
typedef struct {
    GfMon stair;                 /* accepted monomials, Lex ascending */
    ulong* rel_ex; slong nrel, crel;
    slong* rel_n;
    ulong** rel_c;
} GfFglm;

static void gff_clear(GfFglm* R) {
    gfm_clear(&R->stair);
    for (slong k = 0; k < R->nrel; k++) flint_free(R->rel_c[k]);
    flint_free(R->rel_c); flint_free(R->rel_n); flint_free(R->rel_ex);
}

/* M v (column c of M at M + c D), or the same product from the sparse form
 * (src non-NULL): src[c] >= 0 when column c is the unit vector at src[c],
 * else column c is the D words at NF + (-1 - src[c]) D (G3.7: most columns
 * of a multiplication matrix are shifts). */
static void gf_matvec(ulong* out, const ulong* M, const slong* src, const ulong* NF, const ulong* u,
                      slong D, nmod_t mod) {
    memset(out, 0, (size_t)D * sizeof(ulong));
    for (slong c = 0; c < D; c++) {
        ulong a = u[c];
        if (!a) continue;
        if (!src) _nmod_vec_scalar_addmul_nmod(out, M + c * D, D, a, mod);
        else if (src[c] >= 0) out[src[c]] = nmod_add(out[src[c]], a, mod);
        else _nmod_vec_scalar_addmul_nmod(out, NF + (-1 - src[c]) * D, D, a, mod);
    }
}

/* shape_only: give up (0, *not_shape set) as soon as a monomial other than a
 * power of the last variable is accepted -- the basis is then not in shape
 * position, which is all the shape route needs to know.  src / NF (or NULL):
 * the multiplication matrices in sparse form instead of M, src + v D for
 * variable v (gf_matvec). */
static int gf_fglm_mod(const ulong* M, const slong* src, const ulong* NF, slong nv, slong D, slong one_idx,
                       nmod_t mod, GfFglm* R, int shape_only, int* not_shape) {
    gfm_init(&R->stair, nv);
    R->rel_ex = NULL; R->nrel = R->crel = 0; R->rel_n = NULL; R->rel_c = NULL;
    /* candidates: monomial, its predecessor (accepted index) and variable */
    GfMon cand; gfm_init(&cand, nv);
    slong ccap = 64, *cpre = flint_malloc((size_t)ccap * sizeof(slong)), *cvar = flint_malloc((size_t)ccap * sizeof(slong));
    char* cdone = flint_calloc((size_t)ccap, 1);
    /* accepted: NF vectors; echelon rows (pivot, row, combination) */
    ulong* vec = flint_malloc((size_t)(D * D) * sizeof(ulong));        /* D accepted max */
    ulong* row = flint_malloc((size_t)((D + 1) * D) * sizeof(ulong));   /* + the slot reduced into */
    ulong* comb = flint_calloc((size_t)(D * D), sizeof(ulong));
    slong* piv = flint_malloc((size_t)D * sizeof(slong));
    ulong* v = flint_malloc((size_t)D * sizeof(ulong));
    ulong* lam = flint_malloc((size_t)D * sizeof(ulong));
    ulong* e = flint_calloc((size_t)nv, sizeof(ulong));
    int ok = 1;
    gfm_add(&cand, e); cpre[0] = -1; cvar[0] = -1;
    for (;;) {
        /* the Lex-smallest open candidate */
        slong best = -1;
        for (slong k = 0; k < cand.n; k++) {
            if (cdone[k]) continue;
            if (best < 0 || gf_cmp(cand.ex + k * nv, cand.ex + best * nv, nv, ORD_LEX) > 0) best = k;
        }
        if (best < 0) break;
        cdone[best] = 1;
        const ulong* m = cand.ex + best * nv;
        int divisible = 0;
        for (slong k = 0; k < R->nrel && !divisible; k++) divisible = gf_divides(R->rel_ex + k * nv, m, nv);
        if (divisible) continue;
        /* v = NF(m) = M_var NF(pre), or the unit vector of 1 */
        slong na = R->stair.n;
        if (cpre[best] < 0) {
            memset(v, 0, (size_t)D * sizeof(ulong));
            v[one_idx] = 1;
        } else {
            slong cv = cvar[best];                       /* column-major */
            gf_matvec(v, src ? NULL : M + (size_t)cv * (size_t)(D * D), src ? src + cv * D : NULL, NF,
                      vec + cpre[best] * D, D, mod);
        }
        memset(lam, 0, (size_t)D * sizeof(ulong));
        ulong* vr = row + na * D;                        /* reduce into the next row slot */
        memcpy(vr, v, (size_t)D * sizeof(ulong));
        for (slong t = 0; t < na; t++) {
            ulong a = vr[piv[t]];
            if (!a) continue;
            _nmod_vec_scalar_addmul_nmod(vr, row + t * D, D, nmod_neg(a, mod), mod);
            _nmod_vec_scalar_addmul_nmod(lam, comb + t * D, na, a, mod);
        }
        slong pv = -1;
        for (slong r = 0; r < D && pv < 0; r++) if (vr[r]) pv = r;
        if (pv < 0) {                                    /* a relation m = sum lam s */
            if (R->nrel == R->crel) {
                R->crel = R->crel ? 2 * R->crel : 16;
                R->rel_ex = flint_realloc(R->rel_ex, (size_t)(R->crel * nv) * sizeof(ulong));
                R->rel_n = flint_realloc(R->rel_n, (size_t)R->crel * sizeof(slong));
                R->rel_c = flint_realloc(R->rel_c, (size_t)R->crel * sizeof(ulong*));
            }
            memcpy(R->rel_ex + R->nrel * nv, m, (size_t)nv * sizeof(ulong));
            R->rel_n[R->nrel] = na;
            R->rel_c[R->nrel] = flint_malloc((size_t)(na ? na : 1) * sizeof(ulong));
            memcpy(R->rel_c[R->nrel], lam, (size_t)na * sizeof(ulong));
            R->nrel++;
            continue;
        }
        if (na == D) { ok = 0; break; }                   /* rank > D: impossible */
        if (shape_only) {
            int pure = 1;
            for (slong w = 0; w + 1 < nv && pure; w++) pure = m[w] == 0;
            if (!pure) { *not_shape = 1; ok = 0; break; }
        }
        /* accept m: row normalised at its pivot; comb = (e_m - lam) / pivot */
        ulong inv = n_invmod(vr[pv], mod.n);
        _nmod_vec_scalar_mul_nmod(vr, vr, D, inv, mod);
        ulong* cb = comb + na * D;
        for (slong k = 0; k < na; k++) cb[k] = nmod_mul(nmod_neg(lam[k], mod), inv, mod);
        cb[na] = inv;
        piv[na] = pv;
        memcpy(vec + na * D, v, (size_t)D * sizeof(ulong));
        gfm_add(&R->stair, m);
        slong me = R->stair.n - 1;
        for (slong w = 0; w < nv; w++) {
            /* by index, not through m: gfm_add below may realloc cand.ex, and
             * m points into it (a stale m read freed memory -- a wrong
             * staircase, so a wrong or never-finishing Lex basis) */
            memcpy(e, cand.ex + best * nv, (size_t)nv * sizeof(ulong));
            e[w]++;
            if (gfm_find(&cand, e) >= 0) continue;
            slong k = gfm_add(&cand, e);
            if (k >= ccap) {
                slong nc = 2 * ccap;
                cpre = flint_realloc(cpre, (size_t)nc * sizeof(slong));
                cvar = flint_realloc(cvar, (size_t)nc * sizeof(slong));
                cdone = flint_realloc(cdone, (size_t)nc);
                memset(cdone + ccap, 0, (size_t)(nc - ccap));
                ccap = nc;
            }
            cpre[k] = me; cvar[k] = w;
        }
    }
    if (ok && R->stair.n != D) ok = 0;                    /* an unlucky prime */
    flint_free(e); flint_free(lam); flint_free(v); flint_free(piv);
    flint_free(comb); flint_free(row); flint_free(vec);
    flint_free(cdone); flint_free(cvar); flint_free(cpre);
    gfm_clear(&cand);
    if (!ok) gff_clear(R);
    return ok;
}

/* Two FGLM runs with the same staircase and the same leading monomials. */
static int gff_same_shape(const GfFglm* A, const GfFglm* B, slong nv) {
    if (A->stair.n != B->stair.n || A->nrel != B->nrel) return 0;
    if (memcmp(A->stair.ex, B->stair.ex, (size_t)(A->stair.n * nv) * sizeof(ulong))) return 0;
    if (memcmp(A->rel_ex, B->rel_ex, (size_t)(A->nrel * nv) * sizeof(ulong))) return 0;
    for (slong k = 0; k < A->nrel; k++) if (A->rel_n[k] != B->rel_n[k]) return 0;
    return 1;
}

/* The Lex basis of the zero-dimensional ideal whose reduced DRL basis is
 * Dg (idx[0..ng)), as primitive fmpz_mpoly in Dg's (DRL) context, ascending in
 * Lex.  1 on success with *out (nout) allocated; 0 declines. */
static int gf_fglm(Gf* Dg, const slong* idx, slong ng, fmpz_mpoly_struct** out, slong* nout) {
    slong nv = Dg->nv;
    GfMon S; gfm_init(&S, nv);
    if (!gf_staircase(Dg, idx, ng, &S, GF_FGLM_MAXD)) { gfm_clear(&S); return 0; }
    slong D = S.n;
    fmpz* num = _fmpz_vec_init(nv * D * D);
    fmpz* den = _fmpz_vec_init(nv * D);
    int ok = gf_mult_matrices(Dg, idx, ng, &S, num, &den[0]) && !Dg->expired;
    GF_TRACE("[fglm] D %ld mm ok %d\n", (long)D, ok);
    ulong* Mp = ok ? flint_malloc((size_t)(nv * D * D) * sizeof(ulong)) : NULL;
    GfFglm ref; int have = 0;
    memset(&ref, 0, sizeof ref);
    fmpz* crt = NULL; fmpz_t mod_prod; fmpz_init(mod_prod);
    fmpq* rec = NULL; int have_rec = 0, done = 0;
    slong ncoef = 0;
    ulong p = UWORD(1) << 62;
    for (slong it = 0; ok && !done && it < GF_FGLM_PRIMES; it++) {
        if (tc_deadline_passed()) { ok = 0; break; }
        p = n_nextprime(p, 1);
        nmod_t mod; nmod_init(&mod, p);
        int good = 1;
        for (slong k = 0; k < nv * D && good; k++) good = fmpz_fdiv_ui(den + k, p) != 0;
        if (!good) continue;
        for (slong k = 0; k < nv * D; k++) {
            ulong di = n_invmod(fmpz_fdiv_ui(den + k, p), p);
            fmpz* col = num + k * D;
            ulong* mc = Mp + k * D;
            for (slong r = 0; r < D; r++)
                mc[r] = fmpz_is_zero(col + r) ? 0 : nmod_mul(fmpz_fdiv_ui(col + r, p), di, mod);
        }
        GfFglm R;
        if (!gf_fglm_mod(Mp, NULL, NULL, nv, D, 0, mod, &R, 0, NULL)) continue;
        if (!have) {
            ref = R; have = 1;
            for (slong k = 0; k < ref.nrel; k++) ncoef += ref.rel_n[k];
            crt = _fmpz_vec_init(ncoef);
            rec = flint_malloc((size_t)(ncoef ? ncoef : 1) * sizeof(fmpq));
            for (slong k = 0; k < ncoef; k++) fmpq_init(rec + k);
            slong q = 0;
            for (slong k = 0; k < ref.nrel; k++)
                for (slong i = 0; i < ref.rel_n[k]; i++) fmpz_set_ui(crt + q++, ref.rel_c[k][i]);
            fmpz_set_ui(mod_prod, p);
            continue;
        }
        if (!gff_same_shape(&ref, &R, nv)) { GF_TRACE("[fglm] it %ld shape mismatch ref %ld/%ld new %ld/%ld\n", (long)it, (long)ref.stair.n, (long)ref.nrel, (long)R.stair.n, (long)R.nrel); gff_clear(&R); continue; }   /* unlucky */
        slong q = 0;
        for (slong k = 0; k < R.nrel; k++)
            for (slong i = 0; i < R.rel_n[k]; i++, q++)
                fmpz_CRT_ui(crt + q, crt + q, mod_prod, R.rel_c[k][i], p, 0);
        fmpz_mul_ui(mod_prod, mod_prod, p);
        gff_clear(&R);
        /* reconstruct; two equal reconstructions in a row are a candidate */
        int all = 1, same = have_rec;
        fmpq_t r; fmpq_init(r);
        for (slong k = 0; k < ncoef && all; k++) {
            all = fmpq_reconstruct_fmpz(r, crt + k, mod_prod);
            if (all && same && !fmpq_equal(r, rec + k)) same = 0;
            if (all) fmpq_set(rec + k, r);
        }
        fmpq_clear(r);
        have_rec = all;
        if (!all || !same) continue;
        /* the candidate, certified: each element in I, staircase size D */
        fmpz_mpoly_struct* B = flint_malloc((size_t)(ref.nrel ? ref.nrel : 1) * sizeof(fmpz_mpoly_struct));
        fmpq_mpoly_t Q; fmpq_mpoly_ctx_t QC; fmpq_mpoly_ctx_init(QC, nv, ORD_LEX);
        fmpq_mpoly_init(Q, QC);
        int cert = ref.stair.n == D;
        GF_TRACE("[fglm] candidate at it %ld, stair %ld D %ld\n", (long)it, (long)ref.stair.n, (long)D);
        slong q2 = 0, nb = 0;
        for (slong k = 0; k < ref.nrel; k++) {
            /* LM - sum c s over Q, primitive over Z, in the DRL context */
            fmpq_mpoly_zero(Q, QC);
            {
                fmpq_t one; fmpq_init(one); fmpq_one(one);
                fmpq_mpoly_set_coeff_fmpq_ui(Q, one, ref.rel_ex + k * nv, QC);
                fmpq_clear(one);
            }
            for (slong i = 0; i < ref.rel_n[k]; i++, q2++) {
                if (fmpq_is_zero(rec + q2)) continue;
                fmpq_t neg; fmpq_init(neg); fmpq_neg(neg, rec + q2);
                fmpq_mpoly_t T; fmpq_mpoly_init(T, QC);
                fmpq_mpoly_set_coeff_fmpq_ui(T, neg, ref.stair.ex + i * nv, QC);
                fmpq_mpoly_add(Q, Q, T, QC);
                fmpq_mpoly_clear(T, QC); fmpq_clear(neg);
            }
            fmpz_mpoly_init(B + nb, Dg->Z);
            /* Q = content * zpoly; take the integer polynomial and move it to
             * the DRL context term by term */
            ulong* te = Dg->tmp;
            for (slong t = 0; t < Q->zpoly->length; t++) {
                fmpz_mpoly_get_term_exp_ui(te, Q->zpoly, t, QC->zctx);
                fmpz_mpoly_push_term_fmpz_ui(B + nb, Q->zpoly->coeffs + t, te, Dg->Z);
            }
            fmpz_mpoly_sort_terms(B + nb, Dg->Z);
            fmpz_mpoly_combine_like_terms(B + nb, Dg->Z);
            nb++;
        }
        for (slong k = 0; k < nb && cert; k++) {
            fmpz_mpoly_t h; fmpz_mpoly_init(h, Dg->Z);
            fmpz_mpoly_set(h, B + k, Dg->Z);
            gf_reduce_z(Dg, h, -1, 1, NULL);
            cert = !Dg->expired && fmpz_mpoly_is_zero(h, Dg->Z);
            fmpz_mpoly_clear(h, Dg->Z);
        }
        fmpq_mpoly_clear(Q, QC); fmpq_mpoly_ctx_clear(QC);
        if (Dg->expired) ok = 0;
        if (cert) {
            /* primitive with a positive leading coefficient in Lex: the Lex
             * leading term is the relation's LM, coefficient positive after
             * clearing (Q's content carried the sign) */
            for (slong k = 0; k < nb; k++) {
                fmpz_t c; fmpz_init(c);
                _fmpz_vec_content(c, B[k].coeffs, B[k].length);
                /* the sign of the LM's coefficient decides */
                slong t0 = -1;
                ulong* te = Dg->tmp;
                for (slong t = 0; t < B[k].length && t0 < 0; t++) {
                    fmpz_mpoly_get_term_exp_ui(te, B + k, t, Dg->Z);
                    if (memcmp(te, ref.rel_ex + k * nv, (size_t)nv * sizeof(ulong)) == 0) t0 = t;
                }
                if (t0 >= 0 && fmpz_sgn(B[k].coeffs + t0) < 0) fmpz_neg(c, c);
                if (!fmpz_is_one(c)) fmpz_mpoly_scalar_divexact_fmpz(B + k, B + k, c, Dg->Z);
                fmpz_clear(c);
            }
            *out = B; *nout = nb; done = 1;
        } else {
            for (slong k = 0; k < nb; k++) fmpz_mpoly_clear(B + k, Dg->Z);
            flint_free(B);
        }
    }
    if (have) gff_clear(&ref);
    if (crt) _fmpz_vec_clear(crt, ncoef);
    if (rec) { for (slong k = 0; k < ncoef; k++) fmpq_clear(rec + k); flint_free(rec); }
    fmpz_clear(mod_prod);
    flint_free(Mp);
    _fmpz_vec_clear(num, nv * D * D);
    _fmpz_vec_clear(den, nv * D);
    gfm_clear(&S);
    return done;
}

/* ------------------------------------------------------------------ */
/*  Lex over Q, zero-dimensional, shape position: modular throughout   */
/* ------------------------------------------------------------------ */

/* The exact route above pays for three things the answer does not need: the
 * DRL basis over Q (fraction-free, its coefficients grow), multiplication
 * matrices over Q that every prime must reduce, and a CRT on the Lex basis
 * coefficients themselves.  In shape position -- the reduced Lex basis is
 *
 *      h(w),  x_i - g_i(w)  (i < n-1),     w the last variable, deg h = D,
 *
 * the generic case for a zero-dimensional ideal -- the g_i are roughly D
 * times the size of h (a dense system of 4 quadrics with 6-digit coefficients:
 * h has 644-bit coefficients, the g_i 7950-bit ones; 257 primes).  Their
 * rational univariate representation q_i = g_i h' mod h is the size of h, so
 *
 *  1. per 62-bit prime p: the DRL basis of F mod p (no growth), its
 *     multiplication matrices mod p, FGLM mod p; the image has to be in shape
 *     position with h squarefree mod p, and q_i = g_i h' mod h;
 *  2. h and the q_i by CRT and rational reconstruction (the first failing
 *     coefficient is retried alone each prime; a full candidate must match
 *     the next prime's image before it is tried);
 *  3. over Q: g_i = q_i (h')^-1 mod h;
 *  4. CERTIFIED, exactly:
 *     (a) G = {h, x_i - g_i} is a reduced Lex Groebner basis: its leading
 *         monomials w^D, x_i are pairwise coprime (product criterion) and
 *         deg g_i < D;
 *     (b) F lies in <G>:  h'^d f(q_1/h', ..., w) = 0 mod h  for every input f
 *         (d its degree in x_1..x_{n-1}; h' is a unit mod h);
 *     (c) dim Q[X]/<F> <= D: for the homogenisation F^h (integer
 *         coefficients) the Hilbert function of Q[X,t]/<F^h> is at most that
 *         of F_p[X,t]/<F^h mod p> in every degree (a Macaulay matrix's rank
 *         can only drop mod p), and it bounds the affine Hilbert function of
 *         <F>.  The DRL basis of F^h mod p (t last) is computed once: when its
 *         t-free leading monomials hold a pure power of every x_v (no
 *         solutions at infinity mod p), that Hilbert function is eventually
 *         the number D_p of standard monomials of its leading monomials at
 *         t = 1.  D_p = D is required.
 *     Then <F> is in <G>, both quotients have dimension D, so <F> = <G>, and
 *     G is THE reduced Lex basis -- identical to what the exact route returns.
 *
 * Declines (the exact routes run) when the ideal is not zero-dimensional mod
 * the first primes, not in shape position, h is not squarefree, (c) fails
 * (solutions at infinity, as for cyclic-n), or no certified candidate appears
 * within GF_FGLM_PRIMES primes. */

/* Load the integer polynomials Fz[0..n) (context Zc, nv variables) into the
 * GF(p) engine G and run it to the reduced basis, as gf_engine.  With homog,
 * G has nv + 1 variables and each f is homogenised by the last one. */
static int gf_engine_from_z(Gf* G, const fmpz_mpoly_struct* Fz, slong n, const fmpz_mpoly_ctx_struct* Zc,
                            int homog, slong** idx, slong* nr, int* timed_out) {
    slong nv = Zc->minfo->nvars;
    ulong p = G->M->mod.n;
    int ph = gbp_switch(GBP_CONV);
    ulong* ex = flint_malloc((size_t)(nv + 1) * sizeof(ulong));
    nmod_mpoly_struct* in = flint_malloc((size_t)(n ? n : 1) * sizeof(nmod_mpoly_struct));
    for (slong i = 0; i < n; i++) {
        const fmpz_mpoly_struct* f = Fz + i;
        slong d = fmpz_mpoly_total_degree_si(f, Zc);
        nmod_mpoly_struct* h = in + i;
        nmod_mpoly_init(h, G->M);
        for (slong t = 0; t < f->length; t++) {
            ulong c = fmpz_fdiv_ui(f->coeffs + t, p);
            if (!c) continue;
            fmpz_mpoly_get_term_exp_ui(ex, f, t, Zc);
            if (homog) {
                ulong s = 0;
                for (slong v = 0; v < nv; v++) s += ex[v];
                ex[nv] = (ulong)d - s;
            }
            nmod_mpoly_push_term_ui_ui(h, c, ex, G->M);
        }
        nmod_mpoly_sort_terms(h, G->M);
        nmod_mpoly_combine_like_terms(h, G->M);
    }
    flint_free(ex);
    gbp_switch(ph);
    return gf_engine_mod_polys(G, in, n, idx, nr, timed_out);
}

/* The number of standard monomials of the monomial ideal generated by the
 * nl exponent vectors lms[k * stride + 0..nv), or -1 when it is not
 * zero-dimensional or the count exceeds maxd. */
static slong gf_count_standard(const ulong* lms, slong nl, slong stride, slong nv, slong maxd) {
    for (slong i = 0; i < nl; i++) {                      /* 1 in the ideal: none */
        slong v = 0;
        while (v < nv && lms[i * stride + v] == 0) v++;
        if (v == nv) return 0;
    }
    for (slong v = 0; v < nv; v++) {                      /* a pure power per variable */
        int pure = 0;
        for (slong i = 0; i < nl && !pure; i++) {
            const ulong* l = lms + i * stride;
            pure = l[v] > 0;
            for (slong w = 0; w < nv && pure; w++) if (w != v && l[w]) pure = 0;
        }
        if (!pure) return -1;
    }
    GfMon S; gfm_init(&S, nv);
    ulong* e = flint_calloc((size_t)nv, sizeof(ulong));
    gfm_add(&S, e);
    slong res = 0;
    for (slong i = 0; i < S.n && res >= 0; i++) {
        for (slong v = 0; v < nv; v++) {
            memcpy(e, S.ex + i * nv, (size_t)nv * sizeof(ulong));
            e[v]++;
            int div = 0;
            for (slong k = 0; k < nl && !div; k++) div = gf_divides(lms + k * stride, e, nv);
            if (div || gfm_find(&S, e) >= 0) continue;
            gfm_add(&S, e);
            if (S.n > maxd) { res = -1; break; }
        }
    }
    if (res >= 0) res = S.n;
    flint_free(e); gfm_clear(&S);
    return res;
}

/* Certificate (c): the number of solutions mod p, counted by the DRL basis of
 * the homogenised system, when there are none at infinity; else -1. */
static slong gf_homog_count(const fmpz_mpoly_struct* Fz, slong n, const fmpz_mpoly_ctx_struct* Zc,
                            ulong p, slong maxd, int* timed_out) {
    slong nv = Zc->minfo->nvars;
    Gf H; gf_init(&H, 1, p, nv + 1, ORD_DEGREVLEX);
    slong* idx = NULL; slong nr = 0, res = -1;
    if (gf_engine_from_z(&H, Fz, n, Zc, 1, &idx, &nr, timed_out)) {
        /* the t-free leading monomials must be zero-dimensional in x ... */
        ulong* L0 = flint_malloc((size_t)((nr ? nr : 1) * (nv + 1)) * sizeof(ulong));
        slong n0 = 0;
        for (slong i = 0; i < nr; i++)
            if (H.lm[idx[i] * (nv + 1) + nv] == 0)
                memcpy(L0 + (n0++) * (nv + 1), H.lm + idx[i] * (nv + 1), (size_t)(nv + 1) * sizeof(ulong));
        if (gf_count_standard(L0, n0, nv + 1, nv, maxd) >= 0) {
            /* ... then the count is that of all leading monomials at t = 1 */
            ulong* L = flint_malloc((size_t)((nr ? nr : 1) * (nv + 1)) * sizeof(ulong));
            for (slong i = 0; i < nr; i++) memcpy(L + i * (nv + 1), H.lm + idx[i] * (nv + 1), (size_t)(nv + 1) * sizeof(ulong));
            res = gf_count_standard(L, nr, nv + 1, nv, maxd);
            flint_free(L);
        }
        flint_free(L0);
    }
    flint_free(idx);
    gf_clear(&H);
    return res;
}


/* Are u, M u, ..., M^(D-1) u independent, u the unit vector of the
 * standard monomial 1 (index 0) and M the D x D matrix (column c at M + c D;
 * or sparse, src / NF as gf_matvec)? */
static int gf_krylov_full(const ulong* M, const slong* src, const ulong* NF, slong D, nmod_t mod) {
    ulong* rows = flint_malloc((size_t)(D * D) * sizeof(ulong));
    slong* piv = flint_malloc((size_t)D * sizeof(slong));
    ulong* u = flint_calloc((size_t)D, sizeof(ulong));
    ulong* nu = flint_malloc((size_t)D * sizeof(ulong));
    u[0] = 1;
    int ok = 1;
    for (slong k = 0; k < D && ok; k++) {
        ulong* r = rows + k * D;
        memcpy(r, u, (size_t)D * sizeof(ulong));
        for (slong t = 0; t < k; t++) {
            ulong a = r[piv[t]];
            if (a) _nmod_vec_scalar_addmul_nmod(r, rows + t * D, D, nmod_neg(a, mod), mod);
        }
        slong pv = -1;
        for (slong i = 0; i < D && pv < 0; i++) if (r[i]) pv = i;
        if (pv < 0) { ok = 0; break; }
        _nmod_vec_scalar_mul_nmod(r, r, D, n_invmod(r[pv], mod.n), mod);
        piv[k] = pv;
        gf_matvec(nu, M, src, NF, u, D, mod);
        memcpy(u, nu, (size_t)D * sizeof(ulong));
    }
    flint_free(rows); flint_free(piv); flint_free(u); flint_free(nu);
    return ok;
}

static int gf_fglm_mod_drl(Gf* G, const slong* idx, slong ng, const GfMon* S, GfFglm* R,
                           int shape_only, int krylov, int* not_shape);

/* One prime: the shape-position image  vals[0..D) = the coefficients of
 * h - w^D (h monic), vals[(1 + i) D + j] = coefficient j of q_i = g_i h' mod h
 * for the variables i = 0..nv-2.  Returns D, 0 when the prime is unusable
 * (a denominator, an unlucky staircase, h not squarefree mod p), -1 when the
 * ideal mod p is not zero-dimensional or not in shape position, -2 when the
 * deadline passed. */
static slong gf_shape_image(const fmpz_mpoly_struct* Fz, slong n, const fmpz_mpoly_ctx_struct* Zc,
                            ulong p, ulong** vals_out) {
    slong nv = Zc->minfo->nvars;
    Gf G; gf_init(&G, 1, p, nv, ORD_DEGREVLEX);
    slong* idx = NULL; slong ng = 0; int to = 0;
    slong res = -1;
    int ph = -1;
    *vals_out = NULL;
    int eok = gf_engine_from_z(&G, Fz, n, Zc, 0, &idx, &ng, &to);
    if (!eok) {
        res = to ? -2 : 0;
        goto done;
    }
    for (slong i = 0; i < ng; i++) if (gf_is_unit(&G, idx[i])) { res = -1; goto done; }
    ph = gbp_switch(GBP_FGLM);
    {
        GfMon S; gfm_init(&S, nv);
        if (!gf_staircase(&G, idx, ng, &S, gf_fglm_mod_maxd(nv))) { gfm_clear(&S); res = -1; goto done; }
        slong D = S.n;
        GfFglm R;
        /* shape position needs 1, w, ..., w^(D-1) independent mod I: the
         * sparse path proves it, and on its decline the Krylov test on M_w
         * declines a non-shape ideal before the dense FGLM */
        int nsh = 0;
        int ok = gf_fglm_mod_drl(&G, idx, ng, &S, &R, 1, 1, &nsh);
        gfm_clear(&S);
        if (ok < 0) { res = -2; goto done; }
        if (nsh) { res = -1; goto done; }
        if (!ok) { res = 0; goto done; }
        /* shape position: staircase 1, w, ..., w^(D-1); relations w^D, x_i */
        int shape = R.stair.n == D && R.nrel == nv;
        for (slong j = 0; j < R.stair.n && shape; j++)
            for (slong v = 0; v < nv && shape; v++)
                shape = R.stair.ex[j * nv + v] == (v == nv - 1 ? (ulong)j : 0);
        slong* relof = flint_malloc((size_t)nv * sizeof(slong));   /* variable -> relation */
        for (slong v = 0; v < nv; v++) relof[v] = -1;
        for (slong k = 0; k < R.nrel && shape; k++) {
            const ulong* l = R.rel_ex + k * nv;
            slong var = -1, deg = 0, nz = 0;
            for (slong v = 0; v < nv; v++) if (l[v]) { var = v; deg = (slong)l[v]; nz++; }
            shape = nz == 1 && R.rel_n[k] == D &&
                    (var == nv - 1 ? deg == D : deg == 1) && relof[var] < 0;
            if (shape) relof[var] = k;
        }
        if (!shape) { flint_free(relof); gff_clear(&R); res = -1; goto done; }
        nmod_poly_t h, dh, inv, g, q;
        nmod_poly_init(h, p); nmod_poly_init(dh, p); nmod_poly_init(inv, p);
        nmod_poly_init(g, p); nmod_poly_init(q, p);
        const ulong* hc = R.rel_c[relof[nv - 1]];             /* w^D = sum c_j w^j */
        for (slong j = 0; j < D; j++) nmod_poly_set_coeff_ui(h, j, nmod_neg(hc[j], G.M->mod));
        nmod_poly_set_coeff_ui(h, D, 1);
        nmod_poly_derivative(dh, h);
        if (!nmod_poly_invmod(inv, dh, h) && D > 0) res = 0;   /* h not squarefree mod p */
        else {
            ulong* vals = flint_calloc((size_t)(nv * D > 0 ? nv * D : 1), sizeof(ulong));
            for (slong j = 0; j < D; j++) vals[j] = nmod_neg(hc[j], G.M->mod);
            for (slong i = 0; i + 1 < nv; i++) {
                const ulong* gc = R.rel_c[relof[i]];           /* x_i = g_i(w) */
                nmod_poly_zero(g);
                for (slong j = 0; j < D; j++) nmod_poly_set_coeff_ui(g, j, gc[j]);
                nmod_poly_mulmod(q, g, dh, h);
                for (slong j = 0; j < D; j++) vals[(1 + i) * D + j] = nmod_poly_get_coeff_ui(q, j);
            }
            *vals_out = vals;
            res = D;
        }
        nmod_poly_clear(h); nmod_poly_clear(dh); nmod_poly_clear(inv);
        nmod_poly_clear(g); nmod_poly_clear(q);
        flint_free(relof);
        gff_clear(&R);
    }
done:
    if (ph >= 0) gbp_switch(ph);
    flint_free(idx);
    gf_clear(&G);
    return res;
}

/* Certificate (b), over Z.  With h = H / lc(H) (H primitive) and
 * q_i = Q_i / c_i, the substitution is x_i = q_i / h' = A_i / B with the
 * common denominator B = C H' (C = lcm c_i) and A_i = lc(H) (C / c_i) Q_i; B
 * is a unit mod H (H is squarefree: checked by the caller).  So f lies in <G>
 * exactly when H divides
 *      P = sum_terms coef prod_i A_i^(a_i) B^(d - |a|) w^b,
 * d the degree of f in x_0..x_{n-2} -- an integer polynomial of degree about
 * d D, with no reduction mod H and no rational arithmetic on the way (the
 * residues mod h are D times the size of h: why this is not done in
 * Q[w]/h). */
static int gf_shape_contains(const fmpz_mpoly_struct* Fz, slong n, const fmpz_mpoly_ctx_struct* Zc,
                             const fmpz_poly_struct* H, const fmpz_poly_struct* A,
                             const fmpz_poly_struct* B) {
    slong nv = Zc->minfo->nvars, nx = nv - 1;
    ulong* ex = flint_malloc((size_t)nv * sizeof(ulong));
    slong* emax = flint_calloc((size_t)(nx ? nx : 1), sizeof(slong));
    slong dmax = 0;
    for (slong i = 0; i < n; i++)
        for (slong k = 0; k < Fz[i].length; k++) {
            fmpz_mpoly_get_term_exp_ui(ex, Fz + i, k, Zc);
            slong s = 0;
            for (slong v = 0; v < nx; v++) { s += (slong)ex[v]; if ((slong)ex[v] > emax[v]) emax[v] = (slong)ex[v]; }
            if (s > dmax) dmax = s;
        }
    /* powers: Ap[v][e] = A_v^e (e <= emax[v]), Bp[e] = B^e (e <= dmax) */
    fmpz_poly_struct** Ap = flint_malloc((size_t)(nx ? nx : 1) * sizeof(fmpz_poly_struct*));
    for (slong v = 0; v < nx; v++) {
        Ap[v] = flint_malloc((size_t)(emax[v] + 1) * sizeof(fmpz_poly_struct));
        for (slong e = 0; e <= emax[v]; e++) {
            fmpz_poly_init(Ap[v] + e);
            if (e == 0) fmpz_poly_one(Ap[v]);
            else fmpz_poly_mul(Ap[v] + e, Ap[v] + e - 1, A + v);
        }
    }
    fmpz_poly_struct* Bp = flint_malloc((size_t)(dmax + 1) * sizeof(fmpz_poly_struct));
    for (slong e = 0; e <= dmax; e++) {
        fmpz_poly_init(Bp + e);
        if (e == 0) fmpz_poly_one(Bp);
        else fmpz_poly_mul(Bp + e, Bp + e - 1, B);
    }
    fmpz_poly_t P, t, Q, fw; fmpz_poly_init(P); fmpz_poly_init(t); fmpz_poly_init(Q); fmpz_poly_init(fw);
    ulong* ex2 = flint_malloc((size_t)nv * sizeof(ulong));
    int ok = 1;
    for (slong i = 0; i < n && ok; i++) {
        const fmpz_mpoly_struct* f = Fz + i;
        slong d = 0;
        for (slong k = 0; k < f->length; k++) {
            fmpz_mpoly_get_term_exp_ui(ex, f, k, Zc);
            slong s = 0;
            for (slong v = 0; v < nx; v++) s += (slong)ex[v];
            if (s > d) d = s;
        }
        /* the terms grouped by their x-part: one product per x-monomial,
         * times its coefficient polynomial in w */
        fmpz_poly_zero(P);
        char* used = flint_calloc((size_t)(f->length ? f->length : 1), 1);
        for (slong k = 0; k < f->length && ok; k++) {
            if (used[k]) continue;
            if (tc_deadline_passed()) { ok = 0; break; }
            fmpz_mpoly_get_term_exp_ui(ex, f, k, Zc);
            fmpz_poly_zero(fw);
            for (slong j = k; j < f->length; j++) {
                if (used[j]) continue;
                fmpz_mpoly_get_term_exp_ui(ex2, f, j, Zc);
                if (memcmp(ex, ex2, (size_t)nx * sizeof(ulong))) continue;
                used[j] = 1;
                fmpz_poly_set_coeff_fmpz(fw, (slong)ex2[nv - 1], f->coeffs + j);
            }
            slong s = 0;
            fmpz_poly_set(t, fw);
            for (slong v = 0; v < nx; v++)
                if (ex[v]) { fmpz_poly_mul(t, t, Ap[v] + ex[v]); s += (slong)ex[v]; }
            if (d > s) fmpz_poly_mul(t, t, Bp + (d - s));
            fmpz_poly_add(P, P, t);
        }
        flint_free(used);
        if (ok) ok = fmpz_poly_is_zero(P) || fmpz_poly_divides(Q, P, H);
    }
    fmpz_poly_clear(P); fmpz_poly_clear(t); fmpz_poly_clear(Q); fmpz_poly_clear(fw);
    flint_free(ex2);
    for (slong v = 0; v < nx; v++) {
        for (slong e = 0; e <= emax[v]; e++) fmpz_poly_clear(Ap[v] + e);
        flint_free(Ap[v]);
    }
    for (slong e = 0; e <= dmax; e++) fmpz_poly_clear(Bp + e);
    flint_free(Ap); flint_free(Bp); flint_free(emax); flint_free(ex);
    return ok;
}

#define GF_QUOT_PRIMES 4096

/* The quotients' images and CRT on worker threads. */
typedef struct {
    const fmpz_poly_struct* A; slong na; const fmpz_poly_struct* B; const fmpz_poly_struct* H;
    slong D, L; const ulong* primes; ulong* res; char* good;
} GfQuotJob;

static void gf_quot_img_task(void* vctx, int64_t lo, int64_t hi, int chunk) {
    (void)chunk;
    GfQuotJob* J = vctx;
    for (int64_t i = lo; i < hi; i++) {
        ulong p = J->primes[i];
        nmod_poly_t Hp, Bp, Tp, Ap;
        nmod_poly_init(Hp, p); nmod_poly_init(Bp, p); nmod_poly_init(Tp, p); nmod_poly_init(Ap, p);
        fmpz_poly_get_nmod_poly(Hp, J->H);
        fmpz_poly_get_nmod_poly(Bp, J->B);
        if (nmod_poly_invmod(Tp, Bp, Hp)) {
            for (slong k = 0; k < J->na; k++) {
                fmpz_poly_get_nmod_poly(Ap, J->A + k);
                nmod_poly_mulmod(Ap, Ap, Tp, Hp);
                for (slong j = 0; j < J->D; j++) J->res[i * J->L + k * J->D + j] = nmod_poly_get_coeff_ui(Ap, j);
            }
            J->good[i] = 1;
        }
        nmod_poly_clear(Hp); nmod_poly_clear(Bp); nmod_poly_clear(Tp); nmod_poly_clear(Ap);
    }
}

typedef struct {
    const fmpz_comb_struct* comb; const ulong* res; fmpz* crt; slong np, L;
} GfCrtJob;

static void gf_quot_crt_task(void* vctx, int64_t lo, int64_t hi, int chunk) {
    (void)chunk;
    GfCrtJob* J = vctx;
    fmpz_comb_temp_t ct; fmpz_comb_temp_init(ct, J->comb);
    ulong* col = flint_malloc((size_t)J->np * sizeof(ulong));
    for (int64_t c = lo; c < hi; c++) {
        for (slong i = 0; i < J->np; i++) col[i] = J->res[i * J->L + c];
        fmpz_multi_CRT_ui(J->crt + c, col, J->comb, ct, 0);
    }
    flint_free(col);
    fmpz_comb_temp_clear(ct);
}

/* One candidate from the residues: g_k = N / d with the running common
 * denominator, then exactly verified (H | N B - d A_k).  1 when every g_k
 * passed. */
static int gf_quot_candidate(fmpq_poly_struct* g, const fmpz_poly_struct* A, slong na,
                             const fmpz_poly_struct* B, const fmpz_poly_struct* H,
                             const fmpz* crt, slong D, const fmpz_t M) {
    fmpz_poly_t N, X, Q; fmpz_poly_init(N); fmpz_poly_init(X); fmpz_poly_init(Q);
    fmpz_t d, v, half, gq, m; fmpz_init(d); fmpz_init(v); fmpz_init(half); fmpz_init(gq); fmpz_init(m);
    fmpq_t r; fmpq_init(r);
    fmpz_fdiv_q_2exp(half, M, 1);
    int all = 1;
    fmpz_one(d);                     /* shared across the g_k: usually one denominator */
    for (slong k = 0; k < na && all; k++) {
        fmpz_poly_zero(N);
        for (slong j = 0; j < D && all; j++) {
            const fmpz* x = crt + k * D + j;
            if (fmpz_is_zero(x)) continue;
            /* the symmetric residue of d x is the numerator when it lies
             * inside the reconstruction bound |n|, d < sqrt(M / 2), where
             * the reconstruction is unique */
            fmpz_mul(v, x, d);
            fmpz_mod(v, v, M);
            if (fmpz_cmp(v, half) > 0) fmpz_sub(v, v, M);
            flint_bitcnt_t bv = fmpz_bits(v), bd = fmpz_bits(d);
            if (2 * (bv > bd ? bv : bd) + 2 < fmpz_bits(M)) { fmpz_poly_set_coeff_fmpz(N, j, v); continue; }
            if (!fmpq_reconstruct_fmpz(r, x, M)) { all = 0; break; }
            /* d <- lcm(d, den r), N rescaled */
            fmpz_gcd(gq, d, fmpq_denref(r));
            fmpz_divexact(m, fmpq_denref(r), gq);
            fmpz_poly_scalar_mul_fmpz(N, N, m);
            fmpz_mul(d, d, m);
            fmpz_divexact(m, d, fmpq_denref(r));
            fmpz_mul(v, fmpq_numref(r), m);
            fmpz_poly_set_coeff_fmpz(N, j, v);
        }
        if (all) {
            /* exact: H | N B - d A_k */
            fmpz_poly_mul(X, N, B);
            fmpz_poly_scalar_submul_fmpz(X, A + k, d);
            all = fmpz_poly_is_zero(X) || fmpz_poly_divides(Q, X, H);
        }
        if (all) {
            fmpq_poly_set_fmpz_poly(g + k, N);
            fmpq_poly_scalar_div_fmpz(g + k, g + k, d);
        }
    }
    fmpq_clear(r);
    fmpz_clear(d); fmpz_clear(v); fmpz_clear(half); fmpz_clear(gq); fmpz_clear(m);
    fmpz_poly_clear(N); fmpz_poly_clear(X); fmpz_poly_clear(Q);
    return all;
}

/* g_k = A_k / B mod H over Q (k < na), for H primitive and B a unit mod H.
 * The g_k are about D times the size of H, A, B, which makes the extended
 * gcd over Z slow (its cofactor carries the resultant, twice that size again)
 * and p-adic lifting slow too (every step is a division with remainder at
 * the full precision).  Their images are cheap instead: per 62-bit prime one
 * inverse of B mod (H, p) and one product, O(D^2).  So the images are
 * collected for a batch of primes -- sized from the expected D times the
 * inputs' size, doubled while it is short -- combined by one subproduct-tree
 * CRT per coefficient (fmpz_multi_CRT_ui), and rationally reconstructed with a
 * running common denominator (the g_k share theirs: one reconstruction
 * usually serves all coefficients).  Each candidate is VERIFIED exactly --
 * H divides N B - d A_k for g_k = N / d -- before it is accepted.  An inverse
 * mod p also proves B a unit mod H over Q (res(H, B) is nonzero mod p).
 * Returns 1 with g set, 0 to decline (no certified answer within the prime
 * budget, or the deadline). */
static int gf_quotients(fmpq_poly_struct* g, const fmpz_poly_struct* A, slong na,
                        const fmpz_poly_struct* B, const fmpz_poly_struct* H) {
    slong D = fmpz_poly_degree(H);
    if (D < 1 || na < 1) return 0;
    const fmpz* lc = H->coeffs + D;
    slong L = na * D;
    /* the expected size of the g_k, numerator and denominator */
    flint_bitcnt_t hb = (flint_bitcnt_t)FLINT_ABS(fmpz_poly_max_bits(H));
    flint_bitcnt_t bb = (flint_bitcnt_t)FLINT_ABS(fmpz_poly_max_bits(B));
    for (slong k = 0; k < na; k++) {
        flint_bitcnt_t ab = (flint_bitcnt_t)FLINT_ABS(fmpz_poly_max_bits(A + k));
        if (ab > bb) bb = ab;
    }
    slong want = (slong)((2 * (flint_bitcnt_t)D * (hb > bb ? hb : bb)) / 61 / 2) + 4;
    if (want > GF_QUOT_PRIMES) want = GF_QUOT_PRIMES;
    slong cap = GF_QUOT_PRIMES, rcap = 0, np = 0, nfail = 0;
    ulong* primes = NULL;
    ulong* res = NULL;                                  /* res[i L + c]: prime i, coefficient c */
    fmpz* crt = _fmpz_vec_init(L);
    ulong p = UWORD(1) << 62;
    int ok = 0;
    while (!ok && np < cap) {
        /* images up to `want` primes */
        if (want > rcap) {
            rcap = want;
            primes = flint_realloc(primes, (size_t)rcap * sizeof(ulong));
            res = flint_realloc(res, (size_t)rcap * (size_t)L * sizeof(ulong));
        }
        /* the images of the next primes, on worker threads */
        {
            if (tc_deadline_passed()) goto out;
            slong m = 0;
            while (np + m < want) {
                p = n_nextprime(p, 1);
                if (fmpz_fdiv_ui(lc, p) == 0) continue;
                primes[np + m++] = p;
            }
            GfQuotJob J;
            J.A = A; J.na = na; J.B = B; J.H = H; J.D = D; J.L = L;
            J.primes = primes + np; J.res = res + np * L;
            J.good = flint_calloc((size_t)(m ? m : 1), 1);
            mp_parallel_for(gf_quot_img_task, &J, m, m > 4 ? 1e12 : 0.0);
            /* compact: a prime with res(H, B) = 0 mod p is dropped */
            slong w = np;
            for (slong i = 0; i < m; i++) {
                if (!J.good[i]) { nfail++; continue; }
                if (w != np + i) {
                    primes[w] = primes[np + i];
                    memmove(res + w * L, res + (np + i) * L, (size_t)L * sizeof(ulong));
                }
                w++;
            }
            flint_free(J.good);
            np = w;
            if (np == 0 && nfail >= 8) goto out;
        }
        if (np == 0) { want = 8; continue; }
        /* one CRT per coefficient over all np primes, on worker threads; the
         * CRT and the candidate are single long FLINT computations, so the
         * deadline is polled before each (a run past the grace period is
         * unwound by the backstop wherever it is, leaking what it holds) */
        if (tc_deadline_passed()) goto out;
        fmpz_comb_t comb;
        fmpz_comb_init(comb, primes, np);
        {
            GfCrtJob J;
            J.comb = comb; J.res = res; J.crt = crt; J.np = np; J.L = L;
            mp_parallel_for(gf_quot_crt_task, &J, L, (double)L * (double)np * (double)np > 1e7 ? 1e12 : 0.0);
        }
        if (tc_deadline_passed()) { fmpz_comb_clear(comb); goto out; }
        fmpz_t M; fmpz_init_set_ui(M, 1);
        for (slong i = 0; i < np; i++) fmpz_mul_ui(M, M, primes[i]);
        double qc0 = GF_CLOCK();
        ok = gf_quot_candidate(g, A, na, B, H, crt, D, M);
        GF_TRACE("[quot] np %ld bits %ld (est %ld) ok %d candidate %.2f ms\n", (long)np, (long)fmpz_bits(M), (long)(2 * D * (hb > bb ? hb : bb)), ok, 1000*(GF_CLOCK()-qc0)); (void)qc0;
        fmpz_clear(M);
        fmpz_comb_clear(comb);
        want = 2 * np;
        if (want > cap) want = cap;
    }
out:
    _fmpz_vec_clear(crt, L);
    flint_free(res); flint_free(primes);
    return ok;
}

/* A GBPoly of  a x_var - B(w)  (var < 0: B(w) alone), from the integer
 * numerator B and the positive integer a, shaped like `like`. */
static GBPoly* gf_shape_gbpoly(slong var, const fmpz_t a, const fmpz* B, slong lenB, const GBPoly* like) {
    slong nv = like->n_vars;
    GBPoly* r = gb_poly_new(like->n_vars, like->order, like->elim_pivot);
    if (like->wmat) gb_poly_set_wmat(r, like->wmat);
    int* ie = calloc((size_t)nv, sizeof(int));
    mpq_t c; mpq_init(c);
    gb_poly_reserve(r, (size_t)lenB + 1);
    if (var >= 0) {
        fmpz_get_mpz(mpq_numref(c), a); mpz_set_ui(mpq_denref(c), 1);
        ie[var] = 1;
        gb_poly_push_term(r, ie, c);
        ie[var] = 0;
    }
    for (slong j = lenB - 1; j >= 0; j--) {
        if (fmpz_is_zero(B + j)) continue;
        fmpz_get_mpz(mpq_numref(c), B + j); mpz_set_ui(mpq_denref(c), 1);
        if (var >= 0) mpz_neg(mpq_numref(c), mpq_numref(c));
        ie[nv - 1] = (int)j;
        gb_poly_push_term(r, ie, c);
    }
    mpq_clear(c); free(ie);
    gb_poly_normalize(r);
    return r;
}

/* The driver.  1 with *out set (the reduced Lex basis, ascending), 0 to
 * decline; *timed_out when the deadline passed (nothing is held). */
static double sh_img; static long sh_np;
static int gf_shape_on = 1;
static long gf_shape_hits = 0;
long gb_flint_shape_route(int on) { gf_shape_on = on; return gf_shape_hits; }

static int gf_lex_shape(GBPoly* const* F, size_t nF, const GBPoly* f0, GBPoly*** out, size_t* out_n,
                        int* timed_out) {
    slong nv = f0->n_vars;
    *timed_out = 0;
    if (!gf_shape_on || getenv("MATHILDA_GB_SHAPE_OFF")) return 0;
    sh_img = 0; sh_np = 0;
    int sph = gbp_switch(GBP_Q_OTHER);
    /* the inputs over Z, primitive */
    Gf Zg; gf_init(&Zg, 0, 0, nv, ORD_DEGREVLEX);
    fmpz_mpoly_struct* Fz = flint_malloc((size_t)(nF ? nF : 1) * sizeof(fmpz_mpoly_struct));
    slong n = 0;
    for (size_t i = 0; i < nF; i++) {
        if (!F[i]->n_terms) continue;
        fmpz_mpoly_init(Fz + n, Zg.Z);
        gf_from_gbpoly(&Zg, Fz + n, F[i], 0);
        gf_normalise(&Zg, Fz + n);
        n++;
    }
    int done = 0;
    slong D = -1, L = 0, Lalloc = 0, kfail = 0, misses = 0, unusable = 0, alt = -1;
    fmpz* crt = NULL; fmpq* rec = NULL; int have_rec = 0;
    fmpz_t mprod; fmpz_init(mprod);
    slong homog = -2;                         /* certificate (c): not yet run */
    int unp = gb_flint_unproven_active(), unp_fails = 0, stop = 0;
    ulong p = UWORD(1) << 62;
    for (slong it = 0; it < GF_FGLM_PRIMES && !done; it++) {
        if (tc_deadline_passed()) { *timed_out = 1; break; }
        p = n_nextprime(p, 1);
        ulong* vals = NULL;
        double ti0 = GF_CLOCK();
        int64_t pi0 = gbp_on ? gbp_now_ns() : 0;
        slong d = gf_shape_image(Fz, n, Zg.Z, p, &vals);
        gf_prof_image(pi0, p);
        sh_img += GF_CLOCK() - ti0; sh_np++;
        if (d == -2) { *timed_out = 1; break; }
        if (d == -1) {                         /* not zero-dimensional / not shape mod p */
            gf_sfglm_skip = 1;
            flint_free(vals);
            /* a lucky prime is the rule: two that agree decline */
            if (++misses >= (D < 0 ? 2 : 4)) break;
            continue;
        }
        if (d == 0) {                          /* an unusable prime */
            flint_free(vals);
            if (++unusable >= 8) break;
            continue;
        }
        unusable = 0;
        if (D < 0) {
            D = d; L = nv * D; Lalloc = L;
            crt = _fmpz_vec_init(L);
            rec = flint_malloc((size_t)L * sizeof(fmpq));
            for (slong k = 0; k < L; k++) fmpq_init(rec + k);
            for (slong k = 0; k < L; k++) fmpz_set_ui(crt + k, vals[k]);
            fmpz_set_ui(mprod, p);
            flint_free(vals);
            continue;
        }
        if (d != D) {
            /* unlucky -- or the reference was: two primes that agree with
             * each other and not with it replace it */
            if (d == alt) {
                D = d; L = nv * D;
                for (slong k = 0; k < Lalloc; k++) fmpq_clear(rec + k);
                _fmpz_vec_clear(crt, Lalloc);
                flint_free(rec);
                Lalloc = L;
                crt = _fmpz_vec_init(L);
                rec = flint_malloc((size_t)L * sizeof(fmpq));
                for (slong k = 0; k < L; k++) fmpq_init(rec + k);
                for (slong k = 0; k < L; k++) fmpz_set_ui(crt + k, vals[k]);
                fmpz_set_ui(mprod, p);
                have_rec = 0; kfail = 0; alt = -1;
                flint_free(vals);
                continue;
            }
            alt = d;
            flint_free(vals);
            if (++misses >= 8) break;
            continue;
        }
        /* a candidate must reproduce this prime's image before it is tried */
        int try_cand = 0;
        int ph = gbp_switch(GBP_Q_CHECK);
        if (have_rec) {
            nmod_t mod; nmod_init(&mod, p);
            int agree = 1;
            for (slong k = 0; k < L && agree; k++) {
                ulong dn = fmpz_fdiv_ui(fmpq_denref(rec + k), p);
                if (!dn) { agree = 0; break; }
                ulong v = nmod_mul(fmpz_fdiv_ui(fmpq_numref(rec + k), p), n_invmod(dn, p), mod);
                agree = v == vals[k];
            }
            have_rec = 0;
            try_cand = agree;
        }
        gbp_switch(GBP_Q_VERIFY);
        if (try_cand) {
            /* unproven (Method -> {..., "Certify" -> False}): no (c) -- the
             * dimension is the images' -- and (b) below is the one check */
            if (homog == -2 && unp) homog = D;
            if (homog == -2) {
                int to = 0;
                gbp_switch(GBP_Q_HILBERT);
                homog = gf_homog_count(Fz, n, Zg.Z, n_nextprime(UWORD(1) << 61, 1), GF_FGLM_MAXD, &to);
                if (to) { *timed_out = 1; flint_free(vals); break; }
                if (homog != D) {              /* a second prime before giving up */
                    homog = gf_homog_count(Fz, n, Zg.Z, n_nextprime(UWORD(3) << 60, 1), GF_FGLM_MAXD, &to);
                    if (to) { *timed_out = 1; flint_free(vals); break; }
                }
                gbp_switch(GBP_Q_VERIFY);
            }
            if (homog != D) { flint_free(vals); break; }    /* decline */
            /* over Z: H = h made primitive (h monic: its numerator, lc =
             * the denominator > 0); q_i = Q_i / c_i; the substitution
             * x_i = q_i / h' = A_i / B with B = C H' (C = lcm c_i) and
             * A_i = lc(H) (C / c_i) Q_i */
            fmpq_poly_t h; fmpq_poly_init(h);
            for (slong j = 0; j < D; j++) fmpq_poly_set_coeff_fmpq(h, j, rec + j);
            fmpq_poly_set_coeff_si(h, D, 1);
            fmpz_poly_t H, B; fmpz_poly_init(H); fmpz_poly_init(B);
            fmpq_poly_get_numerator(H, h);
            fmpz_poly_derivative(B, H);
            const fmpz* lc = H->coeffs + D;
            slong nx = nv - 1;
            fmpz_poly_struct* A = flint_malloc((size_t)nx * sizeof(fmpz_poly_struct));
            fmpz* cq = _fmpz_vec_init(nx);
            fmpz_t C, m; fmpz_init_set_ui(C, 1); fmpz_init(m);
            {
                fmpq_poly_t qi; fmpq_poly_init(qi);
                for (slong i = 0; i < nx; i++) {
                    fmpq_poly_zero(qi);
                    for (slong j = 0; j < D; j++) fmpq_poly_set_coeff_fmpq(qi, j, rec + (1 + i) * D + j);
                    fmpz_poly_init(A + i);
                    fmpq_poly_get_numerator(A + i, qi);
                    fmpz_set(cq + i, fmpq_poly_denref(qi));
                    fmpz_lcm(C, C, cq + i);
                }
                fmpq_poly_clear(qi);
            }
            for (slong i = 0; i < nx; i++) {
                fmpz_divexact(m, C, cq + i);
                fmpz_mul(m, m, lc);
                fmpz_poly_scalar_mul_fmpz(A + i, A + i, m);
            }
            fmpz_poly_scalar_mul_fmpz(B, B, C);
            /* the g_i (and the proof that B, i.e. h', is a unit mod H) */
            fmpq_poly_struct* g = flint_malloc((size_t)nx * sizeof(fmpq_poly_struct));
            for (slong i = 0; i < nx; i++) fmpq_poly_init(g + i);
            double tq0 = GF_CLOCK();
            gbp_switch(GBP_Q_SHAPEQ);
            int cert = gf_quotients(g, A, nx, B, H);
            gbp_switch(GBP_Q_VERIFY);
            double tq1 = GF_CLOCK();
            if (cert) cert = gf_shape_contains(Fz, n, Zg.Z, H, A, B);
            if (unp && cert && gf_unproven_injected_failure()) cert = 0;
            if (unp && cert) gf_unproven_hits++;
            if (unp && !cert && !tc_deadline_passed() && ++unp_fails >= GF_UNPROVEN_MAX_FAILS) {
                /* the input check keeps failing: the rest of the call is
                 * certified (this route declines; the next routes certify) */
                gf_unproven_withdraw();
                stop = 1;
            }
            GF_TRACE("[shape] primes %ld images %.2f ms quotients %.2f contains %.2f\n", (long)sh_np, 1000*sh_img, 1000*(tq1-tq0), 1000*(GF_CLOCK()-tq1));
            (void)tq0; (void)tq1;
            if (!cert && tc_deadline_passed()) *timed_out = 1;
            if (cert) {
                if (gbp_on) {
                    /* the reconstructed values: num/den, fmpq_reconstruct needs 2|num||den| < M */
                    int64_t cb = 0, need = 0;
                    for (slong k = 0; k < L; k++) {
                        int64_t bn = (int64_t)fmpz_bits(fmpq_numref(rec + k)), bd = (int64_t)fmpz_bits(fmpq_denref(rec + k));
                        if (bn > cb) cb = bn;
                        if (bd > cb) cb = bd;
                        if (bn + bd + 1 > need) need = bn + bd + 1;
                    }
                    gbp_cnt[GBC_COEF_BITS] = cb; gbp_cnt[GBC_RR_NEED_BITS] = need;
                    gbp_cnt[GBC_M_BITS] = (int64_t)fmpz_bits(mprod); gbp_cnt[GBC_PRIME_BITS] = FLINT_BIT_COUNT(p);
                    gbp_cnt[GBC_LIFT_ELEMS] = nv; gbp_cnt[GBC_LIFT_TERMS] = L;
                }
                GBPoly** R = malloc((size_t)nv * sizeof(GBPoly*));
                fmpz_t one; fmpz_init_set_ui(one, 1);
                R[0] = gf_shape_gbpoly(-1, one, H->coeffs, H->length, f0);
                /* x_i - num/den  ->  den x_i - num (coprime, den > 0) */
                for (slong i = nx - 1, k = 1; i >= 0; i--, k++)
                    R[k] = gf_shape_gbpoly(i, fmpq_poly_denref(g + i), g[i].coeffs, g[i].length, f0);
                fmpz_clear(one);
                *out = R; *out_n = (size_t)nv; done = 1;
                gf_shape_hits++;
            }
            for (slong i = 0; i < nx; i++) { fmpq_poly_clear(g + i); fmpz_poly_clear(A + i); }
            flint_free(g); flint_free(A);
            _fmpz_vec_clear(cq, nx);
            fmpz_clear(C); fmpz_clear(m);
            fmpz_poly_clear(H); fmpz_poly_clear(B);
            fmpq_poly_clear(h);
            if (done || stop || *timed_out) { gbp_switch(ph); flint_free(vals); break; }
        }
        /* CRT in this prime */
        gbp_switch(GBP_Q_CRT);
        GBP_COUNT(GBC_PRIMES_CRT, 1);
        for (slong k = 0; k < L; k++) fmpz_CRT_ui(crt + k, crt + k, mprod, vals[k], p, 0);
        fmpz_mul_ui(mprod, mprod, p);
        flint_free(vals);
        /* reconstruct: the coefficient that failed last first, alone */
        gbp_switch(GBP_Q_RR);
        if (!fmpq_reconstruct_fmpz(rec + kfail, crt + kfail, mprod)) { gbp_switch(ph); continue; }
        int all = 1;
        for (slong k = 0; k < L; k++) {
            if (k == kfail) continue;
            if (!fmpq_reconstruct_fmpz(rec + k, crt + k, mprod)) { all = 0; kfail = k; break; }
        }
        have_rec = all;
        gbp_switch(ph);
    }
    if (crt) _fmpz_vec_clear(crt, Lalloc);
    if (rec) { for (slong k = 0; k < Lalloc; k++) fmpq_clear(rec + k); flint_free(rec); }
    fmpz_clear(mprod);
    for (slong i = 0; i < n; i++) fmpz_mpoly_clear(Fz + i, Zg.Z);
    flint_free(Fz);
    gf_clear(&Zg);
    gbp_switch(sph);
    return done;
}

/* ------------------------------------------------------------------ */
/*  Lex over Q, zero-dimensional, INEXACT output: numeric FGLM         */
/* ------------------------------------------------------------------ */

#ifdef USE_MPFR
/* CoefficientDomain -> InexactNumbers asks for the Lex basis with
 * coefficients to `bits` bits, not for the exact rationals — and those are
 * what make the exact route expensive: on a dense shape basis they reach
 * ~2900 bits of numerator + denominator, ~47 primes of CRT and rational
 * reconstruction, and that part is two thirds of the run.  Here:
 *
 *  1. the DRL basis and the multiplication matrices M_v, exactly (as gf_fglm);
 *  2. the SHAPE of the Lex basis — its staircase (standard monomials in Lex
 *     order) and leading monomials — from modular FGLM runs, accepted when
 *     two primes agree (the exact route's own luckiness criterion);
 *  3. the coefficients by linear algebra in MPFR: NF(m) = M_v NF(m / x_v)
 *     for every staircase monomial and leading monomial (each has a divisor
 *     m / x_v in the staircase), and each relation LM = sum c_i s_i is the
 *     solution of  V c = NF(LM),  V = [NF(s_1) ... NF(s_D)], by Gaussian
 *     elimination with partial pivoting.
 *  4. precision justified, not assumed: the solve runs at P and at P + 64
 *     bits; every coefficient must agree to bits + 8 bits (relative to the
 *     largest coefficient of its relation), else P doubles.  A coefficient
 *     that is zero to that resolution in both runs is an exact zero.
 *
 * The result is monic (LM coefficient 1) with dyadic-rational coefficients
 * (each MPFR value exactly), which gb_to_expr_inexact then rounds to `bits`.
 * Returns 1 with *out (nout) set, 0 to decline (the exact route runs). */
#include <mpfr.h>

/* Solve V X = B in place by Gaussian elimination with partial pivoting.
 * V is D x D (row-major, V[r*D + c]), B is D x nb (row-major).  0 if V is
 * numerically singular at this precision. */
static int gfn_solve(mpfr_t* V, mpfr_t* B, slong D, slong nb, mpfr_prec_t P) {
    mpfr_t t, f; mpfr_init2(t, P); mpfr_init2(f, P);
    int ok = 1;
    for (slong c = 0; c < D && ok; c++) {
        slong pr = c;
        for (slong r = c + 1; r < D; r++)
            if (mpfr_cmpabs(V[r * D + c], V[pr * D + c]) > 0) pr = r;
        if (mpfr_zero_p(V[pr * D + c])) { ok = 0; break; }
        if (pr != c) {
            for (slong k = 0; k < D; k++) mpfr_swap(V[pr * D + k], V[c * D + k]);
            for (slong k = 0; k < nb; k++) mpfr_swap(B[pr * nb + k], B[c * nb + k]);
        }
        for (slong r = c + 1; r < D; r++) {
            if (mpfr_zero_p(V[r * D + c])) continue;
            mpfr_div(f, V[r * D + c], V[c * D + c], MPFR_RNDN);
            for (slong k = c; k < D; k++) {
                mpfr_mul(t, f, V[c * D + k], MPFR_RNDN);
                mpfr_sub(V[r * D + k], V[r * D + k], t, MPFR_RNDN);
            }
            for (slong k = 0; k < nb; k++) {
                mpfr_mul(t, f, B[c * nb + k], MPFR_RNDN);
                mpfr_sub(B[r * nb + k], B[r * nb + k], t, MPFR_RNDN);
            }
        }
    }
    for (slong c = D - 1; c >= 0 && ok; c--) {
        for (slong k = 0; k < nb; k++) {
            for (slong j = c + 1; j < D; j++) {
                mpfr_mul(t, V[c * D + j], B[j * nb + k], MPFR_RNDN);
                mpfr_sub(B[c * nb + k], B[c * nb + k], t, MPFR_RNDN);
            }
            mpfr_div(B[c * nb + k], B[c * nb + k], V[c * D + c], MPFR_RNDN);
        }
    }
    mpfr_clear(t); mpfr_clear(f);
    return ok;
}

/* NF vector of monomial e (exponents), from the staircase NF vectors already
 * computed (nf[i*D ..] for stair index i < have): M_v NF(e / x_v).  The
 * product is written to out[0..D).  0 if no divisor is in the staircase. */
static int gfn_nf(const ulong* e, const GfMon* stair, slong have, mpfr_t* nf,
                  const mpfr_t* M, slong nv, slong D, ulong* tmp, mpfr_t* out,
                  mpfr_t t) {
    for (slong v = 0; v < nv; v++) {
        if (e[v] == 0) continue;
        memcpy(tmp, e, (size_t)nv * sizeof(ulong));
        tmp[v]--;
        slong k = gfm_find(stair, tmp);
        if (k < 0 || k >= have) continue;
        const mpfr_t* Mv = M + (size_t)v * (size_t)(D * D);   /* column-major */
        for (slong r = 0; r < D; r++) mpfr_set_zero(out[r], 1);
        for (slong c = 0; c < D; c++) {
            if (mpfr_zero_p(nf[k * D + c])) continue;
            for (slong r = 0; r < D; r++) {
                if (mpfr_zero_p(Mv[c * D + r])) continue;
                mpfr_mul(t, Mv[c * D + r], nf[k * D + c], MPFR_RNDN);
                mpfr_add(out[r], out[r], t, MPFR_RNDN);
            }
        }
        return 1;
    }
    return 0;
}

/* The relation coefficients at precision P: C[q] (initialised by the caller
 * at P) for q over all relations' coefficients (relation k's rel_n[k] of
 * them, in order).  Writes the largest |coefficient| of relation k to
 * scale[k] (log2, -inf if all zero).  0 on failure. */
static int gfn_coeffs(const fmpz* num, const fmpz* den, slong nv, slong D,
                      const GfFglm* R, mpfr_prec_t P, mpfr_t* C) {
    slong nM = nv * D * D, nrel = R->nrel;
    mpfr_t* M = flint_malloc((size_t)nM * sizeof(mpfr_t));
    mpfr_t* nf = flint_malloc((size_t)(D * D) * sizeof(mpfr_t));
    mpfr_t* V = flint_malloc((size_t)(D * D) * sizeof(mpfr_t));
    mpfr_t* B = flint_malloc((size_t)(D * (nrel ? nrel : 1)) * sizeof(mpfr_t));
    mpfr_t* col = flint_malloc((size_t)D * sizeof(mpfr_t));
    ulong* tmp = flint_malloc((size_t)nv * sizeof(ulong));
    mpfr_t t, dd; mpfr_init2(t, P); mpfr_init2(dd, P);
    mpz_t z; mpz_init(z);
    for (slong k = 0; k < nM; k++) mpfr_init2(M[k], P);
    for (slong k = 0; k < D * D; k++) { mpfr_init2(nf[k], P); mpfr_init2(V[k], P); }
    for (slong k = 0; k < D * nrel; k++) mpfr_init2(B[k], P);
    for (slong k = 0; k < D; k++) mpfr_init2(col[k], P);
    /* M_v column c = num[(v D + c) D ..] / den[v D + c] */
    for (slong k = 0; k < nv * D; k++) {
        fmpz_get_mpz(z, den + k);
        mpfr_set_z(dd, z, MPFR_RNDN);
        for (slong r = 0; r < D; r++) {
            fmpz_get_mpz(z, num + k * D + r);
            mpfr_set_z(M[k * D + r], z, MPFR_RNDN);
            mpfr_div(M[k * D + r], M[k * D + r], dd, MPFR_RNDN);
        }
    }
    int ok = 1;
    /* staircase NF vectors, in Lex order (each divisor precedes it) */
    for (slong i = 0; i < R->stair.n && ok; i++) {
        const ulong* e = R->stair.ex + i * nv;
        int one = 1;
        for (slong v = 0; v < nv; v++) if (e[v]) one = 0;
        if (one) {
            for (slong r = 0; r < D; r++) mpfr_set_ui(nf[i * D + r], r == 0, MPFR_RNDN);
            continue;
        }
        ok = gfn_nf(e, &R->stair, i, nf, (const mpfr_t*)M, nv, D, tmp, nf + i * D, t);
    }
    /* right-hand sides NF(LM_k) */
    for (slong k = 0; k < nrel && ok; k++) {
        ok = gfn_nf(R->rel_ex + k * nv, &R->stair, R->stair.n, nf, (const mpfr_t*)M,
                    nv, D, tmp, col, t);
        for (slong r = 0; r < D && ok; r++) mpfr_set(B[r * nrel + k], col[r], MPFR_RNDN);
    }
    if (ok) {
        for (slong i = 0; i < D; i++)
            for (slong r = 0; r < D; r++) mpfr_set(V[r * D + i], nf[i * D + r], MPFR_RNDN);
        ok = gfn_solve(V, B, D, nrel, P);
    }
    if (ok) {
        slong q = 0;
        for (slong k = 0; k < nrel; k++)
            for (slong i = 0; i < R->rel_n[k]; i++, q++)
                mpfr_set(C[q], B[i * nrel + k], MPFR_RNDN);
    }
    mpz_clear(z);
    mpfr_clear(t); mpfr_clear(dd);
    for (slong k = 0; k < nM; k++) mpfr_clear(M[k]);
    for (slong k = 0; k < D * D; k++) { mpfr_clear(nf[k]); mpfr_clear(V[k]); }
    for (slong k = 0; k < D * nrel; k++) mpfr_clear(B[k]);
    for (slong k = 0; k < D; k++) mpfr_clear(col[k]);
    flint_free(M); flint_free(nf); flint_free(V); flint_free(B); flint_free(col);
    flint_free(tmp);
    return ok;
}

/* Numeric FGLM driver (see the block comment above).  Fills GBPoly results
 * shaped like `like` in *out (nout). */
static int gf_fglm_inexact(Gf* Dg, const slong* idx, slong ng, long bits,
                           const GBPoly* like, GBPoly*** out, slong* nout) {
    slong nv = Dg->nv;
    GfMon S; gfm_init(&S, nv);
    if (!gf_staircase(Dg, idx, ng, &S, GF_FGLM_MAXD)) { gfm_clear(&S); return 0; }
    slong D = S.n;
    fmpz* num = _fmpz_vec_init(nv * D * D);
    fmpz* den = _fmpz_vec_init(nv * D);
    int ok = gf_mult_matrices(Dg, idx, ng, &S, num, &den[0]) && !Dg->expired;
    ulong* Mp = ok ? flint_malloc((size_t)(nv * D * D) * sizeof(ulong)) : NULL;
    /* 2. the shape: two primes that agree */
    GfFglm ref; int have = 0, agreed = 0;
    memset(&ref, 0, sizeof ref);
    ulong p = UWORD(1) << 62;
    for (slong it = 0; ok && !agreed && it < 12; it++) {
        p = n_nextprime(p, 1);
        nmod_t mod; nmod_init(&mod, p);
        int good = 1;
        for (slong k = 0; k < nv * D && good; k++) good = fmpz_fdiv_ui(den + k, p) != 0;
        if (!good) continue;
        for (slong k = 0; k < nv * D; k++) {
            ulong di = n_invmod(fmpz_fdiv_ui(den + k, p), p);
            const fmpz* c = num + k * D;
            ulong* mc = Mp + k * D;
            for (slong r = 0; r < D; r++)
                mc[r] = fmpz_is_zero(c + r) ? 0 : nmod_mul(fmpz_fdiv_ui(c + r, p), di, mod);
        }
        GfFglm Rm;
        if (!gf_fglm_mod(Mp, NULL, NULL, nv, D, 0, mod, &Rm, 0, NULL)) continue;
        if (!have) { ref = Rm; have = 1; continue; }
        if (gff_same_shape(&ref, &Rm, nv)) agreed = 1;
        else { gff_clear(&ref); ref = Rm; }            /* keep the newer one */
        if (agreed) gff_clear(&Rm);
    }
    int done = 0;
    if (ok && agreed && ref.stair.n == D) {
        slong ncoef = 0;
        for (slong k = 0; k < ref.nrel; k++) ncoef += ref.rel_n[k];
        mpfr_t* C1 = flint_malloc((size_t)(ncoef ? ncoef : 1) * sizeof(mpfr_t));
        mpfr_t* C2 = flint_malloc((size_t)(ncoef ? ncoef : 1) * sizeof(mpfr_t));
        mpfr_prec_t P = (mpfr_prec_t)bits + 64;
        int justified = 0;
        while (!justified && P <= 16384 && !tc_deadline_passed()) {
            for (slong q = 0; q < ncoef; q++) { mpfr_init2(C1[q], P); mpfr_init2(C2[q], P + 64); }
            int c_ok = gfn_coeffs(num, den, nv, D, &ref, P, C1)
                    && gfn_coeffs(num, den, nv, D, &ref, P + 64, C2);
            if (c_ok) {
                /* Each coefficient must agree to bits + 8 bits relative to
                 * itself.  An exact zero shows up as noise that falls by ~64
                 * bits between the two runs while staying below the relation's
                 * scale (its largest coefficient, or the LM's 1) by bits + 8. */
                justified = 1;
                mpfr_t dif; mpfr_init2(dif, P + 64);
                slong q = 0;
                for (slong k = 0; k < ref.nrel; k++) {
                    long ls = 1;                           /* the LM's 1 */
                    for (slong i = 0; i < ref.rel_n[k]; i++)
                        if (!mpfr_zero_p(C2[q + i]) && (long)mpfr_get_exp(C2[q + i]) > ls)
                            ls = (long)mpfr_get_exp(C2[q + i]);
                    for (slong i = 0; i < ref.rel_n[k]; i++, q++) {
                        if (mpfr_zero_p(C1[q]) && mpfr_zero_p(C2[q])) continue;
                        long e1 = mpfr_zero_p(C1[q]) ? LONG_MIN / 2 : (long)mpfr_get_exp(C1[q]);
                        long e2 = mpfr_zero_p(C2[q]) ? LONG_MIN / 2 : (long)mpfr_get_exp(C2[q]);
                        long emax = e1 > e2 ? e1 : e2;
                        if (emax <= ls - (long)bits - 8 && e2 <= e1 - 32) {
                            mpfr_set_zero(C2[q], 1);       /* an exact zero */
                            continue;
                        }
                        mpfr_sub(dif, C1[q], C2[q], MPFR_RNDN);
                        if (mpfr_zero_p(C2[q])
                            || (!mpfr_zero_p(dif)
                                && (long)mpfr_get_exp(dif) > e2 - (long)bits - 8))
                            justified = 0;
                    }
                }
                mpfr_clear(dif);
            }
            if (justified) {
                GBPoly** G = malloc((size_t)(ref.nrel ? ref.nrel : 1) * sizeof(GBPoly*));
                int* ie = malloc((size_t)nv * sizeof(int));
                mpq_t cq; mpq_init(cq);
                slong q = 0;
                for (slong k = 0; k < ref.nrel; k++) {
                    GBPoly* g = gb_poly_new(like->n_vars, like->order, like->elim_pivot);
                    if (like->wmat) gb_poly_set_wmat(g, like->wmat);
                    gb_poly_reserve(g, (size_t)ref.rel_n[k] + 1);
                    for (slong v = 0; v < nv; v++) ie[v] = (int)ref.rel_ex[k * nv + v];
                    mpq_set_ui(cq, 1, 1);
                    gb_poly_push_term(g, ie, cq);
                    for (slong i = 0; i < ref.rel_n[k]; i++, q++) {
                        if (mpfr_zero_p(C2[q])) continue;
                        mpfr_neg(C2[q], C2[q], MPFR_RNDN);
                        mpfr_get_q(cq, C2[q]);            /* exact dyadic value */
                        for (slong v = 0; v < nv; v++) ie[v] = (int)ref.stair.ex[i * nv + v];
                        gb_poly_push_term(g, ie, cq);
                    }
                    gb_poly_normalize(g);
                    G[k] = g;
                }
                mpq_clear(cq); free(ie);
                *out = G; *nout = ref.nrel; done = 1;
            }
            for (slong q = 0; q < ncoef; q++) { mpfr_clear(C1[q]); mpfr_clear(C2[q]); }
            if (!c_ok) break;
            P *= 2;
        }
        flint_free(C1); flint_free(C2);
    }
    if (have) gff_clear(&ref);
    flint_free(Mp);
    _fmpz_vec_clear(num, nv * D * D);
    _fmpz_vec_clear(den, nv * D);
    gfm_clear(&S);
    return done;
}
#endif /* USE_MPFR */

/* An fmpz_mpoly (any context of nv variables) as a GBPoly shaped like `like`. */
static GBPoly* gf_zpoly_to_gbpoly(const fmpz_mpoly_t P, const fmpz_mpoly_ctx_t Z, ulong* ex,
                                  const GBPoly* like) {
    slong nv = like->n_vars;
    GBPoly* r = gb_poly_new(like->n_vars, like->order, like->elim_pivot);
    if (like->wmat) gb_poly_set_wmat(r, like->wmat);
    int* ie = malloc((size_t)(nv ? nv : 1) * sizeof(int));
    mpq_t c; mpq_init(c);
    gb_poly_reserve(r, (size_t)P->length);
    for (slong t = 0; t < P->length; t++) {
        fmpz_mpoly_get_term_exp_ui(ex, P, t, Z);
        fmpz_get_mpz(mpq_numref(c), P->coeffs + t);
        mpz_set_ui(mpq_denref(c), 1);
        for (slong v = 0; v < nv; v++) ie[v] = gb_exp_from_u64(ex[v]);
        gb_poly_push_term(r, ie, c);
    }
    mpq_clear(c); free(ie);
    gb_poly_normalize(r);
    return r;
}

/* ------------------------------------------------------------------ */
/*  Over Q in a degree order: multi-modular, then certified            */
/* ------------------------------------------------------------------ */

/* The fraction-free Buchberger run over Q pays for coefficient swell in every
 * intermediate polynomial (cyclic-6 DRL: 3 s; katsura-7: 2.5 s), while the
 * answer itself is small.  Instead:
 *
 *  1. per 62-bit prime p: the reduced basis of F mod p by F4 (gb_f4.c);
 *  2. the images combined by CRT over the union of their supports, as long
 *     as the leading monomials agree with the reference (an unlucky prime
 *     disagrees; two primes that agree with each other and not with the
 *     reference replace it), and rationally reconstructed at geometric
 *     checkpoints with a running common denominator per element; a candidate
 *     must reproduce the next prime's image before it is tried;
 *  3. CERTIFIED exactly (I = <F>, J = <G>, G the candidate, made primitive):
 *     (a) G is a Groebner basis: every S-pair the Gebauer-Moeller criteria
 *         leave reduces to 0 by G over Z;
 *     (b) F lies in J: every input reduces to 0 by G; so I is in J;
 *     (c) J lies in I, by Hilbert functions.  In a degree order the affine
 *         Hilbert function of J (dim Q[X]_{<=s} / J_{<=s}) is counted by the
 *         standard monomials of LT(G) of degree <= s (G a basis, by (a)); that
 *         of I is that of Q[X,t]/I^h, at most that of Q[X,t]/<F^h>, at most
 *         that of F_p[X,t]/<F^h mod p> in every degree (a Macaulay matrix's
 *         rank can only drop mod p; F^h has integer coefficients).  The last
 *         is read off the leading monomials of a GF(p) basis of F^h (t last
 *         in DRL).  When the two Hilbert series are EQUAL, HF_J <= HF_I <=
 *         HF_J in every degree, so I_{<=s} = J_{<=s} for all s: I = J.
 *     G is then the reduced basis of I: identical to the exact engine's.
 *
 * The certificate (c) needs <F^h> mod p to have no more than I's components
 * -- it fails for systems with solutions at infinity that I^h does not see
 * (cyclic-n): then the route declines and the exact engine runs. */

#define GF_MOD_PRIMES 512

/* The numerator N of the Hilbert series HS(K[X]/M) = N(z) / (1 - z)^nv of
 * the monomial ideal M generated by gens[0..ng) (rows of nv exponents),
 * by pivoting (Bigatti): N(M) = N(M + <x^e>) + z^e N(M : x^e).  Returns 0 when
 * the recursion gets too deep (a budget, not an error: the caller declines). */
static int gf_hilbert_rec(fmpz_poly_t N, ulong* gens, slong ng, slong nv, slong* budget) {
    if (--(*budget) < 0) return 0;
    /* minimalise: drop generators divisible by another (keep the first of
     * equal ones) */
    char* keep = flint_malloc((size_t)(ng ? ng : 1));
    slong nk = 0;
    for (slong i = 0; i < ng; i++) {
        keep[i] = 1;
        for (slong j = 0; j < ng && keep[i]; j++) {
            if (j == i) continue;
            if (gf_divides(gens + j * nv, gens + i * nv, nv) &&
                (memcmp(gens + j * nv, gens + i * nv, (size_t)nv * sizeof(ulong)) || j < i))
                keep[i] = 0;
        }
        nk += keep[i];
    }
    ulong* g = flint_malloc((size_t)((nk ? nk : 1) * nv) * sizeof(ulong));
    slong q = 0;
    for (slong i = 0; i < ng; i++) if (keep[i]) memcpy(g + (q++) * nv, gens + i * nv, (size_t)nv * sizeof(ulong));
    flint_free(keep);
    int ok = 1;
    if (nk == 0) { fmpz_poly_one(N); goto done; }
    /* the variable in the most generators */
    slong best = -1, bc = 0;
    for (slong v = 0; v < nv; v++) {
        slong c = 0;
        for (slong i = 0; i < nk; i++) if (g[i * nv + v]) c++;
        if (c > bc) { bc = c; best = v; }
    }
    /* pairwise coprime (each variable in at most one generator): a product */
    if (bc <= 1) {
        fmpz_poly_one(N);
        fmpz_poly_t f; fmpz_poly_init(f);
        for (slong i = 0; i < nk; i++) {
            ulong d = gf_deg(g + i * nv, nv);
            fmpz_poly_one(f);
            fmpz_poly_set_coeff_si(f, (slong)d, -1);
            fmpz_poly_mul(N, N, f);
        }
        fmpz_poly_clear(f);
        goto done;
    }
    {
        /* pivot x_best^e, e the median exponent of x_best among the
         * generators that are not a pure power of it -- below any pure
         * power, so x^e is not in M and both branches are smaller */
        ulong* ex = flint_malloc((size_t)nk * sizeof(ulong));
        slong ne = 0;
        for (slong i = 0; i < nk; i++) {
            const ulong* gi = g + i * nv;
            if (!gi[best]) continue;
            int pure = 1;
            for (slong v = 0; v < nv && pure; v++) if (v != best && gi[v]) pure = 0;
            if (!pure) ex[ne++] = gi[best];
        }
        for (slong i = 1; i < ne; i++) {                    /* insertion sort */
            ulong x = ex[i]; slong j = i;
            while (j > 0 && ex[j - 1] > x) { ex[j] = ex[j - 1]; j--; }
            ex[j] = x;
        }
        ulong e = ex[ne / 2];
        if (e == 0) e = 1;
        flint_free(ex);
        /* M + <x^e> */
        ulong* g1 = flint_malloc((size_t)((nk + 1) * nv) * sizeof(ulong));
        memcpy(g1, g, (size_t)(nk * nv) * sizeof(ulong));
        memset(g1 + nk * nv, 0, (size_t)nv * sizeof(ulong));
        g1[nk * nv + best] = e;
        /* M : x^e */
        ulong* g2 = flint_malloc((size_t)(nk * nv) * sizeof(ulong));
        memcpy(g2, g, (size_t)(nk * nv) * sizeof(ulong));
        for (slong i = 0; i < nk; i++) g2[i * nv + best] = g2[i * nv + best] > e ? g2[i * nv + best] - e : 0;
        fmpz_poly_t A, B; fmpz_poly_init(A); fmpz_poly_init(B);
        ok = gf_hilbert_rec(A, g1, nk + 1, nv, budget) && gf_hilbert_rec(B, g2, nk, nv, budget);
        if (ok) {
            fmpz_poly_shift_left(B, B, (slong)e);
            fmpz_poly_add(N, A, B);
        }
        fmpz_poly_clear(A); fmpz_poly_clear(B);
        flint_free(g1); flint_free(g2);
    }
done:
    flint_free(g);
    return ok;
}

/* The Hilbert numerator of the leading monomials lms[k * stride + 0..nv). */
static int gf_hilbert_num(fmpz_poly_t N, const ulong* lms, slong nl, slong stride, slong nv) {
    ulong* g = flint_malloc((size_t)((nl ? nl : 1) * nv) * sizeof(ulong));
    for (slong i = 0; i < nl; i++) memcpy(g + i * nv, lms + i * stride, (size_t)nv * sizeof(ulong));
    slong budget = 200000;
    int ok = gf_hilbert_rec(N, g, nl, nv, &budget);
    flint_free(g);
    return ok;
}

/* Certificate (c)'s right-hand side: the Hilbert numerator of
 * F_p[X,t]/<F^h mod p>, in nv + 1 variables.  0 on the deadline or budget. */
static int gf_homog_hilbert(fmpz_poly_t N, const fmpz_mpoly_struct* Fz, slong n, const fmpz_mpoly_ctx_struct* Zc,
                            ulong p, int* timed_out) {
    slong nv = Zc->minfo->nvars;
    Gf H; gf_init(&H, 1, p, nv + 1, ORD_DEGREVLEX);
    slong* idx = NULL; slong nr = 0;
    int ok = gf_engine_from_z(&H, Fz, n, Zc, 1, &idx, &nr, timed_out);
    if (ok) {
        ulong* L = flint_malloc((size_t)((nr ? nr : 1) * (nv + 1)) * sizeof(ulong));
        for (slong i = 0; i < nr; i++) memcpy(L + i * (nv + 1), H.lm + idx[i] * (nv + 1), (size_t)(nv + 1) * sizeof(ulong));
        ok = gf_hilbert_num(N, L, nr, nv + 1, nv + 1);
        flint_free(L);
    }
    flint_free(idx);
    gf_clear(&H);
    return ok;
}

/* The multiplication matrices mod p of a reduced GF(p) basis in a degree
 * order, without polynomial division: by the border recursion.  A border
 * monomial e = x_v b (b standard, e not) is either a leading monomial (its
 * normal form is minus the element's tail, all standard: the basis is
 * reduced) or e = x_w e' with e' a SMALLER border monomial (w != v divides
 * e / LM(g) for the g whose leading monomial divides e), and then
 * NF(e) = sum_s NF(e')_s NF(x_w s), every x_w s standard or a border monomial
 * below e.  The border is processed in increasing order, so each term is
 * known.  O(nv D^3) word operations, no heap division (thread-safe: FLINT's
 * divrem_ideal keeps large temporaries on the stack).
 *
 * GfBorder holds the border and its normal forms: gfb_all computes all of
 * them in increasing order, gfb_need one with what it depends on (G3.7: the
 * sparse FGLM needs a small part of the border).  The multiplication
 * matrices are never formed densely: column c of the matrix of x_v is a
 * shift (x_v b_c standard) or a border normal form (gf_matvec). */
typedef struct {
    Gf* G; const slong* idx; slong ng; const GfMon* S;
    GfMon Bm;                    /* the border monomials */
    ulong* NF;                   /* NF row i (D words) of border monomial i, when known[i] */
    char* known;
    slong* stack; slong nst, cst; /* the lazy recursion's work stack */
    ulong* e; ulong* te;
} GfBorder;

static void gfb_clear(GfBorder* B) {
    gfm_clear(&B->Bm);
    flint_free(B->NF); flint_free(B->known); flint_free(B->stack);
    flint_free(B->e); flint_free(B->te);
}

/* The border of S, no normal form yet. */
static void gfb_init(GfBorder* B, Gf* G, const slong* idx, slong ng, const GfMon* S) {
    slong nv = G->nv, D = S->n;
    B->G = G; B->idx = idx; B->ng = ng; B->S = S;
    gfm_init(&B->Bm, nv);
    B->e = flint_malloc((size_t)nv * sizeof(ulong));
    B->te = flint_malloc((size_t)nv * sizeof(ulong));
    for (slong c = 0; c < D; c++)
        for (slong v = 0; v < nv; v++) {
            memcpy(B->e, S->ex + c * nv, (size_t)nv * sizeof(ulong));
            B->e[v]++;
            if (gfm_find(S, B->e) < 0) gfm_add(&B->Bm, B->e);
        }
    slong nb = B->Bm.n;
    B->NF = flint_calloc((size_t)((nb ? nb : 1) * D), sizeof(ulong));
    B->known = flint_calloc((size_t)(nb ? nb : 1), 1);
    B->stack = NULL; B->nst = B->cst = 0;
}

static void gfb_push(GfBorder* B, slong i) {
    if (B->nst == B->cst) {
        B->cst = B->cst ? 2 * B->cst : 64;
        B->stack = flint_realloc(B->stack, (size_t)B->cst * sizeof(slong));
    }
    B->stack[B->nst++] = i;
}

/* Border monomial i's normal form when every border monomial it needs is
 * known: 1 done, 0 when the recursion is impossible (a broken basis), and
 * -1 when the missing ones were pushed on the stack (computed first).
 * check = 0: the caller knows they are all known (increasing order), and the
 * scan for missing ones is skipped. */
static slong gfb_step(GfBorder* B, slong i, int check) {
    Gf* G = B->G;
    slong nv = G->nv, D = B->S->n;
    nmod_t mod = G->M->mod;
    const ulong* ei = B->Bm.ex + i * nv;
    ulong* out = B->NF + i * D;
    ulong* e = B->e;
    slong b = -1;
    for (slong k = 0; k < B->ng && b < 0; k++)
        if (memcmp(G->lm + B->idx[k] * nv, ei, (size_t)nv * sizeof(ulong)) == 0) b = B->idx[k];
    if (b >= 0) {                                        /* minus the tail */
        const nmod_mpoly_struct* g = G->mb + b;
        memset(out, 0, (size_t)D * sizeof(ulong));
        for (slong t = 1; t < g->length; t++) {
            nmod_mpoly_get_term_exp_ui(B->te, g, t, G->M);
            slong r = gfm_find(B->S, B->te);
            if (r < 0) return 0;
            out[r] = nmod_neg(g->coeffs[t], mod);
        }
        B->known[i] = 1;
        return 1;
    }
    /* e = x_w e', e' the border monomial of the first such w (e' < e) */
    slong w, ip = -1;
    for (w = 0; w < nv && ip < 0; w++) {
        if (!ei[w]) continue;
        memcpy(e, ei, (size_t)nv * sizeof(ulong));
        e[w]--;
        ip = gfm_find(&B->Bm, e);
    }
    if (ip < 0) return 0;
    w--;                                                 /* the loop stepped past it */
    if (!B->known[ip]) { if (!check) return 0; gfb_push(B, ip); return -1; }
    const ulong* src = B->NF + ip * D;
    /* every x_w s of the support known first: the missing ones pushed */
    int missing = 0;
    for (slong s = 0; s < D && check; s++) {
        if (!src[s]) continue;
        memcpy(e, B->S->ex + s * nv, (size_t)nv * sizeof(ulong));
        e[w]++;
        if (gfm_find(B->S, e) >= 0) continue;
        slong j = gfm_find(&B->Bm, e);
        if (j < 0) return 0;                             /* cannot happen */
        if (!B->known[j]) { gfb_push(B, j); missing = 1; }
    }
    if (missing) return -1;
    memset(out, 0, (size_t)D * sizeof(ulong));
    for (slong s = 0; s < D; s++) {
        ulong cs = src[s];
        if (!cs) continue;
        memcpy(e, B->S->ex + s * nv, (size_t)nv * sizeof(ulong));
        e[w]++;
        slong r = gfm_find(B->S, e);
        if (r >= 0) { out[r] = nmod_add(out[r], cs, mod); continue; }
        slong j = gfm_find(&B->Bm, e);
        if (j < 0 || !B->known[j]) return 0;             /* cannot happen */
        _nmod_vec_scalar_addmul_nmod(out, B->NF + j * D, D, cs, mod);
    }
    B->known[i] = 1;
    return 1;
}

/* Border monomial i's normal form, computing what it needs first (every
 * dependency is a smaller monomial, so the recursion ends).  0 on failure. */
static int gfb_need(GfBorder* B, slong i) {
    if (B->known[i]) return 1;
    B->nst = 0;
    gfb_push(B, i);
    while (B->nst > 0) {
        slong j = B->stack[B->nst - 1];
        if (B->known[j]) { B->nst--; continue; }
        slong r = gfb_step(B, j, 1);
        if (r == 0) return 0;
        if (r == 1) B->nst--;            /* nothing pushed: j is on top */
    }
    return 1;
}

/* Every border monomial's normal form, in increasing order (what the dense
 * multiplication matrices need).  0 on failure. */
static int gfb_all(GfBorder* B) {
    slong nv = B->G->nv, nb = B->Bm.n;
    slong* ord = flint_malloc((size_t)(nb ? nb : 1) * sizeof(slong));
    for (slong i = 0; i < nb; i++) ord[i] = i;
    for (slong i = 1; i < nb; i++) {                     /* insertion sort, ascending */
        slong x = ord[i], j = i;
        while (j > 0 && gf_cmp(B->Bm.ex + ord[j - 1] * nv, B->Bm.ex + x * nv, nv, B->G->ord) < 0) { ord[j] = ord[j - 1]; j--; }
        ord[j] = x;
    }
    int ok = 1;
    for (slong a = 0; a < nb && ok; a++)
        if (!B->known[ord[a]]) ok = gfb_step(B, ord[a], 0) == 1;
    flint_free(ord);
    return ok;
}

/* G3.7: the Lex basis mod p by sparse FGLM (gb_fglm_sparse.c) when it is in
 * shape position, as the GfFglm the dense run (gf_fglm_mod) returns for it:
 * staircase 1, w, ..., w^(D-1), relations w^D, x_(n-2), ..., x_0 -- the
 * order in which the dense run meets them.  The multiplication by w and the
 * NF(x_i) are border normal forms, computed on demand (B): only the part of
 * the border they depend on (on katsura-8 mod p, the border recursion fell
 * from 29 ms for all of it to under 10 ms).
 *
 * Below GF_SFGLM_MIN_P the path is not tried: over a tiny field the
 * sequence's minimal polynomial is short too often -- an unlucky vector r
 * (probability about (number of factors of h of small degree) / p), or no
 * shape position mod p at all (two of the D points sharing a last
 * coordinate: katsura-8 mod 7, eco-8 mod 3 and 7) -- and a decline found
 * only after the full 2D terms costs about half a dense run.
 * 1 with R set; 0 declines (not shape position, an unlucky vector, the path
 * off: run the dense FGLM); -1 on the deadline. */
#define GF_SFGLM_MIN_P 32
static int gf_fglm_sparse_try(GfBorder* B, GfFglm* R) {
    const GfMon* S = B->S;
    slong nv = B->G->nv, D = S->n, w = nv - 1, nx = nv - 1;
    nmod_t mod = B->G->M->mod;
    if (nv < 2 || mod.n < GF_SFGLM_MIN_P || gf_sfglm_skip || !gb_fglm_sparse_enabled()) return 0;
    ulong* e = flint_malloc((size_t)nv * sizeof(ulong));
    GbSparseMul T;
    T.D = D; T.nd = 0;
    T.src = flint_malloc((size_t)D * sizeof(slong));
    T.dense = NULL;
    slong* bsrc = flint_malloc((size_t)D * sizeof(slong));
    slong* xs = flint_malloc((size_t)nx * sizeof(slong));
    ulong* xv = flint_calloc((size_t)(nx * D), sizeof(ulong));
    ulong* hc = flint_malloc((size_t)D * sizeof(ulong));
    ulong* gc = flint_malloc((size_t)(nx * D) * sizeof(ulong));
    int r = 0, ok = 1;
    for (slong c = 0; c < D && ok; c++) {
        memcpy(e, S->ex + c * nv, (size_t)nv * sizeof(ulong));
        e[w]++;
        slong k = gfm_find(S, e);
        if (k >= 0) { T.src[c] = k; continue; }
        bsrc[T.nd] = gfm_find(&B->Bm, e);
        ok = gfb_need(B, bsrc[T.nd]);
        T.src[c] = -1 - T.nd++;
    }
    /* NF(x_i): a standard monomial, or a border monomial's NF */
    for (slong i = 0; i < nx && ok; i++) {
        memset(e, 0, (size_t)nv * sizeof(ulong));
        e[i] = 1;
        xs[i] = gfm_find(S, e);
        if (xs[i] >= 0) continue;
        slong j = gfm_find(&B->Bm, e);
        ok = gfb_need(B, j);
        if (ok) memcpy(xv + i * D, B->NF + j * D, (size_t)D * sizeof(ulong));
    }
    if (ok) {
        T.dense = flint_malloc((size_t)((T.nd ? T.nd : 1) * D) * sizeof(ulong));
        for (slong k = 0; k < T.nd; k++) memcpy(T.dense + k * D, B->NF + bsrc[k] * D, (size_t)D * sizeof(ulong));
        r = gb_fglm_sparse_shape(&T, 0, nx, xs, xv, mod, UWORD(0x6A09E667F3BCC909), hc, gc);
    }
    if (r == 1) {
        gfm_init(&R->stair, nv);
        memset(e, 0, (size_t)nv * sizeof(ulong));
        for (slong j = 0; j < D; j++) { e[w] = (ulong)j; gfm_add(&R->stair, e); }
        R->nrel = R->crel = nv;
        R->rel_ex = flint_calloc((size_t)(nv * nv), sizeof(ulong));
        R->rel_n = flint_malloc((size_t)nv * sizeof(slong));
        R->rel_c = flint_malloc((size_t)nv * sizeof(ulong*));
        for (slong k = 0; k < nv; k++) {
            slong var = k == 0 ? w : nv - 1 - k;          /* w^D, x_(n-2), ..., x_0 */
            R->rel_ex[k * nv + var] = k == 0 ? (ulong)D : 1;
            R->rel_n[k] = D;
            R->rel_c[k] = flint_malloc((size_t)D * sizeof(ulong));
            memcpy(R->rel_c[k], k == 0 ? hc : gc + var * D, (size_t)D * sizeof(ulong));
        }
    }
    flint_free(hc); flint_free(gc); flint_free(xs); flint_free(xv);
    flint_free(T.dense); flint_free(T.src); flint_free(bsrc); flint_free(e);
    return r;
}

/* The Lex FGLM mod p from a reduced DRL basis with staircase S: the sparse
 * shape-position path first (G3.7), the dense gf_fglm_mod when it declines
 * (shape_only / not_shape as gf_fglm_mod; krylov: test the Krylov space of
 * w on the dense path first, declining a non-shape ideal early, as the
 * shape route needs).  1 with R set; 0 when the multiplication matrices or
 * the dense run fail (or not shape, with *not_shape); -1 on the deadline. */
static int gf_fglm_mod_drl(Gf* G, const slong* idx, slong ng, const GfMon* S, GfFglm* R,
                           int shape_only, int krylov, int* not_shape) {
    slong nv = G->nv, D = S->n;
    GfBorder B;
    gfb_init(&B, G, idx, ng, S);
    int r = gf_fglm_sparse_try(&B, R);
    if (r == 0) {
        /* the dense run on the sparse matrices: column (v, c) a shift or a
         * border normal form, no D x D matrix per variable */
        if (!gfb_all(&B)) { gfb_clear(&B); return 0; }
        slong* src = flint_malloc((size_t)(nv * D) * sizeof(slong));
        ulong* e = flint_malloc((size_t)nv * sizeof(ulong));
        for (slong v = 0; v < nv; v++)
            for (slong c = 0; c < D; c++) {
                memcpy(e, S->ex + c * nv, (size_t)nv * sizeof(ulong));
                e[v]++;
                slong k = gfm_find(S, e);
                src[v * D + c] = k >= 0 ? k : -1 - gfm_find(&B.Bm, e);
            }
        flint_free(e);
        if (krylov && !gf_krylov_full(NULL, src + (nv - 1) * D, B.NF, D, G->M->mod)) {
            if (not_shape) *not_shape = 1;
            r = 0;
        } else r = gf_fglm_mod(NULL, src, B.NF, nv, D, 0, G->M->mod, R, shape_only, not_shape);
        flint_free(src);
        gfb_clear(&B);
        return r;
    }
    gfb_clear(&B);
    return r;
}

/* One prime's image in Lex: the reduced Lex basis of F mod p.  For a
 * zero-dimensional ideal from the DRL basis (F4) by FGLM mod p -- far cheaper
 * than Lex directly; otherwise by F4 in Lex.  As gf_mod_image. */
static slong gf_lex_image(const fmpz_mpoly_struct* Fz, slong n, const fmpz_mpoly_ctx_struct* Zc,
                          ulong p, nmod_mpoly_ctx_t Mc, nmod_mpoly_struct** out) {
    slong nv = Zc->minfo->nvars;
    Gf G; gf_init(&G, 1, p, nv, ORD_DEGREVLEX);
    slong* idx = NULL; slong ng = 0; int to = 0;
    slong res;
    int ph = -1;
    *out = NULL;
    if (!gf_engine_from_z(&G, Fz, n, Zc, 0, &idx, &ng, &to)) { res = to ? -2 : 0; goto done; }
    for (slong i = 0; i < ng; i++) if (gf_is_unit(&G, idx[i])) { res = -1; goto done; }
    ph = gbp_switch(GBP_FGLM);
    {
        GfMon S; gfm_init(&S, nv);
        if (!gf_staircase(&G, idx, ng, &S, gf_fglm_mod_maxd(nv))) {
            /* positive-dimensional (or too large for FGLM): Lex directly */
            gfm_clear(&S);
            flint_free(idx); idx = NULL;
            gf_clear(&G);
            gf_init(&G, 1, p, nv, ORD_LEX);
            if (!gf_engine_from_z(&G, Fz, n, Zc, 0, &idx, &ng, &to)) { res = to ? -2 : 0; goto done; }
            *out = flint_malloc((size_t)(ng ? ng : 1) * sizeof(nmod_mpoly_struct));
            for (slong i = 0; i < ng; i++) {
                nmod_mpoly_init(*out + i, Mc);
                nmod_mpoly_set(*out + i, G.mb + idx[i], Mc);
            }
            res = ng;
            goto done;
        }
        GfFglm R;
        int ok = gf_fglm_mod_drl(&G, idx, ng, &S, &R, 0, 0, NULL);
        gfm_clear(&S);
        if (ok < 0) { res = -2; goto done; }
        if (!ok) { res = 0; goto done; }
        *out = flint_malloc((size_t)(R.nrel ? R.nrel : 1) * sizeof(nmod_mpoly_struct));
        for (slong k = 0; k < R.nrel; k++) {
            nmod_mpoly_struct* g = *out + k;
            nmod_mpoly_init(g, Mc);
            nmod_mpoly_push_term_ui_ui(g, 1, R.rel_ex + k * nv, Mc);
            for (slong i = 0; i < R.rel_n[k]; i++) {
                ulong c = R.rel_c[k][i];
                if (c) nmod_mpoly_push_term_ui_ui(g, nmod_neg(c, G.M->mod), R.stair.ex + i * nv, Mc);
            }
            nmod_mpoly_sort_terms(g, Mc);
        }
        res = R.nrel;
        gff_clear(&R);
    }
done:
    if (ph >= 0) gbp_switch(ph);
    flint_free(idx);
    gf_clear(&G);
    return res;
}

/* One prime's image: the reduced basis of F mod p in order `ord`, as nmod
 * polynomials in Mc (sorted ascending by leading monomial).  Returns the
 * number of elements, 0 for an unusable prime, -1 for the unit ideal, -2 on
 * the deadline. */
static slong gf_mod_image(const fmpz_mpoly_struct* Fz, slong n, const fmpz_mpoly_ctx_struct* Zc, int ord,
                          ulong p, nmod_mpoly_ctx_t Mc, nmod_mpoly_struct** out) {
    if (ord == ORD_LEX) return gf_lex_image(Fz, n, Zc, p, Mc, out);
    slong nv = Zc->minfo->nvars;
    Gf G; gf_init(&G, 1, p, nv, ord);
    slong* idx = NULL; slong ng = 0; int to = 0;
    slong res;
    *out = NULL;
    if (!gf_engine_from_z(&G, Fz, n, Zc, 0, &idx, &ng, &to)) { res = to ? -2 : 0; goto done; }
    for (slong i = 0; i < ng; i++) if (gf_is_unit(&G, idx[i])) { res = -1; goto done; }
    *out = flint_malloc((size_t)(ng ? ng : 1) * sizeof(nmod_mpoly_struct));
    for (slong i = 0; i < ng; i++) {
        nmod_mpoly_init(*out + i, Mc);
        nmod_mpoly_set(*out + i, G.mb + idx[i], Mc);        /* same order, prime */
    }
    res = ng;
done:
    flint_free(idx);
    gf_clear(&G);
    return res;
}

/* One prime's DRL/DegLex image through F4's learn-and-replay trace
 * (gb_f4_nmod_learn / gb_f4_nmod_replay): replay T when given, else learn
 * into *learn.  Returns as gf_mod_image, and -3 when the replay's
 * predictions failed at this prime or F4 declined (nothing held: the caller
 * computes the image the ordinary way). */
static slong gf_mod_image_trace(const fmpz_mpoly_struct* Fz, slong n, const fmpz_mpoly_ctx_struct* Zc,
                                ulong p, nmod_mpoly_ctx_t Mc, nmod_mpoly_struct** out,
                                const GbF4Trace* T, GbF4Trace** learn) {
    *out = NULL;
    int ph = gbp_switch(GBP_CONV);
    nmod_mpoly_struct* in = flint_malloc((size_t)(n ? n : 1) * sizeof(nmod_mpoly_struct));
    ulong* ex = flint_malloc((size_t)(Zc->minfo->nvars ? Zc->minfo->nvars : 1) * sizeof(ulong));
    for (slong i = 0; i < n; i++) {
        const fmpz_mpoly_struct* f = Fz + i;
        nmod_mpoly_init(in + i, Mc);
        for (slong t = 0; t < f->length; t++) {          /* same order: already sorted */
            ulong c = fmpz_fdiv_ui(f->coeffs + t, p);
            if (!c) continue;
            fmpz_mpoly_get_term_exp_ui(ex, f, t, Zc);
            nmod_mpoly_push_term_ui_ui(in + i, c, ex, Mc);
        }
    }
    flint_free(ex);
    gbp_switch(ph);
    nmod_mpoly_struct* G = NULL; slong ng = 0; int expired = 0;
    int r;
    if (T) r = gb_f4_nmod_replay(T, in, n, Mc, &G, &ng, &expired);
    else r = gb_f4_nmod_learn(in, n, Mc, &G, &ng, &expired, learn);
    for (slong i = 0; i < n; i++) nmod_mpoly_clear(in + i, Mc);
    flint_free(in);
    if (r != 1) return expired ? -2 : -3;
    if (ng == 1 && nmod_mpoly_is_ui(G, Mc)) {            /* the unit ideal mod p */
        nmod_mpoly_clear(G, Mc); flint_free(G);
        return -1;
    }
    *out = G;
    return ng;
}

/* x += M ((r - x) / M mod p) over the union of supports: H (Z context,
 * residues in [0, M)) and A (an image mod p, same order). */
static void gf_crt_merge(fmpz_mpoly_t H, const fmpz_mpoly_ctx_t Z, const fmpz_t M, const nmod_mpoly_t A,
                         const nmod_mpoly_ctx_t Mc, ulong minv, ulong* e1, ulong* e2, int ord) {
    slong nv = Z->minfo->nvars;
    nmod_t mod = Mc->mod;
    /* the usual case: the same support as before -- updated in place (the
     * packed exponents compared word for word when they are packed alike:
     * unpacking every term at every prime was most of the merge) */
    if (H->length == A->length) {
        int same = 1, packed = H->bits == A->bits;
        if (packed) {
            slong N = mpoly_words_per_exp(H->bits, Z->minfo);
            same = memcmp(H->exps, A->exps, (size_t)(N * H->length) * sizeof(ulong)) == 0;
        }
        for (slong k = 0; k < H->length && same && !packed; k++) {
            fmpz_mpoly_get_term_exp_ui(e1, H, k, Z);
            nmod_mpoly_get_term_exp_ui(e2, A, k, Mc);
            same = memcmp(e1, e2, (size_t)nv * sizeof(ulong)) == 0;
        }
        if (same) {
            for (slong k = 0; k < H->length; k++) {
                fmpz* c = H->coeffs + k;
                ulong t = nmod_mul(nmod_sub(A->coeffs[k], fmpz_fdiv_ui(c, mod.n), mod), minv, mod);
                if (t) fmpz_addmul_ui(c, M, t);
            }
            return;
        }
    }
    fmpz_mpoly_t R; fmpz_mpoly_init(R, Z);
    fmpz_t c; fmpz_init(c);
    slong i = 0, j = 0;
    while (i < H->length || j < A->length) {
        int cmp;
        if (i < H->length) fmpz_mpoly_get_term_exp_ui(e1, H, i, Z);
        if (j < A->length) nmod_mpoly_get_term_exp_ui(e2, A, j, Mc);
        if (i >= H->length) cmp = 1;
        else if (j >= A->length) cmp = -1;
        else cmp = gf_cmp(e1, e2, nv, ord);
        ulong r, xm;
        const ulong* ee;
        if (cmp < 0) { fmpz_set(c, H->coeffs + i); r = 0; ee = e1; i++; }
        else if (cmp > 0) { fmpz_zero(c); r = A->coeffs[j]; ee = e2; j++; }
        else { fmpz_set(c, H->coeffs + i); r = A->coeffs[j]; ee = e1; i++; j++; }
        xm = fmpz_fdiv_ui(c, mod.n);
        ulong t = nmod_mul(nmod_sub(r, xm, mod), minv, mod);
        if (t) fmpz_addmul_ui(c, M, t);
        if (!fmpz_is_zero(c)) fmpz_mpoly_push_term_fmpz_ui(R, c, ee, Z);
    }
    fmpz_mpoly_swap(H, R, Z);
    fmpz_clear(c);
    fmpz_mpoly_clear(R, Z);
}

/* Rational reconstruction of one element's residues (mod M) into a primitive
 * integer polynomial P with a positive leading coefficient; the running
 * common denominator first (the symmetric residue of d x inside the
 * reconstruction bound is the numerator), a fresh reconstruction otherwise.
 * *fail_at: the term that failed.  The numerators found before the common
 * denominator last grew are rescaled once, at the end, epoch by epoch (each
 * term remembers the denominator it was found with): rescaling them every
 * time it grew was quadratic in the length (katsura-9: most of the
 * reconstruction time). */
static int gf_rr_poly(fmpz_mpoly_t P, const fmpz_mpoly_t H, const fmpz_mpoly_ctx_t Z, const fmpz_t M,
                      ulong* ex, slong* fail_at) {
    fmpz_t d, v, half, gq, m; fmpz_init_set_ui(d, 1); fmpz_init(v); fmpz_init(half); fmpz_init(gq); fmpz_init(m);
    fmpq_t r; fmpq_init(r);
    fmpz_fdiv_q_2exp(half, M, 1);
    slong len = H->length;
    fmpz* num = _fmpz_vec_init(len ? len : 1);
    /* epochs: dep[e] the common denominator from term estart[e] on */
    slong* eof = flint_malloc((size_t)(len ? len : 1) * sizeof(slong));
    fmpz* dep = _fmpz_vec_init(len + 1);
    slong ne = 1;
    fmpz_one(dep + 0);
    int ok = 1;
    /* from the last term back: the tail of a lifted element (its low-degree
     * terms) carries the largest coefficients, so an element that is not yet
     * reconstructible fails at once instead of near the end (katsura-9 over
     * Q: the failed attempts stopped at term 284 of about 360 on average).
     * The result does not depend on the order: each term's fraction is the
     * unique one inside the bound, and d ends as the lcm of their
     * denominators */
    for (slong k = len - 1; k >= 0 && ok; k--) {
        fmpz_mul(v, H->coeffs + k, d);
        fmpz_mod(v, v, M);
        if (fmpz_cmp(v, half) > 0) fmpz_sub(v, v, M);
        flint_bitcnt_t bv = fmpz_bits(v), bd = fmpz_bits(d);
        eof[k] = ne - 1;
        if (2 * (bv > bd ? bv : bd) + 2 < fmpz_bits(M)) { fmpz_swap(num + k, v); continue; }
        if (!fmpq_reconstruct_fmpz(r, H->coeffs + k, M)) { ok = 0; *fail_at = k; break; }
        fmpz_gcd(gq, d, fmpq_denref(r));
        fmpz_divexact(m, fmpq_denref(r), gq);
        if (!fmpz_is_one(m)) {                  /* a new epoch */
            fmpz_mul(d, d, m);
            fmpz_set(dep + ne, d);
            eof[k] = ne++;
        }
        fmpz_divexact(m, d, fmpq_denref(r));
        fmpz_mul(num + k, fmpq_numref(r), m);
    }
    if (ok) {
        /* the numerators of epoch e times d / dep[e] */
        for (slong e = 0; e + 1 < ne; e++) fmpz_divexact(dep + e, d, dep + e);
        fmpz_mpoly_zero(P, Z);
        for (slong k = 0; k < len; k++) {
            if (fmpz_is_zero(num + k)) continue;
            if (eof[k] + 1 < ne) fmpz_mul(num + k, num + k, dep + eof[k]);
            fmpz_mpoly_get_term_exp_ui(ex, H, k, Z);
            fmpz_mpoly_push_term_fmpz_ui(P, num + k, ex, Z);
        }
        /* primitive, positive leading coefficient */
        if (P->length) {
            _fmpz_vec_content(v, P->coeffs, P->length);
            if (fmpz_sgn(P->coeffs + 0) < 0) fmpz_neg(v, v);
            if (!fmpz_is_one(v)) fmpz_mpoly_scalar_divexact_fmpz(P, P, v, Z);
        }
    }
    _fmpz_vec_clear(num, len ? len : 1);
    _fmpz_vec_clear(dep, len + 1);
    flint_free(eof);
    fmpq_clear(r);
    fmpz_clear(d); fmpz_clear(v); fmpz_clear(half); fmpz_clear(gq); fmpz_clear(m);
    return ok;
}

/* Certificates (a) and (b) for the candidate C[0..nc) (primitive, in the
 * order of V's context): V is loaded with C as its elements, so the
 * Gebauer-Moeller criteria leave the S-pairs to check; each of those, and
 * each input, must reduce to 0 by C over Z.  The reductions are FLINT's heap
 * division, scaled (only "is the remainder 0" is asked, so the scale is
 * irrelevant), and independent of one another: they run on worker threads
 * (mp_parallel_for; FLINT objects only, read-only shared divisors), the
 * tasks interleaved so the expensive pairs spread out. */
typedef struct {
    const Gf* V;
    const fmpz_mpoly_struct* Fz; const fmpz_mpoly_ctx_struct* Zc; slong n;
    const GfPair* P; slong np;
    slong ntask;
    volatile int failed;
} GfVerifyJob;

static void gf_verify_task(void* vctx, int64_t lo, int64_t hi, int chunk) {
    (void)chunk;
    GfVerifyJob* J = vctx;
    const Gf* V = J->V;
    slong nv = V->nv, nc = V->nb;
    fmpz_mpoly_struct** dv = flint_malloc((size_t)(nc ? nc : 1) * sizeof(fmpz_mpoly_struct*));
    fmpz_mpoly_struct** qv = flint_malloc((size_t)(nc ? nc : 1) * sizeof(fmpz_mpoly_struct*));
    for (slong k = 0; k < nc; k++) {
        dv[k] = (fmpz_mpoly_struct*)(V->zb + k);
        qv[k] = flint_malloc(sizeof(fmpz_mpoly_struct));
        fmpz_mpoly_init(qv[k], V->Z);
    }
    fmpz_t scl, c, ci, cj; fmpz_init(scl); fmpz_init(c); fmpz_init(ci); fmpz_init(cj);
    fmpz_mpoly_t h, r, a, b; fmpz_mpoly_init(h, V->Z); fmpz_mpoly_init(r, V->Z);
    fmpz_mpoly_init(a, V->Z); fmpz_mpoly_init(b, V->Z);
    ulong* ex = flint_malloc((size_t)(2 * nv) * sizeof(ulong));
    slong total = J->n + J->np;
    for (int64_t task = lo; task < hi; task++) {
        for (slong w = (slong)task; w < total && !J->failed; w += J->ntask) {
            if (tc_deadline_passed()) { J->failed = 1; break; }
            if (w < J->n) {                               /* (b): an input */
                const fmpz_mpoly_struct* f = J->Fz + w;
                fmpz_mpoly_zero(h, V->Z);
                for (slong t = 0; t < f->length; t++) {
                    fmpz_mpoly_get_term_exp_ui(ex, f, t, J->Zc);
                    fmpz_mpoly_push_term_fmpz_ui(h, f->coeffs + t, ex, V->Z);
                }
                fmpz_mpoly_sort_terms(h, V->Z);
                fmpz_mpoly_combine_like_terms(h, V->Z);
            } else {                                      /* (a): an S-pair */
                const GfPair* q = J->P + (w - J->n);
                const fmpz_mpoly_struct* fi = V->zb + q->i;
                const fmpz_mpoly_struct* fj = V->zb + q->j;
                ulong* mi = ex; ulong* mj = ex + nv;
                for (slong v = 0; v < nv; v++) {
                    mi[v] = q->lcm[v] - V->lm[q->i * nv + v];
                    mj[v] = q->lcm[v] - V->lm[q->j * nv + v];
                }
                fmpz_gcd(c, fi->coeffs + 0, fj->coeffs + 0);
                fmpz_divexact(ci, fj->coeffs + 0, c);
                fmpz_divexact(cj, fi->coeffs + 0, c);
                fmpz_mpoly_zero(a, V->Z); fmpz_mpoly_zero(b, V->Z);
                fmpz_mpoly_set_coeff_fmpz_ui(a, ci, mi, V->Z);
                fmpz_mpoly_set_coeff_fmpz_ui(b, cj, mj, V->Z);
                fmpz_mpoly_mul(r, fi, a, V->Z);
                fmpz_mpoly_mul(a, fj, b, V->Z);
                fmpz_mpoly_sub(h, r, a, V->Z);
            }
            fmpz_mpoly_quasidivrem_ideal(scl, qv, r, h, dv, nc, V->Z);
            if (!fmpz_mpoly_is_zero(r, V->Z)) J->failed = 1;
        }
    }
    flint_free(ex);
    fmpz_mpoly_clear(h, V->Z); fmpz_mpoly_clear(r, V->Z); fmpz_mpoly_clear(a, V->Z); fmpz_mpoly_clear(b, V->Z);
    fmpz_clear(scl); fmpz_clear(c); fmpz_clear(ci); fmpz_clear(cj);
    for (slong k = 0; k < nc; k++) { fmpz_mpoly_clear(qv[k], V->Z); flint_free(qv[k]); }
    flint_free(qv); flint_free(dv);
}

/* `pairs`: certificates (a) and (b); 0: (b) alone -- every input reduces to
 * 0 by C over Z -- the one check the unproven lift keeps (C loaded as the
 * reducer set without building its S-pairs). */
static int gf_verify_basis(Gf* V, const fmpz_mpoly_struct* C, slong nc,
                           const fmpz_mpoly_struct* Fz, slong n, const fmpz_mpoly_ctx_struct* Zc,
                           int pairs) {
    if (pairs) {
        fmpz_mpoly_t h; fmpz_mpoly_init(h, V->Z);
        for (slong k = 0; k < nc; k++) {
            fmpz_mpoly_set(h, C + k, V->Z);
            gf_add(V, h, (ulong)fmpz_mpoly_total_degree_si(C + k, V->Z));   /* h: swapped empty */
        }
        fmpz_mpoly_clear(h, V->Z);
    } else {
        for (slong k = 0; k < nc; k++) {
            gf_grow(V);
            slong j = V->nb++;
            fmpz_mpoly_init(V->zb + j, V->Z);
            fmpz_mpoly_set(V->zb + j, C + k, V->Z);
            fmpz_mpoly_get_term_exp_ui(V->lm + j * V->nv, V->zb + j, 0, V->Z);
            V->sugar[j] = 0;
            V->active[j] = 1;
        }
    }
    if (V->ndead) {                     /* the live pairs only (their order is immaterial) */
        slong w = 0;
        for (slong k = 0; k < V->np; k++) {
            if (V->P[k].dead) { flint_free(V->P[k].lcm); continue; }
            V->P[w++] = V->P[k];
        }
        V->np = w; V->ndead = 0;
    }
    GfVerifyJob J;
    J.V = V; J.Fz = Fz; J.Zc = Zc; J.n = n; J.P = V->P; J.np = pairs ? V->np : 0;
    J.ntask = MP_PAR_MAX; J.failed = 0;
    /* work: enough that every worker is used when there are pairs to share */
    mp_parallel_for(gf_verify_task, &J, J.ntask, (n + V->np > 8) ? 1e12 : 0.0);
    return !J.failed && !tc_deadline_passed();
}

/* A batch of GF(p) images, computed on worker threads. */
#define GF_IMG_BATCH 16
typedef struct {
    ulong p; slong k; int taken;
    int how;                    /* GF_IMG_FULL, _LEARNED, _REPLAYED, _MISSED */
    nmod_mpoly_ctx_t Mc; nmod_mpoly_struct* A;
} GfImg;
enum { GF_IMG_FULL = 0, GF_IMG_LEARNED, GF_IMG_REPLAYED, GF_IMG_MISSED };
typedef struct {
    const fmpz_mpoly_struct* Fz; slong n; const fmpz_mpoly_ctx_struct* Zc; int ord; slong nv;
    GfImg s[GF_IMG_BATCH]; slong nb;
    /* F4's trace: replayed by every image when T is set (read only, shared
     * by the workers); learned by image 0 when `learn` (a batch of one) */
    const GbF4Trace* T; int learn; GbF4Trace* learned;
    int full_first;             /* image 0 from scratch: the trace's witness */
    int tgen;                   /* the trace generation the batch replayed */
} GfImgJob;

static void gf_img_task(void* vctx, int64_t lo, int64_t hi, int chunk) {
    (void)chunk;
    GfImgJob* B = vctx;
    for (int64_t t = lo; t < hi; t++) {
        GfImg* I = B->s + t;
        nmod_mpoly_ctx_init(I->Mc, B->nv, (ordering_t)B->ord, I->p);
        I->A = NULL; I->taken = 0; I->how = GF_IMG_FULL;
        int64_t pi0 = gbp_on ? gbp_now_ns() : 0;
        slong k = -3;
        if (B->learn && t == 0) {
            k = gf_mod_image_trace(B->Fz, B->n, B->Zc, I->p, I->Mc, &I->A, NULL, &B->learned);
            I->how = GF_IMG_LEARNED;
        } else if (B->T && !(B->full_first && t == 0)) {
            k = gf_mod_image_trace(B->Fz, B->n, B->Zc, I->p, I->Mc, &I->A, B->T, NULL);
            I->how = k == -3 ? GF_IMG_MISSED : GF_IMG_REPLAYED;
        }
        if (k == -3) {                  /* no trace, or it failed here: from scratch */
            k = gf_mod_image(B->Fz, B->n, B->Zc, B->ord, I->p, I->Mc, &I->A);
            if (I->how == GF_IMG_LEARNED) I->how = GF_IMG_FULL;
        }
        I->k = k;
        if (gbp_on) {
            if (I->how == GF_IMG_LEARNED) {
                GBP_COUNT(GBC_IMG_LEARNED, 1);
                GBP_COUNT(GBC_IMG_LEARN_NS, gbp_now_ns() - pi0);
            }
            if (I->how == GF_IMG_MISSED) GBP_COUNT(GBC_IMG_MISSED, 1);
            if (I->how == GF_IMG_REPLAYED) {
                GBP_COUNT(GBC_IMG_REPLAYED, 1);
                GBP_COUNT(GBC_IMG_REPLAY_NS, gbp_now_ns() - pi0);
            }
        }
        gf_prof_image(pi0, I->p);
    }
}

static void gf_img_batch_clear(GfImgJob* B) {
    for (slong t = 0; t < B->nb; t++) {
        GfImg* I = B->s + t;
        if (I->A) {
            for (slong i = 0; i < I->k; i++) nmod_mpoly_clear(I->A + i, I->Mc);
            flint_free(I->A);
        }
        nmod_mpoly_ctx_clear(I->Mc);
    }
    B->nb = 0;
}

/* Certificate (c') for a Lex candidate: each element reduces to 0 by the
 * certified DRL basis Dm of I, so <G> lies in I.  Parallel over the
 * elements, as gf_verify_task. */
typedef struct {
    const Gf* Dm; const fmpz_mpoly_struct* C; const fmpz_mpoly_ctx_struct* Zc; slong nc;
    slong ntask; volatile int failed;
} GfMembJob;

static void gf_memb_task(void* vctx, int64_t lo, int64_t hi, int chunk) {
    (void)chunk;
    GfMembJob* J = vctx;
    const Gf* V = J->Dm;
    slong nv = V->nv;
    fmpz_mpoly_t h; fmpz_mpoly_init(h, V->Z);
    ulong* ex = flint_malloc((size_t)nv * sizeof(ulong));
    ulong* ws = flint_malloc((size_t)(2 * nv) * sizeof(ulong));
    for (int64_t task = lo; task < hi; task++)
        for (slong w = (slong)task; w < J->nc && !J->failed; w += J->ntask) {
            if (tc_deadline_passed()) { J->failed = 1; break; }
            const fmpz_mpoly_struct* f = J->C + w;
            fmpz_mpoly_zero(h, V->Z);
            for (slong t = 0; t < f->length; t++) {
                fmpz_mpoly_get_term_exp_ui(ex, f, t, J->Zc);
                fmpz_mpoly_push_term_fmpz_ui(h, f->coeffs + t, ex, V->Z);
            }
            fmpz_mpoly_sort_terms(h, V->Z);
            fmpz_mpoly_combine_like_terms(h, V->Z);
            /* the content-controlled normal form by the minimal (active)
             * DRL basis, polling the deadline every 64 steps.  FLINT's
             * quasidivrem_ideal is one uninterruptible call whose
             * coefficients explode here: eco-9's Lex basis over Q ran
             * 24 CPU-minutes inside it, past a 60 s TimeConstrained */
            int exp = 0;
            gf_reduce_z_ws(V, h, -1, 1, NULL, ws, &exp);
            if (exp || !fmpz_mpoly_is_zero(h, V->Z)) J->failed = 1;
        }
    flint_free(ex); flint_free(ws);
    fmpz_mpoly_clear(h, V->Z);
}

static int gf_verify_member(const Gf* Dm, const fmpz_mpoly_struct* C, slong nc, const fmpz_mpoly_ctx_struct* Zc) {
    GfMembJob J;
    J.Dm = Dm; J.C = C; J.Zc = Zc; J.nc = nc; J.ntask = MP_PAR_MAX; J.failed = 0;
    mp_parallel_for(gf_memb_task, &J, J.ntask, nc > 1 ? 1e12 : 0.0);
    return !J.failed && !tc_deadline_passed();
}

static int gf_modular_on = 1;
/* GroebnerBasis[..., Method -> "F4"]: > 0 while a call runs that must take
 * the multi-modular routes (F4 at every prime) instead of the direct
 * fraction-free run over Q -- as gf_modular_on == 2, but a nesting counter
 * registered with the TimeConstrained unwind registry. */
static int gf_force_modular_depth = 0;
int* gb_flint_force_modular_counter(void) { return &gf_force_modular_depth; }
static long gf_modular_hits = 0;
long gb_flint_modular_route(int on) { gf_modular_on = on; return gf_modular_hits; }

static double dbg_f4, dbg_rr, dbg_ver, dbg_crt;

/* F4's learn-and-replay trace in the lift (G3.4): on for the degree orders
 * unless Method -> "F5" or "Buchberger" asked for another engine, or
 * MATHILDA_GB_TRACE=off (A/B).  Read per call. */
static int gf_trace_enabled(int ord) {
    if (ord == ORD_LEX || *gb_f5_counter() > 0 || !gb_f4_active()) return 0;
    const char* e = getenv("MATHILDA_GB_TRACE");
    return !(e && strcmp(e, "off") == 0);
}
/* Tests: the next n replayed images are treated as failed predictions (the
 * lift recomputes them from scratch), and the count of replayed images. */
static int gf_trace_inject = 0;
static long gf_trace_replays = 0, gf_trace_misses = 0;
void gb_flint_trace_inject_failures(int n) { gf_trace_inject = n > 0 ? n : 0; }
long gb_flint_trace_replays(void) { return gf_trace_replays; }
long gb_flint_trace_misses(void) { return gf_trace_misses; }
/* The largest prime below p (p > 3). */
static ulong gf_prevprime(ulong p) {
    p = (p & 1) ? p - 2 : p - 1;
    while (!n_is_prime(p)) p -= 2;
    return p;
}
/* The lift's prime size with the trace: MATHILDA_GB_QPRIME_BITS=31|62. */
static int gf_qprime_bits(void) {
    const char* e = getenv("MATHILDA_GB_QPRIME_BITS");
    return e && atoi(e) == 62 ? 62 : 31;
}

/* The element states of the lift (gf_lift), and the size of each
 * element's reconstruction sample. */
#define GF_RR_SAMPLES 4
#define GF_RR_STRIDE 8
/* the slack (bits) that makes a reconstruction look settled (gf_lift) */
#define GF_RR_SLACK 16
enum { GF_EL_OPEN = 0, GF_EL_NEW, GF_EL_CHECKED };

/* 1 when the integer polynomial c (Z context), reduced mod p and made monic,
 * is the image a (Mc: the same order and variables). */
static int gf_agrees_mod(const fmpz_mpoly_struct* c, const fmpz_mpoly_ctx_struct* Z,
                         const nmod_mpoly_struct* a, const nmod_mpoly_ctx_struct* Mc, ulong* ex) {
    ulong p = Mc->mod.n;
    nmod_mpoly_t r; nmod_mpoly_init(r, Mc);
    for (slong t = 0; t < c->length; t++) {
        ulong v = fmpz_fdiv_ui(c->coeffs + t, p);
        if (!v) continue;
        fmpz_mpoly_get_term_exp_ui(ex, c, t, Z);
        nmod_mpoly_push_term_ui_ui(r, v, ex, Mc);
    }
    int agree = !nmod_mpoly_is_zero(r, Mc);
    if (agree) {
        nmod_mpoly_make_monic(r, r, Mc);
        agree = nmod_mpoly_equal(r, a, Mc);
    }
    nmod_mpoly_clear(r, Mc);
    return agree;
}

/* Free the lift's per-element state (any of it may be NULL). */
static void gf_lift_elems_clear(Gf* Zg, slong ne, fmpz_mpoly_struct** H, fmpz_mpoly_struct** C,
                                fmpz** Mi, char** st, slong** ftrm) {
    if (*H) { for (slong i = 0; i < ne; i++) fmpz_mpoly_clear(*H + i, Zg->Z); flint_free(*H); }
    if (*C) { for (slong i = 0; i < ne; i++) fmpz_mpoly_clear(*C + i, Zg->Z); flint_free(*C); }
    if (*Mi) _fmpz_vec_clear(*Mi, ne);
    flint_free(*st); flint_free(*ftrm);
    *H = NULL; *C = NULL; *Mi = NULL; *st = NULL; *ftrm = NULL;
}

/* The lifting loop.  Fz[0..n) integer polynomials in Zg's context (order
 * ord); the result C[0..*nc) is a candidate that passed certificates (a) and
 * (b): a Groebner basis over Q of an ideal containing <Fz>, primitive,
 * ascending, its leading monomials those of the GF(p) bases.  `want`: the
 * leading monomials it must have (nw of them), or NULL to take the first
 * prime's.  `hs`: decide certificate (c) on the reference and return -1
 * (nothing else done) when it fails.  `memb`: certificate (c'), every
 * candidate element in the ideal of that certified basis -- unless
 * `memb_d` > 0, the codimension of that ideal, and the candidate's leading
 * monomials leave exactly memb_d standard monomials: with (a) and (b) that
 * already makes the ideals equal (one contains the other, both of codimension
 * memb_d), and no element need be reduced.  Returns 1, 0 to decline, -1 as
 * said; *timed_out on the deadline.
 *
 * `unproven` (Method -> {..., "Certify" -> False}; the caller passes hs = 0
 * and memb = NULL): a candidate that reproduces the next prime's image is
 * accepted once every input reduces to 0 by it over Q -- (b) alone, no
 * S-pairs, no (c) / (c').  The unlucky-prime handling is unchanged.  A failed
 * check means more primes; the GF_UNPROVEN_MAX_FAILS-th withdraws the request
 * for the rest of the call and returns -3 (the caller then runs certified).
 * Images come in batches no larger than the worker count, so a serial run
 * computes no image past the one that settles the lift. */
static int gf_lift(Gf* Zg, const fmpz_mpoly_struct* Fz, slong n, int ord, int hs,
                   const ulong* want, slong nw, const Gf* memb, slong memb_d,
                   fmpz_mpoly_struct** Cout, slong* nc, int* timed_out, int unproven) {
    slong nv = Zg->nv;
    int done = 0;
    int unproven_fails = 0;
    slong bmax = GF_IMG_BATCH;
    if (unproven) {
        bmax = mp_parallel_width();
        if (bmax < 1) bmax = 1;
        if (bmax > GF_IMG_BATCH) bmax = GF_IMG_BATCH;
    }
    slong ne = -1, alt_ne = -1, misses = 0, unusable = 0;
    ulong* ref_lm = NULL; ulong* alt_lm = NULL;
    /* Element by element (G3.4): element i's residues H[i] modulo Mi[i], the
     * product of the primes merged into it; st[i] GF_EL_OPEN (merging), _NEW
     * (C[i] reconstructed, not yet met by a prime it was not built from) or
     * _CHECKED (C[i] agreed with such a prime: no more merging or
     * reconstruction).  The candidate is C once every element is checked --
     * each one met by a prime its reconstruction did not use, as the whole
     * candidate was before.  An element that disagrees reopens and merges on.
     * ftrm[i * GF_RR_SAMPLES ..]: the terms at which its last reconstructions
     * failed; they and its last term are the sample, reconstructed alone
     * first: when one still fails, the element is not attempted. */
    fmpz_mpoly_struct* H = NULL;                           /* CRT residues per element */
    fmpz_mpoly_struct* C = NULL;                           /* the reconstructions */
    fmpz* Mi = NULL; char* st = NULL; slong* ftrm = NULL; slong nchecked = 0;
    fmpz_t M; fmpz_init(M);                                /* every prime merged */
    fmpq_t rq; fmpq_init(rq);
    ulong* e1 = flint_malloc((size_t)nv * sizeof(ulong));
    ulong* e2 = flint_malloc((size_t)nv * sizeof(ulong));
    ulong p = UWORD(1) << 62;
    /* the images come in batches computed on worker threads: 1 (the
     * reference), then 2, 4, 8, 16 at a time */
    GfImgJob B; memset(&B, 0, sizeof B);
    B.Fz = Fz; B.n = n; B.Zc = Zg->Z; B.ord = ord; B.nv = nv;
    slong bnext = 0, bsize = 1;
    /* F4's trace: learned by the first image (a batch of its own), replayed
     * by the others.  A replay that succeeds has the learning prime's leading
     * monomials whatever they are -- an S-row that prime reduced to zero is
     * not reduced again -- so an unlucky learning prime would not show in
     * the replays.  The trace is therefore TRUSTED only once its leading
     * monomials are confirmed by a second prime computed from scratch: the
     * reference's votes (images from scratch with its leading monomials;
     * replays do not vote) reach two, or they are the known `want`.  Until
     * then the first image of each batch is computed from scratch (the
     * witness), and a replay is used only after it.  The trace is dropped
     * (and learned again from the next batch) when an untrusted trace meets
     * other leading monomials, when the reference is replaced (it was the
     * unlucky one), or when two replays have missed; tgen counts the drops,
     * and a replay of an earlier generation is recomputed from scratch */
    GbF4Trace* T = NULL;
    int relearn = 0, tmiss = 0, trusted = 0, tgen = 0;
    ulong tprime = 0;                   /* the prime the trace was learned at */
    slong ref_votes = 0;
    /* Whether to learn at all.  Learning costs one F4 run, which on some
     * families is twice the Automatic engine's image (noon-8: 1.3 s against
     * 0.6 s), and pays only over the images after it.  So the first two
     * images come from the Automatic engine at 62-bit primes, and a
     * reconstruction is tried: when every element already has one (noon-n:
     * 47-bit coefficients), one more image settles the lift and nothing is
     * learned; otherwise the next batch learns and the images from then on
     * are replays at primes below 2^31 (the reduction, then the whole
     * replayed image, is dense-kernel arithmetic there; at 62 bits an image
     * halves the primes but costs as much as two of them: the symbolic work
     * of an image from scratch does not shrink with the prime, a replay has
     * none).  pgen: the last prime handed out; p62 the last 62-bit one
     * (a learning that gives no trace -- past MATHILDA_GB_TRACE_MB, or F4
     * declined -- returns to the 62-bit primes and the Automatic engine). */
    int want_trace = gf_trace_enabled(ord), decided = !want_trace, learning = 0;
    slong nmerged = 0;
    ulong pgen = p, p62 = p;
    for (slong it = 0; it < GF_MOD_PRIMES && !done; it++) {
        if (tc_deadline_passed()) { *timed_out = 1; break; }
        if (bnext == B.nb) {
            gf_img_batch_clear(&B);
            B.nb = relearn ? 1 : bsize;
            B.learn = relearn; B.T = relearn ? NULL : T; B.learned = NULL;
            B.full_first = !relearn && T && !trusted; B.tgen = tgen;
            for (slong t = 0; t < B.nb; t++) {
                pgen = pgen < (UWORD(1) << 32) ? gf_prevprime(pgen) : n_nextprime(pgen, 1);
                if (pgen >= (UWORD(1) << 32)) p62 = pgen;
                B.s[t].p = pgen;
            }
            double q0 = GF_CLOCK();
            mp_parallel_for(gf_img_task, &B, B.nb, B.nb > 1 ? 1e12 : 0.0);
            dbg_f4 += GF_CLOCK() - q0;
            if (B.learn) {
                relearn = 0; tmiss = 0; trusted = 0;
                T = B.learned; B.learned = NULL; tprime = B.s[0].p;
                if (!T) { learning = 0; pgen = p62; }   /* no trace: as before G3.4 */
                if (T && gbp_on && (int64_t)gb_f4_trace_bytes(T) > gbp_cnt[GBC_TRACE_BYTES])
                    gbp_cnt[GBC_TRACE_BYTES] = (int64_t)gb_f4_trace_bytes(T);
            }
            bnext = 0;
            if (bsize < bmax) bsize *= 2;
            if (bsize > bmax) bsize = bmax;
        }
        GfImg* I = B.s + bnext++;
        p = I->p;
        int stale = I->how == GF_IMG_REPLAYED && (B.tgen != tgen || !trusted);
        int inject = I->how == GF_IMG_REPLAYED && !stale && gf_trace_inject > 0 && I->k > 0;
        if (stale || inject) {
            /* a replay of a dropped (or not yet trusted) trace, or (tests) a
             * replay taken as failed: recomputed from scratch */
            if (inject) gf_trace_inject--;
            if (I->A) {
                for (slong i = 0; i < I->k; i++) nmod_mpoly_clear(I->A + i, I->Mc);
                flint_free(I->A); I->A = NULL;
            }
            I->k = gf_mod_image(Fz, n, Zg->Z, ord, p, I->Mc, &I->A);
            I->how = inject ? GF_IMG_MISSED : GF_IMG_FULL;
        }
        if (I->how == GF_IMG_REPLAYED) gf_trace_replays++;
        if (I->how == GF_IMG_MISSED) {
            gf_trace_misses++;
            if (++tmiss >= 2) { gb_f4_trace_free(T); T = NULL; B.T = NULL; relearn = 1; tgen++; }
        }
        if (gbp_verbose())
            fprintf(stderr, "  Q image p = %lu (%d bits): %s, %ld elements; trace %s, reference votes %ld\n",
                    (unsigned long)p, (int)FLINT_BIT_COUNT(p),
                    I->how == GF_IMG_LEARNED ? "learned" : I->how == GF_IMG_REPLAYED ? "replayed"
                    : I->how == GF_IMG_MISSED ? "replay missed, from scratch" : "from scratch",
                    (long)I->k, T ? (trusted ? "trusted" : "unconfirmed") : "none", (long)ref_votes);
        nmod_mpoly_ctx_struct* Mc = I->Mc;
        nmod_mpoly_struct* A = I->A; I->A = NULL; I->taken = 1;
        slong k = I->k;
        if (k == -2) { *timed_out = 1; break; }
        if (k <= 0) {                     /* unusable, or the unit ideal mod p */
           
            if (k == -1 && ne < 0 && ++misses >= 2) break;    /* the unit ideal: exact engine */
            if (++unusable >= 8) break;
            continue;
        }
        ulong* lm = flint_malloc((size_t)(k * nv) * sizeof(ulong));
        for (slong i = 0; i < k; i++) nmod_mpoly_get_term_exp_ui(lm + i * nv, A + i, 0, Mc);
        int same;
        if (ne < 0 && want)                   /* the leading monomials are known */
            same = nw == k && memcmp(lm, want, (size_t)(k * nv) * sizeof(ulong)) == 0;
        else
            same = ne < 0 || (ne == k && memcmp(lm, ref_lm, (size_t)(k * nv) * sizeof(ulong)) == 0);
        if (!same) {
            int is_alt = !want && alt_ne == k && memcmp(lm, alt_lm, (size_t)(k * nv) * sizeof(ulong)) == 0;
            if (!is_alt && T && !trusted) {
                /* the trace may come from an unlucky prime: not replayed again */
                gb_f4_trace_free(T); T = NULL; B.T = NULL; relearn = 1; tgen++;
            }
            if (!is_alt) {
                flint_free(alt_lm); alt_lm = lm; alt_ne = k; lm = NULL;
                for (slong i = 0; i < k; i++) nmod_mpoly_clear(A + i, Mc);
                flint_free(A);
                if (++misses >= 8) break;
                continue;
            }
            /* the reference was the unlucky one: start over from here */
            gf_lift_elems_clear(Zg, ne, &H, &C, &Mi, &st, &ftrm);
            nchecked = 0;
            flint_free(ref_lm); ref_lm = NULL; ne = -1;
            flint_free(alt_lm); alt_lm = NULL; alt_ne = -1;
            ref_votes = 1;                         /* the alternative's; this image votes below */
            nmerged = 0;
            if (T && tprime == p) trusted = 0;     /* learned here: kept, voted for below */
            else if (T || learning) {              /* the trace came from the unlucky prime */
                gb_f4_trace_free(T); T = NULL; B.T = NULL; relearn = 1; tgen++;
            }
        }
        if (ne < 0) {                                       /* the reference */
            ne = k; ref_lm = lm; lm = NULL;
            H = flint_malloc((size_t)k * sizeof(fmpz_mpoly_struct));
            C = flint_malloc((size_t)k * sizeof(fmpz_mpoly_struct));
            for (slong i = 0; i < k; i++) { fmpz_mpoly_init(H + i, Zg->Z); fmpz_mpoly_init(C + i, Zg->Z); }
            Mi = _fmpz_vec_init(k);
            for (slong i = 0; i < k; i++) fmpz_one(Mi + i);
            st = flint_calloc((size_t)k, 1);
            ftrm = flint_malloc((size_t)(k * GF_RR_SAMPLES) * sizeof(slong));
            for (slong i = 0; i < k * GF_RR_SAMPLES; i++) ftrm[i] = -1;
            nchecked = 0;
            fmpz_one(M);
            if (hs) {
                /* certificate (c), on the reference's leading monomials (the
                 * candidate's, when it is accepted): decided before any
                 * lifting, so an ideal it cannot certify costs two GF(p)
                 * bases */
                fmpz_poly_t NJ, NI; fmpz_poly_init(NJ); fmpz_poly_init(NI);
                int to = 0;
                int hph = gbp_switch(GBP_Q_HILBERT);
                int okj = gf_hilbert_num(NJ, ref_lm, ne, nv, nv);
                int oki = okj && gf_homog_hilbert(NI, Fz, n, Zg->Z, n_nextprime(UWORD(1) << 61, 1), &to);
                int eq = oki && fmpz_poly_equal(NI, NJ);
                fmpz_poly_clear(NJ); fmpz_poly_clear(NI);
                gbp_switch(hph);
                if (to) *timed_out = 1;
                if (!eq || to) {
                    for (slong i = 0; i < k; i++) nmod_mpoly_clear(A + i, Mc);
                    flint_free(A);
                    if (!to && okj && oki) done = -1;
                    break;
                }
            }
        }
        flint_free(lm);
        /* a vote for the reference's leading monomials (the known ones count
         * as confirmed); replays do not vote */
        if (I->how != GF_IMG_REPLAYED) ref_votes += (want && ref_votes == 0) ? 2 : 1;
        if (T && !trusted && ref_votes >= 2) trusted = 1;
        /* the new reconstructions first meet this prime's image */
        int lph = gbp_switch(GBP_Q_CHECK);
        for (slong i = 0; i < ne; i++) {
            if (st[i] != GF_EL_NEW) continue;
            if (gf_agrees_mod(C + i, Zg->Z, A + i, Mc, e1)) { st[i] = GF_EL_CHECKED; nchecked++; }
            else { st[i] = GF_EL_OPEN; fmpz_mpoly_zero(C + i, Zg->Z); }
        }
        if (nchecked == ne) {
            /* the candidate: certificates (a) and (b); unproven: (b) alone */
            Gf V; gf_init(&V, 0, 0, nv, ord);
            double v0 = GF_CLOCK();
            gbp_switch(GBP_Q_VERIFY);
            int cert = gf_verify_basis(&V, C, ne, Fz, n, Zg->Z, !unproven);
            if (unproven && cert && gf_unproven_injected_failure()) cert = 0;
            if (unproven && !cert && !tc_deadline_passed()
                && ++unproven_fails >= GF_UNPROVEN_MAX_FAILS) {
                /* the cheap check keeps failing: certified from here */
                gf_unproven_withdraw();
                done = -3;
            }
            if (unproven && cert) gf_unproven_hits++;
            if (cert && memb) {
                /* (c'') zero-dimensional: Q[x]/<C> and Q[x]/I have one
                 * dimension, I lies in <C> by (b), so they are equal */
                int counted = memb_d > 0 &&
                              gf_count_standard(ref_lm, ne, nv, nv, memb_d) == memb_d;
                if (!counted) cert = gf_verify_member(memb, C, ne, Zg->Z);
            }
            dbg_ver += GF_CLOCK() - v0;
            GF_TRACE("[mod] nv %ld cert %d at %ld bits, %ld elements\n", (long)nv, cert, (long)fmpz_bits(M), (long)ne);
            if (!cert && tc_deadline_passed()) *timed_out = 1;
            gf_clear(&V);
            if (cert && gbp_on) gf_prof_lifted(C, ne, Zg->Z, M, p);
            if (cert) {
                *Cout = C; *nc = ne; C = NULL; done = 1;
            } else {
                /* not a basis after all: every element merges on */
                for (slong i = 0; i < ne; i++) { st[i] = GF_EL_OPEN; fmpz_mpoly_zero(C + i, Zg->Z); }
                nchecked = 0;
            }
            if (done || *timed_out) {
                for (slong i = 0; i < ne; i++) nmod_mpoly_clear(A + i, Mc);
                flint_free(A);
                gbp_switch(lph);
                break;
            }
        }
        /* CRT in this prime, for the open elements */
        gbp_switch(GBP_Q_CRT);
        GBP_COUNT(GBC_PRIMES_CRT, 1);
        double c0 = GF_CLOCK();
        for (slong i = 0; i < ne; i++) {
            if (st[i] != GF_EL_OPEN) continue;
            ulong minv = n_invmod(fmpz_fdiv_ui(Mi + i, p), p);
            gf_crt_merge(H + i, Zg->Z, Mi + i, A + i, Mc, minv, e1, e2, ord);
            fmpz_mul_ui(Mi + i, Mi + i, p);
        }
        fmpz_mul_ui(M, M, p);
        nmerged++;
        for (slong i = 0; i < ne; i++) nmod_mpoly_clear(A + i, Mc);
        flint_free(A);
        dbg_crt += GF_CLOCK() - c0;
        /* reconstruct the open elements (each sampled first: the term its
         * last attempt failed at).  At every prime: the images are the cost,
         * and no image is spent past the point the candidate first exists */
        gbp_switch(GBP_Q_RR);
        double r0 = GF_CLOCK();
        for (slong i = 0; i < ne; i++) {
            if (st[i] != GF_EL_OPEN || fmpz_bits(Mi + i) < 64) continue;
            slong* fs = ftrm + i * GF_RR_SAMPLES;
            int pass = 1;
            for (int q = 0; q < GF_RR_SAMPLES + GF_RR_STRIDE && pass; q++) {
                slong t = q < GF_RR_SAMPLES ? fs[q]
                                            : H[i].length - 1 - (q - GF_RR_SAMPLES) * H[i].length / GF_RR_STRIDE;
                if (t >= 0 && t < H[i].length) pass = fmpq_reconstruct_fmpz(rq, H[i].coeffs + t, Mi + i);
            }
            if (!pass) { GBP_COUNT(GBC_RR_SKIPS, 1); continue; }
            GBP_COUNT(GBC_RR_TRIES, 1);
            slong at = -1;
            int okq = gf_rr_poly(C + i, H + i, Zg->Z, Mi + i, e1, &at);
            if (okq) st[i] = GF_EL_NEW;
            else {
                fmpz_mpoly_zero(C + i, Zg->Z);
                /* the failing term joins the sample (oldest out) */
                memmove(fs + 1, fs, (GF_RR_SAMPLES - 1) * sizeof(slong));
                fs[0] = at;
            }
        }
        dbg_rr += GF_CLOCK() - r0;
        if (!decided && nmerged >= 2) {
            /* learn when an element is still open after two images, or its
             * reconstruction has no slack: a random residue reconstructs to
             * some fraction near the bound more often than not, while a
             * settled element's coefficients sit well inside it */
            decided = 1;
            int open = 0;
            for (slong i = 0; i < ne && !open; i++) {
                if (st[i] == GF_EL_OPEN) { open = 1; break; }
                flint_bitcnt_t cb = 0;
                for (slong t = 0; t < C[i].length; t++) {
                    flint_bitcnt_t b = fmpz_bits(C[i].coeffs + t);
                    if (b > cb) cb = b;
                }
                open = 2 * cb + 3 + GF_RR_SLACK > fmpz_bits(Mi + i);
            }
            if (open) {
                relearn = learning = 1;
                if (gf_qprime_bits() == 31) pgen = UWORD(1) << 31;
            }
        }
        gbp_switch(lph);
    }
    gf_img_batch_clear(&B);
    gb_f4_trace_free(T);
    gf_lift_elems_clear(Zg, ne, &H, &C, &Mi, &st, &ftrm);
    flint_free(ref_lm); flint_free(alt_lm);
    flint_free(e1); flint_free(e2);
    fmpz_clear(M);
    fmpq_clear(rq);
    return done;
}

/* The driver, for ord ORD_DEGREVLEX or ORD_DEGLEX over Q.  1 with *out (the
 * reduced basis, ascending, primitive), 0 to decline.
 *
 * When certificate (c) fails -- <F^h> has components at infinity that I^h
 * does not (cyclic-n, noon-n) -- and the order is DRL, the leading monomials
 * of I come instead from the homogeneous ideal K = <F^h> (t last): a GF(p)
 * basis of K is lifted the same way and certified by (a) and (b) alone,
 * since for a homogeneous ideal (c) holds by construction (its Hilbert
 * function over Q is at most that mod p, which is the candidate's).  A DRL
 * basis of K dehomogenises (t = 1) to a basis of I, so LT(I) is known
 * exactly; a candidate for I that passes (a) and (b) and has those leading
 * monomials has HF_<G> = HF_I with I inside <G>: it is I's basis. */
static int gf_modular_degree(GBPoly* const* F, size_t nF, const GBPoly* f0, int ord,
                             GBPoly*** out, size_t* out_n, int* timed_out,
                             Gf* load, slong** load_idx, slong* load_n) {
    slong nv = f0->n_vars;
    *timed_out = 0;
    if (!gf_modular_on || getenv("MATHILDA_GB_MODULAR_OFF")) return 0;
    dbg_f4 = dbg_rr = dbg_ver = dbg_crt = 0;
    double t0 = GF_CLOCK(); (void)t0;
    int ph = gbp_switch(GBP_CONV_GB);
    Gf Zg; gf_init(&Zg, 0, 0, nv, ord);                   /* the integer inputs, in ord */
    fmpz_mpoly_struct* Fz = flint_malloc((size_t)(nF ? nF : 1) * sizeof(fmpz_mpoly_struct));
    slong n = 0;
    for (size_t i = 0; i < nF; i++) {
        if (!F[i]->n_terms) continue;
        fmpz_mpoly_init(Fz + n, Zg.Z);
        gf_from_gbpoly(&Zg, Fz + n, F[i], 0);
        gf_normalise(&Zg, Fz + n);
        n++;
    }
    fmpz_mpoly_struct* C = NULL; slong nc = 0;
    gbp_switch(GBP_Q_OTHER);
    /* Method -> {..., "Certify" -> False}: the images and the input check
     * alone; anything short of a basis (a withdrawn request, no agreement)
     * runs the certified lift below */
    int r = 0;
    if (gb_flint_unproven_active())
        r = gf_lift(&Zg, Fz, n, ord, 0, NULL, 0, NULL, 0, &C, &nc, timed_out, 1);
    if (r != 1 && !*timed_out)
        r = gf_lift(&Zg, Fz, n, ord, 1, NULL, 0, NULL, 0, &C, &nc, timed_out, 0);
    if (r < 0 && !*timed_out && ord == ORD_DEGREVLEX) {
        /* through K = <F^h> */
        Gf Zh; gf_init(&Zh, 0, 0, nv + 1, ORD_DEGREVLEX);
        fmpz_mpoly_struct* Fh = flint_malloc((size_t)(n ? n : 1) * sizeof(fmpz_mpoly_struct));
        ulong* ex = flint_malloc((size_t)(nv + 1) * sizeof(ulong));
        for (slong i = 0; i < n; i++) {
            slong d = fmpz_mpoly_total_degree_si(Fz + i, Zg.Z);
            fmpz_mpoly_init(Fh + i, Zh.Z);
            for (slong t = 0; t < Fz[i].length; t++) {
                fmpz_mpoly_get_term_exp_ui(ex, Fz + i, t, Zg.Z);
                ulong s = 0;
                for (slong v = 0; v < nv; v++) s += ex[v];
                ex[nv] = (ulong)d - s;
                fmpz_mpoly_push_term_fmpz_ui(Fh + i, Fz[i].coeffs + t, ex, Zh.Z);
            }
            fmpz_mpoly_sort_terms(Fh + i, Zh.Z);
        }
        fmpz_mpoly_struct* CK = NULL; slong nk = 0;
        int rk = gf_lift(&Zh, Fh, n, ORD_DEGREVLEX, 0, NULL, 0, NULL, 0, &CK, &nk, timed_out, 0);
        if (rk == 1) {
            /* LT(I): the dehomogenised leading monomials, minimal, ascending */
            ulong* L = flint_malloc((size_t)((nk ? nk : 1) * nv) * sizeof(ulong));
            slong nl = 0;
            for (slong i = 0; i < nk; i++) {
                fmpz_mpoly_get_term_exp_ui(ex, CK + i, 0, Zh.Z);
                memcpy(L + nl * nv, ex, (size_t)nv * sizeof(ulong));
                nl++;
            }
            char* keep = flint_malloc((size_t)(nl ? nl : 1));
            slong nm = 0;
            for (slong i = 0; i < nl; i++) {
                keep[i] = 1;
                for (slong j = 0; j < nl && keep[i]; j++) {
                    if (j == i) continue;
                    int eq = memcmp(L + j * nv, L + i * nv, (size_t)nv * sizeof(ulong)) == 0;
                    if (gf_divides(L + j * nv, L + i * nv, nv) && (!eq || j < i)) keep[i] = 0;
                }
                if (keep[i]) memmove(L + (nm++) * nv, L + i * nv, (size_t)nv * sizeof(ulong));
            }
            flint_free(keep);
            /* ascending in DRL, as the GF(p) bases are sorted */
            for (slong i = 1; i < nm; i++)
                for (slong j = i; j > 0 && gf_cmp(L + (j - 1) * nv, L + j * nv, nv, ORD_DEGREVLEX) < 0; j--) {
                    memcpy(ex, L + j * nv, (size_t)nv * sizeof(ulong));
                    memcpy(L + j * nv, L + (j - 1) * nv, (size_t)nv * sizeof(ulong));
                    memcpy(L + (j - 1) * nv, ex, (size_t)nv * sizeof(ulong));
                }
            r = gf_lift(&Zg, Fz, n, ord, 0, L, nm, NULL, 0, &C, &nc, timed_out, 0);
            flint_free(L);
            for (slong i = 0; i < nk; i++) fmpz_mpoly_clear(CK + i, Zh.Z);
            flint_free(CK);
        } else r = 0;
        for (slong i = 0; i < n; i++) fmpz_mpoly_clear(Fh + i, Zh.Z);
        flint_free(Fh); flint_free(ex);
        gf_clear(&Zh);
    }
    int done = r == 1;
    gbp_switch(GBP_CONV_GB);
    if (done && load) {
        /* into the caller's engine state (Q, the same order): the basis as
         * its reducer set, indices ascending */
        ulong* ex = flint_malloc((size_t)nv * sizeof(ulong));
        *load_idx = flint_malloc((size_t)(nc ? nc : 1) * sizeof(slong));
        for (slong i = 0; i < nc; i++) {
            gf_grow(load);
            slong k = load->nb++;
            fmpz_mpoly_init(load->zb + k, load->Z);
            for (slong t = 0; t < C[i].length; t++) {
                fmpz_mpoly_get_term_exp_ui(ex, C + i, t, Zg.Z);
                fmpz_mpoly_push_term_fmpz_ui(load->zb + k, C[i].coeffs + t, ex, load->Z);
            }
            fmpz_mpoly_get_term_exp_ui(load->lm + k * nv, load->zb + k, 0, load->Z);
            load->sugar[k] = 0;
            load->active[k] = 1;
            (*load_idx)[i] = k;
        }
        *load_n = nc;
        flint_free(ex);
    }
    if (done) {
        if (out) {
            GBPoly** R = malloc((size_t)(nc ? nc : 1) * sizeof(GBPoly*));
            for (slong i = 0; i < nc; i++) R[i] = gf_zpoly_to_gbpoly(C + i, Zg.Z, Zg.tmp, f0);
            *out = R; *out_n = (size_t)nc;
        }
        gf_modular_hits++;
        for (slong i = 0; i < nc; i++) fmpz_mpoly_clear(C + i, Zg.Z);
        flint_free(C);
    }
    for (slong i = 0; i < n; i++) fmpz_mpoly_clear(Fz + i, Zg.Z);
    flint_free(Fz);
    gf_clear(&Zg);
    GF_TRACE("[mod] %s %.2f ms: f4 %.2f crt %.2f rr %.2f verify %.2f\n", done ? "OK" : "declined", 1000*(GF_CLOCK()-t0), 1000*dbg_f4, 1000*dbg_crt, 1000*dbg_rr, 1000*dbg_ver);
    gbp_switch(ph);
    return done;
}

/* The exact reduced DRL basis of F into Dg (Q, DRL): the certified modular
 * route, else the fraction-free engine.  As gf_engine. */
static int gf_drl_exact(Gf* Dg, GBPoly* const* F, size_t n, const GBPoly* f0, slong** idx, slong* nd,
                        int* timed_out) {
    if (gf_modular_degree(F, n, f0, ORD_DEGREVLEX, NULL, NULL, timed_out, Dg, idx, nd)) return 1;
    if (*timed_out) return 0;
    return gf_engine(Dg, F, n, 0, idx, nd, timed_out);
}


/* Lex over Q, any dimension, multi-modular: the reduced Lex basis mod p per
 * prime (FGLM from the F4 DRL basis when zero-dimensional, F4 in Lex
 * otherwise), lifted as in the degree orders, and CERTIFIED by (a) and (b)
 * -- a Lex Groebner basis of an ideal containing I -- and (c'): every
 * element reduces to 0 by the certified DRL basis of I, so the ideal it
 * generates lies in I; or, for a zero-dimensional I, (c''): its staircase has
 * as many monomials as I's.  Then it is I's reduced Lex basis. */
static int gf_modular_lex(GBPoly* const* F, size_t nF, const GBPoly* f0, GBPoly*** out, size_t* out_n,
                          int* timed_out) {
    slong nv = f0->n_vars;
    *timed_out = 0;
    if (!gf_modular_on || getenv("MATHILDA_GB_MODULAR_OFF")) return 0;
    Gf Dg; gf_init(&Dg, 0, 0, nv, ORD_DEGREVLEX);
    slong* didx = NULL; slong nd = 0;
    int done = 0;
    int retry = 0;
    if (gf_modular_degree(F, nF, f0, ORD_DEGREVLEX, NULL, NULL, timed_out, &Dg, &didx, &nd)) {
        int unit = 0;
        for (slong i = 0; i < nd && !unit; i++) unit = gf_is_unit(&Dg, didx[i]);
        /* read after the DRL basis: a request withdrawn there is certified */
        int unp = gb_flint_unproven_active();
        if (!unit) {
            Gf Zg; gf_init(&Zg, 0, 0, nv, ORD_LEX);
            fmpz_mpoly_struct* Fz = flint_malloc((size_t)(nF ? nF : 1) * sizeof(fmpz_mpoly_struct));
            slong n = 0;
            for (size_t i = 0; i < nF; i++) {
                if (!F[i]->n_terms) continue;
                fmpz_mpoly_init(Fz + n, Zg.Z);
                gf_from_gbpoly(&Zg, Fz + n, F[i], 0);
                gf_normalise(&Zg, Fz + n);
                n++;
            }
            fmpz_mpoly_struct* C = NULL; slong nc = 0;
            /* the codimension of I, when it is zero-dimensional: the
             * certified DRL basis's standard monomials.  Unproven (the DRL
             * basis above was accepted the same way): no (c') / (c''), the
             * Lex candidate is checked by (b) alone */
            slong dcount = 0;
            if (!unp) {
                GfMon St; gfm_init(&St, nv);
                if (gf_staircase(&Dg, didx, nd, &St, WORD(1) << 22)) dcount = St.n;
                gfm_clear(&St);
            }
            int r = gf_lift(&Zg, Fz, n, ORD_LEX, 0, NULL, 0, unp ? NULL : &Dg, dcount, &C, &nc,
                            timed_out, unp);
            if (r == -3) retry = 1;
            if (r == 1) {
                GBPoly** R = malloc((size_t)(nc ? nc : 1) * sizeof(GBPoly*));
                for (slong i = 0; i < nc; i++) R[i] = gf_zpoly_to_gbpoly(C + i, Zg.Z, Zg.tmp, f0);
                *out = R; *out_n = (size_t)nc; done = 1;
                for (slong i = 0; i < nc; i++) fmpz_mpoly_clear(C + i, Zg.Z);
                flint_free(C);
            }
            for (slong i = 0; i < n; i++) fmpz_mpoly_clear(Fz + i, Zg.Z);
            flint_free(Fz);
            gf_clear(&Zg);
        }
    }
    flint_free(didx);
    gf_clear(&Dg);
    /* the unproven Lex candidate kept failing its input check: the request
     * is withdrawn, and the whole route runs again certified -- the DRL basis
     * it certifies against included */
    if (retry && !done && !*timed_out) return gf_modular_lex(F, nF, f0, out, out_n, timed_out);
    return done;
}

/* ------------------------------------------------------------------ */
/*  Entry                                                              */
/* ------------------------------------------------------------------ */

/* Lex over GF(p), zero-dimensional: the DRL basis by F4, then FGLM mod p
 * (gf_fglm_mod_drl: the sparse shape-position path, else the dense run on
 * the border-recursion multiplication matrices) -- Lex directly suffers the
 * intermediate degree growth of Lex even without coefficient growth
 * (cyclic-5 mod 32003: 96 ms in Lex F4).  1 with *out, 0 to decline
 * (positive-dimensional, D > gf_fglm_mod_maxd, a denominator divisible by p). */
static int gf_lex_mod_fglm(GBPoly* const* F, size_t n, ulong p, const GBPoly* f0,
                           GBPoly*** out, size_t* out_n, GBWordBasis** wout, int* timed_out) {
    slong nv = f0->n_vars;
    Gf G; gf_init(&G, 1, p, nv, ORD_DEGREVLEX);
    slong* idx = NULL; slong ng = 0;
    int done = 0;
    if (gf_engine(&G, F, n, p, &idx, &ng, timed_out)) {
        int unit = 0;
        for (slong i = 0; i < ng && !unit; i++) unit = gf_is_unit(&G, idx[i]);
        GfMon S; gfm_init(&S, nv);
        int ph = gbp_switch(GBP_FGLM);
        if (unit && wout) {
            *wout = gf_word_basis(&G, idx, ng, 1, (int)nv); done = 1;
        } else if (unit) {
            *out = malloc(sizeof(GBPoly*)); (*out)[0] = gf_one_gbpoly(f0); *out_n = 1; done = 1;
        } else if (gf_staircase(&G, idx, ng, &S, gf_fglm_mod_maxd(nv))) {
            GfFglm R;
            int fr = gf_fglm_mod_drl(&G, idx, ng, &S, &R, 0, 0, NULL);
            if (fr < 0) *timed_out = 1;
            if (fr > 0) {
                gbp_switch(GBP_CONV_GB);
                Gf L; gf_init(&L, 1, p, nv, ORD_LEX);
                GBPoly** Rv = wout ? NULL : malloc((size_t)(R.nrel ? R.nrel : 1) * sizeof(GBPoly*));
                for (slong k = 0; k < R.nrel; k++) {
                    gf_grow(&L);
                    slong j = L.nb++;
                    nmod_mpoly_init(L.mb + j, L.M);
                    nmod_mpoly_push_term_ui_ui(L.mb + j, 1, R.rel_ex + k * nv, L.M);
                    for (slong i = 0; i < R.rel_n[k]; i++)
                        if (R.rel_c[k][i])
                            nmod_mpoly_push_term_ui_ui(L.mb + j, nmod_neg(R.rel_c[k][i], L.M->mod),
                                                       R.stair.ex + i * nv, L.M);
                    nmod_mpoly_sort_terms(L.mb + j, L.M);
                    if (Rv) Rv[k] = gf_to_gbpoly(&L, j, f0);
                }
                if (wout) {
                    slong* li = flint_malloc((size_t)(R.nrel ? R.nrel : 1) * sizeof(slong));
                    for (slong k = 0; k < R.nrel; k++) li[k] = k;
                    *wout = gf_word_basis(&L, li, R.nrel, 0, (int)nv);
                    flint_free(li);
                } else {
                    *out = Rv; *out_n = (size_t)R.nrel;
                }
                done = 1;
                gf_clear(&L);
                gff_clear(&R);
            }
        }
        gfm_clear(&S);
        gbp_switch(ph);
    }
    flint_free(idx);
    gf_clear(&G);
    return done;
}

/* Whether the budgeted direct run over Q is tried before the lift (degree
 * orders).  It pays where the lift has fixed costs it does not: the
 * certified lift's Hilbert check and exact verification (cyclic-5 certified:
 * 4.1 ms with it, 7.4 ms without; noon-4 2.2 against 6.9).  The unproven
 * lift has none of them, and since G3.4 its images after the first two are
 * replays: there the attempt never won on the small benchmark-272 rows, and
 * cost up to half the call when it failed (reimer-4: 9.4 ms with it, 4.7
 * without; cyclic-5, which it finishes, 4.1 against 1.8).  So it is skipped
 * when the unproven lift is in force.  MATHILDA_GB_DIRECT=off|on (A/B). */
static int gf_direct_first(void) {
    const char* e = getenv("MATHILDA_GB_DIRECT");
    if (e && strcmp(e, "off") == 0) return 0;
    if (e && strcmp(e, "on") == 0) return 1;
    return !gb_flint_unproven_active();
}

/* The common driver: F rational GBPolys (one order), p = 0 for Q. */
/* wout (GF(p) only, else NULL): the answer in words when the route that
 * answers is one of the GF(p) engine routes (gb_flint_buchberger_mod_words);
 * *out is then left alone. */
static int gf_basis(GBPoly* const* F, size_t n, ulong p, GBPoly*** out, size_t* out_n,
                    GBWordBasis** wout) {
    if (!gf_enabled() || n == 0) return 0;
    gf_sfglm_skip = 0;
    const GBPoly* f0 = NULL;
    for (size_t i = 0; i < n; i++) if (F[i]->n_terms) { f0 = F[i]; break; }
    if (!f0) { *out = NULL; *out_n = 0; return 1; }          /* the zero ideal */
    if (f0->n_vars < 1) return 0;
    int ord = gf_flint_order(f0->order, f0->wmat, f0->n_vars);
    if (ord < 0) return 0;
    for (size_t i = 0; i < n; i++)
        for (size_t t = 0; t < F[i]->n_terms * (size_t)F[i]->n_vars; t++)
            if (F[i]->exps[t] < 0) return 0;
    int timed_out = 0;
    GBPoly** R = NULL;
    slong nr = 0;
    /* a degree order over Q: a small system directly (the fraction-free run
     * under a work budget: a few dozen pairs, small coefficients), else
     * multi-modular, certified */
    if (!p && (ord == ORD_DEGREVLEX || ord == ORD_DEGLEX) && gf_modular_on != 2
        && gf_force_modular_depth == 0 && gf_direct_first()) {
        Gf L; gf_init(&L, 0, 0, f0->n_vars, ord);
        L.budget_pairs = GF_DEG_BUDGET_PAIRS; L.budget_bits = GF_DEG_BUDGET_BITS;
        L.budget_seconds = GF_DEG_BUDGET_SECONDS;
        slong* idx = NULL;
        int dph = gbp_switch(GBP_Q_DIRECT);
        int ok = gf_engine(&L, F, n, 0, &idx, &nr, &timed_out);
        gbp_switch(dph);
        if (ok) {
            int unit = 0;
            for (slong i = 0; i < nr && !unit; i++) unit = gf_is_unit(&L, idx[i]);
            if (unit) nr = 1;
            R = malloc((size_t)(nr ? nr : 1) * sizeof(GBPoly*));
            for (slong i = 0; i < nr; i++)
                R[i] = unit ? gf_one_gbpoly(f0) : gf_to_gbpoly(&L, idx[i], f0);
        }
        flint_free(idx);
        gf_clear(&L);
        if (ok) { *out = R; *out_n = (size_t)nr; return 1; }
        if (timed_out) { tc_note_deadline(); return 0; }   /* no slower route now */
        R = NULL; nr = 0;
    }
    if (!p && (ord == ORD_DEGREVLEX || ord == ORD_DEGLEX)) {
        size_t nm = 0;
        int ok = gf_modular_degree(F, n, f0, ord, &R, &nm, &timed_out, NULL, NULL, NULL);
        if (ok) { *out = R; *out_n = nm; return 1; }
        if (timed_out) { tc_note_deadline(); return 0; }   /* no slower route now */
        R = NULL;
    }
    /* Lex over Q in several variables.  A small system is cheapest computed
     * directly; the run is given a work budget, and only when it is exceeded
     * (the coefficient growth Lex suffers) does the basis come from the DRL
     * basis by FGLM, for a zero-dimensional ideal. */
    if (!p && ord == ORD_LEX && f0->n_vars >= 2 && !getenv("MATHILDA_GB_FGLM_OFF")) {
        size_t ns = 0;
        int ok = gf_lex_shape(F, n, f0, &R, &ns, &timed_out);
        if (ok) { *out = R; *out_n = ns; return 1; }
        if (timed_out) { tc_note_deadline(); return 0; }   /* no slower route now */
        R = NULL;
    }
    if (!p && ord == ORD_LEX && f0->n_vars >= 2 && !getenv("MATHILDA_GB_FGLM_OFF") && gf_modular_on != 2
        && gf_force_modular_depth == 0) {
        Gf L; gf_init(&L, 0, 0, f0->n_vars, ORD_LEX);
        L.budget_pairs = GF_LEX_BUDGET_PAIRS; L.budget_bits = GF_LEX_BUDGET_BITS;
        slong* idx = NULL;
        int dph = gbp_switch(GBP_Q_DIRECT);
        int ok = gf_engine(&L, F, n, 0, &idx, &nr, &timed_out);
        gbp_switch(dph);
        if (ok) {
            int unit = 0;
            for (slong i = 0; i < nr && !unit; i++) unit = gf_is_unit(&L, idx[i]);
            if (unit) nr = 1;
            R = malloc((size_t)(nr ? nr : 1) * sizeof(GBPoly*));
            for (slong i = 0; i < nr; i++)
                R[i] = unit ? gf_one_gbpoly(f0) : gf_to_gbpoly(&L, idx[i], f0);
        }
        flint_free(idx);
        gf_clear(&L);
        if (ok) { *out = R; *out_n = (size_t)nr; return 1; }
        if (timed_out) { tc_note_deadline(); return 0; }   /* no slower route now */
        R = NULL; nr = 0;
    }
    if (!p && ord == ORD_LEX && f0->n_vars >= 2 && !getenv("MATHILDA_GB_FGLM_OFF")) {
        size_t nm = 0;
        int ok = gf_modular_lex(F, n, f0, &R, &nm, &timed_out);
        if (ok) { *out = R; *out_n = nm; return 1; }
        if (timed_out) { tc_note_deadline(); return 0; }   /* no slower route now */
        R = NULL;
    }
    if (!p && ord == ORD_LEX && f0->n_vars >= 2 && !getenv("MATHILDA_GB_FGLM_OFF")) {
        Gf Dg; gf_init(&Dg, 0, 0, f0->n_vars, ORD_DEGREVLEX);
        slong* idx = NULL; slong nd = 0;
        int ok = gf_drl_exact(&Dg, F, n, f0, &idx, &nd, &timed_out);
        int handled = 0;
        if (ok) {
            int unit = 0;
            for (slong i = 0; i < nd && !unit; i++) unit = gf_is_unit(&Dg, idx[i]);
            if (unit) {
                R = malloc(sizeof(GBPoly*)); R[0] = gf_one_gbpoly(f0); nr = 1; handled = 1;
            } else {
                fmpz_mpoly_struct* B = NULL; slong nb = 0;
                if (gf_fglm(&Dg, idx, nd, &B, &nb)) {
                    R = malloc((size_t)(nb ? nb : 1) * sizeof(GBPoly*));
                    for (slong k = 0; k < nb; k++) {
                        R[k] = gf_zpoly_to_gbpoly(B + k, Dg.Z, Dg.tmp, f0);
                        fmpz_mpoly_clear(B + k, Dg.Z);
                    }
                    flint_free(B);
                    nr = nb; handled = 1;
                }
            }
        }
        flint_free(idx);
        gf_clear(&Dg);
        if (handled) { *out = R; *out_n = (size_t)nr; return 1; }
        if (timed_out) { tc_note_deadline(); return 0; }   /* no slower route now */
    }
    if (p && ord == ORD_LEX && f0->n_vars >= 2 && !getenv("MATHILDA_GB_FGLM_OFF")) {
        size_t nm = 0;
        int ok = gf_lex_mod_fglm(F, n, p, f0, &R, &nm, wout, &timed_out);
        if (ok && wout && *wout) return 1;
        if (ok) { *out = R; *out_n = nm; return 1; }
        if (timed_out) { tc_note_deadline(); return 0; }   /* no slower route now */
        R = NULL;
    }
    Gf G; gf_init(&G, p != 0, p, f0->n_vars, ord);
    slong* idx = NULL;
    int ok = gf_engine(&G, F, n, p, &idx, &nr, &timed_out);
    int oph = gbp_switch(GBP_CONV_GB);
    GBWordBasis* W = NULL;
    if (ok) {
        int unit = 0;
        for (slong i = 0; i < nr && !unit; i++) unit = gf_is_unit(&G, idx[i]);
        if (wout && p) {
            W = gf_word_basis(&G, idx, nr, unit, f0->n_vars);
        } else {
            if (unit) nr = 1;
            R = malloc((size_t)(nr ? nr : 1) * sizeof(GBPoly*));
            for (slong i = 0; i < nr; i++)
                R[i] = unit ? gf_one_gbpoly(f0) : gf_to_gbpoly(&G, idx[i], f0);
        }
    }
    flint_free(idx);
    gf_clear(&G);
    gbp_switch(oph);
    if (timed_out) tc_note_deadline();       /* records the timeout; nothing is held */
    if (!ok) return 0;
    if (W) { *wout = W; return 1; }
    *out = R;
    *out_n = (size_t)nr;
    return 1;
}

int gb_flint_buchberger(GBPoly* const* F, size_t n, GBPoly*** out, size_t* out_n) {
    return gf_basis(F, n, 0, out, out_n, NULL);
}

/* The Krull dimension of K[X]/<lms>, a monomial ideal given by its nl
 * generators (rows of nv exponents): the size of the largest set U of
 * variables such that no generator is supported inside U.  A depth-first
 * search over the variables, keeping a candidate set and pruning when even
 * adding every remaining variable cannot beat the best so far.  The
 * dimension of an ideal and of its initial ideal agree, so this is the
 * dimension of the solution set. */
static int gf_mono_dim_rec(const ulong* lms, slong nl, slong nv, slong v,
                           ulong* inU, int size, int best) {
    if (size + (int)(nv - v) <= best) return best;
    if (v == nv) return size;
    /* take x_v into U when no generator then lies inside U */
    inU[v] = 1;
    int ok = 1;
    for (slong i = 0; i < nl && ok; i++) {
        const ulong* l = lms + i * nv;
        if (!l[v]) continue;
        int inside = 1;
        for (slong w = 0; w <= v && inside; w++) if (l[w] && !inU[w]) inside = 0;
        for (slong w = v + 1; w < nv && inside; w++) if (l[w]) inside = 0;
        if (inside) ok = 0;
    }
    if (ok) best = gf_mono_dim_rec(lms, nl, nv, v + 1, inU, size + 1, best);
    inU[v] = 0;
    return gf_mono_dim_rec(lms, nl, nv, v + 1, inU, size, best);
}

/* The quotient ring Q[X]/<F>, for the eigenvalue method of NSolve: the
 * certified reduced DRL basis (FLINT engine) and, when the ideal is
 * zero-dimensional, its standard monomials.
 *
 *   1: zero-dimensional.  *B_out: d exponent rows of n_vars ints (row 0 is
 *      the monomial 1); *G_out: the reduced basis, nG_out elements (GBPolys
 *      shaped like F[0], integer coefficients), for the caller's normal
 *      forms.  The unit ideal is d = 0 with no basis.
 *   2: positive-dimensional; *dim_out is the dimension of the solution set.
 *   0: decline (no FLINT, or the basis could not be computed in time).
 *
 * The multiplication matrices are deliberately not built here: exact normal
 * forms over Q (coefficients of hundreds of digits for Katsura-9) were most
 * of an NSolve, and the numerical method only needs them in floating point,
 * which the caller builds from the basis by the border recursion. */
int gb_flint_quotient(GBPoly* const* F, size_t n, int** B_out, int* d_out,
                      GBPoly*** G_out, size_t* nG_out, int* dim_out) {
    *B_out = NULL; *d_out = 0; *G_out = NULL; *nG_out = 0; *dim_out = 0;
    if (!gf_enabled() || n == 0) return 0;
    const GBPoly* f0 = NULL;
    for (size_t i = 0; i < n; i++) if (F[i]->n_terms) { f0 = F[i]; break; }
    if (!f0 || f0->n_vars < 1) return 0;
    for (size_t i = 0; i < n; i++)
        for (size_t t = 0; t < F[i]->n_terms * (size_t)F[i]->n_vars; t++)
            if (F[i]->exps[t] < 0) return 0;
    int timed_out = 0, done = 0;
    slong nv = f0->n_vars;
    Gf Dg; gf_init(&Dg, 0, 0, nv, ORD_DEGREVLEX);
    slong* idx = NULL; slong nd = 0;
    if (gf_drl_exact(&Dg, F, n, f0, &idx, &nd, &timed_out)) {
        int unit = 0;
        for (slong i = 0; i < nd && !unit; i++) unit = gf_is_unit(&Dg, idx[i]);
        if (unit) {
            done = 1;                                     /* no solutions */
        } else {
            /* the leading monomials, and a pure power of every variable
             * (zero-dimensional) or the dimension */
            ulong* lms = flint_malloc((size_t)((nd ? nd : 1) * nv) * sizeof(ulong));
            for (slong i = 0; i < nd; i++)
                memcpy(lms + i * nv, Dg.lm + idx[i] * nv, (size_t)nv * sizeof(ulong));
            ulong* inU = flint_calloc((size_t)nv, sizeof(ulong));
            int dim = gf_mono_dim_rec(lms, nd, nv, 0, inU, 0, -1);
            flint_free(inU);
            if (dim > 0) {
                *dim_out = dim; done = 2;
            } else {
                /* the staircase lies in the box of the pure powers: its
                 * product bounds the count (saturating) */
                slong box = 1;
                for (slong v = 0; v < nv; v++) {
                    ulong lo = 0;
                    for (slong i = 0; i < nd; i++) {
                        const ulong* l = lms + i * nv;
                        int pure = l[v] > 0;
                        for (slong w = 0; w < nv && pure; w++) if (w != v && l[w]) pure = 0;
                        if (pure && (lo == 0 || l[v] < lo)) lo = l[v];
                    }
                    if (lo == 0) { box = -1; break; }     /* cannot happen: dim 0 */
                    if (box > WORD_MAX / (slong)lo) box = WORD_MAX; else box *= (slong)lo;
                }
                GfMon S; gfm_init(&S, nv);
                if (box > 0 && gf_staircase(&Dg, idx, nd, &S, box)) {
                    slong D = S.n;
                    int* B = malloc(sizeof(int) * (size_t)(D * nv));
                    for (slong i = 0; i < D * nv; i++) B[i] = gb_exp_from_u64(S.ex[i]);
                    GBPoly** G = malloc(sizeof(GBPoly*) * (size_t)(nd ? nd : 1));
                    for (slong i = 0; i < nd; i++) G[i] = gf_to_gbpoly(&Dg, idx[i], f0);
                    *B_out = B; *d_out = (int)D; *G_out = G; *nG_out = (size_t)nd;
                    done = 1;
                }
                gfm_clear(&S);
            }
            flint_free(lms);
        }
    }
    flint_free(idx);
    gf_clear(&Dg);
    if (timed_out) tc_note_deadline();
    return done;
}


/* CoefficientDomain -> InexactNumbers: the reduced Lex basis of a
 * zero-dimensional ideal over Q with coefficients justified to `bits` bits,
 * by DRL + numeric FGLM (gf_fglm_inexact).  0 declines (not Lex, not
 * zero-dimensional, no MPFR, or the precision could not be justified): the
 * caller computes the exact basis and rounds it. */
int gb_flint_lex_inexact(GBPoly* const* F, size_t n, long bits,
                         GBPoly*** out, size_t* out_n) {
#ifdef USE_MPFR
    if (!gf_enabled() || n == 0 || bits < 1) return 0;
    const GBPoly* f0 = NULL;
    for (size_t i = 0; i < n; i++) if (F[i]->n_terms) { f0 = F[i]; break; }
    if (!f0 || f0->n_vars < 2) return 0;
    if (gf_flint_order(f0->order, f0->wmat, f0->n_vars) != ORD_LEX) return 0;
    for (size_t i = 0; i < n; i++)
        for (size_t t = 0; t < F[i]->n_terms * (size_t)F[i]->n_vars; t++)
            if (F[i]->exps[t] < 0) return 0;
    int timed_out = 0, done = 0;
    Gf Dg; gf_init(&Dg, 0, 0, f0->n_vars, ORD_DEGREVLEX);
    slong* idx = NULL; slong nd = 0;
    if (gf_drl_exact(&Dg, F, n, f0, &idx, &nd, &timed_out)) {
        int unit = 0;
        for (slong i = 0; i < nd && !unit; i++) unit = gf_is_unit(&Dg, idx[i]);
        if (!unit) {
            GBPoly** G = NULL; slong ng = 0;
            if (gf_fglm_inexact(&Dg, idx, nd, bits, f0, &G, &ng)) {
                *out = G; *out_n = (size_t)ng; done = 1;
            }
        }
    }
    flint_free(idx);
    gf_clear(&Dg);
    if (timed_out) tc_note_deadline();
    return done;
#else
    (void)F; (void)n; (void)bits; (void)out; (void)out_n;
    return 0;
#endif
}


int gb_flint_has_order(GBOrder order, const GBWeightMatrix* wmat, int n_vars) {
    return gf_flint_order(order, wmat, n_vars) >= 0;
}

int gb_flint_buchberger_mod(GBPoly* const* F, size_t n, uint64_t p,
                            GBPoly*** out, size_t* out_n) {
    if (p < 2 || p > (uint64_t)UWORD_MAX || !n_is_prime((ulong)p)) return 0;
    return gf_basis(F, n, (ulong)p, out, out_n, NULL);
}

int gb_flint_buchberger_mod_words(GBPoly* const* F, size_t n, uint64_t p,
                                  GBPoly*** out, size_t* out_n, GBWordBasis** wout) {
    *wout = NULL;
    if (p < 2 || p > (uint64_t)UWORD_MAX || !n_is_prime((ulong)p)) return 0;
    return gf_basis(F, n, (ulong)p, out, out_n, wout);
}

/* ------------------------------------------------------------------ */
/*  Services for the Q(params) route (gb_ratfun.c)                     */
/* ------------------------------------------------------------------ */

int gb_flint_nmod_basis(const nmod_mpoly_struct* F, slong n, const nmod_mpoly_ctx_t M,
                        nmod_mpoly_struct** B, slong* nb, int* timed_out) {
    slong nv = M->minfo->nvars;
    ulong p = M->mod.n;
    *B = NULL; *nb = 0; *timed_out = 0;
    Gf G; gf_init(&G, 1, p, nv, (int)M->minfo->ord);
    ulong* ex = flint_malloc((size_t)(nv ? nv : 1) * sizeof(ulong));
    /* into G's own context term by term (the engine consumes its inputs) */
    nmod_mpoly_struct* in = flint_malloc((size_t)(n ? n : 1) * sizeof(nmod_mpoly_struct));
    for (slong i = 0; i < n; i++) {
        nmod_mpoly_init(in + i, G.M);
        for (slong t = 0; t < F[i].length; t++) {
            nmod_mpoly_get_term_exp_ui(ex, F + i, t, M);
            nmod_mpoly_push_term_ui_ui(in + i, F[i].coeffs[t], ex, G.M);
        }
        nmod_mpoly_sort_terms(in + i, G.M);
        nmod_mpoly_combine_like_terms(in + i, G.M);
    }
    slong* idx = NULL; slong nr = 0;
    int ok = gf_engine_mod_polys(&G, in, n, &idx, &nr, timed_out);
    if (ok) {
        nmod_mpoly_struct* R = flint_malloc((size_t)(nr ? nr : 1) * sizeof(nmod_mpoly_struct));
        for (slong i = 0; i < nr; i++) {
            const nmod_mpoly_struct* g = G.mb + idx[i];
            nmod_mpoly_init(R + i, M);
            for (slong t = 0; t < g->length; t++) {
                nmod_mpoly_get_term_exp_ui(ex, g, t, G.M);
                nmod_mpoly_push_term_ui_ui(R + i, g->coeffs[t], ex, M);
            }
            nmod_mpoly_sort_terms(R + i, M);
            nmod_mpoly_combine_like_terms(R + i, M);
            nmod_mpoly_make_monic(R + i, R + i, M);
        }
        *B = R; *nb = nr;
    }
    flint_free(idx);
    flint_free(ex);
    gf_clear(&G);
    return ok;
}

slong gb_flint_count_standard(const ulong* lms, slong nl, slong nv, slong maxd) {
    return gf_count_standard(lms, nl, nv, nv, maxd);
}

slong gb_flint_homog_count(const fmpz_mpoly_struct* Fz, slong n, const fmpz_mpoly_ctx_struct* Zc,
                           ulong p, slong maxd, int* timed_out) {
    *timed_out = 0;
    return gf_homog_count(Fz, n, Zc, p, maxd, timed_out);
}

#else  /* !USE_FLINT */

long gb_flint_shape_route(int on) { (void)on; return 0; }
long gb_flint_modular_route(int on) { (void)on; return 0; }
void gb_flint_trace_inject_failures(int n) { (void)n; }
long gb_flint_trace_replays(void) { return 0; }
long gb_flint_trace_misses(void) { return 0; }
static int gf_force_modular_depth_stub = 0;
int* gb_flint_force_modular_counter(void) { return &gf_force_modular_depth_stub; }

int gb_flint_quotient(GBPoly* const* F, size_t n, int** B_out, int* d_out,
                      GBPoly*** G_out, size_t* nG_out, int* dim_out) {
    (void)F; (void)n; *B_out = NULL; *d_out = 0; *G_out = NULL; *nG_out = 0; *dim_out = 0;
    return 0;
}

int gb_flint_lex_inexact(GBPoly* const* F, size_t n, long bits,
                         GBPoly*** out, size_t* out_n) {
    (void)F; (void)n; (void)bits; (void)out; (void)out_n; return 0;
}

int gb_flint_buchberger(GBPoly* const* F, size_t n, GBPoly*** out, size_t* out_n) {
    (void)F; (void)n; (void)out; (void)out_n; return 0;
}
int gb_flint_buchberger_mod(GBPoly* const* F, size_t n, uint64_t p,
                            GBPoly*** out, size_t* out_n) {
    (void)F; (void)n; (void)p; (void)out; (void)out_n; return 0;
}
int gb_flint_buchberger_mod_words(GBPoly* const* F, size_t n, uint64_t p,
                                  GBPoly*** out, size_t* out_n, GBWordBasis** wout) {
    (void)F; (void)n; (void)p; (void)out; (void)out_n; *wout = NULL; return 0;
}
int gb_flint_has_order(GBOrder order, const GBWeightMatrix* wmat, int n_vars) {
    (void)order; (void)wmat; (void)n_vars; return 0;
}

#endif /* USE_FLINT */

void gb_word_basis_free(GBWordBasis* W) {
    if (!W) return;
    free(W->start); free(W->exps); free(W->coefs);
    free(W);
}
