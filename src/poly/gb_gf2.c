/*
 * gb_gf2.c -- the GF(2) Groebner engine (G3.6).  See gb_gf2.h for the two
 * layers and their contracts.
 *
 * LAYER 1: THE BIT MATRIX (gb_gf2_matrix)
 *
 * A row is a dense bitset over the round's columns, column c in bit c & 63
 * of word c >> 6.  F4's matrix has the Faugere-Lachartre shape: the pivot
 * block A (one reducer row per pivot column, upper unitriangular), the
 * S-rows below it.
 *
 *  Phase 1, the S-rows by A.  The pivot columns are taken k at a time
 *  (k <= 8).  The k rows of a chunk are first reduced among themselves so
 *  that each is 1 at its own pivot column and 0 at the chunk's other ones;
 *  then the 2^k XOR combinations of them are tabulated in Gray-code order
 *  (one row XOR per entry), and every S-row whose k bits in the chunk are b
 *  is cleared there by ONE XOR with table entry b -- the Method of Four
 *  Russians.  A chunk only few S-rows reach is done row by row instead (the
 *  table would cost more than it saves).
 *
 *  Phase 2, the remainders (the D block, columns na..): their reduced
 *  echelon form by M4RI Gaussian elimination -- up to k pivots found in a
 *  sweep over the columns (each candidate row reduced lazily by the pivots
 *  found before it in the sweep), the pivots reduced among themselves, then
 *  one table XOR for every other row, above and below.
 *
 *  The XOR runs over whole words (the AVX2 build of the same loop where the
 *  CPU has it: gb_dense.c's dispatch).  The result is the reduced echelon
 *  form of the remainders' span, which is unique: the same new elements as
 *  the word kernels of gb_f4.c, whose arithmetic at p = 2 is that of 64-bit
 *  accumulators holding 0 or 1.
 *
 * LAYER 2: THE BOOLEAN ENGINE (gb_gf2_boolean)
 *
 * When every variable the input uses has its field equation x^2 + x among
 * the inputs, the ideal I contains the field equations FE, so
 * I = <pi(F)> + FE with pi the square-free reduction (x^k -> x).  Work in
 * B = GF(2)[x]/FE: a monomial is a set of variables (variable v is bit
 * 63 - v, so the lexicographic order is the integer order), u * t = u | t.
 *
 *  - The theory (Brickenstein's boolean Groebner bases): a reduced Groebner
 *    basis G_B of pi(I) in B, with FE, is a Groebner basis of I in GF(2)[x]
 *    for any monomial order (x^2 > x always), and the reduced one is G_B
 *    plus x_v^2 + x_v for every used variable v that is not a leading
 *    monomial of G_B (x_v^2 is divisible by a square-free leading monomial
 *    only through x_v or 1; the tail x_v is reducible only by those).
 *  - F4 in B is F4 in GF(2)[x] on G_B + FE with the FE rows folded in.
 *    The pairs: (g, h) with lcm LM(g) | LM(h); its halves u * g with
 *    u = lcm & ~LM(g) coprime to LM(g), so LM(u * g) = u | LM(g) (a tail
 *    product u | t divides u t < u LM(g)).  And (g, FE_v) for each v in
 *    LM(g), whose S-polynomial reduced by FE is the boolean product x_v * g
 *    (the pair with v outside LM(g) is coprime).  Gebauer-Moeller runs on
 *    the (g, h) pairs alone, as in gb_f4.c: a square-free lcm is never a
 *    multiple of x_v^2, so FE never enters the chain criterion; the FE pairs
 *    are all kept.  The selection degree is the full ring's: deg(lcm), and
 *    deg LM(g) + 1 for an FE pair (Lex: the sugar).
 *  - Symbolic preprocessing as gb_f4.c's (the shortest element whose
 *    leading monomial is a subset); the matrix is layer 1's.
 *  - The output: the minimal elements, tail-reduced (layer 1 without the
 *    echelon step: a normal form), with the field equations; ascending by
 *    leading monomial; each element's terms descending.
 *
 * TimeConstrained: tc_deadline_passed is polled every round, every 256
 * monomials of the symbolic preprocessing and every 16 chunks of the
 * matrix; on expiry everything is freed.
 */
#include "gb_gf2.h"

#ifdef USE_FLINT

#include <stdio.h>
#include <stdlib.h>
#include <string.h>

#include "core.h"           /* tc_deadline_passed */
#include "gb_prof.h"        /* MATHILDA_GB_PROFILE: the phase switches */

/* ------------------------------------------------------------------ */
/*  Switches                                                           */
/* ------------------------------------------------------------------ */

/* MATHILDA_GB_GF2: off (neither layer), matrix (layer 1 only), else both.
 * Read per call (tests change it). */
static int gf2_mode(void) {
    const char* e = getenv("MATHILDA_GB_GF2");
    if (e && strcmp(e, "off") == 0) return 0;
    if (e && strcmp(e, "matrix") == 0) return 1;
    return 2;
}
int gb_gf2_matrix_on(void) { return gf2_mode() >= 1; }
int gb_gf2_boolean_on(void) { return gf2_mode() >= 2; }

static long gf2_matrix_runs = 0, gf2_boolean_runs = 0;
long gb_gf2_matrix_runs(void) { return gf2_matrix_runs; }
long gb_gf2_boolean_runs(void) { return gf2_boolean_runs; }

/* The dense bit rows' cap in bytes (MATHILDA_GB_GF2_MB, default 1024). */
static double gf2_cap_bytes(void) {
    const char* e = getenv("MATHILDA_GB_GF2_MB");
    long mb = e ? atol(e) : 1024;
    if (mb < 0) mb = 0;
    return (double)mb * 1048576.0;
}

/* ------------------------------------------------------------------ */
/*  Bit operations                                                     */
/* ------------------------------------------------------------------ */

/* The builtin only where it is one instruction (a baseline x86-64 build
 * makes it a libgcc call, slower than the SWAR count below). */
static inline int g2_popcount(uint64_t x) {
#if (defined(__GNUC__) || defined(__clang__)) && (defined(__POPCNT__) || defined(__aarch64__))
    return __builtin_popcountll(x);
#else
    x = x - ((x >> 1) & UINT64_C(0x5555555555555555));
    x = (x & UINT64_C(0x3333333333333333)) + ((x >> 2) & UINT64_C(0x3333333333333333));
    x = (x + (x >> 4)) & UINT64_C(0x0F0F0F0F0F0F0F0F);
    return (int)((x * UINT64_C(0x0101010101010101)) >> 56);
#endif
}

/* index of the lowest set bit (x != 0) */
static inline int g2_ctz(uint64_t x) {
#if defined(__GNUC__) || defined(__clang__)
    return __builtin_ctzll(x);
#else
    int n = 0;
    while (!(x & 1)) { x >>= 1; n++; }
    return n;
#endif
}

static inline int g2_bit(const uint64_t* r, slong c) { return (int)((r[c >> 6] >> (c & 63)) & 1); }

/* The kk (<= 8) bits of row r at columns c..c+kk-1, bit j = column c + j. */
static inline unsigned g2_bits(const uint64_t* r, slong c, int kk) {
    slong w = c >> 6; int o = (int)(c & 63);
    uint64_t v = r[w] >> o;
    if (o + kk > 64) v |= r[w + 1] << (64 - o);
    return (unsigned)(v & ((UINT64_C(1) << kk) - 1));
}

/* d ^= s over n words; d = a ^ b over n words.  The AVX2 build is the same
 * loop compiled for AVX2 (the vectoriser does the rest), chosen once when the
 * compiler can build it and the CPU has it -- gb_dense.c's dispatch. */
#if defined(__GNUC__) && defined(__x86_64__) && !defined(_WIN32) && !defined(MATHILDA_NO_AVX2)
#define G2_HAVE_AVX2 1
__attribute__((target("avx2")))
static void g2_xor_avx2(uint64_t* restrict d, const uint64_t* restrict s, slong n) {
    for (slong i = 0; i < n; i++) d[i] ^= s[i];
}
__attribute__((target("avx2")))
static void g2_xor3_avx2(uint64_t* restrict d, const uint64_t* restrict a, const uint64_t* restrict b, slong n) {
    for (slong i = 0; i < n; i++) d[i] = a[i] ^ b[i];
}
#endif
static void g2_xor_scalar(uint64_t* restrict d, const uint64_t* restrict s, slong n) {
    for (slong i = 0; i < n; i++) d[i] ^= s[i];
}
static void g2_xor3_scalar(uint64_t* restrict d, const uint64_t* restrict a, const uint64_t* restrict b, slong n) {
    for (slong i = 0; i < n; i++) d[i] = a[i] ^ b[i];
}

typedef void (*g2_xor_t)(uint64_t*, const uint64_t*, slong);
typedef void (*g2_xor3_t)(uint64_t*, const uint64_t*, const uint64_t*, slong);
static g2_xor_t g2_xor = NULL;
static g2_xor3_t g2_xor3 = NULL;

static void g2_choose(void) {
    if (g2_xor) return;
    int avx = 0;
#ifdef G2_HAVE_AVX2
    const char* e = getenv("MATHILDA_GB_KERNEL");
    if (!(e && strcmp(e, "scalar") == 0)) {
        __builtin_cpu_init();
        avx = __builtin_cpu_supports("avx2") != 0;
    }
    if (avx) { g2_xor3 = g2_xor3_avx2; g2_xor = g2_xor_avx2; return; }
#endif
    (void)avx;
    g2_xor3 = g2_xor3_scalar;
    g2_xor = g2_xor_scalar;
}

const char* gb_gf2_kernel_name(void) {
    g2_choose();
#ifdef G2_HAVE_AVX2
    if (g2_xor == g2_xor_avx2) return "avx2";
#endif
    return "scalar";
}

/* M4RI's k for n rows: about log2(n) - 1, in [1, 8]. */
static int g2_k(slong n) {
    int k = 0;
    while (k < 10 && (WORD(1) << (k + 1)) <= n) k++;
    k -= 1;
    return k < 1 ? 1 : (k > 8 ? 8 : k);
}

/* ------------------------------------------------------------------ */
/*  Layer 1: the bit matrix                                            */
/* ------------------------------------------------------------------ */

int gb_gf2_matrix(slong ncols, slong na, const slong* prow,
                  uint32_t* const* pcol, const slong* plen,
                  slong nred, uint32_t* const* rcol, const slong* rlen, int echelon,
                  slong* nnew, uint32_t*** ncolp, slong** nlenp) {
    *nnew = 0; *ncolp = NULL; *nlenp = NULL;
    g2_choose();
    slong W = (ncols + 63) >> 6;
    if (W == 0) W = 1;
    /* the size: A from each pivot's word on, the S-rows, one table */
    double words = (double)nred * (double)W + 256.0 * (double)W;
    for (slong c = 0; c < na; c++) words += (double)(W - (c >> 6));
    if (words * 8.0 > gf2_cap_bytes()) return -1;
    for (slong c = 0; c < na; c++) if (prow[c] < 0) return -1;
    gf2_matrix_runs++;
    int ph = gbp_switch(GBP_RED_SPARSE);
    int ok = 1;
    uint64_t* Sb = flint_calloc((size_t)(nred ? nred : 1) * (size_t)W, sizeof(uint64_t));
    for (slong k = 0; k < nred; k++) {
        uint64_t* s = Sb + k * W;
        for (slong t = 0; t < rlen[k]; t++) {
            uint32_t c = rcol[k][t];
            s[c >> 6] ^= UWORD(1) << (c & 63);
        }
    }
    /* A: pivot column c's row from word c >> 6 on */
    slong* aoff = flint_malloc((size_t)(na + 1) * sizeof(slong));
    slong tot = 0;
    for (slong c = 0; c < na; c++) { aoff[c] = tot; tot += W - (c >> 6); }
    aoff[na] = tot;
    uint64_t* Ab = flint_calloc((size_t)(tot ? tot : 1), sizeof(uint64_t));
    for (slong c = 0; c < na; c++) {
        uint64_t* a = Ab + aoff[c];
        slong r = prow[c], base = c >> 6;
        for (slong t = 0; t < plen[r]; t++) {
            uint32_t cc = pcol[r][t];
            a[(cc >> 6) - base] ^= UWORD(1) << (cc & 63);
        }
    }
    /* Phase 1: the S-rows by A, k pivot columns at a time */
    int K = g2_k(nred);
    uint64_t* T = flint_malloc((size_t)(WORD(1) << K) * (size_t)W * sizeof(uint64_t));
    slong* act = flint_malloc((size_t)(nred ? nred : 1) * sizeof(slong));
    slong nchunk = 0;
    for (slong c0 = 0; c0 < na && ok; c0 += K) {
        if ((++nchunk & 15) == 0 && tc_deadline_passed()) { ok = 0; break; }
        int kk = (int)(na - c0 < K ? na - c0 : K);
        slong s0 = c0 >> 6, len = W - s0;
        slong nact = 0, nbits = 0;
        for (slong k = 0; k < nred; k++) {
            unsigned b = g2_bits(Sb + k * W, c0, kk);
            if (b) { act[nact++] = k; nbits += g2_popcount(b); }
        }
        if (!nact) continue;
        if ((WORD(1) << kk) + kk * kk / 2 + nact >= nbits) {
            /* few rows reach the chunk: row by row (a later chunk column may
             * be set by an earlier pivot of the chunk: tested live) */
            for (slong a = 0; a < nact; a++) {
                uint64_t* s = Sb + act[a] * W;
                for (int j = 0; j < kk; j++) {
                    slong c = c0 + j;
                    if (!g2_bit(s, c)) continue;
                    slong w = c >> 6;
                    g2_xor(s + w, Ab + aoff[c], W - w);
                }
            }
            continue;
        }
        /* the chunk's rows reduced among themselves: row j is then 1 at
         * c0 + j and 0 at the chunk's other columns (each is still a row of
         * A's span leading at its column) */
        for (int j = kk - 2; j >= 0; j--) {
            uint64_t* aj = Ab + aoff[c0 + j];
            slong bj = (c0 + j) >> 6;
            for (int j2 = j + 1; j2 < kk; j2++) {
                slong c2 = c0 + j2;
                if (!g2_bit(aj - bj, c2)) continue;
                slong w2 = c2 >> 6;
                g2_xor(aj + (w2 - bj), Ab + aoff[c2], W - w2);
            }
        }
        /* the Gray-code table over words s0..W-1: entry g is the XOR of the
         * rows j with bit j of g set */
        memset(T, 0, (size_t)len * sizeof(uint64_t));
        slong ntab = WORD(1) << kk;
        for (slong i = 1; i < ntab; i++) {
            slong g = i ^ (i >> 1), gp = (i - 1) ^ ((i - 1) >> 1);
            int j = g2_ctz((uint64_t)i);
            slong c = c0 + j, off = (c >> 6) - s0;
            uint64_t* dst = T + g * len;
            const uint64_t* src = T + gp * len;
            if (off) memcpy(dst, src, (size_t)off * sizeof(uint64_t));
            g2_xor3(dst + off, src + off, Ab + aoff[c], len - off);
        }
        for (slong a = 0; a < nact; a++) {
            uint64_t* s = Sb + act[a] * W;
            unsigned b = g2_bits(s, c0, kk);
            g2_xor(s + s0, T + (slong)b * len, len);
        }
    }
    flint_free(Ab); flint_free(aoff);
    if (!ok) {
        flint_free(Sb); flint_free(T); flint_free(act);
        gbp_switch(ph);
        return 0;
    }
    slong na0 = na >> 6;
    if (!echelon) {
        /* the normal forms, row by row */
        *nnew = nred;
        uint32_t** ncol = flint_malloc((size_t)(nred ? nred : 1) * sizeof(uint32_t*));
        slong* nlen = flint_malloc((size_t)(nred ? nred : 1) * sizeof(slong));
        for (slong k = 0; k < nred; k++) {
            const uint64_t* s = Sb + k * W;
            slong cnt = 0;
            for (slong w = na0; w < W; w++) cnt += g2_popcount(s[w]);
            nlen[k] = cnt;
            ncol[k] = flint_malloc((size_t)(cnt ? cnt : 1) * sizeof(uint32_t));
            slong q = 0;
            for (slong w = na0; w < W; w++)
                for (uint64_t x = s[w]; x; x &= x - 1) ncol[k][q++] = (uint32_t)((w << 6) + g2_ctz(x));
        }
        *ncolp = ncol; *nlenp = nlen;
        flint_free(Sb); flint_free(T); flint_free(act);
        gbp_switch(ph);
        return 1;
    }
    /* Phase 2: the reduced echelon form of the remainders */
    gbp_switch(GBP_RED_DENSE);
    uint64_t** D = flint_malloc((size_t)(nred ? nred : 1) * sizeof(uint64_t*));
    slong nd = 0;
    for (slong k = 0; k < nred; k++) {
        uint64_t* s = Sb + k * W;
        for (slong w = na0; w < W; w++) if (s[w]) { D[nd++] = s; break; }
    }
    GBP_COUNT(GBC_DROWS, nd);
    int* lev = flint_calloc((size_t)(nd ? nd : 1), sizeof(int));
    int K2 = g2_k(nd);
    if (K2 > K) {
        flint_free(T);
        T = flint_malloc((size_t)(WORD(1) << K2) * (size_t)W * sizeof(uint64_t));
    }
    slong r = 0, c = na;
    slong pc[8];
    while (c < ncols && r < nd && ok) {
        if ((++nchunk & 15) == 0 && tc_deadline_passed()) { ok = 0; break; }
        int kk = 0;
        /* the sweep: up to K2 pivots; a candidate row is first reduced by
         * the sweep's pivots it has not met yet (lev), in their order */
        while (kk < K2 && c < ncols && r + kk < nd) {
            slong found = -1;
            for (slong i = r + kk; i < nd; i++) {
                uint64_t* x = D[i];
                for (int j = lev[i]; j < kk; j++) {
                    if (!g2_bit(x, pc[j])) continue;
                    slong w = pc[j] >> 6;
                    g2_xor(x + w, D[r + j] + w, W - w);
                }
                lev[i] = kk;
                if (g2_bit(x, c)) { found = i; break; }
            }
            if (found >= 0) {
                uint64_t* t = D[found]; D[found] = D[r + kk]; D[r + kk] = t;
                int tl = lev[found]; lev[found] = lev[r + kk]; lev[r + kk] = tl;
                pc[kk++] = c;
            }
            c++;
        }
        if (!kk) break;
        /* the pivots reduced among themselves: pivot j is 0 at pc[j'] for
         * j' < j already (lazy reduction); clear the later ones */
        for (int j = kk - 2; j >= 0; j--) {
            uint64_t* x = D[r + j];
            for (int j2 = j + 1; j2 < kk; j2++) {
                if (!g2_bit(x, pc[j2])) continue;
                slong w = pc[j2] >> 6;
                g2_xor(x + w, D[r + j2] + w, W - w);
            }
        }
        /* every other row: one XOR with the table entry of its bits at the
         * pivot columns (rows below are 0 left of pc[0], so are the pivots) */
        slong s0 = pc[0] >> 6, len = W - s0;
        slong ntab = WORD(1) << kk;
        slong nhit = 0;
        for (slong i = 0; i < nd; i++) {
            if (i >= r && i < r + kk) continue;
            for (int j = 0; j < kk; j++) if (g2_bit(D[i], pc[j])) { nhit++; break; }
        }
        if (nhit) {
            if (nhit * kk / 2 < ntab) {
                /* few rows: row by row, the pivots being reduced */
                for (slong i = 0; i < nd; i++) {
                    if (i >= r && i < r + kk) continue;
                    for (int j = 0; j < kk; j++) {
                        if (!g2_bit(D[i], pc[j])) continue;
                        g2_xor(D[i] + s0, D[r + j] + s0, len);
                    }
                }
            } else {
                memset(T, 0, (size_t)len * sizeof(uint64_t));
                for (slong i = 1; i < ntab; i++) {
                    slong g = i ^ (i >> 1), gp = (i - 1) ^ ((i - 1) >> 1);
                    int j = g2_ctz((uint64_t)i);
                    g2_xor3(T + g * len, T + gp * len, D[r + j] + s0, len);
                }
                for (slong i = 0; i < nd; i++) {
                    if (i >= r && i < r + kk) continue;
                    unsigned b = 0;
                    for (int j = 0; j < kk; j++) b |= (unsigned)g2_bit(D[i], pc[j]) << j;
                    if (b) g2_xor(D[i] + s0, T + (slong)b * len, len);
                }
            }
        }
        r += kk;
        for (slong i = r; i < nd; i++) lev[i] = 0;
    }
    if (ok) {
        /* rows 0..r-1: the reduced echelon form, ascending leading column;
         * the rows past r are zero */
        uint32_t** ncol = flint_malloc((size_t)(r ? r : 1) * sizeof(uint32_t*));
        slong* nlen = flint_malloc((size_t)(r ? r : 1) * sizeof(slong));
        for (slong i = 0; i < r; i++) {
            const uint64_t* s = D[i];
            slong cnt = 0;
            for (slong w = na0; w < W; w++) cnt += g2_popcount(s[w]);
            nlen[i] = cnt;
            ncol[i] = flint_malloc((size_t)(cnt ? cnt : 1) * sizeof(uint32_t));
            slong q = 0;
            for (slong w = na0; w < W; w++)
                for (uint64_t x = s[w]; x; x &= x - 1) ncol[i][q++] = (uint32_t)((w << 6) + g2_ctz(x));
        }
        *nnew = r; *ncolp = ncol; *nlenp = nlen;
    }
    flint_free(D); flint_free(lev);
    flint_free(Sb); flint_free(T); flint_free(act);
    gbp_switch(ph);
    return ok;
}

/* ------------------------------------------------------------------ */
/*  Layer 2: the boolean engine                                        */
/* ------------------------------------------------------------------ */

typedef uint64_t bmon;                  /* variable v is bit 63 - v */
#define BM_VAR(v) (UINT64_C(1) << (63 - (v)))

/* The monomial table: bmon -> id, open addressing (ids from 0; the table
 * keeps every monomial of the run, as gb_mons.h does). */
typedef struct {
    bmon* mon; slong n, c;
    int32_t* tab; slong tcap;           /* power of two; -1 empty */
    int32_t* direct; int dshift;        /* direct addressing (bt_init), else NULL */
} BTab;

static inline uint64_t bt_hash(bmon m) {
    m ^= m >> 31; m *= UINT64_C(0x9E3779B97F4A7C15); m ^= m >> 29;
    return m;
}

/* Up to BT_DIRECT_NV variables the table is direct-addressed: id + 1 of
 * monomial m at direct[m >> (64 - nv)] (2^nv words, 16 MB at 22; calloc'd,
 * so only the touched pages are ever mapped) -- a product is then one load,
 * no hash.  mq20's 1.9 M products took a fifth of the call through the hash. */
#define BT_DIRECT_NV 22
static void bt_init(BTab* T, int nv) {
    T->n = 0; T->c = 1024;
    T->mon = flint_malloc((size_t)T->c * sizeof(bmon));
    T->direct = NULL; T->dshift = 0;
    if (nv <= BT_DIRECT_NV) {
        T->direct = flint_calloc((size_t)1 << nv, sizeof(int32_t));
        T->dshift = 64 - nv;
    }
    T->tcap = T->direct ? 0 : 4096;
    T->tab = T->direct ? NULL : flint_malloc((size_t)T->tcap * sizeof(int32_t));
    for (slong i = 0; i < T->tcap; i++) T->tab[i] = -1;
}
static void bt_clear(BTab* T) { flint_free(T->mon); flint_free(T->tab); flint_free(T->direct); }

static inline slong bt_new(BTab* T, bmon m) {
    if (T->n == T->c) {
        T->c *= 2;
        T->mon = flint_realloc(T->mon, (size_t)T->c * sizeof(bmon));
    }
    T->mon[T->n] = m;
    return T->n++;
}

static slong bt_id(BTab* T, bmon m) {
    if (T->direct) {
        int32_t* d = T->direct + (m >> T->dshift);
        if (*d) return *d - 1;
        slong id = bt_new(T, m);
        *d = (int32_t)(id + 1);
        return id;
    }
    uint64_t msk = (uint64_t)T->tcap - 1, h = bt_hash(m) & msk;
    for (;;) {
        int32_t id = T->tab[h];
        if (id < 0) break;
        if (T->mon[id] == m) return id;
        h = (h + 1) & msk;
    }
    slong id = bt_new(T, m);
    T->tab[h] = (int32_t)id;
    if (2 * T->n > T->tcap) {           /* grow: rehash */
        slong nc = 2 * T->tcap;
        int32_t* nt = flint_malloc((size_t)nc * sizeof(int32_t));
        for (slong i = 0; i < nc; i++) nt[i] = -1;
        uint64_t nm = (uint64_t)nc - 1;
        for (slong k = 0; k < T->n; k++) {
            uint64_t hh = bt_hash(T->mon[k]) & nm;
            while (nt[hh] >= 0) hh = (hh + 1) & nm;
            nt[hh] = (int32_t)k;
        }
        flint_free(T->tab);
        T->tab = nt; T->tcap = nc;
    }
    return id;
}

/* > 0 when a is the larger monomial, < 0 when b is, 0 equal. */
static inline int bm_cmp(int ord, bmon a, bmon b) {
    if (a == b) return 0;
    if (ord != ORD_LEX) {
        int da = g2_popcount(a), db = g2_popcount(b);
        if (da != db) return da > db ? 1 : -1;
        if (ord == ORD_DEGREVLEX) {
            /* the last variable where they differ: the one without it wins */
            bmon d = a ^ b, low = d & (~d + 1);
            return (a & low) ? -1 : 1;
        }
    }
    return a > b ? 1 : -1;
}

/* ids a[0..n) sorted by monomial, descending (merge sort; tmp n slots). */
static void bm_sort_ids(int ord, const bmon* mon, slong* a, slong n, slong* tmp) {
    if (n < 2) return;
    if (n <= 16) {
        for (slong i = 1; i < n; i++) {
            slong x = a[i], j = i;
            while (j > 0 && bm_cmp(ord, mon[a[j - 1]], mon[x]) < 0) { a[j] = a[j - 1]; j--; }
            a[j] = x;
        }
        return;
    }
    slong h = n / 2;
    bm_sort_ids(ord, mon, a, h, tmp);
    bm_sort_ids(ord, mon, a + h, n - h, tmp);
    slong i = 0, j = h, k = 0;
    while (i < h && j < n) tmp[k++] = bm_cmp(ord, mon[a[i]], mon[a[j]]) >= 0 ? a[i++] : a[j++];
    while (i < h) tmp[k++] = a[i++];
    while (j < n) tmp[k++] = a[j++];
    memcpy(a, tmp, (size_t)n * sizeof(slong));
}

/* An element: len monomial ids, m[0] the leading one (the others in any
 * order). */
typedef struct { slong len; slong* m; } BPoly;

/* A pair: (B[i], B[j]) with j >= 0 and lcm = LM_i | LM_j (the set itself:
 * criterion B reads it for every pair at every new element); or the field
 * pair (B[i], x_v^2 + x_v), j = -1 - v, whose row is x_v * B[i]. */
typedef struct { slong i, j; bmon lcm; ulong deg; } BPair;

typedef struct {
    int nv, ord;
    BTab M;
    BPoly* B; slong nb, cb;
    ulong* sugar;
    char* active;
    BPair* P; slong np, cp;
    slong* rbest; slong* rscan; slong rcap;     /* reducer cache by monomial id (gb_f4.c's) */
    bmon* lm;                                   /* leading monomial of each element */
    int32_t* mark; slong mcap; int32_t stamp;   /* by id: the row being built (cancellation) */
} BF4;

static inline bmon bf_lm(const BF4* S, slong g) { return S->lm[g]; }

static void bf_grow_ids(BF4* S) {
    if (S->M.n <= S->mcap) return;
    slong nc = 2 * S->M.n + 1024;
    S->mark = flint_realloc(S->mark, (size_t)nc * sizeof(int32_t));
    for (slong z = S->mcap; z < nc; z++) S->mark[z] = 0;
    S->mcap = nc;
}

/* The pair degree (gb_f4.c's f4_pair_deg): the lcm's degree, Lex the sugar. */
static ulong bf_pair_deg(const BF4* S, slong i, slong j, ulong dl) {
    if (S->ord != ORD_LEX) return dl;
    ulong si = S->sugar[i] + dl - (ulong)g2_popcount(bf_lm(S, i));
    ulong sj = S->sugar[j] + dl - (ulong)g2_popcount(bf_lm(S, j));
    return si > sj ? si : sj;
}

/* Register element h: Gebauer-Moeller on the pairs (g, h) as gb_f4.c's
 * f4_update, then the field pairs of h. */
typedef struct { slong g; ulong deg; bmon l; } BCand;
static void bf_push_pair(BF4* S, slong i, slong j, bmon lcm, ulong deg) {
    if (S->np == S->cp) {
        S->cp = S->cp ? 2 * S->cp : 64;
        S->P = flint_realloc(S->P, (size_t)S->cp * sizeof(BPair));
    }
    BPair* q = S->P + S->np++;
    q->i = i; q->j = j; q->lcm = lcm; q->deg = deg;
}
static void bf_update(BF4* S, slong h) {
    bmon t = bf_lm(S, h);
    slong nc = 0;
    BCand* C = flint_malloc((size_t)(2 * (h + 1)) * sizeof(BCand));
    char* keep = flint_malloc((size_t)(h + 1));
    bmon* kl = flint_malloc((size_t)(h + 1) * sizeof(bmon));
    for (slong g = 0; g < h; g++) {
        if (!S->active[g]) continue;
        bmon l = bf_lm(S, g) | t;
        C[nc].g = g; C[nc].l = l; C[nc].deg = (ulong)g2_popcount(l);
        nc++;
    }
    /* gb_f4.c's order, (degree, element): a counting sort on the degree,
     * stable in the element (a comparison sort was a third of the update) */
    {
        slong cnt[66] = {0};
        BCand* T2 = C + h + 1;
        for (slong a = 0; a < nc; a++) cnt[C[a].deg + 1]++;
        for (int d = 1; d < 66; d++) cnt[d] += cnt[d - 1];
        for (slong a = 0; a < nc; a++) T2[cnt[C[a].deg]++] = C[a];
        memcpy(C, T2, (size_t)nc * sizeof(BCand));
    }
    /* a strict divisor (smaller degree), or an equal lcm kept before, kills */
    slong nkl = 0;
    for (slong a = 0; a < nc; a++) {
        keep[a] = 1;
        bmon la = C[a].l;
        for (slong b = 0; b < nkl; b++)
            if (!(kl[b] & ~la)) { keep[a] = 0; break; }
        if (keep[a]) kl[nkl++] = la;
    }
    /* the product criterion: a kept pair goes when some candidate with the
     * same lcm is coprime with h (a hash of the coprime candidates' lcms) */
    {
        slong ccap = 16;
        while (ccap < 2 * nc) ccap *= 2;
        bmon* ct = flint_malloc((size_t)ccap * sizeof(bmon));
        char* cu = flint_calloc((size_t)ccap, 1);
        uint64_t cm = (uint64_t)ccap - 1;
        for (slong a = 0; a < nc; a++) {
            if (bf_lm(S, C[a].g) & t) continue;
            uint64_t hh = bt_hash(C[a].l) & cm;
            while (cu[hh] && ct[hh] != C[a].l) hh = (hh + 1) & cm;
            cu[hh] = 1; ct[hh] = C[a].l;
        }
        for (slong a = 0; a < nc; a++) {
            if (!keep[a]) continue;
            uint64_t hh = bt_hash(C[a].l) & cm;
            while (cu[hh]) {
                if (ct[hh] == C[a].l) { keep[a] = 0; break; }
                hh = (hh + 1) & cm;
            }
        }
        flint_free(ct); flint_free(cu);
    }
    flint_free(kl);
    /* criterion B on the old pairs (g, h') -- the field pairs stay */
    slong w = 0;
    for (slong k = 0; k < S->np; k++) {
        BPair* q = S->P + k;
        int dead = 0;
        if (q->j >= 0) {
            bmon l = q->lcm;
            if (!(t & ~l))
                dead = (bf_lm(S, q->i) | t) != l && (bf_lm(S, q->j) | t) != l;
        }
        if (!dead) { if (w != k) S->P[w] = *q; w++; }
    }
    S->np = w;
    for (slong a = 0; a < nc; a++) {
        if (!keep[a]) continue;

        bf_push_pair(S, C[a].g, h, C[a].l, bf_pair_deg(S, C[a].g, h, C[a].deg));
    }
    flint_free(C); flint_free(keep);
    for (slong g = 0; g < h; g++)
        if (S->active[g] && !(t & ~bf_lm(S, g))) S->active[g] = 0;
    S->active[h] = 1;
    /* the field pairs: (h, x_v^2 + x_v) for each v in LM(h); the full ring's
     * lcm x_v LM(h) has degree deg LM(h) + 1 */
    ulong dh = (ulong)g2_popcount(t);
    for (bmon x = t; x; x &= x - 1) {
        int v = 63 - g2_ctz(x);
        bf_push_pair(S, h, -1 - v, 0, S->ord != ORD_LEX ? dh + 1 : S->sugar[h] + 1);
    }
}

/* Append f (taken; f.m[0] its leading monomial) and update the pairs. */
static void bf_add(BF4* S, BPoly f, ulong sugar) {
    int ph = gbp_switch(GBP_ADD);
    if (S->nb == S->cb) {
        S->cb = S->cb ? 2 * S->cb : 32;
        S->B = flint_realloc(S->B, (size_t)S->cb * sizeof(BPoly));
        S->sugar = flint_realloc(S->sugar, (size_t)S->cb * sizeof(ulong));
        S->active = flint_realloc(S->active, (size_t)S->cb);
        S->lm = flint_realloc(S->lm, (size_t)S->cb * sizeof(bmon));
    }
    slong h = S->nb++;
    S->B[h] = f;
    S->sugar[h] = sugar;
    S->active[h] = 0;
    S->lm[h] = S->M.mon[f.m[0]];
    gbp_switch(GBP_PAIRS);
    bf_update(S, h);
    gbp_switch(ph);
}

/* The reducer of monomial id m: the shortest element whose leading monomial
 * is a subset of it (-1: none).  As gb_f4.c's f4_reducer: elements never
 * change, so a later lookup scans only the ones added since. */
static slong bf_reducer(BF4* S, slong m) {
    if (m >= S->rcap) {
        slong nc = 2 * S->M.n + 1024, oc = S->rcap;
        S->rbest = flint_realloc(S->rbest, (size_t)nc * sizeof(slong));
        S->rscan = flint_realloc(S->rscan, (size_t)nc * sizeof(slong));
        for (slong z = oc; z < nc; z++) { S->rbest[z] = -1; S->rscan[z] = 0; }
        S->rcap = nc;
    }
    slong best = S->rbest[m];
    bmon mm = S->M.mon[m];
    for (slong k = S->rscan[m]; k < S->nb; k++) {
        if (S->lm[k] & ~mm) continue;
        if (best < 0 || S->B[k].len < S->B[best].len) best = k;
    }
    S->rbest[m] = best; S->rscan[m] = S->nb;
    return best;
}

/* A matrix row: u * B[g] as monomial ids (pairs of equal products cancel);
 * lead >= 0: that id is put first (a reducer row, whose leading monomial is
 * u | LM(g)). */
typedef struct { slong g; bmon u; slong* mon; slong len; ulong sugar; } BRow;
typedef struct { BRow* r; slong n, c; } BRows;

static BRow* brows_push(BRows* R, slong g, bmon u, ulong sugar) {
    if (R->n == R->c) {
        R->c = R->c ? 2 * R->c : 64;
        R->r = flint_realloc(R->r, (size_t)R->c * sizeof(BRow));
    }
    BRow* w = R->r + R->n++;
    w->g = g; w->u = u; w->mon = NULL; w->len = 0; w->sugar = sugar;
    return w;
}

static void bf_row_monomials(BF4* S, BRow* w, slong lead) {
    const BPoly* f = S->B + w->g;
    int ph = gbp_switch(GBP_SYM_PROD);
    GBP_COUNT(GBC_PRODUCTS, f->len);
    slong* tmp = flint_malloc((size_t)f->len * sizeof(slong));
    for (slong t = 0; t < f->len; t++) tmp[t] = bt_id(&S->M, S->M.mon[f->m[t]] | w->u);
    bf_grow_ids(S);
    /* parity by stamp: an id met an even number of times cancels */
    int32_t st = ++S->stamp;
    if (st == INT32_MAX) {
        for (slong z = 0; z < S->mcap; z++) S->mark[z] = 0;
        S->stamp = st = 1;
    }
    for (slong t = 0; t < f->len; t++) S->mark[tmp[t]] = S->mark[tmp[t]] == st ? -st : st;
    slong q = 0;
    if (lead >= 0) { w->mon = tmp; tmp[q++] = lead; S->mark[lead] = 0; }
    else w->mon = tmp;
    for (slong t = 0; t < f->len; t++) {
        slong id = tmp[t];
        if (S->mark[id] == st) { S->mark[id] = 0; tmp[q++] = id; }
        else if (S->mark[id] == -st) S->mark[id] = 0;
    }
    /* (in place: q <= t + 1 at every step, and a lead in slot 0 is never
     * read again -- its mark was cleared) */
    w->len = q;
    gbp_switch(ph);
}

/* One F4 round over the pairs sel[0..ns).  1, 0 on the deadline, -1 when
 * the matrix passed the size cap. */
static int bf_round(BF4* S, const BPair* sel, slong ns) {
    int ph0 = gbp_switch(GBP_SYM_OTHER);
    BRows piv = {0}, red = {0};
    slong pcap = S->M.n + 1024;
    slong* pivot_of = flint_malloc((size_t)pcap * sizeof(slong));
    for (slong k = 0; k < pcap; k++) pivot_of[k] = -2;      /* -2 unseen, -1 no reducer */
    slong* todo = NULL; slong ntodo = 0, ctodo = 0;
    int ok = 1;
#define BSEEN_GROW(id) do { \
        if ((id) >= pcap) { \
            slong nc_ = 2 * pcap + (id); \
            pivot_of = flint_realloc(pivot_of, (size_t)nc_ * sizeof(slong)); \
            for (slong z_ = pcap; z_ < nc_; z_++) pivot_of[z_] = -2; \
            pcap = nc_; \
        } } while (0)
#define BTODO_PUSH(id) do { \
        if (ntodo == ctodo) { ctodo = ctodo ? 2 * ctodo : 1024; \
            todo = flint_realloc(todo, (size_t)ctodo * sizeof(slong)); } \
        todo[ntodo++] = (id); } while (0)
    /* the rows (g, u) built so far: a duplicate half is skipped (gb_f4.c
     * scans the S-rows for it; a hash set here, the rounds having thousands) */
    slong hcap = 64;
    while (hcap < 8 * ns) hcap *= 2;
    slong* hg = flint_malloc((size_t)hcap * sizeof(slong));
    bmon* hu = flint_malloc((size_t)hcap * sizeof(bmon));
    for (slong z = 0; z < hcap; z++) hg[z] = -1;
#define BROW_NEW(g_, u_, isnew_) do { \
        uint64_t hh_ = bt_hash((u_) ^ ((uint64_t)(g_) * UINT64_C(0xD6E8FEB86659FD93))) & (uint64_t)(hcap - 1); \
        (isnew_) = 1; \
        while (hg[hh_] >= 0) { \
            if (hg[hh_] == (g_) && hu[hh_] == (u_)) { (isnew_) = 0; break; } \
            hh_ = (hh_ + 1) & (uint64_t)(hcap - 1); } \
        if (isnew_) { hg[hh_] = (g_); hu[hh_] = (u_); } } while (0)
    for (slong k = 0; k < ns; k++) {
        const BPair* q = sel + k;
        int isnew;
        if (q->j < 0) {                         /* the field pair: x_v * B[i] */
            bmon u = BM_VAR(-1 - q->j);
            BROW_NEW(q->i, u, isnew);
            if (isnew) brows_push(&red, q->i, u, S->sugar[q->i] + 1);
            continue;
        }
        slong ij[2] = {q->i, q->j};
        bmon l = q->lcm;
        slong lid = bt_id(&S->M, l);
        for (int h = 0; h < 2; h++) {
            slong g = ij[h];
            bmon u = l & ~bf_lm(S, g);
            ulong sug = S->sugar[g] + (ulong)g2_popcount(u);
            BSEEN_GROW(lid);
            if (pivot_of[lid] == -2) BTODO_PUSH(lid);
            BROW_NEW(g, u, isnew);
            if (!isnew) continue;
            if (pivot_of[lid] < 0) {
                brows_push(&piv, g, u, sug);
                pivot_of[lid] = piv.n - 1;
            } else brows_push(&red, g, u, sug);
        }
    }
    flint_free(hg); flint_free(hu);
#undef BROW_NEW
    /* the rows' monomials; a reducer row u * g leads at u | LM(g) */
    for (int pass = 0; pass < 2; pass++) {
        BRows* R = pass ? &red : &piv;
        for (slong k = 0; k < R->n; k++) {
            BRow* w = R->r + k;
            slong lead = pass ? -1 : bt_id(&S->M, w->u | bf_lm(S, w->g));
            bf_row_monomials(S, w, lead);
            for (slong t = 0; t < w->len; t++) {
                slong m = w->mon[t];
                BSEEN_GROW(m);
                if (pivot_of[m] == -2) { pivot_of[m] = -1; BTODO_PUSH(m); }
            }
        }
    }
    /* symbolic preprocessing */
    for (slong a = 0; a < ntodo; a++) {
        if ((a & 255) == 255 && tc_deadline_passed()) { ok = 0; break; }
        slong m = todo[a];
        if (pivot_of[m] >= 0) continue;
        gbp_switch(GBP_SYM_SEARCH);
        slong g = bf_reducer(S, m);
        gbp_switch(GBP_SYM_OTHER);
        if (g < 0) continue;
        BRow* w = brows_push(&piv, g, S->M.mon[m] & ~bf_lm(S, g), 0);
        pivot_of[m] = piv.n - 1;
        bf_row_monomials(S, w, m);
        for (slong t = 1; t < w->len; t++) {
            slong mm = w->mon[t];
            BSEEN_GROW(mm);
            if (pivot_of[mm] == -2) { pivot_of[mm] = -1; BTODO_PUSH(mm); }
        }
    }
    slong ncols = ntodo;
    slong* colmon = todo; todo = NULL;
    slong* colof = NULL;
    slong* prow = NULL;
    uint32_t** pcol = NULL; slong* plen = NULL;
    uint32_t** rcol = NULL; slong* rlen = NULL;
    uint32_t** ncol = NULL; slong* nlen = NULL; slong nnew = 0;
    if (!ok) goto out;
    gbp_switch(GBP_ASSEMBLY);
    /* the columns: the pivot ones, then the others, each descending */
    slong na = 0;
    {
        slong* tmp = flint_malloc((size_t)(ncols ? ncols : 1) * sizeof(slong));
        slong* b2 = flint_malloc((size_t)(ncols ? ncols : 1) * sizeof(slong));
        slong nb2 = 0;
        for (slong c = 0; c < ncols; c++) {
            slong m = colmon[c];
            if (pivot_of[m] >= 0) colmon[na++] = m; else b2[nb2++] = m;
        }
        memcpy(colmon + na, b2, (size_t)nb2 * sizeof(slong));
        bm_sort_ids(S->ord, S->M.mon, colmon, na, tmp);
        bm_sort_ids(S->ord, S->M.mon, colmon + na, nb2, tmp);
        flint_free(tmp); flint_free(b2);
    }
    colof = flint_malloc((size_t)pcap * sizeof(slong));
    for (slong c = 0; c < ncols; c++) colof[colmon[c]] = c;
    prow = flint_malloc((size_t)(na ? na : 1) * sizeof(slong));
    pcol = flint_malloc((size_t)(piv.n ? piv.n : 1) * sizeof(uint32_t*));
    plen = flint_malloc((size_t)(piv.n ? piv.n : 1) * sizeof(slong));
    for (slong k = 0; k < piv.n; k++) {
        BRow* w = piv.r + k;
        pcol[k] = flint_malloc((size_t)(w->len ? w->len : 1) * sizeof(uint32_t));
        for (slong t = 0; t < w->len; t++) pcol[k][t] = (uint32_t)colof[w->mon[t]];
        plen[k] = w->len;
        prow[pcol[k][0]] = k;
    }
    rcol = flint_malloc((size_t)(red.n ? red.n : 1) * sizeof(uint32_t*));
    rlen = flint_malloc((size_t)(red.n ? red.n : 1) * sizeof(slong));
    for (slong k = 0; k < red.n; k++) {
        BRow* w = red.r + k;
        rcol[k] = flint_malloc((size_t)(w->len ? w->len : 1) * sizeof(uint32_t));
        for (slong t = 0; t < w->len; t++) rcol[k][t] = (uint32_t)colof[w->mon[t]];
        rlen[k] = w->len;
    }
    if (gbp_on) {
        int64_t nz = 0;
        for (slong k = 0; k < piv.n; k++) nz += plen[k];
        for (slong k = 0; k < red.n; k++) nz += rlen[k];
        GBP_COUNT(GBC_ROUNDS, 1); GBP_COUNT(GBC_RROWS, piv.n); GBP_COUNT(GBC_SROWS, red.n);
        GBP_COUNT(GBC_COLS, ncols); GBP_COUNT(GBC_NNZ, nz);
        if (ncols > gbp_cnt[GBC_MAXCOLS]) { gbp_cnt[GBC_MAXCOLS] = ncols; gbp_cnt[GBC_MAXROWS] = piv.n + red.n; }
        if (gbp_verbose())
            fprintf(stderr, "  GF(2) boolean round: deg %lu, %ld pairs, %ld reducer + %ld S-rows x %ld cols, %lld entries\n",
                    (unsigned long)sel[0].deg, (long)ns, (long)piv.n, (long)red.n, (long)ncols, (long long)nz);
    }
    ok = gb_gf2_matrix(ncols, na, prow, pcol, plen, red.n, rcol, rlen, 1, &nnew, &ncol, &nlen);
    if (ok == 1) {
        GBP_COUNT(GBC_NEW, nnew);
        GBP_COUNT(GBC_ZERO, red.n - nnew);
        ulong sug = 0;
        for (slong k = 0; k < red.n; k++) if (red.r[k].sugar > sug) sug = red.r[k].sugar;
        for (slong i = 0; i < nnew; i++) {
            BPoly f; f.len = nlen[i];
            f.m = flint_malloc((size_t)f.len * sizeof(slong));
            for (slong t = 0; t < f.len; t++) f.m[t] = colmon[ncol[i][t]];
            ulong d = (ulong)g2_popcount(S->M.mon[f.m[0]]);
            bf_add(S, f, d > sug ? d : sug);
        }
    }
out:
    gbp_switch(GBP_CLEANUP);
    for (slong i = 0; i < nnew; i++) flint_free(ncol[i]);
    flint_free(ncol); flint_free(nlen);
    if (pcol) for (slong k = 0; k < piv.n; k++) flint_free(pcol[k]);
    if (rcol) for (slong k = 0; k < red.n; k++) flint_free(rcol[k]);
    flint_free(pcol); flint_free(plen); flint_free(rcol); flint_free(rlen); flint_free(prow);
    for (slong k = 0; k < piv.n; k++) flint_free(piv.r[k].mon);
    for (slong k = 0; k < red.n; k++) flint_free(red.r[k].mon);
    flint_free(piv.r); flint_free(red.r);
    flint_free(pivot_of); flint_free(todo); flint_free(colmon); flint_free(colof);
    gbp_switch(ph0);
#undef BSEEN_GROW
#undef BTODO_PUSH
    return ok;
}

/* The normal forms of the tails of B[sel[0..ns)] (each B[sel[a]] replaced by
 * its leading monomial plus that normal form): one layer-1 matrix without
 * the echelon step.  Any element may reduce (B is a Groebner basis).  1, 0 on
 * the deadline, -1 past the size cap. */
static int bf_interreduce(BF4* S, const slong* sel, slong ns) {
    slong pcap = S->M.n + 1024;
    slong* pivot_of = flint_malloc((size_t)pcap * sizeof(slong));
    for (slong k = 0; k < pcap; k++) pivot_of[k] = -2;
    slong* todo = NULL; slong ntodo = 0, ctodo = 0;
    BRows piv = {0};
    int ok = 1;
#define BSEEN_GROW(id) do { \
        if ((id) >= pcap) { \
            slong nc_ = 2 * pcap + (id); \
            pivot_of = flint_realloc(pivot_of, (size_t)nc_ * sizeof(slong)); \
            for (slong z_ = pcap; z_ < nc_; z_++) pivot_of[z_] = -2; \
            pcap = nc_; \
        } } while (0)
#define BTODO_PUSH(id) do { \
        if (ntodo == ctodo) { ctodo = ctodo ? 2 * ctodo : 1024; \
            todo = flint_realloc(todo, (size_t)ctodo * sizeof(slong)); } \
        todo[ntodo++] = (id); } while (0)
    for (slong a = 0; a < ns; a++) {
        const BPoly* f = S->B + sel[a];
        for (slong t = 1; t < f->len; t++) {
            slong m = f->m[t];
            BSEEN_GROW(m);
            if (pivot_of[m] == -2) { pivot_of[m] = -1; BTODO_PUSH(m); }
        }
    }
    for (slong a = 0; a < ntodo; a++) {
        if ((a & 255) == 255 && tc_deadline_passed()) { ok = 0; break; }
        slong m = todo[a];
        slong g = bf_reducer(S, m);
        if (g < 0) continue;
        BRow* w = brows_push(&piv, g, S->M.mon[m] & ~bf_lm(S, g), 0);
        pivot_of[m] = piv.n - 1;
        bf_row_monomials(S, w, m);
        for (slong t = 1; t < w->len; t++) {
            slong mm = w->mon[t];
            BSEEN_GROW(mm);
            if (pivot_of[mm] == -2) { pivot_of[mm] = -1; BTODO_PUSH(mm); }
        }
    }
    slong ncols = ntodo, na = 0;
    slong* colmon = todo; todo = NULL;
    slong* colof = NULL; slong* prow = NULL;
    uint32_t** pcol = NULL; slong* plen = NULL;
    uint32_t** rcol = NULL; slong* rlen = NULL;
    uint32_t** ncol = NULL; slong* nlen = NULL; slong nnew = 0;
    if (!ok) goto out;
    {
        slong* tmp = flint_malloc((size_t)(ncols ? ncols : 1) * sizeof(slong));
        slong* b2 = flint_malloc((size_t)(ncols ? ncols : 1) * sizeof(slong));
        slong nb2 = 0;
        for (slong c = 0; c < ncols; c++) {
            slong m = colmon[c];
            if (pivot_of[m] >= 0) colmon[na++] = m; else b2[nb2++] = m;
        }
        memcpy(colmon + na, b2, (size_t)nb2 * sizeof(slong));
        bm_sort_ids(S->ord, S->M.mon, colmon, na, tmp);
        bm_sort_ids(S->ord, S->M.mon, colmon + na, nb2, tmp);
        flint_free(tmp); flint_free(b2);
    }
    colof = flint_malloc((size_t)pcap * sizeof(slong));
    for (slong c = 0; c < ncols; c++) colof[colmon[c]] = c;
    prow = flint_malloc((size_t)(na ? na : 1) * sizeof(slong));
    pcol = flint_malloc((size_t)(piv.n ? piv.n : 1) * sizeof(uint32_t*));
    plen = flint_malloc((size_t)(piv.n ? piv.n : 1) * sizeof(slong));
    for (slong k = 0; k < piv.n; k++) {
        BRow* w = piv.r + k;
        pcol[k] = flint_malloc((size_t)(w->len ? w->len : 1) * sizeof(uint32_t));
        for (slong t = 0; t < w->len; t++) pcol[k][t] = (uint32_t)colof[w->mon[t]];
        plen[k] = w->len;
        prow[pcol[k][0]] = k;
    }
    rcol = flint_malloc((size_t)(ns ? ns : 1) * sizeof(uint32_t*));
    rlen = flint_malloc((size_t)(ns ? ns : 1) * sizeof(slong));
    for (slong a = 0; a < ns; a++) {
        const BPoly* f = S->B + sel[a];
        rlen[a] = f->len - 1;
        rcol[a] = flint_malloc((size_t)(f->len ? f->len : 1) * sizeof(uint32_t));
        for (slong t = 1; t < f->len; t++) rcol[a][t - 1] = (uint32_t)colof[f->m[t]];
    }
    ok = gb_gf2_matrix(ncols, na, prow, pcol, plen, ns, rcol, rlen, 0, &nnew, &ncol, &nlen);
    if (ok == 1) {
        for (slong a = 0; a < ns; a++) {
            BPoly* f = S->B + sel[a];
            slong lead = f->m[0];
            flint_free(f->m);
            f->len = 1 + nlen[a];
            f->m = flint_malloc((size_t)f->len * sizeof(slong));
            f->m[0] = lead;
            for (slong t = 0; t < nlen[a]; t++) f->m[1 + t] = colmon[ncol[a][t]];
        }
    }
out:
    for (slong i = 0; i < nnew; i++) flint_free(ncol[i]);
    flint_free(ncol); flint_free(nlen);
    if (pcol) for (slong k = 0; k < piv.n; k++) flint_free(pcol[k]);
    if (rcol) for (slong a = 0; a < ns; a++) flint_free(rcol[a]);
    flint_free(pcol); flint_free(plen); flint_free(rcol); flint_free(rlen); flint_free(prow);
    for (slong k = 0; k < piv.n; k++) flint_free(piv.r[k].mon);
    flint_free(piv.r);
    flint_free(pivot_of); flint_free(todo); flint_free(colmon); flint_free(colof);
#undef BSEEN_GROW
#undef BTODO_PUSH
    return ok;
}

/* > 0 when the exponent vector a is the larger in the context's order. */
static int bf_exp_cmp(int ord, slong nv, const ulong* a, const ulong* b) {
    if (ord != ORD_LEX) {
        ulong da = 0, db = 0;
        for (slong v = 0; v < nv; v++) { da += a[v]; db += b[v]; }
        if (da != db) return da > db ? 1 : -1;
        if (ord == ORD_DEGREVLEX) {
            for (slong v = nv - 1; v >= 0; v--)
                if (a[v] != b[v]) return a[v] < b[v] ? 1 : -1;
            return 0;
        }
    }
    for (slong v = 0; v < nv; v++)
        if (a[v] != b[v]) return a[v] > b[v] ? 1 : -1;
    return 0;
}

static void bf_clear(BF4* S) {
    for (slong k = 0; k < S->nb; k++) flint_free(S->B[k].m);
    flint_free(S->B); flint_free(S->sugar); flint_free(S->active); flint_free(S->lm);
    flint_free(S->P); flint_free(S->rbest); flint_free(S->rscan); flint_free(S->mark);
    bt_clear(&S->M);
}

/* The output element k of nout: a boolean element (src >= 0) or the field
 * equation of variable -1 - src. */
typedef struct { slong src; ulong* lexp; } BOut;
static int bf_out_ord, bf_out_nv;   /* qsort's context (set under no lock: the
                                     * engine never runs on worker threads -- it
                                     * is only reached for p = 2, which no
                                     * multimodular route uses) */
static int bf_out_cmp(const void* x, const void* y) {
    const BOut* a = x; const BOut* b = y;
    return bf_exp_cmp(bf_out_ord, bf_out_nv, a->lexp, b->lexp);   /* ascending */
}

int gb_gf2_boolean(const nmod_mpoly_struct* F, slong n, const nmod_mpoly_ctx_t ctx,
                   nmod_mpoly_struct** G, slong* ng, int* expired) {
    *expired = 0; *G = NULL; *ng = 0;
    if (ctx->mod.n != 2 || !gb_gf2_boolean_on()) return -1;
    slong nv = ctx->minfo->nvars;
    int ord = (int)ctx->minfo->ord;
    if (nv < 1 || nv > 64) return -1;
    if (ord != ORD_LEX && ord != ORD_DEGLEX && ord != ORD_DEGREVLEX) return -1;
    /* the used variables, and those whose field equation is an input */
    ulong* ex = flint_malloc((size_t)nv * sizeof(ulong));
    bmon used = 0, fe = 0;
    for (slong i = 0; i < n; i++) {
        const nmod_mpoly_struct* f = F + i;
        if (f->length == 0) continue;
        if (!nmod_mpoly_degrees_fit_si(f, ctx)) { flint_free(ex); return -1; }
        for (slong t = 0; t < f->length; t++) {
            nmod_mpoly_get_term_exp_ui(ex, f, t, ctx);
            for (slong v = 0; v < nv; v++) if (ex[v]) used |= BM_VAR(v);
        }
        if (f->length == 2) {
            /* x_v^2 + x_v: descending, so x_v^2 first (any order) */
            nmod_mpoly_get_term_exp_ui(ex, f, 0, ctx);
            slong v2 = -1; int okq = 1;
            for (slong v = 0; v < nv && okq; v++) {
                if (!ex[v]) continue;
                if (ex[v] == 2 && v2 < 0) v2 = v; else okq = 0;
            }
            if (okq && v2 >= 0) {
                nmod_mpoly_get_term_exp_ui(ex, f, 1, ctx);
                for (slong v = 0; v < nv && okq; v++) if (ex[v] != (ulong)(v == v2)) okq = 0;
                if (okq) fe |= BM_VAR(v2);
            }
        }
    }
    if (used & ~fe) { flint_free(ex); return -1; }
    gf2_boolean_runs++;
    int ph = gbp_switch(GBP_CONV);
    BF4 S; memset(&S, 0, sizeof S);
    S.nv = (int)nv; S.ord = ord;
    bt_init(&S.M, (int)nv);
    /* the inputs, square-free (x^k -> x), equal terms cancelling; the field
     * equations themselves vanish */
    int ok = 1;
    for (slong i = 0; i < n; i++) {
        const nmod_mpoly_struct* f = F + i;
        if (f->length == 0) continue;
        bmon* ms = flint_malloc((size_t)f->length * sizeof(bmon));
        slong q = 0;
        for (slong t = 0; t < f->length; t++) {
            nmod_mpoly_get_term_exp_ui(ex, f, t, ctx);
            bmon m = 0;
            for (slong v = 0; v < nv; v++) if (ex[v]) m |= BM_VAR(v);
            ms[q++] = m;
        }
        /* cancel pairs: sort the values, drop equal neighbours in pairs */
        for (slong a = 1; a < q; a++) {
            bmon x = ms[a]; slong b = a;
            while (b > 0 && ms[b - 1] > x) { ms[b] = ms[b - 1]; b--; }
            ms[b] = x;
        }
        slong r = 0;
        for (slong a = 0; a < q; ) {
            slong b = a;
            while (b < q && ms[b] == ms[a]) b++;
            if ((b - a) & 1) ms[r++] = ms[a];
            a = b;
        }
        if (r == 0) { flint_free(ms); continue; }
        BPoly g; g.len = r;
        g.m = flint_malloc((size_t)r * sizeof(slong));
        for (slong a = 0; a < r; a++) g.m[a] = bt_id(&S.M, ms[a]);
        /* the leading term first, the rest descending */
        slong* tmp = flint_malloc((size_t)r * sizeof(slong));
        bm_sort_ids(ord, S.M.mon, g.m, r, tmp);
        flint_free(tmp);
        flint_free(ms);
        bf_add(&S, g, (ulong)g2_popcount(S.M.mon[g.m[0]]));
    }
    while (S.np > 0) {
        if (tc_deadline_passed()) { ok = 0; break; }
        int unit = 0;
        for (slong k = 0; k < S.nb && !unit; k++) unit = S.active[k] && S.lm[k] == 0;
        if (unit) break;
        int ph2 = gbp_switch(GBP_PAIRS);
        ulong dmin = S.P[0].deg;
        for (slong k = 1; k < S.np; k++) if (S.P[k].deg < dmin) dmin = S.P[k].deg;
        slong ns = 0, w = 0;
        BPair* sel = flint_malloc((size_t)S.np * sizeof(BPair));
        for (slong k = 0; k < S.np; k++) {
            if (S.P[k].deg == dmin) sel[ns++] = S.P[k];
            else S.P[w++] = S.P[k];
        }
        S.np = w;
        gbp_switch(ph2);
        ok = bf_round(&S, sel, ns);
        flint_free(sel);
        if (ok != 1) break;
    }
    /* the minimal elements (of equal leading monomials the first), each
     * tail-reduced */
    slong cnt = 0;
    slong* sel = NULL;
    if (ok == 1) {
        gbp_switch(GBP_FINISH);
        for (slong k = 0; k < S.nb; k++) {
            if (!S.active[k]) continue;
            for (slong j = 0; j < S.nb; j++) {
                if (j == k || !S.active[j]) continue;
                if (!(S.lm[j] & ~S.lm[k]) && (S.lm[j] != S.lm[k] || j < k)) { S.active[k] = 0; break; }
            }
        }
        slong unit = -1;
        for (slong k = 0; k < S.nb && unit < 0; k++) if (S.active[k] && S.lm[k] == 0) unit = k;
        sel = flint_malloc((size_t)(S.nb ? S.nb : 1) * sizeof(slong));
        if (unit >= 0) { S.B[unit].len = 1; sel[cnt++] = unit; }
        else {
            for (slong k = 0; k < S.nb; k++) if (S.active[k]) sel[cnt++] = k;
            ok = bf_interreduce(&S, sel, cnt);
        }
    }
    if (ok == 1) {
        gbp_switch(GBP_CONV);
        /* the output: the boolean elements and the field equations of the
         * used variables not among the leading monomials (none for (1)) */
        int unitb = cnt == 1 && S.lm[sel[0]] == 0;
        bmon lead1 = 0;
        for (slong a = 0; a < cnt; a++) if (g2_popcount(S.lm[sel[a]]) == 1) lead1 |= S.lm[sel[a]];
        bmon fo = unitb ? 0 : (fe & used & ~lead1);
        slong nout = cnt + g2_popcount(fo);
        BOut* O = flint_malloc((size_t)(nout ? nout : 1) * sizeof(BOut));
        ulong* E = flint_calloc((size_t)(nout ? nout : 1) * (size_t)nv, sizeof(ulong));
        slong o = 0;
        for (slong a = 0; a < cnt; a++, o++) {
            O[o].src = sel[a]; O[o].lexp = E + o * nv;
            bmon m = S.lm[sel[a]];
            for (slong v = 0; v < nv; v++) if (m & BM_VAR(v)) O[o].lexp[v] = 1;
        }
        for (bmon x = fo; x; x &= x - 1, o++) {
            int v = 63 - g2_ctz(x);
            O[o].src = -1 - v; O[o].lexp = E + o * nv;
            O[o].lexp[v] = 2;
        }
        bf_out_ord = ord; bf_out_nv = (int)nv;
        qsort(O, (size_t)nout, sizeof(BOut), bf_out_cmp);
        *G = flint_malloc((size_t)(nout ? nout : 1) * sizeof(nmod_mpoly_struct));
        slong* tmp = flint_malloc((size_t)(S.M.n ? S.M.n : 1) * sizeof(slong));
        for (slong a = 0; a < nout; a++) {
            nmod_mpoly_struct* g = *G + a;
            nmod_mpoly_init(g, ctx);
            if (O[a].src < 0) {
                slong v = -1 - O[a].src;
                memset(ex, 0, (size_t)nv * sizeof(ulong));
                ex[v] = 2; nmod_mpoly_push_term_ui_ui(g, 1, ex, ctx);
                ex[v] = 1; nmod_mpoly_push_term_ui_ui(g, 1, ex, ctx);
                continue;
            }
            BPoly* f = S.B + O[a].src;
            bm_sort_ids(ord, S.M.mon, f->m, f->len, tmp);       /* descending */
            for (slong t = 0; t < f->len; t++) {
                bmon m = S.M.mon[f->m[t]];
                for (slong v = 0; v < nv; v++) ex[v] = (m & BM_VAR(v)) ? 1 : 0;
                nmod_mpoly_push_term_ui_ui(g, 1, ex, ctx);
            }
        }
        flint_free(tmp);
        flint_free(O); flint_free(E);
        *ng = nout;
    }
    flint_free(sel);
    bf_clear(&S);
    flint_free(ex);
    gbp_switch(ph);
    if (ok == 0) { *expired = 1; return 0; }
    if (ok < 0) return -1;              /* past the size cap: F4 runs instead */
    return 1;
}

#endif /* USE_FLINT */
