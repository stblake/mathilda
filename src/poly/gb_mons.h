/* gb_mons.h -- the monomial table shared by the GF(p) Groebner engines
 * (gb_f4.c, gb_f5.c).
 *
 * Exponent vectors are interned in an open-addressing hash table and named by
 * a dense id, so a polynomial is an array of ids, a monomial product is one
 * lookup, and a dense per-monomial array (a reduction accumulator, a column
 * map) is indexed directly.  Each id carries its total degree, a divisibility
 * mask and its hash.
 *
 * PACKED EXPONENTS.  A monomial is stored as nw words of LANES: one lane per
 * variable plus a total-degree lane, 8 bits wide to start with (nv <= 7 fits
 * one word, katsura-11's twelve variables two, where the plain vector took
 * twelve).  A product is nw word additions, an equality test nw word
 * compares, a comparison in the order the first differing word, and a
 * divisibility test nw subtractions (below).  Every lane holds a value below
 * 2^(bits-1): the top bit of each lane is a guard that a sum never reaches,
 * so lanes never carry into each other.  The degree lane bounds every other
 * lane, so a single test -- would the product's DEGREE pass the format's
 * largest, dmax? -- guards the whole vector.  When a monomial would not fit,
 * the table is WIDENED in place (8 -> 16 -> 64-bit lanes, gbm_widen): every
 * vector is repacked, and nothing else changes -- the ids, degrees, masks,
 * hashes and the hash table itself do not depend on the format -- so the
 * computation carries on exactly as if it had started wide (the same ids in
 * the same order, the same basis).  64-bit lanes are the old one-word-per-
 * exponent layout: no guard and no widening past them.
 *
 * LANE ORDER.  Lanes are laid out most significant first, so that comparing
 * the words as unsigned integers is the term order:
 *   - deglex:  [deg, x0, x1, ..., x(nv-1)]   larger words = larger monomial;
 *   - lex:     [x0, x1, ..., x(nv-1), deg]   larger words = larger (the
 *              degree lane last: equal exponents have equal degrees);
 *   - grevlex: [deg, x(nv-1), ..., x0]        after equal degrees, SMALLER
 *              words = larger monomial (the last variable that differs
 *              decides, the smaller exponent winning).
 *
 * THE HASH is linear in the exponents, hash(e) = sum e[v] rv[v] over random
 * odd multipliers rv, so hash(m1 m2) = hash(m1) + hash(m2) and a quotient's
 * is a difference: a row's monomials hash with one addition each.  It is
 * defined on the exponents, not the words, so it survives a widening.
 *
 * VECTORS OUT OF THE TABLE (GbmVec): a packed monomial a caller builds and
 * uses without interning it -- a multiplier m / g, a signature candidate --
 * remembers the format it was packed in and is repacked on its next use if
 * the table was widened meanwhile.
 *
 * The orders are FLINT's (ORD_LEX, ORD_DEGLEX, ORD_DEGREVLEX, variable 0 most
 * significant); gbm_cmp is < 0 when the first monomial is the LARGER, i.e. the
 * descending term order FLINT stores polynomials in.
 *
 * Header-only (static inline): the comparison and divisibility tests sit in
 * the engines' inner loops. */
#ifndef GB_MONS_H
#define GB_MONS_H

#ifdef USE_FLINT
#include <stdlib.h>
#include <string.h>
#include <flint/flint.h>
#include <flint/mpoly.h>
#include "gb_prof.h"        /* gbm_profile, GBC_WIDEN */

/* The hash table's slot layout (GbMons.tab): tag over id + 1. */
#define GBM_TAG_HI (~UWORD(0) << 32)
#define GBM_TAG_LO (~UWORD(0) >> 32)

/* Lane formats: 8-, 16- and 64-bit lanes. */
#define GBM_FMT_8  0
#define GBM_FMT_16 1
#define GBM_FMT_64 2

/* The format a new table starts in (default GBM_FMT_8).  Tests set it to
 * GBM_FMT_64 to compare a run that never widens with one that does; it is
 * read only when a table is created. */
extern int gbm_start_fmt;

typedef struct {
    slong nv;
    int ord;
    /* the format */
    int fmt;            /* GBM_FMT_* */
    int lb;             /* lane bits: 8, 16, 64 */
    slong nw;           /* words per monomial */
    ulong dmax;         /* the largest total degree (hence exponent) a lane holds */
    ulong lmask;        /* a lane's value bits, at the bottom of a word */
    ulong guard;        /* the top bit of every lane of a word (0 at 64 bits) */
    slong* vw;          /* nv + 1: the word of variable v's lane (v = nv: the degree) */
    int* vs;            /*         and its shift */
    /* the table */
    ulong* pk;          /* n * nw packed words */
    ulong* deg;         /* total degree */
    ulong* mask;        /* divisibility mask (gbm_mask) */
    ulong* hash;        /* the LINEAR hash: sum of e[v] * rv[v] (gbm_hash) */
    slong n, cap;
    ulong* tab; slong tcap; int tlg;    /* open addressing, tcap = 2^tlg: a slot holds
                                         * the hash's high 32 bits over id + 1 (low 32
                                         * bits; 0 empty), so a probe that meets another
                                         * monomial is rejected without reading its
                                         * hash, and a hit reads only its packed words */
    ulong* rv;          /* nv random odd multipliers of the hash */
    int mbits;          /* mask thresholds per variable (1 when nv > 64) */
    ulong onebits;      /* the "exponent >= 1" bit of every variable */
    ulong* scr;         /* nv + 1 words: the packed product being looked up */
    ulong* ue;          /* nv words: an unpacked vector (the mask of a new entry) */
    slong widened;      /* how many times the table was widened */
} GbMons;

/* The divisibility mask.  Variable v owns mbits bits; bit k is set when the
 * exponent reaches the k-th threshold (1, 2, 3, 4, 6, 8, 12, 16).  If a
 * divides b, every bit of a is a bit of b, so `mask[a] & ~mask[b]` rejects
 * most non-divisors with one instruction -- with one bit per variable (the
 * exponent is positive) it rejected almost nothing in a dense system.  Past
 * 64 variables each variable gets one bit, shared modulo 64, which is still a
 * necessary condition.  The first bit of each variable (exponent >= 1) is in
 * onebits: two monomials are coprime when their masks share none of those. */
static const ulong gbm_thresholds[8] = {1, 2, 3, 4, 6, 8, 12, 16};
static inline ulong gbm_mask(const GbMons* M, const ulong* e) {
    ulong m = 0;
    slong nv = M->nv;
    if (M->mbits == 1) {
        for (slong v = 0; v < nv; v++) if (e[v]) m |= UWORD(1) << (v % FLINT_BITS);
        return m;
    }
    for (slong v = 0; v < nv; v++) {
        ulong x = e[v];
        for (int k = 0; k < M->mbits && x >= gbm_thresholds[k]; k++)
            m |= UWORD(1) << (v * M->mbits + k);
    }
    return m;
}

/* The hash of an exponent vector: linear, so the hash of a product is the sum
 * of the hashes (gbm_mul) -- a row's monomials hash with one addition each. */
static inline ulong gbm_hash(const GbMons* M, const ulong* e) {
    ulong h = 0;
    for (slong v = 0; v < M->nv; v++) h += e[v] * M->rv[v];
    return h;
}
/* The table slot of a hash (the linear hash's low bits are mixed first). */
static inline ulong gbm_slot(const GbMons* M, ulong h) {
    return ((h ^ (h >> 31)) * UWORD(0x9E3779B97F4A7C15)) >> (FLINT_BITS - M->tlg);
}

/* ------------------------------------------------------------------ */
/*  Lane geometry                                                      */
/* ------------------------------------------------------------------ */

static inline int gbm_fmt_bits(int fmt) { return fmt == GBM_FMT_8 ? 8 : fmt == GBM_FMT_16 ? 16 : 64; }

/* The lane of variable v (v == nv: the degree lane) in format fmt: its word
 * and its shift (lanes most significant first, see the header comment). */
static inline void gbm_lane(slong nv, int ord, int fmt, slong v, slong* w, int* sh) {
    slong k;
    if (v == nv) k = ord == ORD_LEX ? nv : 0;
    else if (ord == ORD_LEX) k = v;
    else if (ord == ORD_DEGLEX) k = 1 + v;
    else k = nv - v;                                    /* grevlex: 1 + (nv - 1 - v) */
    int lb = gbm_fmt_bits(fmt);
    slong lpw = FLINT_BITS / lb;
    *w = k / lpw;
    *sh = (int)((lpw - 1 - k % lpw) * lb);
}

/* Make fmt the table's format (its geometry only: gbm_widen repacks). */
static inline void gbm_set_fmt(GbMons* M, int fmt) {
    M->fmt = fmt;
    M->lb = gbm_fmt_bits(fmt);
    slong lpw = FLINT_BITS / M->lb;
    M->nw = (M->nv + 1 + lpw - 1) / lpw;
    if (M->lb == FLINT_BITS) {
        M->dmax = ~UWORD(0); M->lmask = ~UWORD(0); M->guard = 0;
    } else {
        M->dmax = (UWORD(1) << (M->lb - 1)) - 1;
        M->lmask = (UWORD(1) << M->lb) - 1;
        M->guard = 0;
        for (slong j = 0; j < lpw; j++) M->guard |= UWORD(1) << (j * M->lb + M->lb - 1);
    }
    for (slong v = 0; v <= M->nv; v++) gbm_lane(M->nv, M->ord, fmt, v, M->vw + v, M->vs + v);
}

/* The smallest format holding total degree d. */
static inline int gbm_fmt_for(ulong d) {
    return d <= 127 ? GBM_FMT_8 : d <= 32767 ? GBM_FMT_16 : GBM_FMT_64;
}

/* Packing goes through a buffer of lanes: the variable lanes are consecutive
 * (lex: lanes 0..nv-1, the degree lane nv; deglex and grevlex: the degree
 * lane 0, then lanes 1..nv, grevlex's in reverse), so the lanes are copied
 * from the vector in one pass and each word is joined at fixed shifts, with
 * no dependence between its lanes -- OR-ing lane after lane into the word in
 * memory chained every lane through a store. */
#define GBM_LANES_MAX 136                   /* 128 variables in 8-bit lanes; else heap */

/* The lanes of the exponent vector e of degree d into L (nw * lanes per
 * word, the tail zero). */
static inline void gbm_to_lanes(const GbMons* M, const ulong* e, ulong d, ulong* L, slong nl) {
    slong nv = M->nv;
    if (M->ord == ORD_LEX) { memcpy(L, e, (size_t)nv * sizeof(ulong)); L[nv] = d; }
    else if (M->ord == ORD_DEGLEX) { L[0] = d; memcpy(L + 1, e, (size_t)nv * sizeof(ulong)); }
    else { L[0] = d; for (slong v = 0; v < nv; v++) L[nv - v] = e[v]; }
    for (slong k = nv + 1; k < nl; k++) L[k] = 0;
}

/* Pack the exponent vector e of degree d (d <= dmax) in the table's format. */
static inline void gbm_pack(const GbMons* M, const ulong* e, ulong d, ulong* p) {
    slong nw = M->nw;
    int lb = M->lb;
    if (lb == FLINT_BITS) { gbm_to_lanes(M, e, d, p, nw); return; }
    slong nl = nw * (FLINT_BITS / lb);
    ulong buf[GBM_LANES_MAX];
    ulong* L = nl <= GBM_LANES_MAX ? buf : flint_malloc((size_t)nl * sizeof(ulong));
    gbm_to_lanes(M, e, d, L, nl);
    if (lb == 8)
        for (slong w = 0; w < nw; w++) {
            const ulong* l = L + 8 * w;
            p[w] = (l[0] << 56) | (l[1] << 48) | (l[2] << 40) | (l[3] << 32)
                 | (l[4] << 24) | (l[5] << 16) | (l[6] << 8) | l[7];
        }
    else
        for (slong w = 0; w < nw; w++) {
            const ulong* l = L + 4 * w;
            p[w] = (l[0] << 48) | (l[1] << 32) | (l[2] << 16) | l[3];
        }
    if (L != buf) flint_free(L);
}

/* Unpack p (the table's format) into the exponent vector e: lane by lane
 * (each lane read independently; no chain through memory). */
static inline void gbm_unpack(const GbMons* M, const ulong* p, ulong* e) {
    const slong* vw = M->vw; const int* vs = M->vs;     /* locals: e may alias M */
    slong nv = M->nv;
    ulong lm = M->lmask;
    for (slong v = 0; v < nv; v++) e[v] = (p[vw[v]] >> vs[v]) & lm;
}

/* Unpack p, packed in format fmt (not necessarily the table's), into e: the
 * repacking paths only. */
static inline void gbm_unpack_fmt(const GbMons* M, int fmt, const ulong* p, ulong* e) {
    int lb = gbm_fmt_bits(fmt);
    ulong lm = lb == FLINT_BITS ? ~UWORD(0) : (UWORD(1) << lb) - 1;
    for (slong v = 0; v < M->nv; v++) {
        slong w; int sh;
        gbm_lane(M->nv, M->ord, fmt, v, &w, &sh);
        e[v] = (p[w] >> sh) & lm;
    }
}

/* The exponent vector of monomial a, into e (nv words). */
static inline void gbm_exp(const GbMons* M, slong a, ulong* e) {
    gbm_unpack(M, M->pk + a * M->nw, e);
}
/* The exponent of variable v in monomial a. */
static inline ulong gbm_e(const GbMons* M, slong a, slong v) {
    return (M->pk[a * M->nw + M->vw[v]] >> M->vs[v]) & M->lmask;
}

/* ------------------------------------------------------------------ */
/*  Life cycle                                                         */
/* ------------------------------------------------------------------ */

static inline void gbm_init(GbMons* M, slong nv, int ord) {
    memset(M, 0, sizeof *M);
    M->nv = nv; M->ord = ord;
    M->tlg = 10; M->tcap = WORD(1) << M->tlg;
    M->tab = flint_calloc((size_t)M->tcap, sizeof(ulong));
    M->rv = flint_malloc((size_t)(nv ? nv : 1) * sizeof(ulong));
    ulong z = UWORD(0x243F6A8885A308D3);            /* splitmix64: fixed, reproducible */
    for (slong v = 0; v < nv; v++) {
        z += UWORD(0x9E3779B97F4A7C15);
        ulong x = z;
        x = (x ^ (x >> 30)) * UWORD(0xBF58476D1CE4E5B9);
        x = (x ^ (x >> 27)) * UWORD(0x94D049BB133111EB);
        M->rv[v] = (x ^ (x >> 31)) | 1;
    }
    if (nv > FLINT_BITS || nv < 1) { M->mbits = 1; M->onebits = ~UWORD(0); }
    else {
        slong b = FLINT_BITS / nv;
        M->mbits = (int)(b > 8 ? 8 : b);
        for (slong v = 0; v < nv; v++) M->onebits |= UWORD(1) << (v * M->mbits);
    }
    M->vw = flint_malloc((size_t)(nv + 1) * sizeof(slong));
    M->vs = flint_malloc((size_t)(nv + 1) * sizeof(int));
    M->scr = flint_malloc((size_t)(nv + 1) * sizeof(ulong));
    M->ue = flint_malloc((size_t)(nv ? nv : 1) * sizeof(ulong));
    int f = gbm_start_fmt;
    gbm_set_fmt(M, f >= GBM_FMT_8 && f <= GBM_FMT_64 ? f : GBM_FMT_8);
}
static inline void gbm_clear(GbMons* M) {
    flint_free(M->pk); flint_free(M->deg); flint_free(M->mask); flint_free(M->hash); flint_free(M->tab);
    flint_free(M->rv); flint_free(M->vw); flint_free(M->vs); flint_free(M->scr); flint_free(M->ue);
}

/* Widen the table to the smallest format holding total degree d: every entry
 * is repacked; ids, degrees, masks, hashes and the hash table are unchanged.
 * Rare (an exponent or degree past 127, then past 32767). */
static inline void gbm_widen(GbMons* M, ulong d) {
    int nf = gbm_fmt_for(d);
    if (nf <= M->fmt) nf = M->fmt + 1;
    if (nf > GBM_FMT_64) return;
    int of = M->fmt;
    slong onw = M->nw;
    ulong* old = M->pk;
    gbm_set_fmt(M, nf);
    M->pk = flint_malloc((size_t)((M->cap ? M->cap : 1) * M->nw) * sizeof(ulong));
    for (slong k = 0; k < M->n; k++) {
        gbm_unpack_fmt(M, of, old + k * onw, M->ue);
        gbm_pack(M, M->ue, M->deg[k], M->pk + k * M->nw);
    }
    flint_free(old);
    M->widened++;
    GBP_COUNT(GBC_WIDEN, 1);
}
/* Room for total degree d (the format is widened when it does not fit). */
#define GBM_FIT(M, d) do { if ((d) > (M)->dmax) gbm_widen((M), (d)); } while (0)

/* ------------------------------------------------------------------ */
/*  Interning                                                          */
/* ------------------------------------------------------------------ */

/* The id of the packed vector p (the table's format; p must not point into
 * the table) of degree d and hash h, inserted when new; e is its unpacked
 * exponent vector when the caller has it (the mask of a new entry), or NULL. */
static inline slong gbm_id_pe(GbMons* M, const ulong* p, ulong h, ulong d, const ulong* e) {
    slong nw = M->nw;
    ulong at = gbm_slot(M, h);
    ulong tag = h & GBM_TAG_HI, sl;
    while ((sl = M->tab[at]) != 0) {
        if ((sl & GBM_TAG_HI) == tag) {
            slong k = (slong)(sl & GBM_TAG_LO) - 1;
            const ulong* pk = M->pk + k * nw;
            slong w = 0;
            while (w < nw && pk[w] == p[w]) w++;
            if (w == nw) return k;
        }
        at = (at + 1) & (ulong)(M->tcap - 1);
    }
    if (M->n == M->cap) {
        M->cap = M->cap ? 2 * M->cap : 1024;
        M->pk = flint_realloc(M->pk, (size_t)(M->cap * nw) * sizeof(ulong));
        M->deg = flint_realloc(M->deg, (size_t)M->cap * sizeof(ulong));
        M->mask = flint_realloc(M->mask, (size_t)M->cap * sizeof(ulong));
        M->hash = flint_realloc(M->hash, (size_t)M->cap * sizeof(ulong));
    }
    slong k = M->n++;
    memcpy(M->pk + k * nw, p, (size_t)nw * sizeof(ulong));
    if (!e) { gbm_unpack(M, p, M->ue); e = M->ue; }
    M->deg[k] = d; M->mask[k] = gbm_mask(M, e); M->hash[k] = h;
    M->tab[at] = tag | (ulong)(k + 1);
    if (2 * M->n > M->tcap) {                         /* rehash */
        flint_free(M->tab);
        M->tlg++; M->tcap *= 2;
        M->tab = flint_calloc((size_t)M->tcap, sizeof(ulong));
        for (slong i = 0; i < M->n; i++) {
            ulong a = gbm_slot(M, M->hash[i]);
            while (M->tab[a]) a = (a + 1) & (ulong)(M->tcap - 1);
            M->tab[a] = (M->hash[i] & GBM_TAG_HI) | (ulong)(i + 1);
        }
    }
    return k;
}
static inline slong gbm_id_p(GbMons* M, const ulong* p, ulong h, ulong d) {
    return gbm_id_pe(M, p, h, d, NULL);
}

/* The id of exponent vector e whose hash is h, inserted when new. */
static inline slong gbm_id_h(GbMons* M, const ulong* e, ulong h) {
    ulong d = 0;
    for (slong v = 0; v < M->nv; v++) d += e[v];
    GBM_FIT(M, d);
    gbm_pack(M, e, d, M->scr);
    return gbm_id_pe(M, M->scr, h, d, e);
}

/* The id of exponent vector e, inserted when new. */
static inline slong gbm_id(GbMons* M, const ulong* e) {
    return gbm_id_h(M, e, gbm_hash(M, e));
}

/* The id of the product of monomials a and b: word additions, the hash one
 * addition. */
static inline slong gbm_mul(GbMons* M, slong a, slong b) {
    ulong d = M->deg[a] + M->deg[b];
    GBM_FIT(M, d);
    slong nw = M->nw;
    const ulong* pa = M->pk + a * nw; const ulong* pb = M->pk + b * nw;
    ulong* scr = M->scr;
    for (slong w = 0; w < nw; w++) scr[w] = pa[w] + pb[w];
    return gbm_id_p(M, M->scr, M->hash[a] + M->hash[b], d);
}

/* The id of the quotient m / g (g divides m): word subtractions. */
static inline slong gbm_div(GbMons* M, slong m, slong g) {
    slong nw = M->nw;
    const ulong* pm = M->pk + m * nw; const ulong* pg = M->pk + g * nw;
    ulong* scr = M->scr;
    for (slong w = 0; w < nw; w++) scr[w] = pm[w] - pg[w];
    return gbm_id_p(M, M->scr, M->hash[m] - M->hash[g], M->deg[m] - M->deg[g]);
}

/* ------------------------------------------------------------------ */
/*  Order and divisibility                                             */
/* ------------------------------------------------------------------ */

/* < 0 when the packed vector pa (degree da) is the larger. */
static inline int gbm_cmp_p(const GbMons* M, const ulong* pa, ulong da, const ulong* pb, ulong db) {
    slong nw = M->nw;
    if (M->ord == ORD_DEGREVLEX) {
        if (da != db) return da > db ? -1 : 1;
        for (slong w = 0; w < nw; w++)
            if (pa[w] != pb[w]) return pa[w] < pb[w] ? -1 : 1;
        return 0;
    }
    for (slong w = 0; w < nw; w++)
        if (pa[w] != pb[w]) return pa[w] > pb[w] ? -1 : 1;
    return 0;
}

/* < 0 when monomial a is the larger (FLINT's descending term order). */
static inline int gbm_cmp(const GbMons* M, slong a, slong b) {
    if (a == b) return 0;
    slong nw = M->nw;
    return gbm_cmp_p(M, M->pk + a * nw, M->deg[a], M->pk + b * nw, M->deg[b]);
}

/* 1 when the packed pa divides pb, lane by lane: with every lane below its
 * guard bit, (pb | guard) - pa keeps a lane's guard exactly when that lane of
 * pb is >= pa's (no borrow crosses a lane). */
static inline int gbm_divides_p(const GbMons* M, const ulong* pa, const ulong* pb) {
    slong nw = M->nw;
    ulong G = M->guard;
    if (G) {
        for (slong w = 0; w < nw; w++) if ((((pb[w] | G) - pa[w]) & G) != G) return 0;
        return 1;
    }
    for (slong w = 0; w < nw; w++) if (pa[w] > pb[w]) return 0;
    return 1;
}

static inline int gbm_divides(const GbMons* M, slong a, slong b) {      /* a | b */
    if (M->mask[a] & ~M->mask[b]) return 0;
    return gbm_divides_p(M, M->pk + a * M->nw, M->pk + b * M->nw);
}

/* 1 when monomials a and b share no variable. */
static inline int gbm_coprime(const GbMons* M, slong a, slong b) {
    if (!(M->mask[a] & M->mask[b] & M->onebits)) return 1;
    for (slong v = 0; v < M->nv; v++) if (gbm_e(M, a, v) && gbm_e(M, b, v)) return 0;
    return 1;
}

/* 1 when lcm(a, b) is the monomial l. */
static inline int gbm_lcm_is(const GbMons* M, slong a, slong b, slong l) {
    for (slong v = 0; v < M->nv; v++) {
        ulong x = gbm_e(M, a, v), y = gbm_e(M, b, v);
        if ((x > y ? x : y) != gbm_e(M, l, v)) return 0;
    }
    return 1;
}

/* ------------------------------------------------------------------ */
/*  Packed vectors out of the table                                    */
/* ------------------------------------------------------------------ */

typedef struct {
    ulong* w;           /* nv + 1 words (room for any format) */
    ulong h, d;         /* hash, total degree */
    int fmt;            /* the format w is packed in */
} GbmVec;

static inline void gbm_vec_init(const GbMons* M, GbmVec* V) {
    V->w = flint_calloc((size_t)(M->nv + 1), sizeof(ulong));
    V->h = V->d = 0; V->fmt = M->fmt;
}
static inline void gbm_vec_clear(GbmVec* V) { flint_free(V->w); V->w = NULL; }

/* Repack V in the table's format if the table was widened since. */
static inline void gbm_vec_sync(GbMons* M, GbmVec* V) {
    if (V->fmt == M->fmt) return;
    gbm_unpack_fmt(M, V->fmt, V->w, M->ue);
    gbm_pack(M, M->ue, V->d, V->w);
    V->fmt = M->fmt;
}

/* V = monomial a. */
static inline void gbm_vec_of(GbMons* M, GbmVec* V, slong a) {
    memcpy(V->w, M->pk + a * M->nw, (size_t)M->nw * sizeof(ulong));
    V->h = M->hash[a]; V->d = M->deg[a]; V->fmt = M->fmt;
}

/* V = the exponent vector e, packed; its hash is NOT set (V->h = 0): the
 * caller sets V->h = gbm_hash(M, e) before interning it (an F5 S-pair
 * candidate is hashed only if it survives the syzygy test). */
static inline void gbm_vec_pack(GbMons* M, GbmVec* V, const ulong* e) {
    ulong d = 0;
    for (slong v = 0; v < M->nv; v++) d += e[v];
    GBM_FIT(M, d);
    gbm_pack(M, e, d, V->w);
    V->h = 0; V->d = d; V->fmt = M->fmt;
}

/* V = m / g (g divides m). */
static inline void gbm_vec_quo(GbMons* M, GbmVec* V, slong m, slong g) {
    slong nw = M->nw;
    const ulong* pm = M->pk + m * nw; const ulong* pg = M->pk + g * nw;
    for (slong w = 0; w < nw; w++) V->w[w] = pm[w] - pg[w];
    V->h = M->hash[m] - M->hash[g]; V->d = M->deg[m] - M->deg[g]; V->fmt = M->fmt;
}

/* V = (m / l) s (l divides m): the signature of a reducer's multiple. */
static inline void gbm_vec_quo_mul(GbMons* M, GbmVec* V, slong m, slong l, slong s) {
    ulong d = M->deg[m] - M->deg[l] + M->deg[s];
    GBM_FIT(M, d);
    slong nw = M->nw;
    const ulong* pm = M->pk + m * nw; const ulong* pl = M->pk + l * nw; const ulong* ps = M->pk + s * nw;
    for (slong w = 0; w < nw; w++) V->w[w] = (pm[w] - pl[w]) + ps[w];
    V->h = M->hash[m] - M->hash[l] + M->hash[s]; V->d = d; V->fmt = M->fmt;
}

/* B = A. */
static inline void gbm_vec_copy(const GbMons* M, GbmVec* B, const GbmVec* A) {
    memcpy(B->w, A->w, (size_t)(M->nv + 1) * sizeof(ulong));
    B->h = A->h; B->d = A->d; B->fmt = A->fmt;
}

/* The id of V, inserted when new. */
static inline slong gbm_vec_id(GbMons* M, GbmVec* V) {
    gbm_vec_sync(M, V);
    return gbm_id_p(M, V->w, V->h, V->d);
}

/* The id of the product of monomial a and V. */
static inline slong gbm_mul_vec(GbMons* M, slong a, GbmVec* V) {
    ulong d = M->deg[a] + V->d;
    GBM_FIT(M, d);
    gbm_vec_sync(M, V);
    slong nw = M->nw;
    const ulong* pa = M->pk + a * nw;
    ulong* scr = M->scr; const ulong* vw_ = V->w;
    for (slong w = 0; w < nw; w++) scr[w] = pa[w] + vw_[w];
    return gbm_id_p(M, M->scr, M->hash[a] + V->h, d);
}

/* < 0 when A is the larger (as gbm_cmp). */
static inline int gbm_vec_cmp(GbMons* M, GbmVec* A, GbmVec* B) {
    gbm_vec_sync(M, A); gbm_vec_sync(M, B);
    return gbm_cmp_p(M, A->w, A->d, B->w, B->d);
}

/* 1 when monomial a divides V; vm is V's divisibility mask (gbm_mask). */
static inline int gbm_divides_vec(GbMons* M, slong a, GbmVec* V, ulong vm) {
    if (M->mask[a] & ~vm) return 0;
    if (M->deg[a] > V->d) return 0;
    gbm_vec_sync(M, V);
    return gbm_divides_p(M, M->pk + a * M->nw, V->w);
}

/* ------------------------------------------------------------------ */
/*  Sorting, profile, heap                                             */
/* ------------------------------------------------------------------ */

/* Sort ids descending in the order (merge sort: qsort has no context). */
static inline void gbm_sort(const GbMons* M, slong* a, slong n, slong* tmp) {
    if (n < 2) return;
    if (n < 16) {
        for (slong i = 1; i < n; i++) {
            slong x = a[i], j = i;
            while (j > 0 && gbm_cmp(M, a[j - 1], x) > 0) { a[j] = a[j - 1]; j--; }
            a[j] = x;
        }
        return;
    }
    slong h = n / 2;
    gbm_sort(M, a, h, tmp);
    gbm_sort(M, a + h, n - h, tmp);
    slong i = 0, j = h, k = 0;
    while (i < h && j < n) tmp[k++] = gbm_cmp(M, a[i], a[j]) <= 0 ? a[i++] : a[j++];
    while (i < h) tmp[k++] = a[i++];
    while (j < n) tmp[k++] = a[j++];
    memcpy(a, tmp, (size_t)n * sizeof(slong));
}

/* MATHILDA_GB_PROFILE: record the table's size, its words per monomial and
 * its mean probe length (a successful lookup of entry k walks from its home
 * slot to its own: the displacement + 1 slots, each a hash compare).  Called
 * once per engine run, only while profiling; the largest table of the call is
 * kept. */
static inline void gbm_profile(const GbMons* M) {
    if (M->n <= gbp_cnt[GBC_TABLE]) return;
    int64_t sum = 0;
    for (slong a = 0; a < M->tcap; a++) {
        if (!M->tab[a]) continue;
        ulong home = gbm_slot(M, M->hash[(slong)(M->tab[a] & GBM_TAG_LO) - 1]);
        sum += (int64_t)(((ulong)a - home) & (ulong)(M->tcap - 1)) + 1;
    }
    gbp_cnt[GBC_TABLE] = M->n; gbp_cnt[GBC_TABLE_NV] = M->nv; gbp_cnt[GBC_PROBE_SUM] = sum;
    gbp_cnt[GBC_TABLE_WORDS] = M->nw; gbp_cnt[GBC_TABLE_BITS] = M->lb;
}

/* MATHILDA_GB_PROFILE=3: the row census (gb_prof.h) for the row u g, g's
 * key `key` >= 0, u the multiplier's id, len its terms. */
static inline void gbm_census(const GbMons* M, int64_t key, slong u, slong len) {
    int ph = gbp_switch(GBP_CENSUS);
    GbpList* L = gbp_census_list(key);
    int exact = 0, div = 0;
    for (int64_t k = 0; k < L->n && !exact; k++) {
        if (L->m[k] == u) exact = 1;
        else if (!div && gbm_divides(M, (slong)L->m[k], u)) div = 1;
    }
    gbp_cnt[GBC_CENSUS_ROWS]++; gbp_cnt[GBC_CENSUS_TERMS] += len;
    if (exact) { gbp_cnt[GBC_CENSUS_EXACT]++; gbp_cnt[GBC_CENSUS_EXACT_TERMS] += len; }
    else if (div) { gbp_cnt[GBC_CENSUS_DIV]++; gbp_cnt[GBC_CENSUS_DIV_TERMS] += len; }
    if (!exact) {
        if (L->n == L->c) {
            L->c = L->c ? 2 * L->c : 8;
            L->m = realloc(L->m, (size_t)L->c * sizeof(int64_t));
        }
        L->m[L->n++] = u;
    }
    gbp_switch(ph);
}

/* A max-heap of monomial ids in the order. */
typedef struct { slong* a; slong n, c; } GbmHeap;
static inline void gbm_heap_push(GbmHeap* H, const GbMons* M, slong x) {
    if (H->n == H->c) { H->c = H->c ? 2 * H->c : 256; H->a = flint_realloc(H->a, (size_t)H->c * sizeof(slong)); }
    slong i = H->n++;
    while (i > 0) {
        slong up = (i - 1) / 2;
        if (gbm_cmp(M, H->a[up], x) <= 0) break;       /* parent larger: stop */
        H->a[i] = H->a[up]; i = up;
    }
    H->a[i] = x;
}
static inline slong gbm_heap_pop(GbmHeap* H, const GbMons* M) {
    slong top = H->a[0], x = H->a[--H->n], i = 0;
    for (;;) {
        slong l = 2 * i + 1, r = l + 1, b = i;
        slong bv = x;
        if (l < H->n && gbm_cmp(M, H->a[l], bv) < 0) { b = l; bv = H->a[l]; }
        if (r < H->n && gbm_cmp(M, H->a[r], bv) < 0) { b = r; bv = H->a[r]; }
        if (b == i) break;
        H->a[i] = H->a[b]; i = b;
    }
    if (H->n) H->a[i] = x;
    return top;
}

#endif /* USE_FLINT */
#endif /* GB_MONS_H */
