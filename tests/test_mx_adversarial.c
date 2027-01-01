/* test_mx_adversarial.c -- the MX reader on damaged and hostile input.
 *
 * Every truncation and many corruptions of small files, with the checksums
 * recomputed so that the validators behind them are reached. The reader must
 * return -- an expression that can be walked, or an error -- and never crash,
 * hang or allocate without bound. Run it under AddressSanitizer as well.
 */
#include "test_mx_util.h"
#include "test_utils.h"

static const char* const sources[] = {
    "{0, -5, 2^70, 1.5, \"text\", x, ctx`y, f[a, b][c], Hold[x_ + 1]}",
    "N[{Pi, E}, 40]",
    "{NDArray[{{1., 2.}, {3., 4.}}], NDArray[{1, 2, 3}], NDArray[{1, 0}, DataType -> \"bool\"]}",
    "SparseArray[{{1, 2} -> 1.5, {3, 1} -> 2.5, {3, 4} -> 1.}, {4, 5}]",
    "SparseArray[{{1, 2, 1} -> a, {2, 1, 3} -> b}, {2, 2, 3}, z]",
    "{LinkedList[{1, 2}], LinkedList[{a, b}], PVector[{1., 2.}], PVector[{a, b}]}",
    "With[{q = h[1, 2, 3]}, {q, q, {q, q}}]",
    "Compile[{{x, _Real}, {n, _Integer}, {v, _Real, 1}}, Sin[x] + n + Total[v]]",
    "N[Range[600]]",
};
enum { NSOURCES = sizeof sources / sizeof sources[0] };

static uint64_t rng = UINT64_C(0x1234567890ABCDEF);
static uint64_t next(void)
{
    rng ^= rng << 13; rng ^= rng >> 7; rng ^= rng << 17;
    return rng;
}

/* Recompute the header's and every reachable block's checksum. */
static void reseal(uint8_t* b, size_t n)
{
    size_t at = MX_HEADER_LEN;
    if (n < MX_HEADER_LEN) return;
    mx_store_le(b + 56, mx_hash64(b, 56), 8);
    while (n - at >= MX_BLOCK_HEADER) {
        size_t len = (size_t)mx_load_le(b + at + 4, 4);
        if (len == 0 || len > n - at - MX_BLOCK_HEADER) return;
        mx_store_le(b + at + 8, mx_hash64(b + at + MX_BLOCK_HEADER, len), 8);
        at += MX_BLOCK_HEADER + len;
    }
}

static long accepted = 0, refused = 0;

/* Read, and use what comes back in ways that touch all of it. */
static void attempt(const uint8_t* b, size_t n)
{
    MxError err;
    uint8_t* copy = (uint8_t*)malloc(n ? n : 1);     /* exact size: ASan sees an overrun */
    Expr* e;
    memcpy(copy, b, n);
    e = decode(copy, n, &err);
    free(copy);
    if (e) {
        MxBuf again = encode(e, MX_CODEC_NONE);
        char* s = expr_to_string(e);
        (void)expr_hash(e);
        check(again.n > 0, "a value that was read can be written", __LINE__);
        free(s);
        mx_buf_free(&again);
        expr_free(e);
        accepted++;
    } else {
        check(err.st != MX_OK, "a refusal has a reason", __LINE__);
        refused++;
    }
}

static void one_source(const char* src, int codec)
{
    Expr* e = run(src);
    MxBuf b = encode(e, codec);
    uint8_t* w;
    size_t i;
    int k;
    expr_free(e);
    if (!b.n) return;                                /* codec not in this build */
    w = (uint8_t*)malloc(b.n + 8);

    for (i = 0; i < b.n; i++) attempt(b.p, i);       /* truncations */
    memcpy(w, b.p, b.n);
    memset(w + b.n, 0, 8);
    attempt(w, b.n + 8);                             /* trailing bytes */

    for (i = 0; i < b.n; i++) {                      /* one byte, checksums as they were */
        MxError err;
        Expr* d;
        memcpy(w, b.p, b.n);
        w[i] ^= (uint8_t)(1u << (next() % 8));
        d = decode(w, b.n, &err);
        check(d == NULL, "a flipped bit is found", __LINE__);
        expr_free(d);
    }
    for (i = 0; i < b.n; i++) {                      /* one byte, resealed */
        static const uint8_t vals[] = { 0x00, 0x01, 0x7F, 0x80, 0xFF };
        for (k = 0; k < 8; k++) {
            memcpy(w, b.p, b.n);
            if (k < 5) w[i] = vals[k];
            else w[i] = (uint8_t)next();
            reseal(w, b.n);
            attempt(w, b.n);
        }
    }
    for (k = 0; k < 4000; k++) {                     /* several bytes, resealed */
        int m = 2 + (int)(next() % 6);
        memcpy(w, b.p, b.n);
        while (m--) w[MX_HEADER_LEN + next() % (b.n - MX_HEADER_LEN)] = (uint8_t)next();
        reseal(w, b.n);
        attempt(w, b.n);
    }
    free(w);
    mx_buf_free(&b);
}

/* A file of one node stream, `nodes`, and no symbols. */
static void forged(const uint8_t* nodes, size_t n, uint64_t blob)
{
    uint8_t b[512];
    memset(b, 0, sizeof b);
    memcpy(b, MX_MAGIC, MX_MAGIC_LEN);
    mx_store_le(b + 8, 1, 2);
    mx_store_le(b + 32, n, 8);
    mx_store_le(b + 40, blob, 8);
    mx_store_le(b + MX_HEADER_LEN, n, 4);
    mx_store_le(b + MX_HEADER_LEN + 4, n, 4);
    memcpy(b + MX_HEADER_LEN + MX_BLOCK_HEADER, nodes, n);
    reseal(b, MX_HEADER_LEN + MX_BLOCK_HEADER + n);
    {
        MxError err;
        Expr* e = decode(b, MX_HEADER_LEN + MX_BLOCK_HEADER + n, &err);
        check(e == NULL, "a forged stream is refused", __LINE__);
        expr_free(e);
    }
}
#define FORGED(blob, ...) do { static const uint8_t s_[] = { __VA_ARGS__ }; forged(s_, sizeof s_, blob); } while (0)

int main(void)
{
    int i;
    symtab_init();
    core_init();
    test_mute_messages();

    FORGED(0, MX_OP_FUN, 0);                                   /* no head */
    FORGED(0, MX_OP_FUN, 0xFF, 0xFF, 0xFF, 0xFF, 0x7F);
    FORGED(0, MX_OP_REF, 0);
    FORGED(0, MX_OP_SYM, 0);
    FORGED(0, MX_OP_STR, 0xFF, 0xFF, 0xFF, 0xFF, 0xFF, 0xFF, 0xFF, 0xFF, 0x7F);
    FORGED(0, MX_OP_STR, 0xFF, 0xFF, 0xFF, 0xFF, 0xFF, 0xFF, 0xFF, 0xFF, 0xFF, 0x7F);
    FORGED(UINT64_C(1) << 60, MX_OP_STR, 0x80, 0x80, 0x80, 0x80, 0x80, 0x80, 0x80, 0x80, 0x10);
    FORGED(0, MX_OP_ND, 0, 0, 2, 0x80, 0x80, 0x80, 0x80, 0x10, 0x80, 0x80, 0x80, 0x80, 0x10);
    FORGED(0, MX_OP_ND, 0, 0, 65, 1);
    FORGED(0, MX_OP_ND, 9, 0, 1, 1, 0, 0, 0, 0, 0, 0, 0, 0);
    FORGED(0, MX_OP_ND, 0, 1, 1, 1, 0, 0, 0, 0, 0, 0, 0xF8, 0x7F);      /* NaN in a packed list */
    FORGED(0, MX_OP_INT, 2, MX_OP_LLIST, MX_EL_BOXED, 5);
    FORGED(0, MX_OP_INT, 2, MX_OP_PVEC, MX_EL_BOXED, 0xFF, 0xFF, 0xFF, 0xFF, 0x7F);
    FORGED(0, MX_OP_INT, 2, MX_OP_COMPILED);
    FORGED(0, MX_OP_INT, 2, MX_OP_INT, 2);                     /* two values */
    FORGED(0, 0x7F);

    for (i = 0; i < NSOURCES; i++) one_source(sources[i], MX_CODEC_NONE);
    one_source(sources[0], MX_CODEC_ZLIB);
    one_source(sources[8], MX_CODEC_ZLIB);
    one_source(sources[8], MX_CODEC_ZSTD);

    printf("mx_adversarial_tests: %d checks, %d failures (%ld read, %ld refused)\n",
           checks, failures, accepted, refused);
    return failures ? 1 : 0;
}
