/* hash_digest.c -- MD5, SHA-1, SHA-2, SHA-3/Keccak, CRC-32 and Adler-32 over
 * a byte string, for Hash[s, "type", format]. See hash_digest.h.
 *
 * Every algorithm is written from its specification for strict C99: unsigned
 * 32- and 64-bit words with explicit rotations, big- or little-endian loads
 * spelled out byte by byte (so the host's byte order never matters), and no
 * allocation. Each streams one block at a time from the caller's buffer and
 * pads the final block or two in a 256-byte stack buffer. */

#include "hash_digest.h"
#include <string.h>

/* ---- shared helpers --------------------------------------------------- */

static uint32_t rol32(uint32_t x, int k) { return (x << k) | (x >> (32 - k)); }
static uint32_t ror32(uint32_t x, int k) { return (x >> k) | (x << (32 - k)); }
static uint64_t ror64(uint64_t x, int k) { return (x >> k) | (x << (64 - k)); }
static uint64_t rol64(uint64_t x, int k) { return k ? (x << k) | (x >> (64 - k)) : x; }

static uint32_t ld32be(const uint8_t* p) {
    return ((uint32_t)p[0] << 24) | ((uint32_t)p[1] << 16) | ((uint32_t)p[2] << 8) | p[3];
}
static uint32_t ld32le(const uint8_t* p) {
    return ((uint32_t)p[3] << 24) | ((uint32_t)p[2] << 16) | ((uint32_t)p[1] << 8) | p[0];
}
static uint64_t ld64be(const uint8_t* p) {
    return ((uint64_t)ld32be(p) << 32) | ld32be(p + 4);
}
static uint64_t ld64le(const uint8_t* p) {
    return ((uint64_t)ld32le(p + 4) << 32) | ld32le(p);
}
static void st32be(uint8_t* p, uint32_t v) {
    p[0] = (uint8_t)(v >> 24); p[1] = (uint8_t)(v >> 16); p[2] = (uint8_t)(v >> 8); p[3] = (uint8_t)v;
}
static void st32le(uint8_t* p, uint32_t v) {
    p[0] = (uint8_t)v; p[1] = (uint8_t)(v >> 8); p[2] = (uint8_t)(v >> 16); p[3] = (uint8_t)(v >> 24);
}
static void st64be(uint8_t* p, uint64_t v) { st32be(p, (uint32_t)(v >> 32)); st32be(p + 4, (uint32_t)v); }
static void st64le(uint8_t* p, uint64_t v) { st32le(p, (uint32_t)v); st32le(p + 4, (uint32_t)(v >> 32)); }

/* Merkle-Damgard driver for the 64-byte-block hashes (MD5, SHA-1, SHA-256):
 * every whole block of the message, then 0x80, zeros, and the bit length in
 * the last 8 bytes (big- or little-endian). */
typedef void (*Block64)(uint32_t* st, const uint8_t* blk);
static void md64(Block64 f, uint32_t* st, const uint8_t* data, size_t n, int le_len) {
    size_t full = n / 64;
    for (size_t i = 0; i < full; i++) f(st, data + 64 * i);
    uint8_t tail[128];
    size_t rem = n - 64 * full;
    memset(tail, 0, sizeof tail);
    if (rem) memcpy(tail, data + 64 * full, rem);
    tail[rem] = 0x80;
    size_t tl = (rem < 56) ? 64 : 128;
    uint64_t bits = (uint64_t)n * 8u;
    if (le_len) st64le(tail + tl - 8, bits); else st64be(tail + tl - 8, bits);
    f(st, tail);
    if (tl == 128) f(st, tail + 64);
}

/* ---- MD5 (RFC 1321) ---------------------------------------------------- */

static const uint32_t MD5_K[64] = {
    0xd76aa478, 0xe8c7b756, 0x242070db, 0xc1bdceee, 0xf57c0faf, 0x4787c62a, 0xa8304613, 0xfd469501,
    0x698098d8, 0x8b44f7af, 0xffff5bb1, 0x895cd7be, 0x6b901122, 0xfd987193, 0xa679438e, 0x49b40821,
    0xf61e2562, 0xc040b340, 0x265e5a51, 0xe9b6c7aa, 0xd62f105d, 0x02441453, 0xd8a1e681, 0xe7d3fbc8,
    0x21e1cde6, 0xc33707d6, 0xf4d50d87, 0x455a14ed, 0xa9e3e905, 0xfcefa3f8, 0x676f02d9, 0x8d2a4c8a,
    0xfffa3942, 0x8771f681, 0x6d9d6122, 0xfde5380c, 0xa4beea44, 0x4bdecfa9, 0xf6bb4b60, 0xbebfbc70,
    0x289b7ec6, 0xeaa127fa, 0xd4ef3085, 0x04881d05, 0xd9d4d039, 0xe6db99e5, 0x1fa27cf8, 0xc4ac5665,
    0xf4292244, 0x432aff97, 0xab9423a7, 0xfc93a039, 0x655b59c3, 0x8f0ccc92, 0xffeff47d, 0x85845dd1,
    0x6fa87e4f, 0xfe2ce6e0, 0xa3014314, 0x4e0811a1, 0xf7537e82, 0xbd3af235, 0x2ad7d2bb, 0xeb86d391
};
static const int MD5_R[64] = {
    7, 12, 17, 22, 7, 12, 17, 22, 7, 12, 17, 22, 7, 12, 17, 22,
    5,  9, 14, 20, 5,  9, 14, 20, 5,  9, 14, 20, 5,  9, 14, 20,
    4, 11, 16, 23, 4, 11, 16, 23, 4, 11, 16, 23, 4, 11, 16, 23,
    6, 10, 15, 21, 6, 10, 15, 21, 6, 10, 15, 21, 6, 10, 15, 21
};

static void md5_block(uint32_t* st, const uint8_t* blk) {
    uint32_t m[16];
    for (int i = 0; i < 16; i++) m[i] = ld32le(blk + 4 * i);
    uint32_t a = st[0], b = st[1], c = st[2], d = st[3];
    for (int i = 0; i < 64; i++) {
        uint32_t f; int g;
        if (i < 16)      { f = (b & c) | (~b & d);  g = i; }
        else if (i < 32) { f = (d & b) | (~d & c);  g = (5 * i + 1) & 15; }
        else if (i < 48) { f = b ^ c ^ d;           g = (3 * i + 5) & 15; }
        else             { f = c ^ (b | ~d);        g = (7 * i) & 15; }
        uint32_t t = d; d = c; c = b;
        b = b + rol32(a + f + MD5_K[i] + m[g], MD5_R[i]);
        a = t;
    }
    st[0] += a; st[1] += b; st[2] += c; st[3] += d;
}

static int md5(const uint8_t* data, size_t n, uint8_t* out) {
    uint32_t st[4] = { 0x67452301, 0xefcdab89, 0x98badcfe, 0x10325476 };
    md64(md5_block, st, data, n, 1);
    for (int i = 0; i < 4; i++) st32le(out + 4 * i, st[i]);
    return 16;
}

/* ---- SHA-1 (FIPS 180-4) ------------------------------------------------ */

static void sha1_block(uint32_t* st, const uint8_t* blk) {
    uint32_t w[80];
    for (int i = 0; i < 16; i++) w[i] = ld32be(blk + 4 * i);
    for (int i = 16; i < 80; i++) w[i] = rol32(w[i - 3] ^ w[i - 8] ^ w[i - 14] ^ w[i - 16], 1);
    uint32_t a = st[0], b = st[1], c = st[2], d = st[3], e = st[4];
    for (int i = 0; i < 80; i++) {
        uint32_t f, k;
        if (i < 20)      { f = (b & c) | (~b & d);          k = 0x5a827999; }
        else if (i < 40) { f = b ^ c ^ d;                   k = 0x6ed9eba1; }
        else if (i < 60) { f = (b & c) | (b & d) | (c & d); k = 0x8f1bbcdc; }
        else             { f = b ^ c ^ d;                   k = 0xca62c1d6; }
        uint32_t t = rol32(a, 5) + f + e + k + w[i];
        e = d; d = c; c = rol32(b, 30); b = a; a = t;
    }
    st[0] += a; st[1] += b; st[2] += c; st[3] += d; st[4] += e;
}

static int sha1(const uint8_t* data, size_t n, uint8_t* out) {
    uint32_t st[5] = { 0x67452301, 0xefcdab89, 0x98badcfe, 0x10325476, 0xc3d2e1f0 };
    md64(sha1_block, st, data, n, 0);
    for (int i = 0; i < 5; i++) st32be(out + 4 * i, st[i]);
    return 20;
}

/* ---- SHA-224 / SHA-256 ------------------------------------------------- */

static const uint32_t K256[64] = {
    0x428a2f98, 0x71374491, 0xb5c0fbcf, 0xe9b5dba5, 0x3956c25b, 0x59f111f1, 0x923f82a4, 0xab1c5ed5,
    0xd807aa98, 0x12835b01, 0x243185be, 0x550c7dc3, 0x72be5d74, 0x80deb1fe, 0x9bdc06a7, 0xc19bf174,
    0xe49b69c1, 0xefbe4786, 0x0fc19dc6, 0x240ca1cc, 0x2de92c6f, 0x4a7484aa, 0x5cb0a9dc, 0x76f988da,
    0x983e5152, 0xa831c66d, 0xb00327c8, 0xbf597fc7, 0xc6e00bf3, 0xd5a79147, 0x06ca6351, 0x14292967,
    0x27b70a85, 0x2e1b2138, 0x4d2c6dfc, 0x53380d13, 0x650a7354, 0x766a0abb, 0x81c2c92e, 0x92722c85,
    0xa2bfe8a1, 0xa81a664b, 0xc24b8b70, 0xc76c51a3, 0xd192e819, 0xd6990624, 0xf40e3585, 0x106aa070,
    0x19a4c116, 0x1e376c08, 0x2748774c, 0x34b0bcb5, 0x391c0cb3, 0x4ed8aa4a, 0x5b9cca4f, 0x682e6ff3,
    0x748f82ee, 0x78a5636f, 0x84c87814, 0x8cc70208, 0x90befffa, 0xa4506ceb, 0xbef9a3f7, 0xc67178f2
};

static void sha256_block(uint32_t* st, const uint8_t* blk) {
    uint32_t w[64];
    for (int i = 0; i < 16; i++) w[i] = ld32be(blk + 4 * i);
    for (int i = 16; i < 64; i++) {
        uint32_t s0 = ror32(w[i - 15], 7) ^ ror32(w[i - 15], 18) ^ (w[i - 15] >> 3);
        uint32_t s1 = ror32(w[i - 2], 17) ^ ror32(w[i - 2], 19) ^ (w[i - 2] >> 10);
        w[i] = w[i - 16] + s0 + w[i - 7] + s1;
    }
    uint32_t a = st[0], b = st[1], c = st[2], d = st[3], e = st[4], f = st[5], g = st[6], h = st[7];
    for (int i = 0; i < 64; i++) {
        uint32_t S1 = ror32(e, 6) ^ ror32(e, 11) ^ ror32(e, 25);
        uint32_t ch = (e & f) ^ (~e & g);
        uint32_t t1 = h + S1 + ch + K256[i] + w[i];
        uint32_t S0 = ror32(a, 2) ^ ror32(a, 13) ^ ror32(a, 22);
        uint32_t mj = (a & b) ^ (a & c) ^ (b & c);
        uint32_t t2 = S0 + mj;
        h = g; g = f; f = e; e = d + t1; d = c; c = b; b = a; a = t1 + t2;
    }
    st[0] += a; st[1] += b; st[2] += c; st[3] += d; st[4] += e; st[5] += f; st[6] += g; st[7] += h;
}

static int sha256_family(const uint8_t* data, size_t n, uint8_t* out, int is224) {
    static const uint32_t IV256[8] = { 0x6a09e667, 0xbb67ae85, 0x3c6ef372, 0xa54ff53a,
                                       0x510e527f, 0x9b05688c, 0x1f83d9ab, 0x5be0cd19 };
    static const uint32_t IV224[8] = { 0xc1059ed8, 0x367cd507, 0x3070dd17, 0xf70e5939,
                                       0xffc00b31, 0x68581511, 0x64f98fa7, 0xbefa4fa4 };
    uint32_t st[8];
    memcpy(st, is224 ? IV224 : IV256, sizeof st);
    md64(sha256_block, st, data, n, 0);
    int words = is224 ? 7 : 8;
    for (int i = 0; i < words; i++) st32be(out + 4 * i, st[i]);
    return 4 * words;
}

/* ---- SHA-384 / SHA-512 ------------------------------------------------- */

static const uint64_t K512[80] = {
    UINT64_C(0x428a2f98d728ae22), UINT64_C(0x7137449123ef65cd), UINT64_C(0xb5c0fbcfec4d3b2f), UINT64_C(0xe9b5dba58189dbbc),
    UINT64_C(0x3956c25bf348b538), UINT64_C(0x59f111f1b605d019), UINT64_C(0x923f82a4af194f9b), UINT64_C(0xab1c5ed5da6d8118),
    UINT64_C(0xd807aa98a3030242), UINT64_C(0x12835b0145706fbe), UINT64_C(0x243185be4ee4b28c), UINT64_C(0x550c7dc3d5ffb4e2),
    UINT64_C(0x72be5d74f27b896f), UINT64_C(0x80deb1fe3b1696b1), UINT64_C(0x9bdc06a725c71235), UINT64_C(0xc19bf174cf692694),
    UINT64_C(0xe49b69c19ef14ad2), UINT64_C(0xefbe4786384f25e3), UINT64_C(0x0fc19dc68b8cd5b5), UINT64_C(0x240ca1cc77ac9c65),
    UINT64_C(0x2de92c6f592b0275), UINT64_C(0x4a7484aa6ea6e483), UINT64_C(0x5cb0a9dcbd41fbd4), UINT64_C(0x76f988da831153b5),
    UINT64_C(0x983e5152ee66dfab), UINT64_C(0xa831c66d2db43210), UINT64_C(0xb00327c898fb213f), UINT64_C(0xbf597fc7beef0ee4),
    UINT64_C(0xc6e00bf33da88fc2), UINT64_C(0xd5a79147930aa725), UINT64_C(0x06ca6351e003826f), UINT64_C(0x142929670a0e6e70),
    UINT64_C(0x27b70a8546d22ffc), UINT64_C(0x2e1b21385c26c926), UINT64_C(0x4d2c6dfc5ac42aed), UINT64_C(0x53380d139d95b3df),
    UINT64_C(0x650a73548baf63de), UINT64_C(0x766a0abb3c77b2a8), UINT64_C(0x81c2c92e47edaee6), UINT64_C(0x92722c851482353b),
    UINT64_C(0xa2bfe8a14cf10364), UINT64_C(0xa81a664bbc423001), UINT64_C(0xc24b8b70d0f89791), UINT64_C(0xc76c51a30654be30),
    UINT64_C(0xd192e819d6ef5218), UINT64_C(0xd69906245565a910), UINT64_C(0xf40e35855771202a), UINT64_C(0x106aa07032bbd1b8),
    UINT64_C(0x19a4c116b8d2d0c8), UINT64_C(0x1e376c085141ab53), UINT64_C(0x2748774cdf8eeb99), UINT64_C(0x34b0bcb5e19b48a8),
    UINT64_C(0x391c0cb3c5c95a63), UINT64_C(0x4ed8aa4ae3418acb), UINT64_C(0x5b9cca4f7763e373), UINT64_C(0x682e6ff3d6b2b8a3),
    UINT64_C(0x748f82ee5defb2fc), UINT64_C(0x78a5636f43172f60), UINT64_C(0x84c87814a1f0ab72), UINT64_C(0x8cc702081a6439ec),
    UINT64_C(0x90befffa23631e28), UINT64_C(0xa4506cebde82bde9), UINT64_C(0xbef9a3f7b2c67915), UINT64_C(0xc67178f2e372532b),
    UINT64_C(0xca273eceea26619c), UINT64_C(0xd186b8c721c0c207), UINT64_C(0xeada7dd6cde0eb1e), UINT64_C(0xf57d4f7fee6ed178),
    UINT64_C(0x06f067aa72176fba), UINT64_C(0x0a637dc5a2c898a6), UINT64_C(0x113f9804bef90dae), UINT64_C(0x1b710b35131c471b),
    UINT64_C(0x28db77f523047d84), UINT64_C(0x32caab7b40c72493), UINT64_C(0x3c9ebe0a15c9bebc), UINT64_C(0x431d67c49c100d4c),
    UINT64_C(0x4cc5d4becb3e42b6), UINT64_C(0x597f299cfc657e2a), UINT64_C(0x5fcb6fab3ad6faec), UINT64_C(0x6c44198c4a475817)
};

static void sha512_block(uint64_t* st, const uint8_t* blk) {
    uint64_t w[80];
    for (int i = 0; i < 16; i++) w[i] = ld64be(blk + 8 * i);
    for (int i = 16; i < 80; i++) {
        uint64_t s0 = ror64(w[i - 15], 1) ^ ror64(w[i - 15], 8) ^ (w[i - 15] >> 7);
        uint64_t s1 = ror64(w[i - 2], 19) ^ ror64(w[i - 2], 61) ^ (w[i - 2] >> 6);
        w[i] = w[i - 16] + s0 + w[i - 7] + s1;
    }
    uint64_t a = st[0], b = st[1], c = st[2], d = st[3], e = st[4], f = st[5], g = st[6], h = st[7];
    for (int i = 0; i < 80; i++) {
        uint64_t S1 = ror64(e, 14) ^ ror64(e, 18) ^ ror64(e, 41);
        uint64_t ch = (e & f) ^ (~e & g);
        uint64_t t1 = h + S1 + ch + K512[i] + w[i];
        uint64_t S0 = ror64(a, 28) ^ ror64(a, 34) ^ ror64(a, 39);
        uint64_t mj = (a & b) ^ (a & c) ^ (b & c);
        uint64_t t2 = S0 + mj;
        h = g; g = f; f = e; e = d + t1; d = c; c = b; b = a; a = t1 + t2;
    }
    st[0] += a; st[1] += b; st[2] += c; st[3] += d; st[4] += e; st[5] += f; st[6] += g; st[7] += h;
}

static int sha512_family(const uint8_t* data, size_t n, uint8_t* out, int is384) {
    static const uint64_t IV512[8] = {
        UINT64_C(0x6a09e667f3bcc908), UINT64_C(0xbb67ae8584caa73b), UINT64_C(0x3c6ef372fe94f82b), UINT64_C(0xa54ff53a5f1d36f1),
        UINT64_C(0x510e527fade682d1), UINT64_C(0x9b05688c2b3e6c1f), UINT64_C(0x1f83d9abfb41bd6b), UINT64_C(0x5be0cd19137e2179) };
    static const uint64_t IV384[8] = {
        UINT64_C(0xcbbb9d5dc1059ed8), UINT64_C(0x629a292a367cd507), UINT64_C(0x9159015a3070dd17), UINT64_C(0x152fecd8f70e5939),
        UINT64_C(0x67332667ffc00b31), UINT64_C(0x8eb44a8768581511), UINT64_C(0xdb0c2e0d64f98fa7), UINT64_C(0x47b5481dbefa4fa4) };
    uint64_t st[8];
    memcpy(st, is384 ? IV384 : IV512, sizeof st);
    size_t full = n / 128;
    for (size_t i = 0; i < full; i++) sha512_block(st, data + 128 * i);
    uint8_t tail[256];
    size_t rem = n - 128 * full;
    memset(tail, 0, sizeof tail);
    if (rem) memcpy(tail, data + 128 * full, rem);
    tail[rem] = 0x80;
    size_t tl = (rem < 112) ? 128 : 256;
    /* 128-bit big-endian bit length; the high word holds n's top 3 bits. */
    st64be(tail + tl - 16, (uint64_t)n >> 61);
    st64be(tail + tl - 8, (uint64_t)n << 3);
    sha512_block(st, tail);
    if (tl == 256) sha512_block(st, tail + 128);
    int words = is384 ? 6 : 8;
    for (int i = 0; i < words; i++) st64be(out + 8 * i, st[i]);
    return 8 * words;
}

/* ---- Keccak-f[1600]: SHA-3 (pad 0x06) and Keccak (pad 0x01) ------------ */

static const uint64_t KECCAK_RC[24] = {
    UINT64_C(0x0000000000000001), UINT64_C(0x0000000000008082), UINT64_C(0x800000000000808a), UINT64_C(0x8000000080008000),
    UINT64_C(0x000000000000808b), UINT64_C(0x0000000080000001), UINT64_C(0x8000000080008081), UINT64_C(0x8000000000008009),
    UINT64_C(0x000000000000008a), UINT64_C(0x0000000000000088), UINT64_C(0x0000000080008009), UINT64_C(0x000000008000000a),
    UINT64_C(0x000000008000808b), UINT64_C(0x800000000000008b), UINT64_C(0x8000000000008089), UINT64_C(0x8000000000008003),
    UINT64_C(0x8000000000008002), UINT64_C(0x8000000000000080), UINT64_C(0x000000000000800a), UINT64_C(0x800000008000000a),
    UINT64_C(0x8000000080008081), UINT64_C(0x8000000000008080), UINT64_C(0x0000000080000001), UINT64_C(0x8000000080008008)
};
/* rho offsets and pi destinations, indexed x + 5 y */
static const int KECCAK_ROT[25] = {
     0,  1, 62, 28, 27,
    36, 44,  6, 55, 20,
     3, 10, 43, 25, 39,
    41, 45, 15, 21,  8,
    18,  2, 61, 56, 14
};

static void keccak_f(uint64_t* A) {
    for (int round = 0; round < 24; round++) {
        uint64_t C[5], D[5], B[25];
        for (int x = 0; x < 5; x++) C[x] = A[x] ^ A[x + 5] ^ A[x + 10] ^ A[x + 15] ^ A[x + 20];
        for (int x = 0; x < 5; x++) D[x] = C[(x + 4) % 5] ^ rol64(C[(x + 1) % 5], 1);
        for (int i = 0; i < 25; i++) A[i] ^= D[i % 5];
        /* rho and pi: B[y, 2x + 3y] = rot(A[x, y], r[x, y]) */
        for (int x = 0; x < 5; x++)
            for (int y = 0; y < 5; y++)
                B[y + 5 * ((2 * x + 3 * y) % 5)] = rol64(A[x + 5 * y], KECCAK_ROT[x + 5 * y]);
        for (int x = 0; x < 5; x++)
            for (int y = 0; y < 5; y++)
                A[x + 5 * y] = B[x + 5 * y] ^ (~B[(x + 1) % 5 + 5 * y] & B[(x + 2) % 5 + 5 * y]);
        A[0] ^= KECCAK_RC[round];
    }
}

static int keccak(const uint8_t* data, size_t n, uint8_t* out, int outlen, uint8_t pad) {
    uint64_t A[25];
    memset(A, 0, sizeof A);
    size_t rate = 200 - 2 * (size_t)outlen;
    while (n >= rate) {
        for (size_t i = 0; i < rate / 8; i++) A[i] ^= ld64le(data + 8 * i);
        keccak_f(A);
        data += rate; n -= rate;
    }
    uint8_t blk[200];
    memset(blk, 0, rate);
    if (n) memcpy(blk, data, n);
    blk[n] ^= pad;
    blk[rate - 1] ^= 0x80;
    for (size_t i = 0; i < rate / 8; i++) A[i] ^= ld64le(blk + 8 * i);
    keccak_f(A);
    for (int i = 0; i < outlen; i++) out[i] = (uint8_t)(A[i / 8] >> (8 * (i % 8)));
    return outlen;
}

/* ---- CRC-32 (zlib: reflected 0xEDB88320) and Adler-32 -------------------- */

static int crc32(const uint8_t* data, size_t n, uint8_t* out) {
    uint32_t c = 0xffffffffu;
    for (size_t i = 0; i < n; i++) {
        c ^= data[i];
        for (int k = 0; k < 8; k++) c = (c >> 1) ^ (0xedb88320u & (0u - (c & 1u)));
    }
    st32be(out, c ^ 0xffffffffu);
    return 4;
}

static int adler32(const uint8_t* data, size_t n, uint8_t* out) {
    uint32_t a = 1, b = 0;
    for (size_t i = 0; i < n; i++) {
        a = (a + data[i]) % 65521u;
        b = (b + a) % 65521u;
    }
    st32be(out, (b << 16) | a);
    return 4;
}

/* ---- dispatch ------------------------------------------------------------ */

int hash_digest(const char* t, const uint8_t* data, size_t n, uint8_t* out) {
    if (strcmp(t, "MD5") == 0) return md5(data, n, out);
    if (strcmp(t, "SHA") == 0) return sha1(data, n, out);
    if (strcmp(t, "SHA224") == 0) return sha256_family(data, n, out, 1);
    if (strcmp(t, "SHA256") == 0) return sha256_family(data, n, out, 0);
    if (strcmp(t, "SHA384") == 0) return sha512_family(data, n, out, 1);
    if (strcmp(t, "SHA512") == 0) return sha512_family(data, n, out, 0);
    if (strcmp(t, "SHA256SHA256") == 0) {
        uint8_t mid[32];
        sha256_family(data, n, mid, 0);
        return sha256_family(mid, sizeof mid, out, 0);
    }
    if (strcmp(t, "SHA3-224") == 0) return keccak(data, n, out, 28, 0x06);
    if (strcmp(t, "SHA3-256") == 0) return keccak(data, n, out, 32, 0x06);
    if (strcmp(t, "SHA3-384") == 0) return keccak(data, n, out, 48, 0x06);
    if (strcmp(t, "SHA3-512") == 0) return keccak(data, n, out, 64, 0x06);
    if (strcmp(t, "Keccak224") == 0) return keccak(data, n, out, 28, 0x01);
    if (strcmp(t, "Keccak256") == 0) return keccak(data, n, out, 32, 0x01);
    if (strcmp(t, "Keccak384") == 0) return keccak(data, n, out, 48, 0x01);
    if (strcmp(t, "Keccak512") == 0) return keccak(data, n, out, 64, 0x01);
    if (strcmp(t, "CRC32") == 0) return crc32(data, n, out);
    if (strcmp(t, "Adler32") == 0) return adler32(data, n, out);
    if (strcmp(t, "MD2") == 0 || strcmp(t, "MD4") == 0 || strcmp(t, "RIPEMD160") == 0 ||
        strcmp(t, "RIPEMD160SHA256") == 0)
        return -1;
    return 0;
}
