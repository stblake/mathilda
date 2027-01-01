/* mx_common.c -- byte buffers, integer coding and the checksum of the MX
 * format (mx_format.h, docs/design/mx_format.md). */

#include "mx_format.h"
#include "sciio_parquet_internal.h"   /* the page codecs, shared with Parquet */

#include <stdlib.h>
#include <string.h>

/* ---- growing buffer ------------------------------------------------------ */

static bool buf_reserve(MxBuf* b, size_t extra)
{
    size_t cap;
    uint8_t* q;
    if (b->oom) return false;
    if (extra <= b->cap - b->n) return true;
    if (extra > SIZE_MAX / 2 - b->n) { b->oom = true; return false; }
    cap = b->cap ? b->cap : 256;
    while (cap - b->n < extra) cap *= 2;
    q = (uint8_t*)realloc(b->p, cap);
    if (!q) { b->oom = true; return false; }
    b->p = q;
    b->cap = cap;
    return true;
}

void mx_buf_put(MxBuf* b, const void* p, size_t n)
{
    if (!n || !buf_reserve(b, n)) return;
    memcpy(b->p + b->n, p, n);
    b->n += n;
}

void mx_buf_byte(MxBuf* b, unsigned c)
{
    if (b->n == b->cap && !buf_reserve(b, 1)) return;
    b->p[b->n++] = (uint8_t)c;
}

void mx_buf_varint(MxBuf* b, uint64_t v)
{
    if (b->cap - b->n < 10 && !buf_reserve(b, 10)) return;
    while (v >= 0x80) { b->p[b->n++] = (uint8_t)(v | 0x80); v >>= 7; }
    b->p[b->n++] = (uint8_t)v;
}

void mx_buf_free(MxBuf* b)
{
    free(b->p);
    memset(b, 0, sizeof *b);
}

/* ---- little-endian words ------------------------------------------------- */

void mx_store_le(uint8_t* p, uint64_t v, int bytes)
{
    int i;
    for (i = 0; i < bytes; i++) p[i] = (uint8_t)(v >> (8 * i));
}

uint64_t mx_load_le(const uint8_t* p, int bytes)
{
    uint64_t v = 0;
    int i;
    for (i = 0; i < bytes; i++) v |= (uint64_t)p[i] << (8 * i);
    return v;
}

static uint64_t ld64(const uint8_t* p)
{
    return (uint64_t)p[0] | (uint64_t)p[1] << 8 | (uint64_t)p[2] << 16 | (uint64_t)p[3] << 24 |
           (uint64_t)p[4] << 32 | (uint64_t)p[5] << 40 | (uint64_t)p[6] << 48 | (uint64_t)p[7] << 56;
}

/* ---- XXH64 (public-domain algorithm), seed 0 ----------------------------- */

#define XP1 UINT64_C(11400714785074694791)
#define XP2 UINT64_C(14029467366897019727)
#define XP3 UINT64_C(1609587929392839161)
#define XP4 UINT64_C(9650029242287828579)
#define XP5 UINT64_C(2870177450012600261)

static uint64_t rotl(uint64_t x, int r) { return (x << r) | (x >> (64 - r)); }
static uint64_t xround(uint64_t acc, uint64_t in) { return rotl(acc + in * XP2, 31) * XP1; }
static uint64_t xmerge(uint64_t h, uint64_t v) { return (h ^ xround(0, v)) * XP1 + XP4; }

uint64_t mx_hash64(const void* data, size_t n)
{
    const uint8_t* p = (const uint8_t*)data;
    size_t left = n;
    uint64_t h;
    if (n >= 32) {
        uint64_t a = XP1 + XP2, b = XP2, c = 0, d = UINT64_C(0) - XP1;
        for (; left >= 32; left -= 32, p += 32) {
            a = xround(a, ld64(p));
            b = xround(b, ld64(p + 8));
            c = xround(c, ld64(p + 16));
            d = xround(d, ld64(p + 24));
        }
        h = rotl(a, 1) + rotl(b, 7) + rotl(c, 12) + rotl(d, 18);
        h = xmerge(h, a); h = xmerge(h, b); h = xmerge(h, c); h = xmerge(h, d);
    } else {
        h = XP5;
    }
    h += (uint64_t)n;
    for (; left >= 8; left -= 8, p += 8) h = rotl(h ^ xround(0, ld64(p)), 27) * XP1 + XP4;
    if (left >= 4) {
        h = rotl(h ^ (mx_load_le(p, 4) * XP1), 23) * XP2 + XP3;
        left -= 4; p += 4;
    }
    for (; left; left--, p++) h = rotl(h ^ (*p * XP5), 11) * XP1;
    h ^= h >> 33; h *= XP2;
    h ^= h >> 29; h *= XP3;
    return h ^ (h >> 32);
}

/* ---- codecs -------------------------------------------------------------- */

int mx_codec_id(int c)
{
    switch (c) {
    case MX_CODEC_NONE: return PQ_CODEC_UNCOMPRESSED;
    case MX_CODEC_ZLIB: return PQ_CODEC_GZIP;
    case MX_CODEC_ZSTD: return PQ_CODEC_ZSTD;
    default: return -1;
    }
}

const char* mx_codec_name(int c)
{
    return c == MX_CODEC_ZLIB ? "ZLIB" : c == MX_CODEC_ZSTD ? "ZSTD" : "None";
}

bool mx_is_mx_file(const char* path)
{
    char b[MX_MAGIC_LEN];
    FILE* f = fopen(path, "rb");
    bool ok;
    if (!f) return false;
    ok = fread(b, 1, sizeof b, f) == sizeof b && memcmp(b, MX_MAGIC, sizeof b) == 0;
    fclose(f);
    return ok;
}
