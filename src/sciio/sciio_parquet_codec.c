/* sciio_parquet_codec.c -- page compression and the integer encodings.
 *
 * CODECS. UNCOMPRESSED always; SNAPPY, ZSTD and GZIP through the C APIs of
 * snappy, zstd and zlib when the build found them (USE_SNAPPY, USE_ZSTD,
 * USE_ZLIB). LZO, BROTLI and the two LZ4 flavours are not supported: a page
 * using one is declined by the reader with Import::pqcodec, never misread.
 * Decompression always checks that the output is exactly the length the page
 * header promised, so a corrupt page cannot leave part of a buffer unwritten
 * or run past it.
 *
 * RLE / BIT-PACKED HYBRID. Definition levels, dictionary indices and RLE
 * booleans. The decoder writes exactly the requested number of values and
 * checks every run against the bytes remaining; the encoder emits RLE runs for
 * repeats of 8 or more and bit-packed groups of 8 otherwise.
 *
 * DELTA_BINARY_PACKED. Blocks of miniblocks of bit-packed deltas; decoded with
 * the same bounds discipline (wrapping two's-complement arithmetic, as the
 * format specifies).
 */
#include "sciio/sciio_parquet_internal.h"

#include <stdlib.h>
#include <string.h>

#ifdef USE_SNAPPY
#include <snappy-c.h>
#endif
#ifdef USE_ZSTD
#include <zstd.h>
#endif
#ifdef USE_ZLIB
#include <zlib.h>
#endif

/* ------------------------------------------------------------- endian */

bool pq_host_le(void)
{
    const uint16_t one = 1;
    return *(const uint8_t*)&one == 1;
}

void pq_bswap(void* p, int64_t n, size_t esz)
{
    uint8_t* b = (uint8_t*)p;
    for (int64_t k = 0; k < n; k++, b += esz)
        for (size_t i = 0; i < esz / 2; i++) {
            uint8_t c = b[i];
            b[i] = b[esz - 1 - i];
            b[esz - 1 - i] = c;
        }
}

/* --------------------------------------------------------------- codecs */

bool pq_codec_available(int codec)
{
    switch (codec) {
    case PQ_CODEC_UNCOMPRESSED: return true;
#ifdef USE_SNAPPY
    case PQ_CODEC_SNAPPY: return true;
#endif
#ifdef USE_ZSTD
    case PQ_CODEC_ZSTD: return true;
#endif
#ifdef USE_ZLIB
    case PQ_CODEC_GZIP: return true;
#endif
    default: return false;
    }
}

const char* pq_codec_name(int codec)
{
    switch (codec) {
    case PQ_CODEC_UNCOMPRESSED: return "None";
    case PQ_CODEC_SNAPPY: return "Snappy";
    case PQ_CODEC_GZIP: return "GZIP";
    case PQ_CODEC_LZO: return "LZO";
    case PQ_CODEC_BROTLI: return "Brotli";
    case PQ_CODEC_LZ4: return "LZ4";
    case PQ_CODEC_ZSTD: return "ZSTD";
    case PQ_CODEC_LZ4_RAW: return "LZ4_RAW";
    default: return "unknown";
    }
}

int pq_decompress(int codec, const uint8_t* src, size_t n, uint8_t* dst, size_t dst_len)
{
    switch (codec) {
    case PQ_CODEC_UNCOMPRESSED:
        if (n != dst_len) return -1;
        if (n) memcpy(dst, src, n);
        return 0;
#ifdef USE_SNAPPY
    case PQ_CODEC_SNAPPY: {
        size_t ulen = 0;
        if (snappy_uncompressed_length((const char*)src, n, &ulen) != SNAPPY_OK) return -1;
        if (ulen != dst_len) return -1;
        if (dst_len == 0) return 0;
        size_t out = dst_len;
        if (snappy_uncompress((const char*)src, n, (char*)dst, &out) != SNAPPY_OK) return -1;
        return out == dst_len ? 0 : -1;
    }
#endif
#ifdef USE_ZSTD
    case PQ_CODEC_ZSTD: {
        /* A frame may omit its content size; the capacity bounds the output
         * either way, and the result must fill it exactly. Several frames
         * concatenated are legal and decoded in one call. */
        size_t r = ZSTD_decompress(dst, dst_len, src, n);
        if (ZSTD_isError(r) || r != dst_len) return -1;
        return 0;
    }
#endif
#ifdef USE_ZLIB
    case PQ_CODEC_GZIP: {
        z_stream zs;
        memset(&zs, 0, sizeof zs);
        if (inflateInit2(&zs, 15 + 32) != Z_OK) return -1;   /* gzip or zlib header */
        size_t done = 0;
        const uint8_t* in = src;
        size_t left = n;
        int rc = Z_OK;
        /* zlib counts in uInt; feed in slices so a page above 4 GB (impossible
         * in practice: page sizes are int32) stays correct. */
        while (rc != Z_STREAM_END) {
            uInt ain = left > 0x40000000u ? 0x40000000u : (uInt)left;
            size_t room = dst_len - done;
            uInt aout = room > 0x40000000u ? 0x40000000u : (uInt)room;
            zs.next_in = (Bytef*)(uintptr_t)in;
            zs.avail_in = ain;
            zs.next_out = dst + done;
            zs.avail_out = aout;
            rc = inflate(&zs, Z_NO_FLUSH);
            size_t used_in = ain - zs.avail_in, made = aout - zs.avail_out;
            in += used_in; left -= used_in; done += made;
            if (rc == Z_STREAM_END) {
                /* Concatenated gzip members: continue with the next one. */
                if (left > 0 && done < dst_len) {
                    if (inflateReset(&zs) != Z_OK) break;
                    rc = Z_OK;
                    continue;
                }
                break;
            }
            if (rc != Z_OK && rc != Z_BUF_ERROR) break;
            if (used_in == 0 && made == 0) break;              /* no progress: truncated */
        }
        inflateEnd(&zs);
        return (rc == Z_STREAM_END && done == dst_len) ? 0 : -1;
    }
#endif
    default:
        (void)src; (void)n; (void)dst; (void)dst_len;
        return -1;
    }
}

int pq_compress(int codec, int level, const uint8_t* src, size_t n, uint8_t** out, size_t* out_len)
{
    *out = NULL;
    *out_len = 0;
    switch (codec) {
#ifdef USE_SNAPPY
    case PQ_CODEC_SNAPPY: {
        size_t cap = snappy_max_compressed_length(n);
        uint8_t* b = (uint8_t*)malloc(cap ? cap : 1);
        if (!b) return -1;
        size_t len = cap;
        if (snappy_compress((const char*)src, n, (char*)b, &len) != SNAPPY_OK) { free(b); return -1; }
        *out = b; *out_len = len;
        return 0;
    }
#endif
#ifdef USE_ZSTD
    case PQ_CODEC_ZSTD: {
        size_t cap = ZSTD_compressBound(n);
        uint8_t* b = (uint8_t*)malloc(cap ? cap : 1);
        if (!b) return -1;
        size_t r = ZSTD_compress(b, cap, src, n, level < 0 ? 1 : level);
        if (ZSTD_isError(r)) { free(b); return -1; }
        *out = b; *out_len = r;
        return 0;
    }
#endif
#ifdef USE_ZLIB
    case PQ_CODEC_GZIP: {
        z_stream zs;
        memset(&zs, 0, sizeof zs);
        if (deflateInit2(&zs, level < 0 ? 6 : (level > 9 ? 9 : level), Z_DEFLATED, 15 + 16, 8,
                         Z_DEFAULT_STRATEGY) != Z_OK)
            return -1;
        if (n > 0x7fffffffu) { deflateEnd(&zs); return -1; }
        uLong cap = deflateBound(&zs, (uLong)n) + 32;
        uint8_t* b = (uint8_t*)malloc(cap);
        if (!b) { deflateEnd(&zs); return -1; }
        zs.next_in = (Bytef*)(uintptr_t)src;
        zs.avail_in = (uInt)n;
        zs.next_out = b;
        zs.avail_out = (uInt)cap;
        int rc = deflate(&zs, Z_FINISH);
        size_t len = (size_t)(cap - zs.avail_out);
        deflateEnd(&zs);
        if (rc != Z_STREAM_END) { free(b); return -1; }
        *out = b; *out_len = len;
        return 0;
    }
#endif
    default:
        (void)level; (void)src; (void)n;
        return -1;
    }
}

/* -------------------------------------------------------- RLE / bit-packed */

int pq_bit_width(uint32_t v)
{
    int w = 0;
    while (v) { w++; v >>= 1; }
    return w;
}

static uint64_t uvarint(const uint8_t** p, const uint8_t* end, bool* bad)
{
    uint64_t v = 0;
    int shift = 0;
    while (*p < end && shift <= 63) {
        uint8_t c = *(*p)++;
        v |= (uint64_t)(c & 0x7f) << shift;
        if (!(c & 0x80)) return v;
        shift += 7;
    }
    *bad = true;
    return 0;
}

/* Unpack `cnt` values of width bw from a little-endian bit stream starting at
 * bit 0 of p (which holds at least ceil(cnt * bw / 8) bytes). */
static void unpack_bits(const uint8_t* p, int bw, int64_t cnt, void* out, int64_t off, bool out8)
{
    uint64_t acc = 0;
    int nbits = 0;
    uint32_t mask = bw == 32 ? 0xffffffffu : ((1u << bw) - 1u);
    if (out8 && bw == 1) {
        uint8_t* o = (uint8_t*)out + off;
        int64_t k = 0;
        for (; k + 8 <= cnt; k += 8) {
            uint8_t c = *p++;
            o[k] = c & 1; o[k + 1] = (c >> 1) & 1; o[k + 2] = (c >> 2) & 1; o[k + 3] = (c >> 3) & 1;
            o[k + 4] = (c >> 4) & 1; o[k + 5] = (c >> 5) & 1; o[k + 6] = (c >> 6) & 1; o[k + 7] = (c >> 7) & 1;
        }
        if (k < cnt) {
            uint8_t c = *p;
            for (int i = 0; k < cnt; k++, i++) o[k] = (c >> i) & 1;
        }
        return;
    }
    for (int64_t k = 0; k < cnt; k++) {
        while (nbits < bw) { acc |= (uint64_t)(*p++) << nbits; nbits += 8; }
        uint32_t v = (uint32_t)(acc & mask);
        acc >>= bw;
        nbits -= bw;
        if (out8) ((uint8_t*)out)[off + k] = (uint8_t)v;
        else ((uint32_t*)out)[off + k] = v;
    }
}

int64_t pq_rle_decode(const uint8_t* p, size_t len, int bw, int64_t n, void* out, bool out8)
{
    const uint8_t* s = p;
    const uint8_t* end = p + len;
    int64_t got = 0;
    if (bw < 0 || bw > 32 || (out8 && bw > 8)) return -1;
    if (bw == 0) {
        /* Every value is 0; the stream still has run headers, but nothing is
         * read from it (some writers emit none at all). */
        if (out8) memset(out, 0, (size_t)n);
        else memset(out, 0, (size_t)n * sizeof(uint32_t));
        return 0;
    }
    int vbytes = (bw + 7) / 8;
    while (got < n) {
        bool bad = false;
        uint64_t h = uvarint(&p, end, &bad);
        if (bad) return -1;
        if (h & 1) {
            uint64_t groups = h >> 1;
            if (groups == 0 || groups > (uint64_t)(end - p) / (uint64_t)bw + 1) return -1;
            uint64_t bytes = groups * (uint64_t)bw;
            if (bytes > (uint64_t)(end - p)) {
                /* The last bit-packed run of a page may be cut short as long as
                 * every value actually needed is present. */
                uint64_t need = (uint64_t)(n - got) * (uint64_t)bw;
                need = (need + 7) / 8;
                if (need > (uint64_t)(end - p)) return -1;
                bytes = (uint64_t)(end - p);
            }
            int64_t cnt = (int64_t)(groups * 8);
            if (cnt > n - got) cnt = n - got;
            if ((uint64_t)((cnt * bw + 7) / 8) > bytes) return -1;
            unpack_bits(p, bw, cnt, out, got, out8);
            p += bytes;
            got += cnt;
        } else {
            uint64_t run = h >> 1;
            if ((int64_t)vbytes > end - p) return -1;
            uint32_t v = 0;
            for (int i = 0; i < vbytes; i++) v |= (uint32_t)p[i] << (8 * i);
            p += vbytes;
            if (bw < 32 && (v >> bw)) return -1;
            if (run == 0) continue;
            int64_t cnt = run > (uint64_t)(n - got) ? n - got : (int64_t)run;
            if (out8) memset((uint8_t*)out + got, (int)v, (size_t)cnt);
            else {
                uint32_t* o = (uint32_t*)out + got;
                for (int64_t k = 0; k < cnt; k++) o[k] = v;
            }
            got += cnt;
        }
    }
    return (int64_t)(p - s);
}

static uint32_t rle_val(const void* in, bool in8, int64_t k)
{
    return in8 ? ((const uint8_t*)in)[k] : ((const uint32_t*)in)[k];
}

static int64_t run_len(const void* in, bool in8, int64_t i, int64_t n, int64_t cap)
{
    uint32_t v = rle_val(in, in8, i);
    int64_t j = i + 1;
    while (j < n && j - i < cap && rle_val(in, in8, j) == v) j++;
    return j - i;
}

void pq_rle_encode(PqBuf* w, const void* in, bool in8, int64_t n, int bw)
{
    int vbytes = (bw + 7) / 8;
    int64_t i = 0;
    while (i < n) {
        int64_t r = run_len(in, in8, i, n, INT64_MAX);
        if (r >= 8) {
            uint64_t h = (uint64_t)r << 1;
            uint8_t b[10]; int k = 0;
            while (h >= 0x80) { b[k++] = (uint8_t)(h | 0x80); h >>= 7; }
            b[k++] = (uint8_t)h;
            pq_buf_put(w, b, (size_t)k);
            uint32_t v = rle_val(in, in8, i);
            for (int q = 0; q < vbytes; q++) pq_buf_byte(w, (uint8_t)(v >> (8 * q)));
            i += r;
            continue;
        }
        /* Bit-packed groups until a group would start a run of 8. */
        int64_t start = i, groups = 0;
        do {
            i += 8;
            groups++;
        } while (i < n && run_len(in, in8, i, n, 8) < 8);
        uint64_t h = ((uint64_t)groups << 1) | 1;
        uint8_t b[10]; int k = 0;
        while (h >= 0x80) { b[k++] = (uint8_t)(h | 0x80); h >>= 7; }
        b[k++] = (uint8_t)h;
        pq_buf_put(w, b, (size_t)k);
        uint64_t acc = 0;
        int nbits = 0;
        for (int64_t q = start; q < start + groups * 8; q++) {
            uint32_t v = q < n ? rle_val(in, in8, q) : 0;
            acc |= (uint64_t)v << nbits;
            nbits += bw;
            while (nbits >= 8) { pq_buf_byte(w, (uint8_t)acc); acc >>= 8; nbits -= 8; }
        }
        if (nbits > 0) pq_buf_byte(w, (uint8_t)acc);
        if (i > n) i = n;
    }
}

/* -------------------------------------------------- DELTA_BINARY_PACKED */

int64_t pq_delta_decode(const uint8_t* p, size_t len, bool is32, int64_t n, void* out, int64_t* got_out)
{
    const uint8_t* s = p;
    const uint8_t* end = p + len;
    bool bad = false;
    uint64_t block = uvarint(&p, end, &bad);
    uint64_t nmini = uvarint(&p, end, &bad);
    uint64_t total = uvarint(&p, end, &bad);
    uint64_t zz = uvarint(&p, end, &bad);
    if (bad || block == 0 || block % 128 != 0 || block > (1u << 20) || nmini == 0 ||
        block % nmini != 0 || (block / nmini) % 32 != 0)
        return -1;
    if (total > (uint64_t)n) return -1;
    uint64_t per_mini = block / nmini;
    uint64_t first = (zz >> 1) ^ (uint64_t)(-(int64_t)(zz & 1));
    uint64_t cur = first;
    int64_t got = 0;
    if (total == 0) { *got_out = 0; return (int64_t)(p - s); }
    if (is32) ((int32_t*)out)[0] = (int32_t)(uint32_t)cur; else ((int64_t*)out)[0] = (int64_t)cur;
    got = 1;
    uint8_t* widths = (uint8_t*)malloc((size_t)nmini);
    if (!widths) return -1;
    while ((uint64_t)got < total) {
        uint64_t zmin = uvarint(&p, end, &bad);
        if (bad) { free(widths); return -1; }
        uint64_t min_delta = (zmin >> 1) ^ (uint64_t)(-(int64_t)(zmin & 1));
        if ((uint64_t)(end - p) < nmini) { free(widths); return -1; }
        memcpy(widths, p, (size_t)nmini);
        p += nmini;
        for (uint64_t m = 0; m < nmini && (uint64_t)got < total; m++) {
            int bw = widths[m];
            if (bw > 64) { free(widths); return -1; }
            uint64_t bytes = per_mini * (uint64_t)bw / 8;
            if (bytes > (uint64_t)(end - p)) {
                /* The final miniblock may be shorter than its nominal size
                 * when its values run out. */
                uint64_t need = ((total - (uint64_t)got) * (uint64_t)bw + 7) / 8;
                if (need > (uint64_t)(end - p)) { free(widths); return -1; }
                bytes = (uint64_t)(end - p);
            }
            const uint8_t* q = p;
            uint64_t acc = 0;      /* bit reader over q */
            int nbits = 0;
            uint64_t take = per_mini;
            if (take > total - (uint64_t)got) take = total - (uint64_t)got;
            for (uint64_t k = 0; k < take; k++) {
                uint64_t d = 0;
                int have = 0;
                while (have < bw) {
                    if (nbits == 0) { acc = *q++; nbits = 8; }
                    int t = bw - have < nbits ? bw - have : nbits;
                    d |= (acc & ((1ull << t) - 1)) << have;
                    acc >>= t;
                    nbits -= t;
                    have += t;
                }
                cur += min_delta + d;
                if (is32) ((int32_t*)out)[got] = (int32_t)(uint32_t)cur;
                else ((int64_t*)out)[got] = (int64_t)cur;
                got++;
            }
            p += bytes;
        }
    }
    free(widths);
    *got_out = got;
    return (int64_t)(p - s);
}
