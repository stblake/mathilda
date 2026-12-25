/* sciio_parquet_internal.h -- internals of the native Parquet reader/writer.
 *
 * Three layers, one file each:
 *   sciio_parquet_thrift.c  the Thrift compact protocol (read with bounded
 *                           skipping of unknown fields, write), and the file
 *                           metadata it carries (FileMetaData, PageHeader);
 *   sciio_parquet_codec.c   page compression: UNCOMPRESSED, SNAPPY, GZIP,
 *                           ZSTD (each optional at build time), and the
 *                           RLE / bit-packed hybrid encoding;
 *   sciio_parquet.c         column-chunk decode and encode, and the
 *                           Import / Export glue.
 *
 * Nothing here touches an Expr except sciio_parquet.c's glue, so the decode
 * and encode paths can run on worker threads.
 *
 * Every length, count and offset read from a file is checked against the
 * bytes actually available before it is used (docs/design/scientific_io.md
 * section 8).
 */
#ifndef MATHILDA_SCIIO_PARQUET_INTERNAL_H
#define MATHILDA_SCIIO_PARQUET_INTERNAL_H

#include <stdbool.h>
#include <stddef.h>
#include <stdint.h>

/* ------------------------------------------------------- format constants */

enum {  /* physical Type */
    PQ_BOOLEAN = 0, PQ_INT32 = 1, PQ_INT64 = 2, PQ_INT96 = 3,
    PQ_FLOAT = 4, PQ_DOUBLE = 5, PQ_BYTE_ARRAY = 6, PQ_FIXED_LEN_BYTE_ARRAY = 7
};
enum {  /* FieldRepetitionType */
    PQ_REQUIRED = 0, PQ_OPTIONAL = 1, PQ_REPEATED = 2
};
enum {  /* ConvertedType */
    PQ_CT_UTF8 = 0, PQ_CT_MAP = 1, PQ_CT_MAP_KEY_VALUE = 2, PQ_CT_LIST = 3,
    PQ_CT_ENUM = 4, PQ_CT_DECIMAL = 5, PQ_CT_DATE = 6, PQ_CT_TIME_MILLIS = 7,
    PQ_CT_TIME_MICROS = 8, PQ_CT_TIMESTAMP_MILLIS = 9, PQ_CT_TIMESTAMP_MICROS = 10,
    PQ_CT_UINT_8 = 11, PQ_CT_UINT_16 = 12, PQ_CT_UINT_32 = 13, PQ_CT_UINT_64 = 14,
    PQ_CT_INT_8 = 15, PQ_CT_INT_16 = 16, PQ_CT_INT_32 = 17, PQ_CT_INT_64 = 18,
    PQ_CT_JSON = 19, PQ_CT_BSON = 20, PQ_CT_INTERVAL = 21
};
enum {  /* LogicalType union member (its Thrift field id) */
    PQ_LT_NONE = 0, PQ_LT_STRING = 1, PQ_LT_MAP = 2, PQ_LT_LIST = 3, PQ_LT_ENUM = 4,
    PQ_LT_DECIMAL = 5, PQ_LT_DATE = 6, PQ_LT_TIME = 7, PQ_LT_TIMESTAMP = 8,
    PQ_LT_INTEGER = 10, PQ_LT_UNKNOWN = 11, PQ_LT_JSON = 12, PQ_LT_BSON = 13,
    PQ_LT_UUID = 14, PQ_LT_FLOAT16 = 15
};
enum {  /* Encoding */
    PQ_ENC_PLAIN = 0, PQ_ENC_PLAIN_DICTIONARY = 2, PQ_ENC_RLE = 3,
    PQ_ENC_BIT_PACKED = 4, PQ_ENC_DELTA_BINARY_PACKED = 5,
    PQ_ENC_DELTA_LENGTH_BYTE_ARRAY = 6, PQ_ENC_DELTA_BYTE_ARRAY = 7,
    PQ_ENC_RLE_DICTIONARY = 8, PQ_ENC_BYTE_STREAM_SPLIT = 9
};
enum {  /* CompressionCodec */
    PQ_CODEC_UNCOMPRESSED = 0, PQ_CODEC_SNAPPY = 1, PQ_CODEC_GZIP = 2,
    PQ_CODEC_LZO = 3, PQ_CODEC_BROTLI = 4, PQ_CODEC_LZ4 = 5, PQ_CODEC_ZSTD = 6,
    PQ_CODEC_LZ4_RAW = 7
};
enum {  /* PageType */
    PQ_PAGE_DATA = 0, PQ_PAGE_INDEX = 1, PQ_PAGE_DICTIONARY = 2, PQ_PAGE_DATA_V2 = 3
};

/* Thrift compact type ids */
enum {
    TC_STOP = 0, TC_TRUE = 1, TC_FALSE = 2, TC_BYTE = 3, TC_I16 = 4, TC_I32 = 5,
    TC_I64 = 6, TC_DOUBLE = 7, TC_BINARY = 8, TC_LIST = 9, TC_SET = 10,
    TC_MAP = 11, TC_STRUCT = 12, TC_UUID = 13
};

/* ------------------------------------------------------------ metadata */

typedef struct {
    char* name;
    int  phys;            /* -1 for a group */
    int  type_length;
    int  repetition;      /* -1 when absent (the root) */
    int  converted;       /* -1 when absent */
    int  logical;         /* PQ_LT_* */
    int  int_bits;        /* PQ_LT_INTEGER */
    bool int_signed;
    int  time_unit;       /* TIME / TIMESTAMP: 0 ms, 1 us, 2 ns */
    bool utc;
    int  num_children;    /* 0 for a leaf */
    int  scale, precision;
} PqSchemaEl;

typedef struct {
    int     phys;
    int     codec;
    int64_t num_values;
    int64_t total_uncompressed;
    int64_t total_compressed;
    int64_t data_page_offset;
    int64_t dict_page_offset;      /* -1 when absent */
    uint32_t enc_mask;             /* bit e set: encoding e listed */
    char*   path0;                 /* first path_in_schema component */
    int     npath;
    bool    has_meta;
    bool    external;              /* file_path set: data in another file */
} PqColMeta;

typedef struct {
    int64_t    num_rows;
    int        ncols;
    PqColMeta* cols;
} PqRowGroup;

typedef struct {
    int         version;
    int         nschema;
    PqSchemaEl* schema;
    int64_t     num_rows;
    int         nrg;
    PqRowGroup* rgs;
    int         nkv;
    char**      kv_key;
    char**      kv_val;            /* entries may be NULL */
    char*       created_by;
} PqMeta;

/* Parse FileMetaData from footer bytes. Returns 0, or -1 with a reason in
 * err[0..errlen). On failure the partially built metadata is freed. */
int  pq_meta_parse(const uint8_t* p, size_t n, PqMeta* m, char* err, size_t errlen);
void pq_meta_free(PqMeta* m);

typedef struct {
    int     type;                  /* PQ_PAGE_* */
    int32_t uncompressed_size;
    int32_t compressed_size;
    /* DATA_PAGE / DATA_PAGE_V2 / DICTIONARY_PAGE */
    int32_t num_values;
    int     encoding;
    int     def_encoding;          /* V1 */
    int     rep_encoding;          /* V1 */
    int32_t num_nulls;             /* V2 */
    int32_t num_rows;              /* V2 */
    int32_t def_len, rep_len;      /* V2 */
    bool    v2_compressed;         /* V2, default true */
    bool    have_sub;              /* the page-type header struct was present */
} PqPageHeader;

/* Parse a PageHeader from p[0..n). Returns the header's byte length (> 0),
 * 0 when more bytes are needed (truncated), or -1 when malformed. */
int64_t pq_page_header_parse(const uint8_t* p, size_t n, PqPageHeader* h);

/* ------------------------------------------------------------ writing */

typedef struct {
    uint8_t* b;
    size_t   n, cap;
    bool     err;              /* allocation failed */
    int16_t  last[16];         /* last field id per struct nesting level */
    int      depth;
} PqBuf;

void pq_buf_init(PqBuf* w);
void pq_buf_free(PqBuf* w);
void pq_buf_put(PqBuf* w, const void* p, size_t n);
void pq_buf_byte(PqBuf* w, uint8_t c);
void pq_buf_le32(PqBuf* w, uint32_t v);

/* Thrift compact writing. A struct opened with tw_struct (as a field) or
 * tw_struct_elem (as a list element) is closed with tw_end. */
void tw_i32(PqBuf* w, int16_t id, int32_t v);
void tw_i64(PqBuf* w, int16_t id, int64_t v);
void tw_bool(PqBuf* w, int16_t id, bool v);
void tw_byte(PqBuf* w, int16_t id, int8_t v);
void tw_bin(PqBuf* w, int16_t id, const void* s, size_t n);
void tw_str(PqBuf* w, int16_t id, const char* s);
void tw_struct(PqBuf* w, int16_t id);
void tw_struct_elem(PqBuf* w);
void tw_end(PqBuf* w);
void tw_list(PqBuf* w, int16_t id, int elem_type, int64_t size);
void tw_elem_i32(PqBuf* w, int32_t v);
void tw_elem_str(PqBuf* w, const char* s);

/* --------------------------------------------------------------- codecs */

bool pq_codec_available(int codec);
const char* pq_codec_name(int codec);
/* Decompress src[0..n) into exactly dst_len bytes. 0, or -1 (corrupt input,
 * or a decompressed length different from dst_len). */
int pq_decompress(int codec, const uint8_t* src, size_t n, uint8_t* dst, size_t dst_len);
/* Compress src[0..n) into a fresh malloc'd buffer *out of *out_len bytes.
 * level < 0 means the codec's default. 0, or -1 on failure. */
int pq_compress(int codec, int level, const uint8_t* src, size_t n, uint8_t** out, size_t* out_len);

/* RLE / bit-packed hybrid. Decode exactly n values of bit width bw (0..32)
 * from p[0..len) into out (uint8 when out8, else uint32). Returns the bytes
 * consumed, or -1 on malformed / truncated input. Values wider than 8 bits
 * are rejected when out8. */
int64_t pq_rle_decode(const uint8_t* p, size_t len, int bw, int64_t n, void* out, bool out8);
/* Encode n values (uint8 when in8, else uint32) of bit width bw (1..32). */
void pq_rle_encode(PqBuf* w, const void* in, bool in8, int64_t n, int bw);
/* Smallest bit width holding v (0 for v == 0). */
int pq_bit_width(uint32_t v);

/* DELTA_BINARY_PACKED: decode up to n values (int32 when is32, else int64)
 * into out. Returns bytes consumed or -1. *got receives the value count. */
int64_t pq_delta_decode(const uint8_t* p, size_t len, bool is32, int64_t n, void* out, int64_t* got);

/* True on a little-endian host (Parquet is little-endian on disk). */
bool pq_host_le(void);
/* Byte-swap n elements of size esz (2, 4 or 8) in place. */
void pq_bswap(void* p, int64_t n, size_t esz);

#endif
