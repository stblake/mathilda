/* mx_format.h -- the MX binary expression format: constants and the codec API.
 *
 * The byte-level specification and the reasons are in
 * docs/design/mx_format.md. In one paragraph: a 64-byte header, then a symbol
 * table, a postfix stream of node opcodes, and the large numeric buffers. All
 * of it is little-endian and host-independent. Shared subexpressions are
 * written once and referred back to, so an expression comes back with the
 * sharing it was saved with. Reader and writer keep their own stacks, so the
 * depth of an expression is not limited by the C stack.
 */
#ifndef MATHILDA_MX_FORMAT_H
#define MATHILDA_MX_FORMAT_H

#include <stdbool.h>
#include <stddef.h>
#include <stdint.h>
#include <stdio.h>
#include <string.h>

#include "expr.h"

/* ---- constants of format version 1 (never renumber) --------------------- */

#define MX_MAGIC        "MTHX\r\n\x1a\n"
#define MX_MAGIC_LEN    8
#define MX_HEADER_LEN   64
#define MX_MAJOR        1          /* a reader refuses a larger major */
#define MX_MINOR        0
#define MX_BLOCK        ((size_t)4 << 20)  /* payload bytes per checksummed block */
#define MX_BLOCK_HEADER 16
#define MX_BLOB_MIN     ((size_t)4096)     /* buffers from this size leave the node stream */

enum { MX_KIND_EXPR = 0, MX_KIND_DEFS = 1 };
enum { MX_CODEC_NONE = 0, MX_CODEC_ZLIB = 1, MX_CODEC_ZSTD = 2 };

/* Node opcodes. Bit 7 marks a node that later MX_OP_REFs refer to; such nodes
 * are numbered 0, 1, ... in the order they are completed. */
enum {
    MX_OP_INT      = 1,   /* zigzag varint                                    */
    MX_OP_REAL     = 2,   /* 8 bytes, IEEE binary64                           */
    MX_OP_SYM      = 3,   /* varint symbol index                              */
    MX_OP_STR      = 4,   /* varint length, bytes                             */
    MX_OP_BIG      = 5,   /* sign byte, varint word count, 64-bit words       */
    MX_OP_MPFR     = 6,   /* varint precision, kind byte, [exponent, words]   */
    MX_OP_FUN      = 7,   /* varint n: pops head and n arguments              */
    MX_OP_FUNS     = 8,   /* varint symbol index (the head), varint n         */
    MX_OP_ND       = 9,   /* dtype, presentation, rank, dims, buffer          */
    MX_OP_SPARSE   = 10,  /* rank, dims, nnz, index width, kind, buffers      */
    MX_OP_LLIST    = 11,  /* kind, count, slots (boxed: pops them)            */
    MX_OP_PVEC     = 12,  /* kind, count, slots (boxed: pops them)            */
    MX_OP_COMPILED = 13,  /* pops compiled_function_parts                     */
    MX_OP_REF      = 14   /* varint number of an earlier marked node          */
};
#define MX_DEF 0x80u

/* Element kinds of MX_OP_LLIST / MX_OP_PVEC / MX_OP_SPARSE values. */
enum { MX_EL_EMPTY = 0, MX_EL_I64 = 1, MX_EL_F64 = 2, MX_EL_C128 = 3, MX_EL_BOXED = 4 };
/* MX_OP_MPFR kinds (bit 7: negative). */
enum { MX_FP_ZERO = 0, MX_FP_REGULAR = 1, MX_FP_INF = 2, MX_FP_NAN = 3 };

/* ---- status ------------------------------------------------------------- */

typedef enum {
    MX_OK = 0,
    MX_E_IO,        /* a read or write failed                        */
    MX_E_FORMAT,    /* not an MX file                                */
    MX_E_VERSION,   /* written by a newer, incompatible version      */
    MX_E_CORRUPT,   /* damaged or malformed                          */
    MX_E_CODEC,     /* compression library not in this build         */
    MX_E_TYPE,      /* a node type this build cannot represent       */
    MX_E_NOMEM,
    MX_E_STOP       /* interrupt, TimeConstrained, MemoryConstrained */
} MxStatus;

typedef struct {
    MxStatus    st;
    const char* what;   /* static text: the detail for a message, or NULL */
} MxError;

/* ---- byte buffers, sink and source -------------------------------------- */

typedef struct { uint8_t* p; size_t n, cap; bool oom; } MxBuf;
void mx_buf_put(MxBuf* b, const void* p, size_t n);
void mx_buf_byte(MxBuf* b, unsigned c);
void mx_buf_varint(MxBuf* b, uint64_t v);
void mx_buf_free(MxBuf* b);

/* Writes go to `f` when it is set, else to `mem`. */
typedef struct { FILE* f; MxBuf* mem; } MxSink;
/* Reads come from `f` when it is set, else from p[pos..size). `size` is the
 * total number of bytes available in either case. */
typedef struct { FILE* f; const uint8_t* p; uint64_t pos, size; } MxSource;

/* ---- small shared helpers (mx_common.c) --------------------------------- */

uint64_t mx_hash64(const void* data, size_t n);   /* XXH64, seed 0 */
static inline uint64_t mx_zigzag(int64_t v) {
    return ((uint64_t)v << 1) ^ (v < 0 ? ~UINT64_C(0) : 0);
}
static inline int64_t mx_unzigzag(uint64_t u) {
    uint64_t m = (u >> 1) ^ ((u & 1) ? ~UINT64_C(0) : 0);
    int64_t v;
    memcpy(&v, &m, sizeof v);
    return v;
}
void     mx_store_le(uint8_t* p, uint64_t v, int bytes);
uint64_t mx_load_le(const uint8_t* p, int bytes);
/* The sciio_parquet_codec.c codec number of an MX codec, or -1. */
int         mx_codec_id(int mx_codec);
const char* mx_codec_name(int mx_codec);

/* ---- codec -------------------------------------------------------------- */

/* Write `e` (borrowed, not evaluated). `level` < 0: the codec's default. */
bool  mx_encode(const Expr* e, int kind, int codec, int level, MxSink* out, MxError* err);
/* Read one expression (owned by the caller, not evaluated); NULL on error.
 * Nothing but the names of the file's symbols reaches the symbol table. */
Expr* mx_decode(MxSource* in, int* kind, MxError* err);

/* True when the file at `path` starts with the MX magic. */
bool mx_is_mx_file(const char* path);

/* ---- definitions (mx_defs.c) -------------------------------------------- */

/* Install the definition records of an MX_KIND_DEFS file (borrowed). `head`
 * names the builtin for messages. False when the records are malformed, in
 * which case nothing has been installed. */
bool mx_defs_install(const Expr* recs, const char* head);

/* ---- user level (mx_builtins.c) ----------------------------------------- */

/* Import / Export when the call names the MX format (by name or extension),
 * else NULL. Same contract as sciio_import / sciio_export. */
Expr* mx_import(const Expr* call);
Expr* mx_export(const Expr* call);
/* Get of an MX file: the value, $Failed after a message, never NULL. */
Expr* mx_get(const char* path, const char* shown);
/* The codec and level options of a call; false after a message. */
bool  mx_codec_opts(const Expr* call, size_t first, const char* head, int* codec, int* level);
/* Encode `e` to `path` atomically. True, or false after a message from `head`. */
bool  mx_write_file(const Expr* e, int kind, int codec, int level,
                    const char* path, const char* head);
void  mx_init(void);
void  mx_defs_init(void);

#endif /* MATHILDA_MX_FORMAT_H */
