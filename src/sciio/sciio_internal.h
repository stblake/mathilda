/* sciio_internal.h -- shared layer of the scientific array I/O module.
 *
 * Every format file (HDF5, netCDF, GRIB, Parquet, Matrix Market) is written
 * against this header and nothing else of the others. It defines:
 *
 *   - SioType, the file-side element types, and their map onto the ndarray
 *     dtypes (the in-memory side);
 *   - SioRequest, one parsed Import/Export call: path, element, element
 *     arguments, options;
 *   - SioSel, a parsed part spec (hyperslab / row subset);
 *   - the buffer helpers: wrap a filled buffer into a packed list / NDArray,
 *     borrow the buffer of an Expr for writing;
 *   - missing-value application, polling, small Expr builders.
 *
 * The governing rule (docs/design/scientific_io.md, section 1): a numeric array
 * goes between the file and an ndarray buffer in bulk, never through one boxed
 * Expr per element.
 */
#ifndef MATHILDA_SCIIO_INTERNAL_H
#define MATHILDA_SCIIO_INTERNAL_H

#include <stdbool.h>
#include <stddef.h>
#include <stdint.h>

#include "expr.h"

/* Largest rank read or written (matches SparseArray's SP_MAX_RANK and is far
 * below NDARRAY_MAX_RANK; HDF5 allows 32). */
#define SIO_MAX_RANK 32

/* ------------------------------------------------------------------ types */

/* File-side element type. */
typedef enum {
    SIO_NONE = 0,
    SIO_I8, SIO_I16, SIO_I32, SIO_I64,
    SIO_U8, SIO_U16, SIO_U32, SIO_U64,
    SIO_F16,               /* read only (HDF5 half): widened to float32 */
    SIO_F32, SIO_F64,
    SIO_C64,               /* complex of two float32 */
    SIO_C128,              /* complex of two float64 */
    SIO_BOOL,
    SIO_STRING
} SioType;

/* "Integer16", "Real64", "ComplexReal32", "String", ... (never NULL). */
const char* sio_type_name(SioType t);
/* Parse a type name (also accepts "Byte" = UnsignedInteger8, "Real" =
 * Real64, "Integer" = Integer64, "Complex" = ComplexReal64). SIO_NONE on an
 * unknown name. */
SioType sio_type_from_name(const char* s);
/* Bytes per element on the native side (0 for SIO_STRING / SIO_NONE). */
size_t sio_type_size(SioType t);
bool sio_type_is_int(SioType t);      /* I8..U64 */
bool sio_type_is_real(SioType t);     /* F16, F32, F64 */
bool sio_type_is_complex(SioType t);  /* C64, C128 */

/* The in-memory dtype a file type is read into (docs section 4.1):
 * every integer type (U64 included -- see sio_u64_fits) -> NDT_INT64,
 * F16/F32 -> NDT_FLOAT32, F64 -> NDT_FLOAT64, C64 -> NDT_COMPLEX32,
 * C128 -> NDT_COMPLEX64, BOOL -> NDT_BOOL. Not meaningful for strings. */
NDType sio_mem_dtype(SioType t);
/* The file type an in-memory dtype is written as by default. */
SioType sio_type_of_dtype(NDType dt);

/* --------------------------------------------------------------- formats */

typedef enum {
    SIO_FMT_NONE = 0,
    SIO_FMT_HDF5,
    SIO_FMT_NETCDF,
    SIO_FMT_GRIB,
    SIO_FMT_PARQUET,
    SIO_FMT_MTX,
    /* tables: read here; written, if at all, by the text exporter (files.c) */
    SIO_FMT_CSV,
    SIO_FMT_TSV,
    SIO_FMT_XLSX
} SioFormat;

const char* sio_format_name(SioFormat f);   /* "HDF5", "NetCDF", ... */

/* ------------------------------------------------------------- part specs */

/* One axis of a part spec (section 3.6). */
typedef enum {
    SIO_SEL_ALL = 0,     /* All (or absent)                                  */
    SIO_SEL_INDEX,       /* one index; the axis is dropped from the result   */
    SIO_SEL_RANGE,       /* start ;; stop ;; step, step >= 1                  */
    SIO_SEL_LIST         /* explicit list of indices                         */
} SioSelKind;

typedef struct {
    SioSelKind kind;
    /* Unresolved (as written, 1-based, negatives from the end), until
     * sio_sel_resolve turns them into 0-based start/count/stride: */
    int64_t a, b, step;      /* INDEX: a. RANGE: a ;; b ;; step (b may be -1 = end) */
    int64_t* list;           /* LIST: n entries, owned */
    int64_t n;
    /* Resolved against an axis length: */
    int64_t start, count, stride;   /* 0-based; LIST: bounding range [start, start+count) */
} SioSel;

typedef struct {
    int nsel;                       /* axes given (the rest are All) */
    SioSel sel[SIO_MAX_RANK];
} SioSlab;

/* Parse part specs args[0..n) into `slab`. False (no message) when an
 * argument is not a part spec. */
bool sio_slab_parse(Expr* const* args, size_t n, SioSlab* slab);
/* Resolve against dims[0..rank). False after Import::hslab when an index is
 * out of range or there are more specs than axes. On success, out_dims /
 * out_rank describe the result (INDEX axes dropped). */
bool sio_slab_resolve(SioSlab* slab, int rank, const int64_t* dims,
                      int64_t* out_dims, int* out_rank);
/* True when every axis is ALL/INDEX/RANGE (one strided hyperslab suffices). */
bool sio_slab_is_regular(const SioSlab* slab, int rank);
/* For a slab with LIST axes: having read the bounding strided box `box`
 * (dims box_dims[0..rank), elements of `esz` bytes), gather the listed
 * indices into `out` (which has the resolved shape). */
void sio_slab_gather(const SioSlab* slab, int rank, const int64_t* box_dims,
                     const void* box, void* out, size_t esz);
void sio_slab_free(SioSlab* slab);

/* ----------------------------------------------------------------- request */

/* How a numeric array is returned (option "ArrayType"). */
typedef enum { SIO_AT_PACKED = 0, SIO_AT_NDARRAY, SIO_AT_LIST } SioArrayType;

/* Option "MissingValues". */
typedef enum { SIO_MV_AUTO = 0, SIO_MV_NONE, SIO_MV_VALUE } SioMissingMode;

/* One option, string- or symbol-named, as written (borrowed). */
typedef struct {
    const char* name;
    const Expr* value;
} SioOpt;

#define SIO_MAX_OPTS 32

typedef struct {
    SioFormat fmt;
    const char* path;          /* borrowed from the call */
    bool is_export;

    /* Import: the element. elem == NULL means the default element. elem_args
     * are the remaining members of an element list {"Datasets", name, s1, ...}
     * (borrowed). For Export, elem is the element named by a third argument
     * ("Datasets", "Rules", ...), or NULL. */
    const char* elem;
    Expr* const* elem_args;
    size_t nelem_args;

    /* Export: the data (borrowed). */
    const Expr* data;
    /* Export: the file to create -- a temporary beside `path`, renamed over
     * it once complete (sciio_export), or `path` itself for "OverwriteTarget"
     * -> "Append". Messages and the result name `path`. */
    const char* write_path;

    /* Options (borrowed). */
    SioOpt opts[SIO_MAX_OPTS];
    int nopts;

    /* Decoded common options. */
    SioArrayType array_type;
    SioMissingMode mv_mode;
    const Expr* mv_value;      /* SIO_MV_VALUE: borrowed */
} SioRequest;

/* The option named `name` (string or symbol), or NULL. Borrowed. */
const Expr* sio_opt(const SioRequest* rq, const char* name);
/* Option helpers: return true and set *out when the option is present and of
 * the right kind. */
bool sio_opt_int(const SioRequest* rq, const char* name, int64_t* out);
bool sio_opt_string(const SioRequest* rq, const char* name, const char** out);
bool sio_opt_bool(const SioRequest* rq, const char* name, bool* out);

/* ------------------------------------------------------- buffer -> Expr */

/* Allocate an uninitialised buffer of `count` elements of `dt`, after
 * checking count * size against overflow, physical memory and any
 * MemoryConstrained frame. NULL (after General::nomem through
 * mth_message) when it cannot be met; *nomem is set so the caller can return
 * mth_nomem_exception(). */
void* sio_buf_alloc(int64_t count, size_t esz, bool* nomem);

/* sio_buf_alloc without the pre-fault, for a buffer sized by a count the
 * file can still contradict while it is decoded (a Parquet footer's row
 * count): the pages are touched only as decoded values land in them, so a
 * lying count costs address space and not memory. */
void* sio_buf_alloc_lazy(int64_t count, size_t esz, bool* nomem);

/* Buffers of at least this many bytes are pre-faulted in parallel by
 * sio_buf_alloc (see sio_prefault). */
#define SIO_PREFAULT_BYTES ((size_t)8 << 20)
/* Fault in every page of a fresh buffer, spread over the thread pool. */
void sio_prefault(void* p, size_t bytes);

/* Element count of dims[0..rank), or -1 on overflow / negative dim. */
int64_t sio_count(int rank, const int64_t* dims);

/* Wrap a FILLED buffer (malloc'd, ownership taken) of `dt` and shape
 * dims[0..rank) as the request's array type: a packed list (any size, any
 * dtype), a visible NDArray, or a materialised List. rank 0 gives the scalar
 * (buffer freed). A shape with a zero dimension gives the nested empty List
 * (buf may be NULL then). With packing disabled (MATHILDA_NO_PACK) a "Packed"
 * request materialises. Never NULL except on allocation failure. */
Expr* sio_wrap(void* buf, NDType dt, int rank, const int64_t* dims, SioArrayType at);

/* An unsigned-64 buffer: wrap as int64 when every value < 2^63, else build an
 * ordinary List of exact Integers (BigInts as needed). Takes ownership. */
Expr* sio_wrap_u64(uint64_t* buf, int rank, const int64_t* dims, SioArrayType at);

/* Widen n elements of file type `src_t` at `src` into the in-memory buffer
 * `dst` of dtype sio_mem_dtype(src_t), starting at element offset `dst_off`.
 * Integers -> int64, F16 -> float32, BOOL bytes normalised to 0/1, same-size
 * types memcpy. */
void sio_widen(SioType src_t, const void* src, void* dst, int64_t dst_off, int64_t n);

/* A List of Strings from n NUL-terminated strings (borrowed), shaped
 * dims[0..rank) (rank 0: the single String). */
Expr* sio_strings(char* const* s, int rank, const int64_t* dims);

/* Apply the request's missing-value policy (docs section 5) to a wrapped
 * numeric array. `mask[k]` nonzero marks element k missing (row-major over the
 * array's elements); `nmissing` is how many. Consumes `arr`, returns the result.
 * For SIO_MV_NONE the array is returned unchanged. For SIO_MV_AUTO the
 * array becomes an ordinary List with Missing[] at missing elements. For
 * SIO_MV_VALUE a machine number of the array's own kind is written into the
 * buffer (still packed); any other value makes an ordinary List with the value
 * at missing elements. */
Expr* sio_apply_missing(Expr* arr, const uint8_t* mask, int64_t nmissing, const SioRequest* rq);

/* ------------------------------------------------------- Expr -> buffer */

/* A borrowed view of data to be written. For a packed list / NDArray `data`
 * points INTO the node (no copy); for a plain List the list is packed first
 * and `owner` holds the packed node (free with sio_view_free). Strings:
 * `strs` holds borrowed pointers (array owned by the view). */
typedef struct {
    SioType type;              /* SIO_I64, SIO_F64, SIO_F32, SIO_C128, SIO_C64, SIO_BOOL, SIO_STRING,
                                * or SIO_U64 (Integers up to 2^64 - 1, some >= 2^63: the
                                * buffer is uint64 bits under dtype NDT_INT64) */
    NDType dtype;              /* in-memory dtype of `data` (numeric) */
    int rank;
    int64_t dims[SIO_MAX_RANK];
    int64_t count;
    const void* data;          /* numeric: count elements of dtype */
    const char** strs;         /* strings: count entries (owned array, borrowed strings) */
    uint8_t* missing;          /* count flags (owned) when the data held Missing[...]; else NULL */
    int64_t nmissing;
    Expr* owner;               /* packed node created for a plain List, or NULL */
} SioView;

/* Build a view of `e` for writing. `what` names the dataset for messages.
 * False after Export::ragged / Export::nonnum (or General::nomem). An empty
 * List gives rank 1, dims {0}, count 0, type SIO_F64. With allow_missing,
 * Missing[...] (and, in real data, Indeterminate) elements are accepted and
 * flagged in `missing` (numeric data then is a fresh float64 or int64 buffer
 * with 0 / NaN placeholders, owned by `owner`). */
bool sio_view_of(const Expr* e, const char* what, bool allow_missing, SioView* v);
void sio_view_free(SioView* v);

/* True when every value of an int64 view fits integer file type `t`;
 * otherwise Export::range (or Export::dtype for non-integer data) and false. */
bool sio_int_range_ok(const SioView* v, SioType t, const char* what);

/* Convert a view's numeric data to file type `t` into a fresh buffer of
 * count elements (native layout, malloc'd; caller frees). Checks ranges for
 * narrowing integer targets (Export::range) and refuses real -> integer
 * (Export::dtype); `what` names the dataset. Returns NULL on refusal. When the
 * view's data already has type t, returns NULL with *same set (write the view's
 * buffer directly). */
void* sio_convert_for_write(const SioView* v, SioType t, const char* what, bool* same);

/* --------------------------------------------------------- misc helpers */

/* $Failed. */
Expr* sio_failed(void);
/* Expr builders (take ownership of their arguments). */
Expr* sio_list(Expr** items, size_t n);                 /* copies the array, owns items */
Expr* sio_assoc(Expr** keys, Expr** vals, size_t n);    /* <|k -> v ...|> */
Expr* sio_rule(Expr* k, Expr* v);
Expr* sio_str(const char* s);
Expr* sio_int(int64_t v);
Expr* sio_dims_expr(int rank, const int64_t* dims);
Expr* sio_missing(void);                                 /* Missing[] */

/* Interrupt / TimeConstrained / MemoryConstrained poll for long loops: true
 * when the read must stop now (the trip is recorded; the evaluator raises the
 * abort at its next poll). */
bool sio_should_stop(void);

/* Bracket library calls so the TimeConstrained backstop jump never fires
 * inside a library (HDF5/netCDF/ecCodes state would not survive it). */
void sio_lib_enter(void);
void sio_lib_leave(void);

/* True when `path` exists and is readable; otherwise emits Import::nffil and
 * returns false. */
bool sio_check_readable(const char* path);

/* Normalise a dataset name to a full path: "x" -> "/x" (malloc'd). */
char* sio_full_path(const char* name);

/* File size in bytes, or -1. */
int64_t sio_file_size(const char* path);

/* Read the whole file into a malloc'd buffer (with one trailing NUL byte not
 * counted in *len). NULL on failure (Import::nffil when missing). Checks the
 * size with sio_buf_alloc. */
char* sio_read_file(const char* path, int64_t* len, bool* nomem);


/* --------------------------------------- export specs (HDF5 and netCDF) */

/* The rules of an Association or of a List whose every element is a Rule /
 * RuleDelayed. *rules points at the Rule nodes (borrowed). False for
 * anything else, a lone Rule included (callers treat that as one rule). */
bool sio_rules(const Expr* e, Expr* const** rules, size_t* n);
/* A Rule's key as a string (a String, or a Symbol's name), or NULL. */
const char* sio_key_string(const Expr* rule);

typedef struct {
    char* path;            /* full path "/grp/x" (malloc'd) */
    const Expr* data;      /* borrowed */
    SioType type;          /* requested file type; SIO_NONE = from the data */
    const Expr* encoding;  /* "DataEncoding" value for this dataset, or NULL */
    const Expr* chunks;    /* "ChunkDimensions" value, or NULL */
    const Expr* dimnames;  /* "DimensionNames" value (netCDF), or NULL */
} SioDsetSpec;

typedef struct {
    char* path;            /* object path the attributes belong to ("/" = root) */
    const Expr* attrs;     /* borrowed: Association / list of key -> value */
} SioAttrSpec;

typedef struct {
    SioDsetSpec* dsets;
    size_t ndsets;
    SioAttrSpec* attrs;
    size_t nattrs;
    int compression;       /* CompressionLevel, 0 = none */
    bool append;           /* OverwriteTarget -> "Append" */
} SioExportSpec;

/* "ChunkDimensions" for a dataset of rank `rank`: absent, Automatic, or a list
 * of `rank` positive integers (larger ones are clamped to the dimension).
 * False after Export::optx -- a wrong value is refused, not replaced by the
 * automatic chunk. */
bool sio_chunks_ok(const Expr* chunks, int rank, const char* what);

/* Parse an Export request into datasets and attributes (section 3.1): a bare
 * array (-> "/Dataset1"), named datasets (rules / Association, element
 * "Datasets" or none), or the "Rules" form with "Datasets", "Attributes",
 * "DataFormat", "DataEncoding", "ChunkDimensions", "DimensionNames"; plus the
 * options of the same names. False after a message. */
bool sio_export_spec_parse(const SioRequest* rq, SioExportSpec* sp);
void sio_export_spec_free(SioExportSpec* sp);

/* Process-wide setup hooks of the library-backed formats (sciio_init). */
void sio_hdf5_global_init(void);

/* ------------------------------------------------- per-format entry points */

/* Each returns the result Expr (never NULL: $Failed after a message on
 * failure). They are compiled whether or not the library is present; without
 * it they emit Import::nolib / Export::nolib and return $Failed. */
Expr* sio_hdf5_import(const SioRequest* rq);
Expr* sio_hdf5_export(const SioRequest* rq);
Expr* sio_netcdf_import(const SioRequest* rq);
Expr* sio_netcdf_export(const SioRequest* rq);
Expr* sio_grib_import(const SioRequest* rq);
Expr* sio_grib_export(const SioRequest* rq);
Expr* sio_parquet_import(const SioRequest* rq);
Expr* sio_parquet_export(const SioRequest* rq);
Expr* sio_mtx_import(const SioRequest* rq);
Expr* sio_mtx_export(const SioRequest* rq);
Expr* sio_csv_import(const SioRequest* rq);           /* CSV and TSV */
Expr* sio_xlsx_import(const SioRequest* rq);

/* Elements of each format, for "Elements" and for Import::noelem. NULL-terminated. */
extern const char* const sio_hdf5_elements[];
extern const char* const sio_netcdf_elements[];
extern const char* const sio_grib_elements[];
extern const char* const sio_parquet_elements[];
extern const char* const sio_mtx_elements[];
extern const char* const sio_csv_elements[];
extern const char* const sio_xlsx_elements[];

/* Emit Import::noelem for `elem` in format `fmt`; returns $Failed. */
Expr* sio_noelem(const char* elem, SioFormat fmt);
/* Emit Import::nolib / Export::nolib; returns $Failed. */
Expr* sio_nolib(const SioRequest* rq, const char* libname);

#endif /* MATHILDA_SCIIO_INTERNAL_H */
