/* sciio_common.c -- the shared layer of the scientific array I/O module:
 * format dispatch for Import/Export, request and option parsing, the dtype
 * map, wrapping filled buffers as packed arrays, borrowing buffers for
 * writing, part specs, missing values and polling.
 *
 * See docs/design/scientific_io.md; the per-format code is in the other
 * sciio_*.c files, each written against sciio_internal.h only.
 */
#if !defined(_WIN32) && !defined(_POSIX_C_SOURCE)
#define _POSIX_C_SOURCE 200809L          /* stat, chmod, access, realpath */
#endif
#if !defined(_WIN32) && !defined(_XOPEN_SOURCE)
#define _XOPEN_SOURCE 700                /* realpath on glibc */
#endif

#include "sciio.h"
#include "sciio_internal.h"
#include "sciio_numfmt.h"

#include <math.h>
#include <gmp.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <sys/types.h>
#include <sys/stat.h>
#ifdef _WIN32
#include <io.h>                          /* _access */
#else
#include <unistd.h>                      /* access */
#endif

#include "expr.h"
#include "ndarray.h"
#include "ndarray_internal.h"   /* nd_parallel_for */
#include "pack.h"
#include "message.h"
#include "sym_names.h"
#include "assoc.h"
#include "checked_alloc.h"
#include "checked_int.h"
#include "memacct.h"
#include "eval.h"                 /* evaluate: directions of complex infinities */
#include "core.h"                 /* tc_deadline_passed, tc_note_deadline, tc_async_defer_* */
#include "term/term_interrupt.h"  /* mth_interrupt_should_stop */
#include "mtime.h"                /* mth_mono_seconds */
#ifdef USE_MPFR
#include <mpfr.h>
#endif


/* ================================================================== types */

static const char* const k_type_names[] = {
    "None",
    "Integer8", "Integer16", "Integer32", "Integer64",
    "UnsignedInteger8", "UnsignedInteger16", "UnsignedInteger32", "UnsignedInteger64",
    "Real16", "Real32", "Real64",
    "ComplexReal32", "ComplexReal64",
    "Boolean", "String"
};

const char* sio_type_name(SioType t)
{
    if ((int)t < 0 || (size_t)t >= sizeof k_type_names / sizeof k_type_names[0]) return "None";
    return k_type_names[t];
}

SioType sio_type_from_name(const char* s)
{
    size_t i;
    if (!s) return SIO_NONE;
    for (i = 1; i < sizeof k_type_names / sizeof k_type_names[0]; i++)
        if (strcmp(s, k_type_names[i]) == 0) return (SioType)i;
    if (strcmp(s, "Byte") == 0) return SIO_U8;
    if (strcmp(s, "Real") == 0) return SIO_F64;
    if (strcmp(s, "Integer") == 0) return SIO_I64;
    if (strcmp(s, "Complex") == 0) return SIO_C128;
    return SIO_NONE;
}

size_t sio_type_size(SioType t)
{
    switch (t) {
    case SIO_I8: case SIO_U8: case SIO_BOOL: return 1;
    case SIO_I16: case SIO_U16: case SIO_F16: return 2;
    case SIO_I32: case SIO_U32: case SIO_F32: return 4;
    case SIO_I64: case SIO_U64: case SIO_F64: case SIO_C64: return 8;
    case SIO_C128: return 16;
    default: return 0;
    }
}

bool sio_type_is_int(SioType t) { return t >= SIO_I8 && t <= SIO_U64; }
bool sio_type_is_real(SioType t) { return t == SIO_F16 || t == SIO_F32 || t == SIO_F64; }
bool sio_type_is_complex(SioType t) { return t == SIO_C64 || t == SIO_C128; }

NDType sio_mem_dtype(SioType t)
{
    switch (t) {
    case SIO_F16: case SIO_F32: return NDT_FLOAT32;
    case SIO_F64: return NDT_FLOAT64;
    case SIO_C64: return NDT_COMPLEX32;
    case SIO_C128: return NDT_COMPLEX64;
    case SIO_BOOL: return NDT_BOOL;
    default: return NDT_INT64;
    }
}

SioType sio_type_of_dtype(NDType dt)
{
    switch (dt) {
    case NDT_FLOAT64: return SIO_F64;
    case NDT_FLOAT32: return SIO_F32;
    case NDT_COMPLEX64: return SIO_C128;
    case NDT_COMPLEX32: return SIO_C64;
    case NDT_INT64: return SIO_I64;
    case NDT_BOOL: return SIO_BOOL;
    }
    return SIO_F64;
}

const char* sio_format_name(SioFormat f)
{
    switch (f) {
    case SIO_FMT_HDF5: return "HDF5";
    case SIO_FMT_NETCDF: return "NetCDF";
    case SIO_FMT_GRIB: return "GRIB";
    case SIO_FMT_PARQUET: return "Parquet";
    case SIO_FMT_MTX: return "MTX";
    default: return "None";
    }
}

const char* const sciio_format_names[] = { "HDF5", "NetCDF", "GRIB", "Parquet", "MTX", NULL };

/* ============================================================ small Exprs */

Expr* sio_failed(void) { return expr_new_symbol(SYM_DollarFailed); }
Expr* sio_str(const char* s) { return expr_new_string(s ? s : ""); }
Expr* sio_int(int64_t v) { return expr_new_integer(v); }
Expr* sio_missing(void) { return expr_new_function(expr_new_symbol(SYM_Missing), NULL, 0); }

Expr* sio_list(Expr** items, size_t n)
{
    return expr_new_function(expr_new_symbol(SYM_List), n ? items : NULL, n);
}

Expr* sio_rule(Expr* k, Expr* v)
{
    Expr* a[2];
    a[0] = k; a[1] = v;
    return expr_new_function(expr_new_symbol(SYM_Rule), a, 2);
}

Expr* sio_assoc(Expr** keys, Expr** vals, size_t n)
{
    Expr** rules = (Expr**)malloc((n ? n : 1) * sizeof(Expr*));
    Expr* out;
    size_t i;
    if (!rules) {
        for (i = 0; i < n; i++) { expr_free(keys[i]); expr_free(vals[i]); }
        return sio_failed();
    }
    for (i = 0; i < n; i++) rules[i] = sio_rule(keys[i], vals[i]);
    out = assoc_from_rules(rules, n);
    for (i = 0; i < n; i++) expr_free(rules[i]);
    free(rules);
    return out;
}

Expr* sio_dims_expr(int rank, const int64_t* dims)
{
    Expr* items[SIO_MAX_RANK];
    int i;
    for (i = 0; i < rank; i++) items[i] = expr_new_integer(dims[i]);
    return sio_list(items, (size_t)rank);
}

/* ========================================================= requests/options */

static bool is_head(const Expr* e, const char* sym)
{
    return e && e->type == EXPR_FUNCTION && e->data.function.head &&
           e->data.function.head->type == EXPR_SYMBOL &&
           e->data.function.head->data.symbol.name == sym;
}

static bool is_rule(const Expr* e)
{
    return (is_head(e, SYM_Rule) || is_head(e, SYM_RuleDelayed)) && e->data.function.arg_count == 2;
}

static bool ieq(const char* a, const char* b)
{
    for (; *a && *b; a++, b++) {
        int x = (unsigned char)*a, y = (unsigned char)*b;
        if (x >= 'A' && x <= 'Z') x += 'a' - 'A';
        if (y >= 'A' && y <= 'Z') y += 'a' - 'A';
        if (x != y) return false;
    }
    return *a == *b;
}

/* An explicit format name ("HDF5", "hdf5", "NetCDF", "MatrixMarket", ...). */
static SioFormat format_from_name(const char* s)
{
    if (!s) return SIO_FMT_NONE;
    if (ieq(s, "HDF5") || ieq(s, "HDF")) return SIO_FMT_HDF5;
    if (ieq(s, "NetCDF") || ieq(s, "NetCDF4") || ieq(s, "NC")) return SIO_FMT_NETCDF;
    if (ieq(s, "GRIB") || ieq(s, "GRIB1") || ieq(s, "GRIB2")) return SIO_FMT_GRIB;
    if (ieq(s, "Parquet")) return SIO_FMT_PARQUET;
    if (ieq(s, "MTX") || ieq(s, "MatrixMarket")) return SIO_FMT_MTX;
    return SIO_FMT_NONE;
}

/* The format a file name's extension names. */
static SioFormat format_from_path(const char* path)
{
    static const struct { const char* ext; SioFormat f; } exts[] = {
        {"h5", SIO_FMT_HDF5}, {"hdf5", SIO_FMT_HDF5}, {"he5", SIO_FMT_HDF5}, {"hdf", SIO_FMT_HDF5},
        {"nc", SIO_FMT_NETCDF}, {"nc4", SIO_FMT_NETCDF}, {"cdf", SIO_FMT_NETCDF},
        {"grib", SIO_FMT_GRIB}, {"grb", SIO_FMT_GRIB}, {"grib2", SIO_FMT_GRIB},
        {"grb2", SIO_FMT_GRIB}, {"grib1", SIO_FMT_GRIB},
        {"parquet", SIO_FMT_PARQUET}, {"pq", SIO_FMT_PARQUET},
        {"mtx", SIO_FMT_MTX}, {"mm", SIO_FMT_MTX}
    };
    const char* base = path;
    const char* dot;
    const char* s;
    size_t i;
    for (s = path; *s; s++)
        if (*s == '/' || *s == '\\') base = s + 1;
    dot = strrchr(base, '.');
    if (!dot || dot == base) return SIO_FMT_NONE;
    for (i = 0; i < sizeof exts / sizeof exts[0]; i++)
        if (ieq(dot + 1, exts[i].ext)) return exts[i].f;
    return SIO_FMT_NONE;
}

static const char* path_of(const Expr* a)
{
    if (a && a->type == EXPR_STRING) return a->data.string;
    if (is_head(a, SYM_File) && a->data.function.arg_count == 1 &&
        a->data.function.args[0]->type == EXPR_STRING)
        return a->data.function.args[0]->data.string;
    return NULL;
}

static const char* opt_name(const Expr* lhs)
{
    if (!lhs) return NULL;
    if (lhs->type == EXPR_STRING) return lhs->data.string;
    if (lhs->type == EXPR_SYMBOL) return lhs->data.symbol.name;
    return NULL;
}

const Expr* sio_opt(const SioRequest* rq, const char* name)
{
    int i;
    /* Last setting wins. */
    for (i = rq->nopts - 1; i >= 0; i--)
        if (strcmp(rq->opts[i].name, name) == 0) return rq->opts[i].value;
    return NULL;
}

bool sio_opt_int(const SioRequest* rq, const char* name, int64_t* out)
{
    const Expr* v = sio_opt(rq, name);
    if (!v || v->type != EXPR_INTEGER) return false;
    *out = v->data.integer;
    return true;
}

bool sio_opt_string(const SioRequest* rq, const char* name, const char** out)
{
    const Expr* v = sio_opt(rq, name);
    if (!v) return false;
    if (v->type == EXPR_STRING) { *out = v->data.string; return true; }
    if (v->type == EXPR_SYMBOL) { *out = v->data.symbol.name; return true; }
    return false;
}

bool sio_opt_bool(const SioRequest* rq, const char* name, bool* out)
{
    const Expr* v = sio_opt(rq, name);
    if (!v || v->type != EXPR_SYMBOL) return false;
    if (v->data.symbol.name == SYM_True) { *out = true; return true; }
    if (v->data.symbol.name == SYM_False) { *out = false; return true; }
    return false;
}

/* Collect trailing options of `call` from argument index `first`; returns the
 * number of positional arguments. False (message) on too many options. */
static bool collect_opts(const Expr* call, SioRequest* rq, size_t* npos)
{
    size_t argc = call->data.function.arg_count;
    size_t first_opt = argc;
    size_t i;
    while (first_opt > 1 && is_rule(call->data.function.args[first_opt - 1])) first_opt--;
    for (i = first_opt; i < argc; i++) {
        const Expr* r = call->data.function.args[i];
        const char* nm = opt_name(r->data.function.args[0]);
        if (!nm) return false;
        if (rq->nopts >= SIO_MAX_OPTS) return false;
        rq->opts[rq->nopts].name = nm;
        rq->opts[rq->nopts].value = r->data.function.args[1];
        rq->nopts++;
    }
    *npos = first_opt;
    return true;
}

/* Decode the options every format shares (section 3.7). False after a message. */
static bool decode_common_opts(SioRequest* rq)
{
    const Expr* v;
    const char* s;
    rq->array_type = SIO_AT_PACKED;
    if (sio_opt_string(rq, "ArrayType", &s)) {
        if (strcmp(s, "Packed") == 0 || strcmp(s, "Automatic") == 0) rq->array_type = SIO_AT_PACKED;
        else if (strcmp(s, "NDArray") == 0) rq->array_type = SIO_AT_NDARRAY;
        else if (strcmp(s, "List") == 0) rq->array_type = SIO_AT_LIST;
        else {
            mth_message(rq->is_export ? "Export" : "Import", "optx",
                        "Value %s of option \"ArrayType\" should be \"Packed\", \"NDArray\" or \"List\".", s);
            return false;
        }
    }
    rq->mv_mode = SIO_MV_AUTO;
    rq->mv_value = NULL;
    v = sio_opt(rq, "MissingValues");
    if (v) {
        if (v->type == EXPR_SYMBOL && v->data.symbol.name == SYM_Automatic) rq->mv_mode = SIO_MV_AUTO;
        else if (v->type == EXPR_SYMBOL && v->data.symbol.name == SYM_None) rq->mv_mode = SIO_MV_NONE;
        else { rq->mv_mode = SIO_MV_VALUE; rq->mv_value = v; }
    }
    return true;
}

/* ================================================================ dispatch */

typedef Expr* (*SioFn)(const SioRequest*);

static Expr* run_format(const SioRequest* rq)
{
    static const SioFn imp[] = { NULL, sio_hdf5_import, sio_netcdf_import, sio_grib_import,
                                 sio_parquet_import, sio_mtx_import };
    static const SioFn exp_[] = { NULL, sio_hdf5_export, sio_netcdf_export, sio_grib_export,
                                  sio_parquet_export, sio_mtx_export };
    return rq->is_export ? exp_[rq->fmt](rq) : imp[rq->fmt](rq);
}

/* Run the format with the TimeConstrained backstop deferred for the whole
 * call. The readers and writers poll (sio_should_stop) and return cleanly;
 * what the backstop jump would do instead is unwind from the middle of a
 * parse or a library, or -- when a long library call let its grace period
 * pass -- from the evaluator's next step while this call's result (hundreds
 * of MB) is still held, leaking it on every abort. So on a stop the result is
 * dropped here, before the jump can find it; the evaluator then raises the
 * recorded abort. */
static Expr* run_guarded(const SioRequest* rq)
{
    Expr* out;
    sio_lib_enter();
    out = run_format(rq);
    if (out && sio_should_stop()) {
        expr_free(out);
        out = sio_failed();
    }
    sio_lib_leave();
    return out;
}

/* Export writes a temporary file beside the target and renames it over the
 * target only once the whole file is written. So a failed Export -- a value a
 * writer refuses halfway through a list of datasets, a library error, an
 * interrupt, TimeConstrained -- leaves an existing file as it was and never
 * leaves a partial one that reads as valid but short. The exception is
 * "OverwriteTarget" -> "Append" (HDF5, netCDF), which by definition changes
 * the existing file in place.
 *
 * The target is resolved through symbolic links (the link stays a link to the
 * rewritten file), an existing target that is not writable is refused as
 * before (a rename would replace a read-only file), and the new file keeps
 * the old one's permission bits. */
static bool target_writable(const char* path)
{
#ifdef _WIN32
    return _access(path, 2) == 0;
#else
    return access(path, W_OK) == 0;
#endif
}

static char* temp_beside(const char* target)
{
    static unsigned long seq = 0;
    const char* base = target;
    const char* s;
    const char* dot;
    size_t stem, n = strlen(target);
    char* t = (char*)malloc(n + 64);
    unsigned long tag = (unsigned long)(mth_mono_seconds() * 1e6) ^ ((unsigned long)(uintptr_t)t >> 4);
    if (!t) return NULL;
    for (s = target; *s; s++) if (*s == '/' || *s == '\\') base = s + 1;
    dot = strrchr(base, '.');
    stem = dot && dot != base ? (size_t)(dot - target) : n;
    /* keep the extension: some writers read it (classic vs netCDF-4, ...) */
    memcpy(t, target, stem);
    snprintf(t + stem, n + 64 - stem, ".~sciio%lx_%lu%s", tag & 0xffffffUL, ++seq, target + stem);
    return t;
}

static Expr* export_atomic(SioRequest* rq)
{
    const char* s;
    char* target = NULL;
    char* tmp = NULL;
    struct stat st;
    bool existed;
    Expr* out;
    bool append = (rq->fmt == SIO_FMT_HDF5 || rq->fmt == SIO_FMT_NETCDF) &&
                  sio_opt_string(rq, "OverwriteTarget", &s) && strcmp(s, "Append") == 0;

    rq->write_path = rq->path;
    if (append) return run_guarded(rq);
#ifndef _WIN32
    target = realpath(rq->path, NULL);         /* NULL when it does not exist yet */
#endif
    if (!target) {
        size_t n = strlen(rq->path);
        target = (char*)malloc(n + 1);
        if (!target) return mth_nomem_abort();
        memcpy(target, rq->path, n + 1);
    }
    existed = stat(target, &st) == 0;
    if (existed && !target_writable(target)) {
        mth_message("Export", "noopen", "Cannot open %s.", rq->path);
        free(target);
        return sio_failed();
    }
    tmp = temp_beside(target);
    if (!tmp) { free(target); return mth_nomem_abort(); }
    rq->write_path = tmp;
    out = run_guarded(rq);
    if (out && out->type == EXPR_STRING) {
        bool ok;
#ifndef _WIN32
        if (existed) (void)chmod(tmp, st.st_mode & 07777);
        ok = rename(tmp, target) == 0;
#else
        ok = (!existed || remove(target) == 0) && rename(tmp, target) == 0;
#endif
        if (!ok) {
            mth_message("Export", "noopen", "Cannot write %s.", rq->path);
            expr_free(out);
            out = sio_failed();
        }
    }
    remove(tmp);                               /* nothing there after a rename */
    free(tmp);
    free(target);
    rq->write_path = rq->path;
    return out;
}

static const char* const* elements_of(SioFormat f)
{
    switch (f) {
    case SIO_FMT_HDF5: return sio_hdf5_elements;
    case SIO_FMT_NETCDF: return sio_netcdf_elements;
    case SIO_FMT_GRIB: return sio_grib_elements;
    case SIO_FMT_PARQUET: return sio_parquet_elements;
    case SIO_FMT_MTX: return sio_mtx_elements;
    default: return NULL;
    }
}

Expr* sio_noelem(const char* elem, SioFormat fmt)
{
    mth_message("Import", "noelem", "The Import element \"%s\" is not present when importing as %s.",
                elem ? elem : "", sio_format_name(fmt));
    return sio_failed();
}

Expr* sio_nolib(const SioRequest* rq, const char* libname)
{
    mth_message(rq->is_export ? "Export" : "Import", "nolib",
                "%s support was not compiled into this kernel (%s was not found at build time).",
                sio_format_name(rq->fmt), libname);
    return sio_failed();
}

/* The general-purpose formats Import / Export also offer for any file: when
 * one of these is named and no scientific format was named explicitly, the
 * call is left to them, so Import["f.h5", "Text"] still reads the bytes. */
static bool is_generic_format(const char* s)
{
    static const char* const names[] = { "Text", "String", "Lines", "CSV", "TSV", "Table",
                                         "Package", "WL", "Words", "Plaintext", "Binary", "Byte",
                                         "Image", NULL };
    int i;
    if (!s) return false;
    for (i = 0; names[i]; i++) if (ieq(s, names[i])) return true;
    return false;
}

/* Import[path], Import[path, elem], Import[path, {elem, args...}],
 * Import[path, fmt], Import[path, {fmt, elem, args...}], each with options. */
Expr* sciio_import(const Expr* call)
{
    SioRequest rq;
    size_t npos;
    const char* path;
    SioFormat fmt;

    if (!call || call->type != EXPR_FUNCTION || call->data.function.arg_count < 1) return NULL;
    memset(&rq, 0, sizeof rq);
    path = path_of(call->data.function.args[0]);
    if (!path) return NULL;
    if (!collect_opts(call, &rq, &npos)) return NULL;
    if (npos < 1 || npos > 2) return NULL;

    fmt = SIO_FMT_NONE;
    if (npos == 2) {
        const Expr* spec = call->data.function.args[1];
        if (spec->type == EXPR_STRING) {
            SioFormat f2 = format_from_name(spec->data.string);
            if (f2 != SIO_FMT_NONE) fmt = f2;
            else rq.elem = spec->data.string;
        } else if (is_head(spec, SYM_List) && spec->data.function.arg_count >= 1 &&
                   spec->data.function.args[0]->type == EXPR_STRING) {
            Expr* const* a = spec->data.function.args;
            size_t n = spec->data.function.arg_count, k = 0;
            SioFormat f2 = format_from_name(a[0]->data.string);
            if (f2 != SIO_FMT_NONE) { fmt = f2; k = 1; }
            if (k < n) {
                if (a[k]->type != EXPR_STRING) return NULL;
                rq.elem = a[k]->data.string;
                k++;
            }
            rq.elem_args = a + k;
            rq.nelem_args = n - k;
        } else {
            return NULL;
        }
    }
    if (fmt == SIO_FMT_NONE) {
        if (is_generic_format(rq.elem)) return NULL;   /* "Text", "Lines", ... */
        fmt = format_from_path(path);
    }
    if (fmt == SIO_FMT_NONE) return NULL;          /* not ours: image/text formats */

    rq.fmt = fmt;
    rq.path = path;
    rq.is_export = false;
    if (!decode_common_opts(&rq)) return sio_failed();

    if (rq.elem && strcmp(rq.elem, "Elements") == 0) {
        const char* const* els = elements_of(fmt);
        Expr* items[64];
        size_t n = 0;
        for (; els && els[n] && n < 64; n++) items[n] = expr_new_string(els[n]);
        return sio_list(items, n);
    }
    if (!sio_check_readable(path)) return sio_failed();
    return run_guarded(&rq);
}

/* Export[path, data], Export[path, data, fmt | elem | {fmt, elem}], options. */
Expr* sciio_export(const Expr* call)
{
    SioRequest rq;
    size_t npos;
    const char* path;
    SioFormat fmt = SIO_FMT_NONE;

    if (!call || call->type != EXPR_FUNCTION || call->data.function.arg_count < 2) return NULL;
    memset(&rq, 0, sizeof rq);
    path = path_of(call->data.function.args[0]);
    if (!path) return NULL;
    if (!collect_opts(call, &rq, &npos)) return NULL;
    /* collect_opts stops at argument 1; the data itself may be a Rule
     * ("/x" -> data), which must not be taken for an option. */
    if (npos < 2) {
        /* Export[f, "/x" -> data, opts...]: give the first rule back as data. */
        if (rq.nopts == 0) return NULL;
        npos = 2;
        memmove(rq.opts, rq.opts + 1, (size_t)(rq.nopts - 1) * sizeof rq.opts[0]);
        rq.nopts--;
    }
    if (npos > 3) return NULL;
    if (npos == 3) {
        const Expr* spec = call->data.function.args[2];
        if (spec->type == EXPR_STRING) {
            SioFormat f2 = format_from_name(spec->data.string);
            if (f2 != SIO_FMT_NONE) fmt = f2;
            else rq.elem = spec->data.string;
        } else if (is_head(spec, SYM_List) && spec->data.function.arg_count >= 1 &&
                   spec->data.function.arg_count <= 2 &&
                   spec->data.function.args[0]->type == EXPR_STRING) {
            Expr* const* a = spec->data.function.args;
            SioFormat f2 = format_from_name(a[0]->data.string);
            size_t k = 0;
            if (f2 != SIO_FMT_NONE) { fmt = f2; k = 1; }
            if (k < spec->data.function.arg_count) {
                if (a[k]->type != EXPR_STRING) return NULL;
                rq.elem = a[k]->data.string;
            }
        } else {
            return NULL;
        }
    }
    if (fmt == SIO_FMT_NONE) {
        if (is_generic_format(rq.elem)) return NULL;   /* "Text", "String", ... */
        fmt = format_from_path(path);
    }
    if (fmt == SIO_FMT_NONE) return NULL;

    rq.fmt = fmt;
    rq.path = path;
    rq.is_export = true;
    rq.data = call->data.function.args[1];
    if (!decode_common_opts(&rq)) return sio_failed();
    return export_atomic(&rq);
}

/* ==================================================================== files */

int64_t sio_file_size(const char* path)
{
    struct stat st;
    if (stat(path, &st) != 0) return -1;
    return (int64_t)st.st_size;
}

bool sio_check_readable(const char* path)
{
    FILE* f = fopen(path, "rb");
    if (!f) {
        mth_message("Import", "nffil", "File %s not found during Import.", path);
        return false;
    }
    fclose(f);
    return true;
}

char* sio_full_path(const char* name)
{
    size_t n = strlen(name);
    char* p = (char*)malloc(n + 2);
    if (!p) return NULL;
    if (name[0] == '/') memcpy(p, name, n + 1);
    else { p[0] = '/'; memcpy(p + 1, name, n + 1); }
    return p;
}

char* sio_read_file(const char* path, int64_t* len, bool* nomem)
{
    FILE* f;
    int64_t sz = sio_file_size(path);
    char* buf;
    size_t got;
    *nomem = false;
    if (sz < 0) {
        mth_message("Import", "nffil", "File %s not found during Import.", path);
        return NULL;
    }
    buf = (char*)sio_buf_alloc(sz + 1, 1, nomem);
    if (!buf) return NULL;
    f = fopen(path, "rb");
    if (!f) {
        free(buf);
        mth_message("Import", "nffil", "File %s not found during Import.", path);
        return NULL;
    }
    got = sz ? fread(buf, 1, (size_t)sz, f) : 0;
    fclose(f);
    if ((int64_t)got != sz) {
        free(buf);
        mth_message("Import", "fmterr", "Cannot import data as %s format.", "the requested");
        return NULL;
    }
    buf[sz] = '\0';
    *len = sz;
    return buf;
}

/* ================================================================== polling */

bool sio_should_stop(void)
{
    if (mth_interrupt_should_stop()) return true;
    if (tc_deadline_passed()) { tc_note_deadline(); return true; }
    if (MTH_CF_POLL_DUE() && cf_abort_actionable()) return true;
    return false;
}

void sio_lib_enter(void) { tc_async_defer_push(); }
void sio_lib_leave(void) { tc_async_defer_pop(); }

/* ================================================================ buffers */

int64_t sio_count(int rank, const int64_t* dims)
{
    int64_t n = 1;
    int i;
    for (i = 0; i < rank; i++) {
        if (dims[i] < 0) return -1;
        if (ci_mul_i64(n, dims[i], &n)) return -1;
    }
    return n;
}

static void* buf_alloc(int64_t count, size_t esz, bool* nomem, bool prefault)
{
    void* p;
    size_t bytes = 0;
    *nomem = false;
    if (count < 0 || !mth_alloc_ok(count, esz, &bytes)) {
        *nomem = true;
        mth_message("General", "nomem",
                    "The current computation was aborted because there was insufficient memory available to complete the computation.");
        return NULL;
    }
    p = malloc(bytes ? bytes : 1);
    if (!p) {
        *nomem = true;
        mth_message("General", "nomem",
                    "The current computation was aborted because there was insufficient memory available to complete the computation.");
        return NULL;
    }
    if (prefault && bytes >= SIO_PREFAULT_BYTES) sio_prefault(p, bytes);
    return p;
}

void* sio_buf_alloc(int64_t count, size_t esz, bool* nomem)
{
    return buf_alloc(count, esz, nomem, true);
}

void* sio_buf_alloc_lazy(int64_t count, size_t esz, bool* nomem)
{
    return buf_alloc(count, esz, nomem, false);
}

/* Touch one byte per page of a fresh buffer, in parallel. The first write to
 * a page of a large malloc'd block faults it in (and zeroes it), and inside a
 * library read that happens serially, one page at a time: measured on a
 * 10^8-double HDF5 read, the faults were half of the 0.51 s. Spread over the
 * thread pool they cost a fraction, and the library then writes into mapped
 * memory (0.51 s -> 0.26 s). */
typedef struct { char* p; size_t pages; } PfCtx;

static bool pf_chunk(void* vctx, size_t lo, size_t hi)
{
    PfCtx* c = (PfCtx*)vctx;
    size_t i;
    for (i = lo; i < hi; i++) c->p[i * 4096] = 0;
    return true;
}

void sio_prefault(void* p, size_t bytes)
{
    PfCtx c;
    c.p = (char*)p;
    c.pages = bytes / 4096;
    if (c.pages > 0) nd_parallel_for_grain(c.pages, 512, pf_chunk, &c);
}

/* Half-precision bits -> float (exact: every half is a float). */
static float half_to_float(uint16_t h)
{
    uint32_t sign = (uint32_t)(h & 0x8000u) << 16;
    uint32_t exp = (h >> 10) & 0x1fu;
    uint32_t man = h & 0x3ffu;
    uint32_t bits;
    float f;
    if (exp == 0) {
        if (man == 0) bits = sign;
        else {
            /* subnormal half: normalise */
            int e = -1;
            do { man <<= 1; e++; } while (!(man & 0x400u));
            man &= 0x3ffu;
            bits = sign | ((uint32_t)(127 - 15 - e) << 23) | (man << 13);
        }
    } else if (exp == 31) {
        bits = sign | 0x7f800000u | (man << 13);
    } else {
        bits = sign | ((exp + 127 - 15) << 23) | (man << 13);
    }
    memcpy(&f, &bits, sizeof f);
    return f;
}

typedef struct { SioType t; const void* src; void* dst; int64_t off; } WidenCtx;
static void sio_widen_serial(SioType t, const void* src, void* dst, int64_t off, int64_t n);

static bool widen_chunk(void* vctx, size_t lo, size_t hi)
{
    WidenCtx* c = (WidenCtx*)vctx;
    size_t ss = sio_type_size(c->t);
    sio_widen_serial(c->t, (const char*)c->src + lo * ss, c->dst, c->off + (int64_t)lo, (int64_t)(hi - lo));
    return true;
}

void sio_widen(SioType t, const void* src, void* dst, int64_t off, int64_t n)
{
    /* In place (src == dst, the Boolean normalisation) stays serial. */
    if (n >= 65536 && src != dst) {
        WidenCtx c;
        c.t = t; c.src = src; c.dst = dst; c.off = off;
        nd_parallel_for_grain((size_t)n, 65536, widen_chunk, &c);
        return;
    }
    sio_widen_serial(t, src, dst, off, n);
}

static void sio_widen_serial(SioType t, const void* src, void* dst, int64_t off, int64_t n)
{
    int64_t i;
    switch (t) {
    case SIO_I8:  { const int8_t* s = (const int8_t*)src; int64_t* d = (int64_t*)dst + off;
                    for (i = 0; i < n; i++) d[i] = s[i];
                    break; }
    case SIO_I16: { const int16_t* s = (const int16_t*)src; int64_t* d = (int64_t*)dst + off;
                    for (i = 0; i < n; i++) d[i] = s[i];
                    break; }
    case SIO_I32: { const int32_t* s = (const int32_t*)src; int64_t* d = (int64_t*)dst + off;
                    for (i = 0; i < n; i++) d[i] = s[i];
                    break; }
    case SIO_U8:  { const uint8_t* s = (const uint8_t*)src; int64_t* d = (int64_t*)dst + off;
                    for (i = 0; i < n; i++) d[i] = s[i];
                    break; }
    case SIO_U16: { const uint16_t* s = (const uint16_t*)src; int64_t* d = (int64_t*)dst + off;
                    for (i = 0; i < n; i++) d[i] = s[i];
                    break; }
    case SIO_U32: { const uint32_t* s = (const uint32_t*)src; int64_t* d = (int64_t*)dst + off;
                    for (i = 0; i < n; i++) d[i] = s[i];
                    break; }
    case SIO_F16: { const uint16_t* s = (const uint16_t*)src; float* d = (float*)dst + off;
                    for (i = 0; i < n; i++) d[i] = half_to_float(s[i]);
                    break; }
    case SIO_BOOL:{ const uint8_t* s = (const uint8_t*)src; uint8_t* d = (uint8_t*)dst + off;
                    for (i = 0; i < n; i++) d[i] = s[i] != 0;
                    break; }
    default: {
        size_t es = sio_type_size(t);
        memcpy((char*)dst + (size_t)off * es, src, (size_t)n * es);
        break;
    }
    }
}

/* The element of `buf` at k as an Expr, with non-finite reals mapped to
 * symbols (a packed buffer holds finite numbers only, so these appear only on
 * the boxed path): NaN -> Indeterminate, +-inf -> DirectedInfinity[+-1]; a
 * complex with a NaN part -> Indeterminate, with an infinite part ->
 * ComplexInfinity. */
static Expr* elem_expr(const void* buf, int64_t k, NDType dt)
{
    if (dt == NDT_FLOAT64 || dt == NDT_FLOAT32) {
        double x = dt == NDT_FLOAT64 ? ((const double*)buf)[k] : (double)((const float*)buf)[k];
        if (isnan(x)) return expr_new_symbol(SYM_Indeterminate);
        if (isinf(x)) {
            Expr* a = expr_new_integer(x > 0 ? 1 : -1);
            return expr_new_function(expr_new_symbol(SYM_DirectedInfinity), &a, 1);
        }
        return expr_new_real(x);
    }
    if (dt == NDT_COMPLEX64 || dt == NDT_COMPLEX32) {
        double re, im;
        ndt_get(buf, (size_t)k, dt, &re, &im);
        /* A complex number with an infinite part is infinite even when the
         * other part is NaN (C99 Annex G): its direction is kept when the
         * other part is a number -- (inf, 3.) is Infinity, (-2., -inf)
         * -I Infinity, (inf, -inf) DirectedInfinity[(1 - I)/Sqrt[2]] --
         * and unknown (ComplexInfinity) when it is NaN. A NaN part without
         * an infinite one is Indeterminate. Mapping every infinite element
         * to ComplexInfinity lost its direction, and Export could not write
         * it back at all. */
        if (isinf(re) || isinf(im)) {
            /* the eight directions, each evaluated (normalised) once */
            static Expr* cache[9];
            int dr = isinf(re) ? (re > 0 ? 1 : -1) : 0, di = isinf(im) ? (im > 0 ? 1 : -1) : 0;
            int slot = (dr + 1) * 3 + (di + 1);
            if (isnan(re) || isnan(im)) return expr_new_symbol(SYM_ComplexInfinity);
            if (!cache[slot]) {
                Expr* dir;
                Expr* call;
                if (di == 0) dir = expr_new_integer(dr);
                else {
                    Expr* parts[2];
                    parts[0] = expr_new_integer(dr);
                    parts[1] = expr_new_integer(di);
                    dir = expr_new_function(expr_new_symbol(SYM_Complex), parts, 2);
                }
                call = expr_new_function(expr_new_symbol(SYM_DirectedInfinity), &dir, 1);
                cache[slot] = evaluate(call);
                expr_free(call);
                if (!cache[slot]) return expr_new_symbol(SYM_ComplexInfinity);
            }
            return expr_copy(cache[slot]);
        }
        if (isnan(re) || isnan(im)) return expr_new_symbol(SYM_Indeterminate);
    }
    return ndarray_buffer_element_to_expr(buf, (size_t)k, dt);
}

/* Nested List of the buffer's elements, level by level. mask/mval: masked
 * elements become copies of mval. */
static Expr* build_list(const void* buf, NDType dt, int rank, const int64_t* dims, int lvl,
                        int64_t* k, const uint8_t* mask, const Expr* mval)
{
    int64_t n = dims[lvl], i;
    Expr* out = expr_new_function(expr_new_symbol(SYM_List), NULL, (size_t)n);
    if (!out) return NULL;
    for (i = 0; i < n; i++) {
        Expr* e;
        if (lvl + 1 < rank) e = build_list(buf, dt, rank, dims, lvl + 1, k, mask, mval);
        else {
            if (mask && mask[*k]) e = mval ? expr_copy((Expr*)mval) : sio_missing();
            else e = elem_expr(buf, *k, dt);
            (*k)++;
        }
        out->data.function.args[i] = e;
    }
    return out;
}

/* Nested empty lists for a shape with a zero dimension: the leading
 * dimensions up to (not including) the first zero are kept. */
static Expr* empty_nest(int rank, const int64_t* dims, int lvl)
{
    int64_t n, i;
    Expr* out;
    if (lvl >= rank || dims[lvl] == 0) return sio_list(NULL, 0);
    n = dims[lvl];
    out = expr_new_function(expr_new_symbol(SYM_List), NULL, (size_t)n);
    for (i = 0; i < n; i++) out->data.function.args[i] = empty_nest(rank, dims, lvl + 1);
    return out;
}

/* The nested empty List of a shape with a zero dimension, or NULL after
 * General::nomem. The shape comes from the file, and the List has one node
 * per position above the first zero: {3*10^9, 0} is three billion empty
 * Lists although the file holds no element at all. So the node count is
 * computed (overflow-checked) and checked against memory -- and any
 * MemoryConstrained frame -- before anything is built, as for any other
 * size a file declares. */
static Expr* empty_array(int rank, const int64_t* dims)
{
    int64_t cells = 0;
    if (!mth_shape_cells(dims, (size_t)rank, &cells) || !mth_alloc_ok(cells, sizeof(Expr), NULL)) {
        mth_message("General", "nomem",
                    "The current computation was aborted because there was insufficient memory available to complete the computation.");
        return NULL;
    }
    return empty_nest(rank, dims, 0);
}

/* A boxed result costs one Expr per element (and one per List above it) where
 * the buffer cost 1-16 bytes: an array that holds a NaN, or a missing value,
 * or a uint64 past 2^63, is several times its buffer once boxed. Check that
 * before building it, so a large file comes back as General::nomem rather
 * than a fill that runs the machine out of memory. */
static bool boxed_ok(int rank, const int64_t* dims)
{
    int64_t cells = 0;
    if (mth_shape_cells(dims, (size_t)rank, &cells) && mth_alloc_ok(cells, sizeof(Expr), NULL)) return true;
    mth_message("General", "nomem",
                "The current computation was aborted because there was insufficient memory available to complete the computation.");
    return false;
}

/* Non-finite scan. A packed buffer holds finite numbers only, so every
 * imported real buffer is checked once. Branch-free over blocks (the exponent
 * field all ones means NaN or an infinity), so the loop vectorises, and split
 * across threads for large buffers: it is one pass over memory the read has
 * just touched. */
typedef struct { const void* buf; int wide; volatile int found; } NfCtx;

static bool nf_chunk(void* vctx, size_t lo, size_t hi)
{
    NfCtx* c = (NfCtx*)vctx;
    size_t i, b;
    for (b = lo; b < hi && !c->found; b += 4096) {
        size_t e = b + 4096 < hi ? b + 4096 : hi;
        unsigned bad = 0;
        if (c->wide) {
            const uint64_t* u = (const uint64_t*)c->buf;
            for (i = b; i < e; i++) bad |= (unsigned)((u[i] & UINT64_C(0x7ff0000000000000)) == UINT64_C(0x7ff0000000000000));
        } else {
            const uint32_t* u = (const uint32_t*)c->buf;
            for (i = b; i < e; i++) bad |= (unsigned)((u[i] & 0x7f800000u) == 0x7f800000u);
        }
        if (bad) c->found = 1;
    }
    return true;
}

static bool any_nonfinite(const void* buf, NDType dt, int64_t n)
{
    NfCtx c;
    size_t m;
    if (dt == NDT_FLOAT64) { c.wide = 1; m = (size_t)n; }
    else if (dt == NDT_COMPLEX64) { c.wide = 1; m = 2 * (size_t)n; }
    else if (dt == NDT_FLOAT32) { c.wide = 0; m = (size_t)n; }
    else if (dt == NDT_COMPLEX32) { c.wide = 0; m = 2 * (size_t)n; }
    else return false;
    c.buf = buf;
    c.found = 0;
    nd_parallel_for(m, nf_chunk, &c);
    return c.found != 0;
}

Expr* sio_wrap(void* buf, NDType dt, int rank, const int64_t* dims, SioArrayType at)
{
    int64_t n = sio_count(rank, dims), k = 0;
    Expr* out;
    if (rank == 0) {
        out = elem_expr(buf, 0, dt);
        free(buf);
        return out;
    }
    if (n == 0) {
        free(buf);
        out = empty_array(rank, dims);
        return out ? out : sio_failed();
    }
    /* A packed buffer holds finite numbers only (pack.c); a file can hold NaN
     * and infinities, which then come back on the boxed path as symbols. */
    if (at == SIO_AT_LIST || (at == SIO_AT_PACKED && !pack_enabled()) || any_nonfinite(buf, dt, n)) {
        if (!boxed_ok(rank, dims)) { free(buf); return sio_failed(); }
        out = build_list(buf, dt, rank, dims, 0, &k, NULL, NULL);
        free(buf);
        return out ? out : sio_failed();
    }
    out = expr_new_ndarray_raw(rank, dims, buf, dt);
    if (!out) { free(buf); return sio_failed(); }
    if (at == SIO_AT_PACKED) out->data.ndarray.present_as = NDA_HEAD_LIST;
    return out;
}

/* Nested List of uint64 values as exact Integers (BigInts past int64). */
static Expr* build_u64(const uint64_t* buf, int rank, const int64_t* dims, int lvl, int64_t* k)
{
    int64_t n = dims[lvl], i;
    Expr* out = expr_new_function(expr_new_symbol(SYM_List), NULL, (size_t)n);
    for (i = 0; i < n; i++) {
        Expr* e;
        if (lvl + 1 < rank) e = build_u64(buf, rank, dims, lvl + 1, k);
        else {
            uint64_t v = buf[(*k)++];
            if (v <= (uint64_t)INT64_MAX) e = expr_new_integer((int64_t)v);
            else {
                char s[32];
                snprintf(s, sizeof s, "%llu", (unsigned long long)v);
                e = expr_new_bigint_from_str(s);
            }
        }
        out->data.function.args[i] = e;
    }
    return out;
}

Expr* sio_wrap_u64(uint64_t* buf, int rank, const int64_t* dims, SioArrayType at)
{
    int64_t n = sio_count(rank, dims), i, k = 0;
    bool fits = true;
    Expr* out;
    for (i = 0; i < n; i++)
        if (buf[i] > (uint64_t)INT64_MAX) { fits = false; break; }
    if (fits) return sio_wrap(buf, NDT_INT64, rank, dims, at);   /* same bits */
    if (rank == 0) {
        char s[32];
        snprintf(s, sizeof s, "%llu", (unsigned long long)buf[0]);
        out = expr_new_bigint_from_str(s);
    } else if (!boxed_ok(rank, dims)) {
        out = sio_failed();
    } else {
        out = build_u64(buf, rank, dims, 0, &k);
    }
    free(buf);
    return out;
}

static Expr* build_strings(char* const* s, int rank, const int64_t* dims, int lvl, int64_t* k)
{
    int64_t n = dims[lvl], i;
    Expr* out = expr_new_function(expr_new_symbol(SYM_List), NULL, (size_t)n);
    for (i = 0; i < n; i++) {
        if (lvl + 1 < rank) out->data.function.args[i] = build_strings(s, rank, dims, lvl + 1, k);
        else {
            const char* v = s[(*k)++];
            out->data.function.args[i] = expr_new_string(v ? v : "");
        }
    }
    return out;
}

Expr* sio_strings(char* const* s, int rank, const int64_t* dims)
{
    int64_t k = 0;
    if (rank == 0) return expr_new_string(s[0] ? s[0] : "");
    if (sio_count(rank, dims) == 0) {
        Expr* out = empty_array(rank, dims);
        return out ? out : sio_failed();
    }
    if (!boxed_ok(rank, dims)) return sio_failed();
    return build_strings(s, rank, dims, 0, &k);
}

Expr* sio_apply_missing(Expr* arr, const uint8_t* mask, int64_t nmissing, const SioRequest* rq)
{
    const Expr* mval = NULL;
    int64_t k = 0, n, i;
    NDType dt;
    void* buf;
    Expr* out;
    if (!arr || !mask || nmissing <= 0 || rq->mv_mode == SIO_MV_NONE) return arr;
    if (rq->mv_mode == SIO_MV_VALUE) mval = rq->mv_value;
    if (arr->type != EXPR_NDARRAY) {
        /* Already boxed (non-finite values, a List request): replace leaves
         * in place, walking the nest in row-major order. */
        Expr* stack[SIO_MAX_RANK + 1];
        size_t idx[SIO_MAX_RANK + 1];
        int depth = 0;
        if (arr->type != EXPR_FUNCTION) {
            if (mask[0]) { expr_free(arr); return mval ? expr_copy((Expr*)mval) : sio_missing(); }
            return arr;
        }
        stack[0] = arr; idx[0] = 0;
        while (depth >= 0) {
            Expr* node = stack[depth];
            if (idx[depth] >= node->data.function.arg_count) { depth--; if (depth >= 0) idx[depth]++; continue; }
            {
                Expr* ch = node->data.function.args[idx[depth]];
                if (is_head(ch, SYM_List) && depth < SIO_MAX_RANK - 1 && ch->data.function.arg_count > 0 &&
                    (depth + 1) < SIO_MAX_RANK) {
                    stack[++depth] = ch; idx[depth] = 0; continue;
                }
                if (mask[k]) {
                    expr_free(ch);
                    node->data.function.args[idx[depth]] = mval ? expr_copy((Expr*)mval) : sio_missing();
                }
                k++;
                idx[depth]++;
            }
        }
        expr_invalidate_hash(arr);
        return arr;
    }
    dt = (NDType)arr->data.ndarray.dtype;
    n = (int64_t)ndarray_size(arr);
    buf = arr->data.ndarray.data;
    /* A machine number of the buffer's own kind keeps the array packed. */
    if (mval && mval->type == EXPR_REAL && (dt == NDT_FLOAT64 || dt == NDT_FLOAT32) && isfinite(mval->data.real)) {
        for (i = 0; i < n; i++)
            if (mask[i]) {
                if (dt == NDT_FLOAT64) ((double*)buf)[i] = mval->data.real;
                else ((float*)buf)[i] = (float)mval->data.real;
            }
        if (dt == NDT_FLOAT64 || (double)(float)mval->data.real == mval->data.real) return arr;
    }
    if (mval && mval->type == EXPR_INTEGER && dt == NDT_INT64) {
        for (i = 0; i < n; i++) if (mask[i]) ((int64_t*)buf)[i] = mval->data.integer;
        return arr;
    }
    if (!boxed_ok(arr->data.ndarray.rank, arr->data.ndarray.dims)) { expr_free(arr); return sio_failed(); }
    out = build_list(buf, dt, arr->data.ndarray.rank, arr->data.ndarray.dims, 0, &k, mask, mval);
    expr_free(arr);
    return out ? out : sio_failed();
}

/* ============================================================= write views */

static bool is_missing_leaf(const Expr* e)
{
    return is_head(e, SYM_Missing);
}

/* Shape probe of a nested List (rectangular?). Returns false when ragged. */
static bool probe_shape(const Expr* e, int* rank, int64_t* dims)
{
    int r = 0;
    const Expr* cur = e;
    while (is_head(cur, SYM_List) || is_packed_list(cur) || (cur && cur->type == EXPR_NDARRAY)) {
        if (cur->type == EXPR_NDARRAY) {
            int j;
            for (j = 0; j < cur->data.ndarray.rank && r < SIO_MAX_RANK; j++)
                dims[r++] = cur->data.ndarray.dims[j];
            break;
        }
        if (r >= SIO_MAX_RANK) return false;
        dims[r++] = (int64_t)cur->data.function.arg_count;
        if (cur->data.function.arg_count == 0) break;
        cur = cur->data.function.args[0];
    }
    *rank = r;
    return true;
}

/* Walk leaves in row-major order, checking that the nest is rectangular with
 * shape dims. Calls fn on each leaf; stops early when fn returns false. */
typedef bool (*LeafFn)(const Expr* leaf, int64_t k, void* ctx);
static bool walk_leaves(const Expr* e, int rank, const int64_t* dims, int lvl, int64_t* k,
                        LeafFn fn, void* ctx)
{
    size_t i;
    if (lvl == rank) return fn(e, (*k)++, ctx);
    if (e->type == EXPR_NDARRAY) {
        /* a packed row inside a plain list */
        int64_t j, cnt;
        int r = e->data.ndarray.rank, q;
        if (r != rank - lvl) return false;
        for (q = 0; q < r; q++) if (e->data.ndarray.dims[q] != dims[lvl + q]) return false;
        cnt = (int64_t)ndarray_size(e);
        for (j = 0; j < cnt; j++) {
            Expr* leaf = ndarray_element_to_expr(e, (size_t)j);
            bool ok = fn(leaf, (*k)++, ctx);
            expr_free(leaf);
            if (!ok) return false;
        }
        return true;
    }
    if (!is_head(e, SYM_List) || (int64_t)e->data.function.arg_count != dims[lvl]) return false;
    for (i = 0; i < e->data.function.arg_count; i++)
        if (!walk_leaves(e->data.function.args[i], rank, dims, lvl + 1, k, fn, ctx)) return false;
    return true;
}

typedef struct {
    int kind;            /* 0 unknown, 1 int, 2 real, 3 complex, 4 bool, 5 string */
    bool bad;            /* a leaf no kind admits */
    bool allow_missing;
    int64_t nmissing;
    bool mixed_ir;       /* Integer and Real seen: widen to Real */
    bool has_negative;   /* a negative machine Integer seen (rules out kind 6) */
} KindCtx;

/* +1 / -1 when `e` is a real infinity -- the symbol Infinity, -Infinity
 * (Times[-1, Infinity]) or DirectedInfinity[+-1] -- else 0. */
static int infinity_sign(const Expr* e)
{
    if (e->type == EXPR_SYMBOL && e->data.symbol.name == SYM_Infinity) return 1;
    if (is_head(e, SYM_DirectedInfinity) && e->data.function.arg_count == 1 &&
        e->data.function.args[0]->type == EXPR_INTEGER && e->data.function.args[0]->data.integer != 0)
        return e->data.function.args[0]->data.integer > 0 ? 1 : -1;
    if (is_head(e, SYM_Times) && e->data.function.arg_count == 2) {
        const Expr* a = e->data.function.args[0];
        const Expr* b = e->data.function.args[1];
        if (b->type == EXPR_SYMBOL && b->data.symbol.name == SYM_Infinity &&
            ((a->type == EXPR_INTEGER && a->data.integer == -1) || (a->type == EXPR_REAL && a->data.real == -1.0)))
            return -1;
    }
    return 0;
}

/* A machine-precision real held as MPFR: the numeric tower keeps a machine
 * number outside the normal double range (a subnormal) as a 53-bit MPFR, but
 * it is still a double -- the one an imported file gave, or one arithmetic
 * produced -- and is written as one. Only the machine-precision class (at
 * most 53 bits) with a finite double image qualifies: an arbitrary-precision
 * number must be N'd to machine precision first, like an exact one. */
static bool machine_mpfr(const Expr* e, double* out)
{
#ifdef USE_MPFR
    if (e->type == EXPR_MPFR && mpfr_get_prec(e->data.mpfr) <= 53) {
        double d = mpfr_get_d(e->data.mpfr, MPFR_RNDN);
        if (isfinite(d) || mpfr_inf_p(e->data.mpfr)) {
            if (out) *out = d;
            return true;
        }
    }
#else
    (void)e; (void)out;
#endif
    return false;
}

/* A complex infinity -- ComplexInfinity, or an infinity whose direction is
 * not real (DirectedInfinity[I], and the same value as a list may hold it,
 * Times[I, Infinity]) -- and the IEEE parts it is written as: an
 * infinite part (signed) along each axis its direction has a component on,
 * 0 along the other; for ComplexInfinity, which has no direction,
 * (inf, NaN), which reads back as ComplexInfinity. The direction is asked
 * of the evaluator (N[Sign[e]]), only for an expression built on
 * DirectedInfinity. */
static bool complex_infinity(const Expr* e, double* re, double* im)
{
    bool infinite = false;
    size_t i;
    if ((e->type == EXPR_SYMBOL && e->data.symbol.name == SYM_ComplexInfinity) ||
        (is_head(e, SYM_DirectedInfinity) && e->data.function.arg_count == 0)) {
        if (re) { *re = INFINITY; *im = NAN; }
        return true;
    }
    if (is_head(e, SYM_DirectedInfinity) && e->data.function.arg_count == 1) {
        const Expr* d = e->data.function.args[0];
        if (d->type == EXPR_INTEGER || d->type == EXPR_REAL) return false;     /* a real infinity */
        infinite = true;
    } else if (is_head(e, SYM_Times)) {
        for (i = 0; i < e->data.function.arg_count; i++) {
            const Expr* f = e->data.function.args[i];
            if (is_head(f, SYM_DirectedInfinity) ||
                (f->type == EXPR_SYMBOL && f->data.symbol.name == SYM_Infinity)) infinite = true;
        }
    }
    if (!infinite) return false;
    {
        Expr* a = expr_copy((Expr*)e);
        Expr* sg = expr_new_function(expr_new_symbol(SYM_Sign), &a, 1);
        Expr* call = expr_new_function(expr_new_symbol(SYM_N), &sg, 1);
        Expr* n = evaluate(call);
        double dr = 0.0, di = 0.0;
        bool ok = false;
        expr_free(call);
        if (n && is_head(n, SYM_Complex) && n->data.function.arg_count == 2) {
            const Expr* x = n->data.function.args[0];
            const Expr* y = n->data.function.args[1];
            if ((x->type == EXPR_REAL || x->type == EXPR_INTEGER) && (y->type == EXPR_REAL || y->type == EXPR_INTEGER)) {
                dr = x->type == EXPR_REAL ? x->data.real : (double)x->data.integer;
                di = y->type == EXPR_REAL ? y->data.real : (double)y->data.integer;
                ok = di != 0.0;
            }
        }
        if (n) expr_free(n);
        if (!ok) return false;
        if (re) {
            *re = dr > 0 ? INFINITY : dr < 0 ? -INFINITY : 0.0;
            *im = di > 0 ? INFINITY : -INFINITY;
        }
        return true;
    }
}

static bool is_real_leaf(const Expr* e)
{
    return e->type == EXPR_REAL || e->type == EXPR_INTEGER || machine_mpfr(e, NULL);
}

static int leaf_kind(const Expr* e)
{
    if (e->type == EXPR_INTEGER) return 1;
    if (e->type == EXPR_REAL || machine_mpfr(e, NULL)) return 2;
    if (is_head(e, SYM_Complex) && e->data.function.arg_count == 2) {
        const Expr* a = e->data.function.args[0];
        const Expr* b = e->data.function.args[1];
        if (is_real_leaf(a) && is_real_leaf(b)) return 3;
        return 0;
    }
    if (e->type == EXPR_SYMBOL && (e->data.symbol.name == SYM_True || e->data.symbol.name == SYM_False)) return 4;
    if (e->type == EXPR_STRING) return 5;
    /* Non-finite reals written as symbols. */
    if (e->type == EXPR_SYMBOL && (e->data.symbol.name == SYM_Indeterminate)) return 2;
    if (infinity_sign(e) != 0) return 2;
    if (complex_infinity(e, NULL, NULL)) return 3;
    /* an Integer in [2^63, 2^64): only an unsigned 64-bit buffer holds it */
    if (e->type == EXPR_BIGINT && mpz_sgn(e->data.bigint) > 0 && mpz_sizeinbase(e->data.bigint, 2) <= 64) return 6;
    return 0;
}

static bool kind_fn(const Expr* leaf, int64_t k, void* vctx)
{
    KindCtx* c = (KindCtx*)vctx;
    int kd;
    (void)k;
    if (c->allow_missing && is_missing_leaf(leaf)) { c->nmissing++; return true; }
    kd = leaf_kind(leaf);
    if (kd == 0) { c->bad = true; return false; }
    if (kd == 1 && leaf->data.integer < 0) c->has_negative = true;
    if (c->kind == 0) c->kind = kd;
    else if (c->kind != kd) {
        if ((c->kind == 1 && kd == 6) || (c->kind == 6 && kd == 1)) {
            /* machine Integers beside 2^63..2^64-1 values: unsigned 64-bit,
             * which a negative value cannot join */
            if ((kd == 1 && leaf->data.integer < 0) || c->has_negative) { c->bad = true; return false; }
            c->kind = 6;
        }
        else if ((c->kind == 1 && kd == 2) || (c->kind == 2 && kd == 1)) { c->kind = 2; c->mixed_ir = true; }
        else if ((c->kind == 1 || c->kind == 2) && kd == 3) c->kind = 3;
        else if (c->kind == 3 && (kd == 1 || kd == 2)) { /* stays complex */ }
        else { c->bad = true; return false; }
    }
    return true;
}

static double leaf_real(const Expr* e)
{
    double d;
    if (e->type == EXPR_INTEGER) return (double)e->data.integer;
    if (e->type == EXPR_REAL) return e->data.real;
    if (machine_mpfr(e, &d)) return d;
    {
        int sg = infinity_sign(e);
        if (sg) return sg > 0 ? INFINITY : -INFINITY;
    }
    return NAN;   /* Indeterminate */
}

typedef struct {
    int kind;
    void* buf;
    const char** strs;
    uint8_t* missing;
} FillCtx;

static bool fill_fn(const Expr* leaf, int64_t k, void* vctx)
{
    FillCtx* c = (FillCtx*)vctx;
    if (is_missing_leaf(leaf)) {
        c->missing[k] = 1;
        switch (c->kind) {
        case 1: ((int64_t*)c->buf)[k] = 0; break;
        case 2: ((double*)c->buf)[k] = NAN; break;
        case 3: ((double*)c->buf)[2 * k] = NAN; ((double*)c->buf)[2 * k + 1] = 0; break;
        case 4: ((uint8_t*)c->buf)[k] = 0; break;
        case 5: c->strs[k] = ""; break;
        case 6: ((uint64_t*)c->buf)[k] = 0; break;
        }
        return true;
    }
    switch (c->kind) {
    case 1: ((int64_t*)c->buf)[k] = leaf->data.integer; break;
    case 2: ((double*)c->buf)[k] = leaf_real(leaf); break;
    case 3:
        if (complex_infinity(leaf, &((double*)c->buf)[2 * k], &((double*)c->buf)[2 * k + 1])) break;
        if (is_head(leaf, SYM_Complex)) {
            ((double*)c->buf)[2 * k] = leaf_real(leaf->data.function.args[0]);
            ((double*)c->buf)[2 * k + 1] = leaf_real(leaf->data.function.args[1]);
        } else {
            ((double*)c->buf)[2 * k] = leaf_real(leaf);
            ((double*)c->buf)[2 * k + 1] = 0.0;
        }
        break;
    case 4: ((uint8_t*)c->buf)[k] = leaf->data.symbol.name == SYM_True; break;
    case 5: c->strs[k] = leaf->data.string; break;
    case 6: {
        uint64_t u = 0;
        if (leaf->type == EXPR_INTEGER) u = (uint64_t)leaf->data.integer;
        else {
            /* exactly: two 32-bit limbs through the GMP integer API */
            mpz_t q;
            mpz_init(q);
            mpz_tdiv_q_2exp(q, leaf->data.bigint, 32);
            u = ((uint64_t)mpz_get_ui(q) << 32) | (uint64_t)(mpz_get_ui(leaf->data.bigint) & 0xffffffffUL);
            mpz_clear(q);
        }
        ((uint64_t*)c->buf)[k] = u;
        break;
    }
    }
    return true;
}

/* Every List of an empty array has the probed length at its level. */
static bool empty_rectangular(const Expr* e, int rank, const int64_t* dims, int lvl)
{
    size_t i;
    if (lvl >= rank) return true;
    if (!is_head(e, SYM_List) || (int64_t)e->data.function.arg_count != dims[lvl]) return false;
    for (i = 0; i < e->data.function.arg_count; i++)
        if (!empty_rectangular(e->data.function.args[i], rank, dims, lvl + 1)) return false;
    return true;
}

bool sio_view_of(const Expr* e, const char* what, bool allow_missing, SioView* v)
{
    int rank = 0;
    int64_t dims[SIO_MAX_RANK];
    int64_t n, k = 0;
    KindCtx kc;
    bool nomem;
    memset(v, 0, sizeof *v);

    /* A packed list or NDArray: borrow its buffer. */
    if (e->type == EXPR_NDARRAY) {
        int i;
        v->rank = e->data.ndarray.rank;
        if (v->rank > SIO_MAX_RANK) {
            mth_message("Export", "ragged", "Cannot export %s: rank %d exceeds the maximum %d.", what, v->rank, SIO_MAX_RANK);
            return false;
        }
        for (i = 0; i < v->rank; i++) v->dims[i] = e->data.ndarray.dims[i];
        v->count = (int64_t)ndarray_size(e);
        v->dtype = (NDType)e->data.ndarray.dtype;
        v->type = sio_type_of_dtype(v->dtype);
        v->data = e->data.ndarray.data;
        return true;
    }
    /* A scalar. */
    if (!is_head(e, SYM_List)) {
        rank = 0;
    } else if (!probe_shape(e, &rank, dims)) {
        mth_message("Export", "ragged", "Cannot export %s: the data is not a rectangular array.", what);
        return false;
    }
    n = sio_count(rank, dims);
    if (n < 0) {
        mth_message("Export", "ragged", "Cannot export %s: the array is too large.", what);
        return false;
    }
    v->rank = rank;
    memcpy(v->dims, dims, sizeof(int64_t) * (size_t)rank);
    v->count = n;
    if (n == 0) {
        /* The shape probe follows the first element at each level and stops
         * at the first empty one, and with no leaves the walk below never
         * runs: {{}, {1, 2}} was written as an empty {2, 0} array. */
        if (rank > 0 && !empty_rectangular(e, rank, dims, 0)) {
            mth_message("Export", "ragged", "Cannot export %s: the data is not a rectangular array.", what);
            return false;
        }
        v->type = SIO_F64; v->dtype = NDT_FLOAT64; v->data = NULL;
        return true;
    }

    /* Fast path: a plain List that packs (no Missing, no strings). */
    if (rank > 0 && !allow_missing) {
        Expr* packed = pack_force(expr_copy((Expr*)e), false, NDT_FLOAT64);
        if (packed && packed->type != EXPR_NDARRAY) {
            /* mixed Integer/Real: the machine contagion pack */
            packed = pack_force_machine(packed);
        }
        if (packed && packed->type == EXPR_NDARRAY && packed->data.ndarray.rank == rank) {
            v->owner = packed;
            v->dtype = (NDType)packed->data.ndarray.dtype;
            v->type = sio_type_of_dtype(v->dtype);
            v->data = packed->data.ndarray.data;
            return true;
        }
        if (packed) expr_free(packed);
    }

    /* General path: classify leaves, then fill a fresh buffer. */
    memset(&kc, 0, sizeof kc);
    kc.allow_missing = allow_missing;
    if (rank == 0) kind_fn(e, 0, &kc);
    else if (!walk_leaves(e, rank, dims, 0, &k, kind_fn, &kc) && !kc.bad) {
        mth_message("Export", "ragged", "Cannot export %s: the data is not a rectangular array.", what);
        return false;
    }
    if (kc.bad) {
        mth_message("Export", "nonnum",
                    "Cannot export %s: the data must be machine numbers, Booleans or strings of one kind (apply N to exact or symbolic values).",
                    what);
        return false;
    }
    if (kc.kind == 0) kc.kind = 2;          /* all Missing */
    {
        FillCtx fc;
        size_t es = kc.kind == 1 || kc.kind == 2 || kc.kind == 6 ? 8 : kc.kind == 3 ? 16 : kc.kind == 4 ? 1 : sizeof(char*);
        memset(&fc, 0, sizeof fc);
        fc.kind = kc.kind;
        if (kc.kind == 5) {
            fc.strs = (const char**)sio_buf_alloc(n, sizeof(char*), &nomem);
            if (!fc.strs) return false;
        } else {
            fc.buf = sio_buf_alloc(n, es, &nomem);
            if (!fc.buf) return false;
        }
        if (kc.nmissing > 0) {
            fc.missing = (uint8_t*)calloc((size_t)n, 1);
            if (!fc.missing) { free(fc.buf); free((void*)fc.strs); return false; }
        }
        k = 0;
        if (rank == 0) fill_fn(e, 0, &fc);
        else walk_leaves(e, rank, dims, 0, &k, fill_fn, &fc);
        v->missing = fc.missing;
        v->nmissing = kc.nmissing;
        if (kc.kind == 5) {
            v->type = SIO_STRING;
            v->strs = fc.strs;
        } else {
            /* kind 6 (unsigned 64-bit) is held in an int64-sized node, its
             * bits unsigned: v->type says SIO_U64, which every writer reads */
            NDType dt = kc.kind == 1 || kc.kind == 6 ? NDT_INT64 : kc.kind == 2 ? NDT_FLOAT64 : kc.kind == 3 ? NDT_COMPLEX64 : NDT_BOOL;
            int64_t one = 1;
            /* Own the buffer through a node so sio_view_free has one path. */
            v->owner = expr_new_ndarray_raw(rank > 0 ? rank : 1, rank > 0 ? dims : &one, fc.buf, dt);
            if (!v->owner) { free(fc.buf); free(fc.missing); v->missing = NULL; return false; }
            v->dtype = dt;
            v->type = kc.kind == 6 ? SIO_U64 : sio_type_of_dtype(dt);
            v->data = fc.buf;
        }
    }
    return true;
}

void sio_view_free(SioView* v)
{
    if (v->owner) expr_free(v->owner);
    free((void*)v->strs);
    free(v->missing);
    memset(v, 0, sizeof *v);
}

/* Range of an integer file type. */
static void int_range(SioType t, int64_t* lo, uint64_t* hi)
{
    switch (t) {
    case SIO_I8:  *lo = INT8_MIN;  *hi = INT8_MAX; break;
    case SIO_I16: *lo = INT16_MIN; *hi = INT16_MAX; break;
    case SIO_I32: *lo = INT32_MIN; *hi = INT32_MAX; break;
    case SIO_I64: *lo = INT64_MIN; *hi = INT64_MAX; break;
    case SIO_U8:  *lo = 0; *hi = UINT8_MAX; break;
    case SIO_U16: *lo = 0; *hi = UINT16_MAX; break;
    case SIO_U32: *lo = 0; *hi = UINT32_MAX; break;
    case SIO_U64: *lo = 0; *hi = UINT64_MAX; break;
    default: *lo = 0; *hi = 0; break;
    }
}

/* Parallel narrowing kernels for sio_convert_for_write. */
typedef struct { const int64_t* src; void* dst; SioType t; int64_t lo; uint64_t hi; } NarrowCtx;

static bool narrow_chunk(void* vctx, size_t lo, size_t hi)
{
    NarrowCtx* c = (NarrowCtx*)vctx;
    const int64_t* s = c->src;
    size_t i;
    int64_t mn = INT64_MAX, mx = INT64_MIN;
    for (i = lo; i < hi; i++) { if (s[i] < mn) mn = s[i]; if (s[i] > mx) mx = s[i]; }
    if (hi > lo && (mn < c->lo || (mx > 0 && (uint64_t)mx > c->hi))) return false;
    switch (c->t) {
    case SIO_I8:  for (i = lo; i < hi; i++) ((int8_t*)c->dst)[i] = (int8_t)s[i]; break;
    case SIO_I16: for (i = lo; i < hi; i++) ((int16_t*)c->dst)[i] = (int16_t)s[i]; break;
    case SIO_I32: for (i = lo; i < hi; i++) ((int32_t*)c->dst)[i] = (int32_t)s[i]; break;
    case SIO_U8:  for (i = lo; i < hi; i++) ((uint8_t*)c->dst)[i] = (uint8_t)s[i]; break;
    case SIO_U16: for (i = lo; i < hi; i++) ((uint16_t*)c->dst)[i] = (uint16_t)s[i]; break;
    case SIO_U32: for (i = lo; i < hi; i++) ((uint32_t*)c->dst)[i] = (uint32_t)s[i]; break;
    case SIO_U64: for (i = lo; i < hi; i++) ((uint64_t*)c->dst)[i] = (uint64_t)s[i]; break;
    default: memcpy((int64_t*)c->dst + lo, s + lo, (hi - lo) * 8); break;
    }
    return true;
}

typedef struct { const void* src; SioType st; void* dst; SioType t; } RealCtx;

/* Narrowing to single precision rounds -- that is what asking for Real32
 * means -- but a finite double at or past the rounding threshold of FLT_MAX
 * (2^128 - 2^103: the midpoint between FLT_MAX and 2^128, which ties to the
 * even 2^128) has no float: the conversion would be Infinity, a different
 * number, and in C it is undefined. Range-checked like an integer narrowing.
 * NaN and the infinities convert to themselves. */
#define SIO_F32_OVERFLOW 340282356779733661637539395458142568448.0   /* 2^128 - 2^103 */

static bool f32_fits(double x)
{
    return !(x >= SIO_F32_OVERFLOW || x <= -SIO_F32_OVERFLOW) || isinf(x);
}

static bool real_chunk(void* vctx, size_t lo, size_t hi)
{
    RealCtx* c = (RealCtx*)vctx;
    size_t i;
    for (i = lo; i < hi; i++) {
        double x = c->st == SIO_I64 ? (double)((const int64_t*)c->src)[i]
                 : c->st == SIO_F64 ? ((const double*)c->src)[i] : (double)((const float*)c->src)[i];
        if (c->t == SIO_F32) {
            if (!f32_fits(x)) return false;
            ((float*)c->dst)[i] = (float)x;
        }
        else ((double*)c->dst)[i] = x;
    }
    return true;
}

/* Export::range for a double with no single-precision value; returns NULL. */
static void* f32_range_fail(void* out, const SioView* v, SioType t, const char* what)
{
    int64_t i;
    double bad = 0.0;
    for (i = 0; i < v->count; i++) {
        double re, im = 0.0;
        if (v->type == SIO_F64) re = ((const double*)v->data)[i];
        else ndt_get(v->data, (size_t)i, v->dtype, &re, &im);
        if (!f32_fits(re)) { bad = re; break; }
        if (!f32_fits(im)) { bad = im; break; }
    }
    free(out);
    {
        char num[SIO_DOUBLE_BUFSZ];
        sio_format_double(bad, num);
        mth_message("Export", "range", "Cannot write %s as %s: the value %s is outside the single-precision range.",
                    what, sio_type_name(t), num);
    }
    return NULL;
}

bool sio_int_range_ok(const SioView* v, SioType t, const char* what)
{
    int64_t lo, i, n = v->count;
    uint64_t hi;
    const int64_t* s = (const int64_t*)v->data;
    int64_t mn = INT64_MAX, mx = INT64_MIN;
    if (v->type == SIO_U64) {
        if (t == SIO_U64) return true;
        mth_message("Export", "range", "Cannot write %s as %s: it holds integers of 2^63 or more.", what, sio_type_name(t));
        return false;
    }
    if (v->type != SIO_I64) {
        mth_message("Export", "dtype", "Cannot write %s, which is not integer data, as %s.", what, sio_type_name(t));
        return false;
    }
    int_range(t, &lo, &hi);
    /* min / max first (a vectorisable pass), the offending value only on failure */
    for (i = 0; i < n; i++) { if (s[i] < mn) mn = s[i]; if (s[i] > mx) mx = s[i]; }
    if (n > 0 && (mn < lo || (mx > 0 && (uint64_t)mx > hi))) {
        int64_t bad = mn < lo ? mn : mx;
        mth_message("Export", "range", "Cannot write %s as %s: the value %lld is out of range.",
                    what, sio_type_name(t), (long long)bad);
        return false;
    }
    return true;
}

void* sio_convert_for_write(const SioView* v, SioType t, const char* what, bool* same)
{
    int64_t n = v->count, i;
    bool nomem;
    void* out;
    *same = false;
    if (t == v->type) { *same = true; return NULL; }
    if (v->type == SIO_U64) {
        mth_message("Export", "range", "Cannot write %s as %s: it holds integers of 2^63 or more, which only "
                    "\"UnsignedInteger64\" can hold.", what, sio_type_name(t));
        return NULL;
    }
    if (v->type == SIO_STRING || t == SIO_STRING || t == SIO_NONE || t == SIO_F16) {
        mth_message("Export", "dtype", "Cannot write %s as %s.", what, sio_type_name(t));
        return NULL;
    }
    if (sio_type_is_int(t)) {
        int64_t lo; uint64_t hi;
        const int64_t* s;
        if (v->type != SIO_I64) {
            mth_message("Export", "dtype", "Cannot write %s, which is not integer data, as %s.", what, sio_type_name(t));
            return NULL;
        }
        s = (const int64_t*)v->data;
        if (v->type == SIO_U64) {
            mth_message("Export", "range", "Cannot write %s as %s: it holds integers of 2^63 or more.", what, sio_type_name(t));
            return NULL;
        }
        /* One parallel pass converts and range-checks together; on a value
         * out of range the buffer is discarded and the offender reported. */
        int_range(t, &lo, &hi);
        out = sio_buf_alloc(n, sio_type_size(t), &nomem);
        if (!out) return NULL;
        {
            NarrowCtx c;
            c.src = s; c.dst = out; c.t = t; c.lo = lo; c.hi = hi;
            if (!nd_parallel_for_grain((size_t)n, 65536, narrow_chunk, &c)) {
                free(out);
                (void)sio_int_range_ok(v, t, what);      /* emits Export::range */
                return NULL;
            }
        }
        return out;
    }
    if (t == SIO_BOOL) {
        mth_message("Export", "dtype", "Cannot write %s as Boolean data.", what);
        return NULL;
    }
    if (sio_type_is_real(t)) {
        if (sio_type_is_complex(v->type) || v->type == SIO_BOOL) {
            mth_message("Export", "dtype", "Cannot write %s as %s.", what, sio_type_name(t));
            return NULL;
        }
        out = sio_buf_alloc(n, sio_type_size(t), &nomem);
        if (!out) return NULL;
        if (v->type == SIO_I64 || v->type == SIO_F64 || v->type == SIO_F32) {
            RealCtx c;
            c.src = v->data; c.st = v->type; c.dst = out; c.t = t;
            if (!nd_parallel_for((size_t)n, real_chunk, &c)) return f32_range_fail(out, v, t, what);
            return out;
        }
        for (i = 0; i < n; i++) {
            double re, im;
            ndt_get(v->data, (size_t)i, v->dtype, &re, &im);
            if (t == SIO_F32) {
                if (!f32_fits(re)) return f32_range_fail(out, v, t, what);
                ((float*)out)[i] = (float)re;
            }
            else ((double*)out)[i] = re;
        }
        return out;
    }
    /* complex target */
    if (v->type == SIO_BOOL) {
        mth_message("Export", "dtype", "Cannot write %s as %s.", what, sio_type_name(t));
        return NULL;
    }
    out = sio_buf_alloc(n, sio_type_size(t), &nomem);
    if (!out) return NULL;
    for (i = 0; i < n; i++) {
        double re, im = 0.0;
        if (v->type == SIO_I64) re = (double)((const int64_t*)v->data)[i];
        else ndt_get(v->data, (size_t)i, v->dtype, &re, &im);
        if (t == SIO_C64 && (!f32_fits(re) || !f32_fits(im))) return f32_range_fail(out, v, t, what);
        if (t == SIO_C64) { ((float*)out)[2 * i] = (float)re; ((float*)out)[2 * i + 1] = (float)im; }
        else { ((double*)out)[2 * i] = re; ((double*)out)[2 * i + 1] = im; }
    }
    return out;
}

bool sio_chunks_ok(const Expr* chunks, int rank, const char* what)
{
    size_t i;
    if (!chunks || (chunks->type == EXPR_SYMBOL && chunks->data.symbol.name == SYM_Automatic)) return true;
    if (is_head(chunks, SYM_List) && (int)chunks->data.function.arg_count == rank) {
        for (i = 0; i < chunks->data.function.arg_count; i++) {
            const Expr* c = chunks->data.function.args[i];
            if (c->type != EXPR_INTEGER || c->data.integer < 1) break;
        }
        if (i == chunks->data.function.arg_count) return true;
    }
    mth_message("Export", "optx", "\"ChunkDimensions\" for %s should be Automatic or a list of %d positive integers.",
                what, rank);
    return false;
}

/* =============================================================== part specs */

static bool int_of(const Expr* e, int64_t* out)
{
    if (e && e->type == EXPR_INTEGER) { *out = e->data.integer; return true; }
    return false;
}

static bool sel_parse(const Expr* e, SioSel* s)
{
    memset(s, 0, sizeof *s);
    if (e->type == EXPR_SYMBOL && e->data.symbol.name == SYM_All) { s->kind = SIO_SEL_ALL; return true; }
    if (int_of(e, &s->a)) { s->kind = SIO_SEL_INDEX; return s->a != 0; }
    if (is_head(e, SYM_Span) && (e->data.function.arg_count == 2 || e->data.function.arg_count == 3)) {
        const Expr* a = e->data.function.args[0];
        const Expr* b = e->data.function.args[1];
        s->kind = SIO_SEL_RANGE;
        s->step = 1;
        if (!int_of(a, &s->a)) { if (a->type == EXPR_SYMBOL && a->data.symbol.name == SYM_All) s->a = 1; else return false; }
        if (!int_of(b, &s->b)) { if (b->type == EXPR_SYMBOL && b->data.symbol.name == SYM_All) s->b = -1; else return false; }
        if (e->data.function.arg_count == 3 && !int_of(e->data.function.args[2], &s->step)) return false;
        return s->a != 0 && s->b != 0 && s->step >= 1;
    }
    if (is_packed_list(e) && e->data.ndarray.rank == 1 && e->data.ndarray.dtype == NDT_INT64) {
        int64_t n = e->data.ndarray.dims[0];
        s->kind = SIO_SEL_LIST;
        s->list = (int64_t*)malloc((size_t)n * sizeof(int64_t));
        if (!s->list) return false;
        memcpy(s->list, e->data.ndarray.data, (size_t)n * sizeof(int64_t));
        s->n = n;
        return true;
    }
    if (is_head(e, SYM_List) && e->data.function.arg_count > 0) {
        size_t i, n = e->data.function.arg_count;
        s->kind = SIO_SEL_LIST;
        s->list = (int64_t*)malloc(n * sizeof(int64_t));
        if (!s->list) return false;
        s->n = (int64_t)n;
        for (i = 0; i < n; i++)
            if (!int_of(e->data.function.args[i], &s->list[i]) || s->list[i] == 0) {
                free(s->list); s->list = NULL; return false;
            }
        return true;
    }
    return false;
}

bool sio_slab_parse(Expr* const* args, size_t n, SioSlab* slab)
{
    size_t i;
    memset(slab, 0, sizeof *slab);
    if (n > SIO_MAX_RANK) return false;
    for (i = 0; i < n; i++)
        if (!sel_parse(args[i], &slab->sel[i])) { sio_slab_free(slab); return false; }
    slab->nsel = (int)n;
    return true;
}

void sio_slab_free(SioSlab* slab)
{
    int i;
    for (i = 0; i < SIO_MAX_RANK; i++) { free(slab->sel[i].list); slab->sel[i].list = NULL; }
}

/* 1-based (negatives from the end) -> 0-based; -1 when out of range. */
static int64_t norm_index(int64_t i, int64_t len)
{
    if (i > 0 && i <= len) return i - 1;
    if (i < 0 && i >= -len) return len + i;     /* not -i: INT64_MIN has no negation */
    return -1;
}

bool sio_slab_resolve(SioSlab* slab, int rank, const int64_t* dims, int64_t* out_dims, int* out_rank)
{
    int ax, r = 0;
    if (slab->nsel > rank) {
        mth_message("Import", "hslab", "The part specification has %d axes, but the dataset has rank %d.",
                    slab->nsel, rank);
        return false;
    }
    for (ax = 0; ax < rank; ax++) {
        SioSel* s = &slab->sel[ax];
        int64_t len = dims[ax];
        if (ax >= slab->nsel) s->kind = SIO_SEL_ALL;
        switch (s->kind) {
        case SIO_SEL_ALL:
            s->start = 0; s->count = len; s->stride = 1;
            out_dims[r++] = len;
            break;
        case SIO_SEL_INDEX: {
            int64_t i = norm_index(s->a, len);
            if (i < 0) goto bad;
            s->start = i; s->count = 1; s->stride = 1;
            break;
        }
        case SIO_SEL_RANGE: {
            int64_t a = norm_index(s->a, len);
            int64_t b = s->b == -1 && len > 0 ? len - 1 : norm_index(s->b, len);
            if (a < 0 || b < 0) {
                /* an empty range a;;a-1 is allowed */
                if (len >= 0 && s->a > 0 && s->b == s->a - 1 && s->a <= len + 1) {
                    s->start = 0; s->count = 0; s->stride = 1; out_dims[r++] = 0; break;
                }
                goto bad;
            }
            s->start = a; s->stride = s->step;
            s->count = b >= a ? (b - a) / s->step + 1 : 0;
            out_dims[r++] = s->count;
            break;
        }
        case SIO_SEL_LIST: {
            int64_t i, mn = INT64_MAX, mx = -1;
            for (i = 0; i < s->n; i++) {
                int64_t j = norm_index(s->list[i], len);
                if (j < 0) goto bad;
                s->list[i] = j;          /* now 0-based */
                if (j < mn) mn = j;
                if (j > mx) mx = j;
            }
            s->start = mn; s->count = mx - mn + 1; s->stride = 1;
            out_dims[r++] = s->n;
            break;
        }
        }
        continue;
    bad:
        mth_message("Import", "hslab", "The part specification for axis %d is out of range for length %lld.",
                    ax + 1, (long long)len);
        return false;
    }
    *out_rank = r;
    return true;
}

bool sio_slab_is_regular(const SioSlab* slab, int rank)
{
    int ax;
    for (ax = 0; ax < rank && ax < slab->nsel; ax++)
        if (slab->sel[ax].kind == SIO_SEL_LIST) return false;
    return true;
}

void sio_slab_gather(const SioSlab* slab, int rank, const int64_t* box_dims,
                     const void* box, void* out, size_t esz)
{
    /* Output index tuple iterates over the selected positions per axis; the
     * box holds axes as read (LIST axes: their bounding range, others: the
     * selected elements already). */
    int64_t idx[SIO_MAX_RANK];
    int64_t cnt[SIO_MAX_RANK];
    int64_t bstride[SIO_MAX_RANK];
    int64_t total = 1, k;
    int ax;
    for (ax = rank - 1; ax >= 0; ax--) {
        bstride[ax] = ax == rank - 1 ? 1 : bstride[ax + 1] * box_dims[ax + 1];
    }
    for (ax = 0; ax < rank; ax++) {
        const SioSel* s = &slab->sel[ax];
        cnt[ax] = s->kind == SIO_SEL_LIST && ax < slab->nsel ? s->n : box_dims[ax];
        total *= cnt[ax];
        idx[ax] = 0;
    }
    for (k = 0; k < total; k++) {
        int64_t off = 0;
        for (ax = 0; ax < rank; ax++) {
            const SioSel* s = &slab->sel[ax];
            int64_t p = (s->kind == SIO_SEL_LIST && ax < slab->nsel) ? s->list[idx[ax]] - s->start : idx[ax];
            off += p * bstride[ax];
        }
        memcpy((char*)out + (size_t)k * esz, (const char*)box + (size_t)off * esz, esz);
        for (ax = rank - 1; ax >= 0; ax--) {
            if (++idx[ax] < cnt[ax]) break;
            idx[ax] = 0;
        }
    }
}

/* ===================================================================== init */

void sciio_init(void)
{
    sio_hdf5_global_init();
}

/* ============================================================ export specs */

bool sio_rules(const Expr* e, Expr* const** rules, size_t* n)
{
    size_t i;
    if (!e) return false;
    if (!(is_head(e, SYM_List) || is_head(e, SYM_Association))) return false;
    for (i = 0; i < e->data.function.arg_count; i++)
        if (!is_rule(e->data.function.args[i])) return false;
    *rules = e->data.function.args;
    *n = e->data.function.arg_count;
    return true;
}

const char* sio_key_string(const Expr* rule)
{
    return opt_name(rule->data.function.args[0]);
}

static bool spec_add_dset(SioExportSpec* sp, const char* name, const Expr* data)
{
    SioDsetSpec* d;
    SioDsetSpec* grown = (SioDsetSpec*)realloc(sp->dsets, (sp->ndsets + 1) * sizeof *sp->dsets);
    if (!grown) return false;
    sp->dsets = grown;
    d = &sp->dsets[sp->ndsets];
    memset(d, 0, sizeof *d);
    d->path = sio_full_path(name);
    if (!d->path) return false;
    d->data = data;
    sp->ndsets++;
    return true;
}

static SioDsetSpec* spec_find(SioExportSpec* sp, const char* name)
{
    size_t i;
    char* full = sio_full_path(name);
    SioDsetSpec* hit = NULL;
    if (!full) return NULL;
    for (i = 0; i < sp->ndsets; i++)
        if (strcmp(sp->dsets[i].path, full) == 0) { hit = &sp->dsets[i]; break; }
    free(full);
    return hit;
}

/* A rule list / Association of dataset name -> data. */
static bool spec_dsets_from_rules(SioExportSpec* sp, const Expr* e)
{
    Expr* const* r;
    size_t n, i;
    bool lone = is_rule(e);
    if (!lone && !sio_rules(e, &r, &n)) return false;
    if (lone) { r = (Expr* const*)&e; n = 1; }
    for (i = 0; i < n; i++) {
        const char* k = sio_key_string(r[i]);
        if (!k) return false;
        if (!spec_add_dset(sp, k, r[i]->data.function.args[1])) return false;
    }
    return true;
}

/* path -> value assignments ("DataFormat" -> {"/x" -> "Real32"}) or a single
 * value for every dataset. which: 0 type, 1 encoding, 2 chunks, 3 dimnames. */
static bool spec_apply_per(SioExportSpec* sp, const Expr* v, int which, const char* what)
{
    Expr* const* r;
    size_t n, i;
    bool per = false;
    if (is_rule(v) || sio_rules(v, &r, &n)) {
        if (is_rule(v)) { r = (Expr* const*)&v; n = 1; }
        per = n > 0;
        /* {"lat", "lon"} under DimensionNames is a list of strings, not rules */
    }
    if (!per) {
        for (i = 0; i < sp->ndsets; i++) {
            SioDsetSpec* d = &sp->dsets[i];
            if (which == 0) {
                const char* s = v->type == EXPR_STRING ? v->data.string : NULL;
                d->type = sio_type_from_name(s);
                if (d->type == SIO_NONE) goto badtype;
            } else if (which == 1) d->encoding = v;
            else if (which == 2) d->chunks = v;
            else d->dimnames = v;
        }
        return true;
    }
    for (i = 0; i < n; i++) {
        const char* k = sio_key_string(r[i]);
        const Expr* val = r[i]->data.function.args[1];
        SioDsetSpec* d = k ? spec_find(sp, k) : NULL;
        if (!d) {
            mth_message("Export", "noset", "%s refers to %s, which is not among the exported datasets.",
                        what, k ? k : "a non-string key");
            return false;
        }
        if (which == 0) {
            d->type = sio_type_from_name(val->type == EXPR_STRING ? val->data.string : NULL);
            if (d->type == SIO_NONE) { v = val; goto badtype; }
        } else if (which == 1) d->encoding = val;
        else if (which == 2) d->chunks = val;
        else d->dimnames = val;
    }
    return true;
badtype:
    mth_message("Export", "dtype", "%s is not a known data format (use \"Integer8\" ... \"Integer64\", "
                "\"UnsignedInteger8\" ... \"UnsignedInteger64\", \"Real32\", \"Real64\", \"ComplexReal32\", "
                "\"ComplexReal64\", \"Boolean\" or \"String\").",
                v->type == EXPR_STRING ? v->data.string : "The value");
    return false;
}

static bool spec_add_attrs(SioExportSpec* sp, const Expr* v)
{
    Expr* const* r;
    size_t n, i;
    if (!sio_rules(v, &r, &n)) {
        if (!is_rule(v)) return false;
        r = (Expr* const*)&v; n = 1;
    }
    for (i = 0; i < n; i++) {
        const char* k = sio_key_string(r[i]);
        SioAttrSpec* grown;
        if (!k) return false;
        grown = (SioAttrSpec*)realloc(sp->attrs, (sp->nattrs + 1) * sizeof *sp->attrs);
        if (!grown) return false;
        sp->attrs = grown;
        /* "Global" is accepted for the root, as netCDF users write it. */
        sp->attrs[sp->nattrs].path = sio_full_path(strcmp(k, "Global") == 0 ? "/" : k);
        sp->attrs[sp->nattrs].attrs = r[i]->data.function.args[1];
        sp->nattrs++;
    }
    return true;
}

static bool is_known_rules_key(const char* k)
{
    return strcmp(k, "Datasets") == 0 || strcmp(k, "Attributes") == 0 || strcmp(k, "DataFormat") == 0 ||
           strcmp(k, "DataEncoding") == 0 || strcmp(k, "ChunkDimensions") == 0 ||
           strcmp(k, "DimensionNames") == 0 || strcmp(k, "Data") == 0;
}

bool sio_export_spec_parse(const SioRequest* rq, SioExportSpec* sp)
{
    const Expr* data = rq->data;
    const Expr* v;
    Expr* const* r;
    size_t n, i;
    bool rules_form = false;
    const char* s;
    int64_t lvl;
    memset(sp, 0, sizeof *sp);

    if (rq->elem && strcmp(rq->elem, "Rules") == 0) rules_form = true;
    else if (!rq->elem && (is_head(data, SYM_List) || is_head(data, SYM_Association)) &&
             sio_rules(data, &r, &n) && n > 0) {
        /* A rule list whose keys are all element names is the Rules form. */
        bool all = true;
        for (i = 0; i < n; i++) {
            const char* k = sio_key_string(r[i]);
            if (!k || !is_known_rules_key(k)) { all = false; break; }
        }
        rules_form = all;
    }

    if (rules_form) {
        const Expr* dsets = NULL;
        if (!sio_rules(data, &r, &n) && !is_rule(data)) goto badform;
        if (is_rule(data)) { r = (Expr* const*)&data; n = 1; }
        for (i = 0; i < n; i++) {
            const char* k = sio_key_string(r[i]);
            if (k && (strcmp(k, "Datasets") == 0 || strcmp(k, "Data") == 0)) dsets = r[i]->data.function.args[1];
        }
        if (!dsets) goto badform;
        if (!spec_dsets_from_rules(sp, dsets)) {
            /* "Datasets" -> array: one unnamed dataset */
            sio_export_spec_free(sp);
            memset(sp, 0, sizeof *sp);
            if (!spec_add_dset(sp, "/Dataset1", dsets)) goto nomem;
        }
        for (i = 0; i < n; i++) {
            const char* k = sio_key_string(r[i]);
            const Expr* val = r[i]->data.function.args[1];
            if (!k) goto badform;
            if (strcmp(k, "Attributes") == 0) { if (!spec_add_attrs(sp, val)) goto badform; }
            else if (strcmp(k, "DataFormat") == 0) { if (!spec_apply_per(sp, val, 0, "DataFormat")) goto fail; }
            else if (strcmp(k, "DataEncoding") == 0) { if (!spec_apply_per(sp, val, 1, "DataEncoding")) goto fail; }
            else if (strcmp(k, "ChunkDimensions") == 0) { if (!spec_apply_per(sp, val, 2, "ChunkDimensions")) goto fail; }
            else if (strcmp(k, "DimensionNames") == 0) { if (!spec_apply_per(sp, val, 3, "DimensionNames")) goto fail; }
        }
    } else if (!rq->elem || strcmp(rq->elem, "Datasets") == 0 || strcmp(rq->elem, "Data") == 0) {
        bool named = is_rule(data) ||
                     ((is_head(data, SYM_List) || is_head(data, SYM_Association)) && sio_rules(data, &r, &n) && n > 0);
        if (named) { if (!spec_dsets_from_rules(sp, data)) goto badform; }
        else if (rq->elem && strcmp(rq->elem, "Datasets") == 0 && is_head(data, SYM_Association)) {
            /* empty association: nothing to write */
        } else if (!spec_add_dset(sp, "/Dataset1", data)) goto nomem;
    } else {
        mth_message("Export", "noelem", "The Export element \"%s\" is not supported for %s.",
                    rq->elem, sio_format_name(rq->fmt));
        return false;
    }

    /* Options applying to every dataset (per-dataset rules above win when
     * both are given: options are applied first only where unset). */
    v = sio_opt(rq, "DataFormat");
    if (v) {
        SioType t = sio_type_from_name(v->type == EXPR_STRING ? v->data.string : NULL);
        if (t == SIO_NONE) {
            mth_message("Export", "dtype", "%s is not a known data format.",
                        v->type == EXPR_STRING ? v->data.string : "The DataFormat value");
            goto fail;
        }
        for (i = 0; i < sp->ndsets; i++) if (sp->dsets[i].type == SIO_NONE) sp->dsets[i].type = t;
    }
    v = sio_opt(rq, "DataEncoding");
    if (v) for (i = 0; i < sp->ndsets; i++) if (!sp->dsets[i].encoding) sp->dsets[i].encoding = v;
    v = sio_opt(rq, "ChunkDimensions");
    if (v) for (i = 0; i < sp->ndsets; i++) if (!sp->dsets[i].chunks) sp->dsets[i].chunks = v;
    v = sio_opt(rq, "DimensionNames");
    if (v && !spec_apply_per(sp, v, 3, "DimensionNames")) goto fail;
    v = sio_opt(rq, "Attributes");
    if (v && !spec_add_attrs(sp, v)) goto badform;
    if (sio_opt(rq, "CompressionLevel")) {
        if (!sio_opt_int(rq, "CompressionLevel", &lvl) || lvl < 0 || lvl > 9) {
            mth_message("Export", "optx", "CompressionLevel must be an integer from 0 to 9.");
            goto fail;
        }
        sp->compression = (int)lvl;
    }
    if (sio_opt_string(rq, "OverwriteTarget", &s) && strcmp(s, "Append") == 0) sp->append = true;
    return true;

badform:
    mth_message("Export", "form", "The data to export to %s must be an array, a list or Association of "
                "dataset name -> array, or the \"Rules\" form {\"Datasets\" -> ..., \"Attributes\" -> ...}.",
                sio_format_name(rq->fmt));
    goto fail;
nomem:
    mth_message("General", "nomem", "Out of memory.");
fail:
    sio_export_spec_free(sp);
    return false;
}

void sio_export_spec_free(SioExportSpec* sp)
{
    size_t i;
    for (i = 0; i < sp->ndsets; i++) free(sp->dsets[i].path);
    for (i = 0; i < sp->nattrs; i++) free(sp->attrs[i].path);
    free(sp->dsets);
    free(sp->attrs);
    memset(sp, 0, sizeof *sp);
}
