/* sciio_grib.c -- GRIB (editions 1 and 2) Import and Export through ecCodes.
 *
 * A GRIB file is a sequence of self-contained messages, each one 2-D field on
 * one grid; that is the unit exposed here (docs/design/scientific_io.md,
 * section 3.3). Messages are streamed: each is parsed, used and released in
 * turn, so a file of any size costs one message of memory at a time, and a
 * selection {"Data", k} skips the other messages without decoding them.
 *
 * Values are decoded once per message, by codes_get_double_array, straight
 * into the final float64 buffer. A field on a grid with Ni x Nj points comes
 * back as an Nj x Ni packed matrix in the file's scanning order (rows are
 * normally latitudes north to south); other grids (reduced Gaussian,
 * unstructured, spectral) as a vector. Points the bitmap marks missing follow
 * the shared missing-value policy (section 5).
 *
 * Export writes regular latitude/longitude fields, IEEE-packed by default so
 * a round trip is exact; "PackingType" -> "grid_simple" with "BitsPerValue"
 * gives the conventional lossy packing.
 *
 * ecCodes' own diagnostics are silenced (codes_context_set_logging_proc);
 * failures are reported through the message funnel.
 */
#include "sciio_internal.h"

#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

#include "expr.h"
#include "ndarray.h"
#include "message.h"
#include "sym_names.h"
#include "checked_alloc.h"
#include "checked_int.h"

const char* const sio_grib_elements[] = {
    "Data", "DataFormat", "Datasets", "Dimensions", "GeoPosition", "MessageCount",
    "Metadata", "Summary", NULL
};

#ifndef USE_ECCODES

Expr* sio_grib_import(const SioRequest* rq) { return sio_nolib(rq, "ecCodes"); }
Expr* sio_grib_export(const SioRequest* rq) { return sio_nolib(rq, "ecCodes"); }

#else /* USE_ECCODES */

#include <eccodes.h>

/* The value ecCodes is told to return at bitmap-masked points, so they can be
 * told from data (a decoded GRIB value is never this large). */
#define GRIB_MASK_SENTINEL 1.0e300

static void silent_log(const codes_context* c, int level, const char* mesg)
{
    (void)c; (void)level; (void)mesg;
}

static void grib_quiet(void)
{
    codes_context_set_logging_proc(codes_context_get_default(), silent_log);
}

/* The metadata keys "Metadata" reports per message. */
static const char* const k_meta_keys[] = {
    "shortName", "name", "units", "paramId", "typeOfLevel", "level", "dataDate", "dataTime",
    "stepRange", "validityDate", "validityTime", "gridType", "Ni", "Nj",
    "latitudeOfFirstGridPointInDegrees", "longitudeOfFirstGridPointInDegrees",
    "latitudeOfLastGridPointInDegrees", "longitudeOfLastGridPointInDegrees",
    "iDirectionIncrementInDegrees", "jDirectionIncrementInDegrees",
    "edition", "centre", "packingType", "bitsPerValue", "missingValue", "numberOfMissing",
    "numberOfValues", NULL
};

/* One key of a message as an Expr, or NULL when absent. */
static Expr* key_expr(codes_handle* h, const char* key)
{
    int type = 0;
    size_t len = 0;
    if (codes_get_native_type(h, key, &type) != CODES_SUCCESS) return NULL;
    if (codes_get_size(h, key, &len) != CODES_SUCCESS) len = 1;
    if (type == CODES_TYPE_LONG) {
        if (len <= 1) {
            long v;
            if (codes_get_long(h, key, &v) != CODES_SUCCESS) return NULL;
            return expr_new_integer((int64_t)v);
        } else {
            long* a = (long*)malloc(len * sizeof(long));
            int64_t* b = (int64_t*)malloc(len * sizeof(int64_t));
            int64_t d = (int64_t)len;
            size_t i;
            if (!a || !b || codes_get_long_array(h, key, a, &len) != CODES_SUCCESS) { free(a); free(b); return NULL; }
            for (i = 0; i < len; i++) b[i] = (int64_t)a[i];
            free(a);
            return sio_wrap(b, NDT_INT64, 1, &d, SIO_AT_PACKED);
        }
    }
    if (type == CODES_TYPE_DOUBLE) {
        if (len <= 1) {
            double v;
            if (codes_get_double(h, key, &v) != CODES_SUCCESS) return NULL;
            return expr_new_real(v);
        } else {
            double* a = (double*)malloc(len * sizeof(double));
            int64_t d = (int64_t)len;
            if (!a || codes_get_double_array(h, key, a, &len) != CODES_SUCCESS) { free(a); return NULL; }
            return sio_wrap(a, NDT_FLOAT64, 1, &d, SIO_AT_PACKED);
        }
    }
    {
        char buf[1024];
        size_t bl = sizeof buf;
        if (codes_get_string(h, key, buf, &bl) != CODES_SUCCESS) return NULL;
        return expr_new_string(buf);
    }
}

static Expr* metadata_of(codes_handle* h)
{
    Expr* keys[64];
    Expr* vals[64];
    size_t n = 0, i;
    for (i = 0; k_meta_keys[i] && n < 64; i++) {
        Expr* v = key_expr(h, k_meta_keys[i]);
        if (!v) continue;
        keys[n] = expr_new_string(k_meta_keys[i]);
        vals[n] = v;
        n++;
    }
    return sio_assoc(keys, vals, n);
}

/* The field's shape: {Nj, Ni} when the grid has them and they account for
 * every value, else {n}. *transpose when the points are stored j-fastest. */
static int field_shape(codes_handle* h, size_t nvals, int64_t* dims, bool* transpose)
{
    long ni = 0, nj = 0, jcons = 0;
    *transpose = false;
    if (codes_get_long(h, "Ni", &ni) == CODES_SUCCESS && codes_get_long(h, "Nj", &nj) == CODES_SUCCESS &&
        ni > 0 && nj > 0 && (size_t)ni * (size_t)nj == nvals) {
        if (codes_get_long(h, "jPointsAreConsecutive", &jcons) == CODES_SUCCESS && jcons) *transpose = true;
        dims[0] = nj;
        dims[1] = ni;
        return 2;
    }
    dims[0] = (int64_t)nvals;
    return 1;
}

/* buf (stored j-fastest: Ni rows of Nj) -> Nj x Ni row-major. */
static bool transpose_in_place(double** buf, int64_t nj, int64_t ni)
{
    double* t = (double*)malloc((size_t)(nj * ni) * sizeof(double));
    int64_t i, j;
    if (!t) return false;
    for (i = 0; i < ni; i++)
        for (j = 0; j < nj; j++) t[j * ni + i] = (*buf)[i * nj + j];
    free(*buf);
    *buf = t;
    return true;
}

/* Decode a double-array key of a message into a shaped array. which: 0 the
 * values (with the missing-value policy), 1 latitudes, 2 longitudes. */
static Expr* field_of(codes_handle* h, int which, const SioRequest* rq)
{
    size_t n = 0, got;
    double* buf;
    int64_t dims[2];
    int rank;
    bool tr, nomem;
    long bitmap = 0;
    int64_t nmiss = 0, i;
    uint8_t* mask = NULL;
    Expr* out;
    const char* key = which == 0 ? "values" : which == 1 ? "latitudes" : "longitudes";

    if (codes_get_size(h, "values", &n) != CODES_SUCCESS) {
        mth_message("Import", "fmterr", "Cannot import data as GRIB format.");
        return sio_failed();
    }
    buf = (double*)sio_buf_alloc((int64_t)n, sizeof(double), &nomem);
    if (!buf) return mth_nomem_exception();
    if (which == 0 && rq->mv_mode != SIO_MV_NONE &&
        codes_get_long(h, "bitmapPresent", &bitmap) == CODES_SUCCESS && bitmap)
        codes_set_double(h, "missingValue", GRIB_MASK_SENTINEL);
    got = n;
    if (codes_get_double_array(h, key, buf, &got) != CODES_SUCCESS || got != n) {
        free(buf);
        mth_message("Import", "fmterr", "Cannot decode the %s of a GRIB message (the file may be truncated or corrupt).", key);
        return sio_failed();
    }
    rank = field_shape(h, n, dims, &tr);
    if (tr && !transpose_in_place(&buf, dims[0], dims[1])) { free(buf); return mth_nomem_abort(); }
    if (which == 0 && bitmap && rq->mv_mode != SIO_MV_NONE) {
        for (i = 0; i < (int64_t)n; i++)
            if (buf[i] == GRIB_MASK_SENTINEL) {
                if (!mask) { mask = (uint8_t*)calloc(n, 1); if (!mask) { free(buf); return mth_nomem_abort(); } }
                mask[i] = 1;
                buf[i] = 0.0;
                nmiss++;
            }
    }
    out = sio_wrap(buf, NDT_FLOAT64, rank, dims, rq->array_type);
    if (nmiss > 0) out = sio_apply_missing(out, mask, nmiss, rq);
    free(mask);
    return out;
}

/* Which messages a selection picks: sel[k] set for chosen 0-based k, in
 * order[] (a list keeps its order). Returns the count, -1 after a message. */
static int64_t select_messages(const Expr* spec, int64_t nmsg, int64_t** order)
{
    SioSlab slab;
    Expr* const* a = (Expr* const*)&spec;
    int64_t od[1], i;
    int orank;
    *order = NULL;
    if (!sio_slab_parse(a, 1, &slab)) {
        mth_message("Import", "hslab", "The message specification is not valid.");
        return -1;
    }
    if (!sio_slab_resolve(&slab, 1, &nmsg, od, &orank)) { sio_slab_free(&slab); return -1; }
    {
        SioSel* s = &slab.sel[0];
        int64_t cnt = s->kind == SIO_SEL_LIST ? s->n : s->count;
        *order = (int64_t*)malloc((size_t)(cnt ? cnt : 1) * sizeof(int64_t));
        if (!*order) { sio_slab_free(&slab); return -1; }
        for (i = 0; i < cnt; i++)
            (*order)[i] = s->kind == SIO_SEL_LIST ? s->list[i] : s->start + i * s->stride;
        sio_slab_free(&slab);
        /* an Integer selects one message: the caller unwraps (orank == 0) */
        return orank == 0 ? -2 - (*order)[0] : cnt;
    }
}

typedef enum { GE_DATASETS, GE_DATA, GE_GEO, GE_DIMS, GE_FORMAT, GE_META, GE_META_KEY } GribEl;

/* One message's contribution to an element. */
static Expr* per_message(codes_handle* h, GribEl el, const char* key, const SioRequest* rq)
{
    switch (el) {
    case GE_DATASETS: {
        Expr* v = key_expr(h, "name");
        return v ? v : expr_new_string("unknown");
    }
    case GE_DATA: return field_of(h, 0, rq);
    case GE_GEO: {
        Expr* items[2];
        items[0] = field_of(h, 1, rq);
        items[1] = field_of(h, 2, rq);
        return sio_list(items, 2);
    }
    case GE_DIMS: {
        size_t n = 0;
        int64_t dims[2];
        bool tr;
        int r;
        codes_get_size(h, "values", &n);
        r = field_shape(h, n, dims, &tr);
        return sio_dims_expr(r, dims);
    }
    case GE_FORMAT: return expr_new_string("Real64");
    case GE_META: return metadata_of(h);
    case GE_META_KEY: {
        Expr* v = key_expr(h, key);
        return v ? v : sio_missing();
    }
    }
    return sio_failed();
}

Expr* sio_grib_import(const SioRequest* rq)
{
    FILE* f;
    int err = 0, nmsg_i = 0;
    int64_t nmsg, k, nsel = 0, single = -1;
    int64_t* order = NULL;
    Expr** results = NULL;
    Expr* out = NULL;
    codes_handle* h;
    GribEl el;
    const char* key = NULL;
    const char* name = rq->elem;
    bool counted_only = false;
    bool big_ok = false;
    unsigned char* filled = NULL;
    double* big = NULL;
    int64_t big_n = -1, big_d[2] = {0, 0};
    int big_r = 0;

    if (!name || strcmp(name, "Datasets") == 0) el = GE_DATASETS;
    else if (strcmp(name, "Data") == 0) el = GE_DATA;
    else if (strcmp(name, "GeoPosition") == 0) el = GE_GEO;
    else if (strcmp(name, "Dimensions") == 0) el = GE_DIMS;
    else if (strcmp(name, "DataFormat") == 0) el = GE_FORMAT;
    else if (strcmp(name, "Metadata") == 0) el = GE_META;
    else if (strcmp(name, "MessageCount") == 0 || strcmp(name, "Summary") == 0) { el = GE_META; counted_only = true; }
    else return sio_noelem(name, SIO_FMT_GRIB);
    if (el == GE_META && rq->nelem_args >= 2) {
        if (rq->elem_args[1]->type != EXPR_STRING) return sio_noelem("Metadata", SIO_FMT_GRIB);
        el = GE_META_KEY;
        key = rq->elem_args[1]->data.string;
    }

    sio_lib_enter();
    grib_quiet();
    f = fopen(rq->path, "rb");
    if (!f) { sio_lib_leave(); mth_message("Import", "nffil", "File %s not found during Import.", rq->path); return sio_failed(); }
    if (codes_count_in_file(NULL, f, &nmsg_i) != CODES_SUCCESS || nmsg_i <= 0) {
        fclose(f);
        sio_lib_leave();
        mth_message("Import", "fmterr", "Cannot import data as GRIB format.");
        return sio_failed();
    }
    nmsg = nmsg_i;
    rewind(f);

    if (counted_only && strcmp(name, "MessageCount") == 0) {
        fclose(f);
        sio_lib_leave();
        return expr_new_integer(nmsg);
    }

    if (rq->nelem_args >= 1 && !counted_only) {
        int64_t c = select_messages(rq->elem_args[0], nmsg, &order);
        if (c == -1) { fclose(f); sio_lib_leave(); return sio_failed(); }
        if (c <= -2) { single = -2 - c; nsel = 1; }
        else nsel = c;
    } else {
        nsel = nmsg;
        order = (int64_t*)malloc((size_t)nmsg * sizeof(int64_t));
        if (!order) { fclose(f); sio_lib_leave(); return mth_nomem_abort(); }
        for (k = 0; k < nmsg; k++) order[k] = k;
    }
    results = (Expr**)calloc((size_t)(nsel ? nsel : 1), sizeof(Expr*));
    if (!results) { free(order); fclose(f); sio_lib_leave(); return mth_nomem_abort(); }

    if (counted_only) {
        /* Summary: count, editions, parameter names */
        Expr* eds[1024];
        Expr* pars[1024];
        size_t ne = 0, np = 0, i;
        while ((h = codes_handle_new_from_file(NULL, f, PRODUCT_GRIB, &err)) != NULL) {
            Expr* e = key_expr(h, "edition");
            Expr* p = key_expr(h, "shortName");
            bool dup = false;
            for (i = 0; e && i < ne; i++) if (expr_eq(eds[i], e)) dup = true;
            if (e && !dup && ne < 1024) eds[ne++] = e; else if (e) expr_free(e);
            dup = false;
            for (i = 0; p && i < np; i++) if (expr_eq(pars[i], p)) dup = true;
            if (p && !dup && np < 1024) pars[np++] = p; else if (p) expr_free(p);
            codes_handle_delete(h);
        }
        {
            Expr* kk[5];
            Expr* vv[5];
            kk[0] = expr_new_string("Format"); vv[0] = expr_new_string("GRIB");
            kk[1] = expr_new_string("MessageCount"); vv[1] = expr_new_integer(nmsg);
            kk[2] = expr_new_string("Editions"); vv[2] = sio_list(eds, ne);
            kk[3] = expr_new_string("Parameters"); vv[3] = sio_list(pars, np);
            kk[4] = expr_new_string("FileSize"); vv[4] = expr_new_integer(sio_file_size(rq->path));
            out = sio_assoc(kk, vv, 5);
        }
        free(results);
        free(order);
        fclose(f);
        sio_lib_leave();
        return out;
    }

    /* Several fields of one shape are decoded straight into one rank-3
     * buffer (allocated, and pre-faulted in parallel, on the first field):
     * a List of equal packed matrices IS that array, and building it directly
     * saves a buffer per message and the evaluator's repack of the List. A
     * field of another shape, or a bitmap that may produce Missing[], falls
     * back to one array per message. */
    big_ok = el == GE_DATA && single < 0 && nsel > 1;
    filled = big_ok ? (unsigned char*)calloc((size_t)nsel, 1) : NULL;
    if (big_ok && !filled) big_ok = false;

    /* Stream the messages; fill results[j] for every j with order[j] == idx. */
    for (k = 0; k < nmsg; k++) {
        int64_t j;
        bool wanted = false;
        h = codes_handle_new_from_file(NULL, f, PRODUCT_GRIB, &err);
        if (!h) break;
        for (j = 0; j < nsel; j++) if ((single >= 0 ? single : order[j]) == k) { wanted = true; break; }
        if (wanted && big_ok) {
            size_t n = 0, got;
            long bitmap = 0;
            int64_t dims[2];
            bool tr;
            int r;
            codes_get_size(h, "values", &n);
            codes_get_long(h, "bitmapPresent", &bitmap);
            r = field_shape(h, n, dims, &tr);
            if (bitmap && rq->mv_mode != SIO_MV_NONE) big_ok = false;
            else if (big_n < 0) {
                bool nomem;
                big_n = (int64_t)n; big_r = r; big_d[0] = dims[0]; big_d[1] = r == 2 ? dims[1] : 0;
                big = (double*)sio_buf_alloc((int64_t)nsel * big_n, sizeof(double), &nomem);
                if (!big) big_ok = false;
            } else if ((int64_t)n != big_n || r != big_r || dims[0] != big_d[0] || (r == 2 && dims[1] != big_d[1])) {
                big_ok = false;
            }
            if (big_ok) {
                int64_t first = -1;
                for (j = 0; j < nsel; j++) {
                    if (order[j] != k) continue;
                    if (first < 0) {
                        double* slot = big + j * big_n;
                        got = n;
                        /* a failure leaves the slot unfilled: reported as truncated below */
                        if (codes_get_double_array(h, "values", slot, &got) != CODES_SUCCESS || got != n) break;
                        if (tr) {
                            double* t = (double*)malloc(n * sizeof(double));
                            if (!t) break;
                            memcpy(t, slot, n * sizeof(double));
                            if (!transpose_in_place(&t, dims[0], dims[1])) { free(t); break; }
                            memcpy(slot, t, n * sizeof(double));
                            free(t);
                        }
                        first = j;
                    } else {
                        memcpy(big + j * big_n, big + first * big_n, n * sizeof(double));
                    }
                    filled[j] = 1;
                }
                codes_handle_delete(h);
                if (sio_should_stop()) break;
                continue;
            }
            /* fall back: the fields decoded so far become separate arrays */
            for (j = 0; j < nsel; j++) {
                if (filled[j] && big) {
                    double* c = (double*)malloc((size_t)big_n * sizeof(double));
                    int64_t one[2];
                    one[0] = big_d[0]; one[1] = big_d[1];
                    if (c) memcpy(c, big + j * big_n, (size_t)big_n * sizeof(double));
                    results[j] = c ? sio_wrap(c, NDT_FLOAT64, big_r, one, rq->array_type) : NULL;
                }
            }
            free(big);
            big = NULL;
        }
        if (wanted) {
            Expr* v = per_message(h, el, key, rq);
            bool used = false;
            for (j = 0; j < nsel; j++)
                if ((single >= 0 ? single : order[j]) == k) {
                    results[j] = used ? expr_copy(v) : v;
                    used = true;
                }
            if (!used) expr_free(v);
        }
        codes_handle_delete(h);
        if (sio_should_stop()) break;
    }
    fclose(f);
    sio_lib_leave();
    if (big_ok && big) {
        bool all = true;
        for (k = 0; k < nsel; k++) if (!filled[k]) all = false;
        free(filled);
        free(results);
        free(order);
        if (!all) {
            free(big);
            mth_message("Import", "fmterr", "Cannot import data as GRIB format (a message is truncated or unreadable).");
            return sio_failed();
        }
        {
            int64_t dd[3];
            dd[0] = nsel; dd[1] = big_d[0]; dd[2] = big_d[1];
            return sio_wrap(big, NDT_FLOAT64, big_r + 1, dd, rq->array_type);
        }
    }
    free(filled);
    for (k = 0; k < nsel; k++)
        if (!results[k]) {
            int64_t j;
            for (j = 0; j < nsel; j++) if (results[j]) expr_free(results[j]);
            free(results);
            free(order);
            mth_message("Import", "fmterr", "Cannot import data as GRIB format (a message is truncated or unreadable).");
            return sio_failed();
        }
    if (single >= 0) out = results[0];
    else out = sio_list(results, (size_t)nsel);
    free(results);
    free(order);
    return out;
}

/* ----------------------------------------------------------------- export */

static bool set_key(codes_handle* h, const char* key, const Expr* v)
{
    int rc;
    if (v->type == EXPR_STRING) {
        size_t len = strlen(v->data.string);
        rc = codes_set_string(h, key, v->data.string, &len);
    } else if (v->type == EXPR_INTEGER) rc = codes_set_long(h, key, (long)v->data.integer);
    else if (v->type == EXPR_REAL) rc = codes_set_double(h, key, v->data.real);
    else rc = CODES_INVALID_TYPE;
    if (rc != CODES_SUCCESS) {
        mth_message("Export", "gribkey", "Cannot set the GRIB key %s (%s).", key, codes_get_error_message(rc));
        return false;
    }
    return true;
}

static bool real_of(const Expr* e, double* out)
{
    if (e->type == EXPR_REAL) { *out = e->data.real; return true; }
    if (e->type == EXPR_INTEGER) { *out = (double)e->data.integer; return true; }
    return false;
}

/* Write one field (nj x ni doubles, NaN = missing) as a message to f. */
static bool write_field(FILE* f, const double* vals, int64_t nj, int64_t ni, long edition,
                        const Expr* meta, const Expr* geo, const char* packing, int64_t bits, bool single_prec)
{
    codes_handle* h = codes_grib_handle_new_from_samples(NULL, edition == 1 ? "regular_ll_sfc_grib1" : "regular_ll_sfc_grib2");
    double lat1 = 90.0, lon1 = 0.0, lat2 = -90.0, lon2, *buf = NULL;
    int64_t i, n = nj * ni, nmiss = 0;
    const void* msg;
    size_t msz;
    bool ok = false;
    Expr* const* rules;
    size_t nr, r;
    if (!h) { mth_message("Export", "gribkey", "The GRIB sample for edition %ld is not available.", edition); return false; }
    lon2 = 360.0 - 360.0 / (double)ni;
    if (geo) {
        const Expr* p1 = geo->type == EXPR_FUNCTION && geo->data.function.arg_count == 2 ? geo->data.function.args[0] : NULL;
        const Expr* p2 = p1 ? geo->data.function.args[1] : NULL;
        if (!(p1 && p2 && p1->type == EXPR_FUNCTION && p2->type == EXPR_FUNCTION &&
              p1->data.function.arg_count == 2 && p2->data.function.arg_count == 2 &&
              real_of(p1->data.function.args[0], &lat1) && real_of(p1->data.function.args[1], &lon1) &&
              real_of(p2->data.function.args[0], &lat2) && real_of(p2->data.function.args[1], &lon2))) {
            mth_message("Export", "gribgeo", "\"GeoPosition\" must be {{lat1, lon1}, {lat2, lon2}}, the first and last grid points.");
            codes_handle_delete(h);
            return false;
        }
    }
    if (codes_set_long(h, "Ni", (long)ni) || codes_set_long(h, "Nj", (long)nj) ||
        codes_set_double(h, "latitudeOfFirstGridPointInDegrees", lat1) ||
        codes_set_double(h, "longitudeOfFirstGridPointInDegrees", lon1) ||
        codes_set_double(h, "latitudeOfLastGridPointInDegrees", lat2) ||
        codes_set_double(h, "longitudeOfLastGridPointInDegrees", lon2)) {
        mth_message("Export", "gribgeo", "Cannot encode the grid (%lld x %lld points) in GRIB edition %ld.",
                    (long long)nj, (long long)ni, edition);
        goto done;
    }
    {
        double di = ni > 1 ? fabs(lon2 - lon1) / (double)(ni - 1) : 0.0;
        double dj = nj > 1 ? fabs(lat2 - lat1) / (double)(nj - 1) : 0.0;
        if (codes_set_double(h, "iDirectionIncrementInDegrees", di) ||
            codes_set_double(h, "jDirectionIncrementInDegrees", dj))
            codes_set_long(h, "ijDirectionIncrementGiven", 0);   /* not representable: omit */
        codes_set_long(h, "jScansPositively", lat2 > lat1 ? 1 : 0);
    }
    if (meta) {
        if (!sio_rules(meta, &rules, &nr)) {
            mth_message("Export", "gribkey", "\"Metadata\" must be an Association or list of key -> value.");
            goto done;
        }
        for (r = 0; r < nr; r++) {
            const char* k = sio_key_string(rules[r]);
            if (!k || !set_key(h, k, rules[r]->data.function.args[1])) goto done;
        }
    }
    {
        size_t len = strlen(packing);
        int rc = codes_set_string(h, "packingType", packing, &len);
        if (rc) { mth_message("Export", "gribkey", "Cannot use the packing %s (%s).", packing, codes_get_error_message(rc)); goto done; }
        if (strcmp(packing, "grid_ieee") == 0 && edition == 2) codes_set_long(h, "precision", single_prec ? 1 : 2);
        if (bits > 0 && codes_set_long(h, "bitsPerValue", (long)bits)) {
            mth_message("Export", "gribkey", "Cannot set BitsPerValue to %lld.", (long long)bits);
            goto done;
        }
    }
    for (i = 0; i < n; i++) if (isnan(vals[i])) nmiss++;
    if (nmiss > 0) {
        /* missing points: a sentinel no value equals, and a bitmap */
        double sentinel = 9999.0;
        buf = (double*)malloc((size_t)n * sizeof(double));
        if (!buf) goto done;
        for (i = 0; i < n; i++) if (vals[i] == sentinel) { sentinel = -9.999e20; break; }
        for (i = 0; i < n; i++) buf[i] = isnan(vals[i]) ? sentinel : vals[i];
        codes_set_double(h, "missingValue", sentinel);
        codes_set_long(h, "bitmapPresent", 1);
    }
    if (codes_set_double_array(h, "values", buf ? buf : vals, (size_t)n) != CODES_SUCCESS) {
        mth_message("Export", "gribkey", "Cannot encode the values of the GRIB field.");
        goto done;
    }
    if (codes_get_message(h, &msg, &msz) != CODES_SUCCESS || fwrite(msg, 1, msz, f) != msz) {
        mth_message("Export", "noopen", "Cannot write the GRIB message.");
        goto done;
    }
    ok = true;
done:
    free(buf);
    codes_handle_delete(h);
    return ok;
}

Expr* sio_grib_export(const SioRequest* rq)
{
    SioView v;
    FILE* f;
    const char* packing = "grid_ieee";
    int64_t edition = 2, bits = 0, nf, k, nj, ni, n, i;
    const Expr* meta = sio_opt(rq, "Metadata");
    const Expr* geo = sio_opt(rq, "GeoPosition");
    double* vals;
    bool ok = true, nomem, owned = false;

    sio_opt_int(rq, "Edition", &edition);
    if (edition != 1 && edition != 2) {
        mth_message("Export", "optx", "\"Edition\" must be 1 or 2.");
        return sio_failed();
    }
    sio_opt_string(rq, "PackingType", &packing);
    sio_opt_int(rq, "BitsPerValue", &bits);
    if (!sio_view_of(rq->data, "the GRIB field", true, &v)) return sio_failed();
    if (v.type == SIO_STRING || v.type == SIO_BOOL || sio_type_is_complex(v.type) || (v.rank != 2 && v.rank != 3) ||
        v.count == 0) {
        sio_view_free(&v);
        mth_message("Export", "gribdata", "GRIB export needs a real matrix (one field) or a list of equal-sized real matrices.");
        return sio_failed();
    }
    nf = v.rank == 3 ? v.dims[0] : 1;
    nj = v.dims[v.rank - 2];
    ni = v.dims[v.rank - 1];
    n = nj * ni;
    if (v.dtype == NDT_FLOAT64 && !v.missing && v.type != SIO_U64) {
        vals = (double*)v.data;                       /* the buffer itself: no copy */
    } else {
        vals = (double*)sio_buf_alloc(v.count, sizeof(double), &nomem);
        if (!vals) { sio_view_free(&v); return mth_nomem_exception(); }
        owned = true;
        for (i = 0; i < v.count; i++) {
            double re, im;
            if (v.missing && v.missing[i]) { vals[i] = NAN; continue; }
            if (v.type == SIO_U64) re = (double)((const uint64_t*)v.data)[i];
            else if (v.dtype == NDT_INT64) re = (double)((const int64_t*)v.data)[i];
            else ndt_get(v.data, (size_t)i, v.dtype, &re, &im);
            vals[i] = re;
        }
    }
    sio_lib_enter();
    grib_quiet();
    f = fopen(rq->write_path, "wb");
    if (!f) {
        sio_lib_leave();
        if (owned) free(vals);
        sio_view_free(&v);
        mth_message("Export", "noopen", "Cannot open %s.", rq->path);
        return sio_failed();
    }
    for (k = 0; k < nf && ok; k++) {
        const Expr* mk = meta;
        /* a list of Associations: one per message */
        if (meta && meta->type == EXPR_FUNCTION && meta->data.function.head->type == EXPR_SYMBOL &&
            meta->data.function.head->data.symbol.name == SYM_List && (int64_t)meta->data.function.arg_count == nf &&
            nf > 1 && meta->data.function.arg_count > 0 &&
            meta->data.function.args[0]->type == EXPR_FUNCTION &&
            meta->data.function.args[0]->data.function.head->type == EXPR_SYMBOL &&
            meta->data.function.args[0]->data.function.head->data.symbol.name == SYM_Association)
            mk = meta->data.function.args[k];
        ok = write_field(f, vals + k * n, nj, ni, (long)edition, mk, geo, packing, bits, v.type == SIO_F32);
        if (ok && k + 1 < nf && sio_should_stop()) ok = false;   /* the partial file is discarded */
    }
    if (fclose(f) != 0) ok = false;
    sio_lib_leave();
    if (owned) free(vals);
    sio_view_free(&v);
    if (!ok) return sio_failed();
    return expr_new_string(rq->path);
}

#endif /* USE_ECCODES */
