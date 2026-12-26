/* sciio_hdf5.c -- HDF5 Import and Export through the libhdf5 C API.
 *
 * Datasets are named by full path ("/grp/x"). Import reads a dataset with one
 * strided hyperslab read per block straight into the final ndarray buffer
 * (the memory type is the destination's native type), or -- when the file
 * holds a narrower integer than the in-memory int64 -- into a cache-sized
 * scratch block that is widened into the destination, so libhdf5's generic
 * converter never runs over the bulk. Export hands the buffer of a packed
 * list / NDArray to H5Dwrite as is.
 *
 * Types follow docs/design/scientific_io.md section 4.1: every integer widens
 * exactly to int64 (UnsignedInteger64 past 2^63 gives exact big Integers),
 * Real16/Real32 -> float32, Real64 -> float64, the h5py complex compound {r, i}
 * (also {re, im}, {real, imag}, and HDF5 2's native complex class) ->
 * complex32/complex64, the h5py boolean enum -> True/False, strings (fixed or
 * variable length) -> Strings. Anything else is declined with Import::h5type.
 *
 * Every libhdf5 call runs between sio_lib_enter/leave, so the TimeConstrained
 * backstop jump never fires inside the library; long reads poll between
 * blocks and stop cleanly.
 */
#include "sciio_internal.h"

#include <stdio.h>
#include <stdlib.h>
#include <string.h>

#include "expr.h"
#include "message.h"
#include "sym_names.h"
#include "checked_alloc.h"
#include "checked_int.h"
#include "ndarray.h"

const char* const sio_hdf5_elements[] = {
    "Attributes", "ChunkDimensions", "Data", "DataEncoding", "DataFormat",
    "Datasets", "Dimensions", "Groups", "Summary", NULL
};

#ifndef USE_HDF5

void sio_hdf5_global_init(void) {}
Expr* sio_hdf5_import(const SioRequest* rq) { return sio_nolib(rq, "libhdf5"); }
Expr* sio_hdf5_export(const SioRequest* rq) { return sio_nolib(rq, "libhdf5"); }

#else /* USE_HDF5 */

#include <hdf5.h>

void sio_hdf5_global_init(void)
{
    /* libhdf5 prints an error stack to stderr on every failed call by default;
     * failures are reported through the message funnel instead. */
    H5Eset_auto2(H5E_DEFAULT, NULL, NULL);
}

/* Bytes per block for a direct read (the destination is the read buffer) and
 * for a widening read (a scratch block that should stay in cache). */
#define H5_DIRECT_BLOCK  ((int64_t)64 << 20)
#define H5_WIDEN_BLOCK   ((int64_t)16 << 20)   /* widened in parallel (sio_widen) */

/* ------------------------------------------------------------- the listing */

/* An object's identity within its file: the token (1.12+) or the address. */
#if H5_VERSION_GE(1, 12, 0)
typedef H5O_token_t H5ObjKey;
#else
typedef haddr_t H5ObjKey;
#endif

typedef struct {
    char** paths;
    unsigned char* is_group;
    size_t n, cap;
    H5ObjKey* seen;            /* groups already listed */
    size_t nseen, capseen;
    bool fail;
} H5List;

static bool obj_key(hid_t obj, H5ObjKey* key)
{
#if H5_VERSION_GE(1, 12, 0)
    H5O_info2_t oi;
    if (H5Oget_info3(obj, &oi, H5O_INFO_BASIC) < 0) return false;
    *key = oi.token;
#else
    H5O_info_t oi;
    if (H5Oget_info2(obj, &oi, H5O_INFO_BASIC) < 0) return false;
    *key = oi.addr;
#endif
    return true;
}

/* Record a group; false when it was listed already (a second hard link to
 * it, or a cycle back to an ancestor). */
static bool first_visit(H5List* L, hid_t grp)
{
    H5ObjKey k;
    size_t i;
    if (!obj_key(grp, &k)) return true;
    for (i = 0; i < L->nseen; i++) if (memcmp(&L->seen[i], &k, sizeof k) == 0) return false;
    if (L->nseen == L->capseen) {
        size_t nc = L->capseen ? 2 * L->capseen : 16;
        H5ObjKey* s = (H5ObjKey*)realloc(L->seen, nc * sizeof(H5ObjKey));
        if (!s) { L->fail = true; return false; }
        L->seen = s;
        L->capseen = nc;
    }
    L->seen[L->nseen++] = k;
    return true;
}

static void list_free(H5List* L)
{
    size_t i;
    for (i = 0; i < L->n; i++) free(L->paths[i]);
    free(L->paths);
    free(L->is_group);
    free(L->seen);
    memset(L, 0, sizeof *L);
}

static bool list_add(H5List* L, const char* path, bool is_group)
{
    if (L->n == L->cap) {
        size_t nc = L->cap ? 2 * L->cap : 16;
        char** p = (char**)realloc(L->paths, nc * sizeof(char*));
        unsigned char* g;
        if (!p) return false;
        L->paths = p;
        g = (unsigned char*)realloc(L->is_group, nc);
        if (!g) return false;
        L->is_group = g;
        L->cap = nc;
    }
    L->paths[L->n] = (char*)malloc(strlen(path) + 1);
    if (!L->paths[L->n]) return false;
    strcpy(L->paths[L->n], path);
    L->is_group[L->n] = is_group;
    L->n++;
    return true;
}

typedef struct {
    H5List* L;
    const char* prefix;
} VisitCtx;

static herr_t visit_cb(hid_t g, const char* name, const H5L_info_t* info, void* op);

/* Every group is listed once, under the first path that reaches it (the
 * rule h5py's visititems follows): hard links can make cycles (a group
 * holding a link to an ancestor), which were followed to a depth cap of 64
 * -- hundreds of thousands of bogus paths, a "Data" that re-read one dataset
 * until killed -- while a legitimately deeper file was silently cut at the
 * same cap. A second hard link to a group is not followed; its datasets are
 * listed under the first path, and every path still reads by name. */
static void list_group(hid_t grp, const char* prefix, H5List* L)
{
    VisitCtx c;
    c.L = L;
    c.prefix = prefix;
    H5Literate(grp, H5_INDEX_NAME, H5_ITER_INC, NULL, visit_cb, &c);
}

static herr_t visit_cb(hid_t g, const char* name, const H5L_info_t* info, void* op)
{
    VisitCtx* c = (VisitCtx*)op;
    size_t pl = strlen(c->prefix), nl = strlen(name);
    char* full;
    hid_t obj;
    H5I_type_t t;
    if (info->type != H5L_TYPE_HARD) return 0;
    full = (char*)malloc(pl + nl + 2);
    if (!full) { c->L->fail = true; return -1; }
    if (pl == 1) { full[0] = '/'; memcpy(full + 1, name, nl + 1); }
    else { memcpy(full, c->prefix, pl); full[pl] = '/'; memcpy(full + pl + 1, name, nl + 1); }
    obj = H5Oopen(g, name, H5P_DEFAULT);
    if (obj < 0) { free(full); return 0; }
    t = H5Iget_type(obj);
    if (t == H5I_GROUP) {
        if (first_visit(c->L, obj)) {
            if (!list_add(c->L, full, true)) c->L->fail = true;
            else list_group(obj, full, c->L);
        }
    } else if (t == H5I_DATASET) {
        if (!list_add(c->L, full, false)) c->L->fail = true;
    }
    H5Oclose(obj);
    free(full);
    return c->L->fail ? -1 : 0;
}

/* ------------------------------------------------------------ type mapping */

typedef struct {
    SioType t;
    /* complex: member names in file order and which is the real part */
    char re_name[32], im_name[32];
    size_t comp_size;
    bool native_complex;
    /* strings */
    bool vlen;
    size_t str_size;
    H5T_str_t pad;
    H5T_cset_t cset;
    /* why not representable, for Import::h5type */
    char why[96];
} H5TypeInfo;

static bool name_is(const char* s, const char* a, const char* b, const char* c)
{
    return strcmp(s, a) == 0 || strcmp(s, b) == 0 || strcmp(s, c) == 0;
}

/* Classify a file datatype. SIO_NONE with info->why set when it has no
 * faithful in-memory form. */
static void classify(hid_t ft, H5TypeInfo* ti)
{
    H5T_class_t cls = H5Tget_class(ft);
    size_t sz = H5Tget_size(ft);
    memset(ti, 0, sizeof *ti);
    ti->t = SIO_NONE;
    switch (cls) {
    case H5T_INTEGER: {
        H5T_sign_t sg = H5Tget_sign(ft);
        if (sg == H5T_SGN_NONE)
            ti->t = sz == 1 ? SIO_U8 : sz == 2 ? SIO_U16 : sz == 4 ? SIO_U32 : sz == 8 ? SIO_U64 : SIO_NONE;
        else
            ti->t = sz == 1 ? SIO_I8 : sz == 2 ? SIO_I16 : sz == 4 ? SIO_I32 : sz == 8 ? SIO_I64 : SIO_NONE;
        if (ti->t == SIO_NONE) snprintf(ti->why, sizeof ti->why, "a %d-byte integer", (int)sz);
        break;
    }
    case H5T_FLOAT:
        ti->t = sz == 2 ? SIO_F16 : sz == 4 ? SIO_F32 : sz == 8 ? SIO_F64 : SIO_NONE;
        if (ti->t == SIO_NONE)
            snprintf(ti->why, sizeof ti->why, "a %d-byte float (it cannot be held exactly in a machine real)", (int)sz);
        break;
    case H5T_STRING:
        ti->t = SIO_STRING;
        ti->vlen = H5Tis_variable_str(ft) > 0;
        ti->str_size = sz;
        ti->pad = H5Tget_strpad(ft);
        ti->cset = H5Tget_cset(ft);
        break;
    case H5T_COMPOUND: {
        int nm = H5Tget_nmembers(ft);
        if (nm == 2) {
            hid_t m0 = H5Tget_member_type(ft, 0), m1 = H5Tget_member_type(ft, 1);
            char* n0 = H5Tget_member_name(ft, 0);
            char* n1 = H5Tget_member_name(ft, 1);
            if (m0 >= 0 && m1 >= 0 && n0 && n1 && H5Tget_class(m0) == H5T_FLOAT && H5Tget_class(m1) == H5T_FLOAT &&
                H5Tget_size(m0) == H5Tget_size(m1) && (H5Tget_size(m0) == 4 || H5Tget_size(m0) == 8) &&
                strlen(n0) < 32 && strlen(n1) < 32) {
                bool re0 = name_is(n0, "r", "re", "real"), im1 = name_is(n1, "i", "im", "imag");
                bool re1 = name_is(n1, "r", "re", "real"), im0 = name_is(n0, "i", "im", "imag");
                if ((re0 && im1) || (re1 && im0)) {
                    ti->t = H5Tget_size(m0) == 4 ? SIO_C64 : SIO_C128;
                    ti->comp_size = H5Tget_size(m0);
                    strcpy(ti->re_name, re0 ? n0 : n1);
                    strcpy(ti->im_name, re0 ? n1 : n0);
                }
            }
            if (n0) H5free_memory(n0);
            if (n1) H5free_memory(n1);
            if (m0 >= 0) H5Tclose(m0);
            if (m1 >= 0) H5Tclose(m1);
        }
        if (ti->t == SIO_NONE)
            snprintf(ti->why, sizeof ti->why, "a compound type other than a complex number {r, i}");
        break;
    }
    case H5T_ENUM: {
        /* the boolean enum: FALSE = 0, TRUE = 1 over a 1-byte integer */
        int nm = H5Tget_nmembers(ft);
        if (nm == 2 && sz == 1) {
            char* a = H5Tget_member_name(ft, 0);
            char* b = H5Tget_member_name(ft, 1);
            signed char va = -1, vb = -1;
            H5Tget_member_value(ft, 0, &va);
            H5Tget_member_value(ft, 1, &vb);
            if (a && b && ((strcmp(a, "FALSE") == 0 && va == 0 && strcmp(b, "TRUE") == 0 && vb == 1) ||
                           (strcmp(b, "FALSE") == 0 && vb == 0 && strcmp(a, "TRUE") == 0 && va == 1)))
                ti->t = SIO_BOOL;
            if (a) H5free_memory(a);
            if (b) H5free_memory(b);
        }
        if (ti->t == SIO_NONE) snprintf(ti->why, sizeof ti->why, "an enumeration other than Boolean");
        break;
    }
#if H5_VERSION_GE(2, 0, 0)
    case H5T_COMPLEX:
        ti->t = sz == 8 ? SIO_C64 : sz == 16 ? SIO_C128 : SIO_NONE;
        ti->native_complex = true;
        ti->comp_size = sz / 2;
        if (ti->t == SIO_NONE) snprintf(ti->why, sizeof ti->why, "a %d-byte complex type", (int)sz);
        break;
#endif
    default:
        snprintf(ti->why, sizeof ti->why, "%s",
                 cls == H5T_OPAQUE ? "an opaque type" : cls == H5T_REFERENCE ? "a reference type" :
                 cls == H5T_BITFIELD ? "a bitfield" : cls == H5T_VLEN ? "a variable-length sequence" :
                 cls == H5T_ARRAY ? "an array datatype" : cls == H5T_TIME ? "a time type" : "an unsupported type");
        break;
    }
}

/* The native memory type reading file type `ti` into the in-memory buffer
 * (for integers narrower than 64 bits: the same-width native integer, read
 * into a scratch block and widened). Caller closes it. */
static hid_t mem_type(const H5TypeInfo* ti, hid_t ft)
{
    hid_t m;
    switch (ti->t) {
    case SIO_I8: return H5Tcopy(H5T_NATIVE_INT8);
    case SIO_I16: return H5Tcopy(H5T_NATIVE_INT16);
    case SIO_I32: return H5Tcopy(H5T_NATIVE_INT32);
    case SIO_I64: return H5Tcopy(H5T_NATIVE_INT64);
    case SIO_U8: return H5Tcopy(H5T_NATIVE_UINT8);
    case SIO_U16: return H5Tcopy(H5T_NATIVE_UINT16);
    case SIO_U32: return H5Tcopy(H5T_NATIVE_UINT32);
    case SIO_U64: return H5Tcopy(H5T_NATIVE_UINT64);
    case SIO_F16: case SIO_F32: return H5Tcopy(H5T_NATIVE_FLOAT);
    case SIO_F64: return H5Tcopy(H5T_NATIVE_DOUBLE);
    case SIO_BOOL: return H5Tget_native_type(ft, H5T_DIR_ASCEND);
    case SIO_C64: case SIO_C128:
#if H5_VERSION_GE(2, 0, 0)
        if (ti->native_complex)
            return H5Tcopy(ti->t == SIO_C64 ? H5T_NATIVE_FLOAT_COMPLEX : H5T_NATIVE_DOUBLE_COMPLEX);
#endif
        m = H5Tcreate(H5T_COMPOUND, 2 * ti->comp_size);
        H5Tinsert(m, ti->re_name, 0, ti->t == SIO_C64 ? H5T_NATIVE_FLOAT : H5T_NATIVE_DOUBLE);
        H5Tinsert(m, ti->im_name, ti->comp_size, ti->t == SIO_C64 ? H5T_NATIVE_FLOAT : H5T_NATIVE_DOUBLE);
        return m;
    default:
        return -1;
    }
}

/* Size of one element as read with mem_type. */
static size_t mem_size(SioType t)
{
    return t == SIO_F16 ? 4 : sio_type_size(t);
}

static bool needs_widen(SioType t)
{
    return t == SIO_I8 || t == SIO_I16 || t == SIO_I32 || t == SIO_U8 || t == SIO_U16 || t == SIO_U32;
}

/* ------------------------------------------------------------ data reading */

/* Read the selection (starts/strides/counts per axis, rank r) of dataset or
 * attribute `obj` into `dest` (in-memory dtype of ti->t). Blocks along axis 0.
 * For attributes (is_attr) the whole object is read at once. */
static bool read_numeric(hid_t obj, bool is_attr, const H5TypeInfo* ti, hid_t ft, int r,
                         const hsize_t* starts, const hsize_t* strides, const hsize_t* counts,
                         void* dest, int64_t total, bool* stopped)
{
    hid_t mt = mem_type(ti, ft);
    bool widen = needs_widen(ti->t);
    size_t msz = mem_size(ti->t);
    size_t dsz = widen ? 8 : msz;
    bool ok = true;
    *stopped = false;
    if (mt < 0) return false;

    if (is_attr || r == 0) {
        void* buf = dest;
        void* scratch = NULL;
        if (widen) {
            scratch = malloc((size_t)(total ? total : 1) * msz);
            if (!scratch) { H5Tclose(mt); return false; }
            buf = scratch;
        }
        if (is_attr) ok = H5Aread(obj, mt, buf) >= 0;
        else ok = H5Dread(obj, mt, H5S_ALL, H5S_ALL, H5P_DEFAULT, buf) >= 0;
        if (ok && widen) sio_widen(ti->t, scratch, dest, 0, total);
        if (ok && ti->t == SIO_BOOL) sio_widen(SIO_BOOL, dest, dest, 0, total);
        free(scratch);
        H5Tclose(mt);
        return ok;
    }

    {
        hid_t fspace = H5Dget_space(obj);
        int64_t rowelems = 1, rows = (int64_t)counts[0], done = 0, per;
        int ax;
        void* scratch = NULL;
        hsize_t bstart[SIO_MAX_RANK], bcount[SIO_MAX_RANK];
        hid_t dcpl = H5Dget_create_plist(obj);
        hsize_t chunk[SIO_MAX_RANK];
        bool chunked = dcpl >= 0 && H5Pget_layout(dcpl) == H5D_CHUNKED &&
                       H5Pget_chunk(dcpl, r, chunk) == r;
        if (dcpl >= 0) H5Pclose(dcpl);
        for (ax = 1; ax < r; ax++) rowelems *= (int64_t)counts[ax];
        if (rowelems == 0) rowelems = 1;
        per = (widen ? H5_WIDEN_BLOCK : H5_DIRECT_BLOCK) / (int64_t)(rowelems * (int64_t)msz);
        if (per < 1) per = 1;
        /* Chunk-aligned blocks: a chunk is decompressed once. */
        if (chunked && strides[0] == 1 && (int64_t)chunk[0] > 0) {
            int64_t c0 = (int64_t)chunk[0];
            per = per < c0 ? c0 : (per / c0) * c0;
        }
        if (per > rows) per = rows;
        if (widen) {
            scratch = malloc((size_t)per * (size_t)rowelems * msz);
            if (!scratch) { H5Sclose(fspace); H5Tclose(mt); return false; }
        }
        for (ax = 0; ax < r; ax++) { bstart[ax] = starts[ax]; bcount[ax] = counts[ax]; }
        while (done < rows && ok) {
            int64_t nb = rows - done < per ? rows - done : per;
            hid_t mspace;
            void* target;
            bstart[0] = starts[0] + (hsize_t)done * strides[0];
            bcount[0] = (hsize_t)nb;
            if (H5Sselect_hyperslab(fspace, H5S_SELECT_SET, bstart, strides, bcount, NULL) < 0) { ok = false; break; }
            mspace = H5Screate_simple(r, bcount, NULL);
            target = widen ? scratch : (char*)dest + (size_t)(done * rowelems) * dsz;
            ok = H5Dread(obj, mt, mspace, fspace, H5P_DEFAULT, target) >= 0;
            H5Sclose(mspace);
            if (ok && widen) sio_widen(ti->t, scratch, dest, done * rowelems, nb * rowelems);
            if (ok && ti->t == SIO_BOOL)
                sio_widen(SIO_BOOL, (char*)dest + done * rowelems, dest, done * rowelems, nb * rowelems);
            done += nb;
            if (done < rows && sio_should_stop()) { *stopped = true; ok = false; }
        }
        free(scratch);
        H5Sclose(fspace);
    }
    H5Tclose(mt);
    return ok;
}

/* A dataset whose filter pipeline names a filter this libhdf5 lacks (h5py's
 * LZF, a plugin) is not corrupt: say which filter. True when reported. */
static bool report_missing_filter(hid_t obj, bool is_attr, const char* what)
{
    hid_t dcpl;
    int nf, i;
    bool done = false;
    if (is_attr) return false;
    dcpl = H5Dget_create_plist(obj);
    if (dcpl < 0) return false;
    nf = H5Pget_nfilters(dcpl);
    for (i = 0; i < nf && !done; i++) {
        unsigned flags = 0, cd[8];
        size_t ncd = 8;
        char name[64];
        H5Z_filter_t id = H5Pget_filter2(dcpl, (unsigned)i, &flags, &ncd, cd, sizeof name, name, NULL);
        if (id >= 0 && H5Zfilter_avail(id) <= 0) {
            name[sizeof name - 1] = '\0';
            mth_message("Import", "fmterr", "Cannot read the data of %s: it is compressed with HDF5 filter %d%s%s%s, which this libhdf5 does not have.",
                        what, (int)id, name[0] ? " (" : "", name, name[0] ? ")" : "");
            done = true;
        }
    }
    H5Pclose(dcpl);
    return done;
}

/* Strings of a dataset (whole or a regular selection) or attribute, as a
 * malloc'd array of malloc'd strings. */
static char** read_strings(hid_t obj, bool is_attr, const H5TypeInfo* ti, hid_t ft, int r,
                           const hsize_t* starts, const hsize_t* strides, const hsize_t* counts, int64_t n)
{
    char** out = (char**)calloc((size_t)(n ? n : 1), sizeof(char*));
    hid_t mt, fspace = -1, mspace = -1;
    int64_t k;
    bool ok;
    (void)ft;
    if (!out) return NULL;
    mt = H5Tcopy(H5T_C_S1);
    H5Tset_cset(mt, ti->cset);
    if (!is_attr && r > 0) {
        fspace = H5Dget_space(obj);
        H5Sselect_hyperslab(fspace, H5S_SELECT_SET, starts, strides, counts, NULL);
        mspace = H5Screate_simple(r, counts, NULL);
    }
    if (ti->vlen) {
        char** raw = (char**)calloc((size_t)(n ? n : 1), sizeof(char*));
        H5Tset_size(mt, H5T_VARIABLE);
        if (!raw) { free(out); H5Tclose(mt); return NULL; }
        if (is_attr) ok = H5Aread(obj, mt, raw) >= 0;
        else ok = H5Dread(obj, mt, mspace >= 0 ? mspace : H5S_ALL, fspace >= 0 ? fspace : H5S_ALL,
                          H5P_DEFAULT, raw) >= 0;
        for (k = 0; ok && k < n; k++) {
            const char* s = raw[k] ? raw[k] : "";
            out[k] = (char*)malloc(strlen(s) + 1);
            if (out[k]) strcpy(out[k], s);
        }
        if (ok) {
            hid_t sp = is_attr ? H5Aget_space(obj) : (mspace >= 0 ? H5Scopy(mspace) : H5Dget_space(obj));
#if H5_VERSION_GE(1, 12, 0)
            H5Treclaim(mt, sp, H5P_DEFAULT, raw);
#else
            H5Dvlen_reclaim(mt, sp, H5P_DEFAULT, raw);
#endif
            H5Sclose(sp);
        }
        free(raw);
    } else {
        size_t sz = ti->str_size;
        char* raw;
        /* the string size comes from the file (up to 4 GB a string) */
        if (!mth_alloc2_ok(n ? n : 1, (int64_t)sz + 1, 1)) {
            free(out); H5Tclose(mt);
            mth_message("General", "nomem",
                        "The current computation was aborted because there was insufficient memory available to complete the computation.");
            return NULL;
        }
        raw = (char*)malloc((size_t)(n ? n : 1) * sz + 1);
        H5Tset_size(mt, sz);
        H5Tset_strpad(mt, ti->pad);
        if (!raw) { free(out); H5Tclose(mt); return NULL; }
        if (is_attr) ok = H5Aread(obj, mt, raw) >= 0;
        else ok = H5Dread(obj, mt, mspace >= 0 ? mspace : H5S_ALL, fspace >= 0 ? fspace : H5S_ALL,
                          H5P_DEFAULT, raw) >= 0;
        for (k = 0; ok && k < n; k++) {
            const char* s = raw + (size_t)k * sz;
            size_t len = 0;
            while (len < sz && s[len]) len++;
            if (ti->pad == H5T_STR_SPACEPAD) while (len > 0 && s[len - 1] == ' ') len--;
            out[k] = (char*)malloc(len + 1);
            if (out[k]) { memcpy(out[k], s, len); out[k][len] = '\0'; }
        }
        free(raw);
    }
    if (mspace >= 0) H5Sclose(mspace);
    if (fspace >= 0) H5Sclose(fspace);
    H5Tclose(mt);
    if (!ok) { for (k = 0; k < n; k++) free(out[k]); free(out); return NULL; }
    return out;
}

static void free_strings(char** s, int64_t n)
{
    int64_t k;
    if (!s) return;
    for (k = 0; k < n; k++) free(s[k]);
    free(s);
}

static Expr* type_fail(const char* path, const H5TypeInfo* ti)
{
    mth_message("Import", "h5type", "The dataset %s holds %s, which has no faithful in-memory form.",
                path, ti->why[0] ? ti->why : "an unsupported type");
    return sio_failed();
}

/* Read a whole object (dataset or attribute) or a slab of a dataset. */
static Expr* read_object(hid_t obj, bool is_attr, const char* what, SioSlab* slab, const SioRequest* rq)
{
    hid_t ft = is_attr ? H5Aget_type(obj) : H5Dget_type(obj);
    hid_t sp = is_attr ? H5Aget_space(obj) : H5Dget_space(obj);
    H5TypeInfo ti;
    int r, ax, orank = 0;
    hsize_t hd[SIO_MAX_RANK];
    int64_t dims[SIO_MAX_RANK], odims[SIO_MAX_RANK], total;
    hsize_t starts[SIO_MAX_RANK], strides[SIO_MAX_RANK], counts[SIO_MAX_RANK];
    Expr* out = NULL;
    bool nomem = false, stopped = false;
    SioSlab whole;

    if (ft < 0 || sp < 0) {
        if (ft >= 0) H5Tclose(ft);
        if (sp >= 0) H5Sclose(sp);
        mth_message("Import", "fmterr", "Cannot import data as HDF5 format.");
        return sio_failed();
    }
    classify(ft, &ti);
    if (ti.t == SIO_NONE) { H5Tclose(ft); H5Sclose(sp); return type_fail(what, &ti); }
    if (H5Sget_simple_extent_type(sp) == H5S_NULL) {
        H5Tclose(ft); H5Sclose(sp);
        return sio_list(NULL, 0);
    }
    r = H5Sget_simple_extent_ndims(sp);
    if (r < 0 || r > SIO_MAX_RANK) {
        H5Tclose(ft); H5Sclose(sp);
        mth_message("Import", "fmterr", "Cannot import data as HDF5 format.");
        return sio_failed();
    }
    H5Sget_simple_extent_dims(sp, hd, NULL);
    H5Sclose(sp);
    for (ax = 0; ax < r; ax++) {
        if (hd[ax] > (hsize_t)INT64_MAX) {
            H5Tclose(ft);
            mth_message("Import", "fmterr", "Cannot import data as HDF5 format: %s has a dimension past 2^63.", what);
            return sio_failed();
        }
        dims[ax] = (int64_t)hd[ax];
    }
    if (!slab) { memset(&whole, 0, sizeof whole); slab = &whole; }
    if (!sio_slab_resolve(slab, r, dims, odims, &orank)) { H5Tclose(ft); return sio_failed(); }

    /* The box to read: LIST axes read their bounding range, then gather. */
    for (ax = 0; ax < r; ax++) {
        starts[ax] = (hsize_t)slab->sel[ax].start;
        strides[ax] = (hsize_t)slab->sel[ax].stride;
        counts[ax] = (hsize_t)slab->sel[ax].count;
    }
    total = sio_count(orank, odims);
    if (total < 0) { H5Tclose(ft); mth_message("Import", "fmterr", "Cannot import data as HDF5 format."); return sio_failed(); }

    if (ti.t == SIO_STRING) {
        int64_t boxn = 1;
        char** s;
        for (ax = 0; ax < r; ax++) boxn *= (int64_t)counts[ax];
        if (!mth_alloc_ok(boxn, sizeof(char*), NULL)) { H5Tclose(ft); return mth_nomem_abort(); }
        s = read_strings(obj, is_attr, &ti, ft, r, starts, strides, counts, boxn);
        H5Tclose(ft);
        if (!s) { mth_message("Import", "fmterr", "Cannot read the strings of %s.", what); return sio_failed(); }
        if (!sio_slab_is_regular(slab, r)) {
            char** g = (char**)malloc((size_t)(total ? total : 1) * sizeof(char*));
            int64_t bd[SIO_MAX_RANK];
            for (ax = 0; ax < r; ax++) bd[ax] = (int64_t)counts[ax];
            if (g) {
                sio_slab_gather(slab, r, bd, s, g, sizeof(char*));
                out = sio_strings(g, orank, odims);
                free(g);
            }
        } else {
            out = sio_strings(s, orank, odims);
        }
        free_strings(s, boxn);
        return out ? out : sio_failed();
    }

    {
        NDType dt = sio_mem_dtype(ti.t);
        size_t esz = ti.t == SIO_U64 ? 8 : ndt_elem_size(dt);
        bool regular = sio_slab_is_regular(slab, r);
        int64_t boxn = 1;
        void* dest;
        void* box = NULL;
        for (ax = 0; ax < r; ax++) {
            if (ci_mul_i64(boxn, (int64_t)counts[ax], &boxn)) { H5Tclose(ft); return mth_nomem_abort(); }
        }
        dest = sio_buf_alloc(total, esz, &nomem);
        if (!dest) { H5Tclose(ft); return mth_nomem_exception(); }
        if (!regular) {
            box = sio_buf_alloc(boxn, esz, &nomem);
            if (!box) { free(dest); H5Tclose(ft); return mth_nomem_exception(); }
        }
        if (boxn > 0 &&
            !read_numeric(obj, is_attr, &ti, ft, r, starts, strides, counts, regular ? dest : box, boxn, &stopped)) {
            free(dest); free(box); H5Tclose(ft);
            if (stopped) return sio_failed();
            if (!report_missing_filter(obj, is_attr, what))
                mth_message("Import", "fmterr", "Cannot read the data of %s (the file may be truncated or corrupt).", what);
            return sio_failed();
        }
        H5Tclose(ft);
        if (!regular) {
            int64_t bd[SIO_MAX_RANK];
            for (ax = 0; ax < r; ax++) bd[ax] = (int64_t)counts[ax];
            sio_slab_gather(slab, r, bd, box, dest, esz);
            free(box);
        }
        if (ti.t == SIO_U64) return sio_wrap_u64((uint64_t*)dest, orank, odims, rq->array_type);
        out = sio_wrap(dest, dt, orank, odims, rq->array_type);
        return out;
    }
}

/* ------------------------------------------------------------- attributes */

typedef struct {
    Expr** keys;
    Expr** vals;
    size_t n, cap;
    const SioRequest* rq;
    const char* path;
} AttrAcc;

static herr_t attr_cb(hid_t loc, const char* name, const H5A_info_t* ai, void* op)
{
    AttrAcc* A = (AttrAcc*)op;
    hid_t a;
    Expr* v;
    char what[512];
    (void)ai;
    a = H5Aopen(loc, name, H5P_DEFAULT);
    if (a < 0) return 0;
    snprintf(what, sizeof what, "attribute %s of %s", name, A->path);
    mth_msg_suppress_push();       /* an attribute we cannot read is skipped, not fatal */
    v = read_object(a, true, what, NULL, A->rq);
    mth_msg_suppress_pop();
    H5Aclose(a);
    if (A->n == A->cap) {
        size_t nc = A->cap ? 2 * A->cap : 8;
        Expr** k = (Expr**)realloc(A->keys, nc * sizeof(Expr*));
        Expr** w;
        if (!k) { expr_free(v); return -1; }
        A->keys = k;
        w = (Expr**)realloc(A->vals, nc * sizeof(Expr*));
        if (!w) { expr_free(v); return -1; }
        A->vals = w;
        A->cap = nc;
    }
    A->keys[A->n] = expr_new_string(name);
    A->vals[A->n] = v;
    A->n++;
    return 0;
}

static Expr* attrs_of(hid_t file, const char* path, const SioRequest* rq)
{
    AttrAcc A;
    hid_t obj = H5Oopen(file, path, H5P_DEFAULT);
    hsize_t idx = 0;
    if (obj < 0) return NULL;
    memset(&A, 0, sizeof A);
    A.rq = rq;
    A.path = path;
    H5Aiterate2(obj, H5_INDEX_NAME, H5_ITER_INC, &idx, attr_cb, &A);
    H5Oclose(obj);
    {
        Expr* out = sio_assoc(A.keys, A.vals, A.n);
        free(A.keys);
        free(A.vals);
        return out;
    }
}

/* --------------------------------------------------------- dataset facts */

static Expr* encoding_of(hid_t ds)
{
    hid_t dcpl = H5Dget_create_plist(ds);
    int nf, i;
    Expr* items[16];
    size_t n = 0;
    if (dcpl < 0) return expr_new_string("None");
    nf = H5Pget_nfilters(dcpl);
    for (i = 0; i < nf && n < 16; i++) {
        unsigned flags = 0, cd[8];
        size_t ncd = 8;
        char nm[64];
        unsigned cfg = 0;
        H5Z_filter_t f = H5Pget_filter2(dcpl, (unsigned)i, &flags, &ncd, cd, sizeof nm, nm, &cfg);
        const char* s;
        char buf[32];
        switch (f) {
        case H5Z_FILTER_DEFLATE: s = "GZIP"; break;
        case H5Z_FILTER_SHUFFLE: s = "Shuffle"; break;
        case H5Z_FILTER_FLETCHER32: s = "Fletcher32"; break;
        case H5Z_FILTER_SZIP: s = "SZIP"; break;
        case H5Z_FILTER_NBIT: s = "NBit"; break;
        case H5Z_FILTER_SCALEOFFSET: s = "ScaleOffset"; break;
        case 32015: s = "Zstd"; break;
        case 32001: s = "Blosc"; break;
        case 32004: s = "LZ4"; break;
        case 307: s = "BZIP2"; break;
        default: snprintf(buf, sizeof buf, "Filter%d", (int)f); s = buf; break;
        }
        items[n++] = expr_new_string(s);
    }
    H5Pclose(dcpl);
    if (n == 0) return expr_new_string("None");
    if (n == 1) { Expr* one = items[0]; return one; }
    return sio_list(items, n);
}

static Expr* chunks_of(hid_t ds)
{
    hid_t dcpl = H5Dget_create_plist(ds);
    Expr* out;
    if (dcpl < 0) return expr_new_symbol(SYM_None);
    if (H5Pget_layout(dcpl) == H5D_CHUNKED) {
        hsize_t c[SIO_MAX_RANK];
        int64_t d[SIO_MAX_RANK];
        int r = H5Pget_chunk(dcpl, SIO_MAX_RANK, c), i;
        for (i = 0; i < r; i++) d[i] = (int64_t)c[i];
        out = sio_dims_expr(r < 0 ? 0 : r, d);
    } else {
        out = expr_new_symbol(SYM_None);
    }
    H5Pclose(dcpl);
    return out;
}

static Expr* dims_of(hid_t ds)
{
    hid_t sp = H5Dget_space(ds);
    hsize_t hd[SIO_MAX_RANK];
    int64_t d[SIO_MAX_RANK];
    int r, i;
    if (sp < 0) return sio_failed();
    if (H5Sget_simple_extent_type(sp) == H5S_NULL) { H5Sclose(sp); return sio_dims_expr(1, (int64_t[]){0}); }
    r = H5Sget_simple_extent_ndims(sp);
    if (r < 0 || r > SIO_MAX_RANK) r = 0;
    H5Sget_simple_extent_dims(sp, hd, NULL);
    for (i = 0; i < r; i++) d[i] = (int64_t)hd[i];
    H5Sclose(sp);
    return sio_dims_expr(r, d);
}

static Expr* format_of(hid_t ds)
{
    hid_t ft = H5Dget_type(ds);
    H5TypeInfo ti;
    Expr* out;
    if (ft < 0) return sio_failed();
    classify(ft, &ti);
    if (ti.t != SIO_NONE) out = expr_new_string(sio_type_name(ti.t));
    else {
        H5T_class_t c = H5Tget_class(ft);
        out = expr_new_string(c == H5T_COMPOUND ? "Compound" : c == H5T_OPAQUE ? "Opaque" :
                              c == H5T_REFERENCE ? "Reference" : c == H5T_ENUM ? "Enumeration" :
                              c == H5T_VLEN ? "VariableLength" : c == H5T_BITFIELD ? "Bitfield" :
                              c == H5T_ARRAY ? "Array" : "Unknown");
    }
    H5Tclose(ft);
    return out;
}

/* ----------------------------------------------------------------- import */

typedef Expr* (*DsetFact)(hid_t ds);

/* <|path -> fact(dataset)|> over all datasets. */
static Expr* per_dataset(hid_t file, const H5List* L, DsetFact fact)
{
    Expr** keys = (Expr**)malloc((L->n ? L->n : 1) * sizeof(Expr*));
    Expr** vals = (Expr**)malloc((L->n ? L->n : 1) * sizeof(Expr*));
    size_t i, n = 0;
    Expr* out;
    if (!keys || !vals) { free(keys); free(vals); return mth_nomem_abort(); }
    for (i = 0; i < L->n; i++) {
        hid_t ds;
        if (L->is_group[i]) continue;
        ds = H5Dopen2(file, L->paths[i], H5P_DEFAULT);
        if (ds < 0) continue;
        keys[n] = expr_new_string(L->paths[i]);
        vals[n] = fact(ds);
        n++;
        H5Dclose(ds);
    }
    out = sio_assoc(keys, vals, n);
    free(keys);
    free(vals);
    return out;
}

static Expr* read_dataset(hid_t file, const H5List* L, const char* name, SioSlab* slab, const SioRequest* rq)
{
    char* full = sio_full_path(name);
    hid_t ds;
    Expr* out;
    if (!full) return mth_nomem_abort();
    /* A path the listing does not hold (a second hard link to a group, a
     * soft link) still names a dataset if HDF5 resolves it to one. */
    (void)L;
    ds = H5Dopen2(file, full, H5P_DEFAULT);
    if (ds < 0) { out = sio_noelem(full, SIO_FMT_HDF5); free(full); return out; }
    out = read_object(ds, false, full, slab, rq);
    H5Dclose(ds);
    free(full);
    return out;
}

/* The k-th (1-based) dataset path, or NULL. */
static const char* nth_dataset(const H5List* L, int64_t k)
{
    size_t i;
    int64_t c = 0;
    for (i = 0; i < L->n; i++)
        if (!L->is_group[i] && ++c == k) return L->paths[i];
    return NULL;
}

static Expr* import_body(hid_t file, const SioRequest* rq)
{
    H5List L;
    Expr* out = NULL;
    const char* el = rq->elem;
    memset(&L, 0, sizeof L);
    (void)first_visit(&L, file);               /* a link back to the root is a cycle too */
    list_group(file, "/", &L);
    if (L.fail) { list_free(&L); return mth_nomem_abort(); }

    if (!el || strcmp(el, "Datasets") == 0) {
        if (rq->nelem_args == 0) {
            Expr** items = (Expr**)malloc((L.n ? L.n : 1) * sizeof(Expr*));
            size_t i, n = 0;
            for (i = 0; i < L.n; i++) if (!L.is_group[i]) items[n++] = expr_new_string(L.paths[i]);
            out = sio_list(items, n);
            free(items);
        } else {
            const Expr* sel = rq->elem_args[0];
            SioSlab slab;
            if (!sio_slab_parse(rq->elem_args + 1, rq->nelem_args - 1, &slab)) {
                list_free(&L);
                mth_message("Import", "hslab", "The part specification in the Import element is not valid.");
                return sio_failed();
            }
            if (sel->type == EXPR_STRING) {
                out = read_dataset(file, &L, sel->data.string, &slab, rq);
            } else if (sel->type == EXPR_INTEGER) {
                const char* p = nth_dataset(&L, sel->data.integer);
                out = p ? read_dataset(file, &L, p, &slab, rq) : sio_noelem("Datasets", SIO_FMT_HDF5);
            } else if (sel->type == EXPR_FUNCTION && sel->data.function.head->type == EXPR_SYMBOL &&
                       sel->data.function.head->data.symbol.name == SYM_List) {
                size_t i, n = sel->data.function.arg_count;
                Expr** items = (Expr**)malloc((n ? n : 1) * sizeof(Expr*));
                for (i = 0; i < n; i++) {
                    const Expr* s = sel->data.function.args[i];
                    /* the part spec applies to each dataset; resolving
                     * rewrites a spec in place, so each gets its own copy */
                    SioSlab each;
                    if (s->type != EXPR_STRING) items[i] = sio_noelem("Datasets", SIO_FMT_HDF5);
                    else if (!sio_slab_parse(rq->elem_args + 1, rq->nelem_args - 1, &each)) items[i] = sio_failed();
                    else { items[i] = read_dataset(file, &L, s->data.string, &each, rq); sio_slab_free(&each); }
                }
                out = sio_list(items, n);
                free(items);
            } else {
                out = sio_noelem("Datasets", SIO_FMT_HDF5);
            }
            sio_slab_free(&slab);
        }
    } else if (strcmp(el, "Data") == 0) {
        if (rq->nelem_args == 0) {
            Expr** keys = (Expr**)malloc((L.n ? L.n : 1) * sizeof(Expr*));
            Expr** vals = (Expr**)malloc((L.n ? L.n : 1) * sizeof(Expr*));
            size_t i, n = 0;
            bool fail = false;
            for (i = 0; i < L.n && !fail; i++) {
                if (L.is_group[i]) continue;
                keys[n] = expr_new_string(L.paths[i]);
                vals[n] = read_dataset(file, &L, L.paths[i], NULL, rq);
                if (vals[n]->type == EXPR_SYMBOL && vals[n]->data.symbol.name == SYM_DollarFailed &&
                    sio_should_stop()) fail = true;
                n++;
            }
            out = sio_assoc(keys, vals, n);
            free(keys);
            free(vals);
        } else {
            const Expr* sel = rq->elem_args[0];
            SioSlab slab;
            if (!sio_slab_parse(rq->elem_args + 1, rq->nelem_args - 1, &slab)) {
                list_free(&L);
                mth_message("Import", "hslab", "The part specification in the Import element is not valid.");
                return sio_failed();
            }
            if (sel->type == EXPR_INTEGER) {
                const char* p = nth_dataset(&L, sel->data.integer);
                out = p ? read_dataset(file, &L, p, &slab, rq) : sio_noelem("Data", SIO_FMT_HDF5);
            } else if (sel->type == EXPR_STRING) {
                out = read_dataset(file, &L, sel->data.string, &slab, rq);
            } else {
                out = sio_noelem("Data", SIO_FMT_HDF5);
            }
            sio_slab_free(&slab);
        }
    } else if (strcmp(el, "Attributes") == 0) {
        if (rq->nelem_args >= 1 && rq->elem_args[0]->type == EXPR_STRING) {
            char* full = sio_full_path(rq->elem_args[0]->data.string);
            out = full ? attrs_of(file, full, rq) : NULL;
            if (!out) out = sio_noelem(full ? full : "Attributes", SIO_FMT_HDF5);
            free(full);
        } else {
            Expr** keys = (Expr**)malloc((L.n + 1) * sizeof(Expr*));
            Expr** vals = (Expr**)malloc((L.n + 1) * sizeof(Expr*));
            size_t i, n = 0;
            keys[n] = expr_new_string("/");
            vals[n] = attrs_of(file, "/", rq);
            if (!vals[n]) vals[n] = sio_assoc(NULL, NULL, 0);
            n++;
            for (i = 0; i < L.n; i++) {
                Expr* a = attrs_of(file, L.paths[i], rq);
                if (!a) continue;
                keys[n] = expr_new_string(L.paths[i]);
                vals[n] = a;
                n++;
            }
            out = sio_assoc(keys, vals, n);
            free(keys);
            free(vals);
        }
    } else if (strcmp(el, "Groups") == 0) {
        Expr** items = (Expr**)malloc((L.n + 1) * sizeof(Expr*));
        size_t i, n = 0;
        items[n++] = expr_new_string("/");
        for (i = 0; i < L.n; i++) if (L.is_group[i]) items[n++] = expr_new_string(L.paths[i]);
        out = sio_list(items, n);
        free(items);
    } else if (strcmp(el, "Dimensions") == 0) {
        out = per_dataset(file, &L, dims_of);
    } else if (strcmp(el, "DataFormat") == 0) {
        out = per_dataset(file, &L, format_of);
    } else if (strcmp(el, "DataEncoding") == 0) {
        out = per_dataset(file, &L, encoding_of);
    } else if (strcmp(el, "ChunkDimensions") == 0) {
        out = per_dataset(file, &L, chunks_of);
    } else if (strcmp(el, "Summary") == 0) {
        size_t i, nd = 0, ng = 1;
        Expr* keys[4];
        Expr* vals[4];
        for (i = 0; i < L.n; i++) { if (L.is_group[i]) ng++; else nd++; }
        keys[0] = expr_new_string("Format"); vals[0] = expr_new_string("HDF5");
        keys[1] = expr_new_string("DatasetCount"); vals[1] = expr_new_integer((int64_t)nd);
        keys[2] = expr_new_string("GroupCount"); vals[2] = expr_new_integer((int64_t)ng);
        keys[3] = expr_new_string("FileSize"); vals[3] = expr_new_integer(sio_file_size(rq->path));
        out = sio_assoc(keys, vals, 4);
    } else {
        out = sio_noelem(el, SIO_FMT_HDF5);
    }
    list_free(&L);
    return out;
}

Expr* sio_hdf5_import(const SioRequest* rq)
{
    hid_t file;
    Expr* out;
    sio_lib_enter();
    file = H5Fopen(rq->path, H5F_ACC_RDONLY, H5P_DEFAULT);
    if (file < 0) {
        sio_lib_leave();
        mth_message("Import", "fmterr", "Cannot import data as HDF5 format.");
        return sio_failed();
    }
    out = import_body(file, rq);
    H5Fclose(file);
    sio_lib_leave();
    return out;
}

/* ----------------------------------------------------------------- export */

/* The standard little-endian file type for a file-side type (caller closes). */
static hid_t file_type(SioType t)
{
    hid_t ft;
    switch (t) {
    case SIO_I8: return H5Tcopy(H5T_STD_I8LE);
    case SIO_I16: return H5Tcopy(H5T_STD_I16LE);
    case SIO_I32: return H5Tcopy(H5T_STD_I32LE);
    case SIO_I64: return H5Tcopy(H5T_STD_I64LE);
    case SIO_U8: return H5Tcopy(H5T_STD_U8LE);
    case SIO_U16: return H5Tcopy(H5T_STD_U16LE);
    case SIO_U32: return H5Tcopy(H5T_STD_U32LE);
    case SIO_U64: return H5Tcopy(H5T_STD_U64LE);
    case SIO_F32: return H5Tcopy(H5T_IEEE_F32LE);
    case SIO_F64: return H5Tcopy(H5T_IEEE_F64LE);
    case SIO_C64: case SIO_C128: {
        size_t cs = t == SIO_C64 ? 4 : 8;
        ft = H5Tcreate(H5T_COMPOUND, 2 * cs);
        H5Tinsert(ft, "r", 0, t == SIO_C64 ? H5T_IEEE_F32LE : H5T_IEEE_F64LE);
        H5Tinsert(ft, "i", cs, t == SIO_C64 ? H5T_IEEE_F32LE : H5T_IEEE_F64LE);
        return ft;
    }
    case SIO_BOOL: {
        signed char v0 = 0, v1 = 1;
        ft = H5Tenum_create(H5T_NATIVE_INT8);
        H5Tenum_insert(ft, "FALSE", &v0);
        H5Tenum_insert(ft, "TRUE", &v1);
        return ft;
    }
    case SIO_STRING:
        ft = H5Tcopy(H5T_C_S1);
        H5Tset_size(ft, H5T_VARIABLE);
        H5Tset_cset(ft, H5T_CSET_UTF8);
        return ft;
    default:
        return -1;
    }
}

/* The native memory type of a buffer of file-side type t. */
static hid_t native_type(SioType t)
{
    hid_t m;
    switch (t) {
    case SIO_I8: return H5Tcopy(H5T_NATIVE_INT8);
    case SIO_I16: return H5Tcopy(H5T_NATIVE_INT16);
    case SIO_I32: return H5Tcopy(H5T_NATIVE_INT32);
    case SIO_I64: return H5Tcopy(H5T_NATIVE_INT64);
    case SIO_U8: return H5Tcopy(H5T_NATIVE_UINT8);
    case SIO_U16: return H5Tcopy(H5T_NATIVE_UINT16);
    case SIO_U32: return H5Tcopy(H5T_NATIVE_UINT32);
    case SIO_U64: return H5Tcopy(H5T_NATIVE_UINT64);
    case SIO_F32: return H5Tcopy(H5T_NATIVE_FLOAT);
    case SIO_F64: return H5Tcopy(H5T_NATIVE_DOUBLE);
    case SIO_C64: case SIO_C128: {
        size_t cs = t == SIO_C64 ? 4 : 8;
        m = H5Tcreate(H5T_COMPOUND, 2 * cs);
        H5Tinsert(m, "r", 0, t == SIO_C64 ? H5T_NATIVE_FLOAT : H5T_NATIVE_DOUBLE);
        H5Tinsert(m, "i", cs, t == SIO_C64 ? H5T_NATIVE_FLOAT : H5T_NATIVE_DOUBLE);
        return m;
    }
    case SIO_BOOL: {
        signed char v0 = 0, v1 = 1;
        m = H5Tenum_create(H5T_NATIVE_UINT8);
        H5Tenum_insert(m, "FALSE", &v0);
        H5Tenum_insert(m, "TRUE", &v1);
        return m;
    }
    case SIO_STRING:
        m = H5Tcopy(H5T_C_S1);
        H5Tset_size(m, H5T_VARIABLE);
        H5Tset_cset(m, H5T_CSET_UTF8);
        return m;
    default:
        return -1;
    }
}

/* Automatic chunk: about 1 MiB, whole trailing axes first. */
static void auto_chunk(int r, const int64_t* dims, size_t esz, hsize_t* c)
{
    int64_t target = ((int64_t)1 << 20) / (int64_t)(esz ? esz : 1), prod = 1;
    int ax;
    if (target < 1) target = 1;
    for (ax = 0; ax < r; ax++) c[ax] = 1;
    for (ax = r - 1; ax >= 0; ax--) {
        int64_t d = dims[ax] > 0 ? dims[ax] : 1;
        if (prod * d <= target) { c[ax] = (hsize_t)d; prod *= d; }
        else { int64_t k = target / prod; c[ax] = (hsize_t)(k < 1 ? 1 : k); break; }
    }
}

/* Parse a DataEncoding value into filter flags. False after a message. */
static bool parse_encoding(const Expr* e, bool* gzip, bool* shuffle, bool* fletcher, const char* what)
{
    size_t i, n = 1;
    Expr* const* items = (Expr* const*)&e;
    if (!e) return true;
    if (e->type == EXPR_FUNCTION && e->data.function.head->type == EXPR_SYMBOL &&
        e->data.function.head->data.symbol.name == SYM_List) {
        items = e->data.function.args;
        n = e->data.function.arg_count;
    }
    for (i = 0; i < n; i++) {
        const Expr* it = items[i];
        const char* s = it->type == EXPR_STRING ? it->data.string : NULL;
        if (s && (strcmp(s, "GZIP") == 0 || strcmp(s, "Deflate") == 0)) *gzip = true;
        else if (s && strcmp(s, "Shuffle") == 0) *shuffle = true;
        else if (s && strcmp(s, "Fletcher32") == 0) *fletcher = true;
        else if (s && strcmp(s, "None") == 0) { }
        else {
            mth_message("Export", "enc", "The data encoding for %s must be \"None\", \"GZIP\", \"Shuffle\", "
                        "\"Fletcher32\" or a list of them.", what);
            return false;
        }
    }
    return true;
}

static bool write_attr_value(hid_t obj, const char* key, const Expr* val)
{
    SioView v;
    hid_t ft, mt, sp, a;
    bool ok;
    char what[256];
    snprintf(what, sizeof what, "attribute %s", key);
    if (!sio_view_of(val, what, false, &v)) return false;
    ft = file_type(v.type);
    mt = native_type(v.type);
    if (v.rank == 0) sp = H5Screate(H5S_SCALAR);
    else {
        hsize_t hd[SIO_MAX_RANK];
        int i;
        for (i = 0; i < v.rank; i++) hd[i] = (hsize_t)v.dims[i];
        sp = H5Screate_simple(v.rank, hd, NULL);
    }
    if (H5Aexists(obj, key) > 0) H5Adelete(obj, key);
    a = H5Acreate2(obj, key, ft, sp, H5P_DEFAULT, H5P_DEFAULT);
    ok = a >= 0;
    if (ok && v.count > 0) {
        const void* buf = v.type == SIO_STRING ? (const void*)v.strs : v.data;
        ok = H5Awrite(a, mt, buf) >= 0;
    }
    if (a >= 0) H5Aclose(a);
    H5Sclose(sp);
    H5Tclose(ft);
    H5Tclose(mt);
    sio_view_free(&v);
    if (!ok) mth_message("Export", "attr", "Cannot write the %s.", what);
    return ok;
}

static bool write_attrs(hid_t file, const SioAttrSpec* as, hid_t lcpl)
{
    Expr* const* r;
    size_t n, i;
    hid_t obj;
    bool ok = true;
    if (!sio_rules(as->attrs, &r, &n)) {
        if (!(as->attrs->type == EXPR_FUNCTION && as->attrs->data.function.arg_count == 2 &&
              as->attrs->data.function.head->type == EXPR_SYMBOL &&
              (as->attrs->data.function.head->data.symbol.name == SYM_Rule ||
               as->attrs->data.function.head->data.symbol.name == SYM_RuleDelayed))) {
            mth_message("Export", "attr", "The attributes of %s must be a list or Association of name -> value.", as->path);
            return false;
        }
        r = (Expr* const*)&as->attrs;
        n = 1;
    }
    if (strcmp(as->path, "/") != 0 && H5Lexists(file, as->path, H5P_DEFAULT) <= 0) {
        hid_t g = H5Gcreate2(file, as->path, lcpl, H5P_DEFAULT, H5P_DEFAULT);
        if (g >= 0) H5Gclose(g);
    }
    obj = H5Oopen(file, as->path, H5P_DEFAULT);
    if (obj < 0) {
        mth_message("Export", "attr", "Cannot open %s to write its attributes.", as->path);
        return false;
    }
    for (i = 0; i < n && ok; i++) {
        const char* k = sio_key_string(r[i]);
        if (!k) {
            mth_message("Export", "attr", "An attribute of %s is not named by a string.", as->path);
            ok = false;
            break;
        }
        ok = write_attr_value(obj, k, r[i]->data.function.args[1]);
    }
    H5Oclose(obj);
    return ok;
}

static bool write_dataset(hid_t file, const SioExportSpec* sp, const SioDsetSpec* d, hid_t lcpl)
{
    SioView v;
    SioType t, mt_src;
    hid_t ft = -1, mt = -1, space = -1, dcpl = -1, ds = -1;
    void* conv = NULL;
    bool same = false, ok = false, gzip = false, shuffle = false, fletcher = false;
    const void* buf;
    int ax;

    if (!sio_view_of(d->data, d->path, false, &v)) return false;
    t = d->type != SIO_NONE ? d->type : v.type;
    mt_src = t;
    if (t != v.type && v.count > 0) {
        /* Integer narrowing: range-checked, then converted in parallel
         * (sio_convert_for_write) -- faster than libhdf5's converter, which
         * works through a 1 MiB type-conversion buffer. Real targets that
         * cannot overflow: libhdf5's hard float -> double / int64 -> real
         * converters, in H5Dwrite. Double -> float can overflow, and
         * libhdf5 would write that silently: it goes through the checked
         * sio_convert_for_write. */
        if ((t == SIO_F32 || t == SIO_F64) && (v.type == SIO_F64 || v.type == SIO_F32 || v.type == SIO_I64) &&
            !(t == SIO_F32 && v.type == SIO_F64)) {
            mt_src = v.type;
        } else {
            conv = sio_convert_for_write(&v, t, d->path, &same);
            if (!conv && !same) { sio_view_free(&v); return false; }
        }
    }
    buf = conv ? conv : (v.type == SIO_STRING ? (const void*)v.strs : v.data);
    if (!parse_encoding(d->encoding, &gzip, &shuffle, &fletcher, d->path)) goto done;
    if (sp->compression > 0) gzip = true;

    ft = file_type(t);
    mt = native_type(mt_src);
    if (v.rank == 0) space = H5Screate(H5S_SCALAR);
    else {
        hsize_t hd[SIO_MAX_RANK];
        for (ax = 0; ax < v.rank; ax++) hd[ax] = (hsize_t)v.dims[ax];
        space = H5Screate_simple(v.rank, hd, NULL);
    }
    dcpl = H5Pcreate(H5P_DATASET_CREATE);
    if (v.rank > 0 && v.count > 0 && (gzip || shuffle || fletcher || d->chunks)) {
        hsize_t c[SIO_MAX_RANK];
        size_t esz = t == SIO_STRING ? sizeof(char*) : sio_type_size(t);
        auto_chunk(v.rank, v.dims, esz, c);
        if (!sio_chunks_ok(d->chunks, v.rank, d->path)) goto done;
        if (d->chunks && d->chunks->type == EXPR_FUNCTION &&
            (int)d->chunks->data.function.arg_count == v.rank) {
            for (ax = 0; ax < v.rank; ax++) {
                const Expr* ce = d->chunks->data.function.args[ax];
                if (ce->type == EXPR_INTEGER && ce->data.integer >= 1)
                    c[ax] = (hsize_t)(ce->data.integer < v.dims[ax] ? ce->data.integer : (v.dims[ax] > 0 ? v.dims[ax] : 1));
            }
        }
        H5Pset_chunk(dcpl, v.rank, c);
        if (fletcher) H5Pset_fletcher32(dcpl);
        if (shuffle) H5Pset_shuffle(dcpl);
        if (gzip) H5Pset_deflate(dcpl, (unsigned)(sp->compression > 0 ? sp->compression : 6));
    }
    if (sp->append && H5Lexists(file, d->path, H5P_DEFAULT) > 0) H5Ldelete(file, d->path, H5P_DEFAULT);
    ds = H5Dcreate2(file, d->path, ft, space, lcpl, dcpl, H5P_DEFAULT);
    if (ds < 0) {
        mth_message("Export", "h5write", "Cannot create the dataset %s (does it already exist?).", d->path);
        goto done;
    }
    ok = v.count == 0 || H5Dwrite(ds, mt, H5S_ALL, H5S_ALL, H5P_DEFAULT, buf) >= 0;
    if (!ok) mth_message("Export", "h5write", "Cannot write the dataset %s.", d->path);
done:
    if (ds >= 0) H5Dclose(ds);
    if (dcpl >= 0) H5Pclose(dcpl);
    if (space >= 0) H5Sclose(space);
    if (ft >= 0) H5Tclose(ft);
    if (mt >= 0) H5Tclose(mt);
    free(conv);
    sio_view_free(&v);
    return ok;
}

Expr* sio_hdf5_export(const SioRequest* rq)
{
    SioExportSpec sp;
    hid_t file, lcpl;
    size_t i;
    bool ok = true;

    if (!sio_export_spec_parse(rq, &sp)) return sio_failed();
    sio_lib_enter();
    if (sp.append) {
        FILE* probe = fopen(rq->path, "rb");
        if (probe) { fclose(probe); file = H5Fopen(rq->path, H5F_ACC_RDWR, H5P_DEFAULT); }
        else file = H5Fcreate(rq->write_path, H5F_ACC_TRUNC, H5P_DEFAULT, H5P_DEFAULT);
    } else {
        file = H5Fcreate(rq->write_path, H5F_ACC_TRUNC, H5P_DEFAULT, H5P_DEFAULT);
    }
    if (file < 0) {
        sio_lib_leave();
        sio_export_spec_free(&sp);
        mth_message("Export", "noopen", "Cannot open %s.", rq->path);
        return sio_failed();
    }
    lcpl = H5Pcreate(H5P_LINK_CREATE);
    H5Pset_create_intermediate_group(lcpl, 1);
    for (i = 0; i < sp.ndsets && ok; i++) ok = write_dataset(file, &sp, &sp.dsets[i], lcpl);
    for (i = 0; i < sp.nattrs && ok; i++) ok = write_attrs(file, &sp.attrs[i], lcpl);
    H5Pclose(lcpl);
    if (H5Fclose(file) < 0 && ok) {
        mth_message("Export", "h5write", "Cannot finish writing %s.", rq->path);
        ok = false;
    }
    sio_lib_leave();
    sio_export_spec_free(&sp);
    if (!ok) return sio_failed();
    return expr_new_string(rq->path);
}

#endif /* USE_HDF5 */
