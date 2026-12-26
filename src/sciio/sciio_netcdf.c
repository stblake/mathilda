/* sciio_netcdf.c -- netCDF Import and Export through the libnetcdf C API.
 *
 * Reads every netCDF flavour libnetcdf does (netCDF-4 / HDF5-based, the
 * netCDF-4 classic model, classic, 64-bit offset, CDF5); writes netCDF-4.
 * Variables are datasets named by path ("/temp", "/grp/v"); groups,
 * dimensions (shared, named), attributes and the CF missing-value conventions
 * are read on their own terms (docs/design/scientific_io.md, sections 3.2 and 5).
 *
 * Numeric variables are read with one nc_get_vara / nc_get_vars call per
 * block straight into the final ndarray buffer: libnetcdf's typed getters do
 * the exact widening (nc_get_vara_longlong for every integer type), floats and
 * doubles are read at their own width. Complex numbers use the compound
 * convention {r, i}; a character variable is a string per its last axis.
 *
 * Every libnetcdf call runs between sio_lib_enter/leave.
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

const char* const sio_netcdf_elements[] = {
    "Attributes", "Data", "DataFormat", "Datasets", "DimensionNames", "Dimensions",
    "Groups", "Metadata", "NamedDimensions", "Summary", "Version", NULL
};

#ifndef USE_NETCDF

Expr* sio_netcdf_import(const SioRequest* rq) { return sio_nolib(rq, "libnetcdf"); }
Expr* sio_netcdf_export(const SioRequest* rq) { return sio_nolib(rq, "libnetcdf"); }

#else /* USE_NETCDF */

#include <netcdf.h>

#define NC_BLOCK ((int64_t)64 << 20)
#define NC_WIDEN_BLOCK ((int64_t)16 << 20)

static Expr* nc_fail(const char* path)
{
    (void)path;
    mth_message("Import", "fmterr", "Cannot import data as NetCDF format.");
    return sio_failed();
}

/* ------------------------------------------------------------- variables */

typedef struct {
    int grp, varid;
    char* path;
} NcVar;

typedef struct {
    NcVar* v;
    size_t n, cap;
    int* grps;          /* group ids, root first */
    char** gpaths;
    size_t ng, gcap;
} NcList;

static void nclist_free(NcList* L)
{
    size_t i;
    for (i = 0; i < L->n; i++) free(L->v[i].path);
    for (i = 0; i < L->ng; i++) free(L->gpaths[i]);
    free(L->v); free(L->grps); free(L->gpaths);
    memset(L, 0, sizeof *L);
}

static char* join_path(const char* prefix, const char* name)
{
    size_t pl = strlen(prefix), nl = strlen(name);
    char* p = (char*)malloc(pl + nl + 2);
    if (!p) return NULL;
    if (pl == 1) { p[0] = '/'; memcpy(p + 1, name, nl + 1); }
    else { memcpy(p, prefix, pl); p[pl] = '/'; memcpy(p + pl + 1, name, nl + 1); }
    return p;
}

static bool list_group(int grp, const char* gpath, NcList* L, int depth)
{
    int nv = 0, ng = 0, i;
    int* ids;
    if (depth > 64) return true;
    if (L->ng == L->gcap) {
        size_t nc = L->gcap ? 2 * L->gcap : 8;
        int* g = (int*)realloc(L->grps, nc * sizeof(int));
        char** gp;
        if (!g) return false;
        L->grps = g;
        gp = (char**)realloc(L->gpaths, nc * sizeof(char*));
        if (!gp) return false;
        L->gpaths = gp;
        L->gcap = nc;
    }
    L->grps[L->ng] = grp;
    L->gpaths[L->ng] = (char*)malloc(strlen(gpath) + 1);
    if (!L->gpaths[L->ng]) return false;
    strcpy(L->gpaths[L->ng], gpath);
    L->ng++;

    if (nc_inq_varids(grp, &nv, NULL) != NC_NOERR) return true;
    ids = (int*)malloc((size_t)(nv ? nv : 1) * sizeof(int));
    if (!ids) return false;
    nc_inq_varids(grp, &nv, ids);
    for (i = 0; i < nv; i++) {
        char name[NC_MAX_NAME + 1];
        if (nc_inq_varname(grp, ids[i], name) != NC_NOERR) continue;
        if (L->n == L->cap) {
            size_t nc = L->cap ? 2 * L->cap : 16;
            NcVar* v = (NcVar*)realloc(L->v, nc * sizeof(NcVar));
            if (!v) { free(ids); return false; }
            L->v = v;
            L->cap = nc;
        }
        L->v[L->n].grp = grp;
        L->v[L->n].varid = ids[i];
        L->v[L->n].path = join_path(gpath, name);
        if (!L->v[L->n].path) { free(ids); return false; }
        L->n++;
    }
    free(ids);

    if (nc_inq_grps(grp, &ng, NULL) == NC_NOERR && ng > 0) {
        int* gids = (int*)malloc((size_t)ng * sizeof(int));
        if (!gids) return false;
        nc_inq_grps(grp, &ng, gids);
        for (i = 0; i < ng; i++) {
            char name[NC_MAX_NAME + 1];
            char* sub;
            if (nc_inq_grpname(gids[i], name) != NC_NOERR) continue;
            sub = join_path(gpath, name);
            if (!sub) { free(gids); return false; }
            if (!list_group(gids[i], sub, L, depth + 1)) { free(sub); free(gids); return false; }
            free(sub);
        }
        free(gids);
    }
    return true;
}

static const NcVar* find_var(const NcList* L, const char* name)
{
    char* full = sio_full_path(name);
    size_t i;
    const NcVar* hit = NULL;
    if (!full) return NULL;
    for (i = 0; i < L->n; i++) if (strcmp(L->v[i].path, full) == 0) { hit = &L->v[i]; break; }
    free(full);
    return hit;
}

/* ------------------------------------------------------------ type mapping */

typedef struct {
    SioType t;          /* SIO_STRING for NC_STRING and NC_CHAR */
    bool is_char;       /* NC_CHAR: strings along the last axis */
    nc_type xtype;
    size_t csize;       /* complex compound: component size */
    char why[96];
} NcTypeInfo;

static void nc_classify(int grp, nc_type xt, NcTypeInfo* ti)
{
    memset(ti, 0, sizeof *ti);
    ti->xtype = xt;
    switch (xt) {
    case NC_BYTE: ti->t = SIO_I8; return;
    case NC_UBYTE: ti->t = SIO_U8; return;
    case NC_SHORT: ti->t = SIO_I16; return;
    case NC_USHORT: ti->t = SIO_U16; return;
    case NC_INT: ti->t = SIO_I32; return;
    case NC_UINT: ti->t = SIO_U32; return;
    case NC_INT64: ti->t = SIO_I64; return;
    case NC_UINT64: ti->t = SIO_U64; return;
    case NC_FLOAT: ti->t = SIO_F32; return;
    case NC_DOUBLE: ti->t = SIO_F64; return;
    case NC_STRING: ti->t = SIO_STRING; return;
    case NC_CHAR: ti->t = SIO_STRING; ti->is_char = true; return;
    default: break;
    }
    {
        /* user-defined: a compound {r, i} of two equal float types is complex */
        char nm[NC_MAX_NAME + 1];
        size_t size = 0, nf = 0;
        int cls = 0;
        if (nc_inq_user_type(grp, xt, nm, &size, NULL, &nf, &cls) == NC_NOERR && cls == NC_COMPOUND && nf == 2) {
            char n0[NC_MAX_NAME + 1], n1[NC_MAX_NAME + 1];
            size_t o0 = 0, o1 = 0;
            nc_type t0 = 0, t1 = 0;
            int nd0 = 0, nd1 = 0;
            if (nc_inq_compound_field(grp, xt, 0, n0, &o0, &t0, &nd0, NULL) == NC_NOERR &&
                nc_inq_compound_field(grp, xt, 1, n1, &o1, &t1, &nd1, NULL) == NC_NOERR &&
                nd0 == 0 && nd1 == 0 && t0 == t1 && (t0 == NC_FLOAT || t0 == NC_DOUBLE)) {
                size_t cs = t0 == NC_FLOAT ? 4 : 8;
                bool ri = (strcmp(n0, "r") == 0 || strcmp(n0, "real") == 0 || strcmp(n0, "re") == 0) &&
                          (strcmp(n1, "i") == 0 || strcmp(n1, "imag") == 0 || strcmp(n1, "im") == 0);
                if (ri && o0 == 0 && o1 == cs && size == 2 * cs) {
                    ti->t = cs == 4 ? SIO_C64 : SIO_C128;
                    ti->csize = cs;
                    return;
                }
            }
            snprintf(ti->why, sizeof ti->why, "a compound type other than a complex number {r, i}");
        } else {
            snprintf(ti->why, sizeof ti->why, "%s",
                     cls == NC_VLEN ? "a variable-length type" : cls == NC_OPAQUE ? "an opaque type" :
                     cls == NC_ENUM ? "an enumeration" : "an unsupported type");
        }
    }
    ti->t = SIO_NONE;
}

static const char* nc_type_name(const NcTypeInfo* ti)
{
    if (ti->is_char) return "Character8";
    if (ti->t == SIO_NONE) return "Compound";
    return sio_type_name(ti->t);
}

/* -------------------------------------------------------------- attributes */

static Expr* read_att(int grp, int varid, const char* name, const SioRequest* rq)
{
    nc_type xt;
    size_t len;
    bool nomem;
    if (nc_inq_att(grp, varid, name, &xt, &len) != NC_NOERR) return sio_failed();
    if (xt == NC_CHAR) {
        char* s = (char*)malloc(len + 1);
        Expr* out;
        if (!s) return mth_nomem_abort();
        if (len) nc_get_att_text(grp, varid, name, s);
        s[len] = '\0';
        while (len > 0 && s[len - 1] == '\0') len--;
        out = expr_new_string_n(s, len);
        free(s);
        return out;
    }
    if (xt == NC_STRING) {
        char** s = (char**)calloc(len ? len : 1, sizeof(char*));
        Expr* out;
        int64_t d = (int64_t)len;
        if (!s) return mth_nomem_abort();
        nc_get_att_string(grp, varid, name, s);
        out = len == 1 ? expr_new_string(s[0] ? s[0] : "") : sio_strings(s, 1, &d);
        nc_free_string(len, s);
        free(s);
        return out;
    }
    {
        NcTypeInfo ti;
        NDType dt;
        void* buf;
        int64_t d = (int64_t)len;
        nc_classify(grp, xt, &ti);
        if (ti.t == SIO_NONE) return expr_new_string("<unsupported attribute type>");
        if (ti.t == SIO_U64) {
            uint64_t* u = (uint64_t*)sio_buf_alloc((int64_t)len, 8, &nomem);
            if (!u) return mth_nomem_exception();
            nc_get_att_ulonglong(grp, varid, name, (unsigned long long*)u);
            return sio_wrap_u64(u, len == 1 ? 0 : 1, &d, rq->array_type);
        }
        dt = sio_mem_dtype(ti.t);
        buf = sio_buf_alloc((int64_t)len, ndt_elem_size(dt), &nomem);
        if (!buf) return mth_nomem_exception();
        if (sio_type_is_int(ti.t)) nc_get_att_longlong(grp, varid, name, (long long*)buf);
        else if (ti.t == SIO_F32) nc_get_att_float(grp, varid, name, (float*)buf);
        else if (ti.t == SIO_F64) nc_get_att_double(grp, varid, name, (double*)buf);
        else nc_get_att(grp, varid, name, buf);
        return sio_wrap(buf, dt, len == 1 ? 0 : 1, &d, rq->array_type);
    }
}

static Expr* atts_of(int grp, int varid, const SioRequest* rq)
{
    int na = 0, i;
    Expr** keys;
    Expr** vals;
    Expr* out;
    size_t n = 0;
    if (varid == NC_GLOBAL) nc_inq_natts(grp, &na);
    else nc_inq_varnatts(grp, varid, &na);
    keys = (Expr**)malloc((size_t)(na ? na : 1) * sizeof(Expr*));
    vals = (Expr**)malloc((size_t)(na ? na : 1) * sizeof(Expr*));
    if (!keys || !vals) { free(keys); free(vals); return mth_nomem_abort(); }
    for (i = 0; i < na; i++) {
        char name[NC_MAX_NAME + 1];
        if (nc_inq_attname(grp, varid, i, name) != NC_NOERR) continue;
        keys[n] = expr_new_string(name);
        vals[n] = read_att(grp, varid, name, rq);
        n++;
    }
    out = sio_assoc(keys, vals, n);
    free(keys);
    free(vals);
    return out;
}

/* A numeric attribute as doubles (count in *n, up to cap). */
static bool att_doubles(int grp, int varid, const char* name, double* out, size_t cap, size_t* n)
{
    nc_type xt;
    size_t len;
    if (nc_inq_att(grp, varid, name, &xt, &len) != NC_NOERR) return false;
    if (xt == NC_CHAR || xt == NC_STRING || len == 0 || len > cap) return false;
    if (nc_get_att_double(grp, varid, name, out) != NC_NOERR) return false;
    *n = len;
    return true;
}

/* A string attribute's value equals s. */
static bool att_is(int grp, int varid, const char* name, const char* s)
{
    nc_type xt;
    size_t len;
    char buf[64];
    if (nc_inq_att(grp, varid, name, &xt, &len) != NC_NOERR || xt != NC_CHAR || len >= sizeof buf) return false;
    nc_get_att_text(grp, varid, name, buf);
    buf[len] = '\0';
    return strcmp(buf, s) == 0;
}

/* -------------------------------------------------------------- variables */

static bool var_shape(int grp, int varid, int* rank, int64_t* dims, int* dimids)
{
    int nd = 0, i;
    if (nc_inq_varndims(grp, varid, &nd) != NC_NOERR || nd > SIO_MAX_RANK) return false;
    if (nc_inq_vardimid(grp, varid, dimids) != NC_NOERR) return false;
    for (i = 0; i < nd; i++) {
        size_t len;
        if (nc_inq_dimlen(grp, dimids[i], &len) != NC_NOERR) return false;
        dims[i] = (int64_t)len;
    }
    *rank = nd;
    return true;
}

/* An integer attribute's values, exactly: through nc_get_att_longlong (or
 * _ulonglong), never through a double, which cannot hold every int64. */
static bool att_ints(int grp, int varid, const char* name, bool uns, int64_t* out, size_t cap, size_t* n)
{
    nc_type xt;
    size_t len;
    if (nc_inq_att(grp, varid, name, &xt, &len) != NC_NOERR) return false;
    if (xt == NC_CHAR || xt == NC_STRING || len == 0 || len > cap) return false;
    if (xt == NC_FLOAT || xt == NC_DOUBLE) {
        /* a real attribute on an integer variable: only an integral value
         * in range can equal an element */
        double d[16];
        size_t k, m = 0;
        if (len > 16 || nc_get_att_double(grp, varid, name, d) != NC_NOERR) return false;
        for (k = 0; k < len; k++) {
            if (!(d[k] == floor(d[k])) || !(d[k] >= -9223372036854775808.0) || !(d[k] < 18446744073709551616.0)) continue;
            if (uns) { if (d[k] < 0) continue; ((uint64_t*)out)[m++] = (uint64_t)d[k]; }
            else { if (d[k] >= 9223372036854775808.0) continue; out[m++] = (int64_t)d[k]; }
        }
        *n = m;
        return true;
    }
    if (uns) {
        if (nc_get_att_ulonglong(grp, varid, name, (unsigned long long*)(void*)out) != NC_NOERR) return false;
    } else {
        if (nc_get_att_longlong(grp, varid, name, (long long*)(void*)out) != NC_NOERR) return false;
    }
    *n = len;
    return true;
}

/* The missing-value mask of n elements in `buf` (dtype dt; uint64 bits for an
 * unsigned 64-bit variable) per the CF rules netCDF4-python masks by. Integer
 * variables compare exactly as integers (a double comparison masked 2^53 for a
 * fill of 2^53 + 1, and missed the int64 default fill, which no double holds);
 * a NaN fill or missing value masks NaN. Returns the count; *mask is malloc'd
 * when > 0. */
static int64_t nc_mask(int grp, int varid, const NcTypeInfo* ti, const void* buf, NDType dt, int64_t n,
                       uint8_t** mask)
{
    double fills[8], miss[16], vmin = -INFINITY, vmax = INFINITY, vr[2];
    int64_t ifills[8], imiss[16], ivr[2], ivmin = 0, ivmax = 0;
    bool has_ivmin = false, has_ivmax = false;
    size_t nf = 0, nm = 0, k;
    int64_t i, cnt = 0;
    int no_fill = 0;
    bool has_fill_att;
    const bool isint = dt == NDT_INT64;
    const bool uns = ti->t == SIO_U64;
    *mask = NULL;
    if (n <= 0) return 0;
    has_fill_att = isint ? att_ints(grp, varid, "_FillValue", uns, ifills, 8, &nf)
                         : att_doubles(grp, varid, "_FillValue", fills, 8, &nf);
    if (!has_fill_att) {
        /* the type's default fill, unless fill is off; bytes are never masked
         * by default (their whole range is valid data) */
        if (ti->t != SIO_I8 && ti->t != SIO_U8 && ti->t != SIO_BOOL) {
            unsigned char raw[16];
            if (nc_inq_var_fill(grp, varid, &no_fill, raw) == NC_NOERR && !no_fill) {
                nf = 1;
                switch (ti->xtype) {
                case NC_SHORT: ifills[0] = NC_FILL_SHORT; break;
                case NC_USHORT: ifills[0] = NC_FILL_USHORT; break;
                case NC_INT: ifills[0] = NC_FILL_INT; break;
                case NC_UINT: ifills[0] = (int64_t)NC_FILL_UINT; break;
                case NC_INT64: ifills[0] = (int64_t)NC_FILL_INT64; break;
                case NC_UINT64: ((uint64_t*)ifills)[0] = (uint64_t)NC_FILL_UINT64; break;
                case NC_FLOAT: fills[0] = NC_FILL_FLOAT; break;
                case NC_DOUBLE: fills[0] = NC_FILL_DOUBLE; break;
                default: nf = 0; break;
                }
            }
        }
    }
    if (isint) {
        att_ints(grp, varid, "missing_value", uns, imiss, 16, &nm);
        if (att_ints(grp, varid, "valid_range", uns, ivr, 2, &k) && k == 2) {
            ivmin = ivr[0]; ivmax = ivr[1]; has_ivmin = has_ivmax = true;
        } else {
            int64_t v1[1];
            if (att_ints(grp, varid, "valid_min", uns, v1, 1, &k) && k == 1) { ivmin = v1[0]; has_ivmin = true; }
            if (att_ints(grp, varid, "valid_max", uns, v1, 1, &k) && k == 1) { ivmax = v1[0]; has_ivmax = true; }
        }
        if (nf == 0 && nm == 0 && !has_ivmin && !has_ivmax) return 0;
    } else {
        att_doubles(grp, varid, "missing_value", miss, 16, &nm);
        if (att_doubles(grp, varid, "valid_range", vr, 2, &k) && k == 2) { vmin = vr[0]; vmax = vr[1]; }
        else {
            double v1[1];
            if (att_doubles(grp, varid, "valid_min", v1, 1, &k)) vmin = v1[0];
            if (att_doubles(grp, varid, "valid_max", v1, 1, &k)) vmax = v1[0];
        }
        if (nf == 0 && nm == 0 && vmin == -INFINITY && vmax == INFINITY) return 0;
    }

    for (i = 0; i < n; i++) {
        bool m = false;
        if (isint && uns) {
            uint64_t x = ((const uint64_t*)buf)[i];
            for (k = 0; k < nf && !m; k++) m = x == ((const uint64_t*)ifills)[k];
            for (k = 0; k < nm && !m; k++) m = x == ((const uint64_t*)imiss)[k];
            if (!m && ((has_ivmin && x < (uint64_t)ivmin) || (has_ivmax && x > (uint64_t)ivmax))) m = true;
        } else if (isint) {
            int64_t x = ((const int64_t*)buf)[i];
            for (k = 0; k < nf && !m; k++) m = x == ifills[k];
            for (k = 0; k < nm && !m; k++) m = x == imiss[k];
            if (!m && ((has_ivmin && x < ivmin) || (has_ivmax && x > ivmax))) m = true;
        } else if (dt == NDT_FLOAT64 || dt == NDT_FLOAT32) {
            double x = dt == NDT_FLOAT64 ? ((const double*)buf)[i] : (double)((const float*)buf)[i];
            for (k = 0; k < nf && !m; k++)
                m = isnan(fills[k]) ? isnan(x) : dt == NDT_FLOAT32 ? (float)x == (float)fills[k] : x == fills[k];
            for (k = 0; k < nm && !m; k++)
                m = isnan(miss[k]) ? isnan(x) : dt == NDT_FLOAT32 ? (float)x == (float)miss[k] : x == miss[k];
            if (!m && (x < vmin || x > vmax)) m = true;
        }
        if (m) {
            if (!*mask) {
                *mask = (uint8_t*)calloc((size_t)n, 1);
                if (!*mask) return 0;
            }
            (*mask)[i] = 1;
            cnt++;
        }
    }
    return cnt;
}

/* Read variable v (whole, or a slab) as an Expr. */
static Expr* read_var(const NcVar* v, SioSlab* slab, const SioRequest* rq)
{
    int rank, dimids[SIO_MAX_RANK], orank = 0, ax;
    int64_t dims[SIO_MAX_RANK], odims[SIO_MAX_RANK], total;
    size_t start[SIO_MAX_RANK], count[SIO_MAX_RANK];
    ptrdiff_t stride[SIO_MAX_RANK];
    nc_type xt;
    NcTypeInfo ti;
    SioSlab whole;
    bool strided = false, nomem = false;
    int st = NC_NOERR;

    if (nc_inq_vartype(v->grp, v->varid, &xt) != NC_NOERR || !var_shape(v->grp, v->varid, &rank, dims, dimids))
        return nc_fail(v->path);
    nc_classify(v->grp, xt, &ti);
    if (ti.t == SIO_NONE) {
        mth_message("Import", "nctype", "The variable %s holds %s, which has no faithful in-memory form.",
                    v->path, ti.why);
        return sio_failed();
    }
    if (!slab) { memset(&whole, 0, sizeof whole); slab = &whole; }

    /* A character variable is strings along its last axis: the slab applies
     * to the leading axes only. */
    if (ti.is_char) {
        int srank = rank > 0 ? rank - 1 : 0;
        int64_t slen = rank > 0 ? dims[rank - 1] : 1, nstr, k;
        char* raw;
        char** strs;
        Expr* out;
        if (!sio_slab_resolve(slab, srank, dims, odims, &orank)) return sio_failed();
        if (!sio_slab_is_regular(slab, srank)) {
            mth_message("Import", "hslab", "A list of indices is not supported for the character variable %s.", v->path);
            return sio_failed();
        }
        for (ax = 0; ax < srank; ax++) {
            start[ax] = (size_t)slab->sel[ax].start; count[ax] = (size_t)slab->sel[ax].count;
            stride[ax] = (ptrdiff_t)slab->sel[ax].stride;
        }
        if (rank > 0) { start[srank] = 0; count[srank] = (size_t)slen; stride[srank] = 1; }
        nstr = sio_count(orank, odims);
        if (nstr < 0 || !mth_alloc2_ok(nstr, slen + 1, 1)) return mth_nomem_abort();
        raw = (char*)malloc((size_t)(nstr * slen + 1));
        strs = (char**)malloc((size_t)(nstr ? nstr : 1) * sizeof(char*));
        if (!raw || !strs) { free(raw); free(strs); return mth_nomem_abort(); }
        if (nstr * slen > 0) st = nc_get_vars_text(v->grp, v->varid, start, count, stride, raw);
        if (st != NC_NOERR) { free(raw); free(strs); return nc_fail(v->path); }
        for (k = 0; k < nstr; k++) {
            int64_t len = 0;
            const char* s = raw + k * slen;
            while (len < slen && s[len]) len++;
            strs[k] = (char*)malloc((size_t)len + 1);
            if (strs[k]) { memcpy(strs[k], s, (size_t)len); strs[k][len] = '\0'; }
        }
        out = sio_strings(strs, orank, odims);
        for (k = 0; k < nstr; k++) free(strs[k]);
        free(strs);
        free(raw);
        return out;
    }

    if (!sio_slab_resolve(slab, rank, dims, odims, &orank)) return sio_failed();
    for (ax = 0; ax < rank; ax++) {
        start[ax] = (size_t)slab->sel[ax].start;
        count[ax] = (size_t)slab->sel[ax].count;
        stride[ax] = (ptrdiff_t)slab->sel[ax].stride;
        if (stride[ax] != 1) strided = true;
    }
    total = sio_count(orank, odims);
    if (total < 0) return nc_fail(v->path);

    if (ti.t == SIO_STRING) {
        int64_t boxn = 1, k;
        char** s;
        Expr* out;
        for (ax = 0; ax < rank; ax++) boxn *= (int64_t)count[ax];
        if (!mth_alloc_ok(boxn, sizeof(char*), NULL)) return mth_nomem_abort();
        s = (char**)calloc((size_t)(boxn ? boxn : 1), sizeof(char*));
        if (!s) return mth_nomem_abort();
        if (boxn > 0) st = nc_get_vars_string(v->grp, v->varid, start, count, stride, s);
        if (st != NC_NOERR) { free(s); return nc_fail(v->path); }
        if (!sio_slab_is_regular(slab, rank)) {
            char** g = (char**)malloc((size_t)(total ? total : 1) * sizeof(char*));
            int64_t bd[SIO_MAX_RANK];
            for (ax = 0; ax < rank; ax++) bd[ax] = (int64_t)count[ax];
            sio_slab_gather(slab, rank, bd, s, g, sizeof(char*));
            out = sio_strings(g, orank, odims);
            free(g);
        } else {
            out = sio_strings(s, orank, odims);
        }
        if (boxn > 0) nc_free_string((size_t)boxn, s);
        for (k = 0; k < 0; k++) { }
        free(s);
        return out;
    }

    {
        NDType dt = sio_mem_dtype(ti.t);
        size_t esz = ti.t == SIO_U64 ? 8 : ndt_elem_size(dt);
        bool regular = sio_slab_is_regular(slab, rank);
        int64_t boxn = 1, rows, rowelems = 1, per, done = 0;
        void* dest;
        void* box = NULL;
        void* target;
        Expr* out;
        uint8_t* mask = NULL;
        int64_t nmiss = 0;
        bool is_bool, narrow;
        void* scratch = NULL;

        for (ax = 0; ax < rank; ax++)
            if (ci_mul_i64(boxn, (int64_t)count[ax], &boxn)) return mth_nomem_abort();
        dest = sio_buf_alloc(total, esz, &nomem);
        if (!dest) return mth_nomem_exception();
        if (!regular) {
            box = sio_buf_alloc(boxn, esz, &nomem);
            if (!box) { free(dest); return mth_nomem_exception(); }
        }
        target = regular ? dest : box;
        rows = rank > 0 ? (int64_t)count[0] : 1;
        for (ax = 1; ax < rank; ax++) rowelems *= (int64_t)count[ax];
        /* A narrower integer than int64 is read raw (nc_get_vara at its own
         * width, no libnetcdf conversion loop) into a scratch block and
         * widened in parallel (sio_widen); everything else lands directly. */
        narrow = sio_type_is_int(ti.t) && ti.t != SIO_I64 && ti.t != SIO_U64;
        per = rowelems > 0 ? (narrow ? NC_WIDEN_BLOCK : NC_BLOCK) / (rowelems * (int64_t)(narrow ? sio_type_size(ti.t) : esz)) : rows;
        if (per < 1) per = 1;
        if (per > rows) per = rows;
        if (narrow && boxn > 0) {
            scratch = malloc((size_t)(per * (rowelems ? rowelems : 1)) * sio_type_size(ti.t));
            if (!scratch) { free(dest); free(box); return mth_nomem_abort(); }
        }
        while (boxn > 0 && done < rows) {
            int64_t nb = rows - done < per ? rows - done : per;
            size_t bs[SIO_MAX_RANK], bc[SIO_MAX_RANK];
            void* at = (char*)target + (size_t)(done * rowelems) * esz;
            for (ax = 0; ax < rank; ax++) { bs[ax] = start[ax]; bc[ax] = count[ax]; }
            if (rank > 0) { bs[0] = start[0] + (size_t)done * (size_t)stride[0]; bc[0] = (size_t)nb; }
            if (narrow) {
                st = strided ? nc_get_vars(v->grp, v->varid, bs, bc, stride, scratch)
                             : nc_get_vara(v->grp, v->varid, bs, bc, scratch);
                if (st == NC_NOERR) sio_widen(ti.t, scratch, target, done * rowelems, nb * rowelems);
            } else if (sio_type_is_int(ti.t) && ti.t != SIO_U64)
                st = strided ? nc_get_vars_longlong(v->grp, v->varid, bs, bc, stride, (long long*)at)
                             : nc_get_vara_longlong(v->grp, v->varid, bs, bc, (long long*)at);
            else if (ti.t == SIO_U64)
                st = strided ? nc_get_vars_ulonglong(v->grp, v->varid, bs, bc, stride, (unsigned long long*)at)
                             : nc_get_vara_ulonglong(v->grp, v->varid, bs, bc, (unsigned long long*)at);
            else if (ti.t == SIO_F32)
                st = strided ? nc_get_vars_float(v->grp, v->varid, bs, bc, stride, (float*)at)
                             : nc_get_vara_float(v->grp, v->varid, bs, bc, (float*)at);
            else if (ti.t == SIO_F64)
                st = strided ? nc_get_vars_double(v->grp, v->varid, bs, bc, stride, (double*)at)
                             : nc_get_vara_double(v->grp, v->varid, bs, bc, (double*)at);
            else   /* complex compound: raw, same layout as the buffer */
                st = strided ? nc_get_vars(v->grp, v->varid, bs, bc, stride, at)
                             : nc_get_vara(v->grp, v->varid, bs, bc, at);
            if (st != NC_NOERR) break;
            done += nb;
            if (done < rows && sio_should_stop()) { free(dest); free(box); free(scratch); return sio_failed(); }
        }
        free(scratch);
        if (st != NC_NOERR) {
            free(dest); free(box);
            mth_message("Import", "fmterr", "Cannot read the data of %s (%s).", v->path, nc_strerror(st));
            return sio_failed();
        }
        if (!regular) {
            int64_t bd[SIO_MAX_RANK];
            for (ax = 0; ax < rank; ax++) bd[ax] = (int64_t)count[ax];
            sio_slab_gather(slab, rank, bd, box, dest, esz);
            free(box);
        }
        if (ti.t == SIO_U64) {
            /* masked like any integer variable (it was returned unmasked) */
            if (rq->mv_mode != SIO_MV_NONE)
                nmiss = nc_mask(v->grp, v->varid, &ti, dest, NDT_INT64, total, &mask);
            out = sio_wrap_u64((uint64_t*)dest, orank, odims, rq->array_type);
            if (nmiss > 0) out = sio_apply_missing(out, mask, nmiss, rq);
            free(mask);
            return out;
        }

        /* The xarray convention: an integer variable with dtype = "bool". */
        is_bool = sio_type_is_int(ti.t) && att_is(v->grp, v->varid, "dtype", "bool");
        if (rq->mv_mode != SIO_MV_NONE && !sio_type_is_complex(ti.t) && !is_bool)
            nmiss = nc_mask(v->grp, v->varid, &ti, dest, dt, total, &mask);

        /* "ScaleOffset" -> True: unpack scale_factor / add_offset. */
        {
            bool so = false;
            double sf[1] = {1.0}, ao[1] = {0.0};
            size_t k1;
            bool has_sf, has_ao;
            sio_opt_bool(rq, "ScaleOffset", &so);
            has_sf = so && att_doubles(v->grp, v->varid, "scale_factor", sf, 1, &k1);
            has_ao = so && att_doubles(v->grp, v->varid, "add_offset", ao, 1, &k1);
            if ((has_sf || has_ao) && !sio_type_is_complex(ti.t)) {
                double* d = (double*)sio_buf_alloc(total, sizeof(double), &nomem);
                int64_t i;
                if (!d) { free(dest); free(mask); return mth_nomem_exception(); }
                for (i = 0; i < total; i++) {
                    double x = dt == NDT_INT64 ? (double)((int64_t*)dest)[i]
                             : dt == NDT_FLOAT32 ? (double)((float*)dest)[i] : ((double*)dest)[i];
                    d[i] = x * sf[0] + ao[0];
                }
                free(dest);
                dest = d;
                dt = NDT_FLOAT64;
            }
        }
        if (is_bool) {
            int64_t i;
            uint8_t* b = (uint8_t*)malloc((size_t)(total ? total : 1));
            if (!b) { free(dest); return mth_nomem_abort(); }
            for (i = 0; i < total; i++) b[i] = ((int64_t*)dest)[i] != 0;
            free(dest);
            dest = b;
            dt = NDT_BOOL;
        }
        out = sio_wrap(dest, dt, orank, odims, rq->array_type);
        if (nmiss > 0) out = sio_apply_missing(out, mask, nmiss, rq);
        free(mask);
        return out;
    }
}

/* ------------------------------------------------------------------ facts */

static Expr* var_dims_expr(const NcVar* v)
{
    int rank, dimids[SIO_MAX_RANK];
    int64_t dims[SIO_MAX_RANK];
    nc_type xt;
    if (!var_shape(v->grp, v->varid, &rank, dims, dimids)) return sio_failed();
    if (nc_inq_vartype(v->grp, v->varid, &xt) == NC_NOERR && xt == NC_CHAR && rank > 0) rank--;
    return sio_dims_expr(rank, dims);
}

static Expr* var_dimnames_expr(const NcVar* v)
{
    int rank, dimids[SIO_MAX_RANK], i;
    int64_t dims[SIO_MAX_RANK];
    Expr* items[SIO_MAX_RANK];
    if (!var_shape(v->grp, v->varid, &rank, dims, dimids)) return sio_failed();
    for (i = 0; i < rank; i++) {
        char nm[NC_MAX_NAME + 1];
        if (nc_inq_dimname(v->grp, dimids[i], nm) != NC_NOERR) nm[0] = '\0';
        items[i] = expr_new_string(nm);
    }
    return sio_list(items, (size_t)rank);
}

static Expr* var_format_expr(const NcVar* v)
{
    nc_type xt;
    NcTypeInfo ti;
    if (nc_inq_vartype(v->grp, v->varid, &xt) != NC_NOERR) return sio_failed();
    nc_classify(v->grp, xt, &ti);
    return expr_new_string(nc_type_name(&ti));
}

typedef Expr* (*NcFact)(const NcVar* v);

static Expr* per_var(const NcList* L, NcFact f)
{
    Expr** keys = (Expr**)malloc((L->n ? L->n : 1) * sizeof(Expr*));
    Expr** vals = (Expr**)malloc((L->n ? L->n : 1) * sizeof(Expr*));
    size_t i;
    Expr* out;
    if (!keys || !vals) { free(keys); free(vals); return mth_nomem_abort(); }
    for (i = 0; i < L->n; i++) {
        keys[i] = expr_new_string(L->v[i].path);
        vals[i] = f(&L->v[i]);
    }
    out = sio_assoc(keys, vals, L->n);
    free(keys);
    free(vals);
    return out;
}

static Expr* version_expr(int ncid)
{
    int fmt = 0;
    const char* s = "unknown";
    nc_inq_format(ncid, &fmt);
    switch (fmt) {
    case NC_FORMAT_CLASSIC: s = "classic"; break;
    case NC_FORMAT_64BIT_OFFSET: s = "64-bit offset"; break;
#ifdef NC_FORMAT_CDF5
    case NC_FORMAT_CDF5: s = "CDF5"; break;
#endif
    case NC_FORMAT_NETCDF4: s = "netCDF-4"; break;
    case NC_FORMAT_NETCDF4_CLASSIC: s = "netCDF-4 classic model"; break;
    default: break;
    }
    return expr_new_string(s);
}

static Expr* named_dims_expr(const NcList* L)
{
    size_t g;
    Expr** keys = NULL;
    Expr** vals = NULL;
    size_t n = 0, cap = 0;
    Expr* out;
    for (g = 0; g < L->ng; g++) {
        int nd = 0, i;
        int* ids;
        /* netCDF-4 allows more than NC_MAX_DIMS dimensions in a group (a
         * fixed int[NC_MAX_DIMS] here overflowed the stack): count first */
        if (nc_inq_dimids(L->grps[g], &nd, NULL, 0) != NC_NOERR || nd <= 0) continue;
        ids = (int*)malloc((size_t)nd * sizeof(int));
        if (!ids) continue;
        if (nc_inq_dimids(L->grps[g], &nd, ids, 0) != NC_NOERR) { free(ids); continue; }
        for (i = 0; i < nd; i++) {
            char nm[NC_MAX_NAME + 1];
            size_t len;
            char* key;
            if (nc_inq_dim(L->grps[g], ids[i], nm, &len) != NC_NOERR) continue;
            if (n == cap) {
                size_t nc = cap ? 2 * cap : 16;
                Expr** k2 = (Expr**)realloc(keys, nc * sizeof(Expr*));
                Expr** v2;
                if (!k2) break;
                keys = k2;
                v2 = (Expr**)realloc(vals, nc * sizeof(Expr*));
                if (!v2) break;
                vals = v2;
                cap = nc;
            }
            key = strcmp(L->gpaths[g], "/") == 0 ? NULL : join_path(L->gpaths[g], nm);
            keys[n] = expr_new_string(key ? key : nm);
            free(key);
            vals[n] = expr_new_integer((int64_t)len);
            n++;
        }
        free(ids);
    }
    out = sio_assoc(keys, vals, n);
    free(keys);
    free(vals);
    return out;
}

/* ----------------------------------------------------------------- import */

static Expr* import_body(int ncid, const SioRequest* rq)
{
    NcList L;
    Expr* out = NULL;
    const char* el = rq->elem;
    memset(&L, 0, sizeof L);
    if (!list_group(ncid, "/", &L, 0)) { nclist_free(&L); return mth_nomem_abort(); }

    if (!el || strcmp(el, "Datasets") == 0 || strcmp(el, "Data") == 0) {
        bool data = el && strcmp(el, "Data") == 0;
        if (rq->nelem_args == 0) {
            size_t i;
            if (!data) {
                Expr** items = (Expr**)malloc((L.n ? L.n : 1) * sizeof(Expr*));
                for (i = 0; i < L.n; i++) items[i] = expr_new_string(L.v[i].path);
                out = sio_list(items, L.n);
                free(items);
            } else {
                Expr** keys = (Expr**)malloc((L.n ? L.n : 1) * sizeof(Expr*));
                Expr** vals = (Expr**)malloc((L.n ? L.n : 1) * sizeof(Expr*));
                for (i = 0; i < L.n; i++) {
                    keys[i] = expr_new_string(L.v[i].path);
                    vals[i] = read_var(&L.v[i], NULL, rq);
                }
                out = sio_assoc(keys, vals, L.n);
                free(keys);
                free(vals);
            }
        } else {
            const Expr* sel = rq->elem_args[0];
            SioSlab slab;
            if (!sio_slab_parse(rq->elem_args + 1, rq->nelem_args - 1, &slab)) {
                nclist_free(&L);
                mth_message("Import", "hslab", "The part specification in the Import element is not valid.");
                return sio_failed();
            }
            if (sel->type == EXPR_STRING) {
                const NcVar* v = find_var(&L, sel->data.string);
                out = v ? read_var(v, &slab, rq) : sio_noelem(sel->data.string, SIO_FMT_NETCDF);
            } else if (sel->type == EXPR_INTEGER) {
                int64_t k = sel->data.integer;
                out = k >= 1 && (size_t)k <= L.n ? read_var(&L.v[k - 1], &slab, rq)
                                                 : sio_noelem(el ? el : "Datasets", SIO_FMT_NETCDF);
            } else if (sel->type == EXPR_FUNCTION && sel->data.function.head->type == EXPR_SYMBOL &&
                       sel->data.function.head->data.symbol.name == SYM_List) {
                size_t i, n = sel->data.function.arg_count;
                Expr** items = (Expr**)malloc((n ? n : 1) * sizeof(Expr*));
                for (i = 0; i < n; i++) {
                    const Expr* s = sel->data.function.args[i];
                    const NcVar* v = s->type == EXPR_STRING ? find_var(&L, s->data.string) : NULL;
                    /* the part spec applies to each variable, each with
                     * its own copy (resolving rewrites a spec in place) */
                    SioSlab each;
                    if (!v) items[i] = sio_noelem(s->type == EXPR_STRING ? s->data.string : "Datasets", SIO_FMT_NETCDF);
                    else if (!sio_slab_parse(rq->elem_args + 1, rq->nelem_args - 1, &each)) items[i] = sio_failed();
                    else { items[i] = read_var(v, &each, rq); sio_slab_free(&each); }
                }
                out = sio_list(items, n);
                free(items);
            } else {
                out = sio_noelem(el ? el : "Datasets", SIO_FMT_NETCDF);
            }
            sio_slab_free(&slab);
        }
    } else if (strcmp(el, "Attributes") == 0) {
        if (rq->nelem_args >= 1 && rq->elem_args[0]->type == EXPR_STRING) {
            const char* nm = rq->elem_args[0]->data.string;
            if (strcmp(nm, "/") == 0 || strcmp(nm, "Global") == 0) out = atts_of(ncid, NC_GLOBAL, rq);
            else {
                const NcVar* v = find_var(&L, nm);
                out = v ? atts_of(v->grp, v->varid, rq) : sio_noelem(nm, SIO_FMT_NETCDF);
            }
        } else {
            Expr** keys = (Expr**)malloc((L.n + L.ng + 1) * sizeof(Expr*));
            Expr** vals = (Expr**)malloc((L.n + L.ng + 1) * sizeof(Expr*));
            size_t i, n = 0;
            for (i = 0; i < L.ng; i++) {
                keys[n] = expr_new_string(L.gpaths[i]);
                vals[n] = atts_of(L.grps[i], NC_GLOBAL, rq);
                n++;
            }
            for (i = 0; i < L.n; i++) {
                keys[n] = expr_new_string(L.v[i].path);
                vals[n] = atts_of(L.v[i].grp, L.v[i].varid, rq);
                n++;
            }
            out = sio_assoc(keys, vals, n);
            free(keys);
            free(vals);
        }
    } else if (strcmp(el, "Dimensions") == 0) {
        out = per_var(&L, var_dims_expr);
    } else if (strcmp(el, "DimensionNames") == 0) {
        out = per_var(&L, var_dimnames_expr);
    } else if (strcmp(el, "DataFormat") == 0) {
        out = per_var(&L, var_format_expr);
    } else if (strcmp(el, "NamedDimensions") == 0) {
        out = named_dims_expr(&L);
    } else if (strcmp(el, "Groups") == 0) {
        Expr** items = (Expr**)malloc((L.ng ? L.ng : 1) * sizeof(Expr*));
        size_t i;
        for (i = 0; i < L.ng; i++) items[i] = expr_new_string(L.gpaths[i]);
        out = sio_list(items, L.ng);
        free(items);
    } else if (strcmp(el, "Version") == 0) {
        out = version_expr(ncid);
    } else if (strcmp(el, "Metadata") == 0) {
        Expr** keys = (Expr**)malloc((L.n ? L.n : 1) * sizeof(Expr*));
        Expr** vals = (Expr**)malloc((L.n ? L.n : 1) * sizeof(Expr*));
        size_t i;
        for (i = 0; i < L.n; i++) {
            Expr* k[4];
            Expr* w[4];
            k[0] = expr_new_string("Dimensions"); w[0] = var_dims_expr(&L.v[i]);
            k[1] = expr_new_string("DimensionNames"); w[1] = var_dimnames_expr(&L.v[i]);
            k[2] = expr_new_string("DataFormat"); w[2] = var_format_expr(&L.v[i]);
            k[3] = expr_new_string("Attributes"); w[3] = atts_of(L.v[i].grp, L.v[i].varid, rq);
            keys[i] = expr_new_string(L.v[i].path);
            vals[i] = sio_assoc(k, w, 4);
        }
        out = sio_assoc(keys, vals, L.n);
        free(keys);
        free(vals);
    } else if (strcmp(el, "Summary") == 0) {
        Expr* k[5];
        Expr* w[5];
        k[0] = expr_new_string("Format"); w[0] = expr_new_string("NetCDF");
        k[1] = expr_new_string("Version"); w[1] = version_expr(ncid);
        k[2] = expr_new_string("DatasetCount"); w[2] = expr_new_integer((int64_t)L.n);
        k[3] = expr_new_string("GroupCount"); w[3] = expr_new_integer((int64_t)L.ng);
        k[4] = expr_new_string("FileSize"); w[4] = expr_new_integer(sio_file_size(rq->path));
        out = sio_assoc(k, w, 5);
    } else {
        out = sio_noelem(el, SIO_FMT_NETCDF);
    }
    nclist_free(&L);
    return out;
}

/* ------------------------------------------- classic header pre-check */

/* libnetcdf sizes its header tables from the counts in a classic (CDF-1/2/5)
 * header before checking them against the file: a 144-byte file whose
 * dimension count is 0x80000001 made nc_open allocate gigabytes (ncdump
 * too). So the header is walked here first, bounded: every count must fit
 * the bytes that remain, each element costing at least its fixed fields. A
 * netCDF-4 (HDF5) file is not touched. */
typedef struct { FILE* f; int64_t left; bool bad; int wide; } NcHdr;

static uint64_t hdr_uint(NcHdr* h, int bytes)
{
    unsigned char b[8];
    uint64_t v = 0;
    int i;
    if (h->bad || h->left < bytes || fread(b, 1, (size_t)bytes, h->f) != (size_t)bytes) { h->bad = true; return 0; }
    h->left -= bytes;
    for (i = 0; i < bytes; i++) v = (v << 8) | b[i];
    return v;
}

static void hdr_skip(NcHdr* h, uint64_t n)
{
    if (h->bad || n > (uint64_t)h->left) { h->bad = true; return; }
    if (fseek(h->f, (long)n, SEEK_CUR) != 0 && n > 0) {
        /* a long skip in chunks (fseek's offset is a long) */
        uint64_t k = n;
        char tmp[4096];
        while (k > 0) {
            size_t c = k > sizeof tmp ? sizeof tmp : (size_t)k;
            if (fread(tmp, 1, c, h->f) != c) { h->bad = true; return; }
            k -= c;
        }
    }
    h->left -= (int64_t)n;
}

/* A count of elements each costing at least `min_bytes`. */
static uint64_t hdr_count(NcHdr* h, uint64_t min_bytes)
{
    uint64_t n = hdr_uint(h, h->wide ? 8 : 4);
    if (!h->wide && n > 0x7fffffffu) h->bad = true;
    if (!h->bad && n > (uint64_t)h->left / (min_bytes ? min_bytes : 1)) h->bad = true;
    return h->bad ? 0 : n;
}

static void hdr_name(NcHdr* h)
{
    uint64_t n = hdr_count(h, 1);
    hdr_skip(h, (n + 3) & ~(uint64_t)3);
}

static size_t nc_classic_size(uint64_t t)
{
    switch (t) {
    case 1: case 2: case 7: return 1;          /* byte, char, ubyte */
    case 3: case 8: return 2;                  /* short, ushort */
    case 4: case 5: case 9: return 4;          /* int, float, uint */
    case 6: case 10: case 11: return 8;        /* double, int64, uint64 */
    default: return 0;
    }
}

static void hdr_atts(NcHdr* h)
{
    uint64_t tag = hdr_uint(h, 4), n, i;
    n = hdr_count(h, 12);
    if (tag == 0 && n == 0) return;            /* ABSENT */
    if (tag != 0x0C) { h->bad = true; return; }
    for (i = 0; i < n && !h->bad; i++) {
        uint64_t t, cnt, bytes;
        size_t es;
        hdr_name(h);
        t = hdr_uint(h, 4);
        es = nc_classic_size(t);
        if (!es) { h->bad = true; return; }
        cnt = hdr_count(h, es);
        bytes = cnt * es;
        hdr_skip(h, (bytes + 3) & ~(uint64_t)3);
    }
}

/* True unless `path` is a classic-format file whose header cannot be what it
 * claims. */
static bool nc_classic_header_ok(const char* path)
{
    NcHdr h;
    unsigned char m[4];
    uint64_t tag, n, i, ndims, numrecs;
    uint64_t* dlen = NULL;
    int64_t size = sio_file_size(path);
    memset(&h, 0, sizeof h);
    h.f = fopen(path, "rb");
    if (!h.f) return true;                     /* nc_open reports it */
    if (size < 4 || fread(m, 1, 4, h.f) != 4 || m[0] != 'C' || m[1] != 'D' || m[2] != 'F' ||
        (m[3] != 1 && m[3] != 2 && m[3] != 5)) {
        fclose(h.f);
        return true;
    }
    h.left = size - 4;
    h.wide = m[3] == 5;
    numrecs = hdr_uint(&h, h.wide ? 8 : 4);
    /* dimensions */
    tag = hdr_uint(&h, 4);
    ndims = hdr_count(&h, 8);
    if (!(tag == 0 && ndims == 0)) {
        if (tag != 0x0A) h.bad = true;
        dlen = (uint64_t*)calloc((size_t)(ndims ? ndims : 1), sizeof(uint64_t));
        if (!dlen) h.bad = true;
        for (i = 0; i < ndims && !h.bad; i++) { hdr_name(&h); dlen[i] = hdr_uint(&h, h.wide ? 8 : 4); }
    }
    hdr_atts(&h);                              /* global attributes */
    /* variables */
    tag = hdr_uint(&h, 4);
    n = hdr_count(&h, 24);
    if (!(tag == 0 && n == 0)) {
        if (tag != 0x0B) h.bad = true;
        for (i = 0; i < n && !h.bad; i++) {
            uint64_t nd, k, begin, es;
            /* the data must lie in the file: a 144-byte file declaring a
             * 2.4 GB variable had it allocated before the read failed */
            double bytes = 1.0;
            bool record = false;
            hdr_name(&h);
            nd = hdr_count(&h, h.wide ? 8 : 4);
            for (k = 0; k < nd && !h.bad; k++) {
                uint64_t id = hdr_uint(&h, h.wide ? 8 : 4);
                if (id >= ndims) h.bad = true;
                else if (k == 0 && dlen[id] == 0) record = true;
                else bytes *= (double)dlen[id];
            }
            hdr_atts(&h);
            es = nc_classic_size(hdr_uint(&h, 4));
            if (!es) h.bad = true;
            (void)hdr_uint(&h, h.wide ? 8 : 4);                 /* vsize */
            begin = hdr_uint(&h, m[3] == 1 ? 4 : 8);
            bytes *= (double)es;
            if (!h.bad && record) {
                if (numrecs != (h.wide ? UINT64_MAX : 0xffffffffu)) bytes *= (double)numrecs;   /* not streaming */
                else bytes = 0;
            }
            if (!h.bad && bytes > 0 && (double)begin + bytes > (double)size) h.bad = true;
        }
    }
    free(dlen);
    fclose(h.f);
    return !h.bad;
}

Expr* sio_netcdf_import(const SioRequest* rq)
{
    int ncid, st;
    Expr* out;
    if (!nc_classic_header_ok(rq->path)) {
        mth_message("Import", "fmterr", "Cannot import data as NetCDF format: the classic-format header is inconsistent with the file (truncated or corrupt).");
        return sio_failed();
    }
    sio_lib_enter();
    st = nc_open(rq->path, NC_NOWRITE, &ncid);
    if (st != NC_NOERR) {
        sio_lib_leave();
        mth_message("Import", "fmterr", "Cannot import data as NetCDF format.");
        return sio_failed();
    }
    out = import_body(ncid, rq);
    nc_close(ncid);
    sio_lib_leave();
    return out;
}

/* ----------------------------------------------------------------- export */

static nc_type nc_xtype(SioType t)
{
    switch (t) {
    case SIO_I8: return NC_BYTE;
    case SIO_U8: return NC_UBYTE;
    case SIO_I16: return NC_SHORT;
    case SIO_U16: return NC_USHORT;
    case SIO_I32: return NC_INT;
    case SIO_U32: return NC_UINT;
    case SIO_I64: return NC_INT64;
    case SIO_U64: return NC_UINT64;
    case SIO_F32: return NC_FLOAT;
    case SIO_F64: return NC_DOUBLE;
    case SIO_STRING: return NC_STRING;
    case SIO_BOOL: return NC_BYTE;
    default: return NC_NAT;
    }
}

/* The group for path "/a/b/x" (creating "/a/b" as needed); *leaf points at "x". */
static int group_for(int ncid, const char* path, const char** leaf, bool create)
{
    int g = ncid;
    const char* p = path + (path[0] == '/' ? 1 : 0);
    const char* slash;
    while ((slash = strchr(p, '/')) != NULL) {
        char nm[NC_MAX_NAME + 1];
        size_t len = (size_t)(slash - p);
        int sub;
        if (len == 0 || len > NC_MAX_NAME) return -1;
        memcpy(nm, p, len);
        nm[len] = '\0';
        if (nc_inq_ncid(g, nm, &sub) != NC_NOERR) {
            if (!create || nc_def_grp(g, nm, &sub) != NC_NOERR) return -1;
        }
        g = sub;
        p = slash + 1;
    }
    *leaf = p;
    return g;
}

/* A dimension named nm of length len in group g (defined if absent). */
static int dim_for(int g, const char* nm, int64_t len, const char* what)
{
    int id;
    size_t have;
    if (nc_inq_dimid(g, nm, &id) == NC_NOERR) {
        if (nc_inq_dimlen(g, id, &have) == NC_NOERR && (int64_t)have == len) return id;
        mth_message("Export", "ncdim", "The dimension %s of %s has length %lld, but %lld is needed.",
                    nm, what, (long long)have, (long long)len);
        return -1;
    }
    if (nc_def_dim(g, nm, (size_t)len, &id) != NC_NOERR) {
        mth_message("Export", "ncdim", "Cannot define the dimension %s of %s.", nm, what);
        return -1;
    }
    return id;
}

static int complex_type(int g, SioType t)
{
    nc_type ct;
    const char* name = t == SIO_C64 ? "_PFNC_FLOAT_COMPLEX_TYPE" : "_PFNC_DOUBLE_COMPLEX_TYPE";
    size_t cs = t == SIO_C64 ? 4 : 8;
    if (nc_inq_typeid(g, name, &ct) == NC_NOERR) return ct;
    if (nc_def_compound(g, 2 * cs, name, &ct) != NC_NOERR) return NC_NAT;
    nc_insert_compound(g, ct, "r", 0, t == SIO_C64 ? NC_FLOAT : NC_DOUBLE);
    nc_insert_compound(g, ct, "i", cs, t == SIO_C64 ? NC_FLOAT : NC_DOUBLE);
    return ct;
}

static bool put_att(int g, int varid, const char* key, const Expr* val)
{
    SioView v;
    int st = NC_NOERR;
    char what[256];
    if (val->type == EXPR_STRING) {
        st = nc_put_att_text(g, varid, key, strlen(val->data.string), val->data.string);
        if (st != NC_NOERR) mth_message("Export", "attr", "Cannot write the attribute %s (%s).", key, nc_strerror(st));
        return st == NC_NOERR;
    }
    snprintf(what, sizeof what, "attribute %s", key);
    if (!sio_view_of(val, what, false, &v)) return false;
    if (v.rank > 1) {
        sio_view_free(&v);
        mth_message("Export", "attr", "The attribute %s must be a scalar or a vector.", key);
        return false;
    }
    switch (v.type) {
    case SIO_I64: st = nc_put_att_longlong(g, varid, key, NC_INT64, (size_t)v.count, (const long long*)v.data); break;
    case SIO_F64: st = nc_put_att_double(g, varid, key, NC_DOUBLE, (size_t)v.count, (const double*)v.data); break;
    case SIO_F32: st = nc_put_att_float(g, varid, key, NC_FLOAT, (size_t)v.count, (const float*)v.data); break;
    case SIO_STRING: st = nc_put_att_string(g, varid, key, (size_t)v.count, v.strs); break;
    case SIO_BOOL: {
        signed char* b = (signed char*)malloc((size_t)(v.count ? v.count : 1));
        int64_t i;
        if (!b) { sio_view_free(&v); return false; }
        for (i = 0; i < v.count; i++) b[i] = (signed char)((const uint8_t*)v.data)[i];
        st = nc_put_att_schar(g, varid, key, NC_BYTE, (size_t)v.count, b);
        free(b);
        break;
    }
    default:
        st = NC_EBADTYPE;
        break;
    }
    sio_view_free(&v);
    if (st != NC_NOERR) mth_message("Export", "attr", "Cannot write the attribute %s (%s).", key, nc_strerror(st));
    return st == NC_NOERR;
}

typedef struct {
    int g, varid;
    SioView v;
    void* conv;
    SioType t;
} NcPending;

/* Define one variable (in define mode). */
static bool def_var(int ncid, const SioExportSpec* sp, const SioDsetSpec* d, NcPending* P)
{
    const char* leaf;
    int g, dimids[SIO_MAX_RANK], ax, st;
    nc_type xt;
    bool same = false, gzip = false, shuffle = false;
    SioView* v = &P->v;
    memset(P, 0, sizeof *P);
    P->varid = -1;
    if (!sio_view_of(d->data, d->path, true, v)) return false;
    P->t = d->type != SIO_NONE ? d->type : v->type;
    if (P->t != v->type && v->count > 0) {
        P->conv = sio_convert_for_write(v, P->t, d->path, &same);
        if (!P->conv && !same) return false;
    }
    g = group_for(ncid, d->path, &leaf, true);
    if (g < 0 || !*leaf) {
        mth_message("Export", "ncdim", "Cannot create the group of %s.", d->path);
        return false;
    }
    P->g = g;
    /* dimension names */
    for (ax = 0; ax < v->rank; ax++) {
        char nm[NC_MAX_NAME + 1];
        const Expr* dn = d->dimnames;
        if (dn && dn->type == EXPR_FUNCTION && (int)dn->data.function.arg_count == v->rank &&
            dn->data.function.args[ax]->type == EXPR_STRING)
            snprintf(nm, sizeof nm, "%s", dn->data.function.args[ax]->data.string);
        else if (dn && dn->type == EXPR_STRING && v->rank == 1)
            snprintf(nm, sizeof nm, "%s", dn->data.string);
        else
            snprintf(nm, sizeof nm, "%s_dim%d", leaf, ax + 1);
        dimids[ax] = dim_for(g, nm, v->dims[ax], d->path);
        if (dimids[ax] < 0) return false;
    }
    if (v->rank > 0 && !sio_chunks_ok(d->chunks, v->rank, d->path)) return false;
    if (sio_type_is_complex(P->t)) xt = complex_type(g, P->t);
    else xt = nc_xtype(P->t);
    if (xt == NC_NAT) {
        mth_message("Export", "dtype", "Cannot write %s as %s.", d->path, sio_type_name(P->t));
        return false;
    }
    st = nc_def_var(g, leaf, xt, v->rank, dimids, &P->varid);
    if (st != NC_NOERR) {
        mth_message("Export", "ncwrite", "Cannot define the variable %s (%s).", d->path, nc_strerror(st));
        return false;
    }
    if (P->t == SIO_BOOL) nc_put_att_text(g, P->varid, "dtype", 4, "bool");
    /* compression / chunking */
    if (d->encoding) {
        const Expr* e = d->encoding;
        size_t i, n = 1;
        Expr* const* items = (Expr* const*)&e;
        if (e->type == EXPR_FUNCTION && e->data.function.head->type == EXPR_SYMBOL &&
            e->data.function.head->data.symbol.name == SYM_List) { items = e->data.function.args; n = e->data.function.arg_count; }
        for (i = 0; i < n; i++) {
            const char* s = items[i]->type == EXPR_STRING ? items[i]->data.string : "";
            if (strcmp(s, "GZIP") == 0 || strcmp(s, "Deflate") == 0) gzip = true;
            else if (strcmp(s, "Shuffle") == 0) shuffle = true;
            else if (strcmp(s, "None") != 0) {
                mth_message("Export", "enc", "The data encoding for %s must be \"None\", \"GZIP\" or \"Shuffle\".", d->path);
                return false;
            }
        }
    }
    /* CompressionLevel alone means shuffle + deflate, as netCDF4-python and
     * xarray do it (the shuffle filter makes numeric data both smaller and
     * faster to deflate); an explicit "DataEncoding" is taken as given. */
    if (sp->compression > 0) { gzip = true; if (!d->encoding) shuffle = true; }
    if (v->rank > 0 && v->count > 0 && (gzip || shuffle || d->chunks)) {
        size_t c[SIO_MAX_RANK];
        /* about 1 MiB of the variable's own element type, trailing axes first */
        size_t fes = P->t == SIO_STRING ? sizeof(char*) : sio_type_size(P->t);
        int64_t target = ((int64_t)1 << 20) / (int64_t)(fes ? fes : 8), prod = 1;
        for (ax = 0; ax < v->rank; ax++) c[ax] = 1;
        for (ax = v->rank - 1; ax >= 0; ax--) {
            if (prod * v->dims[ax] <= target) { c[ax] = (size_t)v->dims[ax]; prod *= v->dims[ax]; }
            else { int64_t k = target / prod; c[ax] = (size_t)(k < 1 ? 1 : k); break; }
        }
        if (d->chunks && d->chunks->type == EXPR_FUNCTION && (int)d->chunks->data.function.arg_count == v->rank)
            for (ax = 0; ax < v->rank; ax++) {
                const Expr* ce = d->chunks->data.function.args[ax];
                if (ce->type == EXPR_INTEGER && ce->data.integer >= 1 && ce->data.integer <= v->dims[ax])
                    c[ax] = (size_t)ce->data.integer;
            }
        nc_def_var_chunking(g, P->varid, NC_CHUNKED, c);
        if (gzip || shuffle)
            nc_def_var_deflate(g, P->varid, shuffle, gzip, gzip ? (sp->compression > 0 ? sp->compression : 6) : 0);
    }
    /* Missing elements: the type's default fill value, declared. */
    if (v->nmissing > 0) {
        if (P->t == SIO_F64) { double f = NC_FILL_DOUBLE; nc_def_var_fill(g, P->varid, 0, &f); }
        else if (P->t == SIO_F32) { float f = NC_FILL_FLOAT; nc_def_var_fill(g, P->varid, 0, &f); }
        else if (P->t == SIO_I64) { long long f = NC_FILL_INT64; nc_def_var_fill(g, P->varid, 0, &f); }
        else if (P->t == SIO_I32) { int f = NC_FILL_INT; nc_def_var_fill(g, P->varid, 0, &f); }
        else {
            mth_message("Export", "missing", "Cannot write missing elements of %s as %s.", d->path, sio_type_name(P->t));
            return false;
        }
    } else if (P->t != SIO_STRING) {
        nc_def_var_fill(g, P->varid, NC_NOFILL, NULL);   /* every element is written below */
    }
    return true;
}

static bool put_var(const SioDsetSpec* d, NcPending* P)
{
    SioView* v = &P->v;
    const void* buf = P->conv ? P->conv : (v->type == SIO_STRING ? (const void*)v->strs : v->data);
    void* tmp = NULL;
    int st;
    if (v->count == 0) return true;
    /* missing elements -> the declared fill */
    if (v->nmissing > 0 && v->missing) {
        int64_t i;
        size_t es = sio_type_size(P->t);
        tmp = malloc((size_t)v->count * es);
        if (!tmp) return false;
        memcpy(tmp, buf, (size_t)v->count * es);
        for (i = 0; i < v->count; i++) if (v->missing[i]) {
            if (P->t == SIO_F64) ((double*)tmp)[i] = NC_FILL_DOUBLE;
            else if (P->t == SIO_F32) ((float*)tmp)[i] = NC_FILL_FLOAT;
            else if (P->t == SIO_I64) ((long long*)tmp)[i] = NC_FILL_INT64;
            else if (P->t == SIO_I32) ((int*)tmp)[i] = NC_FILL_INT;
        }
        buf = tmp;
    }
    if (P->t == SIO_BOOL) {
        int64_t i;
        signed char* b = (signed char*)malloc((size_t)v->count);
        if (!b) { free(tmp); return false; }
        for (i = 0; i < v->count; i++) b[i] = (signed char)((const uint8_t*)buf)[i];
        st = nc_put_var_schar(P->g, P->varid, b);
        free(b);
    } else if (P->t == SIO_STRING) {
        st = nc_put_var_string(P->g, P->varid, (const char**)buf);
    } else {
        st = nc_put_var(P->g, P->varid, buf);   /* buffer already in the variable's type */
    }
    free(tmp);
    if (st != NC_NOERR) {
        mth_message("Export", "ncwrite", "Cannot write the variable %s (%s).", d->path, nc_strerror(st));
        return false;
    }
    return true;
}

Expr* sio_netcdf_export(const SioRequest* rq)
{
    SioExportSpec sp;
    int ncid, st;
    size_t i, k;
    bool ok = true;
    NcPending* P;

    if (!sio_export_spec_parse(rq, &sp)) return sio_failed();
    P = (NcPending*)calloc(sp.ndsets ? sp.ndsets : 1, sizeof *P);
    if (!P) { sio_export_spec_free(&sp); return mth_nomem_abort(); }
    sio_lib_enter();
    if (sp.append) {
        FILE* probe = fopen(rq->path, "rb");
        if (probe) {
            fclose(probe);
            st = nc_open(rq->path, NC_WRITE, &ncid);
            if (st == NC_NOERR) nc_redef(ncid);
        } else st = nc_create(rq->write_path, NC_NETCDF4 | NC_CLOBBER, &ncid);
    } else {
        st = nc_create(rq->write_path, NC_NETCDF4 | NC_CLOBBER, &ncid);
    }
    if (st != NC_NOERR) {
        sio_lib_leave();
        free(P);
        sio_export_spec_free(&sp);
        mth_message("Export", "noopen", "Cannot open %s.", rq->path);
        return sio_failed();
    }
    for (i = 0; i < sp.ndsets && ok; i++) ok = def_var(ncid, &sp, &sp.dsets[i], &P[i]);
    /* attributes (define mode) */
    for (i = 0; i < sp.nattrs && ok; i++) {
        const SioAttrSpec* as = &sp.attrs[i];
        Expr* const* r;
        size_t n;
        int g = ncid, varid = NC_GLOBAL;
        if (strcmp(as->path, "/") != 0) {
            const char* leaf;
            int gg = group_for(ncid, as->path, &leaf, false);
            int vid;
            if (gg >= 0 && *leaf && nc_inq_varid(gg, leaf, &vid) == NC_NOERR) { g = gg; varid = vid; }
            else {
                /* a group's attributes */
                char* gp = (char*)malloc(strlen(as->path) + 2);
                if (gp) {
                    sprintf(gp, "%s/", as->path);
                    gg = group_for(ncid, gp, &leaf, true);
                    free(gp);
                }
                if (gg < 0) {
                    mth_message("Export", "attr", "%s is neither a variable nor a group.", as->path);
                    ok = false;
                    break;
                }
                g = gg;
            }
        }
        if (!sio_rules(as->attrs, &r, &n)) {
            mth_message("Export", "attr", "The attributes of %s must be a list or Association of name -> value.", as->path);
            ok = false;
            break;
        }
        for (k = 0; k < n && ok; k++) {
            const char* key = sio_key_string(r[k]);
            if (!key) {
                mth_message("Export", "attr", "An attribute of %s is not named by a string.", as->path);
                ok = false;
                break;
            }
            ok = put_att(g, varid, key, r[k]->data.function.args[1]);
        }
    }
    if (ok && nc_enddef(ncid) != NC_NOERR) ok = false;
    for (i = 0; i < sp.ndsets && ok; i++) ok = put_var(&sp.dsets[i], &P[i]);
    for (i = 0; i < sp.ndsets; i++) { sio_view_free(&P[i].v); free(P[i].conv); }
    free(P);
    if (nc_close(ncid) != NC_NOERR) ok = false;
    sio_lib_leave();
    sio_export_spec_free(&sp);
    if (!ok) return sio_failed();
    return expr_new_string(rq->path);
}

#endif /* USE_NETCDF */
