/* test_sciio_adversarial.c -- hostile and edge-case input for the scientific
 * array I/O (src/sciio/, docs/design/scientific_io.md).
 *
 * The companion of sciio_tests: where that suite checks what the formats do
 * with good data, this one checks what they do with data built to hurt them --
 * every case is a defect that was found by an adversarial pass and fixed, kept
 * here so it stays fixed. The hostile files are generated at test time (byte
 * arrays, or Parquet pages assembled with the module's own Thrift writer), so
 * no fixture is checked in. Each case names the defect it guards.
 *
 * The rule for every case: a hostile file gives a message and $Failed -- never
 * a crash, never memory out of proportion to the file, never a silently wrong
 * answer -- and a narrowing Export that cannot be exact is refused.
 */
#if !defined(_WIN32) && !defined(_POSIX_C_SOURCE)
#define _POSIX_C_SOURCE 200809L    /* mkdtemp */
#endif
#if defined(__APPLE__) && !defined(_DARWIN_C_SOURCE)
#define _DARWIN_C_SOURCE 1          /* mkdtemp under _POSIX_C_SOURCE */
#endif

#include "eval.h"
#include "parse.h"
#include "expr.h"
#include "symtab.h"
#include "core.h"
#include "print.h"
#include "test_utils.h"
#include "sciio/sciio_parquet_internal.h"

#include <math.h>
#include <stdarg.h>
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

#ifdef USE_HDF5
#include <hdf5.h>
#endif
#ifdef USE_ECCODES
#include <eccodes.h>
#endif
#ifdef USE_NETCDF
#include <netcdf.h>
#endif
#ifndef _WIN32
#include <sys/stat.h>
#include <unistd.h>                 /* symlink */
#endif

static char D[512];                     /* scratch directory, trailing '/' */
static int checks = 0, failures = 0;

/* ------------------------------------------------------------ harness */

/* "$D" -> D */
static char* subst(const char* in)
{
    size_t dl = strlen(D), n = 0, cap = strlen(in) + 1;
    const char* p;
    char* out;
    for (p = in; *p; p++) if (p[0] == '$' && p[1] == 'D') cap += dl;
    out = (char*)malloc(cap);
    for (p = in; *p; p++) {
        if (p[0] == '$' && p[1] == 'D') { memcpy(out + n, D, dl); n += dl; p++; }
        else out[n++] = *p;
    }
    out[n] = '\0';
    return out;
}

static Expr* eval_src(const char* input)
{
    char* s = subst(input);
    Expr* p = parse_expression(s);
    Expr* r;
    if (!p) { fprintf(stderr, "parse failed: %s\n", s); free(s); return NULL; }
    free(s);
    r = evaluate(p);
    expr_free(p);
    return r;
}

static void check_true(const char* input, const char* file, int line)
{
    Expr* r = eval_src(input);
    bool ok = r && r->type == EXPR_SYMBOL && strcmp(r->data.symbol.name, "True") == 0;
    checks++;
    if (!ok) {
        char* s = r ? expr_to_string(r) : NULL;
        fprintf(stderr, "FAIL %s:%d: expected True\n  input: %s\n  got:   %s\n", file, line, input, s ? s : "(null)");
        free(s);
        failures++;
    }
    if (r) expr_free(r);
}
#define TRUE_(input) check_true(input, __FILE__, __LINE__)

/* The call gives $Failed (messages are muted by the harness). */
#define FAILS(input) TRUE_("Quiet[" input "] === $Failed")

static void run(const char* input)
{
    Expr* r = eval_src(input);
    if (r) expr_free(r);
}

static void write_bytes(const char* name, const void* b, size_t n)
{
    char path[1024];
    FILE* f;
    snprintf(path, sizeof path, "%s%s", D, name);
    f = fopen(path, "wb");
    if (f) { if (n) fwrite(b, 1, n, f); fclose(f); }
}

static void write_text(const char* name, const char* text) { write_bytes(name, text, strlen(text)); }

/* ------------------------------------------------- Parquet file builder */

/* A page: header (Thrift compact) + body. */
static void pq_page(PqBuf* out, int type, int64_t usz, const void* body, size_t csz, int32_t nvals, int enc)
{
    PqBuf h;
    pq_buf_init(&h);
    tw_i32(&h, 1, type);
    tw_i32(&h, 2, (int32_t)usz);
    tw_i32(&h, 3, (int32_t)csz);
    if (type == PQ_PAGE_DICTIONARY) {
        tw_struct(&h, 7);
        tw_i32(&h, 1, nvals);
        tw_i32(&h, 2, PQ_ENC_PLAIN);
        tw_end(&h);
    } else {
        tw_struct(&h, 5);
        tw_i32(&h, 1, nvals);
        tw_i32(&h, 2, enc);
        tw_i32(&h, 3, PQ_ENC_RLE);
        tw_i32(&h, 4, PQ_ENC_RLE);
        tw_end(&h);
    }
    tw_end(&h);
    pq_buf_put(out, h.b, h.n);
    pq_buf_put(out, body, csz);
    pq_buf_free(&h);
}

/* A one-column REQUIRED file of physical type `phys`: `nrg` row groups of
 * `rg_rows` rows each, every one holding the column chunk `chunk`, and a
 * footer claiming `rows_claim` rows (-1: the true total). */
static void pq_file(const char* name, int phys, int codec, int nrg, int64_t rg_rows, int64_t rows_claim,
                    const PqBuf* chunk)
{
    PqBuf f, foot;
    int64_t* start = (int64_t*)calloc((size_t)nrg, sizeof(int64_t));
    int r;
    pq_buf_init(&f);
    pq_buf_init(&foot);
    pq_buf_put(&f, "PAR1", 4);
    for (r = 0; r < nrg; r++) { start[r] = (int64_t)f.n; pq_buf_put(&f, chunk->b, chunk->n); }
    tw_i32(&foot, 1, 1);
    tw_list(&foot, 2, TC_STRUCT, 2);
    tw_struct_elem(&foot); tw_str(&foot, 4, "schema"); tw_i32(&foot, 5, 1); tw_end(&foot);
    tw_struct_elem(&foot); tw_i32(&foot, 1, phys); tw_i32(&foot, 3, PQ_REQUIRED); tw_str(&foot, 4, "x"); tw_end(&foot);
    tw_i64(&foot, 3, rows_claim >= 0 ? rows_claim : rg_rows * nrg);
    tw_list(&foot, 4, TC_STRUCT, nrg);
    for (r = 0; r < nrg; r++) {
        int64_t rows = rows_claim >= 0 ? rows_claim / nrg : rg_rows;
        tw_struct_elem(&foot);
        tw_list(&foot, 1, TC_STRUCT, 1);
        tw_struct_elem(&foot);
        tw_i64(&foot, 2, start[r]);
        tw_struct(&foot, 3);
        tw_i32(&foot, 1, phys);
        tw_list(&foot, 2, TC_I32, 1); tw_elem_i32(&foot, PQ_ENC_PLAIN);
        tw_list(&foot, 3, TC_BINARY, 1); tw_elem_str(&foot, "x");
        tw_i32(&foot, 4, codec);
        tw_i64(&foot, 5, rows);
        tw_i64(&foot, 6, (int64_t)chunk->n);
        tw_i64(&foot, 7, (int64_t)chunk->n);
        tw_i64(&foot, 9, start[r]);
        tw_end(&foot);
        tw_end(&foot);
        tw_i64(&foot, 2, (int64_t)chunk->n);
        tw_i64(&foot, 3, rows);
        tw_end(&foot);
    }
    tw_end(&foot);
    pq_buf_put(&f, foot.b, foot.n);
    pq_buf_le32(&f, (uint32_t)foot.n);
    pq_buf_put(&f, "PAR1", 4);
    write_bytes(name, f.b, f.n);
    pq_buf_free(&f);
    pq_buf_free(&foot);
    free(start);
}

static void put_i64(PqBuf* b, int64_t v)
{
    uint8_t x[8];
    int i;
    for (i = 0; i < 8; i++) x[i] = (uint8_t)((uint64_t)v >> (8 * i));
    pq_buf_put(b, x, 8);
}

/* ======================================================= shared layer */

/* A file can declare a shape with a zero dimension and a huge leading one:
 * {10^11, 0} holds no element, but its nested-empty-List form has 10^11 Lists.
 * It was built (an unbounded allocation from a 40-byte file); now its node
 * count is checked against memory first. */
static void test_empty_shapes(void)
{
    write_text("m0.mtx", "%%MatrixMarket matrix array real general\n100000000000 0\n");
    FAILS("Import[\"$Dm0.mtx\"]");
    write_text("m0c.mtx", "%%MatrixMarket matrix coordinate real general\n100000000000 0 0\n");
    FAILS("Import[\"$Dm0c.mtx\"]");
    /* the honest small cases keep their meaning */
    write_text("m1.mtx", "%%MatrixMarket matrix array real general\n2 0\n");
    TRUE_("Import[\"$Dm1.mtx\"] === {{}, {}}");
    write_text("m2.mtx", "%%MatrixMarket matrix coordinate real general\n0 3 0\n");
    TRUE_("Import[\"$Dm2.mtx\"] === {}");
    /* the session is intact */
    TRUE_("Import[\"$Dm1.mtx\", \"Dimensions\"] === {2, 0}");
#ifdef USE_HDF5
    {
        char path[1024];
        hid_t f, sp, ds;
        hsize_t dims[2];
        dims[0] = (hsize_t)1 << 40;
        dims[1] = 0;
        snprintf(path, sizeof path, "%se0.h5", D);
        f = H5Fcreate(path, H5F_ACC_TRUNC, H5P_DEFAULT, H5P_DEFAULT);
        sp = H5Screate_simple(2, dims, NULL);
        ds = H5Dcreate2(f, "/e", H5T_NATIVE_DOUBLE, sp, H5P_DEFAULT, H5P_DEFAULT, H5P_DEFAULT);
        H5Dclose(ds); H5Sclose(sp); H5Fclose(f);
        FAILS("Import[\"$De0.h5\", {\"Datasets\", \"/e\"}]");
        TRUE_("Import[\"$De0.h5\", \"Dimensions\"] === <|\"/e\" -> {1099511627776, 0}|>");
    }
#endif
}

/* ======================================================= export narrowing */

/* "DataFormat" -> "Real32" rounds, but a finite double past the float range
 * has no float: it was written as Infinity (and the C conversion is
 * undefined). Now Export::range, as for an integer narrowing. */
static void test_real32_range(void)
{
    FAILS("Export[\"$Dr.parquet\", <|\"a\" -> {1., 1.*^300}|>, \"DataFormat\" -> \"Real32\"]");
    FAILS("Export[\"$Dr.parquet\", <|\"a\" -> {3.4028235677973366*^38}|>, \"DataFormat\" -> \"Real32\"]");
    /* the largest double that rounds to FLT_MAX, and the infinities, are fine */
    TRUE_("(Export[\"$Dr2.parquet\", <|\"a\" -> {3.4028235677973362*^38, -Infinity, Infinity}|>, \"DataFormat\" -> \"Real32\"];"
          " Import[\"$Dr2.parquet\"][\"a\"] === {3.4028234663852886*^38, -Infinity, Infinity})");
#ifdef USE_HDF5
    FAILS("Export[\"$Dr.h5\", {1., 1.*^300}, \"DataFormat\" -> \"Real32\"]");
    FAILS("Export[\"$Dr.h5\", {1. + 1.*^300 I}, \"DataFormat\" -> \"ComplexReal32\"]");
    TRUE_("(Export[\"$Dr.h5\", {0.1, -2.5}, \"DataFormat\" -> \"Real32\"];"
          " Import[\"$Dr.h5\", {\"Datasets\", \"/Dataset1\"}] === {0.10000000149011612, -2.5})");
#endif
#ifdef USE_NETCDF
    FAILS("Export[\"$Dr.nc\", {1., -1.*^300}, \"DataFormat\" -> \"Real32\"]");
#endif
}

/* A subnormal double is a 53-bit MPFR to the numeric tower; Export refused it
 * as "not a machine number", so a file holding one could not be written back
 * once its array was unpacked. */
static void test_subnormals(void)
{
    TRUE_("(Export[\"$Ds.parquet\", <|\"a\" -> {4.9406564584124654*^-324, 1.}|>];"
          " Import[\"$Ds.parquet\"][\"a\"][[1]] == 4.9406564584124654*^-324)");
    TRUE_("(Export[\"$Ds.mtx\", {{4.9406564584124654*^-324, 2.2250738585072014*^-308}}];"
          " Import[\"$Ds.mtx\"][[1, 1]] == 4.9406564584124654*^-324)");
    /* an arbitrary-precision number still needs N first */
    FAILS("Export[\"$Ds2.mtx\", {{N[Pi, 30]}}]");
}

/* A complex element with an infinite part was ComplexInfinity whatever its
 * direction, and with a NaN part Indeterminate even when the other part was
 * infinite; Export could not write either back (nonnum). Now an infinite
 * part wins (C99 Annex G), the direction is kept when the other part is a
 * number, and Export writes every complex infinity back. */
static void test_complex_infinities(void)
{
#ifdef USE_HDF5
    TRUE_("(Export[\"$Dci.h5\", {ComplexInfinity, DirectedInfinity[I], -I Infinity, Infinity, DirectedInfinity[1 - I], 1. + 2. I, Indeterminate, -Infinity}];"
          " Import[\"$Dci.h5\", {\"Datasets\", 1}] === {ComplexInfinity, DirectedInfinity[I], -I Infinity, Infinity, DirectedInfinity[1 - I], 1. + 2. I, Indeterminate, -Infinity})");
    {
        char path[1024];
        hid_t f, sp, ds, ct;
        hsize_t dims[1] = { 4 };
        /* (inf, 3), (nan, inf), (-2, -inf), (nan, 1) */
        double v[8] = { HUGE_VAL, 3.0, 0.0, HUGE_VAL, -2.0, -HUGE_VAL, 0.0, 1.0 };
        v[2] = v[6] = HUGE_VAL - HUGE_VAL;     /* NaN */
        snprintf(path, sizeof path, "%sci2.h5", D);
        ct = H5Tcreate(H5T_COMPOUND, 16);
        H5Tinsert(ct, "r", 0, H5T_NATIVE_DOUBLE);
        H5Tinsert(ct, "i", 8, H5T_NATIVE_DOUBLE);
        f = H5Fcreate(path, H5F_ACC_TRUNC, H5P_DEFAULT, H5P_DEFAULT);
        sp = H5Screate_simple(1, dims, NULL);
        ds = H5Dcreate2(f, "/z", ct, sp, H5P_DEFAULT, H5P_DEFAULT, H5P_DEFAULT);
        H5Dwrite(ds, ct, H5S_ALL, H5S_ALL, H5P_DEFAULT, v);
        H5Dclose(ds); H5Sclose(sp); H5Tclose(ct); H5Fclose(f);
        TRUE_("Import[\"$Dci2.h5\", {\"Datasets\", \"/z\"}] === {Infinity, ComplexInfinity, -I Infinity, Indeterminate}");
    }
#endif
}

/* ======================================================= Parquet */

static void test_parquet(void)
{
    PqBuf c;
    int64_t k;

    /* sanity: the builder makes a file the reader takes */
    pq_buf_init(&c);
    {
        PqBuf body;
        pq_buf_init(&body);
        for (k = 1; k <= 3; k++) put_i64(&body, k);
        pq_page(&c, PQ_PAGE_DATA, (int64_t)body.n, body.b, body.n, 3, PQ_ENC_PLAIN);
        pq_buf_free(&body);
    }
    pq_file("ok.parquet", PQ_INT64, PQ_CODEC_UNCOMPRESSED, 2, 3, -1, &c);
    TRUE_("Import[\"$Dok.parquet\"] === <|\"x\" -> {1, 2, 3, 1, 2, 3}|>");

    /* A footer row count the pages do not hold: the column buffer was
     * pre-faulted at the claimed size (a 9 KB file cost 1.1 GB of RSS for a
     * claim of 2*10^8 rows) before the first page contradicted it. */
    pq_file("rows.parquet", PQ_INT64, PQ_CODEC_UNCOMPRESSED, 1, 3, 200000000, &c);
    FAILS("Import[\"$Drows.parquet\"]");
    pq_buf_free(&c);

    /* PLAIN pages hold exactly their values: 5 values' bytes under a count of
     * 3 (the shape of an INT64 page read under an INT32 schema) silently gave
     * the first three. */
    pq_buf_init(&c);
    {
        PqBuf body;
        pq_buf_init(&body);
        for (k = 1; k <= 5; k++) put_i64(&body, k);
        pq_page(&c, PQ_PAGE_DATA, (int64_t)body.n, body.b, body.n, 3, PQ_ENC_PLAIN);
        pq_buf_free(&body);
    }
    pq_file("trail.parquet", PQ_INT64, PQ_CODEC_UNCOMPRESSED, 1, 3, -1, &c);
    FAILS("Import[\"$Dtrail.parquet\"]");
    pq_buf_free(&c);

    /* A dictionary page claiming 2^31 - 1 entries in 16 bytes sized its
     * entry buffer from the claim. */
    pq_buf_init(&c);
    {
        PqBuf d;
        uint8_t idx[3] = { 1, 6, 0 };       /* bit width 1, RLE run of 3 zeros */
        pq_buf_init(&d);
        put_i64(&d, 10); put_i64(&d, 20);
        pq_page(&c, PQ_PAGE_DICTIONARY, 16, d.b, d.n, INT32_MAX, PQ_ENC_PLAIN);
        pq_page(&c, PQ_PAGE_DATA, 3, idx, 3, 3, PQ_ENC_RLE_DICTIONARY);
        pq_buf_free(&d);
    }
    pq_file("dict.parquet", PQ_INT64, PQ_CODEC_UNCOMPRESSED, 1, 3, -1, &c);
    FAILS("Import[\"$Ddict.parquet\"]");
    pq_buf_free(&c);

#ifdef USE_ZLIB
    /* Decompression bomb: a gzip page of 32 MiB of zeros for ONE value, in
     * four row groups. Each page was decompressed in full (in parallel); a
     * 130 KB zstd file cost 3.9 GB. A page's uncompressed size is now bounded
     * by what its values can need. */
    {
        size_t zn = (size_t)32 << 20, glen = 0;
        uint8_t* zeros = (uint8_t*)calloc(zn, 1);
        uint8_t* gz = NULL;
        if (zeros && pq_compress(PQ_CODEC_GZIP, 9, zeros, zn, &gz, &glen) == 0) {
            pq_buf_init(&c);
            pq_page(&c, PQ_PAGE_DATA, (int64_t)zn, gz, glen, 1, PQ_ENC_PLAIN);
            pq_file("bomb.parquet", PQ_INT64, PQ_CODEC_GZIP, 4, 1, -1, &c);
            FAILS("Import[\"$Dbomb.parquet\"]");
            pq_buf_free(&c);
        }
        free(gz);
        free(zeros);
    }
#endif

    /* Export: "RowGroupSize" -> 2^63 - 1 overflowed ceil(rows / size) to a
     * negative row-group count and wrote a corrupt footer while answering
     * success. */
    TRUE_("(Export[\"$Drg.parquet\", <|\"a\" -> {1, 2, 3}|>, \"RowGroupSize\" -> 2^63 - 1];"
          " Import[\"$Drg.parquet\"] === <|\"a\" -> {1, 2, 3}|>)");
    TRUE_("(Export[\"$Drg1.parquet\", <|\"a\" -> Range[10]|>, \"RowGroupSize\" -> 3];"
          " Import[\"$Drg1.parquet\", \"RowGroupCount\"] === 4 && Import[\"$Drg1.parquet\"][\"a\"] === Range[10])");
    /* option values of the wrong kind are refused, not ignored */
    FAILS("Export[\"$Dopt.parquet\", <|\"a\" -> {1}|>, \"RowGroupSize\" -> \"x\"]");
    FAILS("Export[\"$Dopt.parquet\", <|\"a\" -> {1}|>, \"CompressionLevel\" -> \"x\"]");
    FAILS("Export[\"$Dopt.parquet\", <|\"a\" -> {1}|>, \"Metadata\" -> <|\"k\" -> 3|>]");
    FAILS("Export[\"$Dopt.parquet\", <|\"a\" -> {1}|>, \"DataFormat\" -> {\"misspelt\" -> \"Integer8\"}]");
    TRUE_("(Export[\"$Dopt.parquet\", <|\"a\" -> {1}|>, \"Metadata\" -> <|\"k\" -> \"v\"|>, \"DataFormat\" -> {\"a\" -> \"Integer8\"}];"
          " {Import[\"$Dopt.parquet\", \"Metadata\"], Import[\"$Dopt.parquet\", \"ColumnTypes\"]} === {<|\"k\" -> \"v\"|>, {\"Integer8\"}})");
}

/* ======================================================= Matrix Market */

static void test_mtx(void)
{
    /* A Hermitian matrix has a real diagonal; a complex one was kept, giving
     * a matrix that is not Hermitian (skew-symmetric storage already refused
     * a nonzero diagonal). */
    write_text("h.mtx", "%%MatrixMarket matrix coordinate complex hermitian\n2 2 2\n1 1 1 2\n2 1 3 4\n");
    FAILS("Import[\"$Dh.mtx\"]");
    write_text("ha.mtx", "%%MatrixMarket matrix array complex hermitian\n2 2\n1 5\n2 3\n4 0\n");
    FAILS("Import[\"$Dha.mtx\"]");
    write_text("hok.mtx", "%%MatrixMarket matrix coordinate complex hermitian\n2 2 2\n1 1 1 0\n2 1 3 4\n");
    TRUE_("Normal[Import[\"$Dhok.mtx\"]] === {{1., 3. - 4. I}, {3. + 4. I, 0.}}");
    /* the stored triangle is the file's, unchecked */
    TRUE_("Head[Import[\"$Dh.mtx\", \"MatrixStructure\" -> \"Stored\"]] === SparseArray");

    /* An Integer past 64 bits in a SparseArray was written as a rounded real
     * (a dense matrix refuses it). */
    FAILS("Export[\"$Db.mtx\", SparseArray[{{1, 1} -> 2^70 + 1, {2, 2} -> 1}]]");
    FAILS("Export[\"$Db.mtx\", SparseArray[{{1, 1} -> 0.5, {2, 2} -> 2^64}]]");
}

/* ======================================================= HDF5 */

static void test_hdf5(void)
{
#ifdef USE_HDF5
    char path[1024];
    hid_t f, g, sp, ds, st;
    hsize_t one[1] = { 8 };
    int k;
    /* A hard link back to the root made a cycle the listing followed to a
     * depth cap: hundreds of thousands of bogus paths, and "Data" re-read one
     * dataset until killed. Each group is now listed once. */
    snprintf(path, sizeof path, "%scycle.h5", D);
    f = H5Fcreate(path, H5F_ACC_TRUNC, H5P_DEFAULT, H5P_DEFAULT);
    g = H5Gcreate2(f, "/g", H5P_DEFAULT, H5P_DEFAULT, H5P_DEFAULT);
    sp = H5Screate_simple(1, one, NULL);
    ds = H5Dcreate2(g, "x", H5T_NATIVE_DOUBLE, sp, H5P_DEFAULT, H5P_DEFAULT, H5P_DEFAULT);
    H5Dclose(ds);
    H5Lcreate_hard(f, "/", g, "up", H5P_DEFAULT, H5P_DEFAULT);
    H5Lcreate_hard(f, "/g", g, "self", H5P_DEFAULT, H5P_DEFAULT);
    H5Gclose(g);
    H5Fclose(f);
    TRUE_("Import[\"$Dcycle.h5\"] === {\"/g/x\"} && Import[\"$Dcycle.h5\", \"Groups\"] === {\"/\", \"/g\"}");
    TRUE_("Keys[Import[\"$Dcycle.h5\", \"Data\"]] === {\"/g/x\"}");
    /* a second path to the same dataset still reads by name */
    TRUE_("Length[Import[\"$Dcycle.h5\", {\"Datasets\", \"/g/self/up/g/x\"}]] === 8");

    /* ... and the same cap silently cut a legitimately deep file */
    snprintf(path, sizeof path, "%sdeep.h5", D);
    f = H5Fcreate(path, H5F_ACC_TRUNC, H5P_DEFAULT, H5P_DEFAULT);
    g = f;
    for (k = 0; k < 120; k++) {
        hid_t ng = H5Gcreate2(g, "n", H5P_DEFAULT, H5P_DEFAULT, H5P_DEFAULT);
        if (g != f) H5Gclose(g);
        g = ng;
    }
    ds = H5Dcreate2(g, "leaf", H5T_NATIVE_DOUBLE, sp, H5P_DEFAULT, H5P_DEFAULT, H5P_DEFAULT);
    H5Dclose(ds);
    H5Gclose(g);
    H5Fclose(f);
    TRUE_("Length[Import[\"$Ddeep.h5\", \"Groups\"]] === 121 && Length[Import[\"$Ddeep.h5\", {\"Datasets\", 1}]] === 8");

    /* A fixed-length string type of 2^31 bytes sized count x size unchecked:
     * eight elements asked for 16 GB. */
    snprintf(path, sizeof path, "%sbigstr.h5", D);
    f = H5Fcreate(path, H5F_ACC_TRUNC, H5P_DEFAULT, H5P_DEFAULT);
    st = H5Tcopy(H5T_C_S1);
    H5Tset_size(st, (size_t)1 << 31);
    ds = H5Dcreate2(f, "/big", st, sp, H5P_DEFAULT, H5P_DEFAULT, H5P_DEFAULT);
    if (ds >= 0) {
        H5Dclose(ds);
        FAILS("Import[\"$Dbigstr.h5\", {\"Datasets\", \"/big\"}]");
    }
    H5Tclose(st);
    H5Sclose(sp);
    H5Fclose(f);

    /* Ragged data whose first row is empty was written as an empty {2, 0}
     * array (the rows dropped). */
    FAILS("Export[\"$Drag.h5\", {{}, {1, 2}}]");
    TRUE_("(Export[\"$Drag2.h5\", {{}, {}}]; Import[\"$Drag2.h5\", \"Dimensions\"] === <|\"/Dataset1\" -> {2, 0}|>)");
    /* A part spec after a list of datasets was dropped. */
    TRUE_("(Export[\"$Dms.h5\", {\"/a\" -> Range[5], \"/b\" -> {{1, 2}, {3, 4}}}, \"Datasets\"];"
          " Import[\"$Dms.h5\", {\"Datasets\", {\"/a\", \"/b\"}, {2, 1}}] === {{2, 1}, {{3, 4}, {1, 2}}})");
    /* option values refused, not replaced */
    FAILS("Export[\"$Dopt.h5\", {1., 2.}, CompressionLevel -> \"x\"]");
    FAILS("Export[\"$Dopt.h5\", {1., 2.}, \"ChunkDimensions\" -> {0}]");
    FAILS("Export[\"$Dopt.h5\", {1., 2.}, \"ChunkDimensions\" -> {1, 1}]");
    FAILS("Export[\"$Dopt.h5\", {\"Datasets\" -> {\"/x\" -> {1.}}, \"Attributes\" -> {\"/x\" -> {1 -> 2}}}, \"Rules\"]");
#endif
}

/* ======================================================= netCDF */

static void test_netcdf(void)
{
#ifdef USE_NETCDF
    char path[1024];
    int nc, d, v, k;
    /* More than NC_MAX_DIMS (1024) dimensions in a group overflowed a fixed
     * stack array in "NamedDimensions" (a crash). */
    snprintf(path, sizeof path, "%sdims.nc", D);
    if (nc_create(path, NC_NETCDF4 | NC_CLOBBER, &nc) == NC_NOERR) {
        for (k = 0; k < 1100; k++) {
            char nm[32];
            snprintf(nm, sizeof nm, "d%d", k);
            nc_def_dim(nc, nm, 1, &d);
        }
        nc_def_var(nc, "v", NC_DOUBLE, 1, &d, &v);
        nc_close(nc);
        TRUE_("Length[Import[\"$Ddims.nc\", \"NamedDimensions\"]] === 1100");
    }
    /* Integer fill values compared through a double: a fill of 2^53 + 1
     * masked 2^53 and kept itself, and the int64 default fill (no double
     * holds it) never masked, so Missing[] did not round trip. */
    snprintf(path, sizeof path, "%sf53.nc", D);
    if (nc_create(path, NC_NETCDF4 | NC_CLOBBER, &nc) == NC_NOERR) {
        long long fill = 9007199254740993LL, data[4] = { 9007199254740993LL, 9007199254740992LL, 1, 2 };
        unsigned long long ufill = 7, udata[4] = { 7, 1, 2, 3 };
        double nan = HUGE_VAL - HUGE_VAL, ddata[4];
        int vu, vd;
        ddata[0] = nan; ddata[1] = 1; ddata[2] = 2; ddata[3] = 3;
        nc_def_dim(nc, "x", 4, &d);
        nc_def_var(nc, "v", NC_INT64, 1, &d, &v);
        nc_def_var_fill(nc, v, 0, &fill);
        nc_def_var(nc, "u", NC_UINT64, 1, &d, &vu);
        nc_def_var_fill(nc, vu, 0, &ufill);
        nc_def_var(nc, "f", NC_DOUBLE, 1, &d, &vd);
        nc_def_var_fill(nc, vd, 0, &nan);
        nc_enddef(nc);
        nc_put_var_longlong(nc, v, data);
        nc_put_var_ulonglong(nc, vu, udata);
        nc_put_var_double(nc, vd, ddata);
        nc_close(nc);
        TRUE_("Import[\"$Df53.nc\", {\"Datasets\", \"/v\"}] === {Missing[], 9007199254740992, 1, 2}");
        /* unsigned 64-bit variables were never masked; a NaN fill never matched */
        TRUE_("Import[\"$Df53.nc\", {\"Datasets\", \"/u\"}] === {Missing[], 1, 2, 3}");
        TRUE_("Import[\"$Df53.nc\", {\"Datasets\", \"/f\"}] === {Missing[], 1., 2., 3.}");
    }
    /* A 40-byte classic file declaring 2^31 - 1 dimensions: libnetcdf sizes
     * its table from the count before checking it (gigabytes; ncdump too).
     * The classic header is now walked, bounded, before nc_open. */
    {
        static const unsigned char cdf[40] = {
            'C', 'D', 'F', 1, 0, 0, 0, 0,  0, 0, 0, 0x0a, 0x7f, 0xff, 0xff, 0xff,
            0, 0, 0, 1, 'x', 0, 0, 0,  0, 0, 0, 5,  0, 0, 0, 0,  0, 0, 0, 0,  0, 0, 0, 0 };
        /* a 96-byte file declaring a 2.4 GB variable, read before its data
         * was found missing */
        static const unsigned char big[96] = {
            'C', 'D', 'F', 1, 0, 0, 0, 0,  0, 0, 0, 0x0a, 0, 0, 0, 1,
            0, 0, 0, 1, 'x', 0, 0, 0,  0x24, 0, 0, 0x10,  0, 0, 0, 0,  0, 0, 0, 0,
            0, 0, 0, 0x0b, 0, 0, 0, 1,  0, 0, 0, 1, 'w', 0, 0, 0,  0, 0, 0, 1, 0, 0, 0, 0,
            0, 0, 0, 0, 0, 0, 0, 0,  0, 0, 0, 4,  0, 0, 0, 0x40,  0, 0, 0, 0x50 };
        write_bytes("bomb.nc", cdf, sizeof cdf);
        FAILS("Import[\"$Dbomb.nc\", \"Dimensions\"]");
        write_bytes("big.nc", big, sizeof big);
        FAILS("Import[\"$Dbig.nc\", \"Data\"]");
    }
    TRUE_("(Export[\"$Dm64.nc\", {1, Missing[], 3}, \"DataFormat\" -> \"Integer64\"];"
          " Import[\"$Dm64.nc\", {\"Datasets\", 1}] === {1, Missing[], 3})");
    FAILS("Export[\"$Dopt.nc\", {1., 2.}, \"ChunkDimensions\" -> {0}]");
#endif
}

/* ======================================================= GRIB */

static void test_grib(void)
{
#ifdef USE_ECCODES
    /* Missing points were found by comparing values with a sentinel (1e300),
     * so a real 1e300 in a field with a bitmap read back Missing[]; and
     * Export's fallback sentinel could equal a value. */
    TRUE_("(Export[\"$Dg1.grib2\", {{1.*^300, Missing[]}, {3., 4.}}];"
          " Import[\"$Dg1.grib2\", {\"Data\", 1}] === {{1.*^300, Missing[]}, {3., 4.}})");
    TRUE_("(Export[\"$Dg2.grib2\", {{9999., Missing[]}, {-9.999*^20, 4.}}];"
          " Import[\"$Dg2.grib2\", {\"Data\", 1}] === {{9999., Missing[]}, {-9.999*^20, 4.}})");
    /* grid_complex reset bitsPerValue to 0: a constant field */
    TRUE_("(Export[\"$Dg3.grib2\", {{1, 2, 3}, {4, 5, 6.25}}, \"PackingType\" -> \"grid_complex\"];"
          " Max[Abs[Import[\"$Dg3.grib2\", {\"Data\", 1}] - {{1, 2, 3}, {4, 5, 6.25}}]] < 10^-3)");
    /* 59-63 bits wrote wrong values; non-integers were ignored */
    FAILS("Export[\"$Dg4.grib2\", {{1., 2.}, {3., 4.}}, \"PackingType\" -> \"grid_simple\", \"BitsPerValue\" -> 63]");
    FAILS("Export[\"$Dg4.grib2\", {{1., 2.}, {3., 4.}}, \"BitsPerValue\" -> 2.5]");
    FAILS("Export[\"$Dg4.grib2\", {{1., 2.}, {3., 4.}}, \"Edition\" -> \"1\"]");
    FAILS("Export[\"$Dg4.grib2\", {{1., 2.}, {3., 4.}}, \"PackingType\" -> \"no_such_packing\"]");
    /* geometry: decreasing longitudes run west, latitudes are checked,
     * a one-row field has one latitude, Metadata may not reshape the grid */
    TRUE_("(Export[\"$Dg5.grib2\", ConstantArray[1., {3, 4}], \"GeoPosition\" -> {{10, 50}, {-10, 20}}];"
          " Import[\"$Dg5.grib2\", {\"GeoPosition\", 1}][[2, 1]] === {50., 40., 30., 20.})");
    FAILS("Export[\"$Dg6.grib2\", ConstantArray[1., {3, 4}], \"GeoPosition\" -> {{100, 0}, {-100, 10}}]");
    TRUE_("(Export[\"$Dg7.grib2\", {{1., 2., 3.}}]; Union[Flatten[Import[\"$Dg7.grib2\", {\"GeoPosition\", 1}][[1]]]] === {90.})");
    FAILS("Export[\"$Dg8.grib2\", {{1., 2.}, {3., 4.}}, \"Metadata\" -> <|\"Ni\" -> 3|>]");
    /* element arguments the element does not take */
    run("Export[\"$Dg9.grib2\", {{{1., 2.}}, {{3., 4.}}}]");
    FAILS("Import[\"$Dg9.grib2\", {\"Data\", 2, 1}]");
    FAILS("Import[\"$Dg9.grib2\", {\"MessageCount\", 1}]");
    TRUE_("Import[\"$Dg9.grib2\", {\"Data\", {2, 1, 2}}] === {{{3., 4.}}, {{1., 2.}}, {{3., 4.}}}");

    /* A value count no message holds: five 200-byte messages claiming 10^8
     * values were allocated (and pre-faulted, 3.5 GB) before ecCodes refused
     * them. */
    {
        char path[1024];
        FILE* f;
        int k;
        snprintf(path, sizeof path, "%snv.grib2", D);
        f = fopen(path, "wb");
        for (k = 0; f && k < 5; k++) {
            codes_handle* h = codes_grib_handle_new_from_samples(NULL, "regular_ll_sfc_grib2");
            double v[12];
            const void* msg;
            size_t msz, i;
            for (i = 0; i < 12; i++) v[i] = (double)i;
            if (!h) break;
            codes_set_long(h, "Ni", 4);
            codes_set_long(h, "Nj", 3);
            codes_set_double_array(h, "values", v, 12);
            codes_set_long(h, "numberOfValues", 100000000);
            if (codes_get_message(h, &msg, &msz) == CODES_SUCCESS) fwrite(msg, 1, msz, f);
            codes_handle_delete(h);
        }
        if (f) fclose(f);
        FAILS("Import[\"$Dnv.grib2\", \"Data\"]");
    }
#endif
}

/* ======================================================= atomic Export */

/* Export opened the target first: a failure after that truncated an existing
 * file, or left a shorter one that read back as valid. It now writes a
 * temporary and renames it over the target only on success. */
static void test_atomic_export(void)
{
    TRUE_("(Export[\"$Dkeep.mtx\", {{1, 2}, {3, 4}}];"
          " Quiet[Export[\"$Dkeep.mtx\", {{1, 2}}, \"MatrixStructure\" -> \"Symmetric\"]];"
          " Import[\"$Dkeep.mtx\"] === {{1, 2}, {3, 4}})");
    TRUE_("(Export[\"$Dkeep.parquet\", <|\"a\" -> {1, 2}|>];"
          " Quiet[Export[\"$Dkeep.parquet\", <|\"a\" -> {1, 2}|>, \"DataFormat\" -> {\"a\" -> \"Integer8\", \"b\" -> \"Real32\"}]];"
          " Import[\"$Dkeep.parquet\"] === <|\"a\" -> {1, 2}|>)");
#ifdef USE_ECCODES
    TRUE_("(Export[\"$Dkeep.grib2\", {{1., 2.}, {3., 4.}}];"
          " Quiet[Export[\"$Dkeep.grib2\", {{{1., 2.}}, {{3., 4.}}, {{5., 6.}}},"
          "  \"Metadata\" -> {<|\"level\" -> 1|>, <|\"noSuchKey\" -> 1|>, <|\"level\" -> 3|>}]];"
          " Import[\"$Dkeep.grib2\", \"Data\"] === {{{1., 2.}, {3., 4.}}})");
    /* a refused second message leaves no file at all where there was none */
    TRUE_("(Quiet[Export[\"$Dnone.grib2\", {{{1., 2.}}, {{3., 4.}}},"
          "  \"Metadata\" -> {<|\"level\" -> 1|>, <|\"noSuchKey\" -> 1|>}]]; !FileExistsQ[\"$Dnone.grib2\"])");
#endif
#ifdef USE_HDF5
    TRUE_("(Export[\"$Dkeep.h5\", {1., 2.}];"
          " Quiet[Export[\"$Dkeep.h5\", {\"/a\" -> {1., 2.}, \"/b\" -> {x, 2}}, \"Datasets\"]];"
          " Import[\"$Dkeep.h5\"] === {\"/Dataset1\"})");
#endif
    /* no temporary is left behind */
    TRUE_("FileNames[\"*~sciio*\", \"$D\"] === {}");
#ifndef _WIN32
    {
        char a[1024], b[1024];
        /* a read-only target is refused, not replaced */
        run("Export[\"$Dro.mtx\", {{1, 2}}]");
        snprintf(a, sizeof a, "%sro.mtx", D);
        chmod(a, 0444);
        if (access(a, W_OK) != 0) {          /* not when running as root */
            FAILS("Export[\"$Dro.mtx\", {{5, 6}}]");
            TRUE_("Import[\"$Dro.mtx\"] === {{1, 2}}");
        }
        chmod(a, 0644);
        /* a symbolic link stays a link, to the rewritten file */
        run("Export[\"$Dreal.mtx\", {{1, 2}}]");
        snprintf(a, sizeof a, "%sreal.mtx", D);
        snprintf(b, sizeof b, "%slink.mtx", D);
        if (symlink(a, b) == 0) {
            struct stat st;
            TRUE_("(Export[\"$Dlink.mtx\", {{7, 8}}]; Import[\"$Dreal.mtx\"] === {{7, 8}})");
            checks++;
            if (lstat(b, &st) != 0 || !S_ISLNK(st.st_mode)) {
                fprintf(stderr, "FAIL %s:%d: the symbolic link was replaced by a file\n", __FILE__, __LINE__);
                failures++;
            }
        }
    }
#endif
    /* Export into a directory that does not exist */
    FAILS("Export[\"$Dno/such/dir/x.mtx\", {{1}}]");
}

/* ======================================================= main */

int main(void)
{
    char tmpl[512];
    const char* tmp = getenv("TMPDIR");
    symtab_init();
    core_init();
    test_mute_messages();      /* expected diagnostics; FAIL lines still print */
    snprintf(tmpl, sizeof tmpl, "%s/sciio_adv_XXXXXX", tmp && *tmp ? tmp : "/tmp");
    if (!mkdtemp(tmpl)) { perror("mkdtemp"); return 1; }
    snprintf(D, sizeof D, "%s/", tmpl);
    (void)run;

    test_empty_shapes();
    test_real32_range();
    test_subnormals();
    test_complex_infinities();
    test_parquet();
    test_mtx();
    test_hdf5();
    test_netcdf();
    test_grib();
    test_atomic_export();

    /* Corpus mode (not run by ctest): SCIIO_CORPUS=dir imports every file in
     * dir -- the default element and "Data" -- so a sanitizer build of this
     * suite can be pointed at a hostile corpus such as the files
     * tools/sciio/fuzz.py mutate --keep leaves behind. */
    {
        const char* corpus = getenv("SCIIO_CORPUS");
        if (corpus && *corpus && strlen(corpus) < 900 && !strchr(corpus, '"')) {
            char cmd[1200];
            snprintf(cmd, sizeof cmd,
                     "Total[Map[(Catch[Quiet[Import[#]], _SystemException]; Catch[Quiet[Import[#, \"Data\"]], _SystemException]; 1) &,"
                     " FileNames[\"*\", \"%s\"]]]", corpus);
            {
                Expr* r = eval_src(cmd);
                char* t = r ? expr_to_string(r) : NULL;
                printf("corpus %s: %s files imported\n", corpus, t ? t : "?");
                free(t);
                if (r) expr_free(r);
            }
        }
    }

    {
        char cmd[1024];
        snprintf(cmd, sizeof cmd, "rm -rf '%s'", tmpl);
        if (system(cmd) != 0) fprintf(stderr, "could not remove %s\n", tmpl);
    }
    printf("sciio_adversarial_tests: %d checks, %d failures\n", checks, failures);
    return failures ? 1 : 0;
}
