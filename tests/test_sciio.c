/* test_sciio.c -- scientific array I/O through Import / Export: HDF5, netCDF,
 * GRIB, Parquet and Matrix Market (src/sciio/, docs/design/scientific_io.md).
 *
 * Every check runs Mathilda source, as a user would. Round trips cover every
 * file type x rank 1-4, empty / scalar / large / complex data, attributes,
 * groups, hyperslabs, compression, NDArray results, packedness and dtype
 * preservation, missing values, and the error paths (missing file, garbage,
 * truncated file, wrong format). A format whose library was not compiled in is
 * checked for its ::nolib answer instead. The Parquet and Matrix Market
 * sections live in test_sciio_parquet.inc and test_sciio_mtx.inc,
 * the CSV, TSV and XLSX ones in test_sciio_table.inc.
 */
#if !defined(_WIN32) && !defined(_POSIX_C_SOURCE)
#define _POSIX_C_SOURCE 200809L    /* mkdtemp, truncate */
#endif
#if defined(__APPLE__) && !defined(_DARWIN_C_SOURCE)
#define _DARWIN_C_SOURCE 1          /* mkdtemp under _POSIX_C_SOURCE */
#endif

#include "test_sciio_util.h"

#include <stdarg.h>
#include <sys/types.h>
#include <sys/stat.h>

#ifdef USE_ECCODES
#include <eccodes.h>
#endif

char SCIIO_DIR[512];
int sciio_checks = 0, sciio_failures = 0;

/* "$D" -> SCIIO_DIR */
static char* subst(const char* in)
{
    size_t dl = strlen(SCIIO_DIR), n = 0, cap = strlen(in) + 1;
    const char* p;
    char* out;
    for (p = in; *p; p++) if (p[0] == '$' && p[1] == 'D') cap += dl;
    out = (char*)malloc(cap);
    for (p = in; *p; p++) {
        if (p[0] == '$' && p[1] == 'D') { memcpy(out + n, SCIIO_DIR, dl); n += dl; p++; }
        else out[n++] = *p;
    }
    out[n] = '\0';
    return out;
}

Expr* sciio_eval(const char* input)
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

void sciio_check_true(const char* input, const char* file, int line)
{
    Expr* r = sciio_eval(input);
    bool ok = r && r->type == EXPR_SYMBOL && strcmp(r->data.symbol.name, "True") == 0;
    sciio_checks++;
    if (!ok) {
        char* s = r ? expr_to_string(r) : NULL;
        fprintf(stderr, "FAIL %s:%d: expected True\n  input: %s\n  got:   %s\n", file, line, input, s ? s : "(null)");
        free(s);
        sciio_failures++;
    }
    if (r) expr_free(r);
}

/* The result's printed form is `want`, or the result equals `want` evaluated. */
void sciio_check_is(const char* input, const char* want, const char* file, int line)
{
    Expr* r = sciio_eval(input);
    char* s = r ? expr_to_string(r) : NULL;
    bool ok = s && strcmp(s, want) == 0;
    sciio_checks++;
    if (!ok && r) {
        Expr* w = sciio_eval(want);
        ok = w && expr_eq(r, w);
        if (w) expr_free(w);
    }
    if (!ok) {
        fprintf(stderr, "FAIL %s:%d:\n  input: %s\n  want:  %s\n  got:   %s\n", file, line, input, want, s ? s : "(null)");
        sciio_failures++;
    }
    free(s);
    if (r) expr_free(r);
}

/* printf-style SCIIO_TRUE */
static void truef(const char* file, int line, const char* fmt, ...)
{
    char buf[4096];
    va_list ap;
    va_start(ap, fmt);
    vsnprintf(buf, sizeof buf, fmt, ap);
    va_end(ap);
    sciio_check_true(buf, file, line);
}
#define SCIIO_TRUEF(...) truef(__FILE__, __LINE__, __VA_ARGS__)

static void run(const char* input)
{
    Expr* r = sciio_eval(input);
    if (r) expr_free(r);
}

/* Write `n` bytes of `text` to $D/name. */
static void write_file(const char* name, const char* text, size_t n)
{
    char path[1024];
    FILE* f;
    snprintf(path, sizeof path, "%s%s", SCIIO_DIR, name);
    f = fopen(path, "wb");
    if (f) { fwrite(text, 1, n, f); fclose(f); }
}

/* Copy the first `keep` bytes (keep < 0: all but -keep) of $D/src to $D/dst. */
static void truncate_copy(const char* src, const char* dst, long keep)
{
    char ps[1024], pd[1024];
    FILE* a;
    FILE* b;
    long sz;
    char* buf;
    snprintf(ps, sizeof ps, "%s%s", SCIIO_DIR, src);
    snprintf(pd, sizeof pd, "%s%s", SCIIO_DIR, dst);
    a = fopen(ps, "rb");
    if (!a) return;
    fseek(a, 0, SEEK_END);
    sz = ftell(a);
    fseek(a, 0, SEEK_SET);
    buf = (char*)malloc((size_t)sz + 1);
    if (fread(buf, 1, (size_t)sz, a) != (size_t)sz) sz = 0;
    fclose(a);
    if (keep < 0) keep = sz + keep;
    if (keep > sz) keep = sz;
    if (keep < 0) keep = 0;
    b = fopen(pd, "wb");
    if (b) { fwrite(buf, 1, (size_t)keep, b); fclose(b); }
    free(buf);
}

/* An error path: `input` returns $Failed and emits a message (Check sees it). */
#define SCIIO_FAILS(input) do { \
    char _b[4096]; \
    snprintf(_b, sizeof _b, "Quiet[Check[(%s) === $Failed && False, True]]", input); \
    sciio_check_true(_b, __FILE__, __LINE__); \
    snprintf(_b, sizeof _b, "Quiet[%s] === $Failed", input); \
    sciio_check_true(_b, __FILE__, __LINE__); \
} while (0)

/* ------------------------------------------------- shared: every dtype x rank */

typedef struct { const char* type; const char* gen; } TypeCase;

/* Data generators exactly representable in each file type. `#` is the shape. */
static const TypeCase k_types[] = {
    { "Integer8", "RandomInteger[{-128, 127}, #]" },
    { "Integer16", "RandomInteger[{-32768, 32767}, #]" },
    { "Integer32", "RandomInteger[{-2^31, 2^31 - 1}, #]" },
    { "Integer64", "RandomInteger[{-2^63, 2^63 - 1}, #]" },
    { "UnsignedInteger8", "RandomInteger[{0, 255}, #]" },
    { "UnsignedInteger16", "RandomInteger[{0, 65535}, #]" },
    { "UnsignedInteger32", "RandomInteger[{0, 2^32 - 1}, #]" },
    { "UnsignedInteger64", "RandomInteger[{0, 2^63 - 1}, #]" },
    { "Real32", "RandomInteger[{-10^6, 10^6}, #]/8." },
    { "Real64", "RandomReal[{-1, 1}, #]" },
    { "ComplexReal32", "(RandomInteger[{-1000, 1000}, #] + I RandomInteger[{1, 1000}, #])/4." },
    { "ComplexReal64", "RandomComplex[{-1 - I, 1 + I}, #]" },
};

static const char* const k_shapes[] = { "{7}", "{3, 5}", "{2, 3, 4}", "{2, 3, 2, 3}" };

/* Round trip of every type x rank through format `ext` (file names t<k>.<ext>). */
static void dtype_rank_roundtrip(const char* ext, const char* fmtname, bool complex_ok)
{
    size_t t, r;
    for (t = 0; t < sizeof k_types / sizeof k_types[0]; t++) {
        bool cplx = strncmp(k_types[t].type, "Complex", 7) == 0;
        if (cplx && !complex_ok) continue;
        for (r = 0; r < 4; r++) {
            char gen[256];
            const char* g = k_types[t].gen;
            size_t n = 0;
            for (; *g; g++) {
                if (*g == '#') { n += (size_t)snprintf(gen + n, sizeof gen - n, "%s", k_shapes[r]); }
                else gen[n++] = *g;
            }
            gen[n] = '\0';
            SCIIO_TRUEF("Module[{d = %s, r, f = \"%st%zu_%zu.%s\"}, Export[f, d, \"DataFormat\" -> \"%s\"]; "
                        "r = Import[f, {\"Datasets\", 1}]; "
                        "r === d && PackedArrayQ[r] && Dimensions[r] === %s && "
                        "Values[Import[f, \"DataFormat\"]] === {\"%s\"}]",
                        gen, SCIIO_DIR, t, r, ext, k_types[t].type, k_shapes[r], k_types[t].type);
            (void)fmtname;
        }
    }
}

/* ======================================================================= HDF5 */

static void test_hdf5(void)
{
#ifdef USE_HDF5
    /* every file type x rank 1-4 */
    dtype_rank_roundtrip("h5", "HDF5", true);

    /* default element, Data, names, groups */
    run("Export[\"$Dh1.h5\", {\"/x\" -> Range[10], \"/g/y\" -> N[Range[6]], \"/g/s\" -> {\"ab\", \"cde\"}, "
        "\"/c\" -> {1. + 2. I, 3. - I}, \"/t\" -> {True, False, True}}, \"Datasets\"]");
    SCIIO_IS("Import[\"$Dh1.h5\"]", "{\"/c\", \"/g/s\", \"/g/y\", \"/t\", \"/x\"}");
    SCIIO_IS("Import[\"$Dh1.h5\", \"Datasets\"]", "{\"/c\", \"/g/s\", \"/g/y\", \"/t\", \"/x\"}");
    SCIIO_IS("Import[\"$Dh1.h5\", \"Groups\"]", "{\"/\", \"/g\"}");
    SCIIO_IS("Import[\"$Dh1.h5\", {\"Datasets\", \"/g/s\"}]", "{\"ab\", \"cde\"}");
    SCIIO_IS("Import[\"$Dh1.h5\", {\"Datasets\", \"g/s\"}]", "{\"ab\", \"cde\"}");
    SCIIO_IS("Import[\"$Dh1.h5\", {\"Datasets\", \"/t\"}]", "{True, False, True}");
    SCIIO_IS("Import[\"$Dh1.h5\", {\"Datasets\", \"/c\"}]", "{1. + 2. I, 3. - I}");
    SCIIO_TRUE("Import[\"$Dh1.h5\", \"Data\"] === <|\"/c\" -> {1. + 2. I, 3. - I}, \"/g/s\" -> {\"ab\", \"cde\"}, "
               "\"/g/y\" -> N[Range[6]], \"/t\" -> {True, False, True}, \"/x\" -> Range[10]|>");
    SCIIO_TRUE("Import[\"$Dh1.h5\", {\"Data\", 5}] === Range[10]");
    SCIIO_TRUE("Import[\"$Dh1.h5\", {\"Datasets\", {\"/x\", \"/g/y\"}}] === {Range[10], N[Range[6]]}");
    SCIIO_IS("Import[\"$Dh1.h5\", \"DataFormat\"]",
             "<|\"/c\" -> \"ComplexReal64\", \"/g/s\" -> \"String\", \"/g/y\" -> \"Real64\", \"/t\" -> \"Boolean\", "
             "\"/x\" -> \"Integer64\"|>");
    SCIIO_IS("Import[\"$Dh1.h5\", \"Dimensions\"]",
             "<|\"/c\" -> {2}, \"/g/s\" -> {2}, \"/g/y\" -> {6}, \"/t\" -> {3}, \"/x\" -> {10}|>");
    SCIIO_TRUE("Import[\"$Dh1.h5\", \"Summary\"][\"DatasetCount\"] === 5");
    SCIIO_TRUE("MemberQ[Import[\"$Dh1.h5\", \"Elements\"], \"Attributes\"]");
    SCIIO_TRUE("Import[\"$Dh1.h5\", {\"HDF5\", \"Datasets\", \"/x\"}] === Range[10]");

    /* a bare array is /Dataset1; File[...] and an explicit format name */
    SCIIO_TRUE("Module[{a = RandomReal[1, {4, 5}]}, Export[\"$Dh2.h5\", a]; "
               "Import[\"$Dh2.h5\"] === {\"/Dataset1\"} && Import[File[\"$Dh2.h5\"], {\"Datasets\", \"/Dataset1\"}] === a]");
    SCIIO_TRUE("Module[{a = Range[5.]}, Export[\"$Dh2b.dat\", a, \"HDF5\"]; Import[\"$Dh2b.dat\", {\"HDF5\", \"Data\"}] === <|\"/Dataset1\" -> a|>]");
    /* an Association of datasets; a lone rule */
    SCIIO_TRUE("(Export[\"$Dh3.h5\", <|\"a\" -> {1, 2, 3, 4}, \"b\" -> {{1., 2.}, {3., 4.}}|>]; "
               "Import[\"$Dh3.h5\", \"Data\"] === <|\"/a\" -> {1, 2, 3, 4}, \"/b\" -> {{1., 2.}, {3., 4.}}|>)");
    SCIIO_TRUE("(Export[\"$Dh3b.h5\", \"/v\" -> {5, 6, 7, 8}]; Import[\"$Dh3b.h5\", {\"Datasets\", \"/v\"}] === {5, 6, 7, 8})");

    /* scalars, strings, empty arrays, rank 0 */
    SCIIO_TRUE("(Export[\"$Dh4.h5\", 3.5]; Import[\"$Dh4.h5\", {\"Datasets\", 1}] === 3.5)");
    SCIIO_TRUE("(Export[\"$Dh4.h5\", 7]; Import[\"$Dh4.h5\", {\"Datasets\", 1}] === 7)");
    SCIIO_TRUE("(Export[\"$Dh4.h5\", \"hello\"]; Import[\"$Dh4.h5\", {\"Datasets\", 1}] === \"hello\")");
    SCIIO_TRUE("(Export[\"$Dh4.h5\", {}]; Import[\"$Dh4.h5\", {\"Datasets\", 1}] === {} && "
               "Import[\"$Dh4.h5\", \"Dimensions\"] === <|\"/Dataset1\" -> {0}|>)");
    SCIIO_TRUE("(Export[\"$Dh4.h5\", {{\"a\", \"b\"}, {\"c\", \"\"}}]; Import[\"$Dh4.h5\", {\"Datasets\", 1}] === {{\"a\", \"b\"}, {\"c\", \"\"}})");

    /* NDArray and List results; dtype kept */
    SCIIO_TRUE("(Export[\"$Dh5.h5\", NDArray[{1., 2., 3.}, DataType -> \"float32\"]]; "
               "Module[{r = Import[\"$Dh5.h5\", {\"Datasets\", 1}, \"ArrayType\" -> \"NDArray\"]}, "
               "Head[r] === NDArray && DataType[r] === \"float32\" && Normal[r] === {1., 2., 3.}])");
    SCIIO_TRUE("Values[Import[\"$Dh5.h5\", \"DataFormat\"]] === {\"Real32\"}");
    SCIIO_TRUE("Module[{r = Import[\"$Dh5.h5\", {\"Datasets\", 1}, \"ArrayType\" -> \"List\"]}, r === {1., 2., 3.} && !PackedArrayQ[r]]");
    SCIIO_TRUE("PackedArrayQ[Import[\"$Dh5.h5\", {\"Datasets\", 1}]]");

    /* hyperslabs agree with Part */
    run("hm = RandomReal[1, {6, 7, 5}]; Export[\"$Dh6.h5\", hm]");
    SCIIO_TRUE("Import[\"$Dh6.h5\", {\"Datasets\", \"/Dataset1\", 2}] === hm[[2]]");
    SCIIO_TRUE("Import[\"$Dh6.h5\", {\"Datasets\", \"/Dataset1\", -1, 3}] === hm[[-1, 3]]");
    SCIIO_TRUE("Import[\"$Dh6.h5\", {\"Datasets\", \"/Dataset1\", 2 ;; 5, All, 1 ;; 5 ;; 2}] === hm[[2 ;; 5, All, 1 ;; 5 ;; 2]]");
    SCIIO_TRUE("Import[\"$Dh6.h5\", {\"Datasets\", \"/Dataset1\", {5, 1, 3}, 2 ;; -1, {4, 4}}] === hm[[{5, 1, 3}, 2 ;; -1, {4, 4}]]");
    SCIIO_TRUE("Import[\"$Dh6.h5\", {\"Datasets\", \"/Dataset1\", 1, 1, 1}] === hm[[1, 1, 1]]");
    SCIIO_TRUE("PackedArrayQ[Import[\"$Dh6.h5\", {\"Datasets\", \"/Dataset1\", 2 ;; 3}]]");
    SCIIO_FAILS("Import[\"$Dh6.h5\", {\"Datasets\", \"/Dataset1\", 9}]");
    SCIIO_FAILS("Import[\"$Dh6.h5\", {\"Datasets\", \"/Dataset1\", 1, 1, 1, 1}]");

    /* attributes on root, groups, datasets; the Rules form; DataFormat per dataset */
    run("Export[\"$Dh7.h5\", {\"Datasets\" -> {\"/i\" -> {1, 2, 3}, \"/g/x\" -> {1.5}}, "
        "\"Attributes\" -> {\"/i\" -> {\"units\" -> \"m\", \"scale\" -> 2.5, \"v\" -> {1, 2}}, \"/\" -> {\"title\" -> \"T\"}, "
        "\"/g\" -> {\"n\" -> 4}}, \"DataFormat\" -> {\"/i\" -> \"Integer16\"}}, \"Rules\"]");
    SCIIO_TRUE("Import[\"$Dh7.h5\", {\"Attributes\", \"/i\"}] === <|\"scale\" -> 2.5, \"units\" -> \"m\", \"v\" -> {1, 2}|>");
    SCIIO_TRUE("Import[\"$Dh7.h5\", \"Attributes\"][\"/\"] === <|\"title\" -> \"T\"|>");
    SCIIO_TRUE("Import[\"$Dh7.h5\", \"Attributes\"][\"/g\"] === <|\"n\" -> 4|>");
    SCIIO_TRUE("Import[\"$Dh7.h5\", \"DataFormat\"] === <|\"/g/x\" -> \"Real64\", \"/i\" -> \"Integer16\"|>");

    /* compression, chunking, encodings */
    SCIIO_TRUE("Module[{a = N[Range[300000]]}, Export[\"$Dh8.h5\", a, CompressionLevel -> 6]; "
               "Import[\"$Dh8.h5\", {\"Datasets\", 1}] === a && Values[Import[\"$Dh8.h5\", \"DataEncoding\"]] === {\"GZIP\"}]");
    SCIIO_TRUE("Module[{a = RandomInteger[100, {200, 300}]}, Export[\"$Dh8b.h5\", a, \"DataEncoding\" -> {\"Shuffle\", \"GZIP\"}, "
               "\"ChunkDimensions\" -> {50, 300}]; Import[\"$Dh8b.h5\", {\"Datasets\", 1}] === a && "
               "Values[Import[\"$Dh8b.h5\", \"DataEncoding\"]] === {{\"Shuffle\", \"GZIP\"}} && "
               "Values[Import[\"$Dh8b.h5\", \"ChunkDimensions\"]] === {{50, 300}}]");
    SCIIO_TRUE("FileSize[\"$Dh8.h5\"] < 300000*8/4");
    SCIIO_TRUE("Values[Import[\"$Dh2.h5\", \"DataEncoding\"]] === {\"None\"} && Values[Import[\"$Dh2.h5\", \"ChunkDimensions\"]] === {None}");

    /* appending */
    SCIIO_TRUE("(Export[\"$Dh9.h5\", \"/a\" -> {1, 2, 3, 4}]; Export[\"$Dh9.h5\", \"/b\" -> {5., 6., 7., 8.}, OverwriteTarget -> \"Append\"]; "
               "Import[\"$Dh9.h5\", \"Data\"] === <|\"/a\" -> {1, 2, 3, 4}, \"/b\" -> {5., 6., 7., 8.}|>)");
    SCIIO_TRUE("(Export[\"$Dh9.h5\", \"/a\" -> {9, 9, 9, 9}, OverwriteTarget -> \"Append\"]; Import[\"$Dh9.h5\", {\"Datasets\", \"/a\"}] === {9, 9, 9, 9})");

    /* large, exactness of int64 past 2^53, big unsigned values */
    SCIIO_TRUE("Module[{a = RandomInteger[{-2^62, 2^62}, 10^6]}, Export[\"$Dh10.h5\", a]; Import[\"$Dh10.h5\", {\"Datasets\", 1}] === a]");
    SCIIO_TRUE("(Export[\"$Dh10b.h5\", {2^53 + 1, -2^63}]; Import[\"$Dh10b.h5\", {\"Datasets\", 1}] === {2^53 + 1, -2^63})");
    SCIIO_TRUE("(Export[\"$Dh10c.h5\", {2^63 - 1, 1, 2, 3}, \"DataFormat\" -> \"UnsignedInteger64\"]; "
               "Import[\"$Dh10c.h5\", {\"Datasets\", 1}] === {2^63 - 1, 1, 2, 3})");
    SCIIO_TRUE("Module[{a = RandomReal[1, {100, 100, 10}]}, Export[\"$Dh10d.h5\", a, CompressionLevel -> 1]; "
               "Import[\"$Dh10d.h5\", {\"Datasets\", 1, 50 ;; 60, 7}] === a[[50 ;; 60, 7]]]");

    /* Integers up to 2^64 - 1 export as UnsignedInteger64 and read back exactly */
    SCIIO_TRUE("(Export[\"$Dh10e.h5\", {2^64 - 1, 0, 5, 2^63}]; Import[\"$Dh10e.h5\", {\"Datasets\", 1}] === {2^64 - 1, 0, 5, 2^63} && "
               "Values[Import[\"$Dh10e.h5\", \"DataFormat\"]] === {\"UnsignedInteger64\"})");
    SCIIO_FAILS("Export[\"$Dh10f.h5\", {-1, 2^63}]");
    SCIIO_FAILS("Export[\"$Dh10f.h5\", {1, 2^63}, \"DataFormat\" -> \"Integer64\"]");
    SCIIO_FAILS("Export[\"$Dh10f.h5\", {1, 2^64}]");

    /* non-finite reals come back as symbols */
    SCIIO_TRUE("(Export[\"$Dh11.h5\", {1., Indeterminate, Infinity, -Infinity}]; "
               "Import[\"$Dh11.h5\", {\"Datasets\", 1}] === {1., Indeterminate, Infinity, -Infinity})");

    /* mixed Integer / Real packs to Real; narrowing is range-checked */
    SCIIO_TRUE("(Export[\"$Dh12.h5\", {1, 2.5, 3}]; Import[\"$Dh12.h5\", {\"Datasets\", 1}] === {1., 2.5, 3.})");
    SCIIO_FAILS("Export[\"$Dh12b.h5\", {1, 200, 3}, \"DataFormat\" -> \"Integer8\"]");
    SCIIO_FAILS("Export[\"$Dh12b.h5\", {1.5, 2.}, \"DataFormat\" -> \"Integer32\"]");
    SCIIO_FAILS("Export[\"$Dh12b.h5\", {1, 2}, \"DataFormat\" -> \"Integer99\"]");
    SCIIO_TRUE("(Export[\"$Dh12c.h5\", {1, 2, 3}, \"DataFormat\" -> \"Real32\"]; Import[\"$Dh12c.h5\", {\"Datasets\", 1}] === {1., 2., 3.})");

    /* errors */
    SCIIO_FAILS("Import[\"$Dnope.h5\"]");
    SCIIO_FAILS("Import[\"$Dh1.h5\", {\"Datasets\", \"/nope\"}]");
    SCIIO_FAILS("Import[\"$Dh1.h5\", \"NoSuchElement\"]");
    SCIIO_FAILS("Export[\"$Dbad.h5\", {{1, 2}, {3}}]");
    SCIIO_FAILS("Export[\"$Dbad.h5\", {x, y}]");
    SCIIO_FAILS("Export[\"$Dbad.h5\", {1/2, 1/3}]");
    write_file("garbage.h5", "this is not an HDF5 file at all, just text\n", 44);
    SCIIO_FAILS("Import[\"$Dgarbage.h5\"]");
    truncate_copy("h10.h5", "trunc.h5", 4096);
    SCIIO_TRUE("Quiet[Module[{r = Import[\"$Dtrunc.h5\", {\"Datasets\", 1}]}, r === $Failed]]");
    truncate_copy("h10.h5", "trunc2.h5", 100);
    SCIIO_FAILS("Import[\"$Dtrunc2.h5\"]");
    SCIIO_FAILS("Export[\"/nonexistent-dir/x.h5\", {1, 2, 3}]");

    /* Export reads packed buffers without the evaluator materialising them */
    SCIIO_TRUE("Module[{a = Range[10^6]}, Export[\"$Dh13.h5\", <|\"x\" -> a, \"y\" -> N[a]|>]; "
               "Import[\"$Dh13.h5\", \"Data\"] === <|\"/x\" -> a, \"/y\" -> N[a]|>]");
#else
    SCIIO_FAILS("Import[\"$Dx.h5\"]");
    SCIIO_FAILS("Export[\"$Dx.h5\", {1, 2, 3}]");
#endif
}

/* ===================================================================== netCDF */

static void test_netcdf(void)
{
#ifdef USE_NETCDF
    dtype_rank_roundtrip("nc", "NetCDF", true);

    run("Export[\"$Dn1.nc\", {\"Datasets\" -> {\"temp\" -> {{1., 2.}, {3., 4.}}, \"n\" -> {1, 2, 3}, \"g/s\" -> {\"ab\", \"c\"}, "
        "\"lat\" -> {10., 20.}}, \"Attributes\" -> {\"temp\" -> {\"units\" -> \"K\", \"scale\" -> {1., 2.}}, \"Global\" -> {\"title\" -> \"X\"}, "
        "\"g\" -> {\"note\" -> \"group\"}}, \"DimensionNames\" -> {\"temp\" -> {\"lat\", \"lon\"}, \"lat\" -> {\"lat\"}}}, \"Rules\"]");
    SCIIO_IS("Import[\"$Dn1.nc\"]", "{\"/temp\", \"/n\", \"/lat\", \"/g/s\"}");
    SCIIO_TRUE("Import[\"$Dn1.nc\", {\"Datasets\", \"temp\"}] === {{1., 2.}, {3., 4.}}");
    SCIIO_TRUE("Import[\"$Dn1.nc\", {\"Datasets\", \"/g/s\"}] === {\"ab\", \"c\"}");
    SCIIO_TRUE("Import[\"$Dn1.nc\", \"Attributes\"][\"/temp\"] === <|\"units\" -> \"K\", \"scale\" -> {1., 2.}|>");
    SCIIO_TRUE("Import[\"$Dn1.nc\", \"Attributes\"][\"/\"] === <|\"title\" -> \"X\"|>");
    SCIIO_TRUE("Import[\"$Dn1.nc\", \"Attributes\"][\"/g\"] === <|\"note\" -> \"group\"|>");
    SCIIO_TRUE("Import[\"$Dn1.nc\", {\"Attributes\", \"Global\"}] === <|\"title\" -> \"X\"|>");
    SCIIO_TRUE("Import[\"$Dn1.nc\", \"DimensionNames\"][\"/temp\"] === {\"lat\", \"lon\"}");
    SCIIO_TRUE("Import[\"$Dn1.nc\", \"DimensionNames\"][\"/lat\"] === {\"lat\"}");
    SCIIO_TRUE("Import[\"$Dn1.nc\", \"NamedDimensions\"][\"lat\"] === 2");
    SCIIO_TRUE("Import[\"$Dn1.nc\", \"Dimensions\"] === <|\"/temp\" -> {2, 2}, \"/n\" -> {3}, \"/lat\" -> {2}, \"/g/s\" -> {2}|>");
    SCIIO_IS("Import[\"$Dn1.nc\", \"Version\"]", "\"netCDF-4\"");
    SCIIO_IS("Import[\"$Dn1.nc\", \"Groups\"]", "{\"/\", \"/g\"}");
    SCIIO_TRUE("Import[\"$Dn1.nc\", \"Metadata\"][\"/temp\", \"DimensionNames\"] === {\"lat\", \"lon\"}");
    SCIIO_TRUE("Import[\"$Dn1.nc\", \"Summary\"][\"DatasetCount\"] === 4");
    SCIIO_TRUE("Import[\"$Dn1.nc\", {\"Datasets\", \"temp\", 2, All}] === {3., 4.}");
    SCIIO_TRUE("Import[\"$Dn1.nc\", {\"Data\", 2}] === {1, 2, 3}");

    /* hyperslabs */
    run("nm = RandomInteger[1000, {8, 9, 4}]; Export[\"$Dn2.nc\", nm]");
    SCIIO_TRUE("Import[\"$Dn2.nc\", {\"Datasets\", 1, 2 ;; 8 ;; 3, -2, All}] === nm[[2 ;; 8 ;; 3, -2, All]]");
    SCIIO_TRUE("Import[\"$Dn2.nc\", {\"Datasets\", 1, {7, 2}, 1 ;; 3, {4, 1}}] === nm[[{7, 2}, 1 ;; 3, {4, 1}]]");
    SCIIO_TRUE("PackedArrayQ[Import[\"$Dn2.nc\", {\"Datasets\", 1}]]");

    /* missing values: the three modes, and the CF attributes */
    run("Export[\"$Dn3.nc\", {1., Missing[], 3., 4.}]");
    SCIIO_TRUE("Import[\"$Dn3.nc\", {\"Datasets\", 1}] === {1., Missing[], 3., 4.}");
    SCIIO_TRUE("Import[\"$Dn3.nc\", {\"Datasets\", 1}, \"MissingValues\" -> None] === {1., 9.969209968386869*^36, 3., 4.}");
    SCIIO_TRUE("Module[{r = Import[\"$Dn3.nc\", {\"Datasets\", 1}, \"MissingValues\" -> -1.]}, r === {1., -1., 3., 4.} && PackedArrayQ[r]]");
    SCIIO_TRUE("Import[\"$Dn3.nc\", {\"Datasets\", 1}, \"MissingValues\" -> x] === {1., x, 3., 4.}");
    run("Export[\"$Dn4.nc\", {\"Datasets\" -> {\"v\" -> {1, -999, 3, 50}}, \"Attributes\" -> {\"v\" -> {\"missing_value\" -> -999, \"valid_max\" -> 10}}}, \"Rules\"]");
    SCIIO_TRUE("Import[\"$Dn4.nc\", {\"Datasets\", \"v\"}] === {1, Missing[], 3, Missing[]}");
    SCIIO_TRUE("Import[\"$Dn4.nc\", {\"Datasets\", \"v\"}, \"MissingValues\" -> 0] === {1, 0, 3, 0}");
    SCIIO_TRUE("PackedArrayQ[Import[\"$Dn4.nc\", {\"Datasets\", \"v\"}, \"MissingValues\" -> None]]");
    /* scale_factor / add_offset only on request */
    run("Export[\"$Dn5.nc\", {\"Datasets\" -> {\"p\" -> {10, 20, 30, 40}}, \"Attributes\" -> {\"p\" -> {\"scale_factor\" -> 0.5, \"add_offset\" -> 1.}}, "
        "\"DataFormat\" -> {\"p\" -> \"Integer16\"}}, \"Rules\"]");
    SCIIO_TRUE("Import[\"$Dn5.nc\", {\"Datasets\", \"p\"}] === {10, 20, 30, 40}");
    SCIIO_TRUE("Import[\"$Dn5.nc\", {\"Datasets\", \"p\"}, \"ScaleOffset\" -> True] === {6., 11., 16., 21.}");
    SCIIO_TRUE("Import[\"$Dn5.nc\", \"DataFormat\"] === <|\"/p\" -> \"Integer16\"|>");

    /* booleans (xarray's dtype = "bool"), complex, scalars, strings, compression */
    SCIIO_TRUE("(Export[\"$Dn6.nc\", {True, False, True, True}]; Import[\"$Dn6.nc\", {\"Datasets\", 1}] === {True, False, True, True})");
    SCIIO_TRUE("(Export[\"$Dn6.nc\", {1. + 2. I, 3. - 4. I}]; Import[\"$Dn6.nc\", {\"Datasets\", 1}] === {1. + 2. I, 3. - 4. I})");
    SCIIO_TRUE("(Export[\"$Dn6.nc\", 2.5]; Import[\"$Dn6.nc\", {\"Datasets\", 1}] === 2.5)");
    SCIIO_TRUE("Module[{a = N[Range[200000]]}, Export[\"$Dn7.nc\", a, CompressionLevel -> 5]; "
               "Import[\"$Dn7.nc\", {\"Datasets\", 1}] === a && FileSize[\"$Dn7.nc\"] < 200000*8/4]");
    SCIIO_TRUE("(Export[\"$Dn8.nc\", \"/a\" -> {1, 2, 3, 4}]; Export[\"$Dn8.nc\", \"/b\" -> {1., 2., 3., 4.}, OverwriteTarget -> \"Append\"]; "
               "Import[\"$Dn8.nc\"] === {\"/a\", \"/b\"})");
    SCIIO_TRUE("(Export[\"$Dn9.nc\", {1., Indeterminate, Infinity}]; Import[\"$Dn9.nc\", {\"Datasets\", 1}] === {1., Indeterminate, Infinity})");
    SCIIO_TRUE("Module[{r = Import[\"$Dn2.nc\", {\"Datasets\", 1}, \"ArrayType\" -> \"NDArray\"]}, Head[r] === NDArray && Normal[r] === nm]");

    /* errors */
    SCIIO_FAILS("Import[\"$Dnope.nc\"]");
    SCIIO_FAILS("Import[\"$Dn1.nc\", {\"Datasets\", \"nope\"}]");
    SCIIO_FAILS("Import[\"$Dn1.nc\", \"NoSuchElement\"]");
    write_file("garbage.nc", "CDF garbage that is not netCDF\n", 31);
    SCIIO_FAILS("Import[\"$Dgarbage.nc\"]");
    truncate_copy("n7.nc", "trunc.nc", 2000);
    SCIIO_TRUE("Quiet[Module[{r = Import[\"$Dtrunc.nc\", {\"Datasets\", 1}]}, r === $Failed]]");
    SCIIO_FAILS("Export[\"$Dbad.nc\", {{1, 2}, {3}}]");
    SCIIO_FAILS("Export[\"$Dbad.nc\", {\"Datasets\" -> {\"a\" -> {1, 2}, \"b\" -> {1, 2, 3}}, \"DimensionNames\" -> {\"a\" -> {\"n\"}, \"b\" -> {\"n\"}}}, \"Rules\"]");
#else
    SCIIO_FAILS("Import[\"$Dx.nc\"]");
    SCIIO_FAILS("Export[\"$Dx.nc\", {1, 2, 3}]");
#endif
}

/* ======================================================================= GRIB */

#ifdef USE_ECCODES
/* The directory of ecCodes' sample messages, or NULL.  codes_samples_path
 * gives a search path, colon-separated once ECCODES_SAMPLES_PATH is set (the
 * variable's directories come first); the first entry that holds the sample
 * the tests read is used. */
static const char* grib_samples_dir(void)
{
    static char dir[1024];
    const char* path = codes_samples_path(NULL);
    while (path && *path) {
        const char* end = strchr(path, ':');
        size_t n = end ? (size_t)(end - path) : strlen(path);
        if (n > 0 && n < sizeof dir - 32) {
            char probe[1100];
            struct stat st;
            memcpy(dir, path, n);
            dir[n] = '\0';
            snprintf(probe, sizeof probe, "%s/regular_ll_sfc_grib2.tmpl", dir);
            if (stat(probe, &st) == 0) return dir;
        }
        path = end ? end + 1 : NULL;
    }
    return NULL;
}
#endif

static void test_grib(void)
{
#ifdef USE_ECCODES
    char buf[2048];
    const char* samples = grib_samples_dir();
    /* ecCodes' own sample messages (edition 1 and 2, regular and reduced grids) */
    if (samples) {
        snprintf(buf, sizeof buf, "Import[\"%s/regular_ll_sfc_grib2.tmpl\", {\"GRIB\", \"Dimensions\"}] === {{31, 16}}", samples);
        sciio_check_true(buf, __FILE__, __LINE__);
        snprintf(buf, sizeof buf, "Import[\"%s/regular_ll_sfc_grib2.tmpl\", {\"GRIB\", \"Datasets\"}] === {\"Temperature\"}", samples);
        sciio_check_true(buf, __FILE__, __LINE__);
        snprintf(buf, sizeof buf, "Module[{d = Import[\"%s/regular_ll_sfc_grib2.tmpl\", {\"GRIB\", \"Data\", 1}]}, "
                 "PackedArrayQ[d] && Dimensions[d] === {31, 16}]", samples);
        sciio_check_true(buf, __FILE__, __LINE__);
        snprintf(buf, sizeof buf, "Import[\"%s/regular_ll_sfc_grib2.tmpl\", {\"GRIB\", \"Metadata\", 1}][\"shortName\"] === \"t\"", samples);
        sciio_check_true(buf, __FILE__, __LINE__);
        snprintf(buf, sizeof buf, "Import[\"%s/regular_ll_pl_grib1.tmpl\", {\"GRIB\", \"Metadata\", 1, \"edition\"}] === 1", samples);
        sciio_check_true(buf, __FILE__, __LINE__);
        snprintf(buf, sizeof buf, "Module[{g = Import[\"%s/regular_ll_sfc_grib2.tmpl\", {\"GRIB\", \"GeoPosition\", 1}]}, "
                 "Dimensions[g] === {2, 31, 16} && g[[1, 1, 1]] === 60. && g[[1, -1, 1]] === 0. && g[[2, 1, -1]] === 30.]", samples);
        sciio_check_true(buf, __FILE__, __LINE__);
        snprintf(buf, sizeof buf, "Module[{d = Import[\"%s/reduced_gg_pl_32_grib2.tmpl\", {\"GRIB\", \"Data\", 1}]}, "
                 "PackedArrayQ[d] && ArrayDepth[d] === 1]", samples);
        sciio_check_true(buf, __FILE__, __LINE__);
    } else {
        /* an ecCodes whose compiled-in paths are gone (an install moved after
         * it was built) cannot decode anything: say so, not a skip */
        const char* p = codes_samples_path(NULL);
        fprintf(stderr, "ecCodes sample messages not found in \"%s\" "
                "(set ECCODES_SAMPLES_PATH and ECCODES_DEFINITION_PATH, or reinstall ecCodes)\n",
                p ? p : "");
        sciio_check_true("False", __FILE__, __LINE__);
    }

    /* round trips: exact (IEEE packing) in both editions, several messages */
    run("gf = Table[Sin[i/3.] Cos[j/5.], {i, 19}, {j, 36}]");
    SCIIO_TRUE("(Export[\"$Dg1.grib2\", gf, \"Metadata\" -> <|\"shortName\" -> \"2t\"|>]; "
               "Module[{r = Import[\"$Dg1.grib2\", {\"Data\", 1}]}, r === gf && PackedArrayQ[r]])");
    SCIIO_TRUE("Import[\"$Dg1.grib2\", {\"Metadata\", 1, \"shortName\"}] === \"2t\"");
    SCIIO_TRUE("Import[\"$Dg1.grib2\"] === {\"2 metre temperature\"}");
    SCIIO_TRUE("Import[\"$Dg1.grib2\", \"Dimensions\"] === {{19, 36}}");
    SCIIO_TRUE("Import[\"$Dg1.grib2\", \"DataFormat\"] === {\"Real64\"}");
    SCIIO_TRUE("Module[{g = Import[\"$Dg1.grib2\", {\"GeoPosition\", 1}]}, g[[1, 1, 1]] === 90. && g[[1, -1, 1]] === -90. && "
               "g[[2, 1, 1]] === 0. && g[[2, 1, -1]] === 350.]");
    SCIIO_TRUE("(Export[\"$Dg2.grib\", {gf, 2 gf, 3 gf}, \"Edition\" -> 1, \"Metadata\" -> {<|\"level\" -> 1|>, <|\"level\" -> 2|>, <|\"level\" -> 3|>}]; "
               "Import[\"$Dg2.grib\", \"MessageCount\"] === 3 && Import[\"$Dg2.grib\", {\"Data\", 3}] === 3 gf && "
               "Import[\"$Dg2.grib\", {\"Metadata\", 2, \"level\"}] === 2 && "
               "Import[\"$Dg2.grib\", {\"Metadata\", 1, \"edition\"}] === 1)");
    SCIIO_TRUE("Import[\"$Dg2.grib\", {\"Data\", 2 ;; 3}] === {2 gf, 3 gf}");
    SCIIO_TRUE("Import[\"$Dg2.grib\", {\"Data\", {3, 1}}] === {3 gf, gf}");
    SCIIO_TRUE("Import[\"$Dg2.grib\", \"Summary\"][\"MessageCount\"] === 3");
    SCIIO_TRUE("(Export[\"$Dg3.grib2\", gf, \"GeoPosition\" -> {{-10, 20}, {8, 55}}]; "
               "Module[{g = Import[\"$Dg3.grib2\", {\"GeoPosition\", 1}]}, g[[1, 1, 1]] === -10. && g[[1, -1, 1]] === 8. && "
               "g[[2, 1, -1]] === 55.])");
    /* float32 data is packed at 32 bits */
    SCIIO_TRUE("(Export[\"$Dg3b.grib2\", ToNDArray[gf, DataType -> \"float32\"]]; "
               "Import[\"$Dg3b.grib2\", {\"Data\", 1}] === Normal[ToNDArray[gf, DataType -> \"float32\"]])");
    /* lossy simple packing on request */
    SCIIO_TRUE("(Export[\"$Dg4.grib2\", gf, \"PackingType\" -> \"grid_simple\", \"BitsPerValue\" -> 12]; "
               "Max[Abs[Import[\"$Dg4.grib2\", {\"Data\", 1}] - gf]] < 10^-3 && "
               "Import[\"$Dg4.grib2\", {\"Metadata\", 1, \"packingType\"}] === \"grid_simple\")");
    /* missing values through the bitmap */
    run("gm = gf; gm[[2, 3]] = Missing[]; Export[\"$Dg5.grib2\", gm]");
    SCIIO_TRUE("Module[{r = Import[\"$Dg5.grib2\", {\"Data\", 1}]}, r[[2, 3]] === Missing[] && r[[2, 4]] === gf[[2, 4]]]");
    SCIIO_TRUE("Import[\"$Dg5.grib2\", {\"Metadata\", 1, \"numberOfMissing\"}] === 1");
    SCIIO_TRUE("Import[\"$Dg5.grib2\", {\"Data\", 1}, \"MissingValues\" -> None][[2, 3]] === 9999.");
    SCIIO_TRUE("PackedArrayQ[Import[\"$Dg5.grib2\", {\"Data\", 1}, \"MissingValues\" -> -1.]]");

    /* errors */
    SCIIO_FAILS("Import[\"$Dnope.grib2\"]");
    write_file("garbage.grib", "no GRIB messages in here\n", 25);
    SCIIO_FAILS("Import[\"$Dgarbage.grib\"]");
    truncate_copy("g2.grib", "trunc.grib", -200);
    SCIIO_TRUE("Quiet[Import[\"$Dtrunc.grib\", \"Data\"]] === $Failed || Length[Quiet[Import[\"$Dtrunc.grib\", \"Data\"]]] < 3");
    SCIIO_FAILS("Import[\"$Dg1.grib2\", {\"Data\", 5}]");
    SCIIO_FAILS("Import[\"$Dg1.grib2\", \"NoSuchElement\"]");
    SCIIO_FAILS("Export[\"$Dbad.grib2\", {1., 2., 3.}]");
    SCIIO_FAILS("Export[\"$Dbad.grib2\", gf, \"Edition\" -> 3]");
    SCIIO_FAILS("Export[\"$Dbad.grib2\", gf, \"Metadata\" -> <|\"noSuchKeyAtAll\" -> 1|>]");
#else
    SCIIO_FAILS("Import[\"$Dx.grib2\"]");
    SCIIO_FAILS("Export[\"$Dx.grib2\", {{1., 2.}, {3., 4.}}]");
#endif
}

/* ============================================================ common surface */

static void test_common(void)
{
    /* unchanged formats still go their own way */
    SCIIO_TRUE("(Export[\"$Dplain.txt\", \"hello\"]; Import[\"$Dplain.txt\"] === \"hello\")");
    SCIIO_TRUE("Module[{a = Range[10]}, Export[\"$Dplain.csv\", Partition[a, 5]]; FileExistsQ[\"$Dplain.csv\"]]");
    /* a packed list still reaches the text writers correctly (materialised there) */
    SCIIO_TRUE("(Export[\"$Dplain2.txt\", Range[5]]; Import[\"$Dplain2.txt\", \"Lines\"] === {\"1\", \"2\", \"3\", \"4\", \"5\"})");
    /* a bad option value */
    SCIIO_FAILS("Import[\"$Dplain.h5\", \"Datasets\", \"ArrayType\" -> \"Bogus\"]");
    /* the general-purpose formats stay reachable for these extensions */
    SCIIO_TRUE("(Export[\"$Dtext.h5\", \"not hdf5\", \"Text\"]; Import[\"$Dtext.h5\", \"Text\"] === \"not hdf5\")");
    SCIIO_TRUE("(Export[\"$Dtext.mtx\", \"%%MatrixMarket\", \"String\"]; Import[\"$Dtext.mtx\", \"String\"] === \"%%MatrixMarket\")");
}

#include "test_sciio_parquet.inc"
#include "test_sciio_mtx.inc"
#include "test_sciio_table.inc"

int main(void)
{
    char tmpl[512];
    const char* tmp = getenv("TMPDIR");
    symtab_init();
    core_init();
    test_mute_messages();      /* expected diagnostics; FAIL lines still print */
    snprintf(tmpl, sizeof tmpl, "%s/sciio_tests_XXXXXX", tmp && *tmp ? tmp : "/tmp");
    if (!mkdtemp(tmpl)) { perror("mkdtemp"); return 1; }
    snprintf(SCIIO_DIR, sizeof SCIIO_DIR, "%s/", tmpl);

    test_common();
    test_hdf5();
    test_netcdf();
    test_grib();
    sciio_parquet_tests();
    sciio_mtx_tests();
    sciio_table_tests();

    {
        char cmd[1024];
        snprintf(cmd, sizeof cmd, "rm -rf '%s'", tmpl);
        if (system(cmd) != 0) fprintf(stderr, "could not remove %s\n", tmpl);
    }
    printf("sciio_tests: %d checks, %d failures\n", sciio_checks, sciio_failures);
    return sciio_failures ? 1 : 0;
}
