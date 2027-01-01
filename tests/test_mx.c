/* test_mx.c -- the MX binary expression format (src/sciio/mx_*.c,
 * docs/design/mx_format.md): round trips of every node type, sharing,
 * packing and aliases, files, options, DumpSave and Get, golden files.
 *
 * Golden files (tests/data/mx/) fix the bytes of format version 1. They are
 * never regenerated: a change that needs new ones has changed the format.
 */
#if !defined(_WIN32) && !defined(_POSIX_C_SOURCE)
#define _POSIX_C_SOURCE 200809L    /* mkdtemp */
#endif
#if defined(__APPLE__) && !defined(_DARWIN_C_SOURCE)
#define _DARWIN_C_SOURCE 1
#endif

#include "test_mx_util.h"
#include "linkedlist.h"
#include "ndarray.h"
#include "sym_names.h"
#include "test_utils.h"

#include <sys/stat.h>

#ifndef MX_DATA_DIR
#define MX_DATA_DIR "../data/mx"
#endif

static char scratch[512];          /* scratch directory, no trailing slash */

static bool is_true(const char* src)
{
    Expr* r = run(src);
    bool ok = r && r->type == EXPR_SYMBOL && strcmp(r->data.symbol.name, "True") == 0;
    if (!ok && r) {
        char* s = expr_to_string(r);
        printf("  got %.300s\n", s ? s : "?");
        free(s);
    }
    expr_free(r);
    return ok;
}
#define TRUE_(src) check(is_true(src), src, __LINE__)

/* The size of a file in the scratch directory, or -1. */
static long long file_size(const char* name)
{
    char path[1024];
    struct stat st;
    snprintf(path, sizeof path, "%s/%s", scratch, name);
    return stat(path, &st) == 0 ? (long long)st.st_size : -1;
}

/* ---- round trips --------------------------------------------------------- */

/* Decoding gives an equal expression, and encoding that gives the same bytes. */
static void round_trip(const char* src, int line)
{
    static const int codecs[] = { MX_CODEC_NONE, MX_CODEC_ZLIB, MX_CODEC_ZSTD };
    Expr* e = run(src);
    size_t i;
    for (i = 0; e && i < 3; i++) {
        MxBuf a = encode(e, codecs[i]), b;
        MxError err;
        Expr* d;
        if (!a.n && i) continue;                  /* codec not in this build */
        d = decode(a.p, a.n, &err);
        check(d != NULL && expr_eq(e, d), src, line);
        if (d) {
            MxError err2;
            Expr* d2;
            b = encode(d, codecs[i]);
            d2 = decode(b.p, b.n, &err2);
            check(d2 && expr_eq(d, d2), src, line);
            if (d2) {
                MxBuf c = encode(d2, codecs[i]);
                check(c.n == b.n && memcmp(c.p, b.p, c.n) == 0, src, line);
                mx_buf_free(&c);
            }
            expr_free(d2);
            mx_buf_free(&b);
        }
        expr_free(d);
        mx_buf_free(&a);
    }
    check(e != NULL, src, line);
    expr_free(e);
}
#define RT(src) round_trip(src, __LINE__)
/* The same through the builtins, compared by the language. */
#define RTE(src) TRUE_("With[{v = " src "}, BinaryDeserialize[BinarySerialize[v]] === v]")

static void test_atoms(void)
{
    CHECK(mx_hash64("", 0) == UINT64_C(0xEF46DB3751D8E999));
    CHECK(mx_hash64("abc", 3) == UINT64_C(0x44BC2CF5AD770999));
    RT("0"); RT("-1"); RT("63"); RT("64"); RT("-64"); RT("-65");
    RT("9223372036854775807"); RT("-9223372036854775808"); RT("-9223372036854775807");
    RT("9223372036854775808"); RT("-9223372036854775809"); RT("3^5000"); RT("-7^40000");
    RT("2^64"); RT("-2^64"); RT("2^64 - 1"); RT("2^128");
    RT("1.5"); RT("0.1"); RT("1.7976931348623157*^308"); RT("5.*^-320"); RT("3/7"); RT("2 + 3 I");
    RT("x"); RT("Sin"); RT("ctx`sub`name"); RT("Global`zz"); RT("$foo");
    RT("\"\""); RT("\"hello\\nworld\""); RT("\"\\[Alpha] \\[Integral]\""); RT("StringJoin[Table[\"abcd\", 3000]]");
    {
        Expr* z = expr_new_real(-0.0);
        MxBuf b = encode(z, MX_CODEC_NONE);
        MxError err;
        Expr* d = decode(b.p, b.n, &err);
        uint64_t u = 0;
        CHECK(d && d->type == EXPR_REAL);
        if (d) memcpy(&u, &d->data.real, 8);
        CHECK(u == UINT64_C(0x8000000000000000));
        expr_free(d); expr_free(z); mx_buf_free(&b);
    }
#ifdef USE_MPFR
    RT("N[Pi, 50]"); RT("-N[E, 1000]"); RT("N[1/3, 20]*10^5000"); RT("N[1/3, 20]*10^-5000");
    RT("N[2, 30]"); RT("N[1/4, 64]"); RT("N[Pi + I E, 40]"); RT("SetPrecision[0, 40]"); RT("N[Pi, 50000]");
    TRUE_("Precision[BinaryDeserialize[BinarySerialize[N[Pi, 77]]]] == Precision[N[Pi, 77]]");
#endif
}

static void test_structure(void)
{
    RT("f[]"); RT("f[x][y, z][1]"); RT("{}"); RT("{{}, {{}}}"); RT("a + b*c^2 - Sin[x]/3");
    RT("Hold[1 + 1, f[x_Integer, y___] := x /; x > 0]"); RT("<|\"a\" -> 1, b -> {2, 3}, 4 -> <||>|>");
    RT("Function[{x}, x^2]"); RT("#1 + #2 &"); RT("1 -> 2"); RT("Infinity"); RT("Range[300] /. 5 -> x");
    RTE("<|1 -> 2, \"k\" -> v|>"); TRUE_("BinaryDeserialize[BinarySerialize[<|1 -> 2, 3 -> 4|>]][3] === 4");
    TRUE_("BinaryDeserialize[BinarySerialize[Unevaluated[1 + 1]], Hold] === Hold[1 + 1]");
    TRUE_("BinaryDeserialize[BinarySerialize[Hold[1 + 1]]] === Hold[1 + 1]");
    TRUE_("Head[BinarySerialize[x]] === ByteArray");
    TRUE_("Attributes[DumpSave] === {HoldRest, Protected}");
}

static void test_sharing(void)
{
    /* f[e, e] nested 60 deep: 2^60 leaves as a tree, 61 nodes as written. */
    Expr* e = expr_new_symbol("x");
    MxBuf b;
    MxError err;
    Expr *d, *p;
    int i;
    for (i = 0; i < 60; i++) {
        Expr* a[2];
        a[0] = e;
        a[1] = expr_ref(e);
        e = expr_new_function(expr_new_symbol("f"), a, 2);
    }
    b = encode(e, MX_CODEC_NONE);
    CHECK(b.n > 0 && b.n < 1024);
    d = decode(b.p, b.n, &err);
    CHECK(d != NULL);
    for (p = d, i = 0; p && p->type == EXPR_FUNCTION; i++) {
        if (p->data.function.args[0]->type == EXPR_FUNCTION &&
            p->data.function.args[0] != p->data.function.args[1]) break;
        p = p->data.function.args[0];
    }
    CHECK(i == 60);
    expr_free(d); expr_free(e); mx_buf_free(&b);

    /* A million deep: neither direction may use the C stack. */
    e = expr_new_symbol("x");
    for (i = 0; i < 1000000; i++) e = expr_new_function(expr_new_symbol("g"), &e, 1);
    b = encode(e, MX_CODEC_NONE);
    CHECK(b.n > 0);
    d = decode(b.p, b.n, &err);
    CHECK(d != NULL);
    for (p = d, i = 0; p && p->type == EXPR_FUNCTION; i++) p = p->data.function.args[0];
    CHECK(i == 1000000);
    /* unwind by hand: freeing a tree this deep is not what is tested here */
    for (p = d; p && p->type == EXPR_FUNCTION;) {
        Expr* c = expr_ref(p->data.function.args[0]);
        expr_free(p);
        p = c;
    }
    expr_free(p);
    for (p = e; p->type == EXPR_FUNCTION;) {
        Expr* c = expr_ref(p->data.function.args[0]);
        expr_free(p);
        p = c;
    }
    expr_free(p);
    mx_buf_free(&b);
}

static void test_arrays(void)
{
    RT("Range[10]"); RT("Range[1000]"); RT("N[Range[100]]"); RT("N[Range[2000]]"); RT("N[Range[600000]]");
    RT("ToPackedArray[Table[1. i + j, {i, 30}, {j, 40}]]"); RT("ToPackedArray[Table[i + I j + 0., {i, 30}, {j, 40}]]");
    RT("NDArray[{1, 2, 3}]"); RT("NDArray[{{1., 2.}, {3., 4.}}, DataType -> \"float32\"]");
    RT("NDArray[{1, 0, 1}, DataType -> \"bool\"]"); RT("NDArray[{1. + I, 2.}, DataType -> \"complex32\"]");
    RT("{N[Range[700]], x, {Range[700]}}"); RT("h[Range[700] -> N[Range[700]]]");
    TRUE_("PackedArrayQ[BinaryDeserialize[BinarySerialize[N[Range[1000]]]]]");
    TRUE_("PackedArrayQ[BinaryDeserialize[BinarySerialize[{x, N[Range[1000]]}]][[2]]]");
    TRUE_("NDArrayQ[BinaryDeserialize[BinarySerialize[NDArray[{1., 2.}]]]]");
    RT("SparseArray[{1 -> 2, 50 -> 7}, 100]"); RT("SparseArray[{{1, 2} -> 1.5, {3, 1} -> 2.5}, {4, 5}]");
    RT("SparseArray[{{1, 2} -> a, {3, 1} -> b + c}, {4, 5}, z]"); RT("SparseArray[{{1, 2, 2} -> 1. + I}, {2, 2, 3}]");
    RT("SparseArray[Table[{i, Mod[7 i, 900] + 1} -> 1. i, {i, 900}], {900, 901}]"); RT("SparseArray[{}, {3, 3}]");
    TRUE_("Normal[BinaryDeserialize[BinarySerialize[SparseArray[{{1, 2} -> a}, {2, 2}, q]]]] === {{q, a}, {q, q}}");
}

static void test_objects(void)
{
    TRUE_("Normal[BinaryDeserialize[BinarySerialize[LinkedList[{1, 2, 3}]]]] === {1, 2, 3}");
    TRUE_("Normal[BinaryDeserialize[BinarySerialize[LinkedList[{1.5, 2.}]]]] === {1.5, 2.}");
    TRUE_("Normal[BinaryDeserialize[BinarySerialize[LinkedList[{1. + I, 2. I}]]]] === {1. + I, 2. I}");
    TRUE_("Normal[BinaryDeserialize[BinarySerialize[LinkedList[{a, \"s\", {1}}]]]] === {a, \"s\", {1}}");
    TRUE_("Normal[BinaryDeserialize[BinarySerialize[LinkedList[{}]]]] === {}");
    TRUE_("Module[{l = LinkedList[Range[5000]]}, Normal[BinaryDeserialize[BinarySerialize[l]]] === Range[5000]]");
    /* two names for one list stay one list; the original is not touched */
    TRUE_("Module[{l = LinkedList[{1, 2}], p}, p = BinaryDeserialize[BinarySerialize[{l, l}]];"
          " Push[p[[1]], 9]; {Normal[p[[2]]], Normal[l]} === {{1, 2, 9}, {1, 2}}]");
    TRUE_("With[{v = PVector[Range[100]]}, Normal[BinaryDeserialize[BinarySerialize[v]]] === Range[100]]");
    TRUE_("With[{v = PVector[N[Range[5000]]]}, Normal[BinaryDeserialize[BinarySerialize[v]]] === N[Range[5000]]]");
    TRUE_("With[{v = PVector[{a, 1, \"z\"}]}, Normal[BinaryDeserialize[BinarySerialize[v]]] === {a, 1, \"z\"}]");
    TRUE_("With[{f = BinaryDeserialize[BinarySerialize[Compile[{x}, Sin[x] + x]]]}, Head[f] === CompiledFunction && f[1.] == Sin[1.] + 1.]");
    TRUE_("BinaryDeserialize[BinarySerialize[Compile[{{n, _Integer}}, n^2 + 1]]][7] === 50");
    TRUE_("BinaryDeserialize[BinarySerialize[Compile[{{v, _Real, 1}}, Total[v]]]][{1., 2., 3.}] == 6.");
    TRUE_("BinaryDeserialize[BinarySerialize[Compile[{{z, _Complex}}, z^2]]][1. + 2. I] == (1. + 2. I)^2");
    TRUE_("With[{c = Compile[{{x, _Real}}, x^2, RuntimeAttributes -> {Listable}]}, BinaryDeserialize[BinarySerialize[c]][{1., 2.}] == c[{1., 2.}]]");
}

/* ---- files --------------------------------------------------------------- */

static void test_files(void)
{
    TRUE_("Export[dir <> \"a.mx\", {1, x, \"s\"}] === dir <> \"a.mx\"");
    TRUE_("Import[dir <> \"a.mx\"] === {1, x, \"s\"}");
    TRUE_("Get[dir <> \"a.mx\"] === {1, x, \"s\"}");
    TRUE_("Export[dir <> \"b.dat\", x^2, \"MX\"]; Import[dir <> \"b.dat\", \"MX\"] === x^2");
    TRUE_("Export[dir <> \"h.mx\", Hold[1 + 1]]; Import[dir <> \"h.mx\", {\"MX\", \"HeldExpression\"}] === HoldComplete[Hold[1 + 1]]");
    TRUE_("Import[dir <> \"h.mx\", \"Elements\"] === {\"Expression\", \"HeldExpression\"}");
    TRUE_("Export[dir <> \"r.mx\", N[Range[10^6]]]; With[{v = Import[dir <> \"r.mx\"]}, PackedArrayQ[v] && v === N[Range[10^6]]]");
    CHECK(file_size("r.mx") > 8000000 && file_size("r.mx") < 8000400);
    TRUE_("Export[dir <> \"z.mx\", Range[10^5], CompressionMethod -> \"ZLIB\"] === $Failed || (Import[dir <> \"z.mx\"] === Range[10^5])");
    TRUE_("Export[dir <> \"zs.mx\", Range[10^5], CompressionMethod -> \"ZSTD\", CompressionLevel -> 3] === $Failed || (Import[dir <> \"zs.mx\"] === Range[10^5])");
    CHECK(file_size("z.mx") < 400000 && file_size("zs.mx") < 400000);
    /* failures */
    TRUE_("Export[dir <> \"a.mx\", 5, CompressionMethod -> \"Bogus\"] === $Failed");
    TRUE_("Import[dir <> \"a.mx\"] === {1, x, \"s\"}");
    TRUE_("Import[dir <> \"none.mx\"] === $Failed");
    TRUE_("Export[dir <> \"no/such/dir.mx\", 1] === $Failed");
    TRUE_("Export[dir <> \"t.txt\", \"not binary\"]; RenameFile[dir <> \"t.txt\", dir <> \"t.mx\"]; Import[dir <> \"t.mx\"] === $Failed");
    TRUE_("Import[dir <> \"a.mx\", {\"MX\", \"Nope\"}] === $Failed");
    TRUE_("Check[Import[dir <> \"t.mx\"], caught] === caught");
    TRUE_("BinaryDeserialize[ByteArray[{1, 2, 3}]] === $Failed");
    TRUE_("FileNames[\"*sciio*\", dir] === {}");           /* no temporary file left */
}

/* ---- definitions --------------------------------------------------------- */

static void test_definitions(void)
{
    /* rules of every kind, conditions, memo values, attributes, options, messages */
    run("f[x_] := x^2; f[1] = 3; f[x_, y_] := x /; y > 0; f[x_, y_] := Module[{t = x}, t /; y < -5]; "
        "sv[a_][b_] := a - b; up /: g0[up, x_] := x; own := 1 + 1; imm = 7; "
        "SetAttributes[f, {Listable}]; Options[f] = {opt -> 1}; f::msg = \"text\"; f::usage = \"usage of f\"; "
        "Format[fm[x_]] := x; N[nv] = 2.5; Default[f] = 9; bigv = N[Range[1000]];");
    expr_free(run("before = {DownValues[f], SubValues[sv], UpValues[up], OwnValues[own], imm, Attributes[f], Options[f], f::msg, f::usage, FormatValues[fm], N[nv], Default[f], ToString[Definition[f]], bigv};"));
    TRUE_("DumpSave[dir <> \"d.mx\", {f, sv, up, own, imm, fm, nv, bigv}] === {f, sv, up, own, imm, fm, nv, bigv}");
    expr_free(run("ClearAll[f, sv, up, own, imm, fm, nv, bigv]"));
    TRUE_("DownValues[f] === {} && Head[imm] === Symbol");
    TRUE_("Get[dir <> \"d.mx\"] === Null");
    TRUE_("{DownValues[f], SubValues[sv], UpValues[up], OwnValues[own], imm, Attributes[f], Options[f], f::msg, f::usage, FormatValues[fm], N[nv], Default[f], ToString[Definition[f]], bigv} === before");
    TRUE_("{f[5], f[1], f[2, 1], f[2, -6], Head[f[2, -1]], f[{1, 2}], sv[5][2], g0[up, 4], own} === {25, 3, 2, 2, f, {3, 4}, 3, 4, 2}");
    TRUE_("PackedArrayQ[bigv]");
    /* of two patterns that cover each other the newer leads: kept, not swapped */
    TRUE_("ClearAll[cv]; cv[x_] := 1; cv[x_^n_.] := 2; cv[a_, b_] := 3; cv[7] = 4; DumpSave[dir <> \"cv.mx\", cv]; "
          "With[{dv = DownValues[cv]}, ClearAll[cv]; Get[dir <> \"cv.mx\"]; DownValues[cv] === dv && cv[7] === 4]");
    TRUE_("cv[7] = 5; cv[new_, b_, c_] := 6; cv[x_^n_.] := 8; {cv[7], cv[1, 2, 3], cv[1, 2]} === {5, 6, 3}");
    /* merging: a rule replaces its own left-hand side and leaves others */
    TRUE_("ClearAll[mg]; mg[x_] := x^2; mg[1] = 3; DumpSave[dir <> \"m.mx\", mg]; ClearAll[mg]; mg[2] = 77; mg[1] = 0; Get[dir <> \"m.mx\"]; {mg[1], mg[2], mg[3]} === {3, 77, 9}");
    TRUE_("SetAttributes[mg, Orderless]; Get[dir <> \"m.mx\"]; Attributes[mg] === {Orderless}");
    /* protected symbols load, with their protection; locked ones do not */
    TRUE_("pq = 1; Protect[pq]; DumpSave[dir <> \"p.mx\", pq]; Unprotect[pq]; pq = 2; Protect[pq]; Get[dir <> \"p.mx\"]; {pq, Attributes[pq]} === {1, {Protected}}");
    TRUE_("lk = 1; DumpSave[dir <> \"l.mx\", lk]; lk = 2; SetAttributes[lk, Locked]; Get[dir <> \"l.mx\"]; lk === 2");
    /* a context comes back visible */
    TRUE_("BeginPackage[\"MxPk`\"]; pf::usage = \"pf\"; Begin[\"`Private`\"]; hid[x_] := x + 1; pf[x_] := hid[x]; End[]; EndPackage[]; pf[1] === 2");
    TRUE_("DumpSave[dir <> \"pk.mx\", {\"MxPk`\", \"MxPk`Private`\"}] === {\"MxPk`\", \"MxPk`Private`\"}");
    TRUE_("Remove[\"MxPk`*\"]; Remove[\"MxPk`Private`*\"]; $ContextPath = DeleteCases[$ContextPath, \"MxPk`\"]; Get[dir <> \"pk.mx\"]; MemberQ[$Packages, \"MxPk`\"] && MemberQ[$ContextPath, \"MxPk`\"]");
    TRUE_("ToExpression[\"pf[1]\"] === 2");
    /* a definitions file is not an expression */
    TRUE_("Import[dir <> \"m.mx\"] === $Failed");
    TRUE_("DumpSave[dir <> \"all.mx\"]");
    TRUE_("ClearAll[f]; Get[dir <> \"all.mx\"]; f[1] === 3");
    /* a user rule on a kernel symbol is saved, the kernel's own are not */
    TRUE_("Unprotect[Sin]; Sin[mxq] = 5; Protect[Sin]; DumpSave[dir <> \"k.mx\", Sin]; Unprotect[Sin]; Sin[mxq] =.; Protect[Sin]; Get[dir <> \"k.mx\"]; Sin[mxq] === 5 && Sin[0] === 0");
    /* a Module local that was loaded is not minted again */
    TRUE_("Module[{x = 0}, DumpSave[dir <> \"n.mx\", mg]; True]");
    TRUE_("$ModuleNumber = 5; Export[dir <> \"loc.mx\", ToExpression[\"loc$900000\"]]; $ModuleNumber = 899999; Import[dir <> \"loc.mx\"]; FreeQ[Table[Module[{loc}, loc], {5}], ToExpression[\"loc$900000\"]]");
    /* wrong calls */
    TRUE_("Head[DumpSave[7, f]] === DumpSave");
    TRUE_("Head[DumpSave[dir <> \"w.mx\", 7]] === DumpSave && ! FileExistsQ[dir <> \"w.mx\"]");
    TRUE_("DumpSave[dir <> \"no/such/x.mx\", f] === $Failed");
}

/* ---- golden files -------------------------------------------------------- */

static const struct { const char* name; const char* src; bool mpfr; } golden[] = {
    { "atoms", "{0, -1, 9223372036854775807, 2^64, -3^200, 1.5, -2.5*^-300, \"text\", x, ctx`y, Sin, 3/7, 1 + 2 I}", false },
    { "precise", "{N[Pi, 50], -N[1/3, 20]*10^500}", true },
    { "tree", "Hold[f[x_, y___] := x + y /; x > 0, <|\"a\" -> 1|>, g[][1]]", false },
    { "arrays", "{NDArray[{{1., 2.}, {3., 4.}}], NDArray[{1, 2, 3}], NDArray[{1, 0}, DataType -> \"bool\"], N[Range[600]], SparseArray[{{1, 2} -> 1.5, {3, 1} -> 2.5}, {4, 5}], SparseArray[{2 -> q}, 3]}", false },
};

static void test_golden(void)
{
    size_t i;
    for (i = 0; i < sizeof golden / sizeof golden[0]; i++) {
        char path[1024];
        uint8_t buf[16384];
        size_t n;
        FILE* f;
        Expr *want, *got;
        MxError err;
        MxBuf again;
#ifndef USE_MPFR
        if (golden[i].mpfr) continue;
#endif
        snprintf(path, sizeof path, "%s/v1_%s.mx", MX_DATA_DIR, golden[i].name);
        want = run(golden[i].src);
        if (getenv("MX_WRITE_GOLDEN") && (f = fopen(path, "rb")) == NULL) {   /* new ones only */
            MxBuf b = encode(want, MX_CODEC_NONE);
            f = fopen(path, "wb");
            if (f) { fwrite(b.p, 1, b.n, f); fclose(f); }
            mx_buf_free(&b);
        }
        f = fopen(path, "rb");
        check(f != NULL, path, __LINE__);
        if (!f) { expr_free(want); continue; }
        n = fread(buf, 1, sizeof buf, f);
        fclose(f);
        got = decode(buf, n, &err);
        check(got && expr_eq(got, want), path, __LINE__);
        again = got ? encode(got, MX_CODEC_NONE) : (MxBuf){ NULL, 0, 0, false };
        check(again.n == n && memcmp(again.p, buf, n) == 0, path, __LINE__);
        mx_buf_free(&again);
        expr_free(got);
        expr_free(want);
    }
}

int main(void)
{
    char cmd[1024];
    const char* tmp = getenv("TMPDIR");
    symtab_init();
    core_init();
    test_mute_messages();
    snprintf(scratch, sizeof scratch, "%s/mx_tests_XXXXXX", tmp && *tmp ? tmp : "/tmp");
    if (!mkdtemp(scratch)) { perror("mkdtemp"); return 1; }
    snprintf(cmd, sizeof cmd, "dir = \"%s/\"", scratch);
    expr_free(run(cmd));

    test_atoms();
    test_structure();
    test_sharing();
    test_arrays();
    test_objects();
    test_golden();
    test_files();
    test_definitions();

    snprintf(cmd, sizeof cmd, "rm -rf '%s'", scratch);
    if (system(cmd) != 0) fprintf(stderr, "could not remove %s\n", scratch);
    printf("mx_tests: %d checks, %d failures\n", checks, failures);
    return failures ? 1 : 0;
}
