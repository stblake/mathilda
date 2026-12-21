/* Compile[] coverage audit over every NumericFunction head.
 *
 * WHY THIS IS A TEST AND NOT A REPORT.  When `compile_expr` cannot handle a
 * head it returns NULL, the caller quietly interprets, and the result is still
 * correct — just an order of magnitude slower.  A coverage gap is therefore
 * invisible: it looks exactly like a working fast path.  The compilable subset
 * is a cliff, not a slope, and one head just outside it costs the WHOLE body.
 *
 * So coverage is asserted here rather than described somewhere.  Every symbol
 * carrying ATTR_NUMERICFUNCTION is probed by actually compiling `Head[x]` (and
 * `Head[x, y]`), which is the only question that matters: not "is there a kernel
 * registered" but "does a body containing this head compile".
 *
 * KNOWN_GAPS lists the heads that legitimately do not compile yet, with the
 * reason.  The test fails if a head OUTSIDE that list stops compiling (a
 * regression) or if a head INSIDE it starts compiling (the list is stale and
 * should shrink).  Both directions matter: a silently stale exception list is
 * how a coverage audit stops meaning anything.
 *
 * Run: ./compile_coverage_tests */
#include "expr.h"
#include "eval.h"
#include "core.h"
#include "parse.h"
#include "sym_intern.h"
#include "symtab.h"
#include "attr.h"
#include "ndarray.h"
#include "compile/compile.h"
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

static int failures = 0;

/* Heads that carry NumericFunction but do not compile.
 *
 * Entries in (a) and (b) SHOULD stay uncompiled; (d) is pending work:
 *
 *  (a) THE INTERPRETER ITSELF DECLINES on real arguments (none at present;
 *      BesselJZero, BarnesG, Hyperfactorial, Factorial2 and FactorialPower
 *      were here and all evaluate on machine reals now).  A machine kernel
 *      would make the compiled path ANSWER where the interpreter does not —
 *      the one divergence the engine forbids, and a far worse bug than a bail.
 *      (Check this before writing numerics for anything on this list:
 *      `Binomial[5.5, 2.]` DOES evaluate to 12.375, which is why Binomial is
 *      covered and these are not.)
 *
 *  (b) NOT A SCALAR MACHINE FUNCTION.  (KroneckerDelta was here; its scalar
 *      form now lowers to the pairwise Equal test.)  Exact integer semantics a double cannot
 *      represent faithfully (GCD, LCM, DigitSum), or a result that is not one
 *      number (ReIm, QuotientRemainder return lists).
 *
 * So an entry appearing here is a statement about the FUNCTION, not about
 * unfinished work.  If a genuinely-pending kernel is ever added back to this
 * list, say so explicitly — otherwise the distinction rots. */
typedef struct { const char* name; const char* why; } Gap;
static const Gap KNOWN_GAPS[] = {
    /* (a) the interpreter leaves these unevaluated on machine reals: none at
     * present. BesselJZero gained its kernel (and compiles) in v0.477; the four
     * below evaluate on machine reals and moved to (d). The index-only zero
     * heads take an EXACT integer index and are valued only by N (NHoldFirst):
     * ZetaZero[1.] / AiryAiZero[2.] stay unevaluated, so a compiled answer
     * would be the forbidden divergence. */
    { "ZetaZero",             "exact index only; a Real index stays unevaluated" },
    { "AiryAiZero",           "exact index only; a Real index stays unevaluated" },
    { "AiryAiPrimeZero",      "exact index only; a Real index stays unevaluated" },
    { "AiryBiZero",           "exact index only; a Real index stays unevaluated" },
    { "AiryBiPrimeZero",      "exact index only; a Real index stays unevaluated" },
    /* (b) deliberately not machine-scalar functions. */
    { "GCD",                  "exact integer semantics; not a double kernel" },
    { "LCM",                  "exact integer semantics; not a double kernel" },
    { "DigitSum",             "exact integer semantics; not a double kernel" },
    { "ReIm",                 "returns a list, not one machine number" },
    { "QuotientRemainder",    "returns a list, not one machine number" },
    { "Subfactorial",         "exact integer semantics (a Real stays unevaluated); int64 kernel" },
    { "SphericalHarmonicY",   "evaluates to an explicit trigonometric expression, not a kernel" },
    /* (c) no machine kernel ON PURPOSE, because the correct machine answer is
     * not a real number over the range callers actually use. */
    /* (d) special functions with a numeric path but no Compile[] lowering
     * yet -- a genuine gap to close later, not a deliberate exclusion. These
     * were filed under (a) until v0.477, when it was found that every one of
     * them evaluates on machine reals (FactorialPower[5.5, 2.] = 24.75,
     * BarnesG[3.5] = 1.25965, ...). */
    { "BarnesG",              "evaluates on reals; no machine kernel yet" },
    { "Hyperfactorial",       "evaluates on reals; no machine kernel yet" },
    { "Factorial2",           "evaluates on reals; no machine kernel yet" },
    { "CatalanNumber",        "evaluates on reals (Gamma continuation); its kernel is int64-only, "
                              "and a real arm would turn the compiled Integer result Real" },
};
static const size_t NGAPS = sizeof KNOWN_GAPS / sizeof KNOWN_GAPS[0];

static const char* gap_reason(const char* nm) {
    for (size_t i = 0; i < NGAPS; i++)
        if (strcmp(KNOWN_GAPS[i].name, nm) == 0) return KNOWN_GAPS[i].why;
    return NULL;
}

/* A few heads cannot be probed by the generic `Head[x, y, ...]` form because
 * their real signature is not a flat list of scalars — Clip and Rescale take a
 * LIST of bounds.  Probing them with the wrong shape would report a coverage gap
 * that is really a defect in the probe. */
typedef struct { const char* name; const char* probe; } Probe;
static const Probe PROBES[] = {
    { "Clip",              "Clip[x, {1., 3.}]" },
    { "Rescale",           "Rescale[x, {0., 4.}]" },
    { "HypergeometricPFQ", "HypergeometricPFQ[{1.5}, {2.5}, x]" },
    { "HypergeometricPFQRegularized", "HypergeometricPFQRegularized[{1.5}, {2.5}, x]" },
    { "MeijerG", "MeijerG[{{1/3}, {1/4}}, {{1/5, 1/6}, {1/7}}, x]" },
    /* 6- and 7-ary: beyond PROBE_MAXARITY, so the generic probe never forms
     * a call with the right arity and reports a gap that is not there. */
    { "AppellF1", "AppellF1[0.5, 0.2, 0.3, 1.5, x, 0.1]" },
    { "AppellF2", "AppellF2[0.5, 0.2, 0.3, 1.5, 1.7, x, 0.1]" },
    { "AppellF3", "AppellF3[0.5, 0.2, 0.3, 0.4, 1.5, x, 0.1]" },
    { "AppellF4", "AppellF4[0.5, 0.2, 1.3, 1.5, x, 0.01]" },
};
static const char* probe_for(const char* nm) {
    for (size_t i = 0; i < sizeof PROBES / sizeof PROBES[0]; i++)
        if (strcmp(PROBES[i].name, nm) == 0) return PROBES[i].probe;
    return NULL;
}

/* Collected NumericFunction heads. */
#define MAXH 512
static const char* heads[MAXH];
static int nheads = 0;

static void collect(const char* name, SymbolDef* def, void* user) {
    (void)user;
    if (nheads >= MAXH) return;
    if (!(get_attributes_def(def) & ATTR_NUMERICFUNCTION)) return;
    heads[nheads++] = name;
}

static int cmp_name(const void* a, const void* b) {
    return strcmp(*(const char* const*)a, *(const char* const*)b);
}

/* Does a body containing this head compile, at any arity from 1 to 4?
 * Four, not three: Hypergeometric2F1[a, b, c, z] is 4-ary, and probing only to
 * three reported it as a coverage gap when the kernel was there all along. */
#define PROBE_MAXARITY 4
static bool head_compiles_as(const char* h, CompileType ty) {
    static const char* an[PROBE_MAXARITY] = { "x", "y", "z", "w" };
    const char* inm[PROBE_MAXARITY];
    CompileType RRR[PROBE_MAXARITY];
    for (int i = 0; i < PROBE_MAXARITY; i++) { inm[i] = intern_symbol(an[i]); RRR[i] = ty; }

    const char* override = probe_for(h);
    if (override) {
        Expr* b = parse_expression(override);
        if (!b) return false;
        CompiledProgram* prog = compile_expr(b, inm, RRR, 1);
        expr_free(b);
        if (prog) { compiled_free(prog); return true; }
        return false;
    }

    for (int arity = 1; arity <= PROBE_MAXARITY; arity++) {
        char buf[256];
        int p = snprintf(buf, sizeof buf, "%s[x", h);
        for (int i = 1; i < arity; i++) p += snprintf(buf + p, sizeof buf - (size_t)p, ", %s", an[i]);
        snprintf(buf + p, sizeof buf - (size_t)p, "]");

        /* The RAW parse tree: evaluating first would let the interpreter rewrite
         * the very head under test (Sqrt[x] -> x^(1/2), Abs of a symbol, ...) and
         * the audit would be measuring something else. */
        Expr* b = parse_expression(buf);
        if (!b) continue;
        CompiledProgram* prog = compile_expr(b, inm, RRR, (size_t)arity);
        expr_free(b);
        if (prog) { compiled_free(prog); return true; }
    }
    return false;
}
static bool head_compiles(const char* h) { return head_compiles_as(h, CT_REAL); }

/* How a head reaches machine precision, for the report. "compiles" and "has a
 * kernel" are different questions: UnitStep/Clip/Rescale/HypergeometricPFQ
 * compile through BESPOKE LOWERINGS because their result type or their argument
 * shape is the difficulty rather than the numerics, and the arithmetic and
 * elementary heads are inline opcodes with no registry entry at all. */
static const char* kernel_kind(const char* nm) {
    SymbolDef* d = symtab_get_def(nm);
    if (!d) return "-";
    bool u = d->ndarray_unary_kernel  != NULL;
    bool b = d->ndarray_binary_kernel != NULL;
    bool n = d->ndarray_nary_kernel   != NULL;
    /* A degrade SENTINEL is a registered descriptor with no function pointers:
     * it exists to say "this head is known and deliberately has no fast path",
     * which is not the same as an absent entry. */
    if (u) {
        const NDUnaryKernel* k = (const NDUnaryKernel*)d->ndarray_unary_kernel;
        if (!k->real && !k->cplx) return "sentinel";
    }
    if (u && b) return "unary+binary";
    if (u && n) return "unary+nary";
    if (n) return "nary";
    if (b) return "binary";
    if (u) return "unary";
    return "-";
}

static void report(void) {
    printf("\n%-24s %-6s %-4s %-8s %-14s %s\n",
           "HEAD", "REAL", "INT", "COMPLEX", "KERNEL", "NOTE");
    printf("------------------------ ------ ---- -------- -------------- ------------------------\n");
    for (int i = 0; i < nheads; i++) {
        const char* h = heads[i];
        const char* why = gap_reason(h);
        printf("%-24s %-6s %-4s %-8s %-14s %s\n", h,
               head_compiles_as(h, CT_REAL) ? "yes" : "NO",
               head_compiles_as(h, CT_INT) ? "yes" : "NO",
               head_compiles_as(h, CT_COMPLEX) ? "yes" : "NO",
               kernel_kind(h), why ? why : "");
    }
}

/* Integer-CLOSED heads: with integer arguments the interpreter returns an
 * Integer, so the compiled program must DECLARE an integer result.
 *
 * This is the one property the numeric parity tests structurally cannot see: a
 * value compares equal whether it came back as `35` or `35.`, but the two are
 * not interchangeable to IntegerQ, to exact arithmetic, or to the printer — and
 * every head here also has a registered REAL kernel sitting right behind it,
 * which is exactly what these silently reached before.  Asserting the declared
 * TYPE rather than a value is what makes the check able to fail. */
typedef struct { const char* body; const char* name; int nargs; } IntClosedProbe;
static const IntClosedProbe INT_CLOSED_PROBES[] = {
    { "x^y",             "Power",          2 },
    { "Factorial[x]",    "Factorial",      1 },
    { "Gamma[x]",        "Gamma",          1 },
    { "Binomial[x, y]",  "Binomial",       2 },
    { "Pochhammer[x, y]","Pochhammer",     2 },
    { "Fibonacci[x]",    "Fibonacci",      1 },
    { "LucasL[x]",       "LucasL",         1 },
    { "Im[x]",           "Im",             1 },
    { "Re[x]",           "Re",             1 },
    { "Arg[x]",          "Arg",            1 },
    { "FractionalPart[x]","FractionalPart", 1 },
    /* Already integer-closed before this batch; here so a regression in the
     * shared dispatch shows up as more than one failure. */
    { "Abs[x]",          "Abs",            1 },
    { "Sign[x]",         "Sign",           1 },
    { "Mod[x, y]",       "Mod",            2 },
    { "Quotient[x, y]",  "Quotient",       2 },
    { "Max[x, y]",       "Max",            2 },
    { "Floor[x]",        "Floor",          1 },
};

static void check_integer_closed(void) {
    static const char* an[2] = { "x", "y" };
    for (size_t i = 0; i < sizeof INT_CLOSED_PROBES / sizeof INT_CLOSED_PROBES[0]; i++) {
        const IntClosedProbe* p = &INT_CLOSED_PROBES[i];
        const char* inm[2]; CompileType ty[2];
        for (int k = 0; k < p->nargs; k++) { inm[k] = intern_symbol(an[k]); ty[k] = CT_INT; }
        Expr* b = parse_expression(p->body);       /* RAW: see head_compiles_as */
        if (!b) { printf("FAIL: %-16s probe did not parse\n", p->name); failures++; continue; }
        CompiledProgram* prog = compile_expr(b, inm, ty, (size_t)p->nargs);
        expr_free(b);
        if (!prog) {
            printf("FAIL: %-16s does not compile with Integer arguments\n", p->name);
            failures++; continue;
        }
        CompileType rt = compiled_result_type(prog);
        if (rt != CT_INT)
            { printf("FAIL: %-16s over Integers declares result type %d, not Integer\n"
                     "      -> the compiled path answers with a different HEAD from the "
                     "interpreter\n", p->name, (int)rt); failures++; }
        compiled_free(prog);
    }
}

int main(void) {
    core_init();
    symtab_for_each(collect, NULL);
    qsort(heads, (size_t)nheads, sizeof heads[0], cmp_name);

    /* COVERAGE_REPORT=1 dumps the per-head table the write-up in
     * NUMERIC_FUNCTION_MISSING.md is generated from, so that document can be
     * regenerated from the build rather than hand-maintained into staleness. */
    if (getenv("COVERAGE_REPORT")) { report(); return 0; }

    check_integer_closed();

    int covered = 0, gaps = 0, stale = 0, regressed = 0;
    for (int i = 0; i < nheads; i++) {
        const char* h = heads[i];
        bool ok = head_compiles(h);
        const char* why = gap_reason(h);
        if (ok && why) {
            printf("FAIL: %-22s now COMPILES but is still listed as a known gap (%s)\n"
                   "      -> remove it from KNOWN_GAPS in this file\n", h, why);
            failures++; stale++;
        } else if (ok) {
            covered++;
        } else if (why) {
            gaps++;
        } else {
            printf("FAIL: %-22s does NOT compile and is not a known gap\n"
                   "      -> a body using it silently drops to the interpreter\n", h);
            failures++; regressed++;
        }
    }

    printf("\n%d NumericFunction heads: %d compile, %d known gaps"
           " (%.0f%% covered)\n",
           nheads, covered, gaps,
           nheads ? 100.0 * covered / nheads : 0.0);
    if (stale)     printf("%d stale exception(s): coverage improved, update KNOWN_GAPS.\n", stale);
    if (regressed) printf("%d head(s) REGRESSED out of the compilable subset.\n", regressed);
    if (!failures) printf("Compile coverage audit passed.\n");
    return failures ? 1 : 0;
}
