#include "eval.h"
#include "parse.h"
#include "expr.h"
#include "symtab.h"
#include "core.h"
#include "print.h"
#include "test_utils.h"
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>

/* Capture stderr while `input` is parsed + evaluated. Returns the
 * collected stderr text as a heap string (caller frees) and writes the
 * printed result into *out_result_str (also heap-allocated). Same
 * pattern as tests/test_integer_exponent.c. */
static char* eval_capturing_stderr(const char* input, char** out_result_str) {
    const char* path = "/tmp/mathilda_log_stderr.log";
    int saved_stderr = test_stderr_redirect(path);
    if (saved_stderr < 0) {
        if (out_result_str) *out_result_str = NULL;
        return NULL;
    }

    Expr* p = parse_expression(input);
    Expr* e = evaluate(p);
    if (out_result_str) *out_result_str = expr_to_string(e);
    expr_free(p);
    expr_free(e);

    test_stderr_restore(saved_stderr);

    FILE* f = fopen(path, "r");
    if (!f) return NULL;
    fseek(f, 0, SEEK_END);
    long n = ftell(f);
    if (n < 0) { fclose(f); return NULL; }
    fseek(f, 0, SEEK_SET);
    char* buf = malloc((size_t)n + 1);
    if (!buf) { fclose(f); return NULL; }
    size_t got = fread(buf, 1, (size_t)n, f);
    buf[got] = '\0';
    fclose(f);
    remove(path);
    return buf;
}

/* Log[] and Log[a, b, c, ...] should emit `Log::argt` and leave the
 * call unevaluated, matching Mathematica's documented behaviour. */
void test_log_argt(void) {
    struct {
        const char* input;
        size_t argc;
    } cases[] = {
        {"Log[]",            0},
        {"Log[1, 2, 3]",     3},
        {"Log[2, 3, 4, 5]",  4},
        {NULL, 0}
    };

    for (int i = 0; cases[i].input != NULL; i++) {
        char* result = NULL;
        char* err = eval_capturing_stderr(cases[i].input, &result);
        ASSERT(result != NULL);
        ASSERT_MSG(strcmp(result, cases[i].input) == 0,
                   "argt %s: expected call unchanged, got %s",
                   cases[i].input, result);
        ASSERT_MSG(err && strstr(err, "Log::argt") != NULL,
                   "argt %s: expected Log::argt diagnostic, got: %s",
                   cases[i].input, err ? err : "(null)");
        char needle[64];
        snprintf(needle, sizeof needle, "called with %zu argument%s",
                 cases[i].argc, cases[i].argc == 1 ? "" : "s");
        ASSERT_MSG(strstr(err, needle) != NULL,
                   "argt %s: missing arg-count phrase '%s' in: %s",
                   cases[i].input, needle, err);
        ASSERT(strstr(err, "1 or 2 arguments are expected") != NULL);
        free(result);
        free(err);
    }
}

void test_logexp_forward() {
    struct {
        const char* input;
        const char* expected;
    } cases[] = {
        {"Log[E]", "1"},
        {"Log[1]", "0"},
        {"Log[0]", "-Infinity"},
        {"Log[0.0]", "Indeterminate"},
        {"Log[-0.0]", "Indeterminate"},
        {"Log[Infinity]", "Infinity"},
        {"Log[2, 8]", "3"},
        {"Log[2, 0]", "-Infinity"},
        {"Log[10, 0]", "-Infinity"},
        {"Log[E, 0]", "-Infinity"},
        {"Log[Pi, 0]", "-Infinity"},
        {"Log[1/2, 0]", "Infinity"},
        {"Log[2, 0.0]", "Indeterminate"},
        {"Log[Pi, 0.0]", "Indeterminate"},
        {"Log[b, b]", "1"},
        {"Exp[0]", "1"},
        {"Exp[-Infinity]", "0"},
        {"Exp[Infinity]", "Infinity"},
        {"Log[10, 10]", "1"},
        {"Log[E, x]", "Log[x]"},
        {"Exp[0.0]", "1.0"},
        {"Log[-1.0]", "0.0 + 3.14159*I"},
        {"Log[-1]", "I Pi"},
        {"Log[-5]", "I Pi + Log[5]"},
        {"Exp[Log[x]]", "x"},
        {"Exp[b Log[a]]", "a^b"},
        {"Exp[2 Log[x]]", "x^2"},
        {"Exp[3 Log[2]]", "8"},
        {"3^Log[3, x]", "x"},
        {"b^Log[b, a]", "a"},
        {"Power[base, b Log[base, a]]", "a^b"},
        {"10^(3 Log[10, x])", "x^3"},
        {"Log[E^4]", "4"},
        {"Log[E^(1/3)]", "1/3"},
        {"Log[E^(-2)]", "-2"},
        {"Log[E^x]", "Log[E^x]"},
        {"Log[2, 2^(1/3)]", "1/3"},
        {"Log[E, E^4]", "4"},
        {"Table[Exp[I * n * Pi / 2], {n, 0, 4}]", "{1, I, -1, -I, 1}"},
        /* Exact pure-imaginary arguments: Log[b I] = Log[|b|] + Sign[b] I Pi/2 */
        {"Log[I]", "(1/2*I) Pi"},
        {"Log[-I]", "(-1/2*I) Pi"},
        {"Log[2 I]", "(1/2*I) Pi + Log[2]"},
        {"Log[-3 I]", "(-1/2*I) Pi + Log[3]"},
        {"Log[I/2]", "(1/2*I) Pi - Log[2]"},   /* Log[1/2] = -Log[2] (Log#4) */
        {"Log[2 + 3 I]", "Log[2 + 3*I]"},
        {NULL, NULL}
    };

    for (int i = 0; cases[i].input != NULL; i++) {
        Expr* e = parse_expression(cases[i].input);
        Expr* res = evaluate(e);
        char* s = expr_to_string(res);
        ASSERT_MSG(strcmp(s, cases[i].expected) == 0, "Forward %s: expected %s, got %s", cases[i].input, cases[i].expected, s);
        free(s);
        expr_free(e);
        expr_free(res);
    }
}

/* Phase 3: Exp[Complex[MPFR, MPFR]] and Log[Complex[MPFR, MPFR]] must
 * preserve MPFR precision end-to-end rather than coerce through libc's
 * cexp / clog. Regressions cover:
 *
 *   - Euler's identity Exp[I N[Pi, 50]] == -1 + 0 I, with the residual
 *     imaginary part at the MPFR roundoff floor (~1e-50, not ~1e-15).
 *   - Log of a complex MPFR matches the closed-form
 *     Log[Sqrt[2]] + I Pi/4 at 50 leading digits.
 *   - Log of a negative MPFR real promotes through the new complex
 *     branch (helper extracts the imag-zero MPFR into (re, 0); log of
 *     a negative becomes log(|re|) + I Pi at MPFR precision).
 *
 * Precision is verified via a Precision[...] round-trip — same idiom
 * used by the Abs / Arg / Sign tests in test_core.c. */
void test_exp_log_mpfr_complex(void) {
    /* Exp[Complex[N[1, 50], N[Pi, 50]]] = exp(1) (cos pi + i sin pi)
     * = -e + ~0 i. Both components are MPFR so the Complex head
     * survives Mathilda's `Complex[0, x] -> x I` auto-collapse — the
     * collapse fires when the real component is an exact Integer or
     * Real 0, never for an MPFR (which is "inexact" and not equal to
     * the exact 0). */
    Expr* e1 = parse_expression("Exp[Complex[N[1, 50], N[Pi, 50]]]");
    Expr* r1 = evaluate(e1);
    char* s1 = expr_to_string(r1);
    /* Leading "-2.71828..." matches exp(1)*cos(Pi) = -e at MPFR
     * precision; the imag residual is at the working-precision floor. */
    ASSERT_MSG(strncmp(s1, "-2.7182818284590452353602874713526624977572",
                       42) == 0,
               "Exp[1 + I Pi] (50 digits): expected leading -2.71828..., got %s",
               s1);
    free(s1); expr_free(e1); expr_free(r1);

    Expr* e1p = parse_expression("Precision[Exp[Complex[N[1, 50], N[Pi, 50]]]]");
    Expr* r1p = evaluate(e1p);
    char* s1p = expr_to_string(r1p);
    ASSERT_MSG(strncmp(s1p, "50.", 3) == 0,
               "Precision[Exp[1 + I Pi]] (50 digits): expected 50.*, got %s",
               s1p);
    free(s1p); expr_free(e1p); expr_free(r1p);

    /* Log[Complex[N[1, 80], N[1, 80]]] matches Log[Sqrt[2]] + I Pi/4
     * at 80 digits. Asserts the first 50 digits of the real part. */
    Expr* e2 = parse_expression("Log[Complex[N[1, 80], N[1, 80]]]");
    Expr* r2 = evaluate(e2);
    char* s2 = expr_to_string(r2);
    ASSERT_MSG(strncmp(s2, "0.34657359027997265470861606072908828403775006718012",
                       50) == 0,
               "Log[1+i] (80 digits): expected Log[Sqrt[2]] +..., got %s",
               s2);
    free(s2); expr_free(e2); expr_free(r2);

    Expr* e2p = parse_expression("Precision[Log[Complex[N[1, 80], N[1, 80]]]]");
    Expr* r2p = evaluate(e2p);
    char* s2p = expr_to_string(r2p);
    ASSERT_MSG(strncmp(s2p, "80.", 3) == 0,
               "Precision[Log[1+i]] (80 digits): expected 80.*, got %s",
               s2p);
    free(s2p); expr_free(e2p); expr_free(r2p);

    /* Log[N[-2, 50]] = Log[2] + I Pi at 50 digits — the existing real
     * MPFR Log path rejected negatives; the new complex branch handles
     * them via mpfr_complex_log = log(hypot) + I atan2. */
    Expr* e3 = parse_expression("Log[N[-2, 50]]");
    Expr* r3 = evaluate(e3);
    char* s3 = expr_to_string(r3);
    ASSERT_MSG(strncmp(s3, "0.6931471805599453094172321214581765680755001343602",
                       49) == 0,
               "Log[-2] (50 digits): expected Log[2] + I Pi..., got %s", s3);
    free(s3); expr_free(e3); expr_free(r3);

    Expr* e3p = parse_expression("Precision[Log[N[-2, 50]]]");
    Expr* r3p = evaluate(e3p);
    char* s3p = expr_to_string(r3p);
    ASSERT_MSG(strncmp(s3p, "50.", 3) == 0,
               "Precision[Log[-2]] (50 digits): expected 50.*, got %s", s3p);
    free(s3p); expr_free(e3p); expr_free(r3p);

    /* Pure real MPFR Exp still takes the real-only path: result is a
     * single EXPR_MPFR (no "I" in the printed form, no Complex[
     * wrapper). */
    Expr* e4p = parse_expression("Exp[N[1, 50]]");
    Expr* r4p = evaluate(e4p);
    char* s4p = expr_to_string(r4p);
    ASSERT_MSG(strncmp(s4p, "2.7182818284590452353602874713526624977572",
                       42) == 0,
               "Exp[N[1, 50]] (50 digits): expected leading 2.71828..., got %s",
               s4p);
    ASSERT_MSG(strchr(s4p, 'I') == NULL,
               "Exp[N[1, 50]]: expected pure real result, got %s", s4p);
    free(s4p); expr_free(e4p); expr_free(r4p);
}

/* Log10 and Log2 are Log[10, z] and Log[2, z]; exact powers are exact, and a
 * positive machine real goes through libm's log10/log2 (exact at powers). */
static void test_log10_log2(void) {
    assert_eval_eq("Log10[100]", "2", 0);
    assert_eval_eq("Log10[1000]", "3", 0);
    assert_eval_eq("Log10[1/100]", "-2", 0);
    assert_eval_eq("Log10[10^30]", "30", 0);
    assert_eval_eq("Log10[2.]", "0.30103", 0);
    assert_eval_eq("Log10[1000.] == 3", "True", 0);
    assert_eval_eq("Log10[1000.] - 3", "0.0", 0);
    assert_eval_eq("Log10[x]", "Times[Power[Log[10], -1], Log[x]]", 1);
    assert_eval_eq("Log10[2]", "Times[Log[2], Power[Log[10], -1]]", 1);
    assert_eval_eq("Log10[0]", "-Infinity", 0);
    assert_eval_eq("Log10[-1.]", "0.0 + 1.36438*I", 0);
    assert_eval_eq("Log10[{10, 100., x}]", "{1, 2.0, Log[x]/Log[10]}", 0);
    assert_eval_eq("Log2[8]", "3", 0);
    assert_eval_eq("Log2[1024]", "10", 0);
    assert_eval_eq("Log2[1/8]", "-3", 0);
    assert_eval_eq("Log2[8.] - 3", "0.0", 0);
    assert_eval_eq("Log2[x]", "Times[Power[Log[2], -1], Log[x]]", 1);
    assert_eval_eq("Attributes[Log10]", "{Listable, NumericFunction, Protected}", 0);
    assert_eval_eq("Attributes[Log2]", "{Listable, NumericFunction, Protected}", 0);
    assert_eval_eq("D[Log10[x], x]", "1/(x Log[10])", 0);
    /* packed and visible-NDArray surfaces */
    assert_eval_eq("Log10[Range[1., 4.]]", "{0.0, 0.30103, 0.477121, 0.60206}", 0);
    assert_eval_eq("PackedArrayQ[Log10[Range[1., 4.]]]", "True", 0);
    assert_eval_eq("Log10[NDArray[{1., 10., 100.}]]", "NDArray[{0.0, 1.0, 2.0}]", 0);
    assert_eval_eq("Log2[NDArray[{1., 2., 8.}]]", "NDArray[{0.0, 1.0, 3.0}]", 0);
    /* Compile[]: scalar and rank-1 array, both lowered */
    assert_eval_eq("CompileDiagnostics[{{x, _Real}}, Log10[x]][[1, 2]]", "True", 0);
    assert_eval_eq("CompileDiagnostics[{{v, _Real, 1}}, Log10[v]][[1, 2]]", "True", 0);
    assert_eval_eq("CompileDiagnostics[{{x, _Real}}, Log2[x]][[1, 2]]", "True", 0);
    assert_eval_eq("CompileDiagnostics[{{v, _Real, 1}}, Log2[v]][[1, 2]]", "True", 0);
    assert_eval_eq("Compile[{{x, _Real}}, Log10[x]][1000.] - 3", "0.0", 0);
    assert_eval_eq("Compile[{{v, _Real, 1}}, Log2[v]][{1., 2., 8.}]", "{0.0, 1.0, 3.0}", 0);
}

/* Log[b, z] for exact rationals that are powers of one common base. */
static void test_log_base_exact_rational(void) {
    assert_eval_eq("Log[2, 8]", "3", 0);
    assert_eval_eq("Log[4, 8]", "3/2", 0);
    assert_eval_eq("Log[8, 2]", "1/3", 0);
    assert_eval_eq("Log[1/2, 8]", "-3", 0);
    assert_eval_eq("Log[2/3, 4/9]", "2", 0);
    assert_eval_eq("Log[10, 1]", "0", 0);
    assert_eval_eq("Log[2, 3]", "Times[Power[Log[2], -1], Log[3]]", 1);
    assert_eval_eq("Log[6, 12]", "Times[Power[Log[6], -1], Log[12]]", 1);
}

/* E^z for an MPFR z is exp(z) computed directly, not N[E, p]^z: the second
 * multiplies E's rounding error by z and missed the correctly rounded value by
 * an ulp in about half the cells, so E^z, Exp[z] and the compiled MPFR code
 * (which lowers E^z as exp) disagreed -- Outer[K, pts, pts] of a kernel
 * K[x_, y_] := E^(...) was not the cell-by-cell interpreter value.  The
 * reference value is exp evaluated at three times the precision and rounded
 * back, independent of either spelling. */
static void test_e_power_mpfr_is_exp(void) {
    assert_eval_eq("cr[x_, p_] := SetPrecision[Exp[SetPrecision[x, 3 p]], p]; "
                   "And @@ Flatten[Table[With[{x = N[k/7 - 3, p]}, E^x === cr[x, p]], "
                   "{p, {20, 45, 100}}, {k, 1, 40, 3}]]", "True", 0);
    assert_eval_eq("And @@ Flatten[Table[With[{x = N[k/7 - 3, p]}, E^x === Exp[x]], "
                   "{p, {20, 45, 100}}, {k, 1, 40, 3}]]", "True", 0);
    assert_eval_eq("And @@ Flatten[Table[With[{z = N[k/7 - 3 + I (2 - k/5), p]}, E^z === Exp[z]], "
                   "{p, {20, 45}}, {k, 1, 40, 3}]]", "True", 0);
    /* compiled cells (Outer of a single-rule kernel) == the interpreter */
    assert_eval_eq("ek[x_, y_] := E^(x + y + x^2 + y^2 + x y + x^2 y^2); "
                   "And @@ Table[With[{op = N[Range[24]/25, p], oq = N[Range[17]/7 - 1, p]}, "
                   "Outer[ek, op, oq] === Table[ek[u, v], {u, op}, {v, oq}]], {p, {20, 45}}]",
                   "True", 0);
}

/* ---- machine Log: one helper on every surface --------------------------- *
 * The scalar builtin, the packed and visible-NDArray kernels and the Compile[]
 * VM must return the bit pattern of the C library's log(x) for a positive
 * machine real x -- the VM's OP_LOG_R / OP_VLOG_R call libm log directly, so
 * that is the reference by construction. Before src/mth_machine_log.h the
 * scalar builtin and the ND kernel took creal(clog(x + 0 I)), which glibc
 * computes as log1p((x-1)(x+1))/2 for 1 < x < 2: one ulp off log(x) for e.g.
 * x = 1 + 0.04^2, so Outer[og, ...] (compiled) !== Table[og[u, v], ...]
 * (interpreted) on Linux only. The inputs cluster in (1, 2), where glibc's
 * clog takes that path, and also cover (0, 1), x = 1 and large x. */
#define LOGSURF_N 400
static double logsurf_x[LOGSURF_N];

static void logsurf_inputs(void) {
    int k = 0;
    for (int i = 1; i <= 24; i++) { double t = i / 25.0; logsurf_x[k++] = 1.0 + t * t; }
    for (int i = 1; i <= 200; i++) logsurf_x[k++] = 1.0 + i / 201.0;           /* (1, 2)  */
    for (int i = 1; i <= 40; i++)  logsurf_x[k++] = 1.0 + ldexp(1.0, -i);      /* near 1+ */
    for (int i = 1; i <= 40; i++)  logsurf_x[k++] = 1.0 - ldexp(1.0, -i - 1);  /* near 1- */
    for (int i = 1; i <= 60; i++)  logsurf_x[k++] = i / 61.0;                  /* (0, 1)  */
    logsurf_x[k++] = 1.0;
    while (k < LOGSURF_N) { logsurf_x[k] = 3.0 * (double)k * k; k++; }          /* large   */
}

static Expr* logsurf_list(void) {
    Expr** a = malloc(sizeof(Expr*) * LOGSURF_N);
    for (int i = 0; i < LOGSURF_N; i++) a[i] = expr_new_real(logsurf_x[i]);
    Expr* l = expr_new_function(expr_new_symbol("List"), a, LOGSURF_N);
    free(a);
    return l;
}

static int same_bits(double a, double b) { return memcmp(&a, &b, sizeof a) == 0; }

/* Evaluate `src` (which reads the inputs from the symbol lsx) and require a
 * List of LOGSURF_N machine reals, element i bit-identical to libm's log(x_i)
 * (divided by log(base) when base > 0). */
static void logsurf_check(const char* src, double base) {
    Expr* p = parse_expression(src);
    Expr* e = evaluate(p);
    expr_free(p);
    ASSERT_MSG(e->type == EXPR_FUNCTION && e->data.function.arg_count == LOGSURF_N,
               "%s: not a list of %d", src, LOGSURF_N);
    for (int i = 0; i < LOGSURF_N; i++) {
        Expr* r = e->data.function.args[i];
        double want = base > 0 ? log(logsurf_x[i]) / log(base) : log(logsurf_x[i]);
        ASSERT_MSG(r->type == EXPR_REAL && same_bits(r->data.real, want),
                   "%s: element %d (x = %.17g) is %.17g, libm log gives %.17g",
                   src, i + 1, logsurf_x[i], r->type == EXPR_REAL ? r->data.real : NAN, want);
    }
    expr_free(e);
}

static void test_log_machine_surfaces_bitexact(void) {
    logsurf_inputs();
    /* scalar builtin, one call per element (no Table / Map auto-compile) */
    for (int i = 0; i < LOGSURF_N; i++) {
        double x = logsurf_x[i];
        Expr* a[1] = { expr_new_real(x) };
        Expr* call = expr_new_function(expr_new_symbol("Log"), a, 1);
        Expr* r = evaluate(call);
        ASSERT_MSG(r->type == EXPR_REAL && same_bits(r->data.real, log(x)),
                   "Log[%.17g] = %.17g, libm log gives %.17g", x,
                   r->type == EXPR_REAL ? r->data.real : NAN, log(x));
        expr_free(call); expr_free(r);
        /* two-argument form: log(z)/log(b) */
        Expr* b[2] = { expr_new_real(2.5), expr_new_real(x) };
        call = expr_new_function(expr_new_symbol("Log"), b, 2);
        r = evaluate(call);
        ASSERT_MSG(r->type == EXPR_REAL && same_bits(r->data.real, log(x) / log(2.5)),
                   "Log[2.5, %.17g] differs from log/log", x);
        expr_free(call); expr_free(r);
    }
    /* bind lsx to the inputs */
    Expr* sa[2] = { expr_new_symbol("lsx"), logsurf_list() };
    Expr* set = expr_new_function(expr_new_symbol("Set"), sa, 2);
    expr_free(evaluate(set));
    expr_free(set);
    logsurf_check("Developer`FromPackedArray[Log[Developer`ToPackedArray[lsx]]]", 0);
    logsurf_check("Normal[Log[NDArray[lsx]]]", 0);
    logsurf_check("Developer`FromPackedArray[Compile[{{v, _Real, 1}}, Log[v]][lsx]]", 0);
    logsurf_check("Developer`FromPackedArray[Map[Compile[{{x, _Real}}, Log[x]], lsx]]", 0);
    logsurf_check("Developer`FromPackedArray[Map[Compile[{{z, _Complex}}, Re[Log[z]]], lsx + 0. I]]", 0);
    logsurf_check("Normal[Log[2.5, NDArray[lsx]]]", 2.5);
    logsurf_check("Developer`FromPackedArray[Log[2.5, Developer`ToPackedArray[lsx]]]", 2.5);
    /* the cell of tests/test_mp_linalg.c's Outer check, end to end */
    assert_eval_eq("og[x_, y_] := Sin[x] y - Log[1 + x^2]/(2 + y); "
                   "op = N[Range[24]/25]; oq = N[Range[17]/7 - 1]; "
                   "Outer[og, op, oq] === Table[og[u, v], {u, op}, {v, oq}]", "True", 0);
}

/* Review 2026-12: Log of E to a real constant power and of a negative real
 * constant, and E^(x + I q Pi) for integer / half-integer q (big q too). */
void test_log_exp_exact_constants() {
    assert_eval_eq("Log[E^E]", "E", 0);
    assert_eval_eq("Log[E^Pi]", "Pi", 0);
    assert_eval_eq("Log[E^(Sqrt[2] + Pi)]", "Sqrt[2] + Pi", 0);
    assert_eval_eq("Log[-E]", "1 + I Pi", 0);
    assert_eval_eq("Log[-E^2]", "2 + I Pi", 0);
    assert_eval_eq("Log[-Pi]", "I Pi + Log[Pi]", 0);
    assert_eval_eq("Log[-2/3]", "I Pi + Log[2/3]", 0);
    assert_eval_eq("Log[-2 x]", "Log[-2 x]", 0);                 /* sign of x unknown */
    assert_eval_eq("Exp[1 + I Pi]", "-E", 0);
    assert_eval_eq("Exp[x + I Pi]", "-E^x", 0);
    assert_eval_eq("Exp[x + I Pi/2]", "I E^x", 0);
    assert_eval_eq("Exp[x + I Pi/3]", "E^((1/3*I) Pi + x)", 0);      /* not a quarter turn */
    assert_eval_eq("Exp[I Pi 10^20]", "1", 0);
    assert_eval_eq("Exp[I Pi (10^20 + 1)]", "-1", 0);
    assert_eval_eq("Exp[I Pi (10^20 + 1/2)]", "I", 0);
    assert_eval_eq("(-1)^(100000000000000000001/3)", "-(-1)^(2/3)", 0);
}

int main() {
    symtab_init();
    core_init();

    TEST(test_logexp_forward);
    TEST(test_log_argt);
    TEST(test_exp_log_mpfr_complex);
    TEST(test_log10_log2);
    TEST(test_log_base_exact_rational);
    TEST(test_e_power_mpfr_is_exp);
    TEST(test_log_machine_surfaces_bitexact);
    TEST(test_log_exp_exact_constants);
    printf("All logexp tests passed!\n");

    return 0;
}
