/* test_setoptions_isolation.c -- SetOptions on a head changes that head's
 * user-level calls and nothing else.
 *
 * Three ways a stored option used to reach the library's own calls:
 *   1. Factor and FactorSquareFree read Options[head] in their option parser,
 *      so after SetOptions[Factor, Modulus -> 3] every Factor -- the ones
 *      Solve, Simplify, Reduce, Roots and Sum make internally included --
 *      factored mod 3: Solve[x^3 - 2 x == 0, x] gave {0, -I, I}, Simplify[3]
 *      was 0, and Extension -> Sqrt[2] sent DSolve into $RecursionLimit.
 *   2. Central dispatch appended stored options to every call not made from a
 *      C builtin -- the calls made by the src/internal .m definitions
 *      included: after SetOptions[Map, Heads -> True] FullSimplify, RSolve and
 *      LaplaceTransform mapped over heads.  Such calls are now library calls
 *      (Rule.library, g_eval_library).
 *   3. Builtins that read Options[head] themselves (ReplaceRepeated, the
 *      string functions, ...) read the stored list on every call:
 *      SetOptions[ReplaceRepeated, MaxIterations -> 1] reached the //. inside
 *      Simplify, Integrate and DSolve.  They read options_effective now.
 *
 * Expected values are the reference's (wolframscript 14.0), or, where the
 * reference and Mathilda spell the same answer differently, Mathilda's answer
 * with no option stored.  The kernel is started the way the REPL starts it
 * (LoadModule["init.m"]), so the .m definitions are library rules. */
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <unistd.h>
#include "expr.h"
#include "parse.h"
#include "eval.h"
#include "symtab.h"
#include "core.h"
#include "print.h"
#include "test_utils.h"

static int g_fail = 0, g_pass = 0;

/* InputForm text of the evaluated input (owned). */
static char* ev(const char* input) {
    char buf[4096];
    snprintf(buf, sizeof buf, "ToString[%s, InputForm]", input);
    struct Expr* p = parse_expression(buf);
    if (!p) { fprintf(stderr, "FAIL: does not parse: %s\n", input); exit(1); }
    struct Expr* r = evaluate(p);
    expr_free(p);
    char* s;
    if (r && r->type == EXPR_STRING) {
        size_t n = strlen(r->data.string);
        s = malloc(n + 1);
        memcpy(s, r->data.string, n + 1);
    } else {
        s = expr_to_string(r);
    }
    expr_free(r);
    return s;
}

static void run(const char* input) {
    struct Expr* p = parse_expression(input);
    if (!p) { fprintf(stderr, "FAIL: does not parse: %s\n", input); exit(1); }
    expr_free(evaluate(p));
    expr_free(p);
}

static void check(const char* input, const char* expected) {
    char* got = ev(input);
    if (strcmp(got, expected) != 0) {
        fprintf(stderr, "FAIL: %s\n  expected %s\n  got      %s\n", input, expected, got);
        g_fail++;
    } else {
        printf("PASS: %s -> %s\n", input, got);
        g_pass++;
    }
    free(got);
}

/* `input` evaluates, with its messages, as it does with nothing stored:
 * `baseline` is its text from before the SetOptions. */
static void same(const char* input, const char* baseline) {
    check(input, baseline);
}

/* The result, or `message` when the evaluation fired one (Check sees the
 * messages the suite mutes): a message is part of the answer. */
#define WITH_MSGS(e) "Check[" e ", message]"

static void test_factor_modulus(void) {
    char* integ = ev(WITH_MSGS("Integrate[1/(x^3 - 2 x), x]"));
    run("SetOptions[Factor, Modulus -> 3]");
    check("Solve[x^3 - 2 x == 0, x]", "{{x -> 0}, {x -> -Sqrt[2]}, {x -> Sqrt[2]}}");
    check("Simplify[Sqrt[9]]", "3");
    check("Simplify[3]", "3");
    check("FullSimplify[Sqrt[x^2] /. x -> 3]", "3");
    check("Reduce[x^3 - 2 x == 0, x]", "x == 0 || x == -Sqrt[2] || x == Sqrt[2]");
    check("Roots[x^3 - 2 x == 0, x]", "x == 0 || x == -Sqrt[2] || x == Sqrt[2]");
    check("Sum[1/(k^2 - 1/4), {k, 1, Infinity}]", "2");
    same(WITH_MSGS("Integrate[1/(x^3 - 2 x), x]"), integ);
    /* The user's own calls are given the stored option: directly, through
     * Map and Table, and inside a user definition. */
    check("Factor[x^2 - 1]", "(1 + x)*(2 + x)");
    check("Map[Factor, {x^2 - 1}]", "{(1 + x)*(2 + x)}");
    check("Table[Factor[x^2 + 2], {1}]", "{(1 + x)*(2 + x)}");
    run("isoFu[p_] := Factor[p]");
    check("isoFu[x^2 + 2]", "(1 + x)*(2 + x)");
    check("Factor[x^2 - 1, Modulus -> 0]", "(-1 + x)*(1 + x)");
    run("SetOptions[Factor, Modulus -> 0]");
    free(integ);
}

static void test_factorsquarefree(void) {
    char* integ = ev(WITH_MSGS("Integrate[1/(x^3 - 2 x), x]"));
    run("SetOptions[FactorSquareFree, Modulus -> 3]");
    check("Solve[x^3 - 2 x == 0, x]", "{{x -> 0}, {x -> -Sqrt[2]}, {x -> Sqrt[2]}}");
    same(WITH_MSGS("Integrate[1/(x^3 - 2 x), x]"), integ);
    check("FactorSquareFree[x^2 + 2 x + 1]", "(1 + x)^2");
    run("SetOptions[FactorSquareFree, Modulus -> 0]");
    free(integ);
}

static void test_factor_extension(void) {
    run("SetOptions[Factor, Extension -> Sqrt[2]]");
    /* Was $RecursionLimit::reclim. */
    check(WITH_MSGS("DSolve[y'[x] == y[x], y[x], x]"), "{{y[x] -> E^x*C[1]}}");
    check("Factor[x^2 - 2]", "-((Sqrt[2] - x)*(Sqrt[2] + x))");
    run("SetOptions[Factor, Extension -> None]");
}

static void test_map_heads(void) {
    const char* cases[] = {
        WITH_MSGS("FullSimplify[(x^2 - 1)/(x - 1) + Sqrt[x^2] /. x -> 3]"),
        WITH_MSGS("RSolve[{a[n + 1] == 2 a[n], a[0] == 1}, a[n], n]"),
        WITH_MSGS("LaplaceTransform[t Exp[-t], t, s]"),
    };
    char* base[3];
    for (int i = 0; i < 3; i++) base[i] = ev(cases[i]);
    run("SetOptions[Map, Heads -> True]");
    for (int i = 0; i < 3; i++) same(cases[i], base[i]);
    check("Map[f, g[a, b]]", "f[g][f[a], f[b]]");
    run("SetOptions[Map, Heads -> False]");
    for (int i = 0; i < 3; i++) free(base[i]);
}

static void test_replacerepeated(void) {
    const char* cases[] = {
        WITH_MSGS("Simplify[Sqrt[9] + Sin[x]^2 + Cos[x]^2]"),
        WITH_MSGS("Integrate[x Exp[x], {x, 0, 1}]"),
        WITH_MSGS("DSolve[y'[x] == y[x], y[x], x]"),
        WITH_MSGS("Refine[Sqrt[x^2], x > 0]"),
    };
    char* base[4];
    for (int i = 0; i < 4; i++) base[i] = ev(cases[i]);
    run("SetOptions[ReplaceRepeated, MaxIterations -> 1]");
    for (int i = 0; i < 4; i++) same(cases[i], base[i]);
    /* A user-level //. is still limited (the reference: f[f[x]], ::rrlim). */
    check("Quiet[f[f[f[x]]] //. f[a_] :> a]", "f[f[x]]");
    check(WITH_MSGS("f[f[f[x]]] //. f[a_] :> a"), "message");
    run("SetOptions[ReplaceRepeated, MaxIterations -> 65536]");
    for (int i = 0; i < 4; i++) free(base[i]);
}

static void test_string_self_reader(void) {
    run("SetOptions[StringMatchQ, IgnoreCase -> True]");
    check("StringMatchQ[\"ABC\", \"a*\"]", "True");
    check("StringMatchQ[\"a*\"][\"ABC\"]", "True");
    check("Select[{\"ABC\", \"x\"}, StringMatchQ[#, \"a*\"] &]", "{\"ABC\"}");
    run("SetOptions[StringMatchQ, IgnoreCase -> False]");
    check("StringMatchQ[\"ABC\", \"a*\"]", "False");
}

int main(void) {
    symtab_init();
    core_init();
    /* chdir to the repository root and start the kernel as the REPL does. */
    const char* ups[] = { ".", "..", "../..", "../../..", "../../../..", NULL };
    for (int i = 0; ups[i]; i++) {
        char path[256];
        snprintf(path, sizeof path, "%s/src/internal/init.m", ups[i]);
        if (access(path, F_OK) == 0) { (void)!chdir(ups[i]); break; }
    }
    run("LoadModule[\"init.m\"]");
    test_mute_messages();
    test_factor_modulus();
    test_factorsquarefree();
    test_factor_extension();
    test_map_heads();
    test_replacerepeated();
    test_string_self_reader();
    if (g_fail) {
        fprintf(stderr, "setoptions isolation: %d of %d checks FAILED\n", g_fail, g_fail + g_pass);
        return 1;
    }
    printf("All %d SetOptions isolation checks passed.\n", g_pass);
    return 0;
}
