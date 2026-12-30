/*
 * test_nsolve_trans.c -- NSolve with no domain on transcendental systems
 * (issue #318; src/numerical_roots/nsolve_trans.c and the dispatch in
 * nsolve.c).
 *
 * 1. The corpus tests/nsolve_trans_systems.m: 136 systems whose real solution
 *    sets come from independent methods (closed forms, line-circle
 *    intersections, univariate reductions on a dense sign-change grid refined
 *    at 40 digits).  A case passes when the no-domain answer holds exactly the
 *    real roots, each to 1e-8, and every non-real root verifies by FindRoot at
 *    30 digits; an infinite real set must stay unevaluated with a message or
 *    come back as a complete C[k] family.
 * 2. Targeted checks: the issue's three systems, no Solve::ifun on the new
 *    path, MaxRoots, WorkingPrecision on the complex roots, conjugate pairs,
 *    unchanged answers where Solve's is complete, timing.
 *
 * The corpus path may be given on the command line; it defaults to
 * ../nsolve_trans_systems.m (running from tests/build).
 */

#include "core.h"
#include "eval.h"
#include "expr.h"
#include "parse.h"
#include "print.h"
#include "symtab.h"
#include "test_utils.h"

#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>

static const char* g_corpus = "../nsolve_trans_systems.m";

static double seconds(void) {
    struct timespec ts;
    clock_gettime(CLOCK_MONOTONIC, &ts);
    return (double)ts.tv_sec + (double)ts.tv_nsec / 1e9;
}

static Expr* ev(const char* src) {
    Expr* p = parse_expression(src);
    Expr* e = evaluate(p);
    expr_free(p);
    return e;
}

static void run(const char* src) { expr_free(ev(src)); }

#define T(src) assert_eval_eq(src, "True", 0)

static void test_corpus(void) {
    char buf[1024];
    snprintf(buf, sizeof buf, "Get[\"%s\"]", g_corpus);
    run(buf);
    Expr* n = ev("Length[nstCases]");
    ASSERT(n->type == EXPR_INTEGER && n->data.integer >= 100);
    long cases = n->type == EXPR_INTEGER ? (long)n->data.integer : 0;
    expr_free(n);
    long passed = 0;
    double t0 = seconds();
    for (long i = 1; i <= cases; i++) {
        snprintf(buf, sizeof buf, "nstLast = nstCheck[nstCases[[%ld]]]; nstLast[[1]]", i);
        Expr* r = ev(buf);
        bool ok = r->type == EXPR_SYMBOL && strcmp(r->data.symbol.name, "True") == 0;
        expr_free(r);
        if (ok) { passed++; continue; }
        snprintf(buf, sizeof buf, "ToString[{nstCases[[%ld, 1]], nstLast[[2]]}]", i);
        Expr* msg = ev(buf);
        char* s = expr_to_string(msg);
        printf("  FAIL case %ld: %s\n", i, s ? s : "?");
        free(s);
        expr_free(msg);
    }
    printf("  corpus: %ld / %ld passed in %.1f s\n", passed, cases, seconds() - t0);
    ASSERT(passed == cases);
}

/* the issue's systems */
static void test_issue_318(void) {
    double t0 = seconds();
    /* both real roots (ProductLog branches 0 and -1), first, then complex */
    T("With[{s = NSolve[{x E^y == 1, x + y == 2}, {x, y}]}, "
      "Length[s] == 16 && Max[Abs[({x, y} /. Take[s, 2]) - "
      "N[{{-ProductLog[-E^-2], 2 + ProductLog[-E^-2]}, {-ProductLog[-1, -E^-2], 2 + ProductLog[-1, -E^-2]}}]]] < 10^-10 && "
      "AllTrue[Drop[s, 2], !FreeQ[#, Complex] &]]");
    /* five real roots, no longer unevaluated */
    T("With[{s = NSolve[{2 x E^x^2 == 7 y^2, 3 y E^y^2 == 7 x y}, {x, y}]}, "
      "ListQ[s] && Count[s, r_ /; FreeQ[r, Complex]] == 5]");
    T("With[{s = NSolve[{Sin[x] == y, x^2 + y^2 == 1}, {x, y}]}, "
      "ListQ[s] && Count[s, r_ /; FreeQ[r, Complex]] == 2 && Length[s] == 16]");
    double dt = seconds() - t0;
    printf("  issue 318 systems: %.3f s\n", dt);
    ASSERT(dt < 10.0);
}

static void test_messages(void) {
    /* the real roots are proven complete: no Solve::ifun, nothing for Check */
    T("Check[NSolve[{x E^y == 1, x + y == 2}, {x, y}]; True, False]");
    T("Check[NSolve[x E^x == -1/4, x]; True, False]");
    /* infinitely many real roots and no complete Solve answer: the message */
    T("Quiet[Check[NSolve[{Tan[x] == y, y == x}, {x, y}], True, NSolve::infsol]]");
    T("Head[Quiet[NSolve[{Tan[x] == y, y == x}, {x, y}]]] === NSolve");
}

static void test_complete_solve_unchanged(void) {
    /* Solve's families are complete and stay the answer */
    T("!FreeQ[NSolve[E^x == -1, x], C[1]]");
    T("!FreeQ[NSolve[{Sin[x] == 0, y == 1}, {x, y}], C[1]]");
    /* algebraic systems never take the new path */
    T("Sort[x /. NSolve[Sqrt[x] == x - 2, x]] == {4.}");
}

static void test_options(void) {
    /* MaxRoots: the real roots first, then the nearest complex ones */
    T("With[{s = NSolve[{x E^y == 1, x + y == 2}, {x, y}, MaxRoots -> 3]}, "
      "Length[s] == 3 && FreeQ[Take[s, 2], Complex] && Abs[Im[x /. s[[3]]]] < 8]");
    T("Length[NSolve[{x E^y == 1, x + y == 2}, {x, y}, MaxRoots -> 1]] == 1");
    /* WorkingPrecision: complex roots polished too */
    T("With[{s = NSolve[{x E^y == 1, x + y == 2}, {x, y}, WorkingPrecision -> 30]}, "
      "Min[Precision /@ Flatten[{x, y} /. s]] >= 25 && "
      "Max[Abs[(x E^y - 1) /. s]] < 10^-25]");
    /* univariate: every real root, then conjugate pairs */
    T("With[{s = x /. NSolve[x E^x == -1/4, x]}, "
      "Length[s] > 2 && Max[Abs[Take[s, 2] - N[{ProductLog[-1, -1/4], ProductLog[-1/4]}]]] < 10^-12 && "
      "AllTrue[Drop[s, 2], MemberQ[Drop[s, 2], c_ /; Abs[c - Conjugate[#]] < 10^-9] &]]");
    /* Complexes is the default */
    T("Length[NSolve[{Sin[x] == y, x^2 + y^2 == 1}, {x, y}, Complexes]] == 16");
}

/* a complex-coefficient system has no conjugate symmetry; every root still
 * verifies */
static void test_complex_coefficients(void) {
    T("With[{s = NSolve[{E^x == I y, x + y == 1}, {x, y}]}, "
      "ListQ[s] && Length[s] > 0 && Max[Abs[(E^x - I y) /. s]] < 10^-9 && Max[Abs[(x + y - 1) /. s]] < 10^-9]");
}

int main(int argc, char** argv) {
    if (argc > 1) g_corpus = argv[1];
    symtab_init();
    core_init();
    TEST(test_issue_318);
    TEST(test_messages);
    TEST(test_complete_solve_unchanged);
    TEST(test_options);
    TEST(test_complex_coefficients);
    TEST(test_corpus);
    printf("All nsolve_trans tests passed!\n");
    return 0;
}
