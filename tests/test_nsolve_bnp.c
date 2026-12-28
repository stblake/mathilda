/*
 * test_nsolve_bnp.c -- NSolve over the reals for systems of elementary
 * functions by interval branch-and-prune with the Krawczyk operator
 * (src/numerical_roots/nsolve_bnp.c, issue #277).
 *
 * Every case has an independent reference:
 *   - an exact solution set derived by hand (Sqrt[Log[2]], Log[2], the
 *     quadratic of x + y and x y, ...), compared after Sort;
 *   - or, where no closed form exists, a multistart FindRoot oracle (Newton
 *     from a grid of starting points, distinct converged roots kept) whose
 *     roots must all appear in NSolve's answer, every NSolve root being
 *     checked against the residuals relative to the scale of their terms;
 *   - or a sign-change count on a dense grid for a univariate reduction.
 * Then: degenerate and boundary cases (a singular root, empty sets from range
 * and inconsistency, domains of Log / Sqrt / ArcSin, huge scales), the
 * options (WorkingPrecision, MaxRoots), declines (infinitely many roots,
 * under-determined, parameters), a seeded stress sweep of random systems with
 * planted roots, timing, a timeout, and leaks.
 */

#include "core.h"
#include "eval.h"
#include "expr.h"
#include "parse.h"
#include "print.h"
#include "symtab.h"
#include "test_utils.h"

#include <stdio.h>
#include <time.h>

static double seconds(void) {
    struct timespec ts;
    clock_gettime(CLOCK_MONOTONIC, &ts);
    return (double)ts.tv_sec + (double)ts.tv_nsec / 1e9;
}

static void run(const char* src) {
    Expr* p = parse_expression(src);
    Expr* e = evaluate(p);
    expr_free(p);
    expr_free(e);
}

#define T(src) assert_eval_eq(src, "True", 0)

/* Helpers in the language.
 *   bnpChk[sol, vars, ref]   the solutions equal the exact set ref (sorted)
 *   bnpRes[eqs, vars, sol]   every solution satisfies eqs to 1e-8 relative to
 *                            the scale of each equation's two sides
 *   bnpOracle[eqs, vars, box, k]  distinct FindRoot roots from a k^n grid
 *   bnpCovers[sol, vars, pts] every oracle point appears in sol */
static void setup(void) {
    run("bnpChk[sol_List, vars_, ref_] := Length[sol] == Length[ref] && "
        "(Length[ref] == 0 || Max[Abs[Flatten[Sort[vars /. sol] - Sort[N[ref]]]]] < 10^-7)");
    run("bnpChk[___] := False");
    run("bnpRes[eqs_, vars_, sol_List] := AllTrue[sol, Function[s, AllTrue[eqs, "
        "Abs[(#[[1]] - #[[2]]) /. s] <= 10^-8 (1 + Abs[#[[1]] /. s] + Abs[#[[2]] /. s]) &]]]");
    run("bnpRes[___] := False");
    run("bnpOracle[eqs_, vars_, {lo_, hi_}, k_] := Module[{pts = {}, grid, r}, "
        "grid = Tuples[Table[lo + (hi - lo) (i - 1/2)/k, {i, k}], Length[vars]]; "
        "Do[r = Quiet[Check[FindRoot[eqs, Transpose[{vars, g}], MaxIterations -> 60], $Failed]]; "
        "If[ListQ[r] && FreeQ[vars /. r, Complex] && "
        "Max[Abs[(#[[1]] - #[[2]] & /@ eqs) /. r]] < 10^-9 && "
        "Max[Abs[vars /. r]] < 1000 && "
        "!AnyTrue[pts, Max[Abs[# - (vars /. r)]] < 10^-6 &], AppendTo[pts, vars /. r]], {g, grid}]; pts]");
    run("bnpCovers[sol_List, vars_, pts_] := AllTrue[pts, Function[p, "
        "AnyTrue[vars /. sol, Max[Abs[# - p]] < 10^-6 &]]]");
    run("bnpCovers[___] := False");
}

/* ---- exact solution sets ---- */

static void test_issue_277(void) {
    double t0 = seconds();
    T("bnpChk[NSolve[{x Exp[x^2] == 2 y, y Exp[y^2] == 2 x}, {x, y}, Reals], {x, y}, "
      "{{-Sqrt[Log[2]], -Sqrt[Log[2]]}, {0, 0}, {Sqrt[Log[2]], Sqrt[Log[2]]}}]");
    double dt = seconds() - t0;
    printf("  issue 277 system: %.4f s\n", dt);
    ASSERT(dt < 2.0);
    /* the hyperbolic and the Exp[-] variants of the same structure */
    T("bnpChk[NSolve[{x Exp[x^2] == 3 y, y Exp[y^2] == 3 x}, {x, y}, Reals], {x, y}, "
      "{{-Sqrt[Log[3]], -Sqrt[Log[3]]}, {0, 0}, {Sqrt[Log[3]], Sqrt[Log[3]]}}]");
    T("bnpChk[NSolve[{x Exp[-x^2] == y/2, y Exp[-y^2] == x/2}, {x, y}, Reals], {x, y}, "
      "{{-Sqrt[Log[2]], -Sqrt[Log[2]]}, {0, 0}, {Sqrt[Log[2]], Sqrt[Log[2]]}}]");
}

static void test_exact_two_variables(void) {
    T("bnpChk[NSolve[{E^x + E^y == 4, x == y}, {x, y}, Reals], {x, y}, {{Log[2], Log[2]}}]");
    T("bnpChk[NSolve[{Log[x] + Log[y] == 0, x + y == 5/2}, {x, y}, Reals], {x, y}, {{1/2, 2}, {2, 1/2}}]");
    T("bnpChk[NSolve[{Sinh[x] == y, Cosh[x] == 5/4}, {x, y}, Reals], {x, y}, {{-Log[2], -3/4}, {Log[2], 3/4}}]");
    T("bnpChk[NSolve[{ArcTan[x] + ArcTan[y] == Pi/2, x + y == 5/2}, {x, y}, Reals], {x, y}, {{1/2, 2}, {2, 1/2}}]");
    T("bnpChk[NSolve[{E^(x y) == 2, x + y == 3}, {x, y}, Reals], {x, y}, "
      "{{(3 - Sqrt[9 - 4 Log[2]])/2, (3 + Sqrt[9 - 4 Log[2]])/2}, {(3 + Sqrt[9 - 4 Log[2]])/2, (3 - Sqrt[9 - 4 Log[2]])/2}}]");
    T("bnpChk[NSolve[{Cos[x] == Cos[y], x^2 + y^2 == 10}, {x, y}, Reals], {x, y}, "
      "{{-Sqrt[5], -Sqrt[5]}, {-Sqrt[5], Sqrt[5]}, {Sqrt[5], -Sqrt[5]}, {Sqrt[5], Sqrt[5]}}]");
    T("bnpChk[NSolve[{Abs[x] == 1/2, E^y == 1 + x}, {x, y}, Reals], {x, y}, {{-1/2, Log[1/2]}, {1/2, Log[3/2]}}]");
    T("bnpChk[NSolve[{Sqrt[x] + Sqrt[y] == 3, x y == 4}, {x, y}, Reals], {x, y}, {{1, 4}, {4, 1}}]");
}

static void test_exact_more_variables(void) {
    T("bnpChk[NSolve[{E^x == 2, E^y == 3, E^z == x y}, {x, y, z}, Reals], {x, y, z}, "
      "{{Log[2], Log[3], Log[Log[2] Log[3]]}}]");
    T("bnpChk[NSolve[{E^a == b, E^b == 2, c == a + b, d^3 == c}, {a, b, c, d}, Reals], {a, b, c, d}, "
      "{{Log[Log[2]], Log[2], Log[Log[2]] + Log[2], (Log[Log[2]] + Log[2])^(1/3)}}]");
    T("With[{x1 = Log[2.]}, With[{x2 = Sin[x1]}, With[{x3 = Cos[x2]}, With[{x4 = x3^2 + x1}, "
      "bnpChk[NSolve[{E^p1 == 2, p2 == Sin[p1], p3 == Cos[p2], p4 == p3^2 + p1, p5 == Tanh[p4]}, "
      "{p1, p2, p3, p4, p5}, Reals], {p1, p2, p3, p4, p5}, {{x1, x2, x3, x4, Tanh[x4]}}]]]]]");
}

/* m > n: certified on a square subset, checked on every equation */
static void test_overdetermined(void) {
    T("bnpChk[NSolve[{Sin[x] == Cos[y], x + y == Pi/2, x^2 + y^2 == 2}, {x, y}, Reals], {x, y}, "
      "{{Pi/4 - Sqrt[1 - Pi^2/16], Pi/4 + Sqrt[1 - Pi^2/16]}, {Pi/4 + Sqrt[1 - Pi^2/16], Pi/4 - Sqrt[1 - Pi^2/16]}}]");
    T("NSolve[{E^x == 2, E^x == 3}, {x}, Reals] === {}");
    T("bnpChk[NSolve[{E^x == 2, Sinh[x] == 3/4, x^3 == Log[2]^3}, {x}, Reals], {x}, {{Log[2]}}]");
}

/* ---- oracle-checked sets ---- */

static void test_oracle(void) {
    const char* sys[] = {
        "{x^2 + E^y == 2, y^2 + E^x == 2}",
        "{E^x == Cos[y] + 2, y == Sin[x]}",
        "{Log[x] == y, x^2 + y^2 == 4}",
        "{Sin[x] + Cos[y] == 1/2, x^2 + y^2 == 3}",
        "{Tanh[x + y] == 1/3, x y == -1}",
        "{E^(-x^2) == y, y == x^2}",
        "{x E^y == 1, y E^x == 1}",
        "{Sin[x y] == 1/2, x^2 + 4 y^2 == 5}",
    };
    for (size_t i = 0; i < sizeof sys / sizeof sys[0]; i++) {
        char buf[1024];
        printf("  oracle: %s\n", sys[i]);
        snprintf(buf, sizeof buf,
                 "With[{eqs = %s}, With[{s = NSolve[eqs, {x, y}, Reals]}, "
                 "ListQ[s] && Length[s] > 0 && bnpRes[eqs, {x, y}, s] && "
                 "bnpCovers[s, {x, y}, bnpOracle[eqs, {x, y}, {-4, 4}, 9]]]]", sys[i]);
        T(buf);
    }
}

/* completeness on a univariate reduction: sign changes on a dense grid */
static void test_counts(void) {
    T("With[{s = NSolve[{Sin[x] == y, y == x/20}, {x, y}, Reals], "
      "c = Count[Partition[Sign[Table[Sin[t] - t/20, {t, -21.00037, 21, 1/1000}]], 2, 1], {a_, b_} /; a != b]}, "
      "Length[s] == c && c == 11]");
    T("With[{s = NSolve[{Cos[x] == y, y == x/30, Exp[z] == 1 + y^2}, {x, y, z}, Reals], "
      "c = Count[Partition[Sign[Table[Cos[t] - t/30, {t, -31.00041, 31, 1/1000}]], 2, 1], {a_, b_} /; a != b]}, "
      "Length[s] == c && c > 10]");
}

/* ---- degenerate and boundary cases ---- */

static void test_degenerate(void) {
    /* a singular isolated root: x - Sin[Sin[x]] ~ x^3/3 */
    T("bnpChk[NSolve[{Sin[x] == y, Sin[y] == x}, {x, y}, Reals], {x, y}, {{0, 0}}]");
    /* empty by range: |Tanh| < 1 against Cosh[y] == 2 */
    T("NSolve[{Tanh[x] == y, Cosh[y] == 2}, {x, y}, Reals] === {}");
    T("NSolve[{E^x + E^y == 0, x == y}, {x, y}, Reals] === {}");
    /* domains */
    T("bnpChk[NSolve[{ArcSin[x] == y, x == 2 y}, {x, y}, Reals], {x, y}, {{0, 0}}]");
    T("bnpChk[NSolve[{Log[x - 1] == y, y == 0}, {x, y}, Reals], {x, y}, {{2, 0}}]");
    /* huge scale: certified despite terms of 1e100 */
    T("With[{s = NSolve[{E^x == 10^100 y, y == 1 + x^2/10^9}, {x, y}, Reals]}, "
      "Length[s] == 1 && Abs[(x - Log[10^100 (1 + x^2/10^9)]) /. s[[1]]] < 10^-10]");
    /* the Solve path's answer at that scale is no longer filtered out */
    T("bnpChk[NSolve[{E^x == 10^100 y, y == 1}, {x, y}, Reals], {x, y}, {{100 Log[10], 1}}]");
}

static void test_options(void) {
    T("With[{s = NSolve[{x Exp[x^2] == 2 y, y Exp[y^2] == 2 x}, {x, y}, Reals, WorkingPrecision -> 30]}, "
      "Length[s] == 3 && Abs[(x /. s[[3]]) - Sqrt[Log[2]]] < 10^-25 && Precision[x /. s[[3]]] >= 25]");
    T("Length[NSolve[{x Exp[x^2] == 2 y, y Exp[y^2] == 2 x}, {x, y}, Reals, MaxRoots -> 1]] == 1");
}

static void test_declines(void) {
    /* infinitely many real roots: the search runs out of budget and declines */
    double t0 = seconds();
    T("Head[NSolve[{Sin[x] == y, Cos[x] == y}, {x, y}, Reals]] === NSolve");
    printf("  infinite-family decline: %.3f s\n", seconds() - t0);
    ASSERT(seconds() - t0 < 10.0);
    T("Head[NSolve[{E^x == y}, {x, y}, Reals]] === NSolve");          /* under-determined */
    T("Head[NSolve[{E^(a x) == y, y == 2 + Sin[x]}, {x, y}, Reals]] =!= Symbol");  /* parameter: no crash */
}

/* ---- stress: random systems with planted roots ---- */

/* Coercive systems: equation i is c_i v_i^3 plus bounded transcendental terms
 * and linear terms in the other variables, so |v_i|^3 <= C + sum |v_j| and the
 * real solution set is bounded (and generically finite).  Every system must
 * be answered, hold its planted root, and hold only true roots. */
static void test_planted_coercive(void) {
    run("bnpBounded[v_List] := RandomChoice[{"
        "RandomInteger[{1, 3}] Sin[RandomInteger[{1, 3}] RandomChoice[v] + RandomChoice[v]] &, "
        "RandomInteger[{1, 3}] Cos[RandomChoice[v] RandomChoice[v]] &, "
        "RandomInteger[{1, 3}] Tanh[RandomInteger[{1, 2}] RandomChoice[v]] &, "
        "RandomInteger[{1, 3}] Exp[-RandomChoice[v]^2] &, "
        "RandomInteger[{1, 3}] ArcTan[RandomChoice[v] - RandomChoice[v]] &, "
        "RandomInteger[{-2, 2}] RandomChoice[v] &}][]");
    run("bnpCoercive[v_List, p_List] := Table[With[{g = RandomInteger[{1, 3}] v[[i]]^3 + "
        "Sum[bnpBounded[v], {RandomInteger[{2, 4}]}]}, g == (g /. Thread[v -> p])], {i, Length[v]}]");
    const char* src =
        "SeedRandom[2771]; bnpFail = {}; bnpN = 0; bnpT = 0.;"
        "Do[With[{v = Take[{x, y, z}, nv]}, With[{p = RandomInteger[{-15, 15}, nv]/10}, "
        "  With[{eqs = bnpCoercive[v, p]}, "
        "    With[{r = AbsoluteTiming[NSolve[eqs, v, Reals]]}, bnpT = Max[bnpT, r[[1]]]; "
        "      If[ListQ[r[[2]]] && bnpRes[eqs, v, r[[2]]] && bnpCovers[r[[2]], v, {p}], bnpN++, "
        "        AppendTo[bnpFail, {eqs, p, r[[2]]}]]]]]], "
        "{k, 30}, {nv, 2, 3}]; True";
    T(src);
    Expr* n = evaluate(parse_expression("bnpN"));
    Expr* t = evaluate(parse_expression("bnpT"));
    printf("  coercive planted sweep: %lld of 60 correct and complete, slowest %.3f s\n",
           (long long)n->data.integer, t->type == EXPR_REAL ? t->data.real : 0.0);
    if (n->data.integer != 60) {
        Expr* f = evaluate(parse_expression("InputForm[bnpFail]"));
        expr_print(f); printf("\n");
        expr_free(f);
    }
    ASSERT(n->type == EXPR_INTEGER && n->data.integer == 60);
    expr_free(n); expr_free(t);
}

/* Unrestricted random systems: many have infinitely many real roots (a
 * variable only inside a Sin) and are declined; whatever is answered must hold
 * its planted root and only true roots, and nothing may take long. */
static void test_planted_wild(void) {
    run("bnpTerm[v_List] := RandomChoice[{"
        "RandomInteger[{1, 3}] Exp[RandomInteger[{-1, 1}]/2 RandomChoice[v]] &, "
        "RandomInteger[{1, 3}] Sin[RandomInteger[{1, 2}] RandomChoice[v] + RandomChoice[v]] &, "
        "RandomInteger[{-2, 2}] RandomChoice[v] RandomChoice[v] &, "
        "RandomInteger[{1, 3}] Tanh[RandomChoice[v]] &, "
        "Log[2 + RandomChoice[v]^2] &, "
        "RandomInteger[{-1, 1}] RandomChoice[v]^3 &, "
        "RandomInteger[{1, 4}] RandomChoice[v] &}][]");
    run("bnpSys[v_List, p_List] := Table[With[{g = Sum[bnpTerm[v], {RandomInteger[{2, 4}]}]}, g == (g /. Thread[v -> p])], {Length[v]}]");
    const char* src =
        "SeedRandom[277]; bnpFail = {}; bnpN = 0; bnpT = 0.;"
        "Do[With[{v = {x, y}}, With[{p = RandomInteger[{-15, 15}, 2]/10}, "
        "  With[{eqs = bnpSys[v, p]}, "
        "    With[{r = AbsoluteTiming[Quiet[NSolve[eqs, v, Reals]]]}, bnpT = Max[bnpT, r[[1]]]; "
        "      If[ListQ[r[[2]]], bnpN++; "
        "        If[!(bnpRes[eqs, v, r[[2]]] && bnpCovers[r[[2]], v, {p}]), AppendTo[bnpFail, {eqs, p}]]]]]]], "
        "{k, 12}]; True";
    T(src);
    Expr* n = evaluate(parse_expression("bnpN"));
    Expr* f = evaluate(parse_expression("Length[bnpFail]"));
    Expr* t = evaluate(parse_expression("bnpT"));
    printf("  wild planted sweep: %lld of 12 answered, %lld wrong, slowest %.3f s\n",
           (long long)n->data.integer, (long long)f->data.integer, t->type == EXPR_REAL ? t->data.real : 0.0);
    ASSERT(f->type == EXPR_INTEGER && f->data.integer == 0);
    ASSERT(t->type == EXPR_REAL && t->data.real < 10.0);
    expr_free(n); expr_free(f); expr_free(t);
}

static void test_timeout_and_leaks(void) {
    T("TimeConstrained[NSolve[{Sin[x] == y, Cos[x] == y}, {x, y}, Reals], 0.01, True] === True");
    assert_eval_eq("1 + 1", "2", 0);
    assert_eval_leak_free("NSolve[{x Exp[x^2] == 2 y, y Exp[y^2] == 2 x}, {x, y}, Reals]");
    assert_eval_leak_free("NSolve[{Sin[x] == y, Sin[y] == x}, {x, y}, Reals]");
    assert_eval_leak_free("NSolve[{E^x == 2, E^x == 3}, {x}, Reals]");
}

int main(void) {
    symtab_init();
    core_init();
    setup();

    TEST(test_issue_277);
    TEST(test_exact_two_variables);
    TEST(test_exact_more_variables);
    TEST(test_overdetermined);
    TEST(test_oracle);
    TEST(test_counts);
    TEST(test_degenerate);
    TEST(test_options);
    TEST(test_declines);
    TEST(test_planted_coercive);
    TEST(test_planted_wild);
    TEST(test_timeout_and_leaks);

    printf("All nsolve_bnp tests passed!\n");
    return 0;
}
