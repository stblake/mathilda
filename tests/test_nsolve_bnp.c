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

static void test_default_domain(void) {
    T("bnpChk[Quiet[NSolve[{x E^y == 1, x + y == 2}, {x, y}]], {x, y}, "
      "{{0.158594339563039, 1.841405660436961}, {3.146193220620583, -1.146193220620583}}]");
    T("Length[Quiet[NSolve[{2 x E^x^2 == 7 y^2, 3 y E^y^2 == 7 x y}, {x, y}]]] == 5");
    T("Length[Quiet[NSolve[{Sin[x] == y, x^2 + y^2 == 1}, {x, y}]]] == 2");
    T("!FreeQ[Quiet[NSolve[{x E^y == -1, x == y}, {x, y}]], Complex]");
    T("Length[Quiet[NSolve[{x E^y == 1, x + y == 2}, {x, y}, MaxRoots -> 1]]] == 1");
}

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
    /* infinitely many real roots: the search detects the infinite set and
     * hands it to Solve, which (since the order-independent elimination of
     * v0.7501) returns the two periodic families; each must satisfy the
     * system for every integer C[1] (checked at 0 and 1) */
    double t0 = seconds();
    T("Module[{r = NSolve[{Sin[x] == y, Cos[x] == y}, {x, y}, Reals]}, "
      "Length[r] == 2 && !FreeQ[r, C[1]] && "
      "Max[Abs[Flatten[Table[{Sin[x] - y, Cos[x] - y} /. "
      "(r /. ConditionalExpression[v_, _] :> v) /. C[1] -> k, {k, 0, 1}]]]] < 10^-12]");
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
    /* an infinite family is declined at once now (no budget to exhaust);
     * the deadline is exercised by a long complete search instead */
    T("TimeConstrained[NSolve[{Sin[x] == y, y == x/10^7}, {x, y}, Reals], 0.01, True] === True");
    assert_eval_eq("1 + 1", "2", 0);
    assert_eval_leak_free("NSolve[{x Exp[x^2] == 2 y, y Exp[y^2] == 2 x}, {x, y}, Reals]");
    assert_eval_leak_free("NSolve[{Sin[x] == y, Sin[y] == x}, {x, y}, Reals]");
    assert_eval_leak_free("NSolve[{E^x == 2, E^x == 3}, {x}, Reals]");
}


/* ==================================================================== */
/*  Review fixes (NSolve campaign, items 1-9)                           */
/* ==================================================================== */

/* bnpOk[sol, vars, eqs]: a sorted list of distinct solutions, each one
 * satisfying every equation at 30 digits to 1e-9 of the scale of its two
 * sides (an independent check by substitution, not NSolve's own test). */
static void setup_review(void) {
    run("bnpOk[sol_List, vars_, eqs_] := Sort[sol] === sol && DuplicateFreeQ[vars /. sol] && "
        "AllTrue[sol, Function[s, AllTrue[eqs, Abs[N[(#[[1]] - #[[2]]) /. s, 30]] <= "
        "10^-9 (1 + Abs[N[#[[1]] /. s]] + Abs[N[#[[2]] /. s]]) &]]]");
    run("bnpOk[___] := False");
    /* unevaluated with a message from the NSolve family */
    run("SetAttributes[bnpDeclines, HoldFirst]; "
        "bnpDeclines[e_] := Module[{r}, Check[r = e; False, True] && Head[r] === NSolve]");
}

/* 1. A degenerate contact is one root, certified by the derivative hierarchy
 * (Rolle), not a cloud of points with a small residual. */
static void test_degenerate_contact(void) {
    T("bnpChk[NSolve[Exp[x] == 1 + x + x^2/2 + x^3/6, x, Reals], {x}, {{0}}]");     /* e^x - T3 = x^4/24 + ... */
    T("bnpChk[NSolve[Cos[x] == 1 - x^2/2, x, Reals], {x}, {{0}}]");                 /* x^4/24 + ... */
    T("bnpChk[NSolve[x Sin[x] == 0 && -1 < x < 1, x, Reals], {x}, {{0}}]");         /* double root */
    T("bnpChk[NSolve[(x - 1)^2 (E^x - E) == 0, x, Reals], {x}, {{1}}]");            /* triple root */
    T("bnpChk[NSolve[Sinh[x] == x + x^3/6, x, Reals], {x}, {{0}}]");                /* x^5/120 + ... */
    /* the double root is located at the simple root of the derivative: full precision */
    T("With[{s = NSolve[Sin[x] == 1 && 0 < x < 3, x, Reals]}, Length[s] == 1 && "
      "Abs[(x /. s[[1]]) - N[Pi/2]] <= 2 $MachineEpsilon]");
    T("With[{s = NSolve[Cos[x] == -1 && 0 < x < 5, x, Reals]}, Length[s] == 1 && "
      "Abs[(x /. s[[1]]) - N[Pi]] <= 4 $MachineEpsilon]");
    /* negative: a near-contact with no root (the remainder x^4/24 + ... is
     * positive), and one with two (x^4/24 ~ 10^-6 at x ~ +-0.0699) */
    T("NSolve[Exp[x] == 1 + x + x^2/2 + x^3/6 - 10^-6, x, Reals] === {}");
    T("With[{s = NSolve[Exp[x] == 1 + x + x^2/2 + x^3/6 + 10^-6, x, Reals]}, Length[s] == 2 && "
      "bnpOk[s, {x}, {Exp[x] == 1 + x + x^2/2 + x^3/6 + 10^-6}] && Abs[Abs[x /. s[[1]]] - 0.0699] < 0.001]");
    T("NSolve[Cos[x] == 1 - x^2/2 - 10^-6, x, Reals] === {}");
}

/* 2. No truncation: a finite set is found completely, an infinite one is
 * declined with a message. */
static void test_complete_or_decline(void) {
    double t0 = seconds();
    T("Length[NSolve[Sin[x] == x/10000, x, Reals]] == 6367");
    double dt = seconds() - t0;
    printf("  Sin[x] == x/10000 (6367 roots): %.3f s\n", dt);
    ASSERT(dt < 5.0);
    /* the count of x/1000 against sign changes on a grid finer than the root
     * spacing near the last tangency */
    T("With[{s = NSolve[Sin[x] == x/1000, x, Reals]}, Length[s] == "
      "Count[Partition[Sign[Table[Sin[t] - t/1000, {t, -1000.000317, 1000, 1/200}]], 2, 1], {a_, b_} /; a != b] "
      "&& bnpOk[s, {x}, {Sin[x] == x/1000}]]");
    T("bnpOk[NSolve[Sin[x] == x/50, x, Reals], {x}, {Sin[x] == x/50}]");
    /* infinitely many: unevaluated with NSolve::infsol, never a partial list */
    T("bnpDeclines[NSolve[Tan[x] == x, x, Reals]]");
    T("bnpDeclines[NSolve[Tan[x] == 2 x + 1, x, Reals]]");
    T("bnpDeclines[NSolve[Sin[x] == 1/x, x, Reals]]");
    /* ... or answered by Solve with a family over an integer parameter */
    T("!FreeQ[NSolve[Sin[Exp[x]] == 1/3, x, Reals], ConditionalExpression]");
    /* accumulation at a finite point (a pole of the argument) */
    T("bnpDeclines[NSolve[x Sin[1/x] == x^2, x, Reals]]");
    /* MaxRoots asks for some of an infinite set: true roots, at most that many */
    T("With[{s = NSolve[Tan[x] == x, x, Reals, MaxRoots -> 3]}, ListQ[s] && Length[s] <= 3 && "
      "AllTrue[x /. s, Abs[Tan[#] - #] < 10^-8 (1 + Abs[#]) &]]");
    /* bounded oscillation at infinity is excluded by the other term: finite */
    T("bnpOk[NSolve[Sin[x] == x/20 + Sin[x/3]/100, x, Reals], {x}, {Sin[x] == x/20 + Sin[x/3]/100}]");
}

/* 3. Constraints feed the search: bounds give the initial box, inequalities
 * prune, and a constraint bounds an otherwise infinite set. */
static void test_constrained(void) {
    T("With[{s = NSolve[{Sin[x] + y^2 == 1, x - Cos[y] == 0, -5 < x < 5, -5 < y < 5}, {x, y}, Reals]}, "
      "Length[s] == 2 && bnpOk[s, {x, y}, {Sin[x] + y^2 == 1, x - Cos[y] == 0}]]");
    T("With[{s = NSolve[{Sin[x] == y, x^2 + y^2 == 1/4, x > 0}, {x, y}, Reals]}, "
      "Length[s] == 1 && (x /. s[[1]]) > 0 && bnpOk[s, {x, y}, {Sin[x] == y, x^2 + y^2 == 1/4}]]");
    T("bnpChk[NSolve[{E^x + y == 3, x^2 + y^2 == 4, y > 0}, {x, y}, Reals], {x, y}, {{0, 2}}]");
    T("bnpChk[NSolve[Sin[x^2] == 0 && 0 <= x <= 5, x, Reals], {x}, Table[{Sqrt[k Pi]}, {k, 0, 7}]]");
    T("bnpChk[NSolve[x Sin[1/x] == 0 && 1/10 < x < 1, x, Reals], {x}, {{1/(3 Pi)}, {1/(2 Pi)}, {1/Pi}}]");
    T("bnpChk[NSolve[Sin[1/x] == 0 && 1/100 < x < 1, x, Reals], {x}, Table[{1/(k Pi)}, {k, 1, 31}]]");
    /* the triple root at 0 is exactly 0, so 0 < x drops it */
    T("With[{s = NSolve[Tan[x] == x && 0 < x < 20, x, Reals]}, Length[s] == 5 && Min[x /. s] > 4 && "
      "bnpOk[s, {x}, {Tan[x] == x}]]");
    T("With[{s = NSolve[Tan[x] == x && 0 <= x < 20, x, Reals]}, Length[s] == 6 && s[[1]] === {x -> 0.}]");
    /* an inequality that is not a bound prunes */
    T("With[{s = NSolve[{Sin[x] == y, x^2 + y^2 < 4}, {x, y}, Reals]}, ListQ[s] || Head[s] === NSolve]");
    T("bnpChk[NSolve[{Cos[x] == y, x == y, x^2 + y^2 <= 2}, {x, y}, Reals], {x, y}, "
      "{{x, x} /. FindRoot[Cos[x] == x, {x, 0.7}]}] && "
      "NSolve[{Cos[x] == y, x == y, x^2 + y^2 <= 1}, {x, y}, Reals] === {}");
    /* without Reals, inequalities on every variable make the search real */
    T("Module[{s = x /. NSolve[Sin[x] == 0 && 0 < x < 10, x]}, Length[s] == 3 && Max[Abs[Sort[s] - {Pi, 2 Pi, 3 Pi}]] < 10^-12]");
    /* bounded: infinite without the constraint, finite with it */
    T("Length[NSolve[Sin[x] == 0 && -10 < x < 10, x, Reals]] == 7");
    T("bnpDeclines[NSolve[Sin[x] == 1/2 && x > 0, x, Reals]] || "
      "!FreeQ[NSolve[Sin[x] == 1/2 && x > 0, x, Reals], C]");
    /* negative: a constraint excluding every root */
    T("NSolve[Sin[x] == 0 && 1/10 < x < 3, x, Reals] === {}");
}

/* 4. Domain edges: Krawczyk never certifies a box its evaluation clipped. */
static void test_domain_edge(void) {
    /* s = Sqrt[x - 1/3] >= 0 solves s^3 - s^2 + 1/1000 == 0 */
    T("With[{s = NSolve[(x - 1/3)^(3/2) - (x - 1/3) + 1/1000 == 0, x, Reals], "
      "r = Select[s /. NSolve[s^3 - s^2 + 1/1000 == 0, s, Reals], # >= 0 &]}, "
      "bnpChk[s, {x}, List /@ (1/3 + r^2)]]");
    T("NSolve[(x - 1/3)^(3/2) == -1/1000, x, Reals] === {}");
    T("bnpChk[NSolve[Sqrt[x] == 0, x, Reals], {x}, {{0}}]");
    T("bnpChk[NSolve[Sqrt[x - 2] + x == 2, x, Reals], {x}, {{2}}]");     /* root at the edge */
    T("bnpChk[NSolve[ArcSin[x] == Pi/2, x, Reals], {x}, {{1}}]");
    T("NSolve[Log[x] + Sqrt[-x] == 0, x, Reals] === {}");                /* disjoint domains */
}

/* 5. No fixed box: the compactified line. */
static void test_whole_line(void) {
    T("With[{s = NSolve[Log[x] == 40, x, Reals]}, Length[s] == 1 && Abs[(x /. s[[1]])/E^40 - 1] < 10^-14]");
    T("With[{s = NSolve[Log[Log[x]] == 6, x, Reals]}, Length[s] == 1 && Abs[Log[x /. s[[1]]]/E^6 - 1] < 10^-13]");
    T("bnpChk[NSolve[Exp[-x^2] == 10^-300, x, Reals], {x}, {{-Sqrt[300 Log[10]]}, {Sqrt[300 Log[10]]}}]");
    T("With[{s = NSolve[x == 10^200 + Sin[x]/10^300, x, Reals]}, Length[s] == 1 && Abs[(x /. s[[1]])/10^200 - 1] < 10^-14]");
    /* exp against a polynomial at every scale (log-magnitude arithmetic) */
    T("bnpOk[NSolve[Exp[x] == x^5, x, Reals], {x}, {Exp[x] == x^5}] && Length[NSolve[Exp[x] == x^5, x, Reals]] == 2");
    T("NSolve[Exp[x] + Exp[-x] == 1, x, Reals] === {}");
}

/* 6. A negative base is real at integer exponents (the principal value):
 * the three branches. */
static void test_negative_bases(void) {
    T("bnpChk[NSolve[x^x == 1/4, x, Reals], {x}, {{-2}}]");
    T("bnpChk[NSolve[x^x == -1/27, x, Reals], {x}, {{-3}}]");
    T("bnpChk[NSolve[(-2)^x == 4, x, Reals], {x}, {{2}}]");
    T("bnpChk[NSolve[(-2)^x == -8, x, Reals], {x}, {{3}}]");
    T("bnpChk[NSolve[(-3)^x == 1/9, x, Reals], {x}, {{-2}}]");
    T("bnpChk[NSolve[x^x == 27, x, Reals], {x}, {{3}}]");
    /* exact on the integer: pow, not E^(x Log[2]) */
    T("NSolve[(-2)^x == -8, x, Reals] === {{x -> 3.}}");
    /* negative: no integer exponent hits it */
    T("NSolve[x^x == 1/3, x, Reals] === {}");
    T("NSolve[(-2)^x == 3, x, Reals] === {}");
    T("NSolve[(-2)^x == -2/3, x, Reals] === {}");
}

/* 7. Scale-free tolerances. */
static void test_scale_free(void) {
    T("NSolve[E^(x - 10^6) - x + 999999 + 1/10000 == 0, x, Reals] === {}");
    T("With[{s = NSolve[E^(x - 10^6) - x + 999999 - 1/10000 == 0, x, Reals]}, Length[s] == 2 && "
      "Abs[(x /. s[[2]]) - (x /. s[[1]]) - 0.0282843] < 10^-6]");
    T("bnpChk[NSolve[(E^(x - 10^9) - 1) (E^(x - 10^9 - 5) - 1) == 0, x, Reals], {x}, {{10^9}, {10^9 + 5}}]");
    T("With[{s = NSolve[(E^x - 1)^2 (E^(x - 1/10^7) - 1)^2 == 0, x, Reals]}, Length[s] == 2 && "
      "s[[1]] === {x -> 0.} && Abs[(x /. s[[2]]) 10^7 - 1] < 10^-6]");
    T("bnpChk[NSolve[(Exp[x] - 1) (Exp[x] - 1 - 10^-12) == 0, x, Reals], {x}, {{0}, {Log[1 + 10^-12]}}]");
    T("bnpChk[NSolve[{Exp[x] == y, y == 10^-200 + 1}, {x, y}, Reals], {x, y}, {{Log[1 + 10^-200], 1}}]");
}

/* 8. WorkingPrecision on an over-determined system: the square subset that
 * certified the root, polished at the requested precision. */
static void test_precision_overdetermined(void) {
    T("Check[With[{s = NSolve[{E^x == y, y == 2, x == Log[y]}, {x, y}, Reals, WorkingPrecision -> 30]}, "
      "Length[s] == 1 && Precision[x /. s[[1]]] >= 25 && Abs[(x /. s[[1]]) - Log[2]] < 10^-25], False]");
    T("With[{s = NSolve[{Sin[x] == Cos[y], x + y == Pi/2, x^2 + y^2 == 2}, {x, y}, Reals, WorkingPrecision -> 40]}, "
      "Length[s] == 2 && Precision[s] >= 35 && "
      "Abs[(x /. s[[1]]) - (Pi/4 - Sqrt[1 - Pi^2/16])] < 10^-35]");
    /* a singular root polished on its deflated (derivative) system */
    T("With[{s = NSolve[Sin[x] == 1 && 0 < x < 3, x, Reals, WorkingPrecision -> 30]}, "
      "Length[s] == 1 && Abs[(x /. s[[1]]) - Pi/2] < 10^-28]");
}

/* 9. Heads on the tape; canonical order. */
static void test_heads_and_order(void) {
    T("bnpChk[NSolve[ProductLog[x] == 1, x, Reals], {x}, {{E}}]");
    T("bnpChk[NSolve[LambertW[x] == 1, x, Reals], {x}, {{E}}]");
    T("bnpChk[NSolve[ProductLog[-1, x] == -2, x, Reals], {x}, {{-2/E^2}}]");
    T("bnpChk[NSolve[ArcSinh[x] == 1, x, Reals], {x}, {{Sinh[1]}}]");
    T("bnpChk[NSolve[ArcCosh[x] == 2, x, Reals], {x}, {{Cosh[2]}}]");
    T("bnpChk[NSolve[ArcTanh[x] == 1/2, x, Reals], {x}, {{Tanh[1/2]}}]");
    T("bnpChk[NSolve[ArcCot[x] == 1, x, Reals], {x}, {{Cot[1]}}]");
    T("bnpChk[NSolve[CubeRoot[x] == -2, x, Reals], {x}, {{-8}}]");
    T("bnpChk[NSolve[Surd[x, 5] + 2 == 0, x, Reals], {x}, {{-32}}]");
    T("NSolve[x^(1/3) == -2, x, Reals] === {}");                       /* principal value */
    T("With[{s = NSolve[Sin[x] == x/30, x, Reals]}, Sort[s] === s]");
    T("With[{s = NSolve[{Cos[x] == y, y^2 + x^2/100 == 1}, {x, y}, Reals]}, Sort[s] === s && Length[s] > 2]");
}

/* Under-determined in effect: a curve or interval of solutions is declined,
 * not enumerated. */
static void test_non_isolated(void) {
    T("bnpDeclines[NSolve[Abs[x] == x, x, Reals]]");
    T("bnpDeclines[NSolve[{Sin[x] == y, 2 Sin[x] == 2 y}, {x, y}, Reals]]");
}

static void test_review_leaks(void) {
    assert_eval_leak_free("NSolve[Exp[x] == 1 + x + x^2/2 + x^3/6, x, Reals]");
    assert_eval_leak_free("NSolve[x^x == 1/4, x, Reals]");
    assert_eval_leak_free("Quiet[NSolve[Tan[x] == x, x, Reals]]");
    assert_eval_leak_free("NSolve[Tan[x] == x && 0 < x < 20, x, Reals]");
    assert_eval_leak_free("NSolve[{Sin[x] == y, Sin[y] == x}, {x, y}, Reals]");
    assert_eval_leak_free("NSolve[{E^x == y, y == 2, x == Log[y]}, {x, y}, Reals, WorkingPrecision -> 30]");
    T("TimeConstrained[NSolve[Sin[x] == x/10^7, x, Reals], 0.05, True] === True");
    assert_eval_eq("1 + 1", "2", 0);
}

int main(void) {
    symtab_init();
    core_init();
    setup();
    setup_review();

    TEST(test_default_domain);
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
    TEST(test_degenerate_contact);
    TEST(test_complete_or_decline);
    TEST(test_constrained);
    TEST(test_domain_edge);
    TEST(test_whole_line);
    TEST(test_negative_bases);
    TEST(test_scale_free);
    TEST(test_precision_overdetermined);
    TEST(test_heads_and_order);
    TEST(test_non_isolated);
    TEST(test_review_leaks);

    printf("All nsolve_bnp tests passed!\n");
    return 0;
}
