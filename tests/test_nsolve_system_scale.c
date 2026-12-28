/* NSolve on zero-dimensional polynomial systems at scale: the total-degree
 * homotopy route, the eigenvalue route past the old quotient-dimension cap
 * (NSYS_MAX_DIM = 256, removed), completeness of the elimination method, the
 * positive-dimensional slice, and the decline-don't-guess rules.
 *
 * Every check is made in the language and independently of the solver:
 *   - the number of solutions against the Bezout number (no solutions at
 *     infinity) or the known count of the family;
 *   - every residual small, at high precision for WorkingPrecision runs;
 *   - the solutions pairwise distinct (their rounded coordinates differ);
 *   - the Precision of arbitrary-precision answers.
 * The large members of the families (Katsura-9, cyclic-7, ...) are in
 * test_nsolve_system_stress.c, which carries the nightly label.
 *
 * The polyhedral (BKK) engine is checked at two levels: its mixed volume
 * against values from the literature and hand computations (through the C
 * entry point nsph_mixed_volume), and NSolve's answers together with the
 * engine's own record of the run (nsph_last_stats: the bound, the outcome,
 * whether the Li-Wang shift was used).
 */

#include "core.h"
#include "eval.h"
#include "expr.h"
#include "parse.h"
#include "print.h"
#include "symtab.h"
#include "test_utils.h"
#include "nsolve_polyhedral.h"

#define ASSERT_EQ_INT(a, b) ASSERT_MSG((long long)(a) == (long long)(b), "%s = %lld, expected %lld", #a, (long long)(a), (long long)(b))
#include "poly/groebner.h"

#include <stdbool.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

static char* eval_str(const char* input) {
    Expr* p = parse_expression(input);
    ASSERT(p != NULL);
    Expr* e = evaluate(p);
    expr_free(p);
    char* s = expr_to_string(e);
    expr_free(e);
    return s;
}

static void run(const char* input) { free(eval_str(input)); }

static bool lang_true(const char* input) {
    char* s = eval_str(input);
    bool ok = (strcmp(s, "True") == 0);
    if (!ok) fprintf(stderr, "  expected True: %s\n  =>  %.600s\n", input, s);
    free(s);
    return ok;
}
#define ASSERT_TRUE(input) ASSERT_MSG(lang_true(input), "expected True: %s", (input))

/* The benchmark families, as in the literature: Katsura-n (n + 1 unknowns,
 * 2^n solutions), cyclic-n, eco-n (2^(n-2) solutions) and quads-n (n random
 * dense quadrics from a fixed LCG, 2^n solutions). */
static void define_families(void) {
    run("katsura[n_] := Module[{u, vars = Table[Symbol[\"u\" <> ToString[i]], {i, 0, n}]},"
        " u[i_] := If[Abs[i] <= n, vars[[Abs[i] + 1]], 0];"
        " {Join[{Sum[u[i], {i, -n, n}] - 1}, Table[Sum[u[i] u[m - i], {i, -n, n}] - u[m],"
        " {m, 0, n - 1}]], vars}]");
    run("cyclic[n_] := Module[{v = Table[Symbol[\"c\" <> ToString[i]], {i, n}]},"
        " {Append[Table[Sum[Product[v[[Mod[i + j, n] + 1]], {j, 0, k - 1}], {i, 0, n - 1}],"
        " {k, 1, n - 1}], Product[v[[i]], {i, n}] - 1], v}]");
    run("eco[n_] := Module[{v = Table[Symbol[\"e\" <> ToString[i]], {i, n}]},"
        " {Append[Table[(v[[k]] + Sum[v[[i]] v[[i + k]], {i, 1, n - k - 1}]) v[[n]] - k,"
        " {k, 1, n - 1}], Sum[v[[i]], {i, 1, n - 1}] + 1], v}]");
    run("quads[n_] := Module[{v = Table[Symbol[\"q\" <> ToString[i]], {i, n}], s = 1},"
        " {Table[Sum[(Mod[(s = Mod[s*48271 + 11, 2147483647]), 21] - 10) v[[i]] v[[j]],"
        " {i, n}, {j, i, n}] + Sum[(Mod[(s = Mod[s*48271 + 11, 2147483647]), 21] - 10) v[[i]],"
        " {i, n}] + (Mod[(s = Mod[s*48271 + 11, 2147483647]), 21] - 10), {n}], v}]");
    run("distinct[pts_] := Length[Union[Round[10^6 Re[pts]] + I Round[10^6 Im[pts]]]]"
        " == Length[pts]");
    /* complete[{eqs, vars}, count, opts]: exactly `count` solutions, all
     * residuals below 10^-9 relative to the equations' scale, pairwise
     * distinct -- under a time budget, so a regression fails instead of
     * hanging the suite */
    run("complete[{eqs_, vars_}, count_, budget_, opts___] := Module[{r},"
        " r = TimeConstrained[NSolve[Thread[eqs == 0], vars, opts], budget, $TimedOut];"
        " ListQ[r] && Length[r] == count && Max[Abs[eqs /. r]] < 10^-9 &&"
        " distinct[vars /. r]]");
    /* the same at WorkingPrecision -> wp: residuals at 2 wp digits below
     * 10^-(wp - 8), every coordinate at precision wp */
    run("completeWP[{eqs_, vars_}, count_, budget_, wp_, opts___] := Module[{r},"
        " r = TimeConstrained[NSolve[Thread[eqs == 0], vars, WorkingPrecision -> wp, opts],"
        " budget, $TimedOut];"
        " ListQ[r] && Length[r] == count && Max[Abs[N[eqs /. r, 2 wp]]] < 10^-(wp - 8) &&"
        " Min[Precision /@ Flatten[vars /. r]] >= wp - 1 &&"
        " distinct[N[vars /. r]]]");
}

/* Square systems with no solutions at infinity: the homotopy route.  The
 * Bezout number is the exact count. */
static void test_homotopy_route(void) {
    ASSERT_TRUE("complete[katsura[5], 32, 60]");
    ASSERT_TRUE("complete[katsura[6], 64, 60]");
    ASSERT_TRUE("complete[quads[5], 32, 60]");
    ASSERT_TRUE("complete[quads[6], 64, 60]");
    ASSERT_TRUE("complete[quads[4], 16, 60, Method -> \"Homotopy\"]");
    /* WorkingPrecision is honoured: every root refined to 30 digits */
    ASSERT_TRUE("completeWP[katsura[5], 32, 60, 30]");
    ASSERT_TRUE("completeWP[quads[4], 16, 60, 40]");
    /* a closed form through the homotopy: x^2 + y^2 = 5, x y = 2 */
    ASSERT_TRUE("Module[{s = Sort[{x, y} /. NSolve[{x^2 + y^2 == 5, x y == 2}, {x, y}]]},"
                " Max[Abs[s - {{-2, -1}, {-1, -2}, {1, 2}, {2, 1}}]] < 10^-14]");
    /* purely imaginary values carry no rounding-noise real part */
    ASSERT_TRUE("Module[{s = {x, y} /. NSolve[{x^2 + 1 == 0, y - x == 3}, {x, y}]},"
                " Union[Re[s[[All, 1]]]] === {0.}]");
}

/* The two engines agree on the same system. */
static void test_methods_agree(void) {
    ASSERT_TRUE("Module[{e = katsura[4], a, b},"
                " a = NSolve[Thread[e[[1]] == 0], e[[2]], Method -> \"Homotopy\"];"
                " b = NSolve[Thread[e[[1]] == 0], e[[2]], Method -> \"EndomorphismMatrix\"];"
                " Length[a] == Length[b] == 16 &&"
                " Max[Table[Min[Table[Norm[(e[[2]] /. p) - (e[[2]] /. q)], {q, b}]], {p, a}]]"
                " < 10^-10]");
}

/* Structured systems with solutions at infinity: the eigenvalue route. */
static void test_eigen_route(void) {
    ASSERT_TRUE("complete[cyclic[5], 70, 60]");
    ASSERT_TRUE("complete[cyclic[6], 156, 120]");
    ASSERT_TRUE("complete[eco[7], 32, 60]");
    ASSERT_TRUE("complete[eco[8], 64, 120]");
    ASSERT_TRUE("completeWP[cyclic[5], 70, 120, 30]");
}

/* A quotient ring of dimension 343, beyond the removed cap of 256 (which sent
 * such a system to symbolic Solve): every solution, by both routes. */
static void test_past_old_cap(void) {
    run("big = {{x^7 + y z - 1, y^7 + x z - 2, z^7 + x y - 3}, {x, y, z}}");
    ASSERT_TRUE("complete[big, 343, 120, Method -> \"EndomorphismMatrix\"]");
    ASSERT_TRUE("complete[big, 343, 120]");
    ASSERT_TRUE("completeWP[big, 343, 120, 30]");
    ASSERT_TRUE("complete[katsura[8], 256, 120]");
}

/* Multiplicity, real solutions, over-determined and inconsistent systems. */
static void test_special_cases(void) {
    /* a double root (homotopy declines a singular endpoint; the eigenvalue
     * engine counts it twice) */
    ASSERT_TRUE("Module[{r = NSolve[{(x - 1)^2 == 0, y - x == 0}, {x, y}]},"
                " Length[r] == 2 && Max[Abs[({x, y} /. r) - 1]] < 10^-6]");
    /* Reals: exactly the real members of the complex answer */
    ASSERT_TRUE("Module[{e = katsura[5], rr, rc},"
                " rr = NSolve[Thread[e[[1]] == 0], e[[2]], Reals];"
                " rc = NSolve[Thread[e[[1]] == 0], e[[2]]];"
                " Length[rr] == Count[rc, s_ /; Max[Abs[Im[e[[2]] /. s]]] < 10^-8] &&"
                " FreeQ[rr, Complex] && Max[Abs[e[[1]] /. rr]] < 10^-10]");
    /* over-determined, consistent: polished on a squared-up system,
     * verified on all equations */
    ASSERT_TRUE("Module[{r = NSolve[{x^2 + y^2 == 1, x + y == 1, x - y == 1}, {x, y}]},"
                " Length[r] == 1 && Norm[({x, y} /. r[[1]]) - {1, 0}] < 10^-12]");
    /* inconsistent: the unit ideal, proven empty */
    ASSERT_TRUE("NSolve[{x^2 + y^2 == 1, x^2 + y^2 == 2}, {x, y}] === {}");
    ASSERT_TRUE("NSolve[{x y == 1, x + y == 1, x - y == 3}, {x, y}] === {}");
}

/* Method -> "Symbolic" (elimination): the back-substitution used to drop
 * solutions whose machine-precision values failed the residual test --
 * quads-5 returned 16 of its 32 and quads-4 14 of 16.  A pass short of the
 * Lex staircase count is redone at higher precision, each tuple is polished
 * on the original system, and an incomplete pass declines instead of
 * returning a subset. */
static void test_elimination_complete(void) {
    ASSERT_TRUE("complete[quads[4], 16, 60, Method -> \"Symbolic\"]");
    ASSERT_TRUE("complete[quads[5], 32, 60, Method -> \"Symbolic\"]");
    ASSERT_TRUE("complete[katsura[4], 16, 60, Method -> \"Symbolic\"]");
}

/* Positive-dimensional systems: NSolve::infsolns and witness points on a
 * random slice a . x == 1 (the reference's behaviour), instead of
 * Solve::nsdim. */
static void test_positive_dimensional(void) {
    /* cyclic-4: a curve of degree 4 -- four witness points, each on the
     * variety, whatever the seed */
    ASSERT_TRUE("Check[NSolve[Thread[cyclic[4][[1]] == 0], cyclic[4][[2]]], \"msg\","
                " NSolve::infsolns] === \"msg\"");
    ASSERT_TRUE("Module[{r = Quiet[NSolve[Thread[cyclic[4][[1]] == 0], cyclic[4][[2]]],"
                " NSolve::infsolns]}, Length[r] == 4 && Max[Abs[cyclic[4][[1]] /. r]] < 10^-10]");
    ASSERT_TRUE("Module[{r = Quiet[NSolve[Thread[cyclic[4][[1]] == 0], cyclic[4][[2]],"
                " RandomSeeding -> 7], NSolve::infsolns]},"
                " Length[r] == 4 && Max[Abs[cyclic[4][[1]] /. r]] < 10^-10]");
    /* a circle: two witness points */
    ASSERT_TRUE("Module[{r = Quiet[NSolve[x^2 + y^2 == 1, {x, y}], NSolve::infsolns]},"
                " Length[r] == 2 && Max[Abs[(x^2 + y^2 - 1) /. r]] < 10^-12]");
    /* Quiet suppresses it */
    ASSERT_TRUE("Check[Quiet[NSolve[x^2 + y^2 == 1, {x, y}]], \"msg\"] =!= \"msg\"");
}

/* Decline, don't guess: a Solve result N cannot make numeric is not an
 * answer, but a parameter is (the reference returns Root objects in a). */
static void test_symbolic_parameters_kept(void) {
    ASSERT_TRUE("Module[{r = NSolve[x^5 + a x + 1 == 0, x]},"
                " ListQ[r] && Length[r] == 5 && !FreeQ[r, a]]");
}


/* ---- polyhedral homotopy ------------------------------------------------ */

/* The mixed volume of the polynomials `polys` (a list in the language) in
 * `vars`, through nsph_mixed_volume, with the origin added to every support
 * when `augment`. */
static int64_t mixed_volume(const char* polys, const char* vars, int augment) {
    char buf[512];
    snprintf(buf, sizeof buf, "Expand[%s]", polys);         /* GBPoly wants expanded input */
    Expr* P = parse_expression(buf);
    Expr* Pe = evaluate(P); expr_free(P);
    Expr* V = parse_expression(vars);
    Expr* Ve = evaluate(V); expr_free(V);
    int n = (int)Ve->data.function.arg_count;
    ASSERT((int)Pe->data.function.arg_count == n);
    GBPoly** F = (GBPoly**)malloc(sizeof(GBPoly*) * (size_t)n);
    for (int i = 0; i < n; i++) {
        F[i] = gb_from_expr(Pe->data.function.args[i], Ve->data.function.args, n,
                            GB_ORDER_GREVLEX, 0, NULL);
        ASSERT(F[i] != NULL);
    }
    int64_t mv = nsph_mixed_volume(F, n, augment, 12345u);
    /* a different lifting gives the same volume */
    int64_t mv2 = nsph_mixed_volume(F, n, augment, 987654321u);
    ASSERT_MSG(mv == mv2, "mixed volume depends on the lifting: %lld vs %lld",
               (long long)mv, (long long)mv2);
    for (int i = 0; i < n; i++) gb_poly_free(F[i]);
    free(F);
    expr_free(Pe); expr_free(Ve);
    return mv;
}

static void test_mixed_volume(void) {
    /* hand computations */
    ASSERT_EQ_INT(mixed_volume("{x + y - 1, x - y - 2}", "{x, y}", 0), 1);
    /* a binomial system: |det {{3, 2}, {1, 4}}| */
    ASSERT_EQ_INT(mixed_volume("{x^3 y^2 - 1, x y^4 - 2}", "{x, y}", 0), 10);
    /* dense quadric and x y + 1: the Bezout number 4 */
    ASSERT_EQ_INT(mixed_volume("{x^2 + y^2 + x + y + 1, x y + 1}", "{x, y}", 0), 4);
    /* no constant terms: in the torus, the width 2 of P1 across the
     * segment P2 = [(1,0), (1,1)]; with the origin added, area(P1 + P2) -
     * area(P1) - area(P2) = 13/2 - 2 - 1/2 */
    ASSERT_EQ_INT(mixed_volume("{x^2 + y^2 + x + y, x y + x}", "{x, y}", 0), 2);
    ASSERT_EQ_INT(mixed_volume("{x^2 + y^2 + x + y, x y + x}", "{x, y}", 1), 4);
    /* x y - 1, x^2 y - x - 1: area(P1 + P2) - area(P2) = 3/2 - 1/2 */
    ASSERT_EQ_INT(mixed_volume("{x y - 1, x^2 y - x - 1}", "{x, y}", 0), 1);
    /* parallel segments: 0 */
    ASSERT_EQ_INT(mixed_volume("{x y - 1, 2 x y - 2}", "{x, y}", 0), 0);
    /* the literature: cyclic-n 70 / 156, eco-n 2^(n-2), Katsura-n 2^n */
    ASSERT_EQ_INT(mixed_volume("cyclic[5][[1]]", "cyclic[5][[2]]", 0), 70);
    ASSERT_EQ_INT(mixed_volume("cyclic[6][[1]]", "cyclic[6][[2]]", 0), 156);
    ASSERT_EQ_INT(mixed_volume("eco[6][[1]]", "eco[6][[2]]", 0), 16);
    ASSERT_EQ_INT(mixed_volume("eco[8][[1]]", "eco[8][[2]]", 0), 64);
    ASSERT_EQ_INT(mixed_volume("katsura[4][[1]]", "katsura[4][[2]]", 1), 16);
}

static NsphStats last_stats(void) { NsphStats s; nsph_last_stats(&s); return s; }

/* Systems with solutions at infinity go to the polyhedral engine, which
 * proves its answer complete by count: MV distinct verified roots. */
static void test_polyhedral_route(void) {
    ASSERT_TRUE("complete[eco[8], 64, 60]");
    NsphStats s = last_stats();
    ASSERT_EQ_INT(s.outcome, NSPH_COMPLETE);
    ASSERT_EQ_INT(s.mixed_volume, 64);
    ASSERT_EQ_INT(s.affine, 0);            /* every eco polynomial has a constant */
    ASSERT_TRUE("complete[cyclic[5], 70, 60]");
    s = last_stats();
    ASSERT_EQ_INT(s.outcome, NSPH_COMPLETE);
    ASSERT_EQ_INT(s.affine, 0);            /* c1 ... c5 = 1 excludes zero coordinates */
    /* a binomial system: the start system is the system */
    ASSERT_TRUE("complete[{{x^3 y^2 - 1, x y^4 - 2}, {x, y}}, 10, 60]");
    ASSERT_EQ_INT(last_stats().outcome, NSPH_COMPLETE);
    /* WorkingPrecision: the roots refined to 30 digits */
    ASSERT_TRUE("completeWP[eco[6], 16, 60, 30]");
    ASSERT_EQ_INT(last_stats().outcome, NSPH_COMPLETE);
    /* a sparse system below its Bezout number 5 4 4 = 80; the eigenvalue
     * engine agrees on the count */
    ASSERT_TRUE("complete[{{x^3 y z - 2, y^3 x - z - 1, z^3 y - x + 3}, {x, y, z}}, 32, 60]");
    ASSERT_EQ_INT(last_stats().outcome, NSPH_COMPLETE);
    ASSERT_EQ_INT(last_stats().mixed_volume, 32);
    ASSERT_TRUE("complete[{{x^3 y z - 2, y^3 x - z - 1, z^3 y - x + 3}, {x, y, z}}, 32, 60,"
                " Method -> \"EndomorphismMatrix\"]");
    /* ... and a product of a binomial with a linear factor */
    ASSERT_TRUE("complete[{{(x^3 y^2 - 1) (x - 2), x y^4 - 2}, {x, y}}, 14, 60]");
    ASSERT_EQ_INT(last_stats().outcome, NSPH_COMPLETE);
    /* Reals keeps exactly the real members */
    ASSERT_TRUE("Module[{rr = NSolve[Thread[eco[7][[1]] == 0], eco[7][[2]], Reals],"
                " rc = NSolve[Thread[eco[7][[1]] == 0], eco[7][[2]]]},"
                " Length[rr] == Count[rc, s_ /; Max[Abs[Im[eco[7][[2]] /. s]]] < 10^-8] &&"
                " FreeQ[rr, Complex]]");
}

/* Roots with zero coordinates: no polynomial has a constant term and x = 0
 * is not excluded, so the bound needs the Li-Wang shift (origin added to
 * every support, target coefficient 0) and the endpoints in C^n count.
 * x (y^2 - 1 + x^2 y) = 0, y (x^2 - 1) = 0: the origin and x = +-1 with
 * y^2 + y - 1 = 0, five simple roots. */
static void test_polyhedral_zero_coordinates(void) {
    run("zc = {{x y^2 - x + x^3 y, x^2 y - y}, {x, y}}");
    ASSERT_TRUE("complete[zc, 5, 60]");
    NsphStats s = last_stats();
    ASSERT_EQ_INT(s.affine, 1);
    ASSERT_EQ_INT(s.outcome, NSPH_COMPLETE);
    ASSERT_TRUE("MemberQ[Round[10^8 {x, y} /. NSolve[Thread[zc[[1]] == 0], zc[[2]]]], {0, 0}]");
    ASSERT_TRUE("Sort[Round[10^6 Select[{x, y} /. NSolve[Thread[zc[[1]] == 0], zc[[2]]],"
                " #[[1]] != 0 &]]] == Sort[Round[10^6 N[Flatten[Table[{s, t},"
                " {s, {-1, 1}}, {t, (-1 + {-1, 1} Sqrt[5])/2}], 1]]]]");
}

/* A deficient system -- mixed volume above the root count -- is never
 * answered by the polyhedral engine: the shortfall goes to the certified
 * Groebner engine.  x y = 1 and x^2 y - x - 1 = 0 (i.e. x - x - 1 = 0) has
 * no solution though MV = 1; (x - 1)^2 y = 0, x y = 1 has the double root
 * (1, 1), reported twice. */
static void test_polyhedral_fallback(void) {
    ASSERT_TRUE("NSolve[{x y == 1, x^2 y - x - 1 == 0}, {x, y}] === {}");
    NsphStats s = last_stats();
    ASSERT_EQ_INT(s.mixed_volume, 1);
    ASSERT_EQ_INT(s.outcome, NSPH_SHORT);
    ASSERT_TRUE("Module[{r = NSolve[{x y == 1, (x - 1)^2 y == 0}, {x, y}]},"
                " Length[r] == 2 && Max[Abs[({x, y} /. r) - 1]] < 10^-6]");
    ASSERT_EQ_INT(last_stats().outcome, NSPH_SHORT);
    /* MV = 0 with a curve of solutions: no conclusion from the bound */
    ASSERT_TRUE("Check[NSolve[{x y == 1, 2 x y == 2}, {x, y}], \"msg\", NSolve::infsolns]"
                " === \"msg\"");
    ASSERT_EQ_INT(last_stats().outcome, NSPH_ZERO_BOUND);
}

/* TimeConstrained stops the engines cleanly. */
static void test_time_constrained(void) {
    ASSERT_TRUE("TimeConstrained[NSolve[Thread[cyclic[7][[1]] == 0], cyclic[7][[2]],"
                " Method -> \"EndomorphismMatrix\"], 0.3, $TimedOut] === $TimedOut");
    /* the polyhedral engine, in its cell enumeration and in its tracking */
    ASSERT_TRUE("TimeConstrained[NSolve[Thread[eco[12][[1]] == 0], eco[12][[2]]],"
                " 0.2, $TimedOut] === $TimedOut");
    ASSERT_TRUE("TimeConstrained[NSolve[Thread[cyclic[7][[1]] == 0], cyclic[7][[2]]],"
                " 0.1, $TimedOut] === $TimedOut");
    /* and the session goes on */
    ASSERT_TRUE("complete[katsura[3], 8, 60]");
}

static void test_memory_loop(void) {
    for (int i = 0; i < 5; i++) {
        run("NSolve[Thread[katsura[4][[1]] == 0], katsura[4][[2]]]");
        run("NSolve[Thread[katsura[3][[1]] == 0], katsura[3][[2]], WorkingPrecision -> 30]");
        run("NSolve[Thread[cyclic[5][[1]] == 0], cyclic[5][[2]]]");
        run("Quiet[NSolve[Thread[cyclic[4][[1]] == 0], cyclic[4][[2]]]]");
        run("NSolve[Thread[quads[4][[1]] == 0], quads[4][[2]], Method -> \"Symbolic\"]");
        run("NSolve[{x^2 + y^2 == 1, x + y == 1, x - y == 1}, {x, y}]");
        run("NSolve[{(x - 1)^2 == 0, y - x == 0}, {x, y}]");
        run("NSolve[Thread[eco[6][[1]] == 0], eco[6][[2]]]");
        run("NSolve[{x y == 1, x^2 y - x - 1 == 0}, {x, y}]");
        run("NSolve[{x y^2 - x + x^3 y == 0, x^2 y - y == 0}, {x, y}, WorkingPrecision -> 25]");
    }
}

int main(void) {
    symtab_init();
    core_init();
    define_families();

    TEST(test_homotopy_route);
    TEST(test_methods_agree);
    TEST(test_eigen_route);
    TEST(test_past_old_cap);
    TEST(test_special_cases);
    TEST(test_elimination_complete);
    TEST(test_positive_dimensional);
    TEST(test_symbolic_parameters_kept);
    TEST(test_mixed_volume);
    TEST(test_polyhedral_route);
    TEST(test_polyhedral_zero_coordinates);
    TEST(test_polyhedral_fallback);
    TEST(test_time_constrained);
    TEST(test_memory_loop);

    printf("All nsolve_system_scale_tests passed.\n");
    return 0;
}
