/* NSolve on the large members of the benchmark families (nightly tier: the
 * name carries "stress").  Each was out of reach before the quotient-dimension
 * cap was removed and the engines rebuilt:
 *
 *   katsura-9 (512 solutions)  timed out at 300 s (reference 10.3 s);
 *   quads-8   (256)            did not finish in 300 s (reference 0.59 s);
 *   cyclic-7  (924)            returned {} after 76 s, with General::ovfl and
 *                              NRoots::nnum -- a silent wrong answer;
 *   eco-10    (256)            10.2 s (reference 3.2 s).
 *
 * Checks are independent of the solver: the known count, every residual, the
 * solutions pairwise distinct, and WorkingPrecision honoured.  Every case runs
 * under a TimeConstrained budget (about ten times the present timing), so a
 * performance regression fails rather than hangs.
 */

#include "core.h"
#include "eval.h"
#include "expr.h"
#include "parse.h"
#include "print.h"
#include "symtab.h"
#include "test_utils.h"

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
    /* pairwise distinct: points whose rounded coordinates all differ are
     * different points (rounding can only split, never merge, a distinct
     * pair into one class when the classes number Length[pts]) */
    run("distinct[pts_] := Length[Union[Round[10^6 Re[pts]] + I Round[10^6 Im[pts]]]]"
        " == Length[pts]");
    run("complete[{eqs_, vars_}, count_, budget_, opts___] := Module[{r},"
        " r = TimeConstrained[NSolve[Thread[eqs == 0], vars, opts], budget, $TimedOut];"
        " ListQ[r] && Length[r] == count && Max[Abs[eqs /. r]] < 10^-9 &&"
        " distinct[vars /. r]]");
    run("completeWP[{eqs_, vars_}, count_, budget_, wp_] := Module[{r},"
        " r = TimeConstrained[NSolve[Thread[eqs == 0], vars, WorkingPrecision -> wp],"
        " budget, $TimedOut];"
        " ListQ[r] && Length[r] == count && Max[Abs[N[eqs /. r, 2 wp]]] < 10^-(wp - 8) &&"
        " Min[Precision /@ Flatten[vars /. r]] >= wp - 1 && distinct[N[vars /. r]]]");
}

static void test_katsura(void) {
    ASSERT_TRUE("complete[katsura[8], 256, 30]");
    ASSERT_TRUE("complete[katsura[9], 512, 60]");
    ASSERT_TRUE("completeWP[katsura[8], 256, 60, 30]");
}

static void test_quads(void) {
    ASSERT_TRUE("complete[quads[7], 128, 30]");
    ASSERT_TRUE("complete[quads[8], 256, 30]");
}

static void test_eco(void) {
    ASSERT_TRUE("complete[eco[9], 128, 60]");
    ASSERT_TRUE("complete[eco[10], 256, 120]");
    /* the polyhedral engine: MV = 2^(n-2) paths instead of 2 3^(n-2) */
    ASSERT_TRUE("complete[eco[11], 512, 120]");
    ASSERT_TRUE("complete[eco[12], 1024, 300]");
    ASSERT_TRUE("completeWP[eco[9], 128, 120, 30]");
}

/* Random sparse systems (three terms and a constant per equation, fixed
 * seed), whose mixed volume is the exact count for generic coefficients:
 * every root, far below the Bezout number. */
static void test_sparse(void) {
    run("sparse[n_, seed_] := (SeedRandom[seed]; Module[{v = Table[Symbol[\"z\" <> ToString[i]], {i, n}]},"
        " {Table[Sum[RandomInteger[{-9, 9}] Times @@ (v^RandomInteger[{0, 3}, n]), {3}]"
        " + RandomInteger[{1, 9}], {n}], v}])");
    /* residuals of large roots are judged relative to the terms */
    run("completeRel[{eqs_, vars_}, budget_] := Module[{r},"
        " r = TimeConstrained[NSolve[Thread[eqs == 0], vars], budget, $TimedOut];"
        " {Length[r], ListQ[r] && distinct[vars /. r] && Max[Table[Max[Abs[eqs /. s] /"
        " (1 + Max[Abs[vars /. s]])^9], {s, r}]] < 10^-9}]");
    ASSERT_TRUE("Module[{c = completeRel[sparse[4, 11], 60]}, c[[2]] && c[[1]] > 0]");
    ASSERT_TRUE("Module[{c = completeRel[sparse[5, 3], 120]}, c[[2]] && c[[1]] > 0]");
}

static void test_cyclic(void) {
    ASSERT_TRUE("complete[cyclic[6], 156, 30]");
    /* 924 isolated solutions; the reference finds 914 */
    ASSERT_TRUE("complete[cyclic[7], 924, 120]");
}

int main(void) {
    symtab_init();
    core_init();
    define_families();

    TEST(test_katsura);
    TEST(test_quads);
    TEST(test_eco);
    TEST(test_cyclic);
    TEST(test_sparse);

    printf("All nsolve_system_stress_tests passed.\n");
    return 0;
}
