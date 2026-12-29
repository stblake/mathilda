/* Builtin-audit regressions: solutions of equations (review/issues/; tests/test_audit.h). */
#include "test_audit.h"

/* Root#1: Root[f, k] numbers the deg f roots of f counted with multiplicity. */
static void test_root_multiplicity(void) {
    audit_chk("Root#1", "N[Root[#^2 (# - 1) &, 2]]", "0.0");
    audit_chk("Root#1", "N[Root[#^2 (# - 1) &, 3]]", "1.0");
    audit_true("Root#1", "Abs[N[Root[(#^2 - 2)^2 &, 3]] - Sqrt[2]] < 10^-12");
    audit_true("Root#1",
               "Max[Abs[Table[N[Root[(#^2 - 2)^2 &, k]], {k, 4}] - "
               "{-Sqrt[2], -Sqrt[2], Sqrt[2], Sqrt[2]}]] < 10^-12");
    audit_true("Root#1", "Abs[N[Root[(# - 1)^3 (# + 2) &, 4], 30] - 1] < 10^-25");
    audit_chk("Root#1", "Check[N[Root[#^2 (# - 1) &, 4]], fired, Root::indx]", "fired");
    /* squarefree polynomials are unchanged */
    audit_true("Root#1", "Abs[N[Root[#^3 - 2 &, 1]] - 2^(1/3)] < 10^-12");
}

/* Solve#1: fusing Log[x] + Log[x - 1] into Log[x (x - 1)] admitted x -> -1,
 * where the left side is Log[2] + 2 Pi I. */
static void test_solve_log_fusion(void) {
    audit_chk("Solve#1", "Solve[Log[x] + Log[x - 1] == Log[2], x]", "{{x -> 2}}");
    audit_true("Solve#1",
               "PossibleZeroQ[(Log[x] + Log[x - 1] - Log[2]) /. "
               "First[Solve[Log[x] + Log[x - 1] == Log[2], x]]]");
    audit_chk("Solve#1", "Solve[Log[x] == 2, x]", "{{x -> E^2}}");
}

/* Issue #311: a fused multi-log equation is decided against the equation as
 * written, never by the strip of the fused Log.  Sum c_i Log[f_i] differs from
 * Log[Prod f_i^c_i] by a winding 2 Pi I k, so no half-open strip in the right
 * side is the branch condition: Log[y] - Log[3 - y] has the root -3 at
 * Im == Pi and the root 6 at Im == -Pi. */
static void test_solve_log_fusion_branch(void) {
    /* symbolic right side: Solve's generic root, no borrowed strip */
    audit_chk("#311", "Solve[Log[y] - Log[b - y] == z, y]", "{{y -> (b E^z)/(1 + E^z)}}");
    audit_chk("#311", "Solve[Log[x] + Log[x - 1] == Log[a], x]",
              "{{x -> 1/2 - 1/2 Sqrt[1 + 4 a]}, {x -> 1/2 + 1/2 Sqrt[1 + 4 a]}}");
    audit_chk("#311", "Solve[Log[y] - Log[y + 1] == z, y]", "{{y -> -E^z/(-1 + E^z)}}");
    /* both ends of the strip occur, each decided by substitution */
    audit_chk("#311", "Solve[Log[y] - Log[3 - y] == -Log[2] + I Pi, y]", "{{y -> -3}}");
    audit_chk("#311", "Solve[Log[y] - Log[3 - y] == Log[2] - I Pi, y]", "{{y -> 6}}");
    audit_chk("#311", "Solve[Log[y] - Log[3 - y] == Log[2] + I Pi, y]", "{}");
    audit_chk("#311", "Solve[Log[y] - Log[3 - y] == -Log[2] - I Pi, y]", "{}");
    audit_true("#311", "PossibleZeroQ[(Log[y] - Log[3 - y] + Log[2] - I Pi) /. "
                       "First[Solve[Log[y] - Log[3 - y] == -Log[2] + I Pi, y]]]");
    /* the same by parameter substitution into the generic root */
    audit_true("#311", "PossibleZeroQ[(Log[y] - Log[b - y] - z) /. "
                       "First[Solve[Log[y] - Log[b - y] == z, y]] /. {b -> 3, z -> -Log[2] + I Pi}]");
    /* a root of the cancelled fused form where a log argument vanishes */
    audit_chk("#311", "Solve[Log[t^2 - 1] - Log[t - 1] == Log[2], t]", "{}");
    audit_chk("#311", "Solve[Log[t^2 - a^2] - Log[t - a] == Log[2 a], t]", "{}");
    audit_chk("#311", "Check[Solve[Log[t^2 - 1] - Log[t - 1] == Log[2], t], fired]", "{}");
    /* a single Log keeps its exact principal strip */
    audit_chk("#311", "Solve[Log[y] == z, y]", "{{y -> ConditionalExpression[E^z, -Pi < Im[z] <= Pi]}}");
    audit_chk("#311", "Solve[Log[y/(b - y)] == z, y]",
              "{{y -> ConditionalExpression[(b E^z)/(1 + E^z), -Pi < Im[z] <= Pi]}}");
    /* Reduce carries the exact branch condition: the residual at the root */
    audit_chk("#311", "Reduce[Log[y] - Log[b - y] == z, y]",
              "0 == -z + Log[(b E^z)/(1 + E^z)] - Log[b - (b E^z)/(1 + E^z)] && y == (b E^z)/(1 + E^z)");
}

/* FindInstance#1 / #2: under Modulus -> p an equation holds in Z/pZ. */
static void test_findinstance_modulus(void) {
    audit_chk("FindInstance#1", "FindInstance[x^2 == 2, x, Modulus -> 7]", "{{x -> 3}}");
    audit_chk("FindInstance#1", "FindInstance[2 x == 1, x, Modulus -> 7]", "{{x -> 4}}");
    audit_chk("FindInstance#1", "FindInstance[x^2 == 3, x, Modulus -> 7]", "{}");   /* non-residue */
    audit_true("FindInstance#1",
               "Mod[(x^2 - 2) /. First[FindInstance[x^2 == 2, x, Modulus -> 7]], 7] == 0");
    audit_chk("FindInstance#2", "FindInstance[x^2 == 2, x, Integers, Modulus -> 7]", "{{x -> 3}}");
    audit_chk("FindInstance#2", "FindInstance[x^2 == 4, x]", "{{x -> -2}}");
}

/* Exists#1 / Resolve#1: an inexact polynomial at its own machine root is an
 * approximate zero, not a sign. */
static void test_reduce_inexact_roots(void) {
    audit_chk("Exists#1", "Resolve[Exists[x, x^2 == 2.0], Reals]", "True");
    audit_chk("Resolve#1", "Resolve[Exists[x, x^2 == 2.0], Reals]", "True");
    audit_chk("Resolve#1", "Resolve[Exists[x, x^2 == 4.0], Reals]", "True");
    audit_chk("Resolve#1", "Resolve[Exists[x, x^2 == -2.0], Reals]", "False");
    audit_true("Exists#1",
               "Module[{r = Reduce[x^2 == 2.0, x, Reals]}, Head[r] === Or && "
               "Abs[r[[2, 2]] - Sqrt[2]] < 10^-12 && Abs[r[[1, 2]] + Sqrt[2]] < 10^-12]");
    audit_true("Exists#1",
               "Module[{r = Reduce[x^3 == 2.5, x, Reals]}, Head[r] === Equal && "
               "Abs[r[[2]] - 2.5^(1/3)] < 10^-12]");
    audit_chk("Exists#1", "Reduce[x^2 + 1.0 == 0, x, Reals]", "False");
    audit_true("Exists#1",   /* all four real roots of an inexact quartic */
               "Length[Reduce[x^4 - 5.2 x^2 + 4.1 == 0, x, Reals]] == 4");
    audit_chk("Exists#1", "Reduce[x^2 == 4, x, Reals]", "x == -2 || x == 2");
}

/* SolveAlways#1: Sin[x], Log[x], ... are functions of x, not parameters. */
static void test_solvealways_transcendental(void) {
    audit_chk("SolveAlways#1", "SolveAlways[a Sin[x] + b == 0, x]", "{{a -> 0, b -> 0}}");
    audit_chk("SolveAlways#1", "SolveAlways[a Log[x] + b == 0, x]", "{{a -> 0, b -> 0}}");
    audit_chk("SolveAlways#1", "SolveAlways[a Sin[x] + b Cos[x] == 0, x]", "{{a -> 0, b -> 0}}");
    audit_chk("SolveAlways#1", "SolveAlways[a Cos[x]^2 + b Sin[x]^2 == 1, x]", "{{a -> 1, b -> 1}}");
    audit_chk("SolveAlways#1", "SolveAlways[a Exp[x] + b == 2 Exp[x] + 3, x]", "{{a -> 2, b -> 3}}");
    audit_chk("SolveAlways#1", "SolveAlways[a Sin[x] + b == Sin[x] + 2, x]", "{{a -> 1, b -> 2}}");
    /* no parameters: a true identity is {{}}, a false one {} */
    audit_chk("SolveAlways#1", "SolveAlways[Sin[x]^2 + Cos[x]^2 == 1, x]", "{{}}");
    audit_chk("SolveAlways#1", "SolveAlways[Sin[2 x] == 2 Sin[x] Cos[x], x]", "{{}}");
    audit_chk("SolveAlways#1", "SolveAlways[Sin[x] == Sin[x] + 1, x]", "{}");
    /* outside the exp-log family: stays unevaluated rather than solving for Sqrt[x] */
    audit_chk("SolveAlways#1", "SolveAlways[a Sqrt[x] + b == 0, x]", "SolveAlways[b + a Sqrt[x] == 0, x]");
    /* polynomial identities unchanged */
    audit_chk("SolveAlways#1", "SolveAlways[a x^2 + b x + c == 0, x]", "{{a -> 0, b -> 0, c -> 0}}");
    audit_chk("SolveAlways#1",
              "SolveAlways[a/(x - 1) + b/(x - 2) == (3 x - 5)/((x - 1) (x - 2)), x]",
              "{{a -> 2, b -> 1}}");
}

/* ToRadicals#1: the inexact Cardano branch cancelled to 0. and every root was 0. */
static void test_toradicals_inexact_cubic(void) {
    audit_true("ToRadicals#1", "Abs[ToRadicals[Root[#^3 - 2.0 &, 1]] - 2^(1/3)] < 10^-14");
    audit_chk("ToRadicals#1", "Head[ToRadicals[Root[#^3 - 2.0 &, 1]]]", "Real");
    audit_true("ToRadicals#1",
               "Max[Abs[Table[ToRadicals[Root[#^3 - 2.0 &, k]] - N[Root[#^3 - 2 &, k]], {k, 3}]]] < 10^-12");
    audit_true("ToRadicals#1",
               "Max[Abs[Table[ToRadicals[Root[#^3 + 2.0 &, k]] - N[Root[#^3 + 2 &, k]], {k, 3}]]] < 10^-12");
    audit_true("ToRadicals#1",
               "Max[Abs[Table[(ToRadicals[Root[#^3 - 3. # + 1 &, k]])^3 - "
               "3 ToRadicals[Root[#^3 - 3. # + 1 &, k]] + 1, {k, 3}]]] < 10^-12");
    /* exact radicals unchanged */
    audit_true("ToRadicals#1", "PossibleZeroQ[ToRadicals[Root[#^3 - 2 &, 1]] - 2^(1/3)]");
}

/* ================================================================== */
/* Wave 3, shared fix S11: Indeterminate / infinity / pole values     */
/* (src/infinity_rules.c and the per-head rules it does not cover).   */
/* ================================================================== */

static void test_s11_special_values(void) {
    /* CountRoots#1: the zero polynomial vanishes everywhere */
    audit_true("CountRoots#1", "CountRoots[0, x] === Infinity");
    audit_true("CountRoots#1", "CountRoots[0, {x, 0, 1}] === Infinity");
    audit_true("CountRoots#1", "CountRoots[x^2 - 1, x] === 2");
    audit_true("CountRoots#1", "CountRoots[5, x] === 0");
    /* NotElement#3: NotElement of an infinity */
    audit_true("NotElement#3", "NotElement[Infinity, Reals] === True");
    audit_true("NotElement#3", "NotElement[3, Reals] === False");
}

/* Wave 4 (G5): Reduce fallbacks (!=, products, parametric linear
 * inequalities, bounded integer enumeration), Root in radicals, Solve range
 * checks / disjunctions / sums of squares, FindInstance, quantifiers inside
 * logic, exact CAD samples, LogicalExpand / NotElement, SolveAlways families. */
static void test_wave4_solve(void) {
    audit_chk("Reduce#1", "Reduce[x != 1, x]", "-1 + x != 0");
    audit_chk("Reduce#1", "Reduce[x^2 != 1, x]", "-1 + x^2 != 0");
    audit_chk("Reduce#2", "Reduce[x y == 0, {x, y}]", "x == 0 || y == 0");
    audit_chk("Reduce#3", "Reduce[x > a, x, Reals]", "x > a");
    audit_chk("Reduce#3", "Reduce[a x > 1, x, Reals]", "a < 0 && x < 1/a || a > 0 && x > 1/a");
    audit_chk("Reduce#4", "Reduce[x^2 + a == 0, x, Reals]", "a < 0 && (x == -Sqrt[-a] || x == Sqrt[-a]) || a == 0 && x == 0");
    audit_chk("Reduce#5", "Reduce[Mod[x, 3] == 1 && 0 < x < 10, x, Integers]", "x == 1 || x == 4 || x == 7");
    audit_chk("Reduce#6", "Length[Reduce[x^2 + y^2 <= 2, {x, y}, Integers]]", "9");
    audit_chk("Reduce#6", "Reduce[x^2 + y^2 <= 0, {x, y}, Integers]", "x == 0 && y == 0");
    audit_chk("Root#2", "Root[# - 3 &, 1]", "3");
    audit_chk("Root#2", "Root[#^2 - 2 &, 1]", "-Sqrt[2]");
    audit_chk("Root#2", "Root[#^2 + 1 &, 1]", "-I");
    audit_chk("Root#2", "Root[#^3 - 8 &, 1]", "2");
    audit_chk("Root#2", "Root[#^3 - 2 &, 1]", "Root[#1^3 - 2 &, 1]");
    audit_chk("ToRadicals#2", "ToRadicals[Root[10^30 #^2 - 2 &, 2]] > 0", "True");
    audit_chk("Solve#2", "Solve[ArcSin[x] == 2, x]", "{}");
    audit_chk("Solve#2", "Solve[Log[x] == 2 I Pi, x]", "{}");
    audit_chk("Solve#4", "Solve[x^2 + y^2 == 0, {x, y}, Reals]", "{{x -> 0, y -> 0}}");
    audit_chk("Solve#5", "Solve[x == 1 || x == 2, x]", "{{x -> 1}, {x -> 2}}");
    audit_chk("FindInstance#3", "FindInstance[x^2 - 61 y^2 == 1, {x, y}, Integers]", "{{x -> 1, y -> 0}}");
    audit_chk("FindInstance#4", "FindInstance[{x > 1, x < 2}, x]", "{{x -> 3/2}}");
    audit_chk("ForAll#1", "Resolve[!ForAll[x, x^2 > 0], Reals]", "True");
    audit_chk("ForAll#1", "Resolve[ForAll[x, x^2 >= 0] && a > 0, Reals]", "a > 0");
    audit_chk("ForAll#1", "Reduce[ForAll[x, x^2 >= 0] && a > 0, a, Reals]", "a > 0");
    audit_chk("Exists#2", "Resolve[Exists[x, x > 0 && x < 10^-10], Reals]", "True");
    audit_chk("Exists#2", "Resolve[Exists[x, x^2 == 10^40], Reals]", "True");
    audit_chk("CylindricalDecomposition#1", "CylindricalDecomposition[x == 10^20, {x}]", "x == 100000000000000000000");
    audit_chk("CylindricalDecomposition#1", "CylindricalDecomposition[x > 10^30, {x}]", "x > 1000000000000000000000000000000");
    audit_chk("LogicalExpand#1", "LogicalExpand[Nand[a, b]]", "!a || !b");
    audit_chk("LogicalExpand#1", "LogicalExpand[Nor[a, b]]", "!a && !b");
    audit_chk("LogicalExpand#1", "LogicalExpand[Xnor[a, b]]", "a && b || !a && !b");
    audit_chk("NotElement#1", "NotElement[2 | I, Reals]", "False");
    audit_chk("NotElement#1", "LogicalExpand[NotElement[x | y, Reals]]", "NotElement[x, Reals] && NotElement[y, Reals]");
    audit_chk("SolveAlways#2", "SolveAlways[x^2 + a x + b == (x + c)^2, x]", "{{a -> 2 c, b -> c^2}}");
    audit_chk("SolveAlways#3", "SolveAlways[a x + b == 0, y]", "{{b -> -a x}}");
}







/* ---- Wave 5 G5 BEGIN (calculus-solve audit fixes) ---- */
static void test_wave5_g5(void) {
    audit_chk("And#1", "StringContainsQ[ToString[Information[And]], \"logical AND\"]", "True");
    audit_chk("Root#3", "Quiet[Check[N[Root[#^3 - 2 &, 0]], fired, Root::indx]]", "fired");
    audit_chk("Root#3", "Quiet[Check[N[Root[#^3 - 2 &, 1.5]], fired, Root::indx]]", "fired");
    audit_chk("Root#3", "Quiet[Check[N[Root[#^3 - 2 &, 4]], fired, Root::indx]]", "fired");
    audit_chk("Root#4", "N[Root[#^3 + # + 1 &, 2], 20] == 0.34116390191400966368`20 - 1.1615413999972519361`20 I", "True");
    /* Two principal branches in one call: one Solve::ifun.  Complete C[k]
     * families carry none (#179); both counts are the reference's. */
    audit_chk("Solve#6", "Block[{$MessageList = {}}, Solve[{x^p == y, z^q == w}, {x, z}]; Length[$MessageList]]", "1");
    audit_chk("Solve#6b", "Block[{$MessageList = {}}, Solve[Exp[2 x] - 3 Exp[x] + 2 == 0, x]; Length[$MessageList]]", "0");
    audit_chk("FindInstance#5", "FindInstance[x^2 == 4, x, Reals, 10^20]", "{{x -> -2}, {x -> 2}}");
    audit_chk("LogicalExpand#2", "LogicalExpand[{a, b} == {c, d}]", "a == c && b == d");
    audit_chk("NotElement#2", "{Refine[NotElement[x, Reals], Element[x, Reals]], Simplify[NotElement[x, Reals], Element[x, Reals]]}", "{False, False}");
    audit_chk("Resolve#2", "{Resolve[True], Resolve[x > 0, Reals]}", "{True, x > 0}");
}
/* ---- Wave 5 G5 END ---- */

/* Issue #215: an equation between power series is one equation per power,
 * up to the lower of the two orders, with the True ones dropped; expected
 * values are the reference implementation's. */
static void test_series_equations(void) {
    audit_chk("LE#215", "LogicalExpand[(a[1] - 1) + (a[2] - 2) x + O[x]^2 == 0]", "-1 + a[1] == 0 && -2 + a[2] == 0");
    audit_chk("LE#215", "LogicalExpand[1 + a x + O[x]^2 == 1 + 2 x + O[x]^3]", "-2 + a == 0");
    audit_chk("LE#215", "LogicalExpand[a/x + b + O[x] == 3/x + 5 + O[x]]", "-3 + a == 0 && -5 + b == 0");
    audit_chk("LE#215", "LogicalExpand[1 + O[x] == 1 + O[x]]", "True");
    audit_chk("LE#215", "LogicalExpand[x + O[x]^2 == 0]", "False");
    audit_chk("LE#215", "LogicalExpand[a + b x + O[x]^3 == 1 + 2 x + 3 x^2]", "False");
    audit_chk("LE#215", "LogicalExpand[a + b x + c x^2 + O[x]^3 == 1 + x]", "-1 + a == 0 && -1 + b == 0 && c == 0");
    audit_chk("LE#215", "LogicalExpand[5 == a + b x + O[x]^3]", "-5 + a == 0 && b == 0");
    audit_chk("LE#215", "LogicalExpand[a + b x + O[x]^3 == c + d x + O[x]^3]", "-a + c == 0 && -b + d == 0");
    audit_chk("LE#215", "LogicalExpand[a x^2 + O[x]^3 == b + O[x]^3]", "-a == 0 && b == 0");
    audit_chk("LE#215", "LogicalExpand[a + b x + O[x]^2 == Sin[x]]", "-a == 0 && 1 - b == 0");
    audit_chk("LE#215", "LogicalExpand[a + b x + O[x]^2 == q[x]]", "a - q[0] == 0 && b - Derivative[1][q][0] == 0");
    audit_chk("LE#215", "LogicalExpand[a + b Sqrt[x] + O[x] == 0]", "a == 0 && b == 0");
    audit_chk("LE#215", "LogicalExpand[x^(1/2) a + b x + O[x]^2 == c x^(1/3) + O[x]]", "a == 0 && -c == 0");
    audit_chk("LE#215", "LogicalExpand[a + b (x - 1) + O[x, 1]^2 == c + d x]", "b - d == 0 && a - c - d == 0");
    audit_chk("LE#215", "LogicalExpand[a + b y + O[y]^2 == c + d x + O[x]^2]", "b == 0 && a - c == 0 && -d == 0");
    audit_chk("LE#215", "LogicalExpand[Series[z + q x + r y + a x y, {x, 0, 1}, {y, 0, 1}] == 0]", "a == 0 && q == 0 && r == 0 && z == 0");
    audit_chk("LE#215", "LogicalExpand[Equal[a + b x + O[x]^2, 0, c + O[x]^2]]", "a == 0 && b == 0 && c == 0");
    /* logical position: expanded where positive, one literal where negative */
    audit_chk("LE#215", "LogicalExpand[(a - 1) + O[x]^2 != 0]", "(-1 + a) + O[x]^2 != 0");
    audit_chk("LE#215", "LogicalExpand[!(a + b x + O[x]^2 != 0)]", "a == 0 && b == 0");
    audit_chk("LE#215", "LogicalExpand[p && (a + b x + O[x]^2 == 0)]", "p && a == 0 && b == 0");
    audit_chk("LE#215", "LogicalExpand[Implies[q, a + b x + O[x]^2 == 0]]", "a == 0 && b == 0 || !q");
    audit_chk("LE#215", "LogicalExpand[Xor[a + O[x]^2 == 0, p]]", "p && a + O[x]^2 != 0 || a == 0 && !p");
    audit_chk("LE#215", "LogicalExpand[a + b x + O[x]^2 == 0 && (c + d x + O[x]^2 == 0 || e == 1)]",
              "a == 0 && b == 0 && e == 1 || a == 0 && b == 0 && c == 0 && d == 0");
    audit_chk("LE#215", "LogicalExpand[x + O[x]^2 == 0 || q]", "q");
    /* series that cannot be combined stay one equation */
    audit_chk("LE#215", "LogicalExpand[a + b (x - 1) + O[x, 1]^2 == c + d x + O[x]^2]",
              "a + b (x - 1) + O[x - 1]^2 == c + d x + O[x]^2");
    /* canonical order of conjuncts and disjuncts */
    audit_chk("LE#215", "LogicalExpand[z || y && x || w]", "w || z || x && y");
    audit_chk("LE#215", "LogicalExpand[c == 0 && z == 0 && a == 0]", "a == 0 && c == 0 && z == 0");
    /* the classroom use: equate coefficients, then Solve */
    audit_chk("Solve#215", "ser = Sum[a[k] x^k, {k, 0, 4}] + O[x]^5 /. a[0] -> 1; Solve[LogicalExpand[D[ser, x] == ser]]",
              "{{a[1] -> 1, a[2] -> 1/2, a[3] -> 1/6, a[4] -> 1/24}}");
    audit_chk("Solve#215", "Solve[(a[1] - 1) + (a[2] - 2) x + O[x]^2 == 0, {a[1], a[2]}]", "{{a[1] -> 1, a[2] -> 2}}");
    audit_chk("Solve#215", "Solve[(a[1] - 1) + (a[2] - 2) x + O[x]^2 == 0]", "{{a[1] -> 1, a[2] -> 2}}");
    audit_chk("Solve#215", "Solve[(a[1] - 1) + (a[2] - 2) x + O[x]^2 == 0, a[1]]", "{}");
    audit_chk("Solve#215", "Solve[{(a - 1) + (b - 1) x + O[x]^2 == 0, c == 2}, {a, b, c}]", "{{a -> 1, b -> 1, c -> 2}}");
    audit_chk("Solve#215", "Solve[x + O[x]^2 == 0, a]", "{}");
    audit_chk("Solve#215", "ClearAll[ser]; 0", "0");
}

int main(void) {
    audit_init();
    TEST(test_root_multiplicity);
    TEST(test_solve_log_fusion);
    TEST(test_solve_log_fusion_branch);
    TEST(test_findinstance_modulus);
    TEST(test_reduce_inexact_roots);
    TEST(test_solvealways_transcendental);
    TEST(test_toradicals_inexact_cubic);
    TEST(test_s11_special_values);
    TEST(test_wave4_solve);
    TEST(test_wave5_g5);
    TEST(test_series_equations);
    return audit_finish("audit_solutions_of_equations");
}
