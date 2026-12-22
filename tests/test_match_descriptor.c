/* test_match_descriptor.c
 *
 * The matcher's per-element descriptor (issue #211, src/match.c "The element
 * descriptor"): each pattern element is destructured once and the result kept
 * in an address-keyed, two-way set-associative table beside its property
 * flags, instead of being taken apart again at every attempt.  The cache must
 * never change an answer, so this suite checks the places where it could:
 *   - a cold and a warm table give the same matches, in the same order
 *     (every expression below is evaluated more than once);
 *   - more distinct rule elements than the table holds (eviction): the
 *     dispatch still tries the rules in order and finds the right one;
 *   - a pattern rewritten in place (Part assignment) is not answered from the
 *     entry of its old structure;
 *   - the one non-structural step, the Repeated::order / ::range message of a
 *     malformed repeat spec, is still issued at every attempt;
 *   - the Flat single-operand cap is decided per head at use, though the
 *     descriptor is shared by every level the element occurs in;
 *   - the stack scratch of the Orderless enumeration (and its heap fallback
 *     for a level wider than the scratch);
 *   - a deeply nested pattern (each of its levels an element);
 *   - a change of a nested head's Orderless attribute after the pattern was
 *     cached (the multi-way property reads it; entries carry an epoch).
 * Expected values are the matcher's results before the descriptor (v0.7358).
 */

#include "test_utils.h"
#include "core.h"
#include "expr.h"
#include "eval.h"
#include "parse.h"
#include "symtab.h"

#include <stdio.h>
#include <string.h>

/* lhs and rhs evaluate to the same expression */
static void same(const char* lhs, const char* rhs) {
    char buf[8192];
    snprintf(buf, sizeof buf, "(%s) === (%s)", lhs, rhs);
    assert_eval_eq(buf, "True", 0);
}

/* lhs evaluated three times (cold, then warm table) gives rhs each time */
static void same3(const char* lhs, const char* rhs) {
    for (int i = 0; i < 3; i++) same(lhs, rhs);
}

static void setup(void) {
    same("SetAttributes[o, Orderless]; SetAttributes[fo, {Flat, Orderless}]; "
         "SetAttributes[fl, Flat]; True", "True");
}

/* The issue's two loops: the three-factor MatchQ and its six matches, and a
 * DownValue dispatch through 400 conditional rules. */
static void test_issue_loops(void) {
    same("pat = (a_. + b_.*x_)^m_.*(c_. + d_.*x_)^n_.*(e_. + f_.*x_)^p_.; "
         "ex = (1 + 2*y)^3*(4 + 5*y)^(1/2)*(7 + y)^2; True", "True");
    same3("MatchQ[ex, pat]", "True");
    same3("ReplaceList[ex, pat :> {a, b, c, d, e, f, m, n, p, x}]",
          "{{7, 1, 1, 2, 4, 5, 2, 3, 1/2, y}, {7, 1, 4, 5, 1, 2, 2, 1/2, 3, y}, "
          "{1, 2, 7, 1, 4, 5, 3, 2, 1/2, y}, {1, 2, 4, 5, 7, 1, 3, 1/2, 2, y}, "
          "{4, 5, 7, 1, 1, 2, 1/2, 2, 3, y}, {4, 5, 1, 2, 7, 1, 1/2, 3, 2, y}}");
    same("Do[With[{k = k}, g211[(a_. + b_.*x_)^m_.*(c_. + d_.*x_)^n_., x_Symbol] := "
         "k /; FreeQ[{a, b, c, d, m, n}, x] && m == k + 1000], {k, 400}]; "
         "g211[(a_. + b_.*x_)^m_.*(c_. + d_.*x_)^n_., x_Symbol] := -1 /; "
         "FreeQ[{a, b, c, d, m, n}, x]; g211[u_, x_Symbol] := 0; True", "True");
    same3("g211[(1 + 2*y)^3*(4 + 5*y)^(1/2), y]", "-1");
    same3("g211[(1 + 2*y)^3*(4 + 5*y)^(1/2) z, y]", "0");
}

/* More rule elements than the table holds: 3000 rules, each with its own
 * pattern nodes, the k-th matching only its own k.  The descriptors evict
 * one another on every call; the answers must not depend on it. */
static void test_eviction(void) {
    same("Do[With[{k = k}, h211[(a_. + b_.*x_)^m_. * w[k], x_] := {k, a, b, m}], "
         "{k, 3000}]; True", "True");
    same3("h211[(1 + 2 y)^3 w[1], y]", "{1, 1, 2, 3}");
    same3("h211[(1 + 2 y)^3 w[2999], y]", "{2999, 1, 2, 3}");
    same3("Table[h211[(k + y)^2 w[k], y], {k, 1, 3000, 997}]",
          "{{1, 1, 1, 2}, {998, 998, 1, 2}, {1995, 1995, 1, 2}, {2992, 2992, 1, 2}}");
}

/* A pattern rewritten in place must be matched as it now is. */
static void test_in_place_rewrite(void) {
    same("pp211 = f[x_, y__]; True", "True");
    same("MatchQ[f[1, 2, 3], pp211]", "True");
    same("pp211[[2]] = y_; MatchQ[f[1, 2, 3], pp211]", "False");
    same("MatchQ[f[1, 2], pp211]", "True");
    same("qq211 = o[x_, Shortest[y__]]; ReplaceList[o[a, b, c], qq211 :> {x, {y}}]",
         "{{a, {b, c}}, {b, {a, c}}, {c, {a, b}}}");
    same("qq211[[2]] = y_; ReplaceList[o[a, b], qq211 :> {x, y}]",
         "{{a, b}, {b, a}}");
}

/* Repeated::order is issued at every attempt, not once per element. */
static void test_malformed_repeat_warns(void) {
    for (int i = 0; i < 3; i++)
        same("Check[MatchQ[{1, 2, 3}, {Repeated[_, {5, 2}]}], msg]", "msg");
    for (int i = 0; i < 3; i++)
        same("Check[MatchQ[{1, 2}, {_, Repeated[_, {-1}]}], msg]", "msg");
}

/* One element node under heads with and without Flat: the cap on the groups
 * it may take is decided by the level's head, not by the cached element. */
static void test_flat_cap_per_head(void) {
    same("el211 = u[z_]; True", "True");
    same3("ReplaceList[fo[u[a], u[b], c], fo[el211, r_] :> {z, r}]",
          "{{a, fo[c, u[b]]}, {b, fo[c, u[a]]}}");
    same3("ReplaceList[u[a] u[b] c, Times[el211, r_] :> {z, r}]",
          "{{a, c u[b]}, {b, c u[a]}}");
    same3("ReplaceList[fo[fo[a], b, c], fo[fo[s__], r_] :> {{s}, r}]",
          "{{{b, c}, a}, {{a, c}, b}, {{a, b}, c}, {{c}, fo[a, b]}, "
          "{{b}, fo[a, c]}, {{a}, fo[b, c]}}");
    same3("ReplaceList[fl[a, b, c], fl[x_, y_] :> {x, y}]",
          "{{a, fl[b, c]}, {fl[a, b], c}}");
}

/* The Orderless enumeration's scratch: in the frame for a narrow level, on
 * the heap for one wider than it. */
static void test_orderless_scratch(void) {
    same3("ReplaceList[o[a, b, c, d], o[x_, y_, r___] :> {x, y}]",
          "{{a, b}, {a, c}, {a, d}, {b, a}, {b, c}, {b, d}, {c, a}, {c, b}, "
          "{c, d}, {d, a}, {d, b}, {d, c}}");
    same3("Length[ReplaceList[o @@ Range[70], o[x_, y_, r___] :> {x, y}]]", "4830");
    same3("o @@ Range[70] /. o[x_ /; x > 68, y_ /; y > x, r___] :> {x, y, Length[{r}]}",
          "{69, 70, 68}");
    same3("MatchQ[Plus @@ (s /@ Range[80]), s[i_] + s[j_] + r___ /; i + j == 159]",
          "True");
}

/* A deeply nested pattern, every level of it an element: the element
 * properties are computed bottom-up in one pass (pat_lit_malt), so this is
 * quadratic in the depth, not cubic (1000 levels took 3.6 s, now 0.04 s).
 * Checked for the answer only; no wall-clock gate. */
static void test_deep_nesting(void) {
    same("old211 = $RecursionLimit; $RecursionLimit = 20000; True", "True");
    same3("MatchQ[Nest[f, x, 1000], Nest[f, _, 1000]]", "True");
    same3("MatchQ[Nest[f[#, a] &, x, 600], Nest[f[#, _] &, x_, 600]]", "True");
    same3("MatchQ[Nest[f, x, 1000], Nest[f, _Integer, 1000]]", "False");
    same("$RecursionLimit = old211; True", "True");
}

/* The multi-way property of an element reads the Orderless / Flat attributes
 * of the heads inside it, so a cached entry must not survive a change of
 * them: a stored pattern (a DownValue, a variable) is matched, a head inside
 * it then gains or loses Orderless (SetAttributes, ClearAttributes,
 * Attributes[h] = ..., Block), and the same pattern object must now match as
 * a freshly built one does (Bq Orderless defers the Bq slot, so the ch slot
 * moves to ch[x, i] first).  With the table keyed only by node, the second
 * answers were the first ones. */
static void test_attribute_change(void) {
    same("SetAttributes[ch211, Orderless]; "
         "hq211[r_ ch211[a_, ii_] Bq211[ii_, jj_]] := {ii, r}; "
         "ex211 = ch211[e, j] ch211[x, i] Bq211[i, j]; True", "True");
    same("hq211[ex211]", "{i, ch211[e, j]}");
    same("SetAttributes[Bq211, Orderless]; hq211[ex211]", "{j, ch211[i, x]}");
    same("hq211[ex211] === Replace[ex211, r_ ch211[a_, ii_] Bq211[ii_, jj_] :> {ii, r}]",
         "True");
    same("ClearAttributes[Bq211, Orderless]; hq211[ex211]", "{i, ch211[e, j]}");
    same("pt211 = r_ ch211[a_, ii_] Bq211[ii_, jj_]; ReplaceList[ex211, pt211 :> {ii, r}]",
         "{{i, ch211[e, j]}}");
    same("SetAttributes[Bq211, Orderless]; ReplaceList[ex211, pt211 :> {ii, r}]",
         "{{j, ch211[i, x]}, {i, ch211[e, j]}}");
    same("Block[{Bq211}, hq211[ex211]]", "{i, ch211[e, j]}");
    same("hq211[ex211]", "{j, ch211[i, x]}");
    same("Attributes[Bq211] = {}; hq211[ex211]", "{i, ch211[e, j]}");
    same("Attributes[Bq211] = {Orderless}; hq211[ex211]", "{j, ch211[i, x]}");
    same("ClearAll[Bq211]; hq211[ex211]", "{i, ch211[e, j]}");
}

int main(void) {
    symtab_init();
    core_init();
    setup();
    TEST(test_issue_loops);
    TEST(test_eviction);
    TEST(test_in_place_rewrite);
    TEST(test_malformed_repeat_warns);
    TEST(test_flat_cap_per_head);
    TEST(test_orderless_scratch);
    TEST(test_deep_nesting);
    TEST(test_attribute_change);
    printf("All match-descriptor tests passed.\n");
    return 0;
}
