#include "patterns.h"
#include "print.h"
#include "test_utils.h"
#include "symtab.h"
#include "core.h"
#include <stdio.h>

void test_cases() {
    assert_eval_eq("Cases[{1, 1, f[a], 2, 3, y, f[8], 9, f[10]}, _Integer]", "{1, 1, 2, 3, 9}", 0);
    assert_eval_eq("Cases[{1, 1, f[a], 2, 3, y, f[8], 9, f[10]}, f[x_] -> x]", "{a, 8, 10}", 0);
    assert_eval_eq("Cases[{{1, 2}, {2}, {3, 4, 1}, {5, 4}, {3, 3}}, {_, _}]", "{{1, 2}, {5, 4}, {3, 3}}", 0);
    assert_eval_eq("Cases[{{1, 4, a, 0}, {b, 3, 2, 2}, {c, c, 5, 5}}, _Integer, 2]", "{1, 4, 0, 3, 2, 2, 5, 5}", 0);
    assert_eval_eq("Cases[{f[{a, b}], f[{a}], g[{a}], f[{a, b, c, d}]}, f[x_] :> Length[x]]", "{2, 1, 4}", 0);
}

void test_position() {
    assert_eval_eq("Position[{a,b,a,a,b,c,b},b]", "{{2}, {5}, {7}}", 0);
    assert_eval_eq("Position[{{a,a,b},{b,a,a},{a,b,a}},b]", "{{1, 3}, {2, 1}, {3, 2}}", 0);
    assert_eval_eq("Position[{1+x^2,5,x^4,a+(1+x^2)^2},x^_]", "{{1, 2}, {3}, {4, 2, 1, 2}}", 0);
    assert_eval_eq("Position[{1+x^2,5,x^4,a+(1+x^2)^2},x^_,2]", "{{1, 2}, {3}}", 0);
    assert_eval_eq("Position[{a,b,a,a,b,c,b,a,b},b,1,2]", "{{2}, {5}}", 0);
    assert_eval_eq("Position[f[g[h[x]]],_,Infinity]", "{{0}, {1, 0}, {1, 1, 0}, {1, 1, 1}, {1, 1}, {1}}", 0);
    assert_eval_eq("Position[f[a,b,b,a],b]", "{{2}, {3}}", 0);
    assert_eval_eq("Position[x^2+y^2,Power]", "{{1, 0}, {2, 0}}", 0);
    assert_eval_eq("Position[x^2+y^2,Power,Heads->False]", "{}", 0);
}

void test_count() {
    assert_eval_eq("Count[{a,b,a,a,b,c,b},b]", "3", 0);
    assert_eval_eq("Count[{a,2,a,a,1,c,b,3,3},_Integer]", "4", 0);
    assert_eval_eq("Count[{a,b,a,a,b,c,b,a,a},Except[b]]", "6", 0);
    assert_eval_eq("Count[{{a,a,b},b,{a,b,a}},b,2]", "3", 0);
    assert_eval_eq("Count[{{a,a,b},b,{a,b,a}},b,{2}]", "2", 0);
    assert_eval_eq("Count[x^3+1.5x^2+Pi x +7,_?NumberQ,-1]", "4", 0);
    /* -1 is levels {1, -1}: level 0 is excluded (Level[5, -1] is {}) */
    assert_eval_eq("Count[5,_?NumberQ,-1]", "0", 0);
    /* {0, -1}: level 0 and depth >= 1 -- the atom 5 itself (verified against the reference). */
    assert_eval_eq("Count[5,_?NumberQ,{0,-1}]", "1", 0);
}

void test_delete_cases() {
    /* Documented examples from the spec. */
    assert_eval_eq("DeleteCases[{1, 1, x, 2, 3, y, 9, y}, _Integer]", "{x, y, y}", 0);
    assert_eval_eq("DeleteCases[_Integer][{1, 1, x, 2, 3, y, 9, y}]", "{x, y, y}", 0);
    assert_eval_eq("DeleteCases[{1, f[2, 3], 4}, f, {2}, Heads -> True]", "{1, 2, 3, 4}", 0);

    /* Default levelspec is {1}: only level-1 elements are tested. */
    assert_eval_eq("DeleteCases[{a, b, b, a, b, c, b}, b]", "{a, a, c}", 0);
    assert_eval_eq("DeleteCases[{1, 2, 3, x, y, z}, _Symbol]", "{1, 2, 3}", 0);
    assert_eval_eq("DeleteCases[{1, 2, 3, x, y, z}, _Integer]", "{x, y, z}", 0);

    /* Nothing matches -- unchanged copy. */
    assert_eval_eq("DeleteCases[{1, 2, 3}, _Real]", "{1, 2, 3}", 0);
    /* Empty list is preserved. */
    assert_eval_eq("DeleteCases[{}, _Integer]", "{}", 0);

    /* Pattern matches against compound elements at level 1. */
    assert_eval_eq("DeleteCases[{f[1], g[2], f[3], h[4]}, f[_]]", "{g[2], h[4]}", 0);
    assert_eval_eq("DeleteCases[{{1, 2}, {2, 3}, {3, 4}}, {_, 3}]", "{{1, 2}, {3, 4}}", 0);
    assert_eval_eq("DeleteCases[{{1, 2}, {2}, {3, 4, 1}, {5, 4}, {3, 3}}, {_, _}]", "{{2}, {3, 4, 1}}", 0);

    /* DeleteCases works on arbitrary heads, not just List. */
    assert_eval_eq("DeleteCases[a + b + c, b]", "a + c", 0);
    assert_eval_eq("DeleteCases[f[1, 2, 3, 4], 2]", "f[1, 3, 4]", 0);

    /* levelspec: positive integer N = levels {1..N}. */
    assert_eval_eq("DeleteCases[{{1, 4, a, 0}, {b, 3, 2, 2}, {c, c, 5, 5}}, _Integer, 2]",
                   "{{a}, {b}, {c, c}}", 0);
    /* levelspec: explicit {n}. */
    assert_eval_eq("DeleteCases[{{a, a, b}, b, {a, b, a}}, b, {2}]", "{{a, a}, b, {a, a}}", 0);
    /* levelspec: {2} -- only level 2, top-level b is preserved. */
    assert_eval_eq("DeleteCases[{a, b, {a, b, c}}, b, {2}]", "{a, b, {a, c}}", 0);
    /* levelspec: Infinity / All -- all levels from 1 down. */
    assert_eval_eq("DeleteCases[{a, b, {a, b, {a, b}}}, b, Infinity]",
                   "{a, {a, {a}}}", 0);

    /* Count limit n. With levelspec {1}, only the first n level-1 matches are removed. */
    assert_eval_eq("DeleteCases[{1, 2, 3, 4, 5}, _Integer, {1}, 2]", "{3, 4, 5}", 0);
    assert_eval_eq("DeleteCases[{1, 2, 3, 4, 5}, _Integer, {1}, 0]", "{1, 2, 3, 4, 5}", 0);
    /* Limit larger than the number of matches: deletes all matches, no error. */
    assert_eval_eq("DeleteCases[{1, 2, x}, _Integer, {1}, 99]", "{x}", 0);

    /* Heads -> True deletes heads, behaving like FlattenAt. */
    assert_eval_eq("DeleteCases[{1, f[2, 3], 4}, f, {2}, Heads -> True]", "{1, 2, 3, 4}", 0);
    /* Heads -> False (default) leaves head matches alone. */
    assert_eval_eq("DeleteCases[{1, f[2, 3], 4}, f, {2}, Heads -> False]", "{1, f[2, 3], 4}", 0);
    assert_eval_eq("DeleteCases[{1, f[2, 3], 4}, f, {2}]", "{1, f[2, 3], 4}", 0);

    /* Test pattern semantics: matches based on the ORIGINAL expression
     * (Mathematica behaviour). An outer node that matches the pattern is
     * deleted even after its children have already been transformed. */
    assert_eval_eq("DeleteCases[{f[1, 2], f[3, f[4]]}, f[__], Infinity]", "{}", 0);
    assert_eval_eq("DeleteCases[{f[1, 2], f[3, f[4]]}, f[__], Infinity, 1]",
                   "{f[3, f[4]]}", 0);

    /* Operator form preserved across applications. */
    assert_eval_eq("DeleteCases[_Symbol][{1, x, 2, y, 3}]", "{1, 2, 3}", 0);

    /* PatternTest and Condition guards. */
    assert_eval_eq("DeleteCases[{1, 2, 3, 4, 5, 6}, _?EvenQ]", "{1, 3, 5}", 0);
    assert_eval_eq("DeleteCases[{1, 2, 3, 4, 5}, x_ /; x > 2]", "{1, 2}", 0);

    /* Negative levelspec: level -1 = atomic leaves. */
    assert_eval_eq("DeleteCases[{1, {2, 3}, 4}, _Integer, {-1}]", "{{}}", 0);
}

void test_memberq() {
    assert_eval_eq("MemberQ[{1,3,4,1,2},2]", "True", 0);
    assert_eval_eq("MemberQ[{1,3,4,1,5},2]", "False", 0);
    assert_eval_eq("MemberQ[{x^2,y^2,x^3},x^_]", "True", 0);
    assert_eval_eq("MemberQ[{{1,1,3,0},{2,1,2,2}},0,2]", "True", 0);
    assert_eval_eq("MemberQ[{{1,1,3,0},{2,1,2,2}},0]", "False", 0);
    assert_eval_eq("MemberQ[Table[Mod[2^i,7],{i,10}],1]", "True", 0);
    assert_eval_eq("MemberQ[f[a,b,c],b]", "True", 0);
    assert_eval_eq("MemberQ[f[a,b,c],d]", "False", 0);
    assert_eval_eq("MemberQ[1]", "Function[MemberQ[Slot[1], 1]]", 1);
    /* An atomic or exact compound form is compared, not matched; the
     * answers are those of the matcher: identical only, never numerically
     * equal, and a Flat/Orderless or association form still goes through
     * the matcher. */
    assert_eval_eq("{MemberQ[{1.}, 1], MemberQ[{1}, 1.], MemberQ[{x}, x], MemberQ[{\"a\"}, \"a\"]}",
                   "{False, False, True, True}", 0);
    assert_eval_eq("{MemberQ[{1/2, f[x, {1}]}, f[x, {1}]], MemberQ[{f[x]}, x], "
                   "MemberQ[{f[x]}, x, Infinity], MemberQ[{1, 2}, 2, {0}]}",
                   "{True, False, True, False}", 0);
    assert_eval_eq("{MemberQ[{a + b}, b + a], MemberQ[{<|1 -> 2|>}, <|1 -> 2|>], "
                   "MemberQ[f[a, b], f, Heads -> True]}", "{True, True, True}", 0);
    assert_eval_eq("lst = Table[x[i], {i, 300}]; {MemberQ[lst, x[300]], MemberQ[lst, x[301]]}",
                   "{True, False}", 0);
}

/* Alternatives whose branches share a pattern name.  The branches are tried
 * in order; a name bound by a failed branch is unbound before the next one is
 * tried, so the second branch is free to bind it afresh; a name of a branch
 * not taken is Sequence[] on the right-hand side.  Each consumer reaches the
 * matcher by its own route (Cases, ReplaceAll, Replace, ReplaceList, MatchQ,
 * Position, Count, DeleteCases, FreeQ, Switch, DownValues, Dispatch, string
 * patterns), so each is pinned.  Every expected value was checked once
 * against the reference. */
void test_alternatives_shared_names() {
    /* every consumer */
    assert_eval_eq("Cases[{f[1], g[2]}, f[x_] | g[x_] :> x]", "{1, 2}", 0);
    assert_eval_eq("Cases[{f[1], g[2]}, f[x_] | g[x_] -> x]", "{1, 2}", 0);
    assert_eval_eq("Cases[{{f[1]}, {g[2]}}, f[x_] | g[x_] :> x, Infinity]", "{1, 2}", 0);
    assert_eval_eq("Cases[{f[1], g[2], f[3]}, f[x_] | g[x_] :> x, 1, 2]", "{1, 2}", 0);
    assert_eval_eq("{f[1], g[2]} /. (f[x_] | g[x_] :> x)", "{1, 2}", 0);
    assert_eval_eq("{f[1], g[2]} //. (f[x_] | g[x_] :> x)", "{1, 2}", 0);
    assert_eval_eq("{f[1], g[2]} /. Dispatch[{f[x_] | g[x_] :> x, h[y_] :> y}]", "{1, 2}", 0);
    assert_eval_eq("Replace[g[2], f[x_] | g[x_] :> x]", "2", 0);
    assert_eval_eq("Replace[{f[1], g[2]}, f[x_] | g[x_] :> x, {1}]", "{1, 2}", 0);
    assert_eval_eq("ReplaceList[f[1], f[x_] | f[y_] :> {x, y}]", "{{1}, {1}}", 0);
    assert_eval_eq("ReplaceList[p[1, 2], p[x_, _] | p[_, x_] :> x]", "{1, 2}", 0);
    assert_eval_eq("ReplaceList[q[a, b], q[x_, y_] | q[y_, x_] :> {x, y}]", "{{a, b}, {b, a}}", 0);
    assert_eval_eq("MatchQ[g[2], f[x_] | g[x_]]", "True", 0);
    assert_eval_eq("Position[{f[1], {g[2]}}, f[x_] | g[x_]]", "{{1}, {2, 1}}", 0);
    assert_eval_eq("Count[{f[1], g[2], h[3]}, f[x_] | g[x_]]", "2", 0);
    assert_eval_eq("Count[{f[1], {g[2]}}, f[x_] | g[x_], Infinity]", "2", 0);
    assert_eval_eq("DeleteCases[{f[1], g[2], h[3]}, f[x_] | g[x_]]", "{h[3]}", 0);
    assert_eval_eq("DeleteCases[{f[1], {g[2]}, h[3]}, f[x_] | g[x_], Infinity]", "{{}, h[3]}", 0);
    assert_eval_eq("FreeQ[{g[2]}, f[x_] | g[x_]]", "False", 0);
    assert_eval_eq("Select[{f[1], g[2], h[3]}, MatchQ[#, f[x_] | g[x_]] &]", "{f[1], g[2]}", 0);
    assert_eval_eq("Switch[g[5], f[x_] | g[x_], 1, _, 2]", "1", 0);
    assert_eval_eq("ClearAll[alth]; alth[f[x_] | g[x_]] := x; {alth[f[1]], alth[g[2]], alth[k[3]]}",
                   "{1, 2, alth[k[3]]}", 0);
    assert_eval_eq("ClearAll[alth]; alth[f[x_] | g[x_]] := {x}; alth[h[y_]] := y; "
                   "{alth[f[1]], alth[g[2]], alth[h[3]]}", "{{1}, {2}, 3}", 0);
    assert_eval_eq("ClearAll[alth]; alth[f[x_] | g[x_], x_] := x; {alth[f[1], 1], alth[g[2], 2], alth[g[2], 3]}",
                   "{1, 2, alth[g[2], 3]}", 0);
    assert_eval_eq("ClearAll[alth]; alth[x_, f[x_] | g[x_]] := x; {alth[1, f[1]], alth[2, g[2]], alth[2, g[3]]}",
                   "{1, 2, alth[2, g[3]]}", 0);
    assert_eval_eq("ClearAll[alth]; alth[p[x_, _] | p[_, x_]] /; x > 1 := x; "
                   "{alth[p[1, 2]], alth[p[2, 1]], alth[p[0, 0]]}", "{2, 2, alth[p[0, 0]]}", 0);
    /* the pattern held in a variable, under Module, with the name globally set */
    assert_eval_eq("Module[{x}, Cases[{f[1], g[2]}, f[x_] | g[x_] :> x]]", "{1, 2}", 0);
    assert_eval_eq("altp = f[x_] | g[x_]; Cases[{f[1], g[2]}, altp :> x]", "{1, 2}", 0);
    assert_eval_eq("x = 7; altr = Cases[{f[1], g[2]}, f[x_] | g[x_] :> x]; Clear[x]; altr", "{1, 2}", 0);
    /* string patterns */
    assert_eval_eq("StringCases[\"a1b22\", (x : DigitCharacter ..) | (\"b\" ~~ x : DigitCharacter ..) :> x]",
                   "{\"1\", \"22\"}", 0);

    /* nested Alternatives */
    assert_eval_eq("Cases[{f[g[1]], f[h[2]], k[3]}, f[g[x_] | h[x_]] | k[x_] :> x]", "{1, 2, 3}", 0);
    assert_eval_eq("Cases[{f[1], g[f[2]]}, f[x_] | g[f[x_]] | g[x_] :> x]", "{1, 2}", 0);
    assert_eval_eq("Cases[{f[1, 2], f[3, g[3]], f[4, h[4]]}, f[x_, g[x_] | h[x_]] :> x]", "{3, 4}", 0);

    /* different variable sets: the missing name is Sequence[] */
    assert_eval_eq("Cases[{f[1, 2], g[3]}, f[x_, y_] | g[x_] :> {x, y}]", "{{1, 2}, {3}}", 0);
    assert_eval_eq("Cases[{f[1, 2], g[3]}, f[x_, y_] | g[x_] :> Hold[x, y]]", "{Hold[1, 2], Hold[3]}", 0);
    assert_eval_eq("Cases[{g[3]}, f[x_, y_] | g[x_] :> Length[{y}]]", "{0}", 0);
    assert_eval_eq("Cases[{f[1, 2], g[3]}, f[x_, y_] | g[x_] :> f[y]]", "{f[2], f[]}", 0);
    assert_eval_eq("Cases[{f[1], g[2]}, f[x_] | g[x_] | h[y_] :> {x, y}]", "{{1}, {2}}", 0);
    assert_eval_eq("ReplaceList[s[1, 2], s[x_ | y_, x_ | y_] :> {x, y}]", "{{1, 2}, {2, 1}}", 0);
    assert_eval_eq("Cases[{f[1, 2], g[2, 3]}, f[x_, y_] | g[y_, x_] :> {x, y}]", "{{1, 2}, {3, 2}}", 0);

    /* Condition / PatternTest inside a branch, and over the whole alternation */
    assert_eval_eq("Cases[{f[1], f[-1], g[-2]}, (f[x_] /; x > 0) | g[x_] :> x]", "{1, -2}", 0);
    assert_eval_eq("Cases[{f[1], g[2]}, (f[x_] /; x > 1) | (g[x_] /; x > 1) :> x]", "{2}", 0);
    assert_eval_eq("Cases[{f[1], g[2]}, f[x_?(# > 1 &)] | g[x_] :> x]", "{2}", 0);
    assert_eval_eq("Cases[{p[1, 2], p[2, 1]}, (p[x_, _] | p[_, x_]) /; x > 1 :> x]", "{2, 2}", 0);
    assert_eval_eq("Cases[{f[1, 2], g[2, 1]}, f[x_, y_] | g[y_, x_] /; x < y :> {x, y}]",
                   "{{1, 2}, {1, 2}}", 0);

    /* a name repeated within a branch */
    assert_eval_eq("Cases[{f[1, 1], f[1, 2], g[2, 2]}, f[x_, x_] | g[x_, x_] :> x]", "{1, 2}", 0);
    assert_eval_eq("Cases[{f[1, 2], f[2, 2]}, f[x_, x_] | f[x_, _] :> x]", "{1, 2}", 0);
    assert_eval_eq("Cases[{f[g[1], 2], f[g[2], 2]}, f[g[x_], x_] | f[g[_], x_] :> x]", "{2, 2}", 0);
    assert_eval_eq("{f[1, 1], f[1, 2]} /. f[x_, x_] | f[x_, y_] :> {x}", "{{1}, {1}}", 0);
    assert_eval_eq("Cases[{{f[1], g[1]}, {g[2], f[2]}, {g[1], g[2]}}, {f[x_] | g[x_], f[x_] | g[x_]} :> x]",
                   "{1, 2}", 0);
    assert_eval_eq("Cases[{s[1, 1, 1], s[1, 2, 2], s[1, 2, 1]}, s[x_, (y_ | x_) ..] :> {x, y}]",
                   "{{1, 1}, {1, 2}, {1, 2}}", 0);

    /* Orderless / Flat heads in a branch */
    assert_eval_eq("Cases[{a + b, c d}, (x_ + _) | (x_ _) :> x]", "{b, d}", 0);
    assert_eval_eq("Cases[{1 + a, 2 b}, (x_Integer + _) | (x_Integer _) :> x]", "{1, 2}", 0);
    assert_eval_eq("Cases[{Sin[1] + 2, 3 Cos[4]}, (x_?NumericQ + _) | (_ x_Cos) :> x]", "{Sin[1], Cos[4]}", 0);
    assert_eval_eq("ReplaceList[f[1] + g[2] + h[2], (f[x_] | g[x_]) + h[x_] + r___ :> {x, {r}}]",
                   "{{2, {f[1]}}}", 0);
    assert_eval_eq("Cases[{f[1] + g[2] + h[2], f[3] + h[3]}, (f[x_] | g[x_]) + h[x_] + ___ :> x]", "{2, 3}", 0);
    assert_eval_eq("SetAttributes[altoo, Orderless]; "
                   "Cases[{altoo[1, a], altoo[b, 2]}, altoo[x_Integer, _] | altoo[_, x_Symbol] :> x]", "{1, 2}", 0);
    assert_eval_eq("SetAttributes[altff, Flat]; Cases[{altff[1, 2, 3]}, altff[x_, 3] | altff[1, x_] :> x]",
                   "{altff[1, 2]}", 0);

    /* negative cases: no branch matches, or the shared name is inconsistent */
    assert_eval_eq("Cases[{h[1], f[1, 2]}, f[x_] | g[x_] :> x]", "{}", 0);
    assert_eval_eq("MatchQ[h[2], f[x_] | g[x_]]", "False", 0);
    assert_eval_eq("MatchQ[{f[1], g[2]}, {f[x_] | g[x_], f[x_] | g[x_]}]", "False", 0);
    assert_eval_eq("MatchQ[{g[1], f[1]}, {f[x_] | g[x_], f[x_] | g[x_]}]", "True", 0);
    assert_eval_eq("Cases[{f[1, 2], f[3, g[4]]}, f[x_, g[x_] | h[x_]] :> x]", "{}", 0);
    assert_eval_eq("Cases[{f[1], g[1]}, (f[x_] /; x > 1) | (g[x_] /; x > 1) :> x]", "{}", 0);
    assert_eval_eq("Position[{h[1], f[1, 2]}, f[x_] | g[x_]]", "{}", 0);
    assert_eval_eq("Count[{h[1], f[1, 2]}, f[x_] | g[x_]]", "0", 0);
}

int main() {
    symtab_init();
    core_init();
    
    TEST(test_cases);
    TEST(test_delete_cases);
    TEST(test_position);
    TEST(test_count);
    TEST(test_memberq);
    TEST(test_alternatives_shared_names);
    
    printf("All patterns tests passed!\n");
    symtab_clear();
    return 0;
}