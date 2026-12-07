/* test_issue_146.c
 *
 * GitHub #146: an empty option list.  OptionQ already said {} (and {{}}) is an
 * option argument -- a rule, or a list of rules nested to any depth, the empty
 * list included -- but two layers disagreed with it:
 *
 *  - The matcher: OptionsPattern[] matched an argument run inside f[...], yet
 *    against ONE expression it fell through to structural comparison, so
 *    MatchQ[{}, OptionsPattern[{}]] -- and even MatchQ[{a -> 1},
 *    OptionsPattern[]] -- was False.  An unnamed OptionsPattern[] /; c failed
 *    the same way.
 *  - The level-spec heads: Cases, Count, DeleteCases, Position, FreeQ,
 *    MemberQ, Level, FirstCase, Replace and the Map family took only a bare
 *    rule as an option, so Cases[{p}, p, {}] read {} as a bad level spec,
 *    Cases[{p}, p, Infinity, {}] as a bad count, Level[e, {1}, {}] applied {}
 *    as a head, and a list {Heads -> True} was ignored; past the last
 *    positional slot the arity layer rejected {} (Count[{p}, p, Infinity, {}]).
 *
 * Expected values are the reference kernel's (InputForm strings).
 */

#include "test_utils.h"
#include "core.h"
#include "expr.h"
#include "eval.h"
#include "parse.h"
#include "symtab.h"

#include <stdio.h>

static void eq_if(const char* e, const char* expected) {
    char buf[2048], quoted[2048];
    snprintf(buf, sizeof buf, "ToString[%s, InputForm]", e);
    snprintf(quoted, sizeof quoted, "\"%s\"", expected);   /* a String prints quoted */
    assert_eval_eq(buf, quoted, 0);
}

static void test_issue_verbatim(void) {
    assert_eval_eq("Cases[{p}, p, Infinity, {}] === Cases[{p}, p, {}] === {p}", "True", 0);
    assert_eval_eq("MatchQ[{}, OptionsPattern[{}]]", "True", 0);
}

static void test_optionspattern_single_expression(void) {
    eq_if("MatchQ[{}, OptionsPattern[]]", "True");
    eq_if("MatchQ[{a -> 1}, OptionsPattern[]]", "True");
    eq_if("MatchQ[a -> 1, OptionsPattern[]]", "True");
    eq_if("MatchQ[{{a -> 1}, {}}, OptionsPattern[]]", "True");
    eq_if("MatchQ[{{}}, OptionsPattern[]]", "True");
    eq_if("MatchQ[{a :> 1, \"s\" -> 2}, OptionsPattern[]]", "True");
    eq_if("MatchQ[{c -> 2}, OptionsPattern[{c -> 1}]]", "True");
    /* not options */
    eq_if("MatchQ[x, OptionsPattern[]]", "False");
    eq_if("MatchQ[{a -> 1, x}, OptionsPattern[]]", "False");
    eq_if("MatchQ[{{a}}, OptionsPattern[]]", "False");
    eq_if("MatchQ[{1 -> 2}, OptionsPattern[]]", "False");
    /* under a condition, named or not */
    eq_if("MatchQ[{}, OptionsPattern[] /; True]", "True");
    eq_if("MatchQ[{}, OptionsPattern[{}] /; True]", "True");
    eq_if("MatchQ[{a -> 1}, (o:OptionsPattern[]) /; o =!= {}]", "True");
    eq_if("MatchQ[{}, (o:OptionsPattern[]) /; o =!= {}]", "False");
    /* a name binds the whole expression */
    eq_if("ReplaceAll[{a -> 1}, o:OptionsPattern[] :> {o}]", "{{a -> 1}}");
    eq_if("{} /. OptionsPattern[] -> z", "z");
    eq_if("Cases[{{}, {a -> 1}, x, b :> 2, {{}}}, OptionsPattern[]]",
          "{{}, {a -> 1}, b :> 2, {{}}}");
    eq_if("Cases[{x -> 1, {}, 3}, o : OptionsPattern[] :> {o}]", "{{x -> 1}, {{}}}");
    /* the argument-run forms are unchanged */
    eq_if("MatchQ[f[{}], f[OptionsPattern[]]]", "True");
    eq_if("MatchQ[f[], f[OptionsPattern[]]]", "True");
    eq_if("MatchQ[f[{}], f[x_, OptionsPattern[]]]", "True");
    eq_if("Module[{h}, Options[h] = {a -> 0}; h[OptionsPattern[]] := OptionValue[a]; "
          "{h[{}], h[{{a -> 3}}], h[]}]", "{0, 3, 0}");
}

static void test_level_spec_heads(void) {
    /* an empty or nested option list is not a level spec, count or function */
    eq_if("Cases[{p}, p, {{}}]", "{p}");
    eq_if("Cases[{p}, p, {}, {}]", "{p}");
    eq_if("Cases[{p}, p, {1}, {}]", "{p}");
    eq_if("Cases[{p}, p, Infinity, 1, {}]", "{p}");
    eq_if("Cases[{p}, p, {}, Heads -> True]", "{p}");
    eq_if("Count[{p}, p, {}]", "1");
    eq_if("Count[{p}, p, Infinity, {}]", "1");
    eq_if("DeleteCases[{p}, p, {}]", "{}");
    eq_if("DeleteCases[{p}, p, Infinity, {}]", "{}");
    eq_if("DeleteCases[{p}, p, Infinity, 1, {}]", "{}");
    eq_if("DeleteCases[{p, q}, p, {1}, {}]", "{q}");
    eq_if("Position[{p}, p, {}]", "{{1}}");
    eq_if("Position[{p}, p, Infinity, {}]", "{{1}}");
    eq_if("Position[{p}, p, Infinity, 1, {}]", "{{1}}");
    eq_if("FreeQ[{p}, p, {}]", "False");
    eq_if("MemberQ[{p}, p, {}]", "True");
    eq_if("Level[{p}, {1}, {}]", "{p}");
    eq_if("FirstCase[{p}, p, d, Infinity, {}]", "p");
    eq_if("Replace[{x}, x -> 1, {}]", "{x}");
    eq_if("Map[g, {a}, {}]", "{g[a]}");
    /* a list of options is read, not ignored */
    eq_if("Cases[f[p], _Symbol, Infinity, {Heads -> True}]", "{f, p}");
    eq_if("Cases[f[p], _Symbol, {1}, 5, {Heads -> True}]", "{f, p}");
    eq_if("Count[f[p], f, {1}, {{Heads -> True}}]", "1");
    eq_if("Position[f[p], f, {0, 1}, 1, {Heads -> False}]", "{}");
    eq_if("DeleteCases[f[p], f, {0, 1}, {Heads -> True}]", "p");
    eq_if("Level[f[a], {1}, {Heads -> True}]", "{f, a}");
    /* still positional, and still an error where it is one */
    eq_if("Level[a + b, {1}, g]", "g[a, b]");
    eq_if("Replace[x, {}]", "x");
    eq_if("Cases[{1, 2, 3}, _Integer, {1}, 2]", "{1, 2}");
    eq_if("Count[{p}, p, Infinity, 7]", "Count[{p}, p, Infinity, 7]");
    eq_if("Cases[{p}, p, Infinity, {a}]", "Cases[{p}, p, Infinity, {a}]");
    eq_if("Select[{p}, True &, {}]", "Select[{p}, True &, {}]");
    /* OptionQ agrees (one predicate now backs all of these) */
    eq_if("{OptionQ[{}], OptionQ[{{}}], OptionQ[{a}], OptionQ[a -> 1]}",
          "{True, True, False, True}");
}

int main(void) {
    symtab_init();
    core_init();
    test_load_init_m();
    TEST(test_issue_verbatim);
    TEST(test_optionspattern_single_expression);
    TEST(test_level_spec_heads);
    printf("All issue #146 tests passed.\n");
    return 0;
}
