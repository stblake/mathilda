/* test_options.c — Options, SetOptions, OptionValue, and OptionsPattern. */
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include "expr.h"
#include "parse.h"
#include "eval.h"
#include "symtab.h"
#include "core.h"
#include "print.h"

static int failures = 0;

/* Evaluate `input`; assert its printed form equals `expected`. Uses exit-on-
 * fail rather than libc assert so it still fires under -DNDEBUG. */
static void chk(const char* input, const char* expected) {
    Expr* parsed = parse_expression(input);
    if (!parsed) { fprintf(stderr, "FAIL (parse): %s\n", input); failures++; return; }
    Expr* val = evaluate(parsed);
    expr_free(parsed);
    char* s = expr_to_string(val);
    if (strcmp(s, expected) != 0) {
        fprintf(stderr, "FAIL: %s\n  Expected: %s\n  Actual:   %s\n", input, expected, s);
        failures++;
    } else {
        printf("PASS: %s -> %s\n", input, s);
    }
    free(s);
    expr_free(val);
}

/* Evaluate and discard (for definitions / side effects). */
static void run(const char* input) {
    Expr* parsed = parse_expression(input);
    if (!parsed) { fprintf(stderr, "FAIL (parse): %s\n", input); failures++; return; }
    Expr* val = evaluate(parsed);
    expr_free(parsed);
    expr_free(val);
}

int main(void) {
    symtab_init();
    core_init();

    /* ---- Options[sym]: empty, then assigned ---- */
    chk("Options[fa]", "{}");
    chk("Options[fa] = {a -> 1, b -> 2}", "{a -> 1, b -> 2}");
    chk("Options[fa]", "{a -> 1, b -> 2}");

    /* ---- registered builtin defaults (comprehensive sweep) ---- */
    chk("Options[LinearSolve]", "{Method -> Automatic, Modulus -> 0, ZeroTest -> Automatic}");
    chk("Options[NSeries]", "{Radius -> 1.0, WorkingPrecision -> MachinePrecision, "
                            "AccuracyGoal -> MachinePrecision, PrecisionGoal -> Automatic}");
    /* Symbolic builtins now carry their honored options (was empty {}).
     * Integrate carries the measured TimeConstraint -> 3 cascade budget
     * (INTEGRATE_DEFAULT_TIME_CONSTRAINT; registered in src/options_builtin.c). */
    chk("Options[Integrate]", "{Assumptions :> $Assumptions, GenerateConditions -> Automatic, GeneratedParameters -> None, "
        "PrincipalValue -> False, Method -> Automatic, TimeConstraint -> 3}");
    chk("Options[Limit]", "{Direction -> Automatic, Assumptions -> Automatic, Method -> Automatic}");
    chk("Options[D]", "{NonConstants -> {}}");
    chk("Options[GroebnerBasis]",
        "{MonomialOrder -> Lexicographic, CoefficientDomain -> Rationals, "
        "Method -> Automatic, Sort -> False, Modulus -> 0, ParameterVariables -> {}}");
    chk("Options[Eigenvalues]", "{Cubics -> False, Method -> Automatic, Quartics -> False, ZeroTest -> Automatic}");
    chk("Options[FactorInteger]", "{GaussianIntegers -> False, Method -> Automatic}");
    chk("Options[SingularValueDecomposition]",
        "{Tolerance -> Automatic, TargetStructure -> \"Dense\"}");
    /* Heads default differs across the structural family. */
    chk("Options[Cases]", "{Heads -> False}");
    chk("Options[Position]", "{Heads -> True}");
    chk("Options[Interpolation]",
        "{InterpolationOrder -> 3, Method -> Automatic, PeriodicInterpolation -> False}");
    /* OptionValue resolves a registered default with no explicit options. */
    chk("OptionValue[Cases, Heads]", "False");
    chk("OptionValue[Eigenvalues, Cubics]", "False");
    /* SetOptions edits a registered default in place. */
    /* SetOptions edits Method in place; the registered TimeConstraint default stays. */
    chk("SetOptions[Integrate, Method -> \"RischTranscendental\"]",
        "{Assumptions :> $Assumptions, GenerateConditions -> Automatic, GeneratedParameters -> None, "
        "PrincipalValue -> False, Method -> \"RischTranscendental\", TimeConstraint -> 3}");
    chk("Options[Integrate]", "{Assumptions :> $Assumptions, GenerateConditions -> Automatic, GeneratedParameters -> None, "
        "PrincipalValue -> False, Method -> \"RischTranscendental\", TimeConstraint -> 3}");

    /* ---- Options[obj, name] / Options[obj, {names}] ---- */
    chk("Options[fa, a]", "{a -> 1}");
    chk("Options[fa, {a, b}]", "{a -> 1, b -> 2}");
    chk("Options[fa, zzz]", "{}");

    /* ---- Options[expr]: explicit options of a compound expression ---- */
    chk("Options[Graphics[Circle[], Axes -> True, PlotRange -> All]]",
        "{Axes -> True, PlotRange -> All}");

    /* ---- SetOptions: update existing, return new list, leave unknown ---- */
    chk("SetOptions[fa, a -> 9]", "{a -> 9, b -> 2}");
    chk("Options[fa]", "{a -> 9, b -> 2}");
    /* Unknown option: emits SetOptions::optnf and stays unevaluated. */
    chk("SetOptions[fa, c -> 2]", "SetOptions[fa, c -> 2]");
    chk("Options[fa]", "{a -> 9, b -> 2}");       /* unchanged after the error */

    /* ---- AppendTo / PrependTo grow the option list, then SetOptions works ---- */
    chk("AppendTo[Options[fa], c -> 3]", "{a -> 9, b -> 2, c -> 3}");
    chk("SetOptions[fa, c -> 4]", "{a -> 9, b -> 2, c -> 4}");
    chk("PrependTo[Options[fa], z -> 0]", "{z -> 0, a -> 9, b -> 2, c -> 4}");

    /* ---- OptionValue explicit forms ---- */
    chk("OptionValue[fb, {a -> 5}, a]", "5");
    chk("OptionValue[fb, {a -> 5}, a, Hold]", "Hold[5]");
    chk("OptionValue[fb, {a -> 5}, \"a\"]", "5");  /* string/symbol name interchangeable */
    run("Options[fb] = {a -> 1, b -> 2}");
    chk("OptionValue[fb, a]", "1");                /* falls back to Options[fb] defaults */
    chk("OptionValue[fb, {a -> 7}, b]", "2");      /* explicit miss -> default */

    /* ---- End-to-end OptionsPattern + OptionValue ---- */
    run("Options[g] = {a -> 1, b -> 2}");
    run("g[OptionsPattern[]] := {OptionValue[a], OptionValue[b]}");
    chk("g[]", "{1, 2}");
    chk("g[a -> 17]", "{17, 2}");
    chk("g[b -> 18]", "{1, 18}");
    chk("g[a -> 17, b -> 18]", "{17, 18}");
    chk("{g[], g[a -> 17], g[b -> 18], g[a -> 17, b -> 18]}",
        "{{1, 2}, {17, 2}, {1, 18}, {17, 18}}");
    /* A non-option argument does not match the OptionsPattern rule. */
    chk("g[x]", "g[x]");
    /* Options passed as a list are flattened by OptionsPattern. */
    chk("g[{a -> 3, b -> 4}]", "{3, 4}");

    /* ---- OptionsPattern after a fixed argument ---- */
    run("Options[h] = {opt -> 0}");
    run("h[x_, OptionsPattern[]] := {x, OptionValue[opt]}");
    chk("h[5]", "{5, 0}");
    chk("h[5, opt -> 9]", "{5, 9}");

    /* ---- A9: OptionsPattern[other] resolves unpassed-option DEFAULTS against
     * `other`'s Options, not the enclosing head's own. ---- */
    run("Options[oiInner] = {\"opt\" -> 111}");
    run("Options[oiOuter] = {\"opt\" -> 999}");
    run("oiInner[OptionsPattern[]] := OptionValue[\"opt\"]");
    run("oiOuter[OptionsPattern[oiInner]] := OptionValue[\"opt\"]");
    chk("oiOuter[]", "111");                 /* default from oiInner, not oiOuter (999) */
    chk("oiOuter[\"opt\" -> 5]", "5");        /* an explicitly passed option still wins */
    chk("oiInner[]", "111");                  /* bare OptionsPattern[] unaffected */

    /* ---- OptionValue inside a /; guard: `lhs := rhs /; cond` stores cond in
     * the pattern, so it is evaluated by the matcher before the RHS exists;
     * it must see the same OptionValue context as the RHS. ---- */
    run("Options[ovg] = {o -> 1}");
    run("ovg[x_, OptionsPattern[]] := x /; OptionValue[o] == 1");
    chk("{ovg[3], ovg[3, o -> 1], ovg[3, o -> 2]}", "{3, 3, ovg[3, o -> 2]}");
    run("Options[ovk] = {o -> 1, p -> 2}");
    run("ovk[x_, OptionsPattern[]] := {x, OptionValue[p]} /; MatchQ[OptionValue[o], _Integer?Positive]");
    chk("{ovk[5], ovk[5, p -> 9], ovk[5, o -> -1]}", "{{5, 2}, {5, 9}, ovk[5, o -> -1]}");
    /* A failing guard falls through to the next rule. */
    run("Options[ovf] = {mode -> \"a\"}");
    run("ovf[x_, OptionsPattern[]] := {\"a\", x} /; OptionValue[mode] === \"a\"");
    run("ovf[x_, OptionsPattern[]] := {\"other\", x}");
    chk("{ovf[1], ovf[1, mode -> \"b\"]}", "{{\"a\", 1}, {\"other\", 1}}");
    /* The FeynCalc MemSet shape: the default option drives the guard. */
    run("Options[ovm] = {budget -> 100}");
    run("ovm[x_, OptionsPattern[]] := x^2 /; MatchQ[OptionValue[budget], _Integer?NonNegative]");
    chk("{ovm[3], ovm[3, budget -> -1]}", "{9, ovm[3, budget -> -1]}");

    /* ---- OptionQ ---- */
    chk("{OptionQ[a -> 1], OptionQ[a :> 1], OptionQ[\"a\" -> 1], OptionQ[{a -> 1, b :> 2}]}",
        "{True, True, True, True}");
    chk("{OptionQ[{}], OptionQ[{{}}], OptionQ[{{a -> 1}, {b -> 2}}], OptionQ[{a -> 1, {b -> 2}}]}",
        "{True, True, True, True}");
    chk("{OptionQ[{a -> 1, 3}], OptionQ[3], OptionQ[x], OptionQ[1 -> 2], OptionQ[f[x] -> 2]}",
        "{False, False, False, False, False}");
    chk("OptionQ[<|a -> 1|>]", "False");
    chk("Quiet[OptionQ[a -> 1, b -> 2]]", "OptionQ[a -> 1, b -> 2]");
    chk("Check[OptionQ[], \"msg\"]", "\"msg\"");
    chk("Attributes[OptionQ]", "{Protected}");
    /* opts___?OptionQ -- the idiom the head exists for. */
    run("oq[x_, o___?OptionQ] := {x, o}");
    chk("{oq[1, a -> 2], oq[1], oq[1, a -> 2, {b -> 3}]}", "{{1, a -> 2}, {1}, {1, a -> 2, {b -> 3}}}");
    chk("oq[1, 2]", "oq[1, 2]");

    /* ---- FilterRules ---- */
    run("Options[frg] = {p -> 1, q -> 2}");
    chk("FilterRules[{a -> 1, b -> 2}, a]", "{a -> 1}");
    chk("FilterRules[{a -> 1, b -> 2, c :> 3}, {a, c}]", "{a -> 1, c :> 3}");
    chk("FilterRules[{a -> 1, b -> 2}, Except[a]]", "{b -> 2}");
    chk("FilterRules[{a -> 1, b -> 2}, Except[{a}]]", "{b -> 2}");
    chk("FilterRules[{a -> 1, b -> 2}, Except[a | b]]", "{}");
    chk("FilterRules[{a -> 1}, Except[a, b]]", "{}");
    chk("FilterRules[{a -> 1, b -> 2}, Options[frg]]", "{}");
    chk("FilterRules[{p -> 1, b -> 2}, Options[frg]]", "{p -> 1}");
    chk("FilterRules[{p -> 1, b -> 2}, Except[Options[frg]]]", "{b -> 2}");
    chk("FilterRules[{a -> 1, b -> 2}, p -> 7]", "{}");
    /* Names compare across strings and symbols. */
    chk("FilterRules[{a -> 1, \"b\" -> 2}, \"b\"]", "{\"b\" -> 2}");
    chk("FilterRules[{a -> 1, \"b\" -> 2}, b]", "{\"b\" -> 2}");
    chk("FilterRules[{\"a\" -> 1, b -> 2}, a]", "{\"a\" -> 1}");
    /* Patterns match the left-hand side. */
    chk("FilterRules[{a -> 1, b -> 2}, _]", "{a -> 1, b -> 2}");
    chk("FilterRules[{a -> 1, b -> 2}, a | b]", "{a -> 1, b -> 2}");
    chk("FilterRules[{a -> 1, b -> 2}, x_ /; x === b]", "{b -> 2}");
    chk("FilterRules[{1 -> 2, a -> 1}, 1]", "{1 -> 2}");
    chk("FilterRules[{f[x] -> 2, a -> 1}, f[_]]", "{f[x] -> 2}");
    /* Shapes: one rule, nested lists, duplicates kept, empty spec/rules. */
    chk("FilterRules[a -> 1, a]", "{a -> 1}");
    chk("FilterRules[{{a -> 1}, b -> 2}, a]", "{a -> 1}");
    chk("FilterRules[{a -> 1, a -> 2}, a]", "{a -> 1, a -> 2}");
    chk("FilterRules[{a -> 1, b -> 2}, {}]", "{}");
    chk("FilterRules[{}, a]", "{}");
    /* A non-rule element: FilterRules::rep, unevaluated. */
    chk("Quiet[FilterRules[{a -> 1, x, b -> 2}, a]]", "FilterRules[{a -> 1, x, b -> 2}, a]");
    chk("Check[FilterRules[{a -> 1, x, b -> 2}, a], \"msg\"]", "\"msg\"");
    chk("Quiet[FilterRules[3, a]]", "FilterRules[3, a]");
    chk("Check[FilterRules[{a -> 1}, a, b], \"msg\"]", "\"msg\"");
    chk("Attributes[FilterRules]", "{Protected}");

    if (failures) {
        fprintf(stderr, "\n%d test(s) FAILED\n", failures);
        return 1;
    }
    printf("\nAll options tests passed.\n");
    return 0;
}
