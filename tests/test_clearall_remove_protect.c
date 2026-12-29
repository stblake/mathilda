/* Tests for ClearAll, Remove, Protect, Unprotect.
 *
 * Cover, for each builtin:
 *   - core semantics (values/attributes/definition cleared, removed, or
 *     protection toggled);
 *   - the List-of-specs argument form (e.g. ClearAll[{a, b}]);
 *   - the Protected guard (ClearAll and Remove never touch a Protected
 *     symbol);
 *   - HoldAll (the symbol, not its value, is operated on);
 *   - the WL-faithful return values (Protect/Unprotect return the list of
 *     changed names; ClearAll/Remove return Null);
 *   - that the head symbols themselves carry the right attributes;
 *   - that protection actually blocks redefinition end-to-end;
 *   - basic memory hygiene under a tight define/clear loop.
 */

#include "core.h"
#include "eval.h"
#include "expr.h"
#include "parse.h"
#include "print.h"
#include "symtab.h"
#include "attr.h"
#include "test_utils.h"

#include <stdbool.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

/* Evaluate a statement for its side effects and discard the result. */
static void run(const char* input) {
    struct Expr* parsed = parse_expression(input);
    ASSERT(parsed != NULL);
    struct Expr* evaluated = evaluate(parsed);
    expr_free(parsed);
    expr_free(evaluated);
}

/* ------------------------------------------------------------------------
 *  ClearAll
 * ---------------------------------------------------------------------- */

static void test_clearall_clears_downvalues(void) {
    run("caF[x_]:=x^2");
    assert_eval_eq("caF[3]", "9", 0);
    assert_eval_eq("ClearAll[caF]", "Null", 0);
    /* DownValue gone -> symbol is inert again. */
    assert_eval_eq("caF[3]", "caF[3]", 0);
    assert_eval_eq("DownValues[caF]", "{}", 0);
}

static void test_clearall_clears_ownvalue(void) {
    run("caV = 42");
    assert_eval_eq("caV", "42", 0);
    run("ClearAll[caV]");
    assert_eval_eq("caV", "caV", 0);
}

static void test_clearall_clears_attributes(void) {
    run("caA[x_]:=x");
    run("SetAttributes[caA, Listable]");
    assert_eval_eq("Attributes[caA]", "{Listable}", 0);
    run("ClearAll[caA]");
    /* ClearAll, unlike Clear, also wipes attributes. */
    assert_eval_eq("Attributes[caA]", "{}", 0);
}

static void test_clearall_multiple_args(void) {
    run("caM1 = 1");
    run("caM2 = 2");
    run("ClearAll[caM1, caM2]");
    assert_eval_eq("caM1", "caM1", 0);
    assert_eval_eq("caM2", "caM2", 0);
}

static void test_clearall_list_spec(void) {
    run("caL1 = 1");
    run("caL2 = 2");
    run("ClearAll[{caL1, caL2}]");
    assert_eval_eq("caL1", "caL1", 0);
    assert_eval_eq("caL2", "caL2", 0);
}

static void test_clearall_skips_protected(void) {
    run("caP = 7");
    run("Protect[caP]");
    run("ClearAll[caP]");
    /* Protected -> ClearAll must not touch it. */
    assert_eval_eq("caP", "7", 0);
    run("Unprotect[caP]");
    run("ClearAll[caP]");
    assert_eval_eq("caP", "caP", 0);
}

static void test_clearall_does_not_break_builtin(void) {
    /* Plus is Protected; ClearAll[Plus] must be a no-op. */
    run("ClearAll[Plus]");
    assert_eval_eq("1 + 2", "3", 0);
}

static void test_clearall_returns_null(void) {
    assert_eval_eq("ClearAll[caNeverDefined]", "Null", 0);
}

/* ------------------------------------------------------------------------
 *  Remove
 * ---------------------------------------------------------------------- */

static void test_remove_symbol_value(void) {
    run("rmX = 2");
    assert_eval_eq("rmX", "2", 0);
    assert_eval_eq("Remove[rmX]", "Null", 0);
    assert_eval_eq("rmX", "rmX", 0);
}

static void test_remove_function(void) {
    run("rmF[x_]:=x + 1");
    assert_eval_eq("rmF[4]", "5", 0);
    run("Remove[rmF]");
    assert_eval_eq("rmF[4]", "rmF[4]", 0);
    assert_eval_eq("DownValues[rmF]", "{}", 0);
}

static void test_remove_recreates_clean(void) {
    /* After removal the name is reusable as a fresh, empty symbol. */
    run("rmR = 99");
    run("Remove[rmR]");
    assert_eval_eq("Attributes[rmR]", "{}", 0);
    run("rmR[y_]:=y^2");
    assert_eval_eq("rmR[5]", "25", 0);
}

static void test_remove_list_spec(void) {
    run("rmA = 1");
    run("rmB = 2");
    run("Remove[{rmA, rmB}]");
    assert_eval_eq("rmA", "rmA", 0);
    assert_eval_eq("rmB", "rmB", 0);
}

static void test_remove_skips_protected_builtin(void) {
    /* Times is Protected -> Remove must not delete it. */
    run("Remove[Times]");
    assert_eval_eq("3 * 4", "12", 0);
}

/* ------------------------------------------------------------------------
 *  Protect
 * ---------------------------------------------------------------------- */

static void test_protect_returns_changed_names(void) {
    run("ClearAll[prA, prB]");
    run("Unprotect[prA, prB]");
    assert_eval_eq("Protect[prA, prB]", "{\"prA\", \"prB\"}", 0);
    run("Unprotect[prA, prB]");
}

static void test_protect_already_protected_returns_empty(void) {
    run("Unprotect[prC]");
    run("Protect[prC]");
    /* Re-protecting an already-Protected symbol changes nothing. */
    assert_eval_eq("Protect[prC]", "{}", 0);
    run("Unprotect[prC]");
}

static void test_protect_sets_attribute(void) {
    run("Unprotect[prD]");
    run("Protect[prD]");
    assert_eval_eq("Attributes[prD]", "{Protected}", 0);
    run("Unprotect[prD]");
}

static void test_protect_blocks_redefinition(void) {
    run("prE[x_]:=x^2");
    run("Protect[prE]");
    /* This SetDelayed is blocked (prints prE::wrsym to stderr); the old
     * definition survives. */
    run("prE[x_]:=x^3");
    assert_eval_eq("prE[2]", "4", 0);
    run("Unprotect[prE]");
}

static void test_protect_list_spec(void) {
    run("Unprotect[prL1, prL2]");
    assert_eval_eq("Protect[{prL1, prL2}]", "{\"prL1\", \"prL2\"}", 0);
    run("Unprotect[prL1, prL2]");
}

/* ------------------------------------------------------------------------
 *  Unprotect
 * ---------------------------------------------------------------------- */

static void test_unprotect_returns_changed_names(void) {
    run("Protect[unA]");
    assert_eval_eq("Unprotect[unA]", "{\"unA\"}", 0);
}

static void test_unprotect_not_protected_returns_empty(void) {
    run("ClearAll[unB]");
    assert_eval_eq("Unprotect[unB]", "{}", 0);
}

static void test_unprotect_allows_redefinition(void) {
    run("unC[x_]:=x^2");
    run("Protect[unC]");
    run("unC[x_]:=x^3");     /* blocked */
    assert_eval_eq("unC[2]", "4", 0);
    run("Unprotect[unC]");
    run("unC[x_]:=x^3");     /* same pattern -> replaces in place */
    assert_eval_eq("unC[2]", "8", 0);
}

static void test_unprotect_then_protect_roundtrip(void) {
    run("ClearAll[unD]");
    assert_eval_eq("Protect[unD]", "{\"unD\"}", 0);
    assert_eval_eq("Unprotect[unD]", "{\"unD\"}", 0);
    assert_eval_eq("Attributes[unD]", "{}", 0);
}

/* Issue #103: 154 builtins (those seeded from attr.c's builtin_attrs[]
 * table) used to OR their seed attributes back in on every lookup, so
 * Unprotect reported success yet Attributes still listed Protected, and the
 * symbol stayed unassignable. Expectations checked against WL. */
static void test_unprotect_builtin_clears_protected(void) {
    assert_eval_eq("Unprotect[Sin]", "{\"Sin\"}", 0);
    assert_eval_eq("Attributes[Sin]", "{Listable, NumericFunction}", 0);
    assert_eval_eq("Protect[Sin]", "{\"Sin\"}", 0);
    assert_eval_eq("Attributes[Sin]", "{Listable, NumericFunction, Protected}", 0);

    assert_eval_eq("Unprotect[Hold]", "{\"Hold\"}", 0);
    assert_eval_eq("Attributes[Hold]", "{HoldAll}", 0);
    run("Protect[Hold]");
}

static void test_unprotect_builtin_allows_definition(void) {
    run("Unprotect[Sec]");
    run("Sec[42] = 7");
    assert_eval_eq("Sec[42]", "7", 0);
    run("Sec[42] =.");
    run("Protect[Sec]");
    assert_eval_eq("Sec[42]", "Sec[42]", 0);
}

static void test_clearattributes_builtin_takes_effect(void) {
    run("ClearAttributes[Cos, Protected]");
    assert_eval_eq("Attributes[Cos]", "{Listable, NumericFunction}", 0);
    run("SetAttributes[Cos, Protected]");
    assert_eval_eq("Attributes[Cos]", "{Listable, NumericFunction, Protected}", 0);

    run("ClearAttributes[Range, Listable]");
    assert_eval_eq("Attributes[Range]", "{Protected}", 0);
    run("SetAttributes[Range, Listable]");
    assert_eval_eq("Attributes[Range]", "{Listable, Protected}", 0);
}

/* Clearing Orderless on Plus / Times must actually stop the reordering: the
 * builtins sorted their output unconditionally, so b + a came back a + b.
 * Without Orderless, numbers still collect into one leading term and only
 * ADJACENT like terms combine. Every expectation is the reference's output;
 * the attributes are restored at the end so later tests see the default. */
static void test_clear_orderless_plus_times(void) {
    run("ClearAttributes[Plus, Orderless]");
    assert_eval_eq("b + a", "b + a", 0);
    assert_eval_eq("b + a + 1 + 2", "3 + b + a", 0);
    assert_eval_eq("Plus[b, a, b]", "b + a + b", 0);       /* not adjacent */
    assert_eval_eq("b + a + a", "b + 2 a", 0);             /* adjacent */
    assert_eval_eq("c + Plus[b, a]", "c + b + a", 0);      /* Flat */
    assert_eval_eq("Plus[b, a] + Plus[a, b]", "b + 2 a + b", 0);
    assert_eval_eq("b + a - b", "b + a - b", 0);
    assert_eval_eq("x^2 + x + x^2", "x^2 + x + x^2", 0);
    run("SetAttributes[Plus, Orderless]");
    assert_eval_eq("b + a", "a + b", 0);

    run("ClearAttributes[Times, Orderless]");
    assert_eval_eq("b a", "b a", 0);
    assert_eval_eq("b * a * 2 * 3", "6 b a", 0);
    assert_eval_eq("b a b", "b a b", 0);
    assert_eval_eq("b a^2 a", "b a^3", 0);
    assert_eval_eq("Times[b, 2, a]", "2 b a", 0);
    run("SetAttributes[Times, Orderless]");
    assert_eval_eq("b a", "a b", 0);
    assert_eval_eq("Attributes[Plus]",
                   "{Flat, Listable, NumericFunction, OneIdentity, Orderless, Protected}", 0);
}

/* ------------------------------------------------------------------------
 *  HoldAll behaviour (operate on the symbol, not its value)
 * ---------------------------------------------------------------------- */

static void test_holdall_protect_targets_symbol(void) {
    run("haX = 5");
    /* With HoldAll, Protect sees the symbol haX, not the value 5. */
    assert_eval_eq("Protect[haX]", "{\"haX\"}", 0);
    assert_eval_eq("Attributes[haX]", "{Protected}", 0);
    run("Unprotect[haX]");
    run("ClearAll[haX]");
}

/* ------------------------------------------------------------------------
 *  Head-symbol attributes
 * ---------------------------------------------------------------------- */

static void test_head_attributes(void) {
    assert_eval_eq("Attributes[ClearAll]", "{HoldAll, Protected}", 0);
    /* Remove is Locked in the reference too (issue #170). */
    assert_eval_eq("Attributes[Remove]", "{HoldAll, Locked, Protected}", 0);
    assert_eval_eq("Attributes[Protect]", "{HoldAll, Protected}", 0);
    assert_eval_eq("Attributes[Unprotect]", "{HoldAll, Protected}", 0);
}

/* ------------------------------------------------------------------------
 *  Memory hygiene
 * ---------------------------------------------------------------------- */

static void test_define_clear_loop(void) {
    for (int i = 0; i < 200; i++) {
        run("loopSym[x_]:=x^2 + x + 1");
        run("loopSym2 = {1, 2, 3, loopSym}");
        run("ClearAll[loopSym, loopSym2]");
    }
    assert_eval_eq("loopSym[1]", "loopSym[1]", 0);
}

static void test_remove_loop(void) {
    for (int i = 0; i < 200; i++) {
        run("rmLoop = {a, b, c}");
        run("rmLoop2[n_]:=n!");
        run("Remove[rmLoop, rmLoop2]");
    }
    assert_eval_eq("rmLoop", "rmLoop", 0);
}

/* Remove / ClearAll / Clear with string patterns: a string is resolved the
 * way Names resolves it ("x*", "ctx`*", "x@", a plain or context-qualified
 * name), so these act on every symbol Names[spec] lists. */
static void test_string_pattern_specs(void) {
    run("rpX1 = 5; rpX2 = 6; rpXy = 7; rpY1 = 8;");
    assert_eval_eq("Remove[\"Global`rpX*\"]; {Names[\"Global`rpX*\"], rpY1}", "{{}, 8}", 0);
    run("rpA1 = 1; rpA2 = 2;");
    assert_eval_eq("Remove[\"rpA*\"]; Names[\"rpA*\"]", "{}", 0);
    /* @ matches a run of characters that are not uppercase letters. */
    run("rpe1 = 1; rpeA = 2;");
    assert_eval_eq("Remove[\"rpe@\"]; Names[\"rpe*\"]", "{\"rpeA\"}", 0);
    /* A list of names, and a context-qualified plain name. */
    run("rpG1 = 1; rpG2 = 2;");
    assert_eval_eq("Remove[{\"rpG1\", \"Global`rpG2\"}]; Names[\"rpG*\"]", "{}", 0);
    /* Package symbols, by context. */
    run("BeginPackage[\"RPkg`\"];");
    run("rpk1 = 1;");
    run("rpk2 = 2;");
    run("EndPackage[];");
    assert_eval_eq("Names[\"RPkg`*\"]", "{\"rpk1\", \"rpk2\"}", 0);
    assert_eval_eq("Remove[\"RPkg`*\"]; Names[\"RPkg`*\"]", "{}", 0);
    /* No match: Remove::rmnsm.  Protected: Remove::rmptc, kept. */
    assert_eval_eq("Check[Remove[\"rpNoSuchSymbol*\"], \"msg\"]", "\"msg\"", 0);
    assert_eval_eq("Check[Remove[\"rpNoSuchSymbol\"], \"msg\"]", "\"msg\"", 0);
    run("rpP1 = 1; Protect[rpP1];");
    assert_eval_eq("Quiet[Remove[\"rpP*\"]]; Names[\"rpP*\"]", "{\"rpP1\"}", 0);
    assert_eval_eq("Check[Remove[\"rpP*\"], \"msg\"]", "\"msg\"", 0);
    run("Unprotect[rpP1]; Remove[rpP1];");
    assert_eval_eq("Quiet[Remove[\"Sin*\"]]; Sin[0]", "0", 0);
    /* ClearAll / Clear keep the symbols and drop their values. */
    run("rpB1 = 1; rpB2[x_] := x;");
    assert_eval_eq("ClearAll[\"rpB*\"]; {Names[\"rpB*\"], rpB1, rpB2[3]}",
                   "{{\"rpB1\", \"rpB2\"}, rpB1, rpB2[3]}", 0);
    run("rpC1 = 1;");
    assert_eval_eq("Clear[\"rpC*\"]; {Names[\"rpC*\"], rpC1}", "{{\"rpC1\"}, rpC1}", 0);
    /* Clear never touches a Protected symbol through a pattern. */
    assert_eval_eq("Clear[\"Pi\"]; N[Pi] > 3", "True", 0);
}

/* ------------------------------------------------------------------------
 *  ReadProtected and Locked (issue #170).  Expected values are the
 *  reference's, recorded as literals.
 * ---------------------------------------------------------------------- */

static void test_readprotected_recognised(void) {
    /* The issue's reproducer: True, and no SetAttributes::attnf. */
    assert_eval_eq("Check[SetAttributes[rpF, ReadProtected]; "
                   "MemberQ[Attributes[rpF], ReadProtected], \"msg\"]", "True", 0);
    assert_eval_eq("ClearAttributes[rpF, ReadProtected]; Attributes[rpF]", "{}", 0);
    assert_eval_eq("Attributes[rpF] = {ReadProtected, Listable}; Attributes[rpF]",
                   "{Listable, ReadProtected}", 0);
    /* The reference's canonical order, every attribute at once. */
    run("SetAttributes[rpAll, {ReadProtected, Listable, Protected, Orderless, Flat, HoldAll, "
        "NHoldAll, OneIdentity, Constant, Temporary, SequenceHold, NumericFunction, "
        "HoldAllComplete, Locked}]");
    assert_eval_eq("Attributes[rpAll]",
                   "{Constant, Flat, HoldAll, HoldAllComplete, Listable, Locked, NHoldAll, "
                   "NumericFunction, OneIdentity, Orderless, Protected, ReadProtected, "
                   "SequenceHold, Temporary}", 0);
    assert_eval_eq("Attributes[ReadProtected]", "{Protected}", 0);
    assert_eval_eq("Attributes[Locked]", "{Locked, Protected}", 0);
}

static void test_readprotected_hides_values(void) {
    run("rpG[x_] := x^2; rpG /: rpH[rpG] := 1; N[rpG] = 3.; Options[rpG] = {opt -> 1}; "
        "Default[rpG] = 7; rpG::usage = \"rpG is a test.\"");
    run("SetAttributes[rpG, ReadProtected]");
    /* Reference: Attributes, then Default, then Options; no rule lines (the
     * reference separates them with "\n \n", Mathilda with a blank line). */
    assert_eval_eq("ToString[Definition[rpG]] === \"Attributes[rpG] = {ReadProtected}\\n\\n"
                   "Default[rpG] = 7\\n\\nOptions[rpG] = {opt -> 1}\"", "True", 0);
    assert_eval_eq("StringFreeQ[ToString[Information[rpG]], \"x^2\" | \"rpH\" | \"3.\"]", "True", 0);
    assert_eval_eq("StringContainsQ[ToString[Information[rpG]], \"rpG is a test.\"]", "True", 0);
    assert_eval_eq("Information[rpG, LongForm -> False]", "\"rpG is a test.\"", 0);
    /* Evaluation and the *Values readers are unaffected. */
    assert_eval_eq("{rpG[3], rpH[rpG], DownValues[rpG], UpValues[rpG], Options[rpG]}",
                   "{9, 1, {HoldPattern[rpG[x_]] :> x^2}, {HoldPattern[rpH[rpG]] :> 1}, "
                   "{opt -> 1}}", 0);
    /* An OwnValue alone. */
    run("rpK = 5; SetAttributes[rpK, {ReadProtected, Listable}]");
    assert_eval_eq("ToString[Definition[rpK]]", "\"Attributes[rpK] = {Listable, ReadProtected}\"", 0);
    assert_eval_eq("rpK", "5", 0);
    /* Clearing the attribute shows the values again; Unprotect does not. */
    run("rpM[x_] := x; SetAttributes[rpM, {ReadProtected, Protected}]; Unprotect[rpM]");
    assert_eval_eq("ToString[Definition[rpM]]", "\"Attributes[rpM] = {ReadProtected}\"", 0);
    run("ClearAttributes[rpM, ReadProtected]");
    assert_eval_eq("ToString[Definition[rpM]]", "\"rpM[x_] := x\"", 0);
    assert_eval_eq("Names[\"rpM\"]", "{\"rpM\"}", 0);
    /* Builtins are not ReadProtected, RunProcess excepted (documented difference). */
    assert_eval_eq("MemberQ[Attributes[Information], ReadProtected]", "False", 0);
}

static void test_locked_attributes_frozen(void) {
    run("SetAttributes[lkF, {Listable, Locked}]");
    assert_eval_eq("Attributes[lkF]", "{Listable, Locked}", 0);
    assert_eval_eq("Check[SetAttributes[lkF, Orderless], \"failed\", Attributes::locked]", "\"failed\"", 0);
    assert_eval_eq("Check[ClearAttributes[lkF, Listable], \"failed\", Attributes::locked]", "\"failed\"", 0);
    assert_eval_eq("Check[ClearAttributes[lkF, Locked], \"failed\", Attributes::locked]", "\"failed\"", 0);
    assert_eval_eq("Check[SetAttributes[lkF, Locked], \"failed\", Attributes::locked]", "\"failed\"", 0);
    /* Attributes[s] = spec still returns spec, changing nothing. */
    assert_eval_eq("Quiet[Attributes[lkF] = {Flat}]", "{Flat}", 0);
    assert_eval_eq("Check[Attributes[lkF] = {}, \"failed\", Attributes::locked]", "\"failed\"", 0);
    assert_eval_eq("Quiet[SetAttributes[lkF, Orderless]]", "Null", 0);
    assert_eval_eq("Attributes[lkF]", "{Listable, Locked}", 0);
    /* Protect / Unprotect: {} with Protect::locked (that tag for both). */
    assert_eval_eq("Quiet[{Protect[lkF], Unprotect[lkF]}]", "{{}, {}}", 0);
    assert_eval_eq("Check[Unprotect[lkF], \"failed\", Protect::locked]", "\"failed\"", 0);
    assert_eval_eq("Attributes[lkF]", "{Listable, Locked}", 0);
    /* The values of an unprotected Locked symbol stay assignable. */
    run("lkF[x_] := x + 1");
    assert_eval_eq("lkF[2]", "3", 0);
    /* With several targets, the unlocked ones still change. */
    run("Quiet[SetAttributes[{lkU, lkF, lkW}, Flat]]");
    assert_eval_eq("Attributes[{lkU, lkF, lkW}]", "{{Flat}, {Listable, Locked}, {Flat}}", 0);
    /* Locked together with other attributes on a fresh symbol sets them all. */
    assert_eval_eq("SetAttributes[lkR, Flat]; SetAttributes[lkR, {Locked, Orderless}]; Attributes[lkR]",
                   "{Flat, Locked, Orderless}", 0);
    assert_eval_eq("Attributes[lkS] = {Locked, Listable}; Attributes[lkS]", "{Listable, Locked}", 0);
}

static void test_locked_clear_clearall_remove(void) {
    run("SetAttributes[lkC, {Listable, Locked}]; lkC = 3");
    /* Clear clears the values, keeping the attributes. */
    assert_eval_eq("Clear[lkC]; {lkC, Attributes[lkC]}", "{lkC, {Listable, Locked}}", 0);
    run("lkC[x_] := x + 2");
    /* ClearAll::locked, and nothing is cleared. */
    assert_eval_eq("Check[ClearAll[lkC], \"failed\", ClearAll::locked]", "\"failed\"", 0);
    assert_eval_eq("{Attributes[lkC], DownValues[lkC]}",
                   "{{Listable, Locked}, {HoldPattern[lkC[x_]] :> x + 2}}", 0);
    assert_eval_eq("Quiet[ClearAll[\"lkC*\"]]; lkC[1]", "3", 0);
    /* Remove::rmlck, before the Protected check. */
    assert_eval_eq("Check[Remove[lkC], \"failed\", Remove::rmlck]", "\"failed\"", 0);
    assert_eval_eq("Names[\"lkC\"]", "{\"lkC\"}", 0);
    run("SetAttributes[lkP, {Locked, Protected}]");
    assert_eval_eq("Check[ClearAll[lkP], \"failed\", ClearAll::wrsym]", "\"failed\"", 0);
    assert_eval_eq("Check[Remove[lkP], \"failed\", Remove::rmlck]", "\"failed\"", 0);
    assert_eval_eq("Attributes[lkP]", "{Locked, Protected}", 0);
}

static void test_locked_block(void) {
    run("SetAttributes[lkB, Locked]");
    assert_eval_eq("Check[Block[{lkB}, 1], \"failed\", Block::lockv]", "\"failed\"", 0);
    assert_eval_eq("Quiet[Block[{lkB}, 1]]", "Block[{lkB}, 1]", 0);
    assert_eval_eq("Check[Block[{lkB = 2}, lkB], \"failed\", Block::lockt]", "\"failed\"", 0);
    assert_eval_eq("{Table[lkB, {lkB, 2}], Module[{lkB}, 1], With[{lkB = 1}, lkB]}", "{{1, 2}, 1, 1}", 0);
}

static void test_locked_builtins(void) {
    /* The reference's Locked System symbols Mathilda has. */
    assert_eval_eq("Attributes[{List, True, False, I, Symbol, $Version, $VersionNumber, $Aborted}]",
                   "{{Locked, Protected}, {Locked, Protected}, {Locked, Protected}, "
                   "{Locked, Protected}, {Locked, Protected}, {Locked, Protected}, "
                   "{Locked, Protected}, {Locked, Protected}}", 0);
    assert_eval_eq("Check[Unprotect[True], \"failed\", Protect::locked]", "\"failed\"", 0);
    assert_eval_eq("Quiet[Unprotect[List]]", "{}", 0);
    assert_eval_eq("Check[SetAttributes[List, Flat], \"failed\", Attributes::locked]", "\"failed\"", 0);
    assert_eval_eq("{1, {2}}", "{1, {2}}", 0);
}

int main(void) {
    symtab_init();
    core_init();

    /* ClearAll */
    TEST(test_clearall_clears_downvalues);
    TEST(test_clearall_clears_ownvalue);
    TEST(test_clearall_clears_attributes);
    TEST(test_clearall_multiple_args);
    TEST(test_clearall_list_spec);
    TEST(test_clearall_skips_protected);
    TEST(test_clearall_does_not_break_builtin);
    TEST(test_clearall_returns_null);

    /* Remove */
    TEST(test_remove_symbol_value);
    TEST(test_remove_function);
    TEST(test_remove_recreates_clean);
    TEST(test_remove_list_spec);
    TEST(test_remove_skips_protected_builtin);

    /* Protect */
    TEST(test_protect_returns_changed_names);
    TEST(test_protect_already_protected_returns_empty);
    TEST(test_protect_sets_attribute);
    TEST(test_protect_blocks_redefinition);
    TEST(test_protect_list_spec);

    /* Unprotect */
    TEST(test_unprotect_returns_changed_names);
    TEST(test_unprotect_not_protected_returns_empty);
    TEST(test_unprotect_allows_redefinition);
    TEST(test_unprotect_then_protect_roundtrip);
    TEST(test_unprotect_builtin_clears_protected);
    TEST(test_unprotect_builtin_allows_definition);
    TEST(test_clearattributes_builtin_takes_effect);
    TEST(test_clear_orderless_plus_times);

    /* HoldAll */
    TEST(test_holdall_protect_targets_symbol);

    /* Head attributes */
    TEST(test_head_attributes);

    /* Memory hygiene */
    TEST(test_define_clear_loop);
    TEST(test_remove_loop);
    TEST(test_string_pattern_specs);

    /* ReadProtected and Locked (issue #170) */
    TEST(test_readprotected_recognised);
    TEST(test_readprotected_hides_values);
    TEST(test_locked_attributes_frozen);
    TEST(test_locked_clear_clearall_remove);
    TEST(test_locked_block);
    TEST(test_locked_builtins);

    printf("All clearall_remove_protect_tests passed.\n");
    return 0;
}
