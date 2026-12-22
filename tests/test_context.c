/*
 * Tests for the Context system: Context[], BeginPackage[], Begin[], End[],
 * EndPackage[], and the $Context / $ContextPath system variables.
 */

#include "test_utils.h"
#include "expr.h"
#include "eval.h"
#include "parse.h"
#include "core.h"
#include "symtab.h"
#include "context.h"
#include <stdio.h>
#include <string.h>

/* DeclarePackage (issue #169), as in the reference: returns the context, puts
 * it on $ContextPath, creates the symbols there; the first use of one Needs the
 * package (Get::noopen / Needs::nocont when the file is missing, then the
 * symbol stays inert), and a present package defines them on first use. */
static void test_declare_package(void) {
    assert_eval_eq("DeclarePackage[\"FreshTestPkg`\", {\"freshTestF\", \"freshTestG\"}]",
                   "\"FreshTestPkg`\"", 0);
    assert_eval_eq("First[$ContextPath]", "\"FreshTestPkg`\"", 0);
    assert_eval_eq("Names[\"FreshTestPkg`*\"]", "{\"freshTestF\", \"freshTestG\"}", 0);
    assert_eval_eq("Context[freshTestF]", "\"FreshTestPkg`\"", 0);
    assert_eval_eq("Quiet[freshTestF[1]]", "freshTestF[1]", 0);
    assert_eval_eq("Check[freshTestG[2], failed]", "freshTestG[2]", 0);   /* stubs gone */
    /* A missing package reports through Needs, so Check sees it. */
    assert_eval_eq("DeclarePackage[\"MissingPkg`\", \"missingQ\"]", "\"MissingPkg`\"", 0);
    assert_eval_eq("Check[missingQ, failed]", "failed", 0);
    /* A package that exists is loaded on first use. */
    assert_eval_eq("dpDir = $TemporaryDirectory; WriteString[FileNameJoin[{dpDir, \"DPTest.m\"}], "
                   "\"BeginPackage[\\\"DPTest`\\\"]; dpf::usage = \\\"u\\\"; Begin[\\\"`Private`\\\"]; "
                   "dpf[x_] := x^2; End[]; EndPackage[];\"]; Close[FileNameJoin[{dpDir, \"DPTest.m\"}]]; "
                   "PrependTo[$Path, dpDir]; DeclarePackage[\"DPTest`\", {\"dpf\"}]", "\"DPTest`\"", 0);
    assert_eval_eq("dpf[3]", "9", 0);
    assert_eval_eq("MemberQ[$Packages, \"DPTest`\"]", "True", 0);
    assert_eval_eq("Quiet[DeleteFile[FileNameJoin[{dpDir, \"DPTest.m\"}]]]", "Null", 0);
    /* Argument errors leave the call unevaluated. */
    assert_eval_eq("Quiet[DeclarePackage[1, {\"a\"}]]", "DeclarePackage[1, {\"a\"}]", 0);
    assert_eval_eq("Quiet[DeclarePackage[\"Foo`\", {}]]", "DeclarePackage[\"Foo`\", {}]", 0);
    assert_eval_eq("Attributes[DeclarePackage]", "{Protected}", 0);
}

/* ---- Direct API (non-parser) tests ---- */

static void test_initial_state(void) {
    /* core_init() loads the FullSimplify, SeparablePolynomialDecomposition and
     * Lean 4 packages (each BeginPackage ... EndPackage[]). They are KERNEL
     * packages, read through mathilda_load_module: their contexts are kept
     * resolvable without being published, so a fresh session's $ContextPath is
     * exactly Global`, Mathilda`, System` (see test_kernel_packages_unlisted).
     * The current context returns to Global` and System` stays last. */
    ASSERT_STR_EQ(context_current(), "Global`");
    ASSERT(context_path_count() == 3);
    ASSERT_STR_EQ(context_path_at(0), "Global`");
    ASSERT_STR_EQ(context_path_at(1), "Mathilda`");   /* Mathilda-only builtins */
    ASSERT_STR_EQ(context_path_at(2), "System`");
}

/* Kernel packages stay off $ContextPath and $Packages, and their exported
 * symbols still resolve by short name (and print short); a lazily loaded
 * kernel package (Integrate's cascade) does not publish its context either.
 * Needs of a kernel context counts it as loaded and then publishes it. */
static void test_kernel_packages_unlisted(void) {
    assert_eval_eq("$Packages", "{\"Mathilda`\", \"System`\", \"Global`\"}", 0);
    assert_eval_eq("{Context[Certify], Context[SeparablePolynomialDecomposition], "
                   "Context[RegisterTransforms]}",
                   "{\"Lean`\", \"SeparablePolynomialDecomposition`\", \"FullSimplify`\"}", 0);
    assert_eval_eq("{Certify, SeparablePolynomialDecomposition, RegisterTransforms}",
                   "{Certify, SeparablePolynomialDecomposition, RegisterTransforms}", 0);
    assert_eval_eq("SameQ[Certify, Lean`Certify]", "True", 0);
    assert_eval_eq("SeparablePolynomialDecomposition[x^2 + 2 x y + y^2 + x + y, {x}, {y}] =!= "
                   "HoldForm[SeparablePolynomialDecomposition]", "True", 0);
    assert_eval_eq("FullSimplify[Sin[x]^2 + Cos[x]^2]", "1", 0);
    assert_eval_eq("Integrate[x/(Exp[x] + 1), x]; Integrate[Log[x]/(1 + x), x]; $ContextPath",
                   "{\"Global`\", \"Mathilda`\", \"System`\"}", 0);
}

static void test_resolve_bare_builtin(void) {
    /* A builtin like "Plus" is stored bare; resolve should keep it bare. */
    char* r = context_resolve_name("Plus");
    ASSERT_STR_EQ(r, "Plus");
    free(r);
}

static void test_resolve_system_prefix_stripped(void) {
    /* "System`Plus" should canonicalize to bare "Plus". */
    char* r = context_resolve_name("System`Plus");
    ASSERT_STR_EQ(r, "Plus");
    free(r);
}

static void test_resolve_dollar_unqualified(void) {
    /* In Global`, a new $Foo stays bare like any other new name. (Inside a
     * package it is qualified -- see test_package_dollar_symbol.) */
    char* r = context_resolve_name("$Foo");
    ASSERT_STR_EQ(r, "$Foo");
    free(r);
}

static void test_resolve_absolute(void) {
    char* r = context_resolve_name("MyPkg`f");
    ASSERT_STR_EQ(r, "MyPkg`f");
    free(r);
}

static void test_begin_end_roundtrip(void) {
    ASSERT(context_begin("MyCtx`"));
    ASSERT_STR_EQ(context_current(), "MyCtx`");
    char* closed = NULL;
    ASSERT(context_end(&closed));
    ASSERT_STR_EQ(closed, "MyCtx`");
    free(closed);
    ASSERT_STR_EQ(context_current(), "Global`");
}

static void test_begin_relative(void) {
    ASSERT(context_begin("Outer`"));
    ASSERT_STR_EQ(context_current(), "Outer`");
    ASSERT(context_begin("`Inner`"));        /* relative: Outer`Inner` */
    ASSERT_STR_EQ(context_current(), "Outer`Inner`");
    char* closed = NULL;
    ASSERT(context_end(&closed)); free(closed);
    ASSERT_STR_EQ(context_current(), "Outer`");
    ASSERT(context_end(&closed)); free(closed);
    ASSERT_STR_EQ(context_current(), "Global`");
}

static void test_begin_package_path(void) {
    ASSERT(context_begin_package("Pkg`", NULL, 0));
    ASSERT_STR_EQ(context_current(), "Pkg`");
    ASSERT(context_path_count() == 2);
    ASSERT_STR_EQ(context_path_at(0), "Pkg`");
    ASSERT_STR_EQ(context_path_at(1), "System`");
    char* closed = NULL;
    ASSERT(context_end_package(&closed));
    free(closed);
    ASSERT_STR_EQ(context_current(), "Global`");
    /* Pkg` should have been prepended to the restored path. */
    ASSERT_STR_EQ(context_path_at(0), "Pkg`");
    /* Clean up so subsequent tests start fresh(ish): pop the prepended entry
     * by running another BeginPackage/EndPackage cycle — not ideal. Instead,
     * we accept the residual Pkg` and continue; other tests are tolerant. */
}

static void test_begin_package_with_needs(void) {
    const char* needs[] = { "Needed1`", "Needed2`" };
    ASSERT(context_begin_package("NPkg`", needs, 2));
    ASSERT_STR_EQ(context_current(), "NPkg`");
    /* Expected path: {NPkg`, Needed1`, Needed2`, System`} -- the needed
     * contexts precede System` (audit BeginPackage#2). */
    ASSERT(context_path_count() == 4);
    ASSERT_STR_EQ(context_path_at(0), "NPkg`");
    ASSERT_STR_EQ(context_path_at(1), "Needed1`");
    ASSERT_STR_EQ(context_path_at(2), "Needed2`");
    ASSERT_STR_EQ(context_path_at(3), "System`");
    char* closed = NULL;
    ASSERT(context_end_package(&closed));
    free(closed);
}

/* ---- End-to-end (parser + evaluator) tests ---- */

static void test_context_builtin_no_args(void) {
    assert_eval_eq("Context[]", "\"Global`\"", 0);
}

static void test_context_builtin_of_builtin(void) {
    assert_eval_eq("Context[Plus]", "\"System`\"", 0);
    assert_eval_eq("Context[Sin]", "\"System`\"", 0);
}

static void test_dollar_context_and_path(void) {
    assert_eval_eq("$Context", "\"Global`\"", 0);
    /* The kernel packages loaded by core_init are not on it (see
     * test_initial_state). */
    assert_eval_eq("$ContextPath", "{\"Global`\", \"Mathilda`\", \"System`\"}", 0);
}

static void test_begin_changes_context(void) {
    assert_eval_eq("Begin[\"Cell$$001`\"]", "\"Cell$$001`\"", 0);
    assert_eval_eq("$Context", "\"Cell$$001`\"", 0);
    assert_eval_eq("End[]", "\"Cell$$001`\"", 0);
    assert_eval_eq("$Context", "\"Global`\"", 0);
}

static void test_package_symbol_qualification(void) {
    /* Inside BeginPackage, a new symbol is qualified into the package. */
    assert_eval_eq("BeginPackage[\"MyPkgA`\"]", "Null", 0);   /* BeginPackage returns Null */
    /* After BeginPackage the path is {MyPkgA`, System`} but not Global`. */
    assert_eval_eq("$ContextPath", "{\"MyPkgA`\", \"System`\"}", 0);
    /* Define a package function. */
    assert_eval_eq("f[x_] := x^2 + 1", "Null", 0);
    assert_eval_eq("EndPackage[]", "Null", 0);
    /* Inside the package, "f" resolved to MyPkgA`f. After EndPackage, MyPkgA`
     * is on the path, so the short name "f" still finds MyPkgA`f. */
    assert_eval_eq("f[3]", "10", 0);
    /* And we can always call it by its fully qualified name. */
    assert_eval_eq("MyPkgA`f[5]", "26", 0);
}

static void test_nested_begin_private(void) {
    /* Exercises Begin["`Private`"] within a package. Note: symbol references
     * are resolved at parse time, so a public stub (priv) needs to exist in
     * the public context before code that uses it is parsed; otherwise the
     * later Private-context definition creates a distinct symbol. We define
     * priv in the public context first, then re-enter Private. */
    assert_eval_eq("BeginPackage[\"UtilPkg`\"]", "Null", 0);
    /* Seed priv in the public context so pub sees it. */
    assert_eval_eq("priv[x_] := 10 x", "Null", 0);
    assert_eval_eq("pub[x_] := priv[x] + 1", "Null", 0);
    /* Now drop into the Private context: verify the context string updates. */
    assert_eval_eq("Begin[\"`Private`\"]", "\"UtilPkg`Private`\"", 0);
    assert_eval_eq("$Context", "\"UtilPkg`Private`\"", 0);
    /* A helper defined here gets the Private context. */
    assert_eval_eq("helper[x_] := x + x", "Null", 0);
    assert_eval_eq("End[]", "\"UtilPkg`Private`\"", 0);
    assert_eval_eq("EndPackage[]", "Null", 0);
    /* Short-name lookup finds the public symbols. */
    assert_eval_eq("pub[2]", "21", 0);
    /* The helper in Private is reachable only by its full name. */
    assert_eval_eq("UtilPkg`Private`helper[4]", "8", 0);
}

static void test_system_prefix_stripped_in_parser(void) {
    /* Typing "System`Plus" should resolve to the bare builtin. */
    assert_eval_eq("System`Plus[2, 3]", "5", 0);
}

/* Issue #201: a name written with an explicit System` context is created in
 * System`, so it reports that context, Names lists it there, and a package's
 * private code (whose $ContextPath is {Pkg`, System`}) finds it. */
static void test_explicit_system_context_symbol(void) {
    assert_eval_eq("System`MyTint201 = 1", "1", 0);
    assert_eval_eq("{Context[System`MyTint201], Names[\"System`MyTint201\"], "
                   "Names[\"Global`MyTint201\"]}",
                   "{\"System`\", {\"MyTint201\"}, {}}", 0);
    assert_eval_eq("Context[\"System`MyTint201\"]", "\"System`\"", 0);
    /* One statement per evaluation, as a script is read: a name is resolved
     * when its statement is parsed. */
    assert_eval_eq("BeginPackage[\"Toy201`\"]", "Null", 0);
    assert_eval_eq("f201", "f201", 0);
    assert_eval_eq("Begin[\"Toy201`Private`\"]", "\"Toy201`Private`\"", 0);
    assert_eval_eq("f201[] := MyTint201", "Null", 0);
    assert_eval_eq("Context[MyTint201]", "\"System`\"", 0);
    assert_eval_eq("End[]", "\"Toy201`Private`\"", 0);
    assert_eval_eq("EndPackage[]", "Null", 0);
    assert_eval_eq("Toy201`f201[]", "1", 0);
    /* Any spelling: a lowercase name is System` too. */
    assert_eval_eq("System`myLow201 = 2; Context[myLow201]", "\"System`\"", 0);
    assert_eval_eq("BeginPackage[\"Toy201b`\"]", "Null", 0);
    assert_eval_eq("g201[] := myLow201", "Null", 0);
    assert_eval_eq("EndPackage[]", "Null", 0);
    assert_eval_eq("Toy201b`g201[]", "2", 0);
    /* Kernel System` symbols are unaffected, and a Global` symbol of the
     * same name stays Global` (Global` precedes System` on the path). */
    assert_eval_eq("System`Plus[1, 2]", "3", 0);
    assert_eval_eq("glob201 = 3; System`glob201; {glob201, Context[glob201]}",
                   "{3, \"Global`\"}", 0);
}

static void test_context_of_user_symbol(void) {
    assert_eval_eq("myvar = 5", "5", 0);
    assert_eval_eq("Context[myvar]", "\"Global`\"", 0);
    assert_eval_eq("Context[\"myvar\"]", "\"Global`\"", 0);
}

static void test_package_dollar_symbol(void) {
    /* Issue #104: a leading '$' is not special -- $T2 inside a package is
     * Test104`$T2, exactly like T1. */
    assert_eval_eq("BeginPackage[\"Test104`\"]", "Null", 0);
    assert_eval_eq("T1 = 137", "137", 0);
    assert_eval_eq("$T2 = 42", "42", 0);
    assert_eval_eq("Context[T1]", "\"Test104`\"", 0);
    assert_eval_eq("Context[$T2]", "\"Test104`\"", 0);
    /* System $-variables still resolve to System inside the package. */
    assert_eval_eq("Context[$Failed]", "\"System`\"", 0);
    assert_eval_eq("Context[$Assumptions]", "\"System`\"", 0);
    assert_eval_eq("$RecursionLimit", "1024", 0);
    assert_eval_eq("EndPackage[]", "Null", 0);
    /* After EndPackage the short name finds the package symbol. */
    assert_eval_eq("$T2", "42", 0);
    assert_eval_eq("Test104`$T2", "42", 0);
    assert_eval_eq("Context[$T2]", "\"Test104`\"", 0);
    /* Begin[] qualifies $-names the same way. */
    assert_eval_eq("Begin[\"Foo104`\"]", "\"Foo104`\"", 0);
    assert_eval_eq("$y104 = 1", "1", 0);
    assert_eval_eq("Context[$y104]", "\"Foo104`\"", 0);
    assert_eval_eq("End[]", "\"Foo104`\"", 0);
}

static void test_context_of_system_symbols(void) {
    /* Non-function System symbols (constants, $-variables, structural heads)
     * report System`, not Global`. Scratch names the kernel interns (x, t)
     * remain Global`. */
    /* Context is HoldFirst; call it directly (Context /@ {...} would
     * evaluate $Version to its string first). */
    assert_eval_eq("{Context[$Version], Context[$Failed], Context[Pi], Context[Automatic], Context[List]}",
                   "{\"System`\", \"System`\", \"System`\", \"System`\", \"System`\"}", 0);
    assert_eval_eq("{Context[x], Context[t]}", "{\"Global`\", \"Global`\"}", 0);
    assert_eval_eq("$g104 = 1; Context[$g104]", "\"Global`\"", 0);
}

/* ---- inert front-end / box names are System`, even inside a package ---- */
static void test_inert_frontend_names_are_system(void) {
    /* A package that mentions these must reference the System` symbol rather
     * than mint a private copy in its own context. */
    /* Separate statements: symbols are resolved when a statement is parsed. */
    assert_eval_eq("BeginPackage[\"ZZfe`\"]; Begin[\"`Private`\"];", "Null", 0);
    assert_eval_eq("zzfe = {Context[Bold], Context[RowBox], Context[$FrontEndSession], "
                   "Context[SubscriptBox], Context[TableForm], Context[Integral], Context[zzfeLocal]};",
                   "Null", 0);
    assert_eval_eq("End[]; EndPackage[];", "Null", 0);
    assert_eval_eq("ZZfe`Private`zzfe",
                   "{\"System`\", \"System`\", \"System`\", \"System`\", \"System`\", "
                   "\"System`\", \"ZZfe`Private`\"}", 0);
    /* They stay inert. */
    assert_eval_eq("{Bold, RowBox[{\"a\", \"b\"}], Darker[x]}", "{Bold, RowBox[{\"a\", \"b\"}], Darker[x]}", 0);
}

/* ---- $ContextPath / $Context are assignable (they ARE the state) ---- */
static void test_contextpath_assignment(void) {
    size_t n0 = context_path_count();
    assert_eval_eq("CpFoo`bar = 1; Names[\"bar\"]", "{}", 0);
    assert_eval_eq("$ContextPath = Append[$ContextPath, \"CpFoo`\"]; "
                   "{Names[\"bar\"], ToString[Hold[CpFoo`bar]]}",
                   "{{\"bar\"}, \"Hold[bar]\"}", 0);
    ASSERT(context_path_count() == n0 + 1);
    ASSERT_STR_EQ(context_path_at(n0), "CpFoo`");
    /* A bare name now resolves through the new path entry. */
    assert_eval_eq("bar", "1", 0);
    /* Invalid values: message, old value kept, Set still returns the rhs. */
    assert_eval_eq("Quiet[$ContextPath = 5]", "5", 0);
    assert_eval_eq("Check[$ContextPath = {\"A`\", 3}, \"msg\"]", "\"msg\"", 0);
    assert_eval_eq("Last[$ContextPath]", "\"CpFoo`\"", 0);
    /* AppendTo / DeleteCases round trip. */
    assert_eval_eq("AppendTo[$ContextPath, \"CpZed`\"]; Last[$ContextPath]", "\"CpZed`\"", 0);
    assert_eval_eq("$ContextPath = DeleteCases[$ContextPath, \"CpZed`\" | \"CpFoo`\"]; "
                   "{Names[\"bar\"], ToString[Hold[CpFoo`bar]]}",
                   "{{}, \"Hold[CpFoo`bar]\"}", 0);
    ASSERT(context_path_count() == n0);
    /* Block scopes it, and restores it on exit. */
    assert_eval_eq("Block[{$ContextPath = {\"System`\", \"CpFoo`\"}}, Names[\"bar\"]]",
                   "{\"bar\"}", 0);
    assert_eval_eq("Names[\"bar\"]", "{}", 0);
    assert_eval_eq("Attributes[$ContextPath]", "{}", 0);
}

static void test_context_assignment(void) {
    assert_eval_eq("$Context = \"CpQ`\"", "\"CpQ`\"", 0);
    ASSERT_STR_EQ(context_current(), "CpQ`");
    /* New symbols are created in the new context. */
    assert_eval_eq("cpNew = 1; Context[cpNew]", "\"CpQ`\"", 0);
    assert_eval_eq("$Context = \"Global`\"; Names[\"CpQ`*\"]", "{\"CpQ`cpNew\"}", 0);
    assert_eval_eq("Quiet[$Context = \"nobacktick\"]; $Context", "\"Global`\"", 0);
    assert_eval_eq("Check[$Context = 3, \"msg\"]", "\"msg\"", 0);
    assert_eval_eq("Attributes[$Context]", "{}", 0);
    /* Begin/End still nest on top of a directly assigned value. */
    assert_eval_eq("Begin[\"CpB`\"]; c1 = $Context; End[]; {c1, $Context}",
                   "{\"CpB`\", \"Global`\"}", 0);
}

/* ---- L7: the Mathilda` context, and package resolution ----
 * Mathilda-only kernel names live in Mathilda` (on the default $ContextPath);
 * genuine System names stay System`.  Inside BeginPackage -- whose path is
 * {ctx`, System`} -- neither Mathilda-only builtins nor Global` symbols are
 * visible, so a package gets its own symbols of those names. */
static void test_mathilda_context(void) {
    assert_eval_eq("{Context[DataType], Context[NDArray], Context[CompileDiagnostics], Context[$SimplifyDebug]}",
                   "{\"Mathilda`\", \"Mathilda`\", \"Mathilda`\", \"Mathilda`\"}", 0);
    assert_eval_eq("{Context[Plus], Context[List], Context[Sin], Context[$Version]}",
                   "{\"System`\", \"System`\", \"System`\", \"System`\"}", 0);
    assert_eval_eq("MemberQ[$ContextPath, \"Mathilda`\"] && MemberQ[$Packages, \"Mathilda`\"]", "True", 0);
    /* Qualified spellings reach the same builtin. */
    assert_eval_eq("{Mathilda`DataType === DataType, System`Plus === Plus}", "{True, True}", 0);
    assert_eval_eq("Head[Mathilda`ToNDArray[{1., 2.}]] === Head[ToNDArray[{1., 2.}]]", "True", 0);
    /* Needs["Mathilda`"] is satisfied already: no load, no message. */
    assert_eval_eq("Check[Needs[\"Mathilda`\"], \"msg\"]", "Null", 0);
}

static void test_package_does_not_see_global_or_mathilda(void) {
    assert_eval_eq("l7foo = 1;", "Null", 0);
    assert_eval_eq("BeginPackage[\"L7P`\"];", "Null", 0);
    /* A valued Global` symbol, an unvalued Global` symbol the kernel itself made
     * (x), and a Mathilda-only builtin: all private to the package now. */
    assert_eval_eq("l7ctx = {Context[l7foo], Context[x], Context[DataType], Context[Plus]};", "Null", 0);
    /* Defining the package's own DataType: no Set::wrsym, no Protected clash. */
    assert_eval_eq("Check[DataType[q_] := {\"pkg\", q}; DataType::usage = \"pkg\"; \"ok\", \"msg\"]",
                   "\"ok\"", 0);
    assert_eval_eq("EndPackage[];", "Null", 0);
    assert_eval_eq("L7P`l7ctx", "{\"L7P`\", \"L7P`\", \"L7P`\", \"System`\"}", 0);
    /* After EndPackage the package's symbol comes first; the kernel's is still
     * reachable qualified, and the Global` one is untouched. */
    assert_eval_eq("{DataType[1], Context[DataType], l7foo}", "{{\"pkg\", 1}, \"L7P`\", 1}", 0);
    assert_eval_eq("Head[Mathilda`NDArray[{1, 2}]]", "NDArray", 0);
}

static void test_package_can_request_mathilda(void) {
    /* A package that wants the kernel's own builtins asks for Mathilda`. */
    assert_eval_eq("BeginPackage[\"L7Q`\", {\"Mathilda`\"}];", "Null", 0);
    assert_eval_eq("l7q = {Context[ToNDArray], Context[CompileDiagnostics]};", "Null", 0);
    assert_eval_eq("EndPackage[];", "Null", 0);
    assert_eval_eq("L7Q`l7q", "{\"Mathilda`\", \"Mathilda`\"}", 0);
    /* Begin without BeginPackage keeps the path: Global` and Mathilda` stay visible. */
    assert_eval_eq("l7g = 5; Begin[\"L7R`\"];", "Null", 0);
    assert_eval_eq("l7r = {Context[l7g], Context[DataType]};", "Null", 0);
    assert_eval_eq("End[]", "\"L7R`\"", 0);
    assert_eval_eq("L7R`l7r", "{\"Global`\", \"L7P`\"}", 0);
    /* The kernel's own FullSimplify package declared its Mathilda` dependency:
     * no private copies of the kernel builtins it uses. */
    assert_eval_eq("Select[Names[\"FullSimplify`Private`*\"], "
                   "MemberQ[{\"SimplifyCount\", \"LoadModule\"}, Last[StringSplit[#, \"`\"]]] &]", "{}", 0);
    /* Nor the lazily-loaded ParallelMixed package (issue #111): without the
     * {"Mathilda`"} request its LoadModule["mixed/logrewrite.m"] became an
     * inert ParallelMixed`Private`LoadModule and Integrate printed
     * "logrewrite.m not found". */
    assert_eval_eq("LoadModule[\"mixed/ParallelMixed.m\"]", "True", 0);
    assert_eval_eq("Select[Names[\"ParallelMixed`Private`*\"], "
                   "MemberQ[Names[\"Mathilda`*\"], Last[StringSplit[#, \"`\"]]] &]", "{}", 0);
}

/* Global`x and x are the same symbol, whichever spelling came first. */
static void test_global_qualified_is_bare(void) {
    assert_eval_eq("gq2 = 2; {Global`gq2, Names[\"Global`gq2\"]}", "{2, {\"gq2\"}}", 0);
    assert_eval_eq("Global`gq1 = 1; {gq1, Names[\"Global`gq1\"]}", "{1, {\"gq1\"}}", 0);
    assert_eval_eq("Global`gq3 := 3; Global`gq3 =.; gq3", "gq3", 0);
    /* A System name is not aliased by its Global` spelling. */
    assert_eval_eq("Global`Sin === Sin", "False", 0);
}

/* Bare-name resolution follows {$Context} U $ContextPath in order: an
 * existing Global` symbol (stored under its bare key) is found at Global`'s
 * position, ahead of a same-named symbol in a later path context.  Before
 * the fix the bare-key Global` probe always missed, so a later path entry
 * such as Foo`Private` won. */
static void test_bare_name_path_order(void) {
    /* The repro: Global` (current, and first on the path) beats Foo`Private`. */
    assert_eval_eq("zzr = 1; $ContextPath = Join[$ContextPath, {\"RsA`Private`\"}]; "
                   "RsA`Private`zzr = 2;", "Null", 0);
    assert_eval_eq("{Context[zzr], zzr}", "{\"Global`\", 1}", 0);
    /* Reverse: no Global` symbol of that name -- the path context wins. */
    assert_eval_eq("RsA`Private`yyr = 3;", "Null", 0);
    assert_eval_eq("{Context[yyr], yyr}", "{\"RsA`Private`\", 3}", 0);
    /* Between two non-Global contexts, the earlier path entry wins. */
    assert_eval_eq("RsB`wwr = 1; RsC`wwr = 2; "
                   "$ContextPath = Join[$ContextPath, {\"RsC`\", \"RsB`\"}];", "Null", 0);
    assert_eval_eq("{Context[wwr], wwr}", "{\"RsC`\", 2}", 0);
    /* A context listed BEFORE Global` beats an existing Global` symbol, and
     * with Global` current but off the path the path context wins too: the
     * path is searched in order, $Context after it. */
    assert_eval_eq("RsB`zzr = 4; $ContextPath = Prepend[$ContextPath, \"RsB`\"];", "Null", 0);
    assert_eval_eq("{Context[zzr], zzr}", "{\"RsB`\", 4}", 0);
    assert_eval_eq("Block[{$ContextPath = {\"System`\", \"RsA`Private`\"}}, "
                   "ToExpression[\"Context[zzr]\"]]", "\"RsA`Private`\"", 0);
    assert_eval_eq("$ContextPath = DeleteCases[$ContextPath, \"RsA`Private`\" | \"RsB`\" | \"RsC`\"];",
                   "Null", 0);
    assert_eval_eq("{Context[zzr], zzr}", "{\"Global`\", 1}", 0);
    /* A symbol typed before a package is loaded does not hide the package's
     * export of that name: EndPackage puts the package ahead of Global`. */
    assert_eval_eq("pkx = 0;", "Null", 0);
    assert_eval_eq("BeginPackage[\"RsX`\"];", "Null", 0);
    assert_eval_eq("pkx::usage = \"pkx\";", "Null", 0);
    assert_eval_eq("Begin[\"`Private`\"];", "Null", 0);
    assert_eval_eq("pkx[n_] := 2 n;", "Null", 0);
    assert_eval_eq("End[];", "Null", 0);
    assert_eval_eq("EndPackage[];", "Null", 0);
    assert_eval_eq("{Context[pkx], pkx[3], Global`pkx}", "{\"RsX`\", 6, 0}", 0);
    /* A package still makes private symbols, even for a name Global` has. */
    assert_eval_eq("pkr = 7;", "Null", 0);
    /* One statement per call: a call's string is parsed whole before it runs. */
    assert_eval_eq("BeginPackage[\"RsP`\"];", "Null", 0);
    assert_eval_eq("rsPub::usage = \"pub\";", "Null", 0);
    assert_eval_eq("Begin[\"`Private`\"];", "Null", 0);
    assert_eval_eq("rsPub[] := pkr; pkr = 8; rsCtx = Context[pkr];", "Null", 0);
    assert_eval_eq("End[];", "Null", 0);
    assert_eval_eq("EndPackage[];", "Null", 0);
    assert_eval_eq("{RsP`Private`rsCtx, rsPub[], pkr, Context[rsPub]}",
                   "{\"RsP`Private`\", 8, 7, \"RsP`\"}", 0);
}

/* Developer`ToPackedArray / FromPackedArray / PackedArrayQ are the bare
 * builtins: the Developer` spelling reaches the same symbol. */
static void test_developer_packing_aliases(void) {
    assert_eval_eq("Developer`PackedArrayQ[Developer`ToPackedArray[{1, 2, 3}]]", "True", 0);
    assert_eval_eq("Developer`PackedArrayQ[Developer`FromPackedArray[ToPackedArray[{1, 2}]]]", "False", 0);
    assert_eval_eq("Developer`ToPackedArray === ToPackedArray", "True", 0);
    assert_eval_eq("Context[Developer`PackedArrayQ] === Context[PackedArrayQ]", "True", 0);
    /* Only the listed names alias: any other Developer` name is its own symbol. */
    assert_eval_eq("Context[Developer`NotAnAliasName]", "\"Developer`\"", 0);
}

int main(void) {
    symtab_init();
    core_init();

    TEST(test_initial_state);
    TEST(test_resolve_bare_builtin);
    TEST(test_resolve_system_prefix_stripped);
    TEST(test_resolve_dollar_unqualified);
    TEST(test_resolve_absolute);
    TEST(test_begin_end_roundtrip);
    TEST(test_begin_relative);
    /* test_dollar_context_and_path expects $ContextPath to be exactly
     * {"Global`", "System`"}. It must run before test_begin_package_path
     * and test_begin_package_with_needs, which permanently prepend their
     * package context to $ContextPath via EndPackage (see the comment in
     * test_begin_package_path about "other tests are tolerant"). */
    TEST(test_context_builtin_no_args);
    TEST(test_context_builtin_of_builtin);
    TEST(test_dollar_context_and_path);
    TEST(test_kernel_packages_unlisted);
    TEST(test_begin_package_path);
    TEST(test_begin_package_with_needs);
    TEST(test_begin_changes_context);
    TEST(test_package_symbol_qualification);
    TEST(test_nested_begin_private);
    TEST(test_system_prefix_stripped_in_parser);
    TEST(test_context_of_user_symbol);
    TEST(test_explicit_system_context_symbol);
    TEST(test_package_dollar_symbol);
    TEST(test_context_of_system_symbols);
    TEST(test_inert_frontend_names_are_system);
    TEST(test_mathilda_context);
    TEST(test_package_does_not_see_global_or_mathilda);
    TEST(test_package_can_request_mathilda);
    TEST(test_global_qualified_is_bare);
    TEST(test_contextpath_assignment);
    TEST(test_developer_packing_aliases);
    TEST(test_bare_name_path_order);
    TEST(test_context_assignment);
    TEST(test_declare_package);

    printf("All context tests passed!\n");
    return 0;
}
