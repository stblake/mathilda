/* test_parallelmixed_data.c
 *
 * The public introspection and hygiene of the parallel mixed-tower integrator
 * (src/internal/mixed/ParallelMixed.m):
 *   - cold-session autoload: the public ParallelMixed` and KummerRadicals`
 *     functions evaluate in a fresh session, before any Integrate call has
 *     loaded the package (C stubs in src/calculus/integrate.c);
 *   - ParallelMixed`ParallelMixedData[f, x]: the Association describing one run
 *     (tower, primes and residues, Hermite denominator, logands, units, torsion,
 *     degree bounds with their criteria, ansatz size, retry rungs, result,
 *     verdict, certificate) on the examples of the four kinds of certificate,
 *     a torsion divisor, the retry ladder, a Kummer split and a pre-pass; no
 *     Private` symbol in any value;
 *   - deterministic generator names (ParallelMixed`t1, u1, y, ...), never a
 *     name of the integrand;
 *   - "RealForm" -> False keeps the logarithms complex, and both forms verify;
 *   - RootSum answers use the formal slot, not a Unique bound variable;
 *   - the "Verbose" trace marks the retry rungs and the pre-passes;
 *   - the stale strings (the torsion failure reason, the usage) are current.
 *
 * Every assertion is a hard failure (exit 1 with the input).
 */
#include "core.h"
#include "test_utils.h"
#include "expr.h"
#include "eval.h"
#include "parse.h"
#include "symtab.h"
#include "print.h"

#include <stdio.h>
#include <stdlib.h>
#include <string.h>

static int n_assert = 0;

static char* ev(const char* input) {
    Expr* parsed = parse_expression(input);
    if (!parsed) {
        fprintf(stderr, "FAIL (parse): %s\n", input);
        exit(1);
    }
    Expr* v = evaluate(parsed);
    expr_free(parsed);
    char* s = expr_to_string(v);
    expr_free(v);
    return s;
}

static void eq(const char* input, const char* expected, int line) {
    char* got = ev(input);
    n_assert++;
    if (strcmp(got, expected) != 0) {
        fprintf(stderr, "FAIL line %d\n  input:    %s\n  expected: %s\n  got:      %s\n",
                line, input, expected, got);
        free(got);
        exit(1);
    }
    free(got);
}
#define EQ(in, exp) eq((in), (exp), __LINE__)
#define TRUE_(in) eq((in), "True", __LINE__)

/* evaluated for their side effects (definitions) */
static void run(const char* input) { free(ev(input)); }

/* Must run first: nothing has loaded the package yet. */
static void test_cold_session(void) {
    TRUE_("FreeQ[ParallelMixed`ParallelIntegrateMixed[x Log[x], x], ParallelMixed`ParallelIntegrateMixed]");
    TRUE_("PossibleZeroQ[D[ParallelMixed`ParallelIntegrateMixed[x Log[x], x], x] - x Log[x]]");
    TRUE_("MatchQ[ParallelMixed`BuildTower[Sqrt[1 + x^2]/x, x], {_Association, _List, _List, _Symbol}]");
    TRUE_("AssociationQ[ParallelMixed`Tower[{x}, {{1, 0}}, 1 + x^2]]");
    TRUE_("ListQ[ParallelMixed`ClassifyPrime[ParallelMixed`Tower[{x}, {{1, 0}}, 1 + x^2], x]]");
    TRUE_("ParallelMixed`CertifyNonconstant[Sqrt[1 + x^2]/x, {x}]");
    TRUE_("AssociationQ[ParallelMixed`ParallelMixedData[E^x/x, x]]");
    TRUE_("ListQ[KummerRadicals`KummerSplit[Sqrt[x] + Sqrt[1 + x], x]]");
    TRUE_("StringQ[ParallelMixed`ParallelMixedData::usage]");
}

static const char* const KEYS =
    "{\"Tower\", \"Integrand\", \"Primes\", \"HermiteDenominator\", \"Logands\", \"Units\", "
    "\"Torsion\", \"Bounds\", \"Unknowns\", \"Rungs\", \"Result\", \"Verdict\", \"Certificate\"}";

static void define_helpers(void) {
    char buf[1024];
    snprintf(buf, sizeof buf, "pmdKeys = %s; True", KEYS);
    run(buf);
    run("pmd[f_, o___] := ParallelMixed`ParallelMixedData[f, x, o]; True");
    run("hasKeys[d_] := AssociationQ[d] && SubsetQ[Keys[d], pmdKeys]; True");
    run("privateFree[d_] := ! AnyTrue[DeleteDuplicates[Cases[d, _Symbol, {0, Infinity}, Heads -> True]],"
        " StringContainsQ[Context[#], \"Private\"] &]; True");
    run("verified[F_, f_] := ! ListQ[F] && TrueQ[PossibleZeroQ[D[F, x] - f]]; True");
    run("SetAttributes[trace, HoldAll];"
        " trace[e_] := Reap[Block[{Print = Sow[StringJoin[ToString /@ {##}]] &}, e]][[2]]; True");
}

static void test_tower_run(void) {
    /* the tower itself (no pre-pass): the radical over the logarithm */
    run("d1 = pmd[Log[x]/(x Sqrt[1 + Log[x]^2]), \"Prepasses\" -> False]; True");
    TRUE_("hasKeys[d1] && privateFree[d1]");
    EQ("d1[\"Tower\"][\"gens\"]", "{x, t1}");
    TRUE_("d1[\"Tower\"][\"gens\"] === {x, ParallelMixed`t1} && d1[\"Tower\"][\"y\"] === ParallelMixed`y");
    TRUE_("d1[\"Tower\"][\"q\"] === 1 + ParallelMixed`t1^2 && d1[\"Tower\"][\"m\"] === 2");
    TRUE_("d1[\"Tower\"][\"back\"] === {ParallelMixed`t1 -> Log[x], ParallelMixed`y -> Sqrt[1 + ParallelMixed`t1^2]}");
    TRUE_("d1[\"Verdict\"] === \"Elementary\" && d1[\"Certificate\"] === None");
    TRUE_("verified[d1[\"Result\"], Log[x]/(x Sqrt[1 + Log[x]^2])]");
    TRUE_("Length[d1[\"Rungs\"]] >= 2 && d1[\"Rungs\"][[1, 1]] === \"base run (specials over Q)\"");
    TRUE_("AllTrue[d1[\"Primes\"], SubsetQ[Keys[#], {\"p\", \"Branch\", \"Eta\", \"Delta\", \"Special\", \"Valuation\", \"Residues\"}] &]");
    TRUE_("IntegerQ[d1[\"Unknowns\"][\"Total\"]] && d1[\"Unknowns\"][\"Solved\"]");
    /* the same integrand with the pre-passes: a change of variable answers */
    run("d1p = pmd[Log[x]/(x Sqrt[1 + Log[x]^2])]; True");
    TRUE_("hasKeys[d1p] && privateFree[d1p] && d1p[\"Verdict\"] === \"Elementary\"");
    TRUE_("d1p[\"Prepasses\"][[1, \"Name\"]] === \"KernelSubstitution\" && d1p[\"Prepasses\"][[1, \"Answered\"]]");
    TRUE_("verified[d1p[\"Result\"], Log[x]/(x Sqrt[1 + Log[x]^2])]");
}

static void test_certificates(void) {
    /* Proposition 9.2(b): E^(x^2), every bound proved */
    run("d2 = pmd[Exp[x^2]]; True");
    TRUE_("hasKeys[d2] && privateFree[d2]");
    TRUE_("d2[\"Verdict\"] === \"NotElementary\" && d2[\"Certificate\"] === \"9.2b\"");
    TRUE_("d2[\"Bounds\"] === {{x, 2, \"K4\"}, {ParallelMixed`t1, 1, \"K2\"}, {ParallelMixed`t1, 0, \"K2\"}}");
    TRUE_("d2[\"Logands\"][\"Special\"] === {ParallelMixed`t1}");
    EQ("d2[\"Unknowns\"][\"Total\"]", "7");
    TRUE_("d2[\"Rungs\"] === {{\"base run (specials over Q)\", \"not elementary\"}}");
    /* the elementary companion, and the "Bounds" option */
    run("d2e = pmd[(2 x^2 + 1) Exp[x^2], \"Bounds\" -> {1, 1}]; True");
    TRUE_("d2e[\"Verdict\"] === \"Elementary\" && verified[d2e[\"Result\"], (2 x^2 + 1) Exp[x^2]]");
    TRUE_("Take[d2e[\"Bounds\"], 2] === {{x, 1, \"Option\"}, {ParallelMixed`t1, 1, \"Option\"}}");
    /* (b'): the holomorphic remainder on y^2 = 1 + x^3 */
    run("d3 = pmd[Sqrt[1 + x^3]]; True");
    TRUE_("hasKeys[d3] && privateFree[d3] && d3[\"Certificate\"] === \"9.2b'\"");
    TRUE_("d3[\"Bounds\"] === {{x, 3, \"K1\"}} && d3[\"Tower\"][\"q\"] === 1 + x^3");
    /* 9.2(a): a residue that is not a constant */
    run("d4 = pmd[1/(x Log[x + Sqrt[1 + x^2]])]; True");
    TRUE_("hasKeys[d4] && privateFree[d4] && d4[\"Certificate\"] === \"9.2a\"");
    TRUE_("d4[\"Primes\"][[1, \"p\"]] === ParallelMixed`t1 && Length[d4[\"Primes\"][[1, \"Residues\"]]] == 2");
    /* 9.4: a residue divisor proved non-torsion by reduction mod p */
    run("d5 = pmd[1/((x - 1) Sqrt[x^5 + 1])]; True");
    TRUE_("hasKeys[d5] && privateFree[d5] && d5[\"Certificate\"] === \"9.4\"");
    TRUE_("d5[\"Torsion\"][\"NonTorsion\"] =!= None");
    /* Chebyshev's -72: [oo+ - oo-] non-torsion, then the holomorphic remainder */
    run("d6 = pmd[x/Sqrt[x^4 + 10 x^2 - 96 x - 72]]; True");
    TRUE_("d6[\"Certificate\"] === \"9.2b'\" && ListQ[d6[\"Units\"][\"NonTorsionAtInfinity\"]]");
}

static void test_torsion_rungs_pieces(void) {
    /* a torsion residue divisor of order 6 on y^2 = x^3 + 1, realised */
    run("h = 10 - 6 x + 12 x^2 + x^3 + 6 (1 + x) Sqrt[x^3 + 1]; g = D[h, x]/(6 h); d7 = pmd[g]; True");
    TRUE_("hasKeys[d7] && privateFree[d7] && d7[\"Verdict\"] === \"Elementary\" && verified[d7[\"Result\"], g]");
    TRUE_("d7[\"Torsion\"][\"Orders\"][[All, 2]] === {6} && d7[\"Torsion\"][\"Realised\"] === True");
    TRUE_("Length[d7[\"Logands\"][\"Residue\"]] == 1");
    /* the retry ladder: a guessed bound, three rungs, a decline */
    run("d8 = pmd[Exp[x] Log[x]]; True");
    TRUE_("hasKeys[d8] && d8[\"Verdict\"] === \"Failed\" && d8[\"Certificate\"] === None");
    TRUE_("d8[\"Rungs\"][[All, 1]] === {\"base run (specials over Q)\", \"special exponent 1\", \"special exponent 2\"}");
    TRUE_("MemberQ[d8[\"Bounds\"], {x, 2, \"Guess\"}]");
    /* specials split over the algebraic closure */
    run("d9 = pmd[Sqrt[Tan[x]]]; True");
    TRUE_("d9[\"Verdict\"] === \"Elementary\" && Length[d9[\"Rungs\"]] == 2 && privateFree[d9]");
    TRUE_("d9[\"Tower\"][\"gens\"] === {x, ParallelMixed`u1}");
    /* a Kummer split: one Association per piece */
    run("d10 = pmd[Sqrt[x] + Sqrt[1 + x] + x^(1/3) Sqrt[1 + x^2]]; True");
    TRUE_("hasKeys[d10] && privateFree[d10] && Length[d10[\"Pieces\"]] == 3");
    TRUE_("d10[\"Prepasses\"][[1, \"Name\"]] === \"KummerSplit\"");
    TRUE_("AllTrue[d10[\"Pieces\"], SubsetQ[Keys[#], {\"Integrand\", \"Method\", \"Result\", \"Verdict\", \"Certificate\"}] &]");
    /* the pair form */
    run("d11 = ParallelMixed`ParallelMixedData[{(t - 1)/t^2, 0}, ParallelMixed`Tower[{x, t}, {{1, 0}, {1/x, 0}}]]; True");
    TRUE_("hasKeys[d11] && d11[\"Verdict\"] === \"Elementary\" && d11[\"Tower\"][\"gens\"] === {x, t}");
}

static void test_deterministic_names(void) {
    /* the Unique counter moves on; the names do not */
    run("Do[Unique[\"t\"], {50}]; True");
    TRUE_("First[ParallelMixed`BuildTower[Log[x]/(x Sqrt[1 + Log[x]^2]), x]][\"gens\"] === {x, ParallelMixed`t1}");
    TRUE_("pmd[Exp[x^2]][\"Bounds\"] === d2[\"Bounds\"]");
    /* a generator name in the integrand is skipped */
    TRUE_("First[ParallelMixed`BuildTower[ParallelMixed`t1 Log[x], x]][\"gens\"] === {x, ParallelMixed`t2}");
    /* so is one that has been given a value (a bare t1 typed after a run
       resolves to the generator): the method is unaffected */
    run("ParallelMixed`t1 = 7; ParallelMixed`y = 3; True");
    TRUE_("First[ParallelMixed`BuildTower[Log[x]/(x Sqrt[1 + Log[x]^2]), x]][\"gens\"] === {x, ParallelMixed`t2}");
    TRUE_("ParallelMixed`BuildTower[Log[x]/(x Sqrt[1 + Log[x]^2]), x][[4]] === ParallelMixed`y1");
    TRUE_("pmd[Exp[x^2]][\"Certificate\"] === \"9.2b\"");
    run("Clear[ParallelMixed`t1, ParallelMixed`y]; True");
    TRUE_("First[ParallelMixed`BuildTower[Log[x]/(x Sqrt[1 + Log[x]^2]), x]][\"gens\"] === {x, ParallelMixed`t1}");
    /* RootSum answers in the formal slot form */
    run("rs = Integrate[(Sqrt[x] + x^(1/3))/(1 + x), x, Method -> \"ParallelMixedTower\"]; True");
    TRUE_("! FreeQ[rs, RootSum] && Cases[rs, Function[_Symbol, _], {0, Infinity}] === {}");
}

static void test_real_form(void) {
    run("rT = ParallelMixed`ParallelIntegrateMixed[Sqrt[Tan[x]], x];"
        " rF = ParallelMixed`ParallelIntegrateMixed[Sqrt[Tan[x]], x, \"RealForm\" -> False]; True");
    TRUE_("verified[rT, Sqrt[Tan[x]]] && verified[rF, Sqrt[Tan[x]]]");
    TRUE_("! FreeQ[rT, ArcTan] && FreeQ[rF, ArcTan]");
    TRUE_("rF === ParallelMixed`ParallelIntegrateMixed[Sqrt[Tan[x]], x, \"RealForm\" -> False]");
}

static void test_trace_and_strings(void) {
    /* the retry rungs are marked */
    run("tr = trace[ParallelMixed`ParallelIntegrateMixed[Exp[x] Log[x], x, \"Verbose\" -> True]]; True");
    TRUE_("Count[Flatten[tr], s_String /; StringContainsQ[s, \"rung: retry with special exponent\"]] == 2");
    /* a pre-pass that answers is shown */
    run("tp = trace[ParallelMixed`ParallelIntegrateMixed[1/(x^2 (x - 1))^(1/3), x, \"Verbose\" -> True]]; True");
    TRUE_("AnyTrue[Flatten[tp], StringContainsQ[#, \"pre-pass answered\"] &]");
    /* the verification unit is shown */
    run("tv = trace[ParallelMixed`ParallelIntegrateMixed[(5 x^3 + 2)/Sqrt[1 + x^3], x, \"Verbose\" -> True]]; True");
    TRUE_("AnyTrue[Flatten[tv], StringContainsQ[#, \"verification: D[F, x] = u f with u = 1\"] &]");
    /* the torsion failure reason names no development milestone */
    TRUE_("StringFreeQ[ParallelMixed`Private`pmtConfirmCertificate[x, x,"
          " {\"needs torsion realisation (milestone iii)\", {}}][[2]], \"milestone\"]");
    TRUE_("StringContainsQ[ParallelMixed`ParallelIntegrateMixed::usage, \"RealForm\"] &&"
          " StringContainsQ[ParallelMixed`ParallelIntegrateMixed::usage, \"9.4\"] &&"
          " StringContainsQ[ParallelMixed`ParallelIntegrateMixed::usage, \"SpecialExponent\"] &&"
          " StringFreeQ[ParallelMixed`ParallelIntegrateMixed::usage, \"not yet ported\"]");
}

int main(void) {
    symtab_init();
    core_init();
    test_load_init_m();          /* chdir to the repo root; LoadModule resolves */
    test_mute_messages();
    TEST(test_cold_session);
    define_helpers();
    TEST(test_tower_run);
    TEST(test_certificates);
    TEST(test_torsion_rungs_pieces);
    TEST(test_deterministic_names);
    TEST(test_real_form);
    TEST(test_trace_and_strings);
    printf("parallelmixed_data: %d assertions passed\n", n_assert);
    return 0;
}
