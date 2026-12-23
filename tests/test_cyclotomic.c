/* test_cyclotomic.c -- unit tests for Cyclotomic[n, x].
 *
 * The literals are the reference's outputs (recorded once, by hand); the
 * identities are checked in Mathilda itself, so they cannot encode a wrong
 * answer by copying the printed output:
 *   Product[Cyclotomic[d, x], {d, Divisors[n]}] == x^n - 1,
 *   Cyclotomic[p^k, 1] == p,  Exponent[Cyclotomic[n, x], x] == EulerPhi[n],
 * and every machine surface (scalar, List, packed List, NDArray, Compile[])
 * against the others, bit for bit. */
#include "expr.h"
#include "eval.h"
#include "core.h"
#include "symtab.h"
#include "test_utils.h"
#include "parse.h"
#include "print.h"
#include <stdio.h>
#include <string.h>
#include <stdlib.h>

static void ok(const char* s) { assert_eval_eq(s, "True", 0); }

/* Cyclotomic[n, x] for n = 0 .. 30, as the reference prints them. */
static const char* const REF_0_30[] = {
    "1",
    "-1 + x",
    "1 + x",
    "1 + x + x^2",
    "1 + x^2",
    "1 + x + x^2 + x^3 + x^4",
    "1 - x + x^2",
    "1 + x + x^2 + x^3 + x^4 + x^5 + x^6",
    "1 + x^4",
    "1 + x^3 + x^6",
    "1 - x + x^2 - x^3 + x^4",
    "1 + x + x^2 + x^3 + x^4 + x^5 + x^6 + x^7 + x^8 + x^9 + x^10",
    "1 - x^2 + x^4",
    "1 + x + x^2 + x^3 + x^4 + x^5 + x^6 + x^7 + x^8 + x^9 + x^10 + x^11 + x^12",
    "1 - x + x^2 - x^3 + x^4 - x^5 + x^6",
    "1 - x + x^3 - x^4 + x^5 - x^7 + x^8",
    "1 + x^8",
    "1 + x + x^2 + x^3 + x^4 + x^5 + x^6 + x^7 + x^8 + x^9 + x^10 + x^11 + x^12 + x^13 + x^14 + x^15 + x^16",
    "1 - x^3 + x^6",
    "1 + x + x^2 + x^3 + x^4 + x^5 + x^6 + x^7 + x^8 + x^9 + x^10 + x^11 + x^12 + x^13 + x^14 + x^15 + x^16 + x^17 + x^18",
    "1 - x^2 + x^4 - x^6 + x^8",
    "1 - x + x^3 - x^4 + x^6 - x^8 + x^9 - x^11 + x^12",
    "1 - x + x^2 - x^3 + x^4 - x^5 + x^6 - x^7 + x^8 - x^9 + x^10",
    "1 + x + x^2 + x^3 + x^4 + x^5 + x^6 + x^7 + x^8 + x^9 + x^10 + x^11 + x^12 + x^13 + x^14 + x^15 + x^16 + x^17 + x^18 + x^19 + x^20 + x^21 + x^22",
    "1 - x^4 + x^8",
    "1 + x^5 + x^10 + x^15 + x^20",
    "1 - x + x^2 - x^3 + x^4 - x^5 + x^6 - x^7 + x^8 - x^9 + x^10 - x^11 + x^12",
    "1 + x^9 + x^18",
    "1 - x^2 + x^4 - x^6 + x^8 - x^10 + x^12",
    "1 + x + x^2 + x^3 + x^4 + x^5 + x^6 + x^7 + x^8 + x^9 + x^10 + x^11 + x^12 + x^13 + x^14 + x^15 + x^16 + x^17 + x^18 + x^19 + x^20 + x^21 + x^22 + x^23 + x^24 + x^25 + x^26 + x^27 + x^28",
    "1 + x - x^3 - x^4 - x^5 + x^7 + x^8",
};

void test_reference_0_30(void) {
    char buf[1024];
    for (int n = 0; n <= 30; n++) {
        /* structurally equal to the reference's polynomial ... */
        snprintf(buf, sizeof buf, "Cyclotomic[%d, x] === (%s)", n, REF_0_30[n]);
        ok(buf);
        /* ... and printed the same way */
        snprintf(buf, sizeof buf, "Cyclotomic[%d, x]", n);
        assert_eval_eq(buf, REF_0_30[n], 0);
    }
    assert_eval_eq("Cyclotomic[6, x]", "Plus[1, Times[-1, x], Power[x, 2]]", 1);
    assert_eval_eq("Cyclotomic[1, x]", "Plus[-1, x]", 1);
}

void test_large_n(void) {
    /* 105 = 3 5 7: the first coefficient other than 0, +-1 */
    ok("Cyclotomic[105, x] === (1 + x + x^2 - x^5 - x^6 - 2*x^7 - x^8 - x^9 + x^12 + x^13 + "
       "x^14 + x^15 + x^16 + x^17 - x^20 - x^22 - x^24 - x^26 - x^28 + x^31 + x^32 + x^33 + "
       "x^34 + x^35 + x^36 - x^39 - x^40 - 2*x^41 - x^42 - x^43 + x^46 + x^47 + x^48)");
    assert_eval_eq("Coefficient[Cyclotomic[105, x], x, 7]", "-2", 0);
    /* reference: min/max coefficient of Phi_385, counts of +-3 in Phi_1155 */
    assert_eval_eq("Through[{Min, Max}[CoefficientList[Cyclotomic[385, x], x]]]", "{-3, 2}", 0);
    assert_eval_eq("Count[CoefficientList[Cyclotomic[1155, x], x], #] & /@ {3, -3}", "{11, 6}", 0);
    /* Phi_15015: degree 5760, coefficients in [-22, 23], sum |c| = 30145,
     * sum c^2 = 263477 (all the reference's) */
    assert_eval_eq("With[{c = CoefficientList[Cyclotomic[15015, x], x]}, "
                   "{Length[c], Min[c], Max[c], Total[Abs[c]], Total[c^2]}]",
                   "{5761, -22, 23, 30145, 263477}", 0);
    /* rad(n): Phi_{2^62} = Phi_2(x^(2^61)) */
    assert_eval_eq("Cyclotomic[2^62, x]", "1 + x^2305843009213693952", 0);
    assert_eval_eq("Cyclotomic[2^31, x]", "1 + x^1073741824", 0);
    ok("Cyclotomic[72, x] === Cyclotomic[6, x^12]");
    /* a prime of degree 10^5 + 2 */
    assert_eval_eq("Length[Cyclotomic[100003, x]]", "100003", 0);
}

void test_identities(void) {
    /* Prod_{d | n} Phi_d(x) = x^n - 1 */
    ok("And @@ Table[Expand[Product[Cyclotomic[d, x], {d, Divisors[n]}]] === -1 + x^n, {n, 1, 120}]");
    ok("And @@ Table[Expand[Product[Cyclotomic[d, x], {d, Divisors[n]}]] === -1 + x^n, "
       "{n, {210, 330, 420, 1001, 1155, 2310}}]");
    /* the degree is EulerPhi[n] */
    ok("And @@ Table[Exponent[Cyclotomic[n, x], x] == EulerPhi[n], {n, 1, 300}]");
    ok("Exponent[Cyclotomic[15015, x], x] == EulerPhi[15015]");
    /* Phi_n(1) = p for n = p^k, 1 for other n > 1; Phi_1(1) = 0 */
    ok("And @@ Table[Cyclotomic[n, 1] == If[PrimePowerQ[n], FactorInteger[n][[1, 1]], 1], {n, 2, 500}]");
    ok("Cyclotomic[1, 1] == 0");
    /* Phi_n(-1) against the polynomial itself */
    ok("And @@ Table[Cyclotomic[n, -1] === (Cyclotomic[n, x] /. x -> -1), {n, 0, 300}]");
    ok("And @@ Table[Cyclotomic[n, -1.] === N[Cyclotomic[n, -1]], {n, 1, 300}]");
    /* Phi_{2m}(x) = Phi_m(-x) for odd m > 1; Phi_{pm}(x) = Phi_m(x^p) for p | m */
    ok("And @@ Table[Cyclotomic[2 m, x] === Expand[Cyclotomic[m, -x]], {m, 3, 99, 2}]");
    ok("And @@ Table[Cyclotomic[n, x] === Expand[Cyclotomic[n/3, x^3]], {n, 9, 297, 9}]");
    /* palindromic for n > 1 */
    ok("And @@ Table[With[{c = CoefficientList[Cyclotomic[n, x], x]}, c === Reverse[c]], {n, 2, 200}]");
}

void test_exact_numeric(void) {
    assert_eval_eq("Cyclotomic[6, 2]", "3", 0);
    assert_eval_eq("Cyclotomic[6, 1/3]", "7/9", 0);
    assert_eval_eq("Cyclotomic[0, 5]", "1", 0);
    assert_eval_eq("Cyclotomic[1, 5]", "4", 0);
    assert_eval_eq("Cyclotomic[2, -1]", "0", 0);
    assert_eval_eq("Cyclotomic[1, 1/2]", "-1/2", 0);
    assert_eval_eq("Cyclotomic[0, 0]", "1", 0);
    assert_eval_eq("Cyclotomic[105, 2]", "473474689919911", 0);
    assert_eval_eq("Cyclotomic[105, 3]", "114691588192970532438241", 0);
    assert_eval_eq("Cyclotomic[105, -2/3]", "74135527286846139602671/79766443076872509863361", 0);
    assert_eval_eq("Cyclotomic[30, 7/5]", "6146641/390625", 0);
    assert_eval_eq("Cyclotomic[6, 10^20]", "9999999999999999999900000000000000000001", 0);
    assert_eval_eq("Cyclotomic[6, 2^100]",
                   "1606938044258990275541962092339894951921974764381296132096001", 0);
    assert_eval_eq("Cyclotomic[15, 10^10]",
                   "99999999990000000000000000000099999999990000000000999999999999999999990000000001", 0);
    /* exact complex */
    assert_eval_eq("Cyclotomic[6, 2 + I]", "2 + 3*I", 0);
    assert_eval_eq("Cyclotomic[6, 1/2 + I/3]", "23/36", 0);
    assert_eval_eq("Cyclotomic[6, 1/2 + I]", "-1/4", 0);
    assert_eval_eq("Cyclotomic[12, I]", "3", 0);
    assert_eval_eq("Cyclotomic[12, 2 + 3 I]", "-113 - 132*I", 0);
    /* the exact closed form agrees with the polynomial everywhere */
    ok("And @@ Flatten[Table[Cyclotomic[n, k] === (Cyclotomic[n, x] /. x -> k), "
       "{n, 0, 60}, {k, {-7, -2, 0, 2, 3, 10, 1/2, -5/3, 22/7}}]]");
}

void test_machine_numeric(void) {
    assert_eval_eq("Cyclotomic[6, 0.5]", "0.75", 0);
    assert_eval_eq("Cyclotomic[6, 2.]", "3.0", 0);
    assert_eval_eq("Cyclotomic[3, 0.]", "1.0", 0);
    assert_eval_eq("Cyclotomic[3, -0.5]", "0.75", 0);
    assert_eval_eq("Cyclotomic[1, -1.5]", "-2.5", 0);
    assert_eval_eq("Cyclotomic[1, 0.]", "-1.0", 0);
    assert_eval_eq("Cyclotomic[1, 1.]", "0.0", 0);
    assert_eval_eq("Cyclotomic[12, 2.5]", "33.8125", 0);
    assert_eval_eq("Cyclotomic[2, 1.*^308]", "1.0*^308", 0);
    assert_eval_eq("Cyclotomic[4, 1.*^-200]", "1.0", 0);
    assert_eval_eq("Head[Cyclotomic[3, 1.5]]", "Real", 0);
    /* the reference's 4.9029285309940195*^8, to a few ulps */
    ok("Abs[Cyclotomic[105, 1.5] - 4.9029285309940195*^8] < 1.*^-6");
    ok("Abs[Cyclotomic[105, 1.5]/N[Cyclotomic[105, 3/2], 30] - 1] < 1.*^-14");
    /* machine complex */
    assert_eval_eq("Cyclotomic[6, 2. + 1. I]", "2.0 + 3.0*I", 0);
    /* the reference keeps -0.25 + 0.*I; Mathilda collapses a zero imaginary part */
    assert_eval_eq("Cyclotomic[6, 0.5 + 1. I]", "-0.25", 0);
    assert_eval_eq("Cyclotomic[2, 1.5 + 0.5 I]", "2.5 + 0.5*I", 0);
    assert_eval_eq("Cyclotomic[3, 2.5 + 1.5 I]", "7.5 + 9.0*I", 0);
    ok("Abs[Cyclotomic[7, 0.3 - 1.7 I] - (1.263239999999998 - 25.328912 I)] < 1.*^-12");
    /* the double result matches the exact value to working precision across
     * many n and x, including x near the unit circle */
    ok("And @@ Flatten[Table[With[{v = Cyclotomic[n, N[x]], w = N[Cyclotomic[n, x], 30]}, "
       "Abs[v - w] <= 1.*^-12 Max[1, Abs[w]]], "
       "{n, 1, 80}, {x, {-3/2, -9/10, -1/3, 1/7, 999/1000, 1001/1000, 6/5, 5/2}}]]");
    ok("And @@ Flatten[Table[With[{v = Cyclotomic[n, N[z]], w = N[Cyclotomic[n, z], 30]}, "
       "Abs[v - w] <= 1.*^-11 Max[1, Abs[w]]], "
       "{n, 1, 60}, {z, {1/2 + I/3, -1 + I, 3/5 + 4/5 I + 1/100, 2 - I/2}}]]");
    /* overflow of the double goes to arbitrary precision, as Power does */
    ok("Abs[Cyclotomic[7, 1.*^100]/10^600 - 1] < 1.*^-14");
    ok("Abs[Cyclotomic[105, -1.*^5]/N[Cyclotomic[105, -10^5], 30] - 1] < 1.*^-15");
    /* ... by the product formula, not the polynomial: 2^40 + 15 is prime, of
     * degree ~10^12, and 1.0000001^(2^40) is past every double */
    ok("PrimeQ[2^40 + 15] && With[{y = SetPrecision[1.0000001, 40], p = 2^40 + 15}, "
       "Abs[Cyclotomic[p, 1.0000001]/((y^p - 1)/(y - 1)) - 1] < 1.*^-14]");
    ok("Abs[Cyclotomic[1000000007, 0.999] - 1/(1 - 0.999)] < 1.*^-9");
    /* a complex root of unity (a 0/0 in the product formula) */
    ok("Abs[Cyclotomic[4, 1. I]] < 1.*^-15");
    ok("Abs[Cyclotomic[8, N[Exp[I Pi/3]]] - (1 + Exp[4 I Pi/3])] < 1.*^-14");
}

void test_arbitrary_precision(void) {
    ok("Abs[Cyclotomic[105, N[3/2, 30]] - N[Cyclotomic[105, 3/2], 40]] < 10^-20");
    ok("Precision[Cyclotomic[5, N[3/2, 30]]] > 25");
    ok("Abs[Cyclotomic[5, 2.5`20 + I] - (19.4375 + 76.25 I)] < 10^-15");
    /* near 1 the product loses nothing to cancellation */
    ok("Abs[Cyclotomic[30, N[-999/1000, 40]]/N[Cyclotomic[30, -999/1000], 60] - 1] < 10^-38");
    ok("Abs[Cyclotomic[2, N[-1 + 10^-20, 40]]/(10^-20) - 1] < 10^-18");
    /* Compile[] at WorkingPrecision -> 30 lowers it (the registry row) */
    assert_eval_eq("Lookup[CompileDiagnostics[{{x, _Real}}, Cyclotomic[105, x], WorkingPrecision -> 30], \"Compiled\"]", "True", 0);
    ok("Abs[Compile[{{x, _Real}}, Cyclotomic[105, x], WorkingPrecision -> 30][N[3/2, 30]] - "
       "N[Cyclotomic[105, 3/2], 40]] < 10^-19");
}

void test_symbolic_x(void) {
    assert_eval_eq("Cyclotomic[6, x + y]", "1 - x - y + (x + y)^2", 0);
    assert_eval_eq("Cyclotomic[6, Sin[y]]", "1 - Sin[y] + Sin[y]^2", 0);
    assert_eval_eq("Cyclotomic[6, Pi]", "1 - Pi + Pi^2", 0);
    assert_eval_eq("Cyclotomic[6, Sqrt[2]]", "3 - Sqrt[2]", 0);
    assert_eval_eq("Cyclotomic[6, y z]", "1 - y z + y^2 z^2", 0);
    assert_eval_eq("Cyclotomic[6, x^2]", "1 - x^2 + x^4", 0);
    assert_eval_eq("Cyclotomic[0, x + y]", "1", 0);
    assert_eval_eq("Cyclotomic[3, Interval[{1, 2}]]", "Interval[{3, 7}]", 0);
    assert_eval_eq("Cyclotomic[2, Indeterminate]", "Indeterminate", 0);
    assert_eval_eq("Cyclotomic[6, a] /. a -> 2", "3", 0);
    ok("Abs[N[Cyclotomic[6, Pi]] - 7.728011747499565] < 1.*^-13");
}

void test_listable(void) {
    assert_eval_eq("Cyclotomic[{1, 2, 3}, x]", "{-1 + x, 1 + x, 1 + x + x^2}", 0);
    assert_eval_eq("Cyclotomic[3, {x, y, 2}]", "{1 + x + x^2, 1 + y + y^2, 7}", 0);
    assert_eval_eq("Cyclotomic[{2, 3}, {x, y}]", "{1 + x, 1 + y + y^2}", 0);
    assert_eval_eq("Cyclotomic[3, {1, 2, {3, 4}}]", "{3, 7, {13, 21}}", 0);
    assert_eval_eq("Cyclotomic[{4, 6, 8}, 2]", "{5, 3, 17}", 0);
    assert_eval_eq("Cyclotomic[3, {2, 2.5, 1/2, I}]", "{7, 9.75, 7/4, I}", 0);
    assert_eval_eq("Cyclotomic[1, {}]", "{}", 0);
    assert_eval_eq("Cyclotomic[{1, 2}, {x, y, z}]", "Cyclotomic[{1, 2}, {x, y, z}]", 0);
}

void test_unevaluated_and_messages(void) {
    /* symbolic n: unevaluated, no message */
    assert_eval_eq("Cyclotomic[n, x]", "Cyclotomic[n, x]", 0);
    assert_eval_eq("Cyclotomic[n, 2]", "Cyclotomic[n, 2]", 0);
    assert_eval_eq("Cyclotomic[1 + n, x]", "Cyclotomic[1 + n, x]", 0);
    assert_eval_eq("Check[Cyclotomic[n, x], fail]", "Cyclotomic[n, x]", 0);
    assert_eval_eq("Check[Cyclotomic[\"a\", x], fail]", "Cyclotomic[\"a\", x]", 0);
    /* a numeric n that is not a non-negative machine integer: ::intnm */
    const char* bad[] = { "-1", "-6", "1/2", "2.", "I", "Pi", "10^20", "2^63" };
    char buf[256];
    for (size_t i = 0; i < sizeof bad / sizeof bad[0]; i++) {
        snprintf(buf, sizeof buf, "Check[Cyclotomic[%s, x], fail, Cyclotomic::intnm]", bad[i]);
        assert_eval_eq(buf, "fail", 0);
        snprintf(buf, sizeof buf, "Head[Quiet[Cyclotomic[%s, x]]]", bad[i]);
        assert_eval_eq(buf, "Cyclotomic", 0);
    }
    assert_eval_eq("Quiet[Cyclotomic[-1, 2]]", "Cyclotomic[-1, 2]", 0);
    /* argument count */
    assert_eval_eq("Check[Cyclotomic[x], fail, Cyclotomic::argr]", "fail", 0);
    assert_eval_eq("Check[Cyclotomic[], fail, Cyclotomic::argrx]", "fail", 0);
    assert_eval_eq("Check[Cyclotomic[1, 2, 3], fail, Cyclotomic::argrx]", "fail", 0);
    assert_eval_eq("Quiet[Cyclotomic[3, x, y]]", "Cyclotomic[3, x, y]", 0);
}

void test_attributes(void) {
    assert_eval_eq("Attributes[Cyclotomic]", "{Listable, Protected}", 0);
    const char* doc = symtab_get_docstring("Cyclotomic");
    if (!doc || !strstr(doc, "Cyclotomic[n, x]")) {
        fprintf(stderr, "FAIL: Cyclotomic has no docstring\n");
        abort();
    }
    assert_eval_eq("Options[Cyclotomic]", "{}", 0);
}

void test_packed_and_compile(void) {
    /* int64 buffer: exact Integers (the reference's {1, 3, 7}) */
    assert_eval_eq("Cyclotomic[6, Developer`ToPackedArray[{1, 2, 3}]]", "{1, 3, 7}", 0);
    ok("Cyclotomic[105, Developer`ToPackedArray[Range[-20, 20]]] === Cyclotomic[105, Range[-20, 20]]");
    /* a value past int64 declines to the exact List path */
    ok("Cyclotomic[105, Developer`ToPackedArray[{2, 10^6}]] === {473474689919911, Cyclotomic[105, 10^6]}");
    ok("Cyclotomic[105, 10^6] > 2^63");
    /* float64: values match the reference's {3., 7., 13.} */
    assert_eval_eq("Cyclotomic[3, Developer`ToPackedArray[{1., 2., 3.}]]", "{3.0, 7.0, 13.0}", 0);
    ok("Developer`PackedArrayQ[Cyclotomic[3, Developer`ToPackedArray[{1., 2., 3.}]]]");
    /* every surface bit for bit: scalar, List, packed List, NDArray, Compile */
    ok("With[{v = Range[-2.5, 2.5, 0.0625]}, With[{s = Cyclotomic[105, #] & /@ v}, "
       "s === Cyclotomic[105, v] && s === Cyclotomic[105, Developer`ToPackedArray[v]] && "
       "s === Normal[Cyclotomic[105, NDArray[v]]] && "
       "s === Compile[{{u, _Real, 1}}, Cyclotomic[105, u]][v] && "
       "s === (Compile[{{u, _Real}}, Cyclotomic[105, u]] /@ v)]]");
    ok("With[{v = Table[0.3 k - 1.1 + (0.7 - 0.05 k) I, {k, 0, 40}]}, With[{s = Cyclotomic[30, #] & /@ v}, "
       "s === Cyclotomic[30, Developer`ToPackedArray[v]] && "
       "s === Normal[Cyclotomic[30, NDArray[v]]] && "
       "s === Compile[{{u, _Complex, 1}}, Cyclotomic[30, u]][v]]]");
    /* Phi_1(1.) = 0. is a value, not an underflow */
    ok("Cyclotomic[1, Developer`ToPackedArray[{1., 2.}]] === {0., 1.}");
    /* Compile[] lowers it at scalar and array shapes */
    assert_eval_eq("Lookup[CompileDiagnostics[{{x, _Real}}, Cyclotomic[5, x]], \"Compiled\"]", "True", 0);
    assert_eval_eq("Lookup[CompileDiagnostics[{{v, _Real, 1}}, Cyclotomic[5, v]], \"Compiled\"]", "True", 0);
    /* a large buffer stays on the buffer */
    ok("Developer`PackedArrayQ[Cyclotomic[15015, Developer`ToPackedArray[Range[0., 0.999, 0.001]]]]");
}

void test_no_leaks(void) {
    assert_eval_leak_free("Cyclotomic[105, x]");
    assert_eval_leak_free("Cyclotomic[15015, x]");
    assert_eval_leak_free("Cyclotomic[2^62, x]");
    assert_eval_leak_free("Cyclotomic[30, x + y]");
    assert_eval_leak_free("Cyclotomic[105, 3]");
    assert_eval_leak_free("Cyclotomic[105, -2/3]");
    assert_eval_leak_free("Cyclotomic[105, 1.5]");
    assert_eval_leak_free("Cyclotomic[30, 0.3 + 0.7 I]");
    assert_eval_leak_free("Cyclotomic[4, 1. I]");
    assert_eval_leak_free("Cyclotomic[7, 1.*^100]");
    assert_eval_leak_free("Cyclotomic[2^40 + 15, 1.0000001]");
    assert_eval_leak_free("Cyclotomic[12, 2 + 3 I]");
    assert_eval_leak_free("Cyclotomic[12, N[2/3, 30]]");
    assert_eval_leak_free("Cyclotomic[12, N[2/3 + I, 30]]");
    assert_eval_leak_free("Cyclotomic[{1, 2, 3}, {x, 2, 2.5}]");
    assert_eval_leak_free("Quiet[Cyclotomic[-1, x]]");
    assert_eval_leak_free("Quiet[Cyclotomic[x]]");
    assert_eval_leak_free("Cyclotomic[105, Developer`ToPackedArray[Range[-20, 20]]]");
    assert_eval_leak_free("Cyclotomic[105, Developer`ToPackedArray[{2, 10^6}]]");
    assert_eval_leak_free("Cyclotomic[105, Developer`ToPackedArray[Range[-1., 1., 0.25]]]");
    assert_eval_leak_free("Cyclotomic[105, NDArray[Range[-1., 1., 0.25]]]");
}

int main(void) {
    symtab_init();
    core_init();
    test_mute_messages();

    TEST(test_reference_0_30);
    TEST(test_large_n);
    TEST(test_identities);
    TEST(test_exact_numeric);
    TEST(test_machine_numeric);
    TEST(test_arbitrary_precision);
    TEST(test_symbolic_x);
    TEST(test_listable);
    TEST(test_unevaluated_and_messages);
    TEST(test_attributes);
    TEST(test_packed_and_compile);
    TEST(test_no_leaks);

    printf("All Cyclotomic tests passed!\n");
    return 0;
}
