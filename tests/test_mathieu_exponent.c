/* Tests for MathieuCharacteristicExponent[a, q], the characteristic exponent nu
 * of y'' + (a - 2 q cos 2z) y = 0 (src/special_functions/mathieu_exponent.c).
 *
 * Expected values are literals from the reference kernel (input recorded beside
 * each), except where Mathilda's convention deliberately differs (the band rule
 * for real a, q; the reference's wrong conjugate for some Re q < 0 complex
 * points). Those are checked against the defining relations instead:
 * Cos[Pi nu] = y1(Pi) (from NDSolve in the reference at 30 digits) and
 * MathieuCharacteristicA[nu, q] == a.
 *
 * Covers: exact rules (q = 0), symbolic and exact passthrough, attributes and
 * docstring, 50 machine points across stable and unstable bands, negative a,
 * negative q, large q, complex a and q; arbitrary precision; the inverse
 * relation; Listable, packed and NDArray surfaces against the scalar path;
 * Compile[] at scalar and rank-1 shapes; WorkingPrecision -> 30.
 */

#include "eval.h"
#include "parse.h"
#include "expr.h"
#include "symtab.h"
#include "attr.h"
#include "core.h"
#include "print.h"
#include "test_utils.h"

#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

static void assert_true(const char* input) { assert_eval_eq(input, "True", 0); }

/* |MathieuCharacteristicExponent[a, q] - (er + ei I)| <= tol (1 + |e|). */
static void assert_nu(const char* a, const char* q, double er, double ei, double tol) {
    char buf[512];
    snprintf(buf, sizeof buf,
             "With[{v = MathieuCharacteristicExponent[%s, %s]}, "
             "NumberQ[v] && Abs[v - (%.17g + %.17g I)] <= %g (1 + Abs[%.17g + %.17g I])]",
             a, q, er, ei, tol, er, ei);
    assert_true(buf);
}

void test_mce_exact() {
    assert_eval_eq("MathieuCharacteristicExponent[a, 0]", "Sqrt[a]", 0);
    assert_eval_eq("MathieuCharacteristicExponent[4, 0]", "2", 0);
    assert_eval_eq("MathieuCharacteristicExponent[2, 0]", "Sqrt[2]", 0);
    assert_eval_eq("MathieuCharacteristicExponent[-4, 0]", "2*I", 0);
    assert_eval_eq("MathieuCharacteristicExponent[0, 0]", "0", 0);
    assert_eval_eq("MathieuCharacteristicExponent[1/4, 0]", "1/2", 0);
    assert_eval_eq("MathieuCharacteristicExponent[x^2, 0]", "Sqrt[x^2]", 0);
    /* exact q != 0 and symbolic arguments stay unevaluated */
    assert_eval_eq("MathieuCharacteristicExponent[2, 1]", "MathieuCharacteristicExponent[2, 1]", 0);
    assert_eval_eq("MathieuCharacteristicExponent[a, q]", "MathieuCharacteristicExponent[a, q]", 0);
    assert_eval_eq("MathieuCharacteristicExponent[2, 1, 3]",
                   "MathieuCharacteristicExponent[2, 1, 3]", 0);
    /* an inexact q = 0 numericalizes Sqrt[a] */
    assert_nu("2.", "0", 1.4142135623730951, 0, 1e-15);
    assert_nu("2", "0.", 1.4142135623730951, 0, 1e-15);
    assert_nu("-4.", "0", 0, 2, 1e-15);
    assert_eval_eq("MathieuCharacteristicExponent[a, q] // Head", "MathieuCharacteristicExponent", 0);
    assert_eval_eq("D[MathieuCharacteristicExponent[a, q], a]",
                   "Derivative[1, 0][MathieuCharacteristicExponent][a, q]", 0);
}

void test_mce_attributes() {
    assert_eval_eq("Attributes[MathieuCharacteristicExponent]",
                   "{Listable, NumericFunction, Protected}", 0);
    SymbolDef* d = symtab_get_def("MathieuCharacteristicExponent");
    ASSERT_MSG(d && d->docstring && strstr(d->docstring, "MathieuCharacteristicExponent[a, q]"),
               "docstring missing");
}

/* Real a, real q. Reference values (MathieuCharacteristicExponent[a, q] in the
 * reference kernel) where the band rule agrees with them. */
void test_mce_machine_real() {
    /* below a_0 (band 0): purely imaginary, Im sign = sign q */
    assert_nu("-10.", "0.5", 0, 3.1604778237775526, 1e-13);
    assert_nu("-1.", "1.", 0, 0.8442462228408524, 1e-13);
    assert_nu("-1.", "-1.", 0, -0.8442462228408524, 1e-13);
    assert_nu("-0.5", "0.1", 0, 0.704741203862869, 1e-13);
    assert_nu("-2.", "0.5", 0, 1.3991793914178932, 1e-13);
    assert_nu("-100.", "10.", 0, 9.975019912565251, 1e-13);
    assert_nu("-0.3", "0.", 0, 0.5477225575051661, 1e-15);
    /* odd instability bands: 1 + I t */
    assert_nu("0.", "1.", 1, 0.2813384891241056, 1e-13);
    assert_nu("0.5", "1.", 1, 0.474224256064513, 1e-13);
    assert_nu("1.", "0.1", 1, 0.04994157019841303, 1e-12);
    assert_nu("1.", "1.", 1, 0.453453534347483, 1e-13);
    assert_nu("1.", "-1.", 1, -0.45345353434748303, 1e-13);
    assert_nu("1.5", "1.", 1, 0.32384297267796275, 1e-13);
    assert_nu("-5.", "10.", 1, 2.26314857721124, 1e-13);
    assert_nu("10.", "10.", 3, 0.8985966318882899, 1e-13);
    assert_nu("15.", "10.", 3, 0.37915464751182165, 1e-12);
    assert_nu("9.5", "3.", 3, 0.06147262712903946, 1e-12);
    assert_nu("30.", "20.", 5, 0.5762111561438739, 1e-12);
    assert_nu("50.", "100.", 7, 4.163465355208763, 1e-12);
    /* even instability bands */
    assert_nu("4.", "0.1", 2, 0.00046583613103330244, 1e-11);
    assert_nu("4.", "1.", 2, 0.046430323689922996, 1e-12);
    assert_nu("4.", "-1.", 2, -0.046430323689922996, 1e-12);
    assert_nu("0.", "10.", 2, 1.7691975989163768, 1e-13);
    assert_nu("5.", "10.", 2, 1.3863247170573165, 1e-13);
    assert_nu("20.", "10.", 4, 0.26998360311458913, 1e-12);
    assert_nu("3.", "-5.", 2, -0.7676674460275369, 1e-12);
    /* stability bands: real nu in (r, r + 1) */
    assert_nu("2.", "1.", 1.2165762565478773, 0, 1e-14);
    assert_nu("3.", "1.", 1.6715810891996932, 0, 1e-14);
    assert_nu("5.", "1.", 2.2030007517289945, 0, 1e-14);
    assert_nu("6.", "2.", 2.3422559174195756, 0, 1e-14);
    assert_nu("9.", "0.5", 2.997403350548893, 0, 1e-14);
    assert_nu("9.", "3.", 2.916168593940389, 0, 1e-14);
    assert_nu("12.", "5.", 3.2065375377879204, 0, 1e-14);
    assert_nu("16.", "1.", 3.9958136213346673, 0, 1e-14);
    assert_nu("25.", "0.3", 4.999812470316218, 0, 1e-14);
    assert_nu("100.", "20.", 9.894730783341545, 0, 1e-14);
    assert_nu("1000.", "10.", 31.62198516643175, 0, 1e-14);
    assert_nu("0.2", "0.3", 0.5093610757211381, 0, 1e-14);
    assert_nu("0.9", "0.05", 0.9557544342660617, 0, 1e-14);
    assert_nu("1.1", "0.05", 1.042437106443983, 0, 1e-14);
    assert_nu("3.9", "0.3", 1.9714996411815342, 0, 1e-14);
    assert_nu("4.1", "0.3", 2.020552065481936, 0, 1e-14);
    assert_nu("8.9", "0.2", 2.982862141725512, 0, 1e-14);
    assert_nu("0.25", "0.", 0.5, 0, 1e-15);
    assert_nu("2.5", "0.", 1.5811388300841898, 0, 1e-15);
    /* a stable result is a Real, an unstable one a Complex */
    assert_eval_eq("Head[MathieuCharacteristicExponent[2., 1.]]", "Real", 0);
    assert_eval_eq("Head[MathieuCharacteristicExponent[1., 1.]]", "Complex", 0);
}

/* Where the band rule and the reference differ. The reference's value is an
 * equivalent exponent (+-nu + 2k) in each case; Mathilda's is the band
 * representative, the one MathieuCharacteristicA inverts. */
void test_mce_band_rule() {
    /* reference: 0.4295236468573762 (= 2 - nu); a_1(5) = 1.858 < 2 < b_2(5) = 2.099 */
    assert_nu("2.", "5.", 1.5704763531426238, 0, 1e-13);
    /* reference: 3.1757868259181503 (= 6 - nu); a_2(5) = 7.449 < 9 < b_3(5) = 9.236 */
    assert_nu("9.", "5.", 2.8242131740818497, 0, 1e-13);
    /* reference: 2.3622569710872363 (= 4 - nu); a_1(3) = 2.519 < 3 < b_2(3) = 3.277 */
    assert_nu("3.", "3.", 1.6377430289127637, 0, 1e-13);
    /* reference: 3 + 5.103961341376587 I; 10 characteristic values lie below 1 */
    assert_nu("1.", "100.", 5, 5.103961341376391, 1e-11);
    /* reference: 15 + 17.258550267326676 I (its own NDSolve gives
     * Cos[Pi nu] for Im nu = 17.25853387113); 34 values below 1 */
    assert_nu("1.", "1000.", 17, 17.25853387113057, 1e-10);
    /* reference: 1 + 2.008756649816179 I; 6 values below */
    assert_true("Re[MathieuCharacteristicExponent[1., 21.]] == 3.");
    assert_true("Re[MathieuCharacteristicExponent[-20., 100.]] == 5.");
    /* the inverse relation holds in every stability band */
    assert_true("Abs[MathieuCharacteristicA[MathieuCharacteristicExponent[2., 5.], 5.] - 2.] < 1*^-12");
    assert_true("Abs[MathieuCharacteristicA[MathieuCharacteristicExponent[9., 5.], 5.] - 9.] < 1*^-12");
    assert_true("And @@ Table[With[{nu = MathieuCharacteristicExponent[a, 2.5]}, "
                "Im[nu] != 0 || Abs[MathieuCharacteristicA[nu, 2.5] - a] < 1*^-10], "
                "{a, -3., 30., 0.37}]");
    /* real part continuous and nondecreasing in a across the bands */
    assert_true("With[{r = Table[Re[MathieuCharacteristicExponent[a, 5.]], {a, -10., 40., 0.25}]}, "
                "And @@ Thread[Differences[r] >= -1*^-9]]");
    /* band edges: integer nu up to the square-root conditioning */
    assert_true("Abs[MathieuCharacteristicExponent[MathieuCharacteristicA[1, 2.], 2.] - 1] < 1*^-6");
    assert_true("Abs[MathieuCharacteristicExponent[MathieuCharacteristicB[1, 2.], 2.] - 1] < 1*^-6");
    assert_true("Abs[MathieuCharacteristicExponent[MathieuCharacteristicA[2, 2.], 2.] - 2] < 1*^-6");
    assert_true("Abs[MathieuCharacteristicExponent[MathieuCharacteristicA[0, 2.], 2.]] < 1*^-6");
}

void test_mce_complex() {
    /* reference values */
    assert_nu("1.", "1. + 1. I", 1.3696810649192392, -0.5459403231532409, 1e-12);
    assert_nu("2.", "0.5 I", 1.458211728661808, 0, 1e-12);
    assert_nu("2. + 1. I", "1.", 1.4100297349607969, 0.43445480361079386, 1e-12);
    assert_nu("-1. + 0.5 I", "2. - 1. I", 0.48678593626636074, -0.986215374739002, 1e-12);
    assert_nu("5.", "3. I", 2.213561122703615, 0, 1e-12);
    assert_nu("0.5 I", "0.5 I", 0.43060445873110714, 0.5312941129043467, 1e-12);
    assert_nu("10.", "2. + 3. I", 3.201156941638454, -0.09015646729432929, 1e-12);
    assert_nu("3. - 2. I", "0.", 1.8173540210239707, -0.5502505227003375, 1e-15);
    assert_nu("-3. - 2. I", "0.", 0.5502505227003375, -1.8173540210239707, 1e-15);
    assert_nu("1.", "1. I", 1.586789727628204, 0, 1e-12);
    assert_nu("-3. + 1. I", "1.", 0.2995387665578446, 1.7230078932988981, 1e-12);
    assert_nu("-4. I", "2.", 1.5000629613479695, -1.4772338392470554, 1e-12);
    assert_nu("6.", "2. - 2. I", 2.530044689148893, 0.1600646676821107, 1e-12);
    /* The reference returns the conjugate 0.2995 + ... - 1.7230 I here, whose
     * Cos[Pi nu] is the conjugate of y1(Pi) = 66.0531 - 90.6342 I (the
     * reference's own NDSolve); Cos[Pi nu] is even in q, so (a, -q) has the
     * exponent of (a, q). */
    assert_nu("-3. + 1. I", "-1.", 0.2995387665578446, 1.7230078932988981, 1e-12);
    assert_true("Abs[Cos[Pi MathieuCharacteristicExponent[-3. + I, -1.]] - "
                "(66.05312705499586 - 90.63424812816666 I)] < 1*^-9");
    /* (6, -2 + 2 I): the reference gives 2.5300 - 0.1601 I; its NDSolve
     * y1(Pi) = -0.106417383369376 - 0.521986290981457 I is the conjugate of
     * that value's Cos[Pi nu]. Mathilda: the exponent of (6, 2 - 2 I). */
    assert_nu("6.", "-2. + 2. I", 2.530044689148893, 0.1600646676821107, 1e-12);
    assert_true("Abs[Cos[Pi MathieuCharacteristicExponent[6., -2. + 2. I]] - "
                "(-0.106417383369376 - 0.521986290981457 I)] < 1*^-12");
    assert_true("Abs[Cos[Pi MathieuCharacteristicExponent[1. + I, 1. + I]] - "
                "(-4.006553187175847 - 1.294729918903897 I)] < 1*^-12");
}

void test_mce_arbitrary() {
    /* reference: N[MathieuCharacteristicExponent[2, 1], 30] */
    assert_true("Abs[N[MathieuCharacteristicExponent[2, 1], 30] - "
                "1.2165762565478772517077921201721406425`40] < 10^-28");
    assert_true("Precision[N[MathieuCharacteristicExponent[2, 1], 30]] == 30");
    /* reference: N[MathieuCharacteristicExponent[1, 1], 30] */
    assert_true("Abs[N[MathieuCharacteristicExponent[1, 1], 30] - "
                "(1 + 0.45345353434748305239927149351675096304`40 I)] < 10^-28");
    assert_true("Abs[N[MathieuCharacteristicExponent[-1, 1], 30] - "
                "0.84424622284085236170070711497431213224`40 I] < 10^-28");
    assert_true("Abs[N[MathieuCharacteristicExponent[5, 10], 25] - "
                "(2 + 1.38632471705731652577382025557961517064`40 I)] < 10^-23");
    assert_true("Abs[N[MathieuCharacteristicExponent[1 + I, 2], 25] - "
                "(1.20020495452998190458534536962737116929`40 + "
                "0.82746940955990248070068715924025306869`40 I)] < 10^-23");
    assert_true("Abs[MathieuCharacteristicExponent[2`30, 1`30] - "
                "1.2165762565478772517077921201721406425`40] < 10^-28");
    /* the band rule at arbitrary precision, and agreement with the machine path */
    assert_true("Abs[N[MathieuCharacteristicExponent[2, 5], 20] - 1.5704763531426238] < 1*^-13");
    assert_true("Abs[N[MathieuCharacteristicExponent[4, 1/10], 30] - "
                "(2 + 0.000465836131033273405068847187493`30 I)] < 10^-30");
    assert_true("Abs[N[MathieuCharacteristicExponent[7/2, 1/3], 60] - "
                "N[MathieuCharacteristicExponent[7/2, 1/3], 80]] < 10^-58");
}

void test_mce_surfaces() {
    assert_true("With[{v = N[Range[-2, 12, 1/4]]}, "
                "MathieuCharacteristicExponent[v, 3.] === "
                "Table[MathieuCharacteristicExponent[x, 3.], {x, Developer`FromPackedArray[v]}]]");
    assert_true("With[{v = N[Range[1, 6]]}, "
                "MathieuCharacteristicExponent[2., v] === "
                "Table[MathieuCharacteristicExponent[2., x], {x, Developer`FromPackedArray[v]}]]");
    assert_true("With[{v = N[Range[-2, 12, 1/4]]}, "
                "Normal[MathieuCharacteristicExponent[NDArray[v], 3.]] == "
                "MathieuCharacteristicExponent[v, 3.]]");
    assert_eval_eq("Head[MathieuCharacteristicExponent[NDArray[{1., 2.}], 3.]]", "NDArray", 0);
    assert_eval_eq("CompileDiagnostics[{{x, _Real}}, MathieuCharacteristicExponent[x, 3.]][[1]]",
                   "\"Compiled\" -> True", 0);
    assert_eval_eq("CompileDiagnostics[{{v, _Real, 1}}, MathieuCharacteristicExponent[v, 3.]][[1]]",
                   "\"Compiled\" -> True", 0);
    assert_true("With[{cf = Compile[{{x, _Real}}, MathieuCharacteristicExponent[x, 3.]]}, "
                "cf[4.] === MathieuCharacteristicExponent[4., 3.]]");
    assert_true("With[{cf = Compile[{{v, _Real, 1}}, MathieuCharacteristicExponent[v, 3.]], "
                "v = N[Range[-2, 12, 1/4]]}, "
                "Max[Abs[cf[v] - MathieuCharacteristicExponent[v, 3.]]] == 0]");
    assert_eval_eq("CompileDiagnostics[{{x, _Real}}, MathieuCharacteristicExponent[x, 3], "
                   "WorkingPrecision -> 30][[1]]", "\"Compiled\" -> True", 0);
    assert_true("With[{cf = Compile[{{x, _Real}}, MathieuCharacteristicExponent[x, 3], "
                "WorkingPrecision -> 30]}, "
                "Abs[cf[7/10] - N[MathieuCharacteristicExponent[7/10, 3], 30]] < 10^-27]");
}

void test_mce_leaks() {
    assert_eval_leak_free("MathieuCharacteristicExponent[2., 1.]");
    assert_eval_leak_free("MathieuCharacteristicExponent[1. + I, 2.]");
    assert_eval_leak_free("N[MathieuCharacteristicExponent[1, 1], 30]");
    assert_eval_leak_free("MathieuCharacteristicExponent[N[Range[0, 6]], 3.]");
    assert_eval_leak_free("MathieuCharacteristicExponent[x, 0]");
}

/* Arbitrary precision by the Newton refinement of the Floquet consistency
 * function (mathieu_nu_acb), mapped to the convention by the machine exponent
 * (2027-01 review, finding G6): the same digits as the Taylor integration,
 * which took 11 ms at 30 digits, 59 ms at 100 and 0.66 s at 300 (the reference
 * CAS: 1.0 / 1.5 ms). */
static void test_exponent_fast_mpfr(void) {
    assert_true("Abs[MathieuCharacteristicExponent[2.0000001`100, 1] - "
                "1.216576335790868487037287354892505563531558071861851389209875713439295461834033434102391310502919563`100] < 10^-97");
    assert_true("Abs[MathieuCharacteristicExponent[1`40, 5] - (1 + 0.994388293079397432995994628641049285317715`40 I)] < 10^-37");
    assert_true("Abs[MathieuCharacteristicExponent[9`40, -10] - (3 - 0.800784000593058550052346249407062699674552`40 I)] < 10^-37");
    assert_true("Abs[MathieuCharacteristicExponent[I, 1`40] - (0.866959140770341902033441774723743944465769`40 + 0.748265579884985445323435657326088649804`38 I)] < 10^-36");
    assert_true("First[AbsoluteTiming[Do[MathieuCharacteristicExponent[2.0000001`100 + k/10^9, 1], {k, 10}]]] < 0.1");
}

int main() {
    symtab_init();
    core_init();

    TEST(test_mce_exact);
    TEST(test_mce_attributes);
    TEST(test_mce_machine_real);
    TEST(test_mce_band_rule);
    TEST(test_mce_complex);
    TEST(test_mce_arbitrary);
    TEST(test_mce_surfaces);
    TEST(test_mce_leaks);
    TEST(test_exponent_fast_mpfr);

    printf("All MathieuCharacteristicExponent tests passed.\n");
    return 0;
}
