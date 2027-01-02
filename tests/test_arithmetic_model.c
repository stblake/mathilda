/* Mathilda — the arithmetic model as the tutorial states it
 * (site/docs/tutorials/21-arithmetic-model.md): contagion to the narrowest
 * width, one rounding per machine quotient on every surface, zeros that carry
 * an accuracy, complex powers without a cutoff, and N[expr, p] noticing a
 * function call that amplifies the error of its argument.
 *
 * Expected values come from exact identities, or from the same expression at
 * a much higher precision; every check is a SameQ or an exact inequality. */

#include "eval.h"
#include "parse.h"
#include "expr.h"
#include "symtab.h"
#include "core.h"
#include "print.h"
#include "test_utils.h"
#include <stdio.h>
#include <string.h>
#include <stdlib.h>

static int g_fail = 0;

static void chk(const char* input, const char* expected) {
    Expr* e = parse_expression(input);
    ASSERT_MSG(e != NULL, "parse failed: %s", input);
    Expr* res = evaluate(e);
    char* s = expr_to_string(res);
    if (strcmp(s, expected) != 0) {
        printf("FAIL: %s\n  expected: %s\n  got:      %s\n", input, expected, s);
        g_fail++;
    }
    free(s);
    expr_free(e); expr_free(res);
}

static void chk_true(const char* input) { chk(input, "True"); }

/* ---- machine quotients: one rounding, whoever applies the function ------ */

static void test_mapped_quotient(void) {
    chk_true("SetPrecision[(#/3. &) /@ {7.}, Infinity] === SetPrecision[{7./3.}, Infinity]");
    chk_true("SetPrecision[Map[Function[x, x/3.], {7.}], Infinity] === SetPrecision[{7./3.}, Infinity]");
    chk_true("SetPrecision[Nest[#/3. &, 7., 1], Infinity] === SetPrecision[7./3., Infinity]");
    chk_true("SetPrecision[NestList[#/3. &, 7., 1], Infinity] === SetPrecision[{7., 7./3.}, Infinity]");
    chk_true("SetPrecision[Fold[#1/#2 &, 7., {3.}], Infinity] === SetPrecision[7./3., Infinity]");
    /* an exact divisor is converted first: x/3 is x N[1/3], on both routes */
    chk("amf[x_] := x/3; amv = Table[0.37 k, {k, 1, 60}]", "{0.37, 0.74, 1.11, 1.48, 1.85, 2.22, 2.59, "
        "2.96, 3.33, 3.7, 4.07, 4.44, 4.81, 5.18, 5.55, 5.92, 6.29, 6.66, 7.03, 7.4, 7.77, 8.14, 8.51, "
        "8.88, 9.25, 9.62, 9.99, 10.36, 10.73, 11.1, 11.47, 11.84, 12.21, 12.58, 12.95, 13.32, 13.69, "
        "14.06, 14.43, 14.8, 15.17, 15.54, 15.91, 16.28, 16.65, 17.02, 17.39, 17.76, 18.13, 18.5, "
        "18.87, 19.24, 19.61, 19.98, 20.35, 20.72, 21.09, 21.46, 21.83, 22.2}");
    chk("amex[v_] := SetPrecision[v, Infinity]", "Null");
    chk_true("amex[(#/3 &) /@ amv] === amex[amf /@ amv]");
    chk("amg[x_] := 1.7 x/(x + 2.5)", "Null");
    chk_true("amex[(1.7 #/(# + 2.5) &) /@ amv] === amex[amg /@ amv]");
    chk("amh[x_] := (2/3)/x", "Null");
    chk_true("amex[((2/3)/# &) /@ amv] === amex[amh /@ amv]");
    chk("amk[x_] := 1.5/x", "Null");                       /* an Integer divisor */
    chk_true("amex[(1.5/# &) /@ Range[60]] === amex[amk /@ Range[60]]");
    chk_true("amex[(1.5/# &) /@ {1, 2.5, 3, 1/7, 7.25}] === amex[amk /@ {1, 2.5, 3, 1/7, 7.25}]");
    chk("aml[a_, b_] := a/b + 0.3", "Null");
    chk_true("amex[FoldList[#1/#2 + 0.3 &, 1.7, amv]] === amex[FoldList[aml, 1.7, amv]]");
    chk_true("amex[FoldList[#1/#2 + 0.3 &, 1.7, Range[60]]] === amex[FoldList[aml, 1.7, Range[60]]]");
    /* a Rational numerator is rounded, then divided, on every surface */
    chk_true("amex[(2/3)/0.37] === amex[N[2/3]/0.37]");
    chk_true("amex[Compile[{{x, _Real}}, (2/3)/x] /@ amv] === amex[amh /@ amv]");
    chk_true("amex[(2/3)/amv] === amex[amh /@ amv]");
    chk_true("amex[(2/3)/ToNDArray[amv]] === amex[amh /@ amv]");
    /* imperative loops: Identity keeps the second one in the interpreter */
    chk_true("s = 0.; Do[s = s + 1.7/i, {i, 50}]; t = 0.; Do[t = t + Identity[1.7/i], {i, 50}]; amex[s] === amex[t]");
    chk_true("s = 1.3; Do[s = s/1.1 + 1/i, {i, 50}]; t = 1.3; Do[t = Identity[t/1.1] + 1/i, {i, 50}]; amex[s] === amex[t]");
}

/* ---- complex powers: no absolute cutoff --------------------------------- */

static void test_complex_power_scale(void) {
    /* Arg is 0.7 Pi/4 at every magnitude */
    chk_true("Abs[Arg[(1.*^-20 (1 + I))^0.7] - 0.7 Pi/4] < 10^-15");
    chk_true("Abs[Arg[(1.*^-200 (1 + I))^0.7] - 0.7 Pi/4] < 10^-13");
    chk_true("SetPrecision[(1.*^-20 (1 + I))^0.7, Infinity] === "
             "SetPrecision[Compile[{{z, _Complex}}, z^0.7][1.*^-20 (1 + I)], Infinity]");
}

/* ---- contagion: the narrowest width ------------------------------------- */

static void test_narrowest_width(void) {
    chk("Precision /@ {N[Pi, 10]^N[E, 30], N[Pi, 30]^N[E, 10], Mod[N[Pi, 30], N[1, 10]], "
        "ArcTan[N[1, 10], N[2, 30]], ArcTan[N[1, 30], N[2, 10]], N[-2, 30]^N[1/3, 10]}",
        "{10.0, 10.0, 10.0, 10.0, 10.0, 10.0}");
    chk("Precision /@ {N[Pi, 30]^(1/3), 2^N[E, 30], Mod[N[Pi, 30], 1], ArcTan[1, N[2, 30]], Mod[10, N[3, 30]]}",
        "{30.0, 30.0, 30.0, 30.0, 30.0}");
    chk("Head /@ {Mod[N[Pi, 30], 1.], ArcTan[1., N[2, 30]]}", "{Real, Real}");
    /* Mod: exact reduction of a huge quotient, and the sign of the modulus */
    chk_true("Mod[10^60 + 1, N[7, 30]] == Mod[10^60 + 1, 7]");
    chk_true("SetPrecision[Mod[-N[7, 30], 3], Infinity] === 2");
    chk_true("SetPrecision[Mod[N[7, 30], -3], Infinity] === -2");
    chk_true("Mod[N[6, 30], 3] == 0");
}

static void test_dot_width(void) {
    chk("Precision /@ {{1.`10, 2.`10} . {1, 1}, {1.`10, 2.`10} . {1, 2}, {1, 2} . {1.`10, 2.`10}, "
        "{1.`10, 2.`10} . {1, 1/2}, {{1.`10, 2.`10}} . {{1}, {2}}, {1.`10, 2.`10} . {1.`30, 1}}",
        "{10.0, 10.0, 10.0, 10.0, 10.0, 10.0}");
    chk("Head[{1.`10, 2.`10} . {1., 1}]", "Real");
    chk("Head[{1., 2.} . {1, 1}]", "Real");
    chk("Precision[Table[1.`10, {400}] . Range[400]]", "10.0");       /* a packed partner */
}

/* ---- zeros -------------------------------------------------------------- */

static void test_zeros(void) {
    chk("Head[Exp[1000.] - Exp[1000.]]", "Real");
    chk_true("SetPrecision[(Exp[1000.] - Exp[1000.]) + 1/3, Infinity] === SetPrecision[N[1/3], Infinity]");
    chk("z = 1.`30 - 1.`30; Abs[Accuracy[z/N[10^-20, 30]] - 10] < 1/2", "True");
    chk("Abs[Accuracy[z/2^80] - Accuracy[z 2^-80]] < 1/2", "True");
    chk("Quiet[{z/z, 1/z, z^-1, z^-2, 5/z, z^(-1/2), z^N[-2, 30]}]",
        "{Indeterminate, ComplexInfinity, ComplexInfinity, ComplexInfinity, ComplexInfinity, "
        "ComplexInfinity, ComplexInfinity}");
    chk("Check[1/z, \"said so\"]", "\"said so\"");
}

/* ---- N[expr, p] and ill-conditioned calls ------------------------------- */

/* N[e, 20] against N[e, 80] with room to spare */
static void n20(const char* e) {
    char buf[1024];
    snprintf(buf, sizeof buf,
        "Module[{a = Check[N[%s, 20], $Failed], b = Block[{$MaxExtraPrecision = 2000}, N[%s, 80]]}, "
        "TrueQ[Abs[SetPrecision[a, 80] - b] <= 2 10^-20 Abs[b]]]", e, e);
    chk_true(buf);
}

static void test_n_conditioning(void) {
    n20("Log[1 + Exp[-100]]");
    n20("Sin[Exp[100]]");
    n20("Cos[Exp[90] + 1/3]");
    n20("Sin[Exp[30] + I]");
    n20("ArcCosh[1 + Exp[-90]]");
    n20("ArcSin[1 - Exp[-60]]");
    n20("EllipticK[1 - Exp[-100]]");
    n20("Gamma[-2 + Exp[-50]]");
    n20("Zeta[1 + Exp[-50]]");
    n20("Exp[Exp[20]]");
    n20("(1 + Exp[-100])^Exp[100]");
    n20("Tan[Pi/2 + Exp[-50]]");
    n20("Log[Cos[Exp[-40]]]");
    /* the sum discards its small term and nothing magnifies that: no message */
    n20("1 + Exp[-1000]");
    n20("Cos[1 + Exp[-1000]]");
    n20("Erfc[Sqrt[500]]");
    n20("ArcTan[Exp[100]]");
    /* beyond $MaxExtraPrecision: it must say so */
    chk("Check[N[Log[1 + Exp[-1000]], 20], \"meprec\"]", "\"meprec\"");
    chk("Check[N[Sin[Exp[1000]], 20], \"meprec\"]", "\"meprec\"");
    chk("Check[N[EllipticK[1 - Exp[-1000]], 20], \"meprec\"]", "\"meprec\"");
    /* an inexact argument is what it is: nothing to climb for, no message */
    chk("Check[Precision[N[f[Sin[1.5`20]], 20]], \"message\"]", "20.0");
}

int main(void) {
    symtab_init();
    core_init();
    TEST(test_mapped_quotient);
    TEST(test_complex_power_scale);
    TEST(test_narrowest_width);
    TEST(test_dot_width);
    TEST(test_zeros);
    TEST(test_n_conditioning);
    if (g_fail) { printf("%d arithmetic-model check(s) FAILED\n", g_fail); return 1; }
    printf("All arithmetic-model tests passed!\n");
    return 0;
}
