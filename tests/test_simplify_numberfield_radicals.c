/* test_simplify_numberfield_radicals.c -- Simplify over the number field of
 * the constants, built exactly as a tower (src/simp/simp_constfield.c), and
 * the radical function field over it (nfrat_radical_normal_form_in).
 *
 *   1. The reported cases: D[F, x] - f for the GeneralisedGoursat and the
 *      Trager antiderivatives of
 *          f = (34 + 9 Sqrt[2] + 6 Sqrt[23 + 17 Sqrt[2]] + 7 x) /
 *              ((-26 - 18 Sqrt[2] + 6 Sqrt[82 + 58 Sqrt[2]]
 *                + 2 (1 + 3 Sqrt[1 + Sqrt[2]]) x + x^2) Sqrt[-56 - 30 x + x^3])
 *      simplify to 0, quickly (the constants lie in a field of degree 16;
 *      before, Simplify ran for minutes, or 49 s without reaching 0).  The
 *      antiderivatives are stored in data/simplify_numberfield/ (argv[1] is
 *      the directory), so the suite does not depend on the integrators.
 *   2. Denesting identities with known answers, derived by hand.
 *   3. Radicals that do not denest stay as they are.
 *   4. Negative and complex radicands: the principal branch.
 *   5. Several independent nested radicals; Root and AlgebraicNumber constants.
 *   6. Zero recognition over K(x)(Sqrt[q]), q of degree 3 and 4.
 *   7. Nonzero expressions that must not collapse.
 *   8. The field itself: degrees and generators (Internal`ConstantField).
 *
 * Every simplification is also checked numerically, to 30 digits, at points
 * of the plane (each side evaluated on its own at 50 digits, so an exact 0 on
 * one side is fine).  ASSERT_MSG throughout (Release defines NDEBUG).
 */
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

static char data_dir[1024] = "data/simplify_numberfield";
static int n_checks = 0;

static const char* F_INTEGRAND =
    "((34 + 9*Sqrt[2] + 6*Sqrt[23 + 17*Sqrt[2]] + 7*x)/((-26 - 18*Sqrt[2] + "
    "6*Sqrt[82 + 58*Sqrt[2]] + 2*(1 + 3*Sqrt[1 + Sqrt[2]])*x + x^2)*Sqrt[-56 - 30*x + x^3]))";

static char* eval_str(const char* input) {
    Expr* e = parse_expression(input);
    Expr* res = evaluate(e);
    char* s = expr_to_string_inputform_display(res);
    expr_free(res);
    expr_free(e);
    return s;
}

static void run_test_at(const char* input, const char* expected, int line) {
    char* s = eval_str(input);
    n_checks++;
    if (strcmp(s, expected) != 0)
        printf("FAIL (line %d): %s\n  expected: %s\n  got:      %s\n", line, input, expected, s);
    ASSERT_MSG(strcmp(s, expected) == 0, "line %d: %s: expected %s, got %s", line, input, expected, s);
    free(s);
}
#define RUN(in, ex) run_test_at((in), (ex), __LINE__)
#define TRUE_(in) run_test_at((in), "True", __LINE__)

/* a and b agree to 30 digits at three points (x complex, x real) */
static void num_equal_at(const char* a, const char* b, int line) {
    char buf[16384];
    snprintf(buf, sizeof buf,
             "Module[{na, nb}, And @@ Table[na = N[(%s) /. x -> p, 50]; nb = N[(%s) /. x -> p, 50];"
             " NumericQ[na] && NumericQ[nb] && Abs[na - nb] < 10^-30 (1 + Abs[nb]),"
             " {p, {7/3 + I/5, -11/4 + 3 I/7, 19/2}}]]", a, b);
    run_test_at(buf, "True", line);
}
#define NUM_EQUAL(a, b) num_equal_at((a), (b), __LINE__)

/* Simplify[in] prints as `expected` and agrees with `in` numerically. */
static void simp_is_at(const char* in, const char* expected, int line) {
    char buf[16384];
    snprintf(buf, sizeof buf, "Simplify[%s]", in);
    run_test_at(buf, expected, line);
    num_equal_at(in, expected, line);
}
#define SIMP_IS(in, ex) simp_is_at((in), (ex), __LINE__)

/* Simplify[in] is not 0, agrees with `in`, and is no larger. */
static void simp_nonzero_at(const char* in, int line) {
    char buf[16384];
    snprintf(buf, sizeof buf,
             "Module[{s = Simplify[%s]}, s =!= 0 && LeafCount[s] <= LeafCount[%s]]", in, in);
    run_test_at(buf, "True", line);
    snprintf(buf, sizeof buf, "Simplify[%s]", in);
    num_equal_at(in, buf, line);
}
#define SIMP_NONZERO(in) simp_nonzero_at((in), __LINE__)

/* ---- 1. the reported cases ---- */

static void load_antiderivatives(void) {
    char buf[2400];
    snprintf(buf, sizeof buf, "(nfG = Get[\"%s/goursat_antiderivative.m\"]; LeafCount[nfG])", data_dir);
    RUN(buf, "925");
    snprintf(buf, sizeof buf, "(nfT = Get[\"%s/trager_antiderivative.m\"]; LeafCount[nfT])", data_dir);
    RUN(buf, "1559");
    char def[1200];
    snprintf(def, sizeof def, "(nff = %s; True)", F_INTEGRAND);
    TRUE_(def);
    /* both antiderivatives are right (numerically, independently of Simplify) */
    NUM_EQUAL("D[nfG, x]", "nff");
    NUM_EQUAL("D[nfT, x]", "nff");
}

static void test_reported_zero(void) {
    /* GeneralisedGoursat: was aborted after 2 min 18 s */
    TRUE_("Module[{t0 = AbsoluteTime[], r}, r = Simplify[D[nfG, x] - nff]; r === 0 && AbsoluteTime[] - t0 < 10]");
    /* Trager: was 49 s and not 0 */
    TRUE_("Module[{t0 = AbsoluteTime[], r}, r = Simplify[D[nfT, x] - nff]; r === 0 && AbsoluteTime[] - t0 < 10]");
    /* a nonzero perturbation survives exactly */
    RUN("Simplify[D[nfG, x] - nff + 1/Sqrt[x^3 - 30 x - 56]]", "1/Sqrt[-56 - 30*x + x^3]");
    RUN("Simplify[D[nfT, x] - nff - x/Sqrt[x^3 - 30 x - 56]]", "-(x/Sqrt[-56 - 30*x + x^3])");
    /* a constant perturbation in the field of the constants */
    TRUE_("Simplify[D[nfG, x] - nff + Sqrt[2] - 1] === -1 + Sqrt[2]");
}

static void test_reported_tidy(void) {
    /* the antiderivative's constants: huge nested radicals, compact over the
     * tower; the result is the same function */
    TRUE_("Module[{s = Simplify[nfG]}, LeafCount[s] < LeafCount[nfG]/2 && FreeQ[s, 571744627280328960]]");
    NUM_EQUAL("Simplify[nfG]", "nfG");
    /* each large atom of the Goursat answer is an element of
     * Q(Sqrt[2], Sqrt[23 + 17 Sqrt[2]], 2^(1/4), Sqrt[3]) */
    RUN("First[Internal`ConstantField[nfG]]", "16");
    RUN("First[Internal`ConstantField[D[nfT, x] - nff]]", "16");
    /* the integrand's field: [K : Q] = 4, generated by Sqrt[2], Sqrt[1 + Sqrt[2]] */
    RUN("Internal`ConstantField[nff]", "{4, {Sqrt[2], Sqrt[1 + Sqrt[2]]}}");
}

/* ---- 2. denesting with known answers ---- */

static void test_denesting(void) {
    /* (1 + Sqrt[2])^2 = 3 + 2 Sqrt[2] */
    SIMP_IS("Sqrt[3 + 2 Sqrt[2]]", "1 + Sqrt[2]");
    /* (Sqrt[2] - 1)^2 = 3 - 2 Sqrt[2], and Sqrt[2] - 1 > 0 */
    SIMP_IS("Sqrt[3 - 2 Sqrt[2]]", "-1 + Sqrt[2]");
    /* (2 - Sqrt[3])^2 = 7 - 4 Sqrt[3] */
    SIMP_IS("Sqrt[7 - 4 Sqrt[3]]", "2 - Sqrt[3]");
    /* a square times 2 in Q(Sqrt[6]): 5 + 2 Sqrt[6] = 2 (1 + Sqrt[6]/2)^2 */
    SIMP_IS("Sqrt[5 + 2 Sqrt[6]]", "Sqrt[2] + Sqrt[3]");
    SIMP_IS("Sqrt[5 - 2 Sqrt[6]]", "-Sqrt[2] + Sqrt[3]");
    /* (23 + 17 Sqrt[2])/(1 + Sqrt[2]) = 11 + 6 Sqrt[2] = (3 + Sqrt[2])^2 */
    SIMP_IS("Sqrt[23 + 17 Sqrt[2]] - (3 + Sqrt[2]) Sqrt[1 + Sqrt[2]]", "0");
    /* (82 + 58 Sqrt[2])/(1 + Sqrt[2]) = 34 + 24 Sqrt[2] = (4 + 3 Sqrt[2])^2 */
    SIMP_IS("Sqrt[82 + 58 Sqrt[2]] - (4 + 3 Sqrt[2]) Sqrt[1 + Sqrt[2]]", "0");
    SIMP_IS("Sqrt[23 + 17 Sqrt[2]]/Sqrt[1 + Sqrt[2]]", "3 + Sqrt[2]");
    TRUE_("Expand[Internal`ConstantFieldReduce[Sqrt[23 + 17 Sqrt[2]] + Sqrt[1 + Sqrt[2]]]"
          " - (4 + Sqrt[2]) Sqrt[1 + Sqrt[2]]] === 0");
    /* (4 Sqrt[3] 2^(1/4) Sqrt[1 + Sqrt[2]])^2 = 48 Sqrt[2] (1 + Sqrt[2]) = 96 + 48 Sqrt[2] */
    RUN("First[Internal`ConstantFieldReduce[{Sqrt[96 + 48 Sqrt[2]], 2^(1/4), Sqrt[3], Sqrt[1 + Sqrt[2]]}]]",
        "4*2^(1/4)*Sqrt[3]*Sqrt[1 + Sqrt[2]]");
    /* 1/6 - 1/(6 Sqrt[2]) = (Sqrt[2] - 1)/(6 Sqrt[2]) = 1/(6 Sqrt[2] (1 + Sqrt[2])):
     * the radical lies in Q(2^(1/4), Sqrt[3], Sqrt[1 + Sqrt[2]]) */
    TRUE_("Module[{r = First[Internal`ConstantFieldReduce[{Sqrt[1/6 - 1/(6 Sqrt[2])], 2^(1/4), Sqrt[3], Sqrt[1 + Sqrt[2]]}]]},"
          " FreeQ[r, 1/6 - 1/(6 Sqrt[2])] && Abs[N[r - Sqrt[1/6 - 1/(6 Sqrt[2])], 50]] < 10^-40]");
    /* (2 + Sqrt[3])^3 = 26 + 15 Sqrt[3] */
    SIMP_IS("(26 + 15 Sqrt[3])^(1/3)", "2 + Sqrt[3]");
    /* Sqrt[2 + Sqrt[3]] = (Sqrt[2] + Sqrt[6])/2 */
    SIMP_IS("Sqrt[2 + Sqrt[3]] - (Sqrt[2] + Sqrt[6])/2", "0");
    /* three levels: Sqrt[3 + 2 Sqrt[2]] = 1 + Sqrt[2], so the outer radicand
     * is 3 + 2 Sqrt[2] again */
    SIMP_IS("Sqrt[Sqrt[3 + 2 Sqrt[2]] + 2 + Sqrt[2]]", "1 + Sqrt[2]");
    /* (3 + 2 Sqrt[2])^(1/4) is a root of y^2 - (1 + Sqrt[2]) over Q(Sqrt[2]),
     * the positive one */
    SIMP_IS("(3 + 2 Sqrt[2])^(1/4)", "Sqrt[1 + Sqrt[2]]");
    SIMP_IS("(3 + 2 Sqrt[2])^(1/4) - Sqrt[1 + Sqrt[2]]", "0");
}

/* ---- 3. not denestable ---- */

static void test_not_denestable(void) {
    /* 1 + Sqrt[2] has norm -1: not a square, nor a rational times one */
    RUN("Simplify[Sqrt[1 + Sqrt[2]]]", "Sqrt[1 + Sqrt[2]]");
    /* norm 2 */
    RUN("Simplify[Sqrt[2 + Sqrt[2]]]", "Sqrt[2 + Sqrt[2]]");
    /* norm 7 */
    RUN("Simplify[Sqrt[3 + Sqrt[2]]]", "Sqrt[3 + Sqrt[2]]");
    /* Sqrt[1 + Sqrt[2]] generates a field of degree 4 */
    RUN("Internal`ConstantField[Sqrt[1 + Sqrt[2]]]", "{4, {Sqrt[2], Sqrt[1 + Sqrt[2]]}}");
    RUN("Internal`ConstantFieldReduce[Sqrt[1 + Sqrt[2]]]", "Sqrt[1 + Sqrt[2]]");
}

/* ---- 4. the principal branch ---- */

static void test_branches(void) {
    /* -3 - 2 Sqrt[2] = -(1 + Sqrt[2])^2 < 0: the principal root is I (1 + Sqrt[2]) */
    SIMP_IS("Sqrt[-3 - 2 Sqrt[2]]", "I*(1 + Sqrt[2])");
    /* -(1 - Sqrt[2])^2 < 0, |1 - Sqrt[2]| = Sqrt[2] - 1 */
    SIMP_IS("Sqrt[-(1 - Sqrt[2])^2]", "-I + I*Sqrt[2]");
    SIMP_IS("Sqrt[(1 - Sqrt[2])^2]", "-1 + Sqrt[2]");
    /* NOT 1 - Sqrt[2]: the principal root is positive */
    SIMP_IS("Sqrt[3 - 2 Sqrt[2]] - (1 - Sqrt[2])", "-2 + 2*Sqrt[2]");
    /* (Sqrt[2] + I)^2 = 1 + 2 I Sqrt[2], Re > 0 */
    SIMP_IS("Sqrt[1 + 2 I Sqrt[2]]", "I + Sqrt[2]");
    /* (1 - I Sqrt[2])^2 = -1 - 2 I Sqrt[2], Re > 0 */
    SIMP_IS("Sqrt[-1 - 2 I Sqrt[2]]", "1 - I*Sqrt[2]");
    /* the principal cube root of a negative real is not real:
     * (-26 - 15 Sqrt[3])^(1/3) = (2 + Sqrt[3]) (-1)^(1/3), not -2 - Sqrt[3] */
    TRUE_("Simplify[(-26 - 15 Sqrt[3])^(1/3)] =!= -2 - Sqrt[3]");
    NUM_EQUAL("Simplify[(-26 - 15 Sqrt[3])^(1/3)]", "(-26 - 15 Sqrt[3])^(1/3)");
    TRUE_("Simplify[(-2 - Sqrt[5])^(1/3)] =!= -(1 + Sqrt[5])/2");
    NUM_EQUAL("Simplify[(-2 - Sqrt[5])^(1/3)]", "(-2 - Sqrt[5])^(1/3)");
    /* ... while the positive one denests (Cardano's case 4) */
    SIMP_IS("(2 + Sqrt[5])^(1/3)", "(1 + Sqrt[5])/2");
    /* a fourth root of a negative: kept exact, the principal value */
    NUM_EQUAL("Simplify[(-3 - 2 Sqrt[2])^(1/4)]", "(-3 - 2 Sqrt[2])^(1/4)");
    /* the radicand is a square, the sign is the principal one */
    SIMP_IS("Sqrt[(Sqrt[1 + Sqrt[2]] - 2)^2]", "2 - Sqrt[1 + Sqrt[2]]");
}

/* ---- 5. several radicals, Root, AlgebraicNumber ---- */

static void test_several_and_roots(void) {
    SIMP_IS("Sqrt[3 + 2 Sqrt[2]] + Sqrt[7 + 4 Sqrt[3]]", "3 + Sqrt[2] + Sqrt[3]");
    /* (1 + Sqrt[2]) (Sqrt[3] - Sqrt[2]) */
    SIMP_IS("Sqrt[3 + 2 Sqrt[2]] Sqrt[5 - 2 Sqrt[6]]", "-2 - Sqrt[2] + Sqrt[3] + Sqrt[6]");
    /* (3 + Sqrt[2]) Sqrt[1 + Sqrt[2]] - 3 Sqrt[1 + Sqrt[2]] = Sqrt[2] Sqrt[1 + Sqrt[2]] */
    SIMP_IS("(Sqrt[23 + 17 Sqrt[2]] - 3 Sqrt[1 + Sqrt[2]]) x/Sqrt[x^3 - 1]",
            "(Sqrt[2]*Sqrt[1 + Sqrt[2]]*x)/Sqrt[-1 + x^3]");
    /* r = Root[#^3 - # - 1 &, 1] (real, ~1.3247): Sqrt[(r + 1)^2] = r + 1 */
    SIMP_IS("Sqrt[Root[#^3 - # - 1 &, 1]^2 + 2 Root[#^3 - # - 1 &, 1] + 1] - Root[#^3 - # - 1 &, 1]", "1");
    /* r^3 - r = 1, so the radicand is 4 */
    SIMP_IS("Sqrt[Root[#^3 - # - 1 &, 1]^3 - Root[#^3 - # - 1 &, 1] + 3]", "2");
    RUN("First[Internal`ConstantField[Sqrt[Root[#^3 - # - 1 &, 1] + 1]]]", "6");
    /* AlgebraicNumber[Sqrt[2], {3, 2}] = 3 + 2 Sqrt[2] = (1 + Sqrt[2])^2 */
    SIMP_IS("Sqrt[AlgebraicNumber[Sqrt[2], {3, 2}]]", "1 + Sqrt[2]");
    RUN("Internal`ConstantField[AlgebraicNumber[Sqrt[2], {3, 2}] + Sqrt[3]]", "{4, {Sqrt[2], Sqrt[3]}}");
}

/* ---- 6. zero recognition over K(x)(Sqrt[q]) ---- */

static void test_function_field_zero(void) {
    /* q of degree 3 */
    SIMP_IS("(Sqrt[23 + 17 Sqrt[2]] - (3 + Sqrt[2]) Sqrt[1 + Sqrt[2]]) x/Sqrt[x^3 - 1] + 1/Sqrt[x^3 - 1]",
            "1/Sqrt[-1 + x^3]");
    /* q of degree 4 */
    SIMP_IS("(Sqrt[3 + 2 Sqrt[2]] x - x - Sqrt[2] x)/Sqrt[x^4 + 1]", "0");
    /* radicands equal in K but written differently: one generator */
    SIMP_IS("D[Log[x + Sqrt[x^2 + Sqrt[23 + 17 Sqrt[2]]]], x] - 1/Sqrt[x^2 + (3 + Sqrt[2]) Sqrt[1 + Sqrt[2]]]", "0");
    /* a rational function over K (no radical of x) */
    SIMP_IS("1/(x - Sqrt[1 + Sqrt[2]]) + 1/(x + Sqrt[1 + Sqrt[2]]) - 2 x/(x^2 - 1 - Sqrt[2])", "0");
    /* ... times a radical of x */
    SIMP_IS("(1/(x - Sqrt[1 + Sqrt[2]]) + 1/(x + Sqrt[1 + Sqrt[2]]) - 2 x/(x^2 - 1 - Sqrt[2]))/Sqrt[x^3 + x + 1]", "0");
    /* an antiderivative with a nested radical in the pole */
    SIMP_IS("D[ArcTanh[Sqrt[x^2 + 1]/Sqrt[2 + Sqrt[2]]]/Sqrt[2 + Sqrt[2]], x]"
            " - (x/((Sqrt[x^2 + 1])(2 + Sqrt[2] - x^2 - 1)))", "0");
    /* Sqrt[x^3 - 1] Sqrt[23 + 17 Sqrt[2]]/((3 + Sqrt[2]) Sqrt[1 + Sqrt[2]]) is Sqrt[x^3 - 1] */
    SIMP_IS("Sqrt[x^3 - 1] Sqrt[23 + 17 Sqrt[2]]/((3 + Sqrt[2]) Sqrt[1 + Sqrt[2]]) - Sqrt[x^3 - 1]", "0");
    /* two radicals of x over K */
    SIMP_IS("(Sqrt[3 + 2 Sqrt[2]] - Sqrt[2]) Sqrt[x^3 - 1] Sqrt[x^4 + 1] - Sqrt[x^3 - 1] Sqrt[x^4 + 1]", "0");
}

/* ---- 7. nonzero must not collapse ---- */

static void test_nonzero(void) {
    SIMP_NONZERO("(Sqrt[23 + 17 Sqrt[2]] - 3 Sqrt[1 + Sqrt[2]]) x/Sqrt[x^3 - 1]");
    RUN("Simplify[Sqrt[5 + 2 Sqrt[6]] - Sqrt[2] - Sqrt[3] + 10^-20]", "1/100000000000000000000");
    SIMP_IS("Sqrt[3 + 2 Sqrt[2]] - 1 + Sqrt[2]", "2*Sqrt[2]");
    SIMP_NONZERO("Sqrt[82 + 58 Sqrt[2]] - (4 + 3 Sqrt[2]) Sqrt[1 + Sqrt[2]] + 1/(x^2 + Sqrt[2])");
    SIMP_NONZERO("Sqrt[x^3 - 1] Sqrt[23 + 17 Sqrt[2]] - (3 + Sqrt[2]) Sqrt[x^3 - 1]");
    /* a near miss: (3 + Sqrt[2])^2 (1 + Sqrt[2]) = 23 + 17 Sqrt[2], not 23 + 16 Sqrt[2] */
    SIMP_NONZERO("Sqrt[23 + 16 Sqrt[2]] - (3 + Sqrt[2]) Sqrt[1 + Sqrt[2]]");
    TRUE_("Simplify[Sqrt[23 + 16 Sqrt[2]] - (3 + Sqrt[2]) Sqrt[1 + Sqrt[2]]] =!= 0");
}

/* ---- 8. the field ---- */

static void test_field(void) {
    RUN("Internal`ConstantField[Sqrt[2] + Sqrt[8]]", "{2, {Sqrt[2]}}");
    RUN("Internal`ConstantField[Sqrt[-3]]", "{4, {I, Sqrt[3]}}");
    RUN("Internal`ConstantField[(-1)^(1/3)]", "{2, {(-1)^(1/3)}}");
    /* 2^(1/4) carries Sqrt[2]; Sqrt[3] is independent */
    RUN("First[Internal`ConstantField[{Sqrt[2], 2^(1/4), Sqrt[3]}]]", "8");
    /* a dependent nested radical is not a generator */
    RUN("Internal`ConstantField[{Sqrt[1 + Sqrt[2]], Sqrt[23 + 17 Sqrt[2]], Sqrt[82 + 58 Sqrt[2]]}]",
        "{4, {Sqrt[2], Sqrt[1 + Sqrt[2]]}}");
    /* no algebraic constant */
    RUN("Internal`ConstantField[x + 1]", "$Failed");
    /* not an exact algebraic constant */
    RUN("Internal`ConstantField[Sqrt[Pi]]", "$Failed");
}

int main(int argc, char** argv) {
    setbuf(stdout, NULL);
    printf("Starting simplify_numberfield_radicals_tests\n");
    if (argc > 1) snprintf(data_dir, sizeof data_dir, "%s", argv[1]);
    symtab_init();
    core_init();

    TEST(load_antiderivatives);
    TEST(test_reported_zero);
    TEST(test_reported_tidy);
    TEST(test_denesting);
    TEST(test_not_denestable);
    TEST(test_branches);
    TEST(test_several_and_roots);
    TEST(test_function_field_zero);
    TEST(test_nonzero);
    TEST(test_field);

    printf("All simplify_numberfield_radicals tests passed (%d checks)\n", n_checks);
    return 0;
}
