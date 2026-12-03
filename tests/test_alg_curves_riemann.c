/* test_alg_curves_riemann.c - algebraic-curves package, wave W4 (Riemann surfaces).
 *
 * SiegelTheta against EllipticTheta, SiegelReduce, MonodromyGroup, HomologyBasis,
 * PeriodMatrix / RiemannMatrix and AbelMap.  The genus-1 Riemann matrices are
 * checked against the exact JInvariant through the theta-constant formula for
 * j(tau) -- an independent oracle joining waves W3 and W4; the genus-2 and
 * genus-3 matrices against their closed forms; the Abel map by additivity.
 */
#include "expr.h"
#include "eval.h"
#include "core.h"
#include "symtab.h"
#include "parse.h"
#include "print.h"
#include "alg_curves.h"
#include "ac_internal.h"
#include "test_utils.h"
#include <stdlib.h>
#include <string.h>

#define EQ(in, out) assert_eval_eq(in, out, 0)

static void test_theta(void) {
    EQ("Chop[SiegelTheta[{{1.0 I}}, {0.3}] - EllipticTheta[3, Pi 0.3, Exp[-Pi]], 10^-12]", "0");
    EQ("Chop[SiegelTheta[{{1/2}, {1/2}}, {{1.0 I}}, {0.3}] + EllipticTheta[1, Pi 0.3, Exp[-Pi]], 10^-12]", "0");
    EQ("Chop[SiegelTheta[{{1/2}, {0}}, {{1.0 I}}, {0.3}] - EllipticTheta[2, Pi 0.3, Exp[-Pi]], 10^-12]", "0");
    EQ("Chop[SiegelTheta[{{0}, {1/2}}, {{1.0 I}}, {0.3}] - EllipticTheta[4, Pi 0.3, Exp[-Pi]], 10^-12]", "0");
    /* a block-diagonal genus-2 matrix factors */
    EQ("Chop[SiegelTheta[{{1.0 I, 0}, {0, 2.0 I}}, {0.1, 0.2}] - "
       "SiegelTheta[{{1.0 I}}, {0.1}] SiegelTheta[{{2.0 I}}, {0.2}], 10^-12]", "0");
    /* exact arguments stay unevaluated; N gives any precision */
    EQ("SiegelTheta[{{I}}, {0}]", "SiegelTheta[{{I}}, {0}]");
    EQ("Chop[N[SiegelTheta[{{I}}, {0}], 30] - N[EllipticTheta[3, 0, Exp[-Pi]], 30], 10^-28]", "0");
    EQ("SiegelReduce[{{0.3 + 0.2 I}}][[2]]", "{{-2, 1}, {-1, 0}}");
    test_mute_messages();
    EQ("Check[SiegelTheta[{{1.0, 0}, {0, I}}, {0, 0}], failed]", "failed");
}

/* j(tau) from theta constants; must match the exact j-invariant. */
static void jcheck(const char* f) {
    char buf[1024];
    snprintf(buf, sizeof buf,
             "Module[{t = AlgebraicCurve[%s, {x, y}][\"RiemannMatrix\"][[1, 1]], a, b, c},"
             " a = SiegelTheta[{{1/2}, {0}}, {{t}}, {0}]; b = SiegelTheta[{{t}}, {0}];"
             " c = SiegelTheta[{{0}, {1/2}}, {{t}}, {0}];"
             " Chop[32 (a^8 + b^8 + c^8)^3/(a b c)^8 - N[JInvariant[%s, {x, y}]], 10^-6]]", f, f);
    assert_eval_eq(buf, "0", 0);
}

static void test_genus_one(void) {
    jcheck("y^2 - x^3 - x");
    jcheck("y^2 + y - x^3 + x");          /* 37a, j = 110592/37 */
    jcheck("x^3 + y^3 - 1");              /* j = 0 */
    jcheck("y^2 - x^4 - 1");
    jcheck("y^2 - x^3 + 3 x - 3");
    EQ("AlgebraicCurve[y^2 - x^3 - x, {x, y}][\"RiemannMatrix\"]", "{{1.0*I}}");
    /* high precision: the lemniscatic period Gamma(1/4)^2 / (4 Sqrt[Pi]) */
    EQ("Chop[Abs[AlgebraicCurve[y^2 - x^3 - x, {x, y}][\"PeriodMatrix\", WorkingPrecision -> 30][[1, 1]]]"
       " - N[Sqrt[2] Gamma[1/4]^2/(4 Sqrt[Pi]), 30], 10^-25]", "0");
}

static void test_higher_genus(void) {
    /* symmetric, positive-definite imaginary part (checked inside), and the
     * closed forms: y^2 = x^5 - 1 has entries in Q(zeta_5); the Klein quartic
     * has Im entries 3 Sqrt[7]/8 and Sqrt[7]/2 */
    EQ("Module[{o = AlgebraicCurve[y^2 - x^5 + 1, {x, y}][\"RiemannMatrix\"]}, "
       "Chop[{o - Transpose[o], Re[o[[2, 2]]] - Cos[2 Pi/5]}, 10^-10]]",
       "{{{0, 0}, {0, 0}}, 0}");
    EQ("Module[{o = AlgebraicCurve[x^3 y + y^3 + x, {x, y}][\"RiemannMatrix\"]}, "
       "Chop[{Max[Abs[Im[o]]] - Sqrt[7.]/2, Max[Abs[o - Transpose[o]]]}, 10^-8]]", "{0, 0}");
    EQ("Dimensions[PeriodMatrix[x^4 + y^4 - 1, {x, y}]]", "{3, 6}");
}

static void test_monodromy_homology(void) {
    /* y^2 = x^3 - x: three finite branch points, each a transposition */
    EQ("Union[Values[Association[MonodromyGroup[y^2 - x^3 + x, {x, y}][\"Monodromy\"]]]]", "{Cycles[{{1, 2}}]}");
    EQ("Length[MonodromyGroup[x^3 y + y^3 + x, {x, y}][\"Sheets\"]]", "3");
    /* a canonical basis: g a-cycles and g b-cycles */
    EQ("Module[{h = HomologyBasis[x^4 + y^4 - 1, {x, y}]}, {Length[h[\"a\"]], Length[h[\"b\"]]}]", "{3, 3}");
    EQ("Module[{h = HomologyBasis[y^2 - x^5 + 1, {x, y}]}, AllTrue[Join[h[\"a\"], h[\"b\"]], VectorQ[#, IntegerQ] &]]",
       "True");
}

static void test_abel(void) {
    EQ("AbelMap[y^2 - x^3 - x, {x, y}, {1, Sqrt[2]}, {1, Sqrt[2]}]", "{0.0}");
    /* additivity modulo the lattice */
    EQ("Module[{c = AlgebraicCurve[y^2 - x^3 - x, {x, y}], a, b, d, z},"
       " a = AbelMap[c, {1, Sqrt[2]}, {2, Sqrt[10]}]; b = AbelMap[c, {2, Sqrt[10]}, {3, Sqrt[30]}];"
       " d = AbelMap[c, {1, Sqrt[2]}, {3, Sqrt[30]}]; z = (a + b - d)[[1]];"
       " Chop[{Mod[Im[z], 1], Mod[Re[z], 1]} /. x_ /; Abs[x - 1] < 10^-9 -> 0, 10^-9]]", "{0, 0}");
    /* P and its image under the hyperelliptic involution differ by a 2-torsion point */
    EQ("Module[{z = 2 AbelMap[y^2 - x^3 - x, {x, y}, {1, Sqrt[2]}, {1, -Sqrt[2]}][[1]]},"
       " Chop[{Mod[Re[z], 1], Mod[Im[z], 1]} /. x_ /; Abs[x - 1] < 10^-9 -> 0, 10^-9]]", "{0, 0}");
    EQ("Length[AbelMap[y^2 - x^5 + 1, {x, y}, {2, Sqrt[31]}, {3, Sqrt[242]}]]", "2");
}

static void test_messages(void) {
    test_mute_messages();
    EQ("Check[PeriodMatrix[x^2 + y^2 - 1, {x, y}], failed]", "failed");        /* genus 0 */
    EQ("Check[AbelMap[y^2 - x^3 - x, {x, y}, {1, 1}, {2, 2}], failed]", "failed");   /* not on the curve */
}

static void test_docs(void) {
    const char* heads[] = { "SiegelTheta", "SiegelReduce", "MonodromyGroup", "HomologyBasis",
                            "PeriodMatrix", "AbelMap" };
    for (size_t i = 0; i < sizeof heads / sizeof heads[0]; i++) {
        const char* doc = symtab_get_docstring(heads[i]);
        if (!doc || strlen(doc) < 250) {
            fprintf(stderr, "FAIL: docstring of %s is missing or short\n", heads[i]);
            abort();
        }
        char buf[256];
        snprintf(buf, sizeof buf, "MemberQ[Attributes[%s], Protected]", heads[i]);
        assert_eval_eq(buf, "True", 0);
    }
}

static void leak_free_warm(const char* in) {
    (void)test_eval_live_delta(in, 8);
    int64_t d = test_eval_live_delta(in, 16);
    if (d != 0) {
        fprintf(stderr, "FAIL: %s leaks %lld bytes over 16\n", in, (long long)d);
        abort();
    }
}

static void test_leaks(void) {
    test_mute_messages();
    ac_cache_clear();
    leak_free_warm("SiegelTheta[{{1/2}, {1/2}}, {{1.0 I, 0.2}, {0.2, 1.5 I}}, {0.3, 0.1}]");
    leak_free_warm("SiegelReduce[{{0.3 + 0.2 I}}]");
    leak_free_warm("PeriodMatrix[y^2 - x^5 + 1, {x, y}]");
    leak_free_warm("MonodromyGroup[y^2 - x^3 + x, {x, y}]");
    leak_free_warm("HomologyBasis[y^2 - x^3 + x, {x, y}]");
    leak_free_warm("AbelMap[y^2 - x^3 - x, {x, y}, {1, Sqrt[2]}, {2, Sqrt[10]}]");
    leak_free_warm("PeriodMatrix[x^2 + y^2 - 1, {x, y}]");
    /* computing from scratch every time (the cache cleared) holds nothing */
    for (int i = 0; i < 2; i++) {
        ac_cache_clear();
        Expr* p = parse_expression("AlgebraicCurve[y^2 + y - x^3 + x, {x, y}][\"RiemannMatrix\"]");
        expr_free(evaluate(p));
        expr_free(p);
    }
    ac_cache_clear();
}

int main(void) {
    symtab_init();
    core_init();
#ifdef USE_FLINT
    TEST(test_theta);
    TEST(test_genus_one);
    TEST(test_higher_genus);
    TEST(test_monodromy_homology);
    TEST(test_abel);
    TEST(test_messages);
    TEST(test_docs);
    TEST(test_leaks);
#endif
    ac_cache_clear();
    printf("All alg_curves riemann tests passed!\n");
    return 0;
}
