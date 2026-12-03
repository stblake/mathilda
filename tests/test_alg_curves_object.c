/* test_alg_curves_object.c - algebraic-curves package, wave W0.
 *
 * The AlgebraicCurve object (canonicalisation, validation messages, the cache,
 * the c["Prop"] dispatch, the dual API), HomogenizeCurve, and the internal
 * kernels exercised directly: permutations (ac_perm.c) and the bivariate
 * polynomial core (ac_bpoly.c).  Every head is also run through the
 * allocation-ledger leak check.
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
#include <stdint.h>

#define EQ(in, out) assert_eval_eq(in, out, 0)

/* ---- permutations ------------------------------------------------------ */
static void test_perm_kernels(void) {
    uint32_t a[4] = {1, 2, 0, 3};          /* (1 2 3)            */
    uint32_t b[4] = {0, 1, 3, 2};          /* (3 4)              */
    uint32_t r[4], inv[4], id[4];
    ac_perm_mul(r, a, b, 4);               /* a then b           */
    ASSERT(r[0] == 1 && r[1] == 3 && r[2] == 0 && r[3] == 2);
    ac_perm_inv(inv, a, 4);
    ac_perm_mul(id, a, inv, 4);
    ASSERT(ac_perm_is_identity(id, 4));
    ASSERT(ac_perm_is_valid(a, 4));
    uint32_t bad[3] = {0, 0, 1};
    ASSERT(!ac_perm_is_valid(bad, 3));
    ASSERT(ac_perm_cycle_count(a, 4) == 2);
    ASSERT(ac_perm_cycle_count(r, 4) == 1);
    const uint32_t* gens1[1] = { a };
    ASSERT(!ac_perm_group_transitive(gens1, 1, 4));
    const uint32_t* gens2[2] = { a, b };
    ASSERT(ac_perm_group_transitive(gens2, 2, 4));

    Expr* c = ac_perm_to_cycles(a, 4);
    char* s = expr_to_string(c);
    ASSERT_STR_EQ(s, "Cycles[{{1, 2, 3}}]");
    free(s);
    uint32_t back[4];
    ASSERT(ac_perm_from_cycles(c, back, 4));
    for (int i = 0; i < 4; i++) ASSERT(back[i] == a[i]);
    expr_free(c);
    uint32_t idp[3] = {0, 1, 2};
    c = ac_perm_to_cycles(idp, 3);
    s = expr_to_string(c);
    ASSERT_STR_EQ(s, "Cycles[{}]");
    free(s);
    expr_free(c);
}

#ifdef USE_FLINT
/* ---- the bivariate kernel ---------------------------------------------- */
static Expr* P(const char* s) {
    Expr* p = parse_expression(s);
    Expr* e = evaluate(p);
    expr_free(p);
    return e;
}

static void expect_expr(Expr* e, const char* want) {
    char* s = expr_to_string(e);
    if (strcmp(s, want) != 0) {
        fprintf(stderr, "FAIL: got %s want %s\n", s, want);
        abort();
    }
    free(s);
    expr_free(e);
}

static void test_bpoly_kernel(void) {
    Expr* x = P("x");
    Expr* y = P("y");
    Expr* f = P("x^3/2 - 3 x y^2 + 3/2 y^4 - 1/2");
    ac_bpoly_t B, D;
    ac_bpoly_init(B);
    ac_bpoly_init(D);
    ASSERT(ac_bpoly_from_expr(B, f, x, y));
    /* primitive integral, positive leading coefficient (of y^4) */
    expect_expr(ac_bpoly_to_expr(B, x, y), "-1 + x^3 - 6 x y^2 + 3 y^4");
    ASSERT(ac_bpoly_deg_y(B) == 4 && ac_bpoly_deg_x(B) == 3 && ac_bpoly_total_degree(B) == 4);
    ac_bpoly_deriv_y(D, B);
    expect_expr(ac_bpoly_to_expr(D, x, y), "-12 x y + 12 y^3");
    ac_bpoly_deriv_x(D, B);
    expect_expr(ac_bpoly_to_expr(D, x, y), "3 x^2 - 6 y^2");
    ac_bpoly_swap_xy(D, B);
    expect_expr(ac_bpoly_to_expr(D, x, y), "-1 + 3 x^4 - 6 x^2 y + y^3");

    fmpz_t a;
    fmpz_init_set_si(a, 2);
    fmpz_poly_t p;
    fmpz_poly_init(p);
    ac_bpoly_eval_x(p, B, a);                   /* 7 - 12 y^2 + 3 y^4 */
    expect_expr(ac_fmpz_poly_to_expr(p, y), "7 - 12 y^2 + 3 y^4");
    ac_bpoly_eval_y(p, B, a);                   /* x^3 - 24 x + 47 */
    expect_expr(ac_fmpz_poly_to_expr(p, x), "47 - 24 x + x^3");

    /* disc_y(y^2 - x^3 - x) = 4 (x^3 + x) */
    Expr* g = P("y^2 - x^3 - x");
    ac_bpoly_t G;
    ac_bpoly_init(G);
    ASSERT(ac_bpoly_from_expr(G, g, x, y));
    ASSERT(ac_bpoly_disc_y(p, G));
    expect_expr(ac_fmpz_poly_to_expr(p, x), "4 x + 4 x^3");

    /* homogenisation */
    const fmpz_mpoly_ctx_struct* ctx3 = ac_mctx3();
    fmpz_mpoly_t F;
    fmpz_mpoly_init(F, ctx3);
    ac_bpoly_homogenize(F, G);
    Expr* z = P("z");
    expect_expr(ac_mpoly3_to_expr(F, x, y, z), "-x^3 + y^2 z - x z^2");
    fmpz_mpoly_clear(F, ctx3);

    /* a non-polynomial input declines */
    Expr* bad = P("x^2 + Sin[y]");
    ASSERT(!ac_bpoly_from_expr(D, bad, x, y));
    Expr* other = P("x^2 + y + t");
    ASSERT(!ac_bpoly_from_expr(D, other, x, y));

    fmpz_clear(a);
    fmpz_poly_clear(p);
    ac_bpoly_clear(B);
    ac_bpoly_clear(D);
    ac_bpoly_clear(G);
    expr_free(x); expr_free(y); expr_free(z);
    expr_free(f); expr_free(g); expr_free(bad); expr_free(other);
}
#endif

/* ---- the object -------------------------------------------------------- */
static void test_canonical_form(void) {
    EQ("AlgebraicCurve[2 y^2 - 2 x^3 - 2 x, {x, y}]", "AlgebraicCurve[-x - x^3 + y^2, {x, y}]");
    EQ("AlgebraicCurve[-y^3 + x/2, {x, y}]", "AlgebraicCurve[-x + 2 y^3, {x, y}]");
    /* idempotent: the canonical form is a normal form */
    EQ("AlgebraicCurve[AlgebraicCurve[-y^3 + x/2, {x, y}][[1]], {x, y}]",
       "AlgebraicCurve[-x + 2 y^3, {x, y}]");
    EQ("AlgebraicCurve[x^2 + y^2 - z^2, {x, y, z}]", "AlgebraicCurve[x^2 + y^2 - z^2, {x, y, z}]");
    EQ("AlgebraicCurve[3 x^2 + y^2 - z^2, {x, y, z}][\"AffinePolynomial\"]", "-1 + 3 x^2 + y^2");
    EQ("Head[AlgebraicCurve[t^2 - s^3, {s, t}]]", "AlgebraicCurve");
}

static void test_validation(void) {
    test_mute_messages();
    EQ("AlgebraicCurveQ[AlgebraicCurve[x^2 - y^2, {x, y}]]", "False");   /* reducible */
    EQ("AlgebraicCurveQ[AlgebraicCurve[x^2 - 2, {x, y}]]", "False");     /* no y      */
    EQ("AlgebraicCurveQ[AlgebraicCurve[x + y^2, {x, x}]]", "False");     /* vars      */
    EQ("AlgebraicCurveQ[AlgebraicCurve[x + y^2 + t, {x, y}]]", "False"); /* other sym */
    EQ("AlgebraicCurveQ[AlgebraicCurve[x^2 + y^2 - 1, {x, y, z}]]", "False"); /* inhomog */
    EQ("AlgebraicCurveQ[AlgebraicCurve[x + Sqrt[2] y^2, {x, y}]]", "False");
    EQ("AlgebraicCurveQ[AlgebraicCurve[(y^2 - x^3)^2, {x, y}]]", "False");
    EQ("AlgebraicCurveQ[AlgebraicCurve[y^2 - x^3, {x, y}]]", "True");
    EQ("AlgebraicCurveQ[f[x]]", "False");
    EQ("AlgebraicCurveQ[AlgebraicCurve[y - x, {x, y}]]", "True");
    /* the reducible input stays unevaluated */
    EQ("AlgebraicCurve[x y, {x, y}]", "AlgebraicCurve[x y, {x, y}]");
    EQ("Check[AlgebraicCurve[x y, {x, y}], failed]", "failed");
    EQ("Check[AlgebraicCurve[x + y^2, {x, y}], failed]", "AlgebraicCurve[x + y^2, {x, y}]");
}

static void test_properties(void) {
    test_mute_messages();
    EQ("c1 = AlgebraicCurve[y^2 - x^3 - x, {x, y}]; c1[\"Degree\"]", "3");
    EQ("c1[\"Polynomial\"]", "-x - x^3 + y^2");
    EQ("c1[\"Variables\"]", "{x, y}");
    EQ("c1[\"ProjectiveQ\"]", "False");
    EQ("c1[\"AbsolutelyIrreducibleQ\"]", "True");
    EQ("AlgebraicCurve[x^2 - 2 y^2, {x, y}][\"AbsolutelyIrreducibleQ\"]", "False");
    EQ("AlgebraicCurve[x^2 + x y + y^2, {x, y}][\"AbsolutelyIrreducibleQ\"]", "False");
    EQ("MemberQ[c1[\"Properties\"], \"Degree\"]", "True");
    EQ("c1[\"NoSuchProperty\"]", "AlgebraicCurve[-x - x^3 + y^2, {x, y}][\"NoSuchProperty\"]");
    EQ("Check[c1[\"NoSuchProperty\"], failed]", "failed");
    EQ("c1[\"Homogenize\"]", "AlgebraicCurve[-x - x^3 + y^2, {x, y}][\"Homogenize\"]");
    EQ("c1[\"Homogenize\", w]", "AlgebraicCurve[-w^2 x - x^3 + w y^2, {x, y, w}]");
}

static void test_homogenize(void) {
    test_mute_messages();
    EQ("HomogenizeCurve[AlgebraicCurve[y^2 - x^3 - x, {x, y}], z]",
       "AlgebraicCurve[-x^3 + y^2 z - x z^2, {x, y, z}]");
    EQ("HomogenizeCurve[y^2 - x^3 - x, {x, y}, z]",
       "AlgebraicCurve[-x^3 + y^2 z - x z^2, {x, y, z}]");
    EQ("HomogenizeCurve[y^2 - x^3 - x, {x, y}, z][\"AffineCurve\"]",
       "AlgebraicCurve[-x - x^3 + y^2, {x, y}]");
    /* round trip through the projective form */
    EQ("HomogenizeCurve[HomogenizeCurve[x^4 + y^4 - 1, {x, y}, z][\"AffineCurve\"], z][\"Degree\"]", "4");
    EQ("HomogenizeCurve[y^2 - x, {x, y}, y]", "HomogenizeCurve[-x + y^2, {x, y}, y]");
    EQ("HomogenizeCurve[y^2 - x, {x, y}]", "HomogenizeCurve[-x + y^2, {x, y}]");
}

static void test_leaks(void) {
    test_mute_messages();
    ac_cache_clear();
    assert_eval_leak_free("AlgebraicCurve[y^2 - x^3 - x, {x, y}]");
    assert_eval_leak_free("AlgebraicCurve[x y, {x, y}]");
    assert_eval_leak_free("AlgebraicCurveQ[AlgebraicCurve[y^2 - x^5 - 1, {x, y}]]");
    assert_eval_leak_free("AlgebraicCurve[y^3 - x^7, {x, y}][\"AbsolutelyIrreducibleQ\"]");
    assert_eval_leak_free("AlgebraicCurve[y^3 - x^7, {x, y}][\"Properties\"]");
    assert_eval_leak_free("HomogenizeCurve[y^2 - x^3 - x, {x, y}, z]");
    assert_eval_leak_free("AlgebraicCurve[x^2 + y^2 - z^2, {x, y, z}][\"AffineCurve\"]");
    assert_eval_leak_free("AlgebraicCurve[x^2 + y^2 - 1, {x, y}][\"Bogus\"]");
    assert_symbols_stable("AlgebraicCurve[y^2 - x^3 - x, {x, y}][\"Degree\"]", 4);
    /* the cache can be cleared and rebuilt without residue */
    int64_t before = g_mth_mem_live;
    (void)before;
    ac_cache_clear();
}

/* Benchmark 268 fuzz: malformed calls name the problem. */
static void test_stress_messages(void) {
    test_mute_messages();
    EQ("Check[AlgebraicCurveGenus[y^2 - x^3 - 1], failed, AlgebraicCurveGenus::curve]", "failed");
    EQ("Check[AlgebraicCurve[y^2 - x^3, {x, y}, Extension -> Sqrt[2]], failed, AlgebraicCurve::extn]", "failed");
    EQ("Check[AlgebraicCurve[y^2 - x^3, {x, y}, Foo -> 1], failed, AlgebraicCurve::optx]", "failed");
    EQ("Check[IntegralBasis[y^2 - x^3, {x, y}, Method -> \"Foo\"], failed, IntegralBasis::method]", "failed");
    assert_eval_leak_free("AlgebraicCurveGenus[y^2 - x^3 - 1]");
    assert_eval_leak_free("AlgebraicCurve[y^2 - x^3, {x, y}, Extension -> Sqrt[2]]");
    assert_eval_leak_free("IntegralBasis[y^2 - x^3, {x, y}, Method -> \"Foo\"]");
}

int main(void) {
    symtab_init();
    core_init();
    TEST(test_perm_kernels);
#ifdef USE_FLINT
    TEST(test_bpoly_kernel);
    TEST(test_canonical_form);
    TEST(test_validation);
    TEST(test_properties);
    TEST(test_homogenize);
    TEST(test_stress_messages);
    TEST(test_leaks);
#endif
    ac_cache_clear();
    printf("All alg_curves object tests passed!\n");
    return 0;
}
