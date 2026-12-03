/* test_alg_curves_local.c - algebraic-curves package, wave W1.
 *
 * Local analysis: the number-field layer (ac_nf.c: Trager factorisation and
 * primitive-element extensions), the Duval engine (ac_local.c: ramification,
 * contact sums, delta) exercised directly, and the heads built on them --
 * NewtonPolygon, PuiseuxSeries, AlgebraicCurveSingularities and
 * AlgebraicCurveGenus (whose two independent routes, Riemann-Hurwitz and
 * Plucker, are compared on every curve).  Every head is leak-checked.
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

#ifdef USE_FLINT
#include "ac_nf.h"
#include "ac_local.h"
#endif

#define EQ(in, out) assert_eval_eq(in, out, 0)

#ifdef USE_FLINT
/* ---- the number-field layer --------------------------------------------- */

static AcNF* quad_field(slong c) {      /* Q(sqrt(c)) */
    fmpq_poly_t m;
    fmpq_poly_init(m);
    fmpq_poly_set_coeff_si(m, 2, 1);
    fmpq_poly_set_coeff_si(m, 0, -c);
    AcNF* F = ac_nf_new(m);
    fmpq_poly_clear(m);
    return F;
}

/* Z^4 + 1 over K: number of irreducible factors. */
static slong nfactors_z4p1(AcNF* F) {
    gr_poly_t phi;
    gr_poly_init(phi, F->K);
    GR_MUST_SUCCEED(gr_poly_set_coeff_si(phi, 4, 1, F->K));
    GR_MUST_SUCCEED(gr_poly_set_coeff_si(phi, 0, 1, F->K));
    AcNFFactor fac;
    ASSERT(ac_nf_factor(&fac, phi, F));
    slong n = fac.num;
    slong total = 0;
    for (slong i = 0; i < n; i++) { ASSERT(fac.mult[i] == 1); total += fac.fac[i].length - 1; }
    ASSERT(total == 4);
    ac_nf_factor_clear(&fac);
    gr_poly_clear(phi, F->K);
    return n;
}

static void test_nf_factor(void) {
    AcNF* Q = ac_nf_new_q();
    ASSERT(nfactors_z4p1(Q) == 1);            /* irreducible over Q          */
    ac_nf_free(Q);
    AcNF* K2 = quad_field(2);
    ASSERT(nfactors_z4p1(K2) == 2);           /* (Z^2 +- sqrt2 Z + 1)        */
    ac_nf_free(K2);
    AcNF* Km1 = quad_field(-1);
    ASSERT(nfactors_z4p1(Km1) == 2);          /* (Z^2 +- i)                  */
    ac_nf_free(Km1);
    AcNF* Km2 = quad_field(-2);
    ASSERT(nfactors_z4p1(Km2) == 2);
    ac_nf_free(Km2);
    AcNF* K3 = quad_field(3);
    ASSERT(nfactors_z4p1(K3) == 1);           /* sqrt3 does not split it     */
    ac_nf_free(K3);

    /* multiplicities: (Z - 1)^3 (Z^2 - 2) over Q */
    AcNF* F = ac_nf_new_q();
    gr_poly_t phi, lin, quad;
    gr_poly_init(phi, F->K);
    gr_poly_init(lin, F->K);
    gr_poly_init(quad, F->K);
    GR_MUST_SUCCEED(gr_poly_set_coeff_si(lin, 1, 1, F->K));
    GR_MUST_SUCCEED(gr_poly_set_coeff_si(lin, 0, -1, F->K));
    GR_MUST_SUCCEED(gr_poly_set_coeff_si(quad, 2, 1, F->K));
    GR_MUST_SUCCEED(gr_poly_set_coeff_si(quad, 0, -2, F->K));
    GR_MUST_SUCCEED(gr_poly_pow_ui(phi, lin, 3, F->K));
    GR_MUST_SUCCEED(gr_poly_mul(phi, phi, quad, F->K));
    AcNFFactor fac;
    ASSERT(ac_nf_factor(&fac, phi, F));
    ASSERT(fac.num == 2);
    slong seen = 0;
    for (slong i = 0; i < fac.num; i++) {
        if (fac.fac[i].length == 2) { ASSERT(fac.mult[i] == 3); seen |= 1; }
        if (fac.fac[i].length == 3) { ASSERT(fac.mult[i] == 1); seen |= 2; }
    }
    ASSERT(seen == 3);
    ac_nf_factor_clear(&fac);
    gr_poly_clear(phi, F->K);
    gr_poly_clear(lin, F->K);
    gr_poly_clear(quad, F->K);
    ac_nf_free(F);
}

static void test_nf_extend(void) {
    /* Q(sqrt2)(sqrt3): the images satisfy theta^2 = 2, xi^2 = 3 */
    AcNF* K = quad_field(2);
    gr_poly_t psi;
    gr_poly_init(psi, K->K);
    GR_MUST_SUCCEED(gr_poly_set_coeff_si(psi, 2, 1, K->K));
    GR_MUST_SUCCEED(gr_poly_set_coeff_si(psi, 0, -3, K->K));
    AcNFFactor fac;
    ASSERT(ac_nf_factor(&fac, psi, K));
    ASSERT(fac.num == 1);
    gr_ptr th, xi;
    AcNF* E = ac_nf_extend(K, fac.fac + 0, fac.norm + 0, fac.shift[0], &th, &xi);
    ASSERT(E != NULL && E->deg == 4);
    gr_ptr t = ac_nf_elem_new(E);
    GR_MUST_SUCCEED(gr_sqr(t, th, E->K));
    GR_MUST_SUCCEED(gr_sub_si(t, t, 2, E->K));
    ASSERT(gr_is_zero(t, E->K) == T_TRUE);
    GR_MUST_SUCCEED(gr_sqr(t, xi, E->K));
    GR_MUST_SUCCEED(gr_sub_si(t, t, 3, E->K));
    ASSERT(gr_is_zero(t, E->K) == T_TRUE);
    /* mapping sqrt2 + 1 into E and squaring: 3 + 2 sqrt2 */
    gr_ptr a = ac_nf_elem_new(K), b = ac_nf_elem_new(E), c = ac_nf_elem_new(E);
    GR_MUST_SUCCEED(ac_nf_gen(a, K));
    GR_MUST_SUCCEED(gr_add_si(a, a, 1, K->K));
    GR_MUST_SUCCEED(ac_nf_map(b, E, a, K, th));
    GR_MUST_SUCCEED(gr_sqr(b, b, E->K));
    GR_MUST_SUCCEED(gr_mul_si(c, th, 2, E->K));
    GR_MUST_SUCCEED(gr_add_si(c, c, 3, E->K));
    ASSERT(gr_equal(b, c, E->K) == T_TRUE);
    ac_nf_elem_free(a, K);
    ac_nf_elem_free(b, E);
    ac_nf_elem_free(c, E);
    ac_nf_elem_free(t, E);
    ac_nf_elem_free(th, E);
    ac_nf_elem_free(xi, E);
    ac_nf_free(E);
    ac_nf_factor_clear(&fac);
    gr_poly_clear(psi, K->K);
    ac_nf_free(K);
}

/* ---- the Duval engine ---------------------------------------------------- */

typedef struct { slong delta, places, ram, mult; } LocInfo;

static LocInfo local_at_origin(const char* poly) {
    Expr* p = parse_expression(poly);
    Expr* f = evaluate(p);
    expr_free(p);
    Expr* x = expr_new_symbol("x");
    Expr* y = expr_new_symbol("y");
    ac_bpoly_t B;
    ac_bpoly_init(B);
    ASSERT(ac_bpoly_from_expr(B, f, x, y));
    AcNF* Q = ac_nf_new_q();
    gr_ptr z = ac_nf_elem_new(Q);
    GR_MUST_SUCCEED(gr_zero(z, Q->K));
    AcLoc G;
    ac_loc_init(&G, Q);
    ASSERT(ac_loc_from_bpoly_shift(&G, B, z, z));
    AcLocResult R;
    ac_locres_init(&R);
    ASSERT(ac_loc_analyze(&R, &G));
    LocInfo info;
    ASSERT(ac_locres_delta(&info.delta, &R));
    info.places = ac_locres_places(&R);
    info.ram = ac_locres_ramification(&R);
    info.mult = ac_loc_order(&G);
    ac_locres_clear(&R);
    ac_loc_clear(&G);
    ac_nf_elem_free(z, Q);
    ac_nf_free(Q);
    ac_bpoly_clear(B);
    expr_free(f);
    expr_free(x);
    expr_free(y);
    return info;
}

static void expect_local(const char* poly, slong delta, slong places, slong ram, slong mult) {
    LocInfo i = local_at_origin(poly);
    if (i.delta != delta || i.places != places || i.ram != ram || i.mult != mult) {
        fprintf(stderr, "FAIL local %s: delta %ld places %ld ram %ld mult %ld; want %ld %ld %ld %ld\n",
                poly, (long)i.delta, (long)i.places, (long)i.ram, (long)i.mult,
                (long)delta, (long)places, (long)ram, (long)mult);
        abort();
    }
}

static void test_duval_engine(void) {
    expect_local("y^2 - x^3", 1, 1, 1, 2);                 /* cusp A2         */
    expect_local("y^2 - x^2 - x^3", 1, 2, 0, 2);           /* node A1         */
    expect_local("y^2 - 2 x^2 - x^3", 1, 2, 0, 2);         /* node, conjugate */
    expect_local("y^2 - x^4 - x^5", 2, 2, 0, 2);           /* tacnode A3      */
    expect_local("y^2 - x^5", 2, 1, 1, 2);                 /* A4              */
    expect_local("y^3 - x^7", 6, 1, 2, 3);                 /* E12-type        */
    expect_local("y^3 - x^4", 3, 1, 2, 3);                 /* E6              */
    expect_local("y^3 - x^2 y", 3, 3, 0, 3);              /* D4, 3 lines     */
    expect_local("(y^2 - x^3)^2 - x^7", 9, 2, 2, 4);       /* two cusps, I=7  */
    expect_local("(y^2 - x^3)^2 - 4 x^5 y - x^7", 8, 1, 3, 4);   /* one branch (4; 6, 7) */
    expect_local("y^3 + 2 x^3 y - x^7", 4, 2, 1, 3);
    expect_local("y - x^2", 0, 1, 0, 1);                   /* smooth          */
    expect_local("x - y^2", 0, 1, 1, 1);                   /* vertical tangent */
    expect_local("x^2 - y^3", 1, 1, 2, 2);                 /* cusp along y: e = 3 over x */
}
#endif

/* ---- the heads ------------------------------------------------------------ */

static void genus_ok(const char* f, int g) {
    char buf[512];
    snprintf(buf, sizeof buf, "AlgebraicCurve[%s, {x, y}][\"GenusCertificate\"]", f);
    char want[128];
    snprintf(want, sizeof want, "<|\"RiemannHurwitz\" -> %d, \"Plucker\" -> %d|>", g, g);
    assert_eval_eq(buf, want, 0);
    snprintf(buf, sizeof buf, "AlgebraicCurveGenus[%s, {x, y}]", f);
    snprintf(want, sizeof want, "%d", g);
    assert_eval_eq(buf, want, 0);
}

static void test_genus(void) {
    genus_ok("y - x^2", 0);
    genus_ok("x + y", 0);
    genus_ok("x^2 + y^2 - 1", 0);
    genus_ok("y^2 - x^3", 0);
    genus_ok("y^2 - x^3 - x", 1);
    genus_ok("y^2 - x^3 + x + 1", 1);
    genus_ok("y^2 - x^4 - 1", 1);                    /* quartic model, 2 points at inf */
    genus_ok("y^2 - x^5 + 1", 2);
    genus_ok("y^2 - x^6 + 1", 2);
    genus_ok("y^2 - x^7 - x", 3);
    genus_ok("x^3 y + y^3 + x", 3);                  /* Klein quartic */
    genus_ok("x^4 + y^4 - 1", 3);
    genus_ok("x^5 + y^5 - 1", 6);
    genus_ok("x^6 + y^6 - 1", 10);
    genus_ok("x^8 + y^8 - 1", 21);
    genus_ok("y^3 - x^7", 0);
    genus_ok("y^3 + 2 x^3 y - x^7", 2);
    genus_ok("(x^2 + y^2)^2 - (x^2 - y^2)", 0);      /* lemniscate */
    genus_ok("(x^2 + y^2)^3 - 4 x^2 y^2", 0);        /* four-leaved rose */
    genus_ok("y^2 - (x^2 - 2)^2 (x + 5)", 0);
    genus_ok("(y^2 - x^3)^2 - x^7", 0);
    genus_ok("y^3 - x^2 (x - 1)^2 (x + 1)", 2);      /* superelliptic, 3 branch pts + inf */
    genus_ok("y^7 - x^3 (x - 1)^2 (x + 2)^5", 6);
    genus_ok("y^5 + 3 x^2 y^3 - 7 x y^2 + x^6 - 2 x^4 y + 11", 10);
    genus_ok("x^2 y^2 - x^2 - y^2", 0);              /* singular at both points at inf */
    genus_ok("y^4 - x^3 y - x^7", 3);                
    test_mute_messages();
    EQ("AlgebraicCurveGenus[x^2 - 2 y^2, {x, y}]", "AlgebraicCurveGenus[x^2 - 2 y^2, {x, y}]");
    EQ("Check[AlgebraicCurveGenus[x^2 + x y + y^2, {x, y}], failed]", "failed");
    EQ("AlgebraicCurve[y^2 - x^3 - x, {x, y}][\"Genus\"]", "1");
}

/* High-degree curves whose genus is immediate (benchmark 268, B7).  The genus
 * itself costs milliseconds; the absolute-irreducibility precheck
 * (IrreduciblePolynomialQ[f, Extension -> All]) used to factor f over a number
 * field of degree deg_x f (y^2 = x^n + 1: 33 s at n = 23, ~n^8).  It now
 * certifies from a rational point with one branch, or factors over the
 * smallest field the specialisations offer.  The TimeConstrained limit turns a
 * regression into a failure instead of a hang.  Genera by Riemann-Hurwitz:
 *   y^2 = x^101 + 1        g = 50
 *   y^50 = x^49 + 1        2g - 2 = -100 + 49 * 49 + 49        -> g = 1176
 *   y^6 = x^5 (x-5) (x-1)^3 (x+1)^5 (x+5)^5   (deg 19)
 *        ram 5 + 5 + 4 + 5 + 5 + inf (6 - gcd(6, 19) = 5) = 29 -> g = 9
 *   y^7 = (x-5)^4 (x-2)^3 (x+3)^4 (x+4)^4 (x+5)^4   (deg 19)
 *        ram 5 * 6 + inf 6 = 36 -> 2g - 2 = -14 + 36           -> g = 12 */
static void test_genus_high_degree(void) {
    const char* cases[][2] = {
        { "y^2 - x^101 - 1", "50" },
        { "y^50 - x^49 - 1", "1176" },
        { "y^6 - x^5 (x - 5) (x - 1)^3 (x + 1)^5 (x + 5)^5", "9" },
        { "y^7 - (x - 5)^4 (x - 2)^3 (x + 3)^4 (x + 4)^4 (x + 5)^4", "12" },
    };
    for (size_t i = 0; i < sizeof cases / sizeof cases[0]; i++) {
        char buf[512];
        snprintf(buf, sizeof buf, "TimeConstrained[AlgebraicCurveGenus[%s, {x, y}], 10, $TimedOut]", cases[i][0]);
        assert_eval_eq(buf, cases[i][1], 0);
        snprintf(buf, sizeof buf, "TimeConstrained[Values[AlgebraicCurve[%s, {x, y}][\"GenusCertificate\"]], 10, $TimedOut]",
                 cases[i][0]);
        char want[64];
        snprintf(want, sizeof want, "{%s, %s}", cases[i][1], cases[i][1]);
        assert_eval_eq(buf, want, 0);
    }
}

static void test_singularities(void) {
    EQ("AlgebraicCurveSingularities[x^4 + y^4 - 1, {x, y}]", "{}");
    EQ("AlgebraicCurveSingularities[y^2 - x^3, {x, y}]",
       "{<|\"Point\" -> {0, 0, 1}, \"Multiplicity\" -> 2, \"Delta\" -> 1, \"Branches\" -> 1|>}");
    EQ("AlgebraicCurveSingularities[y^2 - x^2 (x + 1), {x, y}]",
       "{<|\"Point\" -> {0, 0, 1}, \"Multiplicity\" -> 2, \"Delta\" -> 1, \"Branches\" -> 2|>}");
    EQ("AlgebraicCurveSingularities[y^3 - x^7, {x, y}]",
       "{<|\"Point\" -> {0, 0, 1}, \"Multiplicity\" -> 3, \"Delta\" -> 6, \"Branches\" -> 1|>, "
       "<|\"Point\" -> {0, 1, 0}, \"Multiplicity\" -> 4, \"Delta\" -> 9, \"Branches\" -> 1|>}");
    /* algebraic coordinates, and singular points at infinity off the axes */
    EQ("AlgebraicCurveSingularities[y^2 - (x^2 - 2)^2 (x + 5), {x, y}]",
       "{<|\"Point\" -> {Sqrt[2], 0, 1}, \"Multiplicity\" -> 2, \"Delta\" -> 1, \"Branches\" -> 2|>, "
       "<|\"Point\" -> {-Sqrt[2], 0, 1}, \"Multiplicity\" -> 2, \"Delta\" -> 1, \"Branches\" -> 2|>, "
       "<|\"Point\" -> {0, 1, 0}, \"Multiplicity\" -> 3, \"Delta\" -> 4, \"Branches\" -> 1|>}");
    EQ("AlgebraicCurveSingularities[(x^2 + y^2)^2 - (x^2 - y^2), {x, y}]",
       "{<|\"Point\" -> {0, 0, 1}, \"Multiplicity\" -> 2, \"Delta\" -> 1, \"Branches\" -> 2|>, "
       "<|\"Point\" -> {I, 1, 0}, \"Multiplicity\" -> 2, \"Delta\" -> 1, \"Branches\" -> 2|>, "
       "<|\"Point\" -> {-I, 1, 0}, \"Multiplicity\" -> 2, \"Delta\" -> 1, \"Branches\" -> 2|>}");
    /* the point [1 : 0 : 0] */
    EQ("AlgebraicCurveSingularities[x^2 y^2 - x^2 - y^2, {x, y}]",
       "{<|\"Point\" -> {0, 0, 1}, \"Multiplicity\" -> 2, \"Delta\" -> 1, \"Branches\" -> 2|>, "
       "<|\"Point\" -> {0, 1, 0}, \"Multiplicity\" -> 2, \"Delta\" -> 1, \"Branches\" -> 2|>, "
       "<|\"Point\" -> {1, 0, 0}, \"Multiplicity\" -> 2, \"Delta\" -> 1, \"Branches\" -> 2|>}");
    /* sum of delta = arithmetic genus - genus */
    EQ("Total[AlgebraicCurveSingularities[(y^2 - x^3)^2 - x^7, {x, y}][[All, \"Delta\"]]]", "15");
    EQ("AlgebraicCurve[y^2 - x^3, {x, y}][\"Singularities\"][[1, \"Delta\"]]", "1");
    /* a projective curve */
    EQ("AlgebraicCurveSingularities[AlgebraicCurve[y^2 z - x^3, {x, y, z}]]",
       "{<|\"Point\" -> {0, 0, 1}, \"Multiplicity\" -> 2, \"Delta\" -> 1, \"Branches\" -> 1|>}");
}

static void test_newton_polygon(void) {
    EQ("NewtonPolygon[y^3 + 2 x^3 y - x^7, {x, y}, {x, 0}]",
       "<|\"Vertices\" -> {{0, 7}, {1, 3}, {3, 0}}, \"Exponents\" -> {4, 3/2}, \"Multiplicities\" -> {1, 2}|>");
    EQ("NewtonPolygon[y^2 - x^3 - x, {x, y}, {x, Infinity}]",
       "<|\"Vertices\" -> {{0, 0}, {2, 3}}, \"Exponents\" -> {-3/2}, \"Multiplicities\" -> {2}|>");
    EQ("NewtonPolygon[y^2 - x^3 - x, {x, y}, {x, 1}]",
       "<|\"Vertices\" -> {{0, 0}, {2, 0}}, \"Exponents\" -> {0}, \"Multiplicities\" -> {2}|>");
    /* algebraic point: the polygon is the same at every conjugate */
    EQ("NewtonPolygon[y^2 - x^3 - x, {x, y}, {x, I}]",
       "<|\"Vertices\" -> {{0, 1}, {2, 0}}, \"Exponents\" -> {1/2}, \"Multiplicities\" -> {2}|>");
    test_mute_messages();
    EQ("NewtonPolygon[y^2 - x, {x, y}, {y, 0}]", "NewtonPolygon[-x + y^2, {x, y}, {y, 0}]");
}

static void test_puiseux(void) {
    EQ("PuiseuxSeries[y^2 - x^3, {x, y}, {x, 0, 3}]", "{x^(3/2) + O[x]^3}");
    EQ("PuiseuxSeries[y^2 - x^3 - x^4, {x, y}, {x, 0, 3}]", "{x^(3/2) + 1/2 x^(5/2) + O[x]^3}");
    EQ("PuiseuxSeries[y^2 - x^2 - x^3, {x, y}, {x, 0, 3}]",
       "{x + 1/2 x^2 + O[x]^3, -x - 1/2 x^2 + O[x]^3}");
    EQ("PuiseuxSeries[x y^2 - 1, {x, y}, {x, 0, 3}]", "{1/Sqrt[x] + O[x]^3}");
    EQ("PuiseuxSeries[y^2 - x^3 - x, {x, y}, {x, Infinity, 3}]",
       "{1/(1/x)^(3/2) + 1/2 Sqrt[1/x] - 1/8 (1/x)^(5/2) + O[1/x]^3}");
    EQ("PuiseuxSeries[y^2 - x^3, {x, y}, {x, 0, 3}, t]", "{{x -> t^2, y -> t^3 + O[t]^6}}");
    EQ("Length[PuiseuxSeries[y^3 + 2 x^3 y - x^7, {x, y}, {x, 0, 4}]]", "2");
    /* every branch satisfies the curve to the order computed */
    EQ("Union[Table[Simplify[Normal[Series[(x^3 y + y^3 + x) /. y -> b, {x, 0, 4}]]], "
       "{b, PuiseuxSeries[x^3 y + y^3 + x, {x, y}, {x, 0, 6}]}]]", "{0}");
    EQ("Union[Table[Simplify[Normal[Series[((y^2 - x^3)^2 - x^7) /. y -> b, {x, 0, 6}]]], "
       "{b, PuiseuxSeries[(y^2 - x^3)^2 - x^7, {x, y}, {x, 0, 6}]}]]", "{0}");
    EQ("Union[Table[Simplify[Normal[Series[(y^3 - x^2 (x - 1)^2 (x + 1)) /. y -> b, {x, 1, 4}]]], "
       "{b, PuiseuxSeries[y^3 - x^2 (x - 1)^2 (x + 1), {x, y}, {x, 1, 5}]}]]", "{0}");
    test_mute_messages();
    EQ("PuiseuxSeries[y^2 - x, {x, y}, {x, Sqrt[2], 2}]",
       "PuiseuxSeries[-x + y^2, {x, y}, {x, Sqrt[2], 2}]");
    EQ("PuiseuxSeries[y^2 - x, {x, y}, {x, 0, -1}]", "PuiseuxSeries[-x + y^2, {x, y}, {x, 0, -1}]");
}

static void test_methods(void) {
    EQ("AlgebraicCurveGenus`RiemannHurwitz[x^3 y + y^3 + x, {x, y}]", "3");
    EQ("AlgebraicCurveGenus`Plucker[x^3 y + y^3 + x, {x, y}]", "3");
    EQ("AlgebraicCurveGenus`Plucker[AlgebraicCurve[(y^2 - x^3)^2 - x^7, {x, y}]]", "0");
    EQ("AlgebraicCurveGenus[y^2 - x^5 + 1, {x, y}, Method -> \"RiemannHurwitz\"]", "2");
    EQ("AlgebraicCurveGenus[y^2 - x^5 + 1, {x, y}, Method -> \"Plucker\"]", "2");
    EQ("AlgebraicCurveGenus[y^2 - x^5 + 1, {x, y}, Method -> Automatic]", "2");
    EQ("AlgebraicCurve[x^4 + y^4 - 1, {x, y}][\"Genus\", Method -> \"Plucker\"]", "3");
    /* a redundant Method option on a method head is ignored */
    EQ("AlgebraicCurveGenus`Plucker[y^2 - x^3 - x, {x, y}, Method -> \"RiemannHurwitz\"]", "1");
    test_mute_messages();
    EQ("Check[AlgebraicCurveGenus[y^2 - x^3 - x, {x, y}, Method -> \"Bogus\"], failed]", "failed");
    EQ("AlgebraicCurveGenus`RiemannHurwitz[x^2 - 2 y^2, {x, y}]",
       "AlgebraicCurveGenus`RiemannHurwitz[x^2 - 2 y^2, {x, y}]");
    /* every head has an extensive docstring */
    const char* heads[] = { "AlgebraicCurve", "AlgebraicCurveQ", "HomogenizeCurve",
        "AlgebraicCurveSingularities", "AlgebraicCurveGenus", "AlgebraicCurveGenus`RiemannHurwitz",
        "AlgebraicCurveGenus`Plucker", "NewtonPolygon", "PuiseuxSeries" };
    for (size_t i = 0; i < sizeof heads / sizeof heads[0]; i++) {
        char buf[256];
        const char* doc = symtab_get_docstring(heads[i]);
        if (!doc || strlen(doc) < 250) {
            fprintf(stderr, "FAIL: docstring of %s is missing or short\n", heads[i]);
            abort();
        }
        snprintf(buf, sizeof buf, "MemberQ[Attributes[%s], Protected]", heads[i]);
        assert_eval_eq(buf, "True", 0);
    }
}

static void test_leaks(void) {
    test_mute_messages();
    ac_cache_clear();
    if (getenv("AC_LEAK_PROBE")) {
        const char* in = getenv("AC_LEAK_PROBE");
        for (int r = 1; r <= 64; r *= 2)
            fprintf(stderr, "reps %d delta %lld\n", r, (long long)test_eval_live_delta(in, r));
        exit(0);
    }
    assert_eval_leak_free("AlgebraicCurveGenus[x^3 y + y^3 + x, {x, y}]");
    assert_eval_leak_free("AlgebraicCurve[(y^2 - x^3)^2 - x^7, {x, y}][\"GenusCertificate\"]");
    assert_eval_leak_free("AlgebraicCurveSingularities[y^2 - (x^2 - 2)^2 (x + 5), {x, y}]");
    assert_eval_leak_free("AlgebraicCurveSingularities[(x^2 + y^2)^3 - 4 x^2 y^2, {x, y}]");
    assert_eval_leak_free("AlgebraicCurveGenus[x^2 - 2 y^2, {x, y}]");
    assert_eval_leak_free("NewtonPolygon[y^2 - x^3 - x, {x, y}, {x, I}]");
    assert_eval_leak_free("AlgebraicCurveGenus`Plucker[y^3 + 2 x^3 y - x^7, {x, y}]");
    assert_eval_leak_free("AlgebraicCurveGenus[y^2 - x^5 + 1, {x, y}, Method -> \"RiemannHurwitz\"]");
    assert_eval_leak_free("AlgebraicCurveGenus[y^2 - x^5 + 1, {x, y}, Method -> \"Bogus\"]");
    assert_eval_leak_free("PuiseuxSeries[y^3 + 2 x^3 y - x^7, {x, y}, {x, 0, 5}]");
    assert_eval_leak_free("PuiseuxSeries[y^2 - 2 x^2 - x^3, {x, y}, {x, 0, 4}, t]");
    assert_eval_leak_free("PuiseuxSeries[y^2 - x^3 - x, {x, y}, {x, Infinity, 3}]");
    assert_eval_leak_free("PuiseuxSeries[x y^2 - 1, {x, y}, {x, 0, 3}]");
    assert_symbols_stable("NewtonPolygon[y^2 - x^3 - x, {x, y}, {x, Sqrt[3]}]", 4);
    assert_symbols_stable("AlgebraicCurveSingularities[y^3 - x^7, {x, y}]", 4);
    ac_cache_clear();
}

int main(void) {
    symtab_init();
    core_init();
#ifdef USE_FLINT
    TEST(test_nf_factor);
    TEST(test_nf_extend);
    TEST(test_duval_engine);
    TEST(test_genus);
    TEST(test_genus_high_degree);
    TEST(test_singularities);
    TEST(test_newton_polygon);
    TEST(test_puiseux);
    TEST(test_methods);
    TEST(test_leaks);
#endif
    ac_cache_clear();
    printf("All alg_curves local tests passed!\n");
    return 0;
}
