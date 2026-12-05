/* Tests for NIntegrate's named one-dimensional rules and strategies, its
 * oscillatory methods, and WorkingPrecision on complex contours, rays and
 * principal values (nrule.c, nint_rules.c, nint_contour.c).
 *
 *   - the panel rules themselves (nrule.h): Gauss-Kronrod nodes and weights
 *     against independent tables (the Stieltjes polynomial solved in the
 *     monomial basis in exact rational arithmetic, its roots and the
 *     interpolatory weights by mpmath at 60 digits), and for every accepted
 *     order the structure (count, symmetry, positivity, nesting) and the
 *     degree of exactness of the rule and of its embedded rule, in double and
 *     in MPFR;
 *   - Method -> "GlobalAdaptive" / "LocalAdaptive" / "GaussKronrodRule" /
 *     "LobattoKronrodRule" / "ClenshawCurtisRule", the nested form
 *     {"GlobalAdaptive", Method -> rule, ...} and every sub-option, on
 *     smooth, singular, oscillatory and infinite-range integrands, at machine
 *     precision and WorkingPrecision -> 30;
 *   - "DoubleExponentialOscillatory" and "ExtrapolatingOscillatory";
 *   - the sub-option messages (optx, badopt, method) and NIntegrate::eincr;
 *   - WorkingPrecision on complex segments, contours, rays and principal
 *     values at 20, 30 and 50 digits.
 *
 * Reference values are closed forms or mpmath quadrature at 50 digits; they
 * are compared inside the language. */

#include "core.h"
#include "eval.h"
#include "expr.h"
#include "parse.h"
#include "print.h"
#include "symtab.h"
#include "test_utils.h"
#include "nrule.h"

#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

static char* eval_str(const char* input) {
    Expr* p = parse_expression(input);
    ASSERT(p != NULL);
    Expr* e = evaluate(p);
    expr_free(p);
    char* s = expr_to_string(e);
    expr_free(e);
    return s;
}

/* |input - expected| <= tol |expected| (tol absolute when expected is 0),
 * evaluated at the result's own precision. */
static bool close_rel(const char* input, const char* expected, double tol) {
    char buf[8192];
    snprintf(buf, sizeof buf,
             "Module[{r = (%s), e = (%s)}, NumberQ[r] && "
             "Abs[r - e] <= %.17g Max[Abs[N[e, 60]], 10^-300]]",
             input, expected, tol);
    char* s = eval_str(buf);
    bool ok = (strcmp(s, "True") == 0);
    if (!ok) {
        char b2[8192];
        snprintf(b2, sizeof b2, "{%s, N[%s, 40]}", input, expected);
        char* v = eval_str(b2);
        fprintf(stderr, "  close_rel FAIL: %s vs %s (tol %g): got %s\n", input, expected, tol, v);
        free(v);
    }
    free(s);
    return ok;
}

#define ASSERT_REL(input, expected, tol)                                     \
    ASSERT_MSG(close_rel((input), (expected), (tol)), "%s ~= %s (rel %g)",  \
               (input), (expected), (tol))

#define ASSERT_EQ_STR(input, expected)                                       \
    do {                                                                     \
        char* _s = eval_str(input);                                          \
        ASSERT_MSG(strcmp(_s, (expected)) == 0, "%s => %s (want %s)",        \
                   (input), _s, (expected));                                 \
        free(_s);                                                            \
    } while (0)

/* A WorkingPrecision result: within 10^-digits relative of `expected`, and
 * carrying at least `prec` digits (not a machine number). */
#define ASSERT_WP(input, expected, digits, prec)                             \
    do {                                                                     \
        ASSERT_REL(input, expected, pow(10.0, -(digits)));                   \
        char _b[8192];                                                       \
        snprintf(_b, sizeof _b, "Precision[%s] >= %d", input, (int)(prec));  \
        ASSERT_EQ_STR(_b, "True");                                           \
    } while (0)

/* The message `tag` fires (Check) and the call stays unevaluated. */
static void assert_msg_uneval(const char* call, const char* tag) {
    char buf[4096];
    snprintf(buf, sizeof buf, "Quiet[Check[%s, \"fired\", NIntegrate::%s]]", call, tag);
    char* s = eval_str(buf);
    ASSERT_MSG(strcmp(s, "\"fired\"") == 0 || strcmp(s, "fired") == 0,
               "%s should emit NIntegrate::%s, got %s", call, tag, s);
    free(s);
    snprintf(buf, sizeof buf, "Head[Quiet[%s]]", call);
    s = eval_str(buf);
    ASSERT_MSG(strcmp(s, "NIntegrate") == 0, "%s should stay unevaluated, got head %s", call, s);
    free(s);
}

/* No message at all. */
static void assert_silent(const char* call) {
    char buf[4096];
    snprintf(buf, sizeof buf, "Quiet[Check[%s; \"quiet\", \"fired\"]]", call);
    char* s = eval_str(buf);
    ASSERT_MSG(strcmp(s, "\"quiet\"") == 0 || strcmp(s, "quiet") == 0,
               "%s should emit no message, got %s", call, s);
    free(s);
}

/* ---------------------------------------------------------------------- *
 *  The rule tables                                                        *
 * ---------------------------------------------------------------------- */

/* Gauss-Kronrod 2n+1 nodes and weights, independent references (see the
 * header comment), ascending. */
static const double gk1_ref[3][2] = {
    {-0.774596669241483377035853079956, 0.555555555555555555555555555556},
    {0.0, 0.888888888888888888888888888889},
    {0.774596669241483377035853079956, 0.555555555555555555555555555556}};
static const double gk2_ref[5][2] = {
    {-0.925820099772551461566566776584, 0.19797979797979797979797979798},
    {-0.577350269189625764509148780502, 0.490909090909090909090909090909},
    {0.0, 0.622222222222222222222222222222},
    {0.577350269189625764509148780502, 0.490909090909090909090909090909},
    {0.925820099772551461566566776584, 0.19797979797979797979797979798}};
static const double gk5_ref[11][2] = {
    {-0.984085360094842464496172934636, 0.0425820367510818328645094508477},
    {-0.906179845938663992797626878299, 0.115233316622473394024626845881},
    {-0.754166726570849220440817166946, 0.186800796556492657467800026878},
    {-0.5384693101056830910363144207, 0.241040339228647586699942611223},
    {-0.279630413161783193413466522749, 0.272849801912558922340993264484},
    {0.0, 0.282987417857491213204255601371},
    {0.279630413161783193413466522749, 0.272849801912558922340993264484},
    {0.5384693101056830910363144207, 0.241040339228647586699942611223},
    {0.754166726570849220440817166946, 0.186800796556492657467800026878},
    {0.906179845938663992797626878299, 0.115233316622473394024626845881},
    {0.984085360094842464496172934636, 0.0425820367510818328645094508477}};
/* n = 7 is QUADPACK's QK15 and n = 10 its QK21 */
static const double gk7_ref[15][2] = {
    {-0.991455371120812639206854697526, 0.022935322010529224963732008059},
    {-0.949107912342758524526189684048, 0.0630920926299785532907006631892},
    {-0.864864423359769072789712788641, 0.104790010322250183839876322542},
    {-0.741531185599394439863864773281, 0.14065325971552591874518959051},
    {-0.586087235467691130294144838259, 0.169004726639267902826583426599},
    {-0.405845151377397166906606412077, 0.190350578064785409913256402421},
    {-0.207784955007898467600689403773, 0.204432940075298892414161999235},
    {0.0, 0.209482141084727828012999174892},
    {0.207784955007898467600689403773, 0.204432940075298892414161999235},
    {0.405845151377397166906606412077, 0.190350578064785409913256402421},
    {0.586087235467691130294144838259, 0.169004726639267902826583426599},
    {0.741531185599394439863864773281, 0.14065325971552591874518959051},
    {0.864864423359769072789712788641, 0.104790010322250183839876322542},
    {0.949107912342758524526189684048, 0.0630920926299785532907006631892},
    {0.991455371120812639206854697526, 0.022935322010529224963732008059}};
static const double gk10_ref[21][2] = {
    {-0.995657163025808080735527280689, 0.0116946388673718742780643960622},
    {-0.973906528517171720077964012084, 0.0325581623079647274788189724594},
    {-0.93015749135570822600120718006, 0.0547558965743519960313813002446},
    {-0.865063366688984510732096688423, 0.0750396748109199527670431409162},
    {-0.780817726586416897063717578345, 0.0931254545836976055350654650834},
    {-0.679409568299024406234327365115, 0.109387158802297641899210590326},
    {-0.562757134668604683339000099273, 0.123491976262065851077958109831},
    {-0.433395394129247190799265943166, 0.134709217311473325928054001772},
    {-0.294392862701460198131126603104, 0.142775938577060080797094273139},
    {-0.14887433898163121088482600113, 0.147739104901338491374841515972},
    {0.0, 0.14944555400291690566493646839},
    {0.14887433898163121088482600113, 0.147739104901338491374841515972},
    {0.294392862701460198131126603104, 0.142775938577060080797094273139},
    {0.433395394129247190799265943166, 0.134709217311473325928054001772},
    {0.562757134668604683339000099273, 0.123491976262065851077958109831},
    {0.679409568299024406234327365115, 0.109387158802297641899210590326},
    {0.780817726586416897063717578345, 0.0931254545836976055350654650834},
    {0.865063366688984510732096688423, 0.0750396748109199527670431409162},
    {0.93015749135570822600120718006, 0.0547558965743519960313813002446},
    {0.973906528517171720077964012084, 0.0325581623079647274788189724594},
    {0.995657163025808080735527280689, 0.0116946388673718742780643960622}};

static void check_gk_table(int n, const double (*ref)[2]) {
    const NrRule* R = nr_rule_get(NR_GAUSS_KRONROD, n, 0);
    ASSERT(R != NULL);
    ASSERT(R->m == 2 * n + 1);
    for (int i = 0; i < R->m; i++) {
        ASSERT_MSG(fabs(R->x[i] - ref[i][0]) <= 2e-16, "GK n=%d node %d: %.17g vs %.17g",
                   n, i, R->x[i], ref[i][0]);
        ASSERT_MSG(fabs(R->w[i] - ref[i][1]) <= 4e-16, "GK n=%d weight %d: %.17g vs %.17g",
                   n, i, R->w[i], ref[i][1]);
    }
}

static void test_gk_tables_vs_reference(void) {
    check_gk_table(1, gk1_ref);
    check_gk_table(2, gk2_ref);
    check_gk_table(5, gk5_ref);
    check_gk_table(7, gk7_ref);
    check_gk_table(10, gk10_ref);
#ifdef USE_MPFR
    /* at 200 bits, the 30-digit reference of QK15 (agreement limited by the
     * reference's 30 digits) */
    const NrRule* R = nr_rule_get(NR_GAUSS_KRONROD, 7, 200);
    ASSERT(R != NULL && R->mx != NULL);
    static const char* x7[] = {
        "-0.991455371120812639206854697526", "-0.949107912342758524526189684048",
        "-0.864864423359769072789712788641", "-0.741531185599394439863864773281",
        "-0.586087235467691130294144838259", "-0.405845151377397166906606412077",
        "-0.207784955007898467600689403773" };
    static const char* w7[] = {
        "0.022935322010529224963732008059", "0.0630920926299785532907006631892",
        "0.104790010322250183839876322542", "0.14065325971552591874518959051",
        "0.169004726639267902826583426599", "0.190350578064785409913256402421",
        "0.204432940075298892414161999235" };
    mpfr_t r, d;
    mpfr_inits2(200, r, d, (mpfr_ptr)0);
    for (int i = 0; i < 7; i++) {
        mpfr_set_str(r, x7[i], 10, MPFR_RNDN);
        mpfr_sub(d, R->mx[i], r, MPFR_RNDN);
        ASSERT_MSG(fabs(mpfr_get_d(d, MPFR_RNDN)) < 1e-29, "QK15 node %d at 200 bits", i);
        mpfr_set_str(r, w7[i], 10, MPFR_RNDN);
        mpfr_sub(d, R->mw[i], r, MPFR_RNDN);
        ASSERT_MSG(fabs(mpfr_get_d(d, MPFR_RNDN)) < 1e-29, "QK15 weight %d at 200 bits", i);
    }
    mpfr_clears(r, d, (mpfr_ptr)0);
#endif
}

/* |sum w x^k - integral of x^k over [-1, 1]| in double. */
static double rule_moment_err(const double* x, const double* w, int m, int k) {
    long double s = 0.0L;
    for (int i = 0; i < m; i++) s += (long double)w[i] * powl((long double)x[i], k);
    double exact = (k % 2) ? 0.0 : 2.0 / (k + 1);
    return fabs((double)s - exact);
}

/* The rule integrates x^k exactly for k <= deg, and its embedded rule for
 * k <= edeg; the full rule is NOT exact at deg + 1 (or deg + 2 when deg + 1 is
 * odd, which symmetry makes exact) when `strict`. */
static void check_rule(NrKind kind, int n, int m, int deg, int edeg, bool strict,
                       bool positive) {
    const NrRule* R = nr_rule_get(kind, n, 0);
    ASSERT_MSG(R != NULL, "rule kind %d n %d", (int)kind, n);
    ASSERT_MSG(R->m == m, "rule kind %d n %d: %d nodes, want %d", (int)kind, n, R->m, m);
    double sw = 0.0, swe = 0.0;
    int ne = 0;
    for (int i = 0; i < m; i++) {
        if (i > 0) ASSERT_MSG(R->x[i] > R->x[i - 1], "kind %d n %d nodes ascending", (int)kind, n);
        ASSERT(R->x[i] >= -1.0 && R->x[i] <= 1.0);
        ASSERT_MSG(R->x[i] == -R->x[m - 1 - i] && R->w[i] == R->w[m - 1 - i],
                   "kind %d n %d symmetric", (int)kind, n);
        if (positive) ASSERT_MSG(R->w[i] > 0.0, "kind %d n %d weight %d positive", (int)kind, n, i);
        sw += R->w[i];
        swe += R->we[i];
        if (R->we[i] != 0.0) ne++;
    }
    ASSERT_MSG(fabs(sw - 2.0) < 1e-14 && fabs(swe - 2.0) < 1e-14, "kind %d n %d weights sum", (int)kind, n);
    for (int k = 0; k <= deg; k++)
        ASSERT_MSG(rule_moment_err(R->x, R->w, m, k) < 2e-14,
                   "kind %d n %d exact at degree %d (err %g)", (int)kind, n, k,
                   rule_moment_err(R->x, R->w, m, k));
    for (int k = 0; k <= edeg; k++)
        ASSERT_MSG(rule_moment_err(R->x, R->we, m, k) < 2e-14,
                   "kind %d n %d embedded exact at degree %d", (int)kind, n, k);
    if (strict) {
        int k = deg + 1;
        if (k % 2) k++;
        ASSERT_MSG(rule_moment_err(R->x, R->w, m, k) > 1e-12,
                   "kind %d n %d should not be exact at degree %d", (int)kind, n, k);
    }
    (void)ne;
}

static void test_rule_structure_and_exactness(void) {
    for (int n = 1; n <= 30; n++) {
        int deg = 3 * n + 1 + (n % 2);
        check_rule(NR_GAUSS_KRONROD, n, 2 * n + 1, deg, 2 * n - 1, n <= 10, true);
        /* the Gauss nodes carry the embedded rule (odd positions) */
        const NrRule* R = nr_rule_get(NR_GAUSS_KRONROD, n, 0);
        for (int i = 0; i < R->m; i++)
            ASSERT((R->we[i] != 0.0) == (i % 2 == 1));
    }
    check_rule(NR_GAUSS_KRONROD, 50, 101, 151, 99, false, true);
    for (int n = 2; n <= 20; n++) {
        int deg = 3 * n - 3 + (n % 2);
        check_rule(NR_LOBATTO_KRONROD, n, 2 * n - 1, deg, 2 * n - 3, n <= 10, true);
        const NrRule* R = nr_rule_get(NR_LOBATTO_KRONROD, n, 0);
        ASSERT(R->x[0] == -1.0 && R->x[R->m - 1] == 1.0);
        for (int i = 0; i < R->m; i++)
            ASSERT((R->we[i] != 0.0) == (i % 2 == 0));
    }
    /* n odd points: exact to degree n; the embedded (n+1)/2 points to
     * (n+1)/2 - 1, plus one when that count is odd */
    for (int n = 3; n <= 65; n += 2) {
        int me = (n + 1) / 2;
        check_rule(NR_CLENSHAW_CURTIS, n, n, n, me - 1 + (me % 2), n <= 21, true);
    }
    for (int n = 3; n <= 9; n += 2) {
        int me = (n + 1) / 2;
        check_rule(NR_NEWTON_COTES, n, n, n, me - 1 + (me % 2), true, n <= 7);
    }
    /* "Points" normalisation and range */
    ASSERT(nr_points_normalise(NR_CLENSHAW_CURTIS, 4) == 5);
    ASSERT(nr_points_normalise(NR_NEWTON_COTES, 6) == 7);
    ASSERT(nr_points_normalise(NR_GAUSS_KRONROD, 4) == 4);
    ASSERT(nr_rule_get(NR_CLENSHAW_CURTIS, 4, 0)->m == 5);
    ASSERT(nr_rule_get(NR_GAUSS_KRONROD, 0, 0) == NULL);
    ASSERT(nr_rule_get(NR_GAUSS_KRONROD, NR_GK_MAX_POINTS + 1, 0) == NULL);
    ASSERT(nr_rule_get(NR_LOBATTO_KRONROD, 1, 0) == NULL);
    ASSERT(nr_rule_get(NR_CLENSHAW_CURTIS, 2, 0) == NULL);
    /* cached: the same table */
    ASSERT(nr_rule_get(NR_GAUSS_KRONROD, 5, 0) == nr_rule_get(NR_GAUSS_KRONROD, 5, 0));
}

#ifdef USE_MPFR
/* Exactness at 200 bits: sum w x^k against 2/(k+1) to 2^-185. */
static void check_rule_mpfr(NrKind kind, int n, int deg) {
    const NrRule* R = nr_rule_get(kind, n, 200);
    ASSERT(R != NULL && R->mx != NULL);
    mpfr_t s, t, e;
    mpfr_inits2(200, s, t, e, (mpfr_ptr)0);
    for (int k = 0; k <= deg; k++) {
        mpfr_set_zero(s, 1);
        for (int i = 0; i < R->m; i++) {
            mpfr_pow_ui(t, R->mx[i], (unsigned long)k, MPFR_RNDN);
            mpfr_mul(t, t, R->mw[i], MPFR_RNDN);
            mpfr_add(s, s, t, MPFR_RNDN);
        }
        if (k % 2) mpfr_set_zero(e, 1);
        else { mpfr_set_ui(e, 2, MPFR_RNDN); mpfr_div_ui(e, e, (unsigned long)(k + 1), MPFR_RNDN); }
        mpfr_sub(s, s, e, MPFR_RNDN);
        ASSERT_MSG(mpfr_zero_p(s) || mpfr_get_exp(s) < -185,
                   "kind %d n %d at 200 bits exact at degree %d", (int)kind, n, k);
    }
    mpfr_clears(s, t, e, (mpfr_ptr)0);
}

static void test_rule_exactness_mpfr(void) {
    check_rule_mpfr(NR_GAUSS_KRONROD, 5, 17);
    check_rule_mpfr(NR_GAUSS_KRONROD, 12, 37);
    check_rule_mpfr(NR_GAUSS_KRONROD, 25, 77);
    check_rule_mpfr(NR_LOBATTO_KRONROD, 5, 13);
    check_rule_mpfr(NR_LOBATTO_KRONROD, 12, 33);
    check_rule_mpfr(NR_CLENSHAW_CURTIS, 33, 33);
    check_rule_mpfr(NR_NEWTON_COTES, 7, 7);
}
#endif

/* ---------------------------------------------------------------------- *
 *  The methods at machine precision                                       *
 * ---------------------------------------------------------------------- */

static void test_rules_machine(void) {
    static const char* methods[] = {
        "\"GlobalAdaptive\"", "\"LocalAdaptive\"", "\"GaussKronrodRule\"",
        "\"LobattoKronrodRule\"", "\"ClenshawCurtisRule\"",
        "{\"GlobalAdaptive\", Method -> \"NewtonCotesRule\"}",
        "{\"LocalAdaptive\", Method -> \"ClenshawCurtisRule\"}",
        "{\"GaussKronrodRule\", \"Points\" -> 9}" };
    char buf[1024];
    for (size_t i = 0; i < sizeof methods / sizeof methods[0]; i++) {
        const char* m = methods[i];
        /* smooth */
        snprintf(buf, sizeof buf, "NIntegrate[1/(1 + x^2), {x, 0, 1}, Method -> %s]", m);
        ASSERT_REL(buf, "Pi/4", 1e-10);
        snprintf(buf, sizeof buf, "NIntegrate[Exp[-x^2], {x, 0, 3}, Method -> %s]", m);
        ASSERT_REL(buf, "Sqrt[Pi]/2 Erf[3]", 1e-10);
        /* reversed range */
        snprintf(buf, sizeof buf, "NIntegrate[Exp[x], {x, 1, 0}, Method -> %s]", m);
        ASSERT_REL(buf, "1 - E", 1e-10);
        /* endpoint singularities (the Automatic singularity handler) */
        snprintf(buf, sizeof buf, "NIntegrate[1/Sqrt[x], {x, 0, 1}, Method -> %s]", m);
        ASSERT_REL(buf, "2", 1e-9);
        snprintf(buf, sizeof buf, "NIntegrate[Log[x], {x, 0, 1}, Method -> %s]", m);
        ASSERT_REL(buf, "-1", 1e-9);
        /* moderately oscillatory */
        snprintf(buf, sizeof buf, "NIntegrate[Sin[5 x]/(1 + x), {x, 0, 10}, Method -> %s]", m);
        ASSERT_REL(buf, "0.17069605658744806480531512011761054730049892650001", 1e-9);
        /* infinite ranges, mapped onto [0, 1) */
        snprintf(buf, sizeof buf, "NIntegrate[Exp[-x^2], {x, 0, Infinity}, Method -> %s]", m);
        ASSERT_REL(buf, "Sqrt[Pi]/2", 1e-9);
        snprintf(buf, sizeof buf, "NIntegrate[1/(1 + x^2), {x, -Infinity, Infinity}, Method -> %s]", m);
        ASSERT_REL(buf, "Pi", 1e-9);
        snprintf(buf, sizeof buf, "NIntegrate[Exp[x], {x, -Infinity, 1}, Method -> %s]", m);
        ASSERT_REL(buf, "E", 1e-9);
        snprintf(buf, sizeof buf, "NIntegrate[Exp[-x], {x, Infinity, 2}, Method -> %s]", m);
        ASSERT_REL(buf, "-Exp[-2]", 1e-9);
        snprintf(buf, sizeof buf, "NIntegrate[Exp[x], {x, 1, -Infinity}, Method -> %s]", m);
        ASSERT_REL(buf, "-E", 1e-9);
        /* complex segment */
        snprintf(buf, sizeof buf, "NIntegrate[Exp[z], {z, 0, 1 + I}, Method -> %s]", m);
        ASSERT_REL(buf, "Exp[1 + I] - 1", 1e-10);
        /* split at an Exclusions point (at 0: a singular end away from 0
         * keeps only ~8 digits in double, the distance to it below an ulp of
         * the end being lost to every rule) */
        snprintf(buf, sizeof buf, "NIntegrate[Log[Abs[x]] + 1/Sqrt[Abs[x]], {x, -1, 2}, "
                 "Exclusions -> {0}, Method -> %s]", m);
        ASSERT_REL(buf, "2 Log[2] - 3 + 2 + 2 Sqrt[2]", 1e-9);
    }
    /* 80 oscillations: the 11- and 9-node rules within the default budget */
    ASSERT_REL("NIntegrate[Sin[50 x]/(1 + x), {x, 0, 10}, Method -> \"GlobalAdaptive\"]",
               "0.02159261027534640425117369675553095877939235592506242452", 1e-9);
    ASSERT_REL("NIntegrate[Sin[50 x]/(1 + x), {x, 0, 10}, Method -> \"LobattoKronrodRule\"]",
               "0.02159261027534640425117369675553095877939235592506242452", 1e-9);
    ASSERT_REL("NIntegrate[Sin[50 x]/(1 + x), {x, 0, 10}, Method -> {\"ClenshawCurtisRule\", "
               "\"Points\" -> 17}]", "0.02159261027534640425117369675553095877939235592506242452", 1e-9);
    /* the battery's x^-0.9 under GaussKronrodRule: 13 digits, not 8 */
    ASSERT_REL("NIntegrate[x^(-0.9), {x, 0, 1}, Method -> \"GaussKronrodRule\"]", "10", 1e-12);
    ASSERT_REL("NIntegrate[x^(-1/3) (1 - x)^(-2/3), {x, 0, 1}, Method -> \"GlobalAdaptive\"]",
               "Gamma[2/3] Gamma[1/3]", 1e-8);
    ASSERT_REL("NIntegrate[Log[Sin[x]], {x, 0, Pi/2}, Method -> \"LocalAdaptive\"]",
               "-Pi/2 Log[2]", 1e-9);
    assert_silent("NIntegrate[1/(1 + x^2), {x, 0, 1}, Method -> \"ClenshawCurtisRule\"]");
    assert_silent("NIntegrate[Log[x], {x, 0, 1}, Method -> \"LocalAdaptive\"]");
}

/* Polynomial exactness on one panel, and evaluation counts. */
static void test_exactness_and_counts(void) {
    /* MaxRecursion -> 0: one panel; the 2n+1-point Gauss-Kronrod rule is
     * exact to degree 3n+1 (its embedded rule is not, so the run warns that
     * it could not confirm the goal: Quiet) */
    ASSERT_REL("Quiet[NIntegrate[x^13 - 3 x^7 + 1, {x, -1, 2}, Method -> {\"GaussKronrodRule\", "
               "\"Points\" -> 4}, MaxRecursion -> 0]]", "Integrate[x^13 - 3 x^7 + 1, {x, -1, 2}]",
               1e-13);
    ASSERT_REL("Quiet[NIntegrate[x^17, {x, 0, 1}, Method -> {\"GaussKronrodRule\", \"Points\" -> 5}, "
               "MaxRecursion -> 0]]", "1/18", 1e-13);
    ASSERT_REL("Quiet[NIntegrate[x^12, {x, 0, 1}, Method -> {\"LobattoKronrodRule\", \"Points\" -> 5}, "
               "MaxRecursion -> 0]]", "1/13", 1e-13);
    ASSERT_REL("Quiet[NIntegrate[x^8, {x, 0, 1}, Method -> {\"ClenshawCurtisRule\", \"Points\" -> 9}, "
               "MaxRecursion -> 0]]", "1/9", 1e-13);
    /* the default "Points" -> 5: 11 Gauss-Kronrod samples, 9 Lobatto-Kronrod,
     * 5 Clenshaw-Curtis, on a polynomial the first panel settles.  Counted
     * against fewer points (Gauss-Kronrod 2: 5 samples, Lobatto-Kronrod 3:
     * 5, Clenshaw-Curtis 9: 9), which cancels the integrand probes
     * NIntegrate makes before integrating. */
    ASSERT_EQ_STR("ClearAll[nmCount, nmF]; nmCount = 0; nmF[x_?NumericQ] := (nmCount++; x^2);"
                  "NIntegrate[nmF[x], {x, 0, 1}, Method -> \"GaussKronrodRule\"]; c5 = nmCount;"
                  "nmCount = 0; NIntegrate[nmF[x], {x, 0, 1}, Method -> {\"GaussKronrodRule\", "
                  "\"Points\" -> 2}]; c5 - nmCount", "6");
    ASSERT_EQ_STR("nmCount = 0; NIntegrate[nmF[x], {x, 0, 1}, Method -> \"LobattoKronrodRule\"];"
                  "c5 = nmCount; nmCount = 0; NIntegrate[nmF[x], {x, 0, 1}, Method -> "
                  "{\"LobattoKronrodRule\", \"Points\" -> 3}]; c5 - nmCount", "4");
    ASSERT_EQ_STR("nmCount = 0; NIntegrate[nmF[x], {x, 0, 1}, Method -> {\"ClenshawCurtisRule\", "
                  "\"Points\" -> 9}]; c5 = nmCount; nmCount = 0; NIntegrate[nmF[x], {x, 0, 1}, "
                  "Method -> \"ClenshawCurtisRule\"]; c5 - nmCount", "4");
    /* MaxRecursion -> 0 on a rule too coarse: warned, not silent */
    ASSERT_EQ_STR("Quiet[Check[NIntegrate[Exp[10 x], {x, 0, 3}, Method -> {\"GaussKronrodRule\", "
                  "\"Points\" -> 1}, MaxRecursion -> 0], \"fired\", NIntegrate::accgl]]", "\"fired\"");
}

static void test_singularity_handlers(void) {
    static const char* h[] = { "Automatic", "\"IMT\"", "\"DoubleExponential\"", "\"SidiSin\"" };
    char buf[1024];
    for (size_t i = 0; i < sizeof h / sizeof h[0]; i++) {
        snprintf(buf, sizeof buf, "NIntegrate[1/Sqrt[x], {x, 0, 1}, Method -> {\"GlobalAdaptive\", "
                 "\"SingularityHandler\" -> %s}]", h[i]);
        ASSERT_REL(buf, "2", 1e-10);
        snprintf(buf, sizeof buf, "NIntegrate[Log[x]^2, {x, 0, 1}, Method -> {\"GlobalAdaptive\", "
                 "\"SingularityHandler\" -> %s}]", h[i]);
        ASSERT_REL(buf, "2", 1e-10);
        snprintf(buf, sizeof buf, "NIntegrate[1/Sqrt[1 - x], {x, 0, 1}, Method -> {\"LocalAdaptive\", "
                 "\"SingularityHandler\" -> %s}]", h[i]);
        ASSERT_REL(buf, "2", 1e-9);
        snprintf(buf, sizeof buf, "NIntegrate[x^(-0.9), {x, 0, 1}, Method -> {\"GlobalAdaptive\", "
                 "Method -> \"GaussKronrodRule\", \"SingularityHandler\" -> %s}]", h[i]);
        ASSERT_REL(buf, "10", 1e-10);
    }
    /* None: bisection alone settles 1/Sqrt[x] (the end panel's error halves
     * every two bisections) but not x^-0.9 (every ten) -- warned */
    ASSERT_REL("NIntegrate[1/Sqrt[x], {x, 0, 1}, Method -> {\"GlobalAdaptive\", "
               "\"SingularityHandler\" -> None}]", "2", 1e-7);
    ASSERT_EQ_STR("Quiet[Check[NIntegrate[x^(-0.9), {x, 0, 1}, Method -> {\"GlobalAdaptive\", "
                  "\"SingularityHandler\" -> None}], \"fired\", NIntegrate::accgl]]", "\"fired\"");
    ASSERT_REL("NIntegrate[Exp[x], {x, 0, 1}, Method -> {\"GlobalAdaptive\", "
               "\"SingularityHandler\" -> None}]", "E - 1", 1e-12);
    /* SingularityDepth -> Infinity never hands a panel over: the same warning */
    ASSERT_EQ_STR("Quiet[Check[NIntegrate[x^(-0.9), {x, 0, 1}, Method -> {\"GlobalAdaptive\", "
                  "\"SingularityDepth\" -> Infinity}], \"fired\", NIntegrate::accgl]]", "\"fired\"");
    ASSERT_REL("NIntegrate[1/Sqrt[x], {x, 0, 1}, Method -> {\"GlobalAdaptive\", "
               "\"SingularityDepth\" -> 1}]", "2", 1e-10);
    ASSERT_REL("NIntegrate[1/Sqrt[x], {x, 0, 1}, Method -> {\"LocalAdaptive\", "
               "\"SingularityDepth\" -> 8, \"Partitioning\" -> 3}]", "2", 1e-10);
    /* Partitioning */
    ASSERT_REL("NIntegrate[Exp[x], {x, 0, 1}, Method -> {\"GlobalAdaptive\", \"Partitioning\" -> 3}]",
               "E - 1", 1e-12);
    ASSERT_REL("NIntegrate[Sin[30 x]^2, {x, 0, 3}, Method -> {\"GlobalAdaptive\", \"Partitioning\" -> 5}]",
               "3/2 - Sin[180]/120", 1e-10);
    ASSERT_REL("NIntegrate[Sin[30 x]^2, {x, 0, 3}, Method -> {\"LocalAdaptive\", \"Partitioning\" -> 4}]",
               "3/2 - Sin[180]/120", 1e-10);
}

static void test_max_error_increases(void) {
    /* a generous MaxErrorIncreases changes nothing */
    ASSERT_REL("NIntegrate[1/Sqrt[x], {x, 0, 1}, Method -> {\"GlobalAdaptive\", "
               "\"MaxErrorIncreases\" -> 100}]", "2", 1e-10);
    assert_silent("NIntegrate[Exp[x], {x, 0, 1}, Method -> {\"GlobalAdaptive\", "
                  "\"MaxErrorIncreases\" -> 0}]");
    /* an integrand whose error estimate grows as the oscillation is resolved,
     * with no increase allowed: NIntegrate::eincr, and a number back */
    ASSERT_EQ_STR("Quiet[Check[NIntegrate[Sin[1/x], {x, 1/1000, 1}, Method -> {\"GlobalAdaptive\", "
                  "\"MaxErrorIncreases\" -> 0}], \"fired\", NIntegrate::eincr]]", "\"fired\"");
    ASSERT_EQ_STR("NumberQ[Quiet[NIntegrate[Sin[1/x], {x, 1/1000, 1}, Method -> {\"GlobalAdaptive\", "
                  "\"MaxErrorIncreases\" -> 0}]]]", "True");
    /* Infinity: no limit */
    ASSERT_REL("NIntegrate[Sin[1/x], {x, 1/1000, 1}, Method -> {\"GlobalAdaptive\", "
               "\"MaxErrorIncreases\" -> Infinity}]",
               "Sin[1] - Sin[1000]/1000 + CosIntegral[1000] - CosIntegral[1]", 1e-8);
}

static void test_suboption_messages(void) {
    /* unknown sub-option: optx, unevaluated */
    assert_msg_uneval("NIntegrate[Exp[x], {x, 0, 1}, Method -> {\"GlobalAdaptive\", "
                      "\"BogusSubOption\" -> 3}]", "optx");
    assert_msg_uneval("NIntegrate[Exp[x], {x, 0, 1}, Method -> {\"LocalAdaptive\", "
                      "\"MaxErrorIncreases\" -> 3}]", "optx");
    assert_msg_uneval("NIntegrate[Exp[x], {x, 0, 1}, Method -> {\"GaussKronrodRule\", "
                      "\"SingularityHandler\" -> \"IMT\"}]", "optx");
    assert_msg_uneval("NIntegrate[Exp[x], {x, 0, 1}, Method -> {\"ClenshawCurtisRule\", "
                      "\"Bogus\" -> 1}]", "optx");
    assert_msg_uneval("NIntegrate[Sin[x]/x, {x, 0, Infinity}, Method -> "
                      "{\"DoubleExponentialOscillatory\", \"Bogus\" -> 1}]", "optx");
    assert_msg_uneval("NIntegrate[Exp[x], {x, 0, 1}, Method -> {\"GlobalAdaptive\", "
                      "Method -> {\"GaussKronrodRule\", \"Bogus\" -> 1}}]", "optx");
    /* bad values: badopt, unevaluated */
    assert_msg_uneval("NIntegrate[Exp[x], {x, 0, 1}, Method -> {\"GaussKronrodRule\", "
                      "\"Points\" -> 0}]", "badopt");
    assert_msg_uneval("NIntegrate[Exp[x], {x, 0, 1}, Method -> {\"GaussKronrodRule\", "
                      "\"Points\" -> 51}]", "badopt");
    assert_msg_uneval("NIntegrate[Exp[x], {x, 0, 1}, Method -> {\"GaussKronrodRule\", "
                      "\"Points\" -> 2.5}]", "badopt");
    assert_msg_uneval("NIntegrate[Exp[x], {x, 0, 1}, Method -> {\"LobattoKronrodRule\", "
                      "\"Points\" -> 1}]", "badopt");
    assert_msg_uneval("NIntegrate[Exp[x], {x, 0, 1}, Method -> {\"ClenshawCurtisRule\", "
                      "\"Points\" -> 2}]", "badopt");
    assert_msg_uneval("NIntegrate[Exp[x], {x, 0, 1}, Method -> {\"GlobalAdaptive\", "
                      "\"SingularityHandler\" -> \"Bogus\"}]", "badopt");
    assert_msg_uneval("NIntegrate[Exp[x], {x, 0, 1}, Method -> {\"GlobalAdaptive\", "
                      "\"Partitioning\" -> 1}]", "badopt");
    assert_msg_uneval("NIntegrate[Exp[x], {x, 0, 1}, Method -> {\"GlobalAdaptive\", "
                      "\"MaxErrorIncreases\" -> -1}]", "badopt");
    assert_msg_uneval("NIntegrate[Exp[x], {x, 0, 1}, Method -> {\"GlobalAdaptive\", "
                      "\"SingularityDepth\" -> x}]", "badopt");
    /* a strategy's Method must be a panel rule */
    assert_msg_uneval("NIntegrate[Exp[x], {x, 0, 1}, Method -> {\"GlobalAdaptive\", "
                      "Method -> \"LevinRule\"}]", "method");
    /* accepted forms */
    ASSERT_REL("NIntegrate[Exp[x], {x, 0, 1}, Method -> {\"GaussKronrodRule\", "
               "\"Points\" -> Automatic, \"SymbolicProcessing\" -> 0}]", "E - 1", 1e-12);
    ASSERT_REL("pp = 7; NIntegrate[Exp[x], {x, 0, 1}, Method -> {\"GaussKronrodRule\", "
               "\"Points\" -> pp}]", "E - 1", 1e-12);
    ASSERT_REL("NIntegrate[Exp[x], {x, 0, 1}, Method -> {\"GlobalAdaptive\", "
               "Method -> {\"LobattoKronrodRule\", \"Points\" -> 7}, \"SingularityDepth\" -> 3, "
               "\"MaxErrorIncreases\" -> 10, \"Partitioning\" -> 2}]", "E - 1", 1e-12);
    ASSERT_REL("NIntegrate[Exp[x], {x, 0, 1}, Method -> {\"GlobalAdaptive\", Method -> Automatic}]",
               "E - 1", 1e-12);
    ASSERT_REL("NIntegrate[Exp[x], {x, 0, 1}, Method -> {\"LocalAdaptive\", "
               "Method -> {\"NewtonCotesRule\", \"Points\" -> 5}}]", "E - 1", 1e-11);
    /* the fixed rules keep their lenient sub-options */
    ASSERT_REL("NIntegrate[Exp[x], {x, 0, 1}, Method -> {\"NewtonCotesRule\", \"Points\" -> 99}]",
               "E - 1", 1e-8);
}

static void test_oscillatory_methods(void) {
    static const char* m[] = { "\"DoubleExponentialOscillatory\"", "\"ExtrapolatingOscillatory\"" };
    char buf[1024];
    for (int i = 0; i < 2; i++) {
        snprintf(buf, sizeof buf, "NIntegrate[Sin[x]/x, {x, 0, Infinity}, Method -> %s]", m[i]);
        ASSERT_REL(buf, "Pi/2", 1e-8);
        snprintf(buf, sizeof buf, "NIntegrate[Cos[x]/(1 + x^2), {x, 0, Infinity}, Method -> %s]", m[i]);
        ASSERT_REL(buf, "Pi/(2 E)", 1e-8);
        /* a phase offset (lower end 1) */
        snprintf(buf, sizeof buf, "NIntegrate[Sin[x]/x, {x, 1, Infinity}, Method -> %s]", m[i]);
        ASSERT_REL(buf, "Pi/2 - SinIntegral[1]", 1e-8);
        /* the left half line and the whole line */
        snprintf(buf, sizeof buf, "NIntegrate[Sin[x]/x, {x, -Infinity, -1}, Method -> %s]", m[i]);
        ASSERT_REL(buf, "Pi/2 - SinIntegral[1]", 1e-8);
        snprintf(buf, sizeof buf, "NIntegrate[Cos[2 x]/(1 + x^2), {x, -Infinity, Infinity}, Method -> %s]", m[i]);
        ASSERT_REL(buf, "Pi Exp[-2]", 1e-8);
        /* reversed orientation */
        snprintf(buf, sizeof buf, "NIntegrate[Sin[x]/x, {x, Infinity, 0}, Method -> %s]", m[i]);
        ASSERT_REL(buf, "-Pi/2", 1e-8);
        /* not oscillatory, or a finite range: the Automatic rules */
        snprintf(buf, sizeof buf, "NIntegrate[Exp[-x], {x, 0, Infinity}, Method -> %s]", m[i]);
        ASSERT_REL(buf, "1", 1e-10);
        snprintf(buf, sizeof buf, "NIntegrate[Sin[x], {x, 0, Pi}, Method -> %s]", m[i]);
        ASSERT_REL(buf, "2", 1e-10);
    }
    /* a negative frequency and a phase */
    ASSERT_REL("NIntegrate[Sin[-3 x + 1]/(1 + x^2), {x, 2, Infinity}, Method -> "
               "\"DoubleExponentialOscillatory\"]",
               "NIntegrate[Sin[-3 x + 1]/(1 + x^2), {x, 2, Infinity}, WorkingPrecision -> 30]", 1e-8);
    ASSERT_REL("NIntegrate[BesselJ[0, x], {x, 0, Infinity}, Method -> \"ExtrapolatingOscillatory\"]",
               "1", 1e-8);
}

/* ---------------------------------------------------------------------- *
 *  WorkingPrecision                                                       *
 * ---------------------------------------------------------------------- */

static void test_rules_wp(void) {
    ASSERT_WP("NIntegrate[Exp[x], {x, 0, 1}, Method -> \"GaussKronrodRule\", WorkingPrecision -> 30]",
              "E - 1", 28, 29);
    ASSERT_WP("NIntegrate[1/(1 + x^2), {x, 0, 1}, Method -> \"LobattoKronrodRule\", WorkingPrecision -> 30]",
              "Pi/4", 28, 29);
    ASSERT_WP("NIntegrate[Exp[-x^2], {x, 0, 3}, Method -> \"ClenshawCurtisRule\", WorkingPrecision -> 50]",
              "Sqrt[Pi]/2 Erf[3]", 45, 49);
    ASSERT_WP("NIntegrate[Sqrt[x], {x, 0, 1}, Method -> \"LocalAdaptive\", WorkingPrecision -> 30]",
              "2/3", 25, 29);
    ASSERT_WP("NIntegrate[Log[x], {x, 0, 1}, Method -> \"GlobalAdaptive\", WorkingPrecision -> 30]",
              "-1", 25, 29);
    ASSERT_WP("NIntegrate[1/Sqrt[x], {x, 0, 1}, Method -> {\"GlobalAdaptive\", "
              "\"SingularityHandler\" -> \"IMT\"}, WorkingPrecision -> 30]", "2", 25, 29);
    ASSERT_WP("NIntegrate[1/Sqrt[x (1 - x)], {x, 0, 1}, Method -> {\"GlobalAdaptive\", "
              "\"SingularityHandler\" -> \"SidiSin\"}, WorkingPrecision -> 30]", "Pi", 22, 29);
    ASSERT_WP("NIntegrate[Exp[-x^2], {x, 0, Infinity}, Method -> \"GlobalAdaptive\", WorkingPrecision -> 30]",
              "Sqrt[Pi]/2", 25, 29);
    ASSERT_WP("NIntegrate[Exp[-x^2], {x, -Infinity, Infinity}, Method -> \"LobattoKronrodRule\", "
              "WorkingPrecision -> 20]", "Sqrt[Pi]", 15, 19);
    ASSERT_WP("Quiet[NIntegrate[x^20, {x, 0, 2}, Method -> {\"GaussKronrodRule\", \"Points\" -> 7}, "
              "MaxRecursion -> 0, WorkingPrecision -> 40]]", "2^21/21", 38, 39);
    ASSERT_WP("NIntegrate[Exp[z], {z, 0, 1 + I}, Method -> \"ClenshawCurtisRule\", WorkingPrecision -> 30]",
              "Exp[1 + I] - 1", 28, 29);
    ASSERT_WP("NIntegrate[Cos[x]/(1 + x^2), {x, 0, Infinity}, Method -> \"DoubleExponentialOscillatory\", "
              "WorkingPrecision -> 30]", "Pi/(2 E)", 16, 15);
    ASSERT_WP("NIntegrate[Sin[x]/x, {x, 0, Infinity}, Method -> \"ExtrapolatingOscillatory\", "
              "WorkingPrecision -> 30]", "Pi/2", 18, 15);
}

static void test_contours_wp(void) {
    static const int wps[3] = { 20, 30, 50 };
    char buf[1024];
    for (int i = 0; i < 3; i++) {
        int wp = wps[i];
        snprintf(buf, sizeof buf, "NIntegrate[z^2, {z, 0, I}, WorkingPrecision -> %d]", wp);
        ASSERT_WP(buf, "-I/3", wp - 3, wp - 1);
        snprintf(buf, sizeof buf, "NIntegrate[1/z, {z, 1, I, -1, -I, 1}, WorkingPrecision -> %d]", wp);
        ASSERT_WP(buf, "2 Pi I", wp - 3, wp - 1);
        snprintf(buf, sizeof buf, "NIntegrate[Exp[z], {z, 0, 1 + I}, WorkingPrecision -> %d]", wp);
        ASSERT_WP(buf, "Exp[1 + I] - 1", wp - 3, wp - 1);
        snprintf(buf, sizeof buf, "NIntegrate[1/(x + I), {x, -1, 1}, WorkingPrecision -> %d]", wp);
        ASSERT_WP(buf, "-I Pi/2", wp - 3, wp - 1);
        /* a real-and-complex contour around a pole */
        snprintf(buf, sizeof buf, "NIntegrate[1/(z^2 + 1), {z, -2, 2, 2 + 2 I, -2 + 2 I, -2}, "
                 "WorkingPrecision -> %d]", wp);
        ASSERT_WP(buf, "Pi", wp - 3, wp - 1);
        /* nodes that are exact irrationals: taken at the working precision */
        snprintf(buf, sizeof buf, "NIntegrate[1/z, {z, 1, Exp[2 Pi I/3], Exp[4 Pi I/3], 1}, "
                 "WorkingPrecision -> %d]", wp);
        ASSERT_WP(buf, "2 Pi I", wp - 3, wp - 1);
        /* rays */
        snprintf(buf, sizeof buf, "NIntegrate[Exp[I z], {z, 0, I Infinity}, WorkingPrecision -> %d]", wp);
        ASSERT_WP(buf, "I", wp - 3, wp - 1);
        snprintf(buf, sizeof buf, "NIntegrate[Exp[-z^2], {z, 0, Exp[I Pi/6] Infinity}, "
                 "WorkingPrecision -> %d]", wp);
        ASSERT_WP(buf, "Sqrt[Pi]/2", wp - 3, wp - 1);
        /* principal values */
        snprintf(buf, sizeof buf, "NIntegrate[1/x, {x, -1, 0, 2}, Method -> \"PrincipalValue\", "
                 "WorkingPrecision -> %d]", wp);
        ASSERT_WP(buf, "Log[2]", wp - 3, wp - 1);
        snprintf(buf, sizeof buf, "NIntegrate[Cos[x]/x, {x, -1, 0, 2}, Method -> \"PrincipalValue\", "
                 "WorkingPrecision -> %d]", wp);
        ASSERT_WP(buf, "CosIntegral[2] - CosIntegral[1]", wp - 3, wp - 1);
        snprintf(buf, sizeof buf, "NIntegrate[Exp[x]/x, {x, -1, 0, 1}, Method -> \"PrincipalValue\", "
                 "WorkingPrecision -> %d]", wp);
        ASSERT_WP(buf, "ExpIntegralEi[1] - ExpIntegralEi[-1]", wp - 3, wp - 1);
        snprintf(buf, sizeof buf, "NIntegrate[1/(x^2 - 1), {x, 0, 1, 2}, Method -> \"PrincipalValue\", "
                 "WorkingPrecision -> %d]", wp);
        ASSERT_WP(buf, "-Log[3]/2", wp - 3, wp - 1);
        /* an exact pole that is not a dyadic number */
        snprintf(buf, sizeof buf, "NIntegrate[1/(x - 1/3), {x, 0, 1/3, 1}, Method -> \"PrincipalValue\", "
                 "WorkingPrecision -> %d]", wp);
        ASSERT_WP(buf, "Log[2]", wp - 3, wp - 1);
        snprintf(buf, sizeof buf, "NIntegrate[1/(x (x - 1)), {x, -1, 0, 1, 3}, Method -> \"PrincipalValue\", "
                 "WorkingPrecision -> %d]", wp);
        ASSERT_WP(buf, "-Log[3]", wp - 3, wp - 1);
        /* reversed range, and poles given as Exclusions */
        snprintf(buf, sizeof buf, "NIntegrate[1/x, {x, 2, 0, -1}, Method -> \"PrincipalValue\", "
                 "WorkingPrecision -> %d]", wp);
        ASSERT_WP(buf, "-Log[2]", wp - 3, wp - 1);
        snprintf(buf, sizeof buf, "NIntegrate[1/(x - 1/3), {x, 0, 1}, Method -> \"PrincipalValue\", "
                 "Exclusions -> {1/3}, WorkingPrecision -> %d]", wp);
        ASSERT_WP(buf, "Log[2]", wp - 3, wp - 1);
    }
    /* a gamma-function line integral */
    ASSERT_WP("NIntegrate[Gamma[z], {z, 1/2 - I, 1/2 + I}, WorkingPrecision -> 30]",
              "1.862850940412088743776814494511709949149880709726461487 I", 27, 29);
    /* the machine principal value: unchanged, and silent when it converges */
    ASSERT_REL("NIntegrate[1/x, {x, 2, 0, -1}, Method -> \"PrincipalValue\"]", "-Log[2]", 1e-9);
    assert_silent("NIntegrate[1/(x - 1/3), {x, 0, 1/3, 1}, Method -> \"PrincipalValue\"]");
}

static void test_memory_loop(void) {
    /* repeated runs of every new path (the rule cache is built once) */
    for (int i = 0; i < 3; i++) {
        ASSERT_REL("NIntegrate[1/Sqrt[x], {x, 0, 1}, Method -> {\"GlobalAdaptive\", "
                   "\"SingularityHandler\" -> \"SidiSin\"}]", "2", 1e-9);
        ASSERT_REL("NIntegrate[1/z, {z, 1, I, -1, -I, 1}, WorkingPrecision -> 20]", "2 Pi I", 1e-17);
        ASSERT_REL("NIntegrate[1/(x - 1/3), {x, 0, 1/3, 1}, Method -> \"PrincipalValue\", "
                   "WorkingPrecision -> 20]", "Log[2]", 1e-17);
    }
}

int main(void) {
    symtab_init();
    core_init();

    TEST(test_gk_tables_vs_reference);
    TEST(test_rule_structure_and_exactness);
#ifdef USE_MPFR
    TEST(test_rule_exactness_mpfr);
#endif
    TEST(test_rules_machine);
    TEST(test_exactness_and_counts);
    TEST(test_singularity_handlers);
    TEST(test_max_error_increases);
    TEST(test_suboption_messages);
    TEST(test_oscillatory_methods);
    TEST(test_rules_wp);
    TEST(test_contours_wp);
    TEST(test_memory_loop);

    printf("All NIntegrate method tests passed.\n");
    return 0;
}
