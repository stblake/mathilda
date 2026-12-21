/* Tests for HypergeometricPFQ (src/hypergeopfq.c) and its Hypergeometric0F1/
 * 1F1/2F1 convenience heads, plus the z-derivative rule in deriv.c. */
#include "test_utils.h"
#include "core.h"
#include "flint_num_bridge.h"
#include <stdio.h>
#include <stdlib.h>

/* ---- structural rules ------------------------------------------------ */

static void test_origin(void) {
    /* pFq[a, b, 0] == 1 */
    assert_eval_eq("HypergeometricPFQ[{a1,a2,a3},{b1,b2,b3},0]", "1", 0);
    assert_eval_eq("HypergeometricPFQ[{},{},0]", "1", 0);
}

static void test_exact_stays_symbolic(void) {
    /* All-exact, non-reducible, non-terminating: stays unevaluated. */
    assert_eval_eq("HypergeometricPFQ[{1,1},{3,3,3},2]",
                   "HypergeometricPFQ[{1, 1}, {3, 3, 3}, 2]", 0);
}

static void test_cancellation(void) {
    assert_eval_eq("HypergeometricPFQ[{a,b,c},{a,d,e},z]",
                   "HypergeometricPFQ[{b, c}, {d, e}, z]", 0);
    /* A non-positive integer common element must NOT cancel -- it makes the
     * series terminate to a polynomial instead. */
    assert_eval_eq("HypergeometricPFQ[{-2,a,b,c},{-2,d,e},z]",
        "1 + (a b c z)/(d e) + (a (1 + a) b (1 + b) c (1 + c) z^2)/(2 d (1 + d) e (1 + e))",
        0);
}

static void test_termination(void) {
    /* Upper non-positive integer -> finite polynomial (symbolic z). */
    assert_eval_eq("HypergeometricPFQ[{-3,a},{b,c},x]",
        "1 - (3 a x)/(b c) + (3 a (1 + a) x^2)/(b (1 + b) c (1 + c)) - "
        "(a (1 + a) (2 + a) x^3)/(b (1 + b) (2 + b) c (1 + c) (2 + c))", 0);
    /* Degree-0 termination. */
    assert_eval_eq("HypergeometricPFQ[{0},{b},x]", "1", 0);
}

static void test_threading(void) {
    assert_eval_eq("HypergeometricPFQ[{1,2,3,4},{5,6,7},{0.1,0.3,0.5}]",
                   "{1.01164, 1.03627, 1.06296}", 0);
}

/* ---- symbolic reductions to elementary functions -------------------- */

static void test_reductions(void) {
    assert_eval_eq("HypergeometricPFQ[{},{},z]", "E^z", 0);            /* 0F0 */
    assert_eval_eq("HypergeometricPFQ[{a},{},z]", "(1 - z)^(-a)", 0);  /* 1F0 */
    assert_eval_eq("HypergeometricPFQ[{1},{},z]", "1/(1 - z)", 0);     /* geometric */
    assert_eval_eq("HypergeometricPFQ[{1,1},{2},z]", "-Log[1 - z]/z", 0); /* 2F1 */
    assert_eval_eq("HypergeometricPFQ[{},{1/2},z]", "Cosh[2 Sqrt[z]]", 0); /* 0F1 */
    assert_eval_eq("HypergeometricPFQ[{},{3/2},z]",
                   "Sinh[2 Sqrt[z]]/(2 Sqrt[z])", 0);                 /* 0F1 */
    /* 2F1 central-binomial / arcsin family (drives Sum[.../Binomial[2k,k]]). */
    assert_eval_eq("HypergeometricPFQ[{1,1},{1/2},z]",
                   "1/(1 - z) + (Sqrt[z] ArcSin[Sqrt[z]])/(1 - z)^(3/2)", 0);
    assert_eval_eq("HypergeometricPFQ[{1,1},{3/2},z]",
                   "ArcSin[Sqrt[z]]/(Sqrt[1 - z] Sqrt[z])", 0);
    assert_eval_eq("HypergeometricPFQ[{2,1},{3/2},z]",
                   "1/(2 (1 - z)) + ArcSin[Sqrt[z]]/(2 (1 - z)^(3/2) Sqrt[z])", 0);
    /* Very-well-poised Ramanujan 4F3 (central-binomial-cubed 1/Pi class). */
    assert_eval_eq("HypergeometricPFQ[{1/2,1/2,1/2,5/4},{1/4,1,1},-1]", "2/Pi", 0);
    /* A nearby but non-matching 4F3 must NOT reduce. */
    assert_eval_eq("HypergeometricPFQ[{1/2,1/2,1/2,7/4},{3/4,1,1},-1]",
                   "HypergeometricPFQ[{1/2, 1/2, 1/2, 7/4}, {3/4, 1, 1}, -1]", 0);
}

/* ---- named closed forms: error function, incomplete gamma, inverse trig,
 * Gauss. Each identity is checked to 30 digits against the direct series
 * (MPFR parameters keep the exact-parameter rewrite from firing, so the
 * reference side really is the series). ------------------------------- */

static void check30(const char* closed, const char* series) {
    char buf[2048];
    snprintf(buf, sizeof buf, "Abs[N[(%s) - (%s), 40]] < 10^-30 Max[1, Abs[N[%s, 40]]]",
             closed, series, closed);
    assert_eval_eq(buf, "True", 0);
}

static void test_named_closed_forms(void) {
    assert_eval_eq("HypergeometricPFQ[{1/2},{3/2},-z]", "(Sqrt[Pi] Erf[Sqrt[z]])/(2 Sqrt[z])", 0);
    assert_eval_eq("HypergeometricPFQ[{1/2},{3/2},z]", "(Sqrt[Pi] Erfi[Sqrt[z]])/(2 Sqrt[z])", 0);
    assert_eval_eq("HypergeometricPFQ[{-1/2},{1/2},z]", "E^z - Sqrt[Pi] Sqrt[z] Erfi[Sqrt[z]]", 0);
    assert_eval_eq("HypergeometricPFQ[{1},{3/2},-z]",
                   "(Sqrt[Pi] Erfi[Sqrt[z]])/(2 E^z Sqrt[z])", 0);
    assert_eval_eq("HypergeometricPFQ[{2},{3},z]", "(2 (E^z - (-1 + E^z)/z))/z", 0);
    /* a neither half-integer nor a positive integer: declined (the incomplete
     * gamma form has no numerics on its cut, the series does) */
    assert_eval_eq("HypergeometricPFQ[{1/3},{4/3},z]", "HypergeometricPFQ[{1/3}, {4/3}, z]", 0);
    assert_eval_eq("HypergeometricPFQ[{1},{4/3},z]", "HypergeometricPFQ[{1}, {4/3}, z]", 0);
    assert_eval_eq("HypergeometricPFQ[{1/2,1},{3/2},z]", "ArcTanh[Sqrt[z]]/Sqrt[z]", 0);
    assert_eval_eq("HypergeometricPFQ[{1/2,1},{3/2},-z]", "ArcTan[Sqrt[z]]/Sqrt[z]", 0);
    assert_eval_eq("HypergeometricPFQ[{1/2,1/2},{3/2},z]", "ArcSin[Sqrt[z]]/Sqrt[z]", 0);
    assert_eval_eq("HypergeometricPFQ[{1/2,1/2},{3/2},-z]", "ArcSinh[Sqrt[z]]/Sqrt[z]", 0);
    /* symbolic Gauss parameters stay, as in the reference system */
    /* Gauss's theorem: the analytic value (the series converges for Re(c-a-b) > 0) */
    assert_eval_eq("HypergeometricPFQ[{a,b},{c},1]", "(Gamma[c] Gamma[-a - b + c])/(Gamma[-a + c] Gamma[-b + c])", 0);
    assert_eval_eq("HypergeometricPFQ[{1/3,1/2},{2},1]", "(2 Gamma[7/6])/(Sqrt[Pi] Gamma[5/3])", 0);

    const char* pts[] = { "7/3", "-7/3", "3/10", "-3/10", "2/5 + 3/4 I" };
    for (size_t k = 0; k < sizeof pts / sizeof pts[0]; k++) {
        char c[512], s[512];
        const char* z = pts[k];
        const char* fam[][2] = {
            { "HypergeometricPFQ[{1/2},{3/2},%s]",   "HypergeometricPFQ[{N[1/2,50]},{N[3/2,50]},N[%s,50]]" },
            { "HypergeometricPFQ[{-1/2},{1/2},%s]",  "HypergeometricPFQ[{N[-1/2,50]},{N[1/2,50]},N[%s,50]]" },
            { "HypergeometricPFQ[{-5/2},{-3/2},%s]", "HypergeometricPFQ[{N[-5/2,50]},{N[-3/2,50]},N[%s,50]]" },
            { "HypergeometricPFQ[{5/2},{7/2},%s]",   "HypergeometricPFQ[{N[5/2,50]},{N[7/2,50]},N[%s,50]]" },
            { "HypergeometricPFQ[{3},{4},%s]",       "HypergeometricPFQ[{N[3,50]},{N[4,50]},N[%s,50]]" },
            { "HypergeometricPFQ[{1},{3/2},%s]",     "HypergeometricPFQ[{N[1,50]},{N[3/2,50]},N[%s,50]]" },
            { "HypergeometricPFQ[{1},{7/2},%s]",     "HypergeometricPFQ[{N[1,50]},{N[7/2,50]},N[%s,50]]" },
            { "HypergeometricPFQ[{1},{4},%s]",       "HypergeometricPFQ[{N[1,50]},{N[4,50]},N[%s,50]]" },
        };
        for (size_t f = 0; f < sizeof fam / sizeof fam[0]; f++) {
            snprintf(c, sizeof c, fam[f][0], z);
            snprintf(s, sizeof s, fam[f][1], z);
            check30(c, s);
        }
        /* the 2F1 forms inside the unit disc (the series' own domain) */
        if (k >= 2) {
            snprintf(c, sizeof c, "HypergeometricPFQ[{1/2,1},{3/2},%s]", z);
            snprintf(s, sizeof s, "HypergeometricPFQ[{N[1/2,50],N[1,50]},{N[3/2,50]},N[%s,50]]", z);
            check30(c, s);
            snprintf(c, sizeof c, "HypergeometricPFQ[{1/2,1/2},{3/2},%s]", z);
            snprintf(s, sizeof s, "HypergeometricPFQ[{N[1/2,50],N[1/2,50]},{N[3/2,50]},N[%s,50]]", z);
            check30(c, s);
        }
    }
    /* Gauss at z = 1, against reference-system values (35 digits) */
    check30("HypergeometricPFQ[{1/3,1/2},{2},1]", "1.1595952669639283657699920515700208819`40");
    check30("HypergeometricPFQ[{1/4,2/3},{3/2},1]", "1.3241485971871386627937369335599509558`40");
    check30("HypergeometricPFQ[{-1/2},{1/2},7/3]", "-2.9326738896023747980081444006243659817`40");
}

/* 2F1 at arbitrary precision outside the unit disc (off the cut). */
static void test_2f1_mpfr_continuation(void) {
    /* 0.76419793513910566523|6578... (40 digits): 20 shown digits round up */
    assert_eval_startswith("N[HypergeometricPFQ[{2/3,11/12},{5/3},-1],20]", "0.76419793513910566524");
    assert_eval_startswith("N[HypergeometricPFQ[{2/3,11/12},{5/3},-2],20]", "0.64424468650536985019");
}

/* ---- convenience heads ---------------------------------------------- */

static void test_convenience_heads(void) {
    /* 0F1[b,z] == pFq[{},{b},z];  with b==1/2 reduces to Cosh. */
    assert_eval_eq("Hypergeometric0F1[1/2, z]", "Cosh[2 Sqrt[z]]", 0);
    /* 1F1[a,b,z] == pFq[{a},{b},z]; 1F1[1,2,z] == (E^z - 1)/z form via series,
     * but here just confirm it routes to pFq and stays symbolic for symbolic z. */
    assert_eval_eq("Hypergeometric1F1[a, b, 0]", "1", 0);
    /* 2F1[1,1,2,z] == -Log[1-z]/z. */
    assert_eval_eq("Hypergeometric2F1[1, 1, 2, z]", "-Log[1 - z]/z", 0);
}

/* ---- numeric: machine, complex, MPFR -------------------------------- */

static void test_numeric_machine(void) {
    assert_eval_eq("HypergeometricPFQ[{1,1},{3,3,3},2.]", "1.07893", 0);
    /* 0F0 numeric agrees with Exp. */
    assert_eval_eq("HypergeometricPFQ[{},{},2.]", "7.38906", 0);
}

static void test_numeric_complex(void) {
    assert_eval_startswith("HypergeometricPFQ[{I,I,I},{2,2,2},-1.0 I]", "0.870032");
}

static void test_numeric_mpfr(void) {
    /* 50-digit value from the Wolfram reference. */
    assert_eval_startswith("N[HypergeometricPFQ[{1,1,1},{3/2,3/2,3/2},10],50]",
                           "530.191888273625904388559616854440877927");
    /* 35-digit request: prefix must match. */
    assert_eval_startswith("N[HypergeometricPFQ[{1,1},{3,3,3},2],35]",
                           "1.0789");
    /* A deep cancellation (~ |z|/ln 2 = 41200 bits) is still summed by arb:
     * 2x/Sqrt[Pi] 2F2(1/2, 1/2; 3/2, 3/2; -x^2) = Int_0^x Erf[t]/t dt
     * ~ Log[x] + Log[2] + EulerGamma/2, which gives 0.032049 at x = 169. */
    assert_eval_startswith("N[HypergeometricPFQ[{1/2,1/2},{3/2,3/2},-13^4],30]",
                           "0.03204918398070204");
    /* Past the arb ladder's last rung (estimated loss 120500 bits > 65536)
     * the series declines at once instead of climbing every rung first
     * (16 s before; PossibleZeroQ paid it on every sample). */
    assert_eval_eq("Head[N[HypergeometricPFQ[{1/2,1/2},{3/2,3/2},-17^4],30]]",
                   "HypergeometricPFQ", 0);
    assert_eval_eq("First[Timing[N[HypergeometricPFQ[{1/2,1/2},{3/2,3/2},-17^4],30]]] < 2",
                   "True", 0);
}

static void test_convergence_gate(void) {
    /* p == q+1 with |z| >= 1 : continued analytically to the whole plane
     * (test_pfq_continuation_*); 3F2(1, 2, 3; 4, 5; z) = 72 (Li2(z) + ...)/z^3
     * is a number on the cut, the limit from below, as for 2F1; on the cut
     * z > 1 2F1 is the limit from below (-1705.757331635544 - 356.7499860560238 I). */
    assert_eval_eq("NumericQ[HypergeometricPFQ[{1,2,3},{4,5},2.]] && "
                   "Im[HypergeometricPFQ[{1,2,3},{4,5},2.]] < 0", "True", 0);
    assert_eval_startswith("HypergeometricPFQ[{10,10},{50},2.]", "-1705.76 - 356.75");
    /* p == q+1 with |z| < 1 : converges. */
    assert_eval_startswith("HypergeometricPFQ[{1,2},{3},0.5]", "1.54518");
}

/* ---- p+1Fp analytic continuation (p >= 2) ---------------------------- */

/* `value` (evaluated to 30 digits on its own) agrees with `ref` to 28 digits:
 * the two sides are numericalized separately, so no difference of equal
 * numbers is chased for precision. */
static void close30(const char* ref, const char* value) {
    char buf[2048];
    snprintf(buf, sizeof buf, "Abs[N[%s, 30] - N[%s, 40]] < 10^-28 Max[1, Abs[N[%s, 40]]]",
             value, ref, ref);
    assert_eval_eq(buf, "True", 0);
}

/* Off the unit disc, near and on |z| = 1, and on the cut (from below): the
 * Li_n family (n+1)F_n(1, .., 1; 2, .., 2; z) = Li_n(z)/z, whose parameters all
 * coincide (the log case of the 1/z connection formula, and the ODE region),
 * against the independent arb polylogarithm at 30 digits. */
static void test_pfq_continuation_polylog(void) {
    static const char* pts[] = { "2", "37/10", "-1", "-5/2", "6/5 + 7 I/10", "Exp[2 I]",
                                 "99 I/100", "13/10 - I/10", "21/20", "10", "-11/10",
                                 "1/2 + 9 I/10", "1 + 10^-8", "1000", "-10^6" };
    char cl[256], se[256];
    for (size_t i = 0; i < sizeof pts / sizeof pts[0]; i++) {
        snprintf(cl, sizeof cl, "PolyLog[2, %s]/(%s)", pts[i], pts[i]);
        snprintf(se, sizeof se, "HypergeometricPFQ[{1, 1, 1}, {2, 2}, %s]", pts[i]);
        close30(cl, se);
        snprintf(cl, sizeof cl, "PolyLog[5, %s]/(%s)", pts[i], pts[i]);
        snprintf(se, sizeof se, "HypergeometricPFQ[{1, 1, 1, 1, 1, 1}, {2, 2, 2, 2, 2}, %s]", pts[i]);
        if (i != 13) close30(cl, se);          /* PolyLog[5, 1000] has no N here */
    }
    /* machine precision: the same helper behind scalar, buffer and Compile */
    assert_eval_startswith("HypergeometricPFQ[{1., 1., 1.}, {2., 2.}, 2.]", "1.2337 - 1.08879*I");
    assert_eval_eq("HypergeometricPFQ[{1., 1., 1.}, {2., 2.}, -1.]", "0.822467", 0);
    assert_eval_eq("HypergeometricPFQ[{1., 1., 1.}, {2., 2.}, -2.]", "0.718373", 0);
    assert_eval_eq("Abs[HypergeometricPFQ[{1., 1., 1., 1.}, {2., 2., 2.}, 10.] - "
                   "N[PolyLog[3, 10]/10]] < 10^-14", "True", 0);
}

/* The cut: a real z > 1 is the limit from below, the side 2F1 takes. */
static void test_pfq_continuation_branch(void) {
    assert_eval_eq("Abs[HypergeometricPFQ[{1/3, 3/4, 2/5}, {7/4, 9/5}, 2.] - "
                   "HypergeometricPFQ[{1/3, 3/4, 2/5}, {7/4, 9/5}, 2. - 10.^-12 I]] < 10^-10",
                   "True", 0);
    assert_eval_eq("Im[HypergeometricPFQ[{1/3, 3/4, 2/5}, {7/4, 9/5}, 2. + 10.^-12 I]] > 0 && "
                   "Im[HypergeometricPFQ[{1/3, 3/4, 2/5}, {7/4, 9/5}, 2.]] < 0", "True", 0);
    /* On the cut at 30 digits, against the Euler integral split at t = 1/z,
     * whose 2F1(z t) for t > 1/z is 2F1's own from-below value. */
    assert_eval_eq(
        "Module[{z = 37/10, v, w}, v = N[HypergeometricPFQ[{1/3, 3/4, 2/5}, {7/4, 9/5}, z], 30];"
        " w = Gamma[9/5]/(Gamma[2/5] Gamma[7/5]) NIntegrate[t^(-3/5) (1 - t)^(2/5) *"
        "   Hypergeometric2F1[1/3, 3/4, 7/4, z t], {t, 0, 1/z, 1}, WorkingPrecision -> 40,"
        "   PrecisionGoal -> 25];"
        " Abs[v - w] < 10^-22 Abs[w]]", "True", 0);
}

/* Non-integer parameter differences, real and complex parameters, against
 * the Euler integral 3F2 = G(b2)/(G(a3) G(b2-a3)) Int t^(a3-1) (1-t)^(b2-a3-1)
 * 2F1(a1, a2; b1; z t) dt at WorkingPrecision 40 (off the cut, so the
 * integrand is smooth on (0, 1)). */
static void test_pfq_continuation_euler(void) {
    static const char* cases[][3] = {
        { "{1/3, 3/4, 2/5}", "{7/4, 9/5}", "-5/2" },
        { "{1/3, 3/4, 2/5}", "{7/4, 9/5}", "6/5 + 7 I/10" },
        { "{1/3, 3/4, 2/5}", "{7/4, 9/5}", "Exp[2 I]" },
        { "{1/2 + I/3, 1/4, 2/3}", "{3/2, 2 + I/5}", "-1" },
        { "{1/2 + I/3, 1/4, 2/3}", "{3/2, 2 + I/5}", "13/10 - I/10" },
    };
    char buf[1024];
    for (size_t i = 0; i < sizeof cases / sizeof cases[0]; i++) {
        snprintf(buf, sizeof buf,
                 "Module[{a = %s, b = %s, z = %s, v, w},"
                 " v = N[HypergeometricPFQ[a, b, z], 30];"
                 " w = Gamma[b[[2]]]/(Gamma[a[[3]]] Gamma[b[[2]] - a[[3]]]) *"
                 "   NIntegrate[t^(a[[3]] - 1) (1 - t)^(b[[2]] - a[[3]] - 1) *"
                 "     Hypergeometric2F1[a[[1]], a[[2]], b[[1]], z t], {t, 0, 1/2, 1},"
                 "     WorkingPrecision -> 40, PrecisionGoal -> 25];"
                 " Abs[v - w] < 10^-22 Abs[w]]",
                 cases[i][0], cases[i][1], cases[i][2]);
        assert_eval_eq(buf, "True", 0);
    }
}

/* The kernel itself, below the exact rewrites (which cancel the equal
 * parameters first): 3F2(a, b, d; c, d; z) = 2F1(a, b; c; z) for every d,
 * in each of the three regions and on the cut. */
static void test_pfq_continuation_2f1_reduction(void) {
    static const char* zs[] = { "2", "-3", "6/5 + I/2", "9/10 + 3 I/10", "21/20", "-1", "1/2" };
    static const char* ds[] = { "1", "2/7" };
    char buf[512];
    for (size_t k = 0; k < 2; k++)
        for (size_t i = 0; i < sizeof zs / sizeof zs[0]; i++) {
            snprintf(buf, sizeof buf, "{{1/3, 3/4, %s}, {5/4, %s}, N[%s, 30]}", ds[k], ds[k], zs[i]);
            Expr* in = evaluate(parse_expression(buf));
            Expr* const* L = in->data.function.args;
            Expr* v = flint_num_pfq_continued((const Expr* const*)L[0]->data.function.args, 3,
                                              (const Expr* const*)L[1]->data.function.args, L[2]);
            ASSERT(v != NULL);
            char* vs = expr_to_string_fullform(v);
            snprintf(buf, sizeof buf,
                     "Abs[(%s) - N[Hypergeometric2F1[1/3, 3/4, 5/4, %s], 40]] < "
                     "10^-28 Abs[N[Hypergeometric2F1[1/3, 3/4, 5/4, %s], 40]]", vs, zs[i], zs[i]);
            assert_eval_eq(buf, "True", 0);
            free(vs);
            expr_free(v);
            expr_free(in);
        }
}

/* z = 1: the series with its Hurwitz-zeta tail when Re(sum b - sum a) > 0
 * (Dixon's theorem, real and complex parameters; zeta(3)); a divergent one
 * is the signed Infinity for real parameters, ComplexInfinity otherwise. */
static void test_pfq_continuation_unit(void) {
    const char* dixon =
        "Gamma[1 + a/2] Gamma[1 + a - b] Gamma[1 + a - c] Gamma[1 + a/2 - b - c]/"
        "(Gamma[1 + a] Gamma[1 + a/2 - b] Gamma[1 + a/2 - c] Gamma[1 + a - b - c])";
    char cl[512];
    snprintf(cl, sizeof cl, "(%s) /. {a -> 3/10, b -> 1/5, c -> 1/10}", dixon);
    close30(cl, "HypergeometricPFQ[{3/10, 1/5, 1/10}, {11/10, 6/5}, 1`40]");
    snprintf(cl, sizeof cl, "(%s) /. {a -> 3/10 + I/7, b -> 1/5, c -> 1/10}", dixon);
    close30(cl, "HypergeometricPFQ[{3/10 + I/7, 1/5, 1/10}, {11/10 + I/7, 6/5 + I/7}, 1`40]");
    close30("Zeta[3]", "HypergeometricPFQ[{1, 1, 1, 1}, {2, 2, 2}, 1`40]");
    assert_eval_eq("HypergeometricPFQ[{1., 1., 1.}, {2., 2.}, 1.]", "1.64493", 0);
    assert_eval_eq("HypergeometricPFQ[{1., 1.2, 1.3}, {2., 1.4}, 1.]", "Infinity", 0);
    assert_eval_eq("HypergeometricPFQ[{1. + I, 1.2, 1.3}, {2., 1.4}, 1.]", "ComplexInfinity", 0);
}

/* z = 1 where the p+1Fp series diverges (Re s <= 0, s = sum b - sum a): the
 * same answer for exact and inexact z and parameters, every p. Real terms
 * (each non-real parameter beside its conjugate) run to sign(K) Infinity, K =
 * prod Gamma(b)/prod Gamma(a); otherwise ComplexInfinity; Re s = 0 with s != 0
 * is a bounded oscillation (n^(-1 - i Im s) terms), Indeterminate. No message
 * (2F1(1/2, 1; 1/2; 1) used to cancel to (1 - z)^-1 and emit Power::infy). */
static void test_unit_point_divergence(void) {
    const char* ci[] = {
        "Hypergeometric2F1[1/2 + I, 1, 1/2, 1.]", "Hypergeometric2F1[1/2 + I, 1, 1/2, 1]",
        "Hypergeometric2F1[1/2 + I, 1, 1/2, 1.`30]", "Hypergeometric2F1[0.5 + I, 1., 0.5, 1.]",
        "Hypergeometric2F1[1/2 + I, 1/2, 1 + I, 1.]",         /* s = 0, complex terms */
        "HypergeometricPFQ[{1/2 + I, 2, 1}, {1, 1}, 1]" };
    for (size_t i = 0; i < sizeof ci / sizeof *ci; i++) {
        char buf[256];
        snprintf(buf, sizeof buf, "Check[%s, msg]", ci[i]);
        assert_eval_eq(buf, "ComplexInfinity", 0);
    }
    assert_eval_eq("Check[Hypergeometric2F1[1/2, 1, 1/2, 1], msg]", "Infinity", 0);
    assert_eval_eq("Hypergeometric2F1[3/2, 1, 1/2, 1.]", "Infinity", 0);
    assert_eval_eq("Hypergeometric2F1[1/2, 1/2, 1, 1.]", "Infinity", 0);           /* s = 0 */
    assert_eval_eq("Hypergeometric2F1[1 + I, 1 - I, 1/2, 1.]", "Infinity", 0);     /* conjugates */
    assert_eval_eq("Hypergeometric2F1[1/2 + I, 1/2 - I, 1, 1]", "Infinity", 0);
    assert_eval_eq("Hypergeometric2F1[-1/2, 1, -19/14, 1.]", "-Infinity", 0);     /* K < 0 */
    assert_eval_eq("Hypergeometric2F1[1, 2, 3. + I, 1.]", "Indeterminate", 0);
    assert_eval_eq("Hypergeometric2F1[1/2 + I, 1/2, 1 + 2 I, 1]", "Indeterminate", 0);
    assert_eval_eq("HypergeometricPFQ[{1, 1, 1}, {2, 1 + I}, 1.]", "Indeterminate", 0);
    /* the convergent side is untouched */
    assert_eval_eq("Hypergeometric2F1[1, 1, 3, 1.]", "2.0", 0);
    close30("Gamma[2 + I]/(Gamma[3/2 + I] Gamma[3/2])",
            "Hypergeometric2F1[1/2 + I, 1/2, 2 + I, 1`40]");
    /* terminating: a polynomial at z = 1 */
    assert_eval_eq("Hypergeometric2F1[-2, 1, -5/2, 1]", "7/3", 0);   /* Chu-Vandermonde */
}

/* A lower parameter at a non-positive integer, exact or inexact, is a pole
 * (ComplexInfinity) unless an upper -m with m <= n terminates the series
 * first; for every pFq and the 0F1/1F1/2F1 heads, at every precision. */
static void test_inexact_lower_pole(void) {
    const char* ci[] = {
        "HypergeometricPFQ[{1, 2, 3}, {-1., 4}, 0.5]", "HypergeometricPFQ[{1, 2}, {-1., 4}, 0.5]",
        "HypergeometricPFQ[{-3., 2, 3}, {-2., 4}, 0.5]", "Hypergeometric1F1[1, -2.`30, 0.5]",
        "Hypergeometric0F1[-1.`20, 2]", "Hypergeometric2F1[1, 2, -1.`25, 0.5`25]",
        "Hypergeometric2F1[1, 2, -1., 0.5]", "Hypergeometric1F1[1, -2., 0.5]",
        "Hypergeometric0F1[-2., 0.5]", "HypergeometricPFQ[{1}, {-1.}, x]" };
    for (size_t i = 0; i < sizeof ci / sizeof *ci; i++)
        assert_eval_eq(ci[i], "ComplexInfinity", 0);
    assert_eval_eq("HypergeometricPFQ[{-1., 2, 3}, {-1., 4}, 0.5]", "1.75", 0);
    assert_eval_eq("HypergeometricPFQ[{-1, 2, 3}, {-2., 4}, 0.5]", "1.375", 0);
    assert_eval_eq("Hypergeometric2F1[-1., 2, -1., 0.5]", "2.0", 0);
    assert_eval_eq("Hypergeometric1F1[1, -2., 0.]", "1.0", 0);
    /* near a pole is not a pole */
    assert_eval_eq("Abs[Hypergeometric1F1[1, -2.0000001, 0.5]] > 10^5", "True", 0);
}

/* The surfaces agree bit for bit: scalar, packed List, NDArray, Compile[]. */
static void test_pfq_continuation_surfaces(void) {
    assert_eval_eq(
        "Module[{zs = {-3., -1., -0.9, 0.5, 1., 1.1, 2.5}, f, cf},"
        " f = HypergeometricPFQ[{0.5, 1/3, 1.25}, {1.5, 2.25}, #] &;"
        " cf = Compile[{{x, _Real}}, HypergeometricPFQ[{0.5, 1/3, 1.25}, {1.5, 2.25}, x]];"
        " Max[Abs[(f /@ zs) - f[zs]]] == 0 && Max[Abs[(f /@ zs) - Normal[f[NDArray[zs]]]]] == 0 &&"
        " Max[Abs[(f /@ zs) - (cf /@ zs)]] == 0]", "True", 0);
}

/* ---- derivative ----------------------------------------------------- */

static void test_derivative(void) {
    assert_eval_eq("D[HypergeometricPFQ[{a1,a2},{b1,b2,b3},x],x]",
        "(a1 a2 HypergeometricPFQ[{1 + a1, 1 + a2}, {1 + b1, 1 + b2, 1 + b3}, x])/(b1 b2 b3)",
        0);
    /* Constant w.r.t. the differentiation variable -> 0. */
    assert_eval_eq("D[HypergeometricPFQ[{a},{b},y],x]", "0", 0);
}

/* ---- issue #195: a numeric call is answered by the numeric evaluator --- */

/* v (an expression) agrees with ref (a 40-digit literal) to rel. tolerance tol,
 * and is a machine number when `machine`. */
static void check_close(const char* v, const char* ref, const char* tol, int machine) {
    char buf[2048];
    snprintf(buf, sizeof buf,
             "With[{x = %s, r = %s}, NumberQ[x] && %s Abs[x - r] <= %s Abs[r]]",
             v, ref, machine ? "MachineNumberQ[If[Head[x] === Complex, Re[x], x]] &&" : "", tol);
    assert_eval_eq(buf, "True", 0);
}

static void test_issue195_terminating(void) {
    /* The reported call: the degree-700 polynomial cancels ~840 bits, and its
     * explicit expansion summed in double returned 4.77997*^337 + 2.3056*^337 I. */
    const char* ref = "-2.943458489552841142216636311790611885318`40*^102 - "
                      "9.806863697050951532900437493134705772603`40*^101 I";
    check_close("Hypergeometric2F1[-700, 1.5, 2.5, 2.0 + I]", ref, "1*^-14", 1);
    check_close("Hypergeometric2F1[-700., 1.5, 2.5, 2.0 + I]", ref, "1*^-14", 1);
    check_close("HypergeometricPFQ[{-700, 1.5}, {2.5}, 2.0 + I]", ref, "1*^-14", 1);
    /* at 30 digits (was -1.58*10^318 + 1.99*10^318 I) and from exact input */
    check_close("Hypergeometric2F1[-700, 1.5`30, 2.5`30, 2.0`30 + I]", ref, "1*^-28", 0);
    check_close("N[Hypergeometric2F1[-700, 3/2, 5/2, 2 + I], 30]", ref, "1*^-28", 0);
    /* the exact call is the exact polynomial value (summed in GMP, not as an
     * expression tree: 1.5 s -> ms) */
    assert_eval_eq("Head[Hypergeometric2F1[-700, 3/2, 5/2, 2 + I]]", "Complex", 0);
    assert_eval_eq("First[AbsoluteTiming[N[Hypergeometric2F1[-993, 19/8, 79/8, 25/64 + 173/64 I], 30]]] < 1",
                   "True", 0);
    /* the same class for 1F1 and 3F2 (were 10^63 and 10^18 relative error) */
    check_close("Hypergeometric1F1[-330, 2.5, 36.625]",
                "-4497.795447551275188916057914289247758595`40", "1*^-14", 1);
    check_close("HypergeometricPFQ[{-255, -1.125, 2.125}, {3.625, 1.375}, 0.5078125]",
                "90.12998931058218052115851608759754717467`40", "1*^-14", 1);
}

static void test_mixed_precision(void) {
    /* Machine parameters beside a 23-digit z: a machine call (the minimum
     * precision governs) that no machine kernel sees -- the plain series was
     * summed in double and cut off at its term cap far from convergence
     * (2.3*10^19 for 9.1*10^26). */
    check_close("Hypergeometric2F1[4.625, 5.75, 6.5, 0.99999988079071044921875]",
                "9.143980522301932586169376`25*^26", "1*^-14", 1);
}

static void test_2f1_continuation_certified(void) {
    /* On the cut far from z = 2, and at large negative z, the ODE continuation
     * lost 7.5e-8 / 4e-9 relative: its value is now certified by a second,
     * independent path, else arb answers. */
    check_close("Hypergeometric2F1[-5.625, -4.75, 6.5, 4.890625]",
                "495.047242777495158769763536551760986`40 + "
                "0.000113576150062952748557807381025`40 I", "1*^-14", 1);
    check_close("Hypergeometric2F1[-4.5, -3.25, 6.75, -47.484375]",
                "-3651.27895026141958197077081257444296`40", "1*^-14", 1);
    check_close("Hypergeometric2F1[-3.75, -3.75, 4, 41.953125]",
                "67571.0911697874482475050427080050811`40 - "
                "1753.4440952857807831218779714983701`40 I", "1*^-14", 1);
    /* a lower pole: ComplexInfinity at once, not after a futile arb ladder */
    assert_eval_eq("Hypergeometric2F1[-2.375, -3.625, -5, -16.59375]", "ComplexInfinity", 0);
    assert_eval_eq("First[AbsoluteTiming[Hypergeometric2F1[-2.375, -3.625, -5, -16.59375]]] < 0.05",
                   "True", 0);
}

/* 1F1 at real 12 <= |x| < 60: a double-double node at the nearest integer and
 * one Taylor step of Kummer's equation (references: arb) */
static void test_1f1_taylor_nodes(void) {
    check_close("Hypergeometric1F1[0.6875, 1.5, 12.375]", "21091.08850261157195092325649585096797`40", "4*^-16", 1);
    check_close("Hypergeometric1F1[0.6875, 1.5, -18.625]", "0.1039089017592365461741566016443952444`40", "4*^-16", 1);
    check_close("Hypergeometric1F1[2.25, 3.5, 47.875]", "13955148987711907695.15550430630794672`40", "4*^-16", 1);
    check_close("Hypergeometric1F1[0.3125, 5.5, -33.25]", "0.527716521163294543145638837255963390`40", "4*^-16", 1);
    check_close("Hypergeometric1F1[4.5, 1.25, 13.75]", "732234325.258767834249582132609373612`40", "4*^-16", 1);
}

static void test_regularized(void) {
    /* entire in b: the limit at the poles of Gamma */
    assert_eval_eq("Hypergeometric0F1Regularized[-2, z]", "z^3 Hypergeometric0F1Regularized[4, z]", 0);
    assert_eval_eq("Hypergeometric1F1Regularized[a, b, 0]", "1/Gamma[b]", 0);
    assert_eval_eq("Hypergeometric1F1Regularized[2, -1, 3]", "54 E^3", 0);
    assert_eval_eq("Hypergeometric2F1Regularized[1, 1, 2, 1/2]", "2 Log[2]", 0);
    assert_eval_eq("HypergeometricPFQRegularized[{a}, {b, c}, z]",
                   "HypergeometricPFQRegularized[{a}, {b, c}, z]", 0);
    assert_eval_eq("Hypergeometric1F1Regularized[a, b, z]", "Hypergeometric1F1Regularized[a, b, z]", 0);
    check_close("Hypergeometric1F1Regularized[-3.375, 0, 18.984375]",
                "N[Hypergeometric1F1Regularized[-27/8, 0, 1215/64], 40]", "1*^-14", 1);
    check_close("Hypergeometric0F1Regularized[-3, 2.5]", "N[2.5`40^4 Hypergeometric0F1Regularized[5, 5/2], 40]",
                "1*^-14", 1);
    check_close("HypergeometricPFQRegularized[{0.5, 1.5}, {-1, 2.5}, 0.3]",
                "N[HypergeometricPFQRegularized[{1/2, 3/2}, {-1, 5/2}, 3/10], 40]", "1*^-14", 1);
    check_close("Hypergeometric2F1Regularized[0.3, 1.7, -1, 0.5]",
                "N[Hypergeometric2F1Regularized[3/10, 17/10, -1, 1/2], 40]", "1*^-14", 1);
    assert_eval_eq("Attributes[Hypergeometric1F1Regularized]",
                   "{Listable, NumericFunction, Protected}", 0);
    assert_eval_eq("Attributes[HypergeometricPFQRegularized]", "{NumericFunction, Protected}", 0);
}

/* scalar == List == packed == NDArray == Compile, bit for bit, including the
 * points the double kernels hand to the certified arb path */
static void test_surfaces_agree(void) {
    const char* heads[] = {
        "Hypergeometric2F1[-5.625, -4.75, 6.5, #] &", "Hypergeometric2F1[-700, 1.5, 2.5, #] &",
        "Hypergeometric1F1[-3.3, 2.2, #] &", "Hypergeometric1F1Regularized[-3.3, -2, #] &",
        "Hypergeometric0F1Regularized[-2, #] &", "Hypergeometric2F1Regularized[0.3, 1.7, -1, #] &",
        "HypergeometricU[1.3, 0.4, #] &", "HypergeometricPFQRegularized[{0.5, 1.5}, {-1, 2.5}, #] &",
        "Hypergeometric0F1[2.5, #] &", NULL };
    for (int i = 0; heads[i]; i++) {
        char buf[1024];
        snprintf(buf, sizeof buf,
            "With[{f = %s, zs = {0.3, -2.5, 0.97, 3.4, -47.484375, 0.5}}, "
            "With[{s = f /@ zs}, s === f[zs] && s === Normal[f[Developer`ToPackedArray[zs]]] && "
            "s === Normal[f[NDArray[zs]]] && s === (Compile[{{x, _Real}}, f[x]] /@ zs)]]", heads[i]);
        assert_eval_eq(buf, "True", 0);
    }
    assert_eval_eq("\"Compiled\" /. CompileDiagnostics[{{v, _Real, 1}}, HypergeometricPFQ[{1.5}, {2.5, 3.}, v]]",
                   "True", 0);
    assert_eval_eq("\"Compiled\" /. CompileDiagnostics[{{v, _Real, 1}}, HypergeometricPFQRegularized[{1.5}, {-2, 3.}, v]]",
                   "True", 0);
}

int main(void) {
    core_init();
    TEST(test_origin);
    TEST(test_exact_stays_symbolic);
    TEST(test_cancellation);
    TEST(test_termination);
    TEST(test_threading);
    TEST(test_reductions);
    TEST(test_named_closed_forms);
    TEST(test_2f1_mpfr_continuation);
    TEST(test_convenience_heads);
    TEST(test_numeric_machine);
    TEST(test_numeric_complex);
    TEST(test_numeric_mpfr);
    TEST(test_convergence_gate);
    TEST(test_pfq_continuation_polylog);
    TEST(test_pfq_continuation_branch);
    TEST(test_pfq_continuation_euler);
    TEST(test_pfq_continuation_2f1_reduction);
    TEST(test_pfq_continuation_unit);
    TEST(test_pfq_continuation_surfaces);
    TEST(test_unit_point_divergence);
    TEST(test_inexact_lower_pole);
    TEST(test_derivative);
    TEST(test_issue195_terminating);
    TEST(test_mixed_precision);
    TEST(test_2f1_continuation_certified);
    TEST(test_1f1_taylor_nodes);
    TEST(test_regularized);
    TEST(test_surfaces_agree);
    printf("All HypergeometricPFQ tests passed.\n");
    return 0;
}
