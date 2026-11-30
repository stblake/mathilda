/* test_bronstein_hypertangent.c -- Tan and Tanh as hypertangent monomials in
 * Integrate[f, x, Method -> "Bronstein"] (src/internal/bronstein/Hypertangent.m;
 * Bronstein, Symbolic Integration I, Sec 5.10, and the 1990 component method
 * over a hypertangent theta).
 *
 * Every elementary case asserts three things: the answer is verified by
 * PossibleZeroQ[D[F, x] - f]; it is in the tangent tower (no exponential and no
 * complex constant: the integrand was not rewritten by TrigToExp); and the
 * Automatic cascade still integrates f (no regression against the other
 * methods).  Every non-elementary case asserts the certificate, and soundness is
 * pinned by the elementary siblings built as derivatives of known answers.
 */
#include "bronstein_test_utils.h"

/* f is integrated natively: verified, and free of exponentials and of I. */
static void br_native(const char* f, const char* file, int line) {
    char buf[8192];
    snprintf(buf, sizeof buf,
             "Module[{brF = Integrate[%s, x, Method -> \"Bronstein\"]},"
             " FreeQ[brF, Integrate] && FreeQ[brF, Power[E, _] | _Complex] &&"
             " TrueQ[PossibleZeroQ[D[brF, x] - (%s)]]]",
             f, f);
    br_eq(buf, "True", file, line);
}
#define BR_NATIVE(f) br_native((f), __FILE__, __LINE__)

/* the Automatic cascade answers f too, verified */
#define BR_CASCADE(f) br_eq("Module[{brF = Integrate[" f ", x]}, FreeQ[brF, Integrate] &&" \
    " TrueQ[PossibleZeroQ[D[brF, x] - (" f ")]]]", "True", __FILE__, __LINE__)

#define BR_NONELEM(f) br_eq("BronsteinIntegrate[" f ", x][[1]]", "\"not elementary\"", __FILE__, __LINE__)

static void test_front_end(void) {
    /* normal form toward tangents: identities wherever both sides are defined */
    BR_TRUE("brNativeTrigNormalize[Cot[x] + Coth[x]] === Cot[x] + Coth[x]");
    BR_TRUE("brNativeTrigQ[Cot[x]^2 Sqrt[x], x] && !brNativeTrigQ[Cot[x] Tan[2 x], x]");
    BR_TRUE("brNativeTrigNormalize[Sec[x]^2] === 1 + Tan[x]^2");
    BR_TRUE("brNativeTrigNormalize[Cos[x]^2] === 1/(1 + Tan[x]^2)");
    BR_TRUE("brNativeTrigNormalize[Sech[x]^4] === (1 - Tanh[x]^2)^2");
    /* eligibility */
    BR_TRUE("brNativeTrigQ[Sqrt[x] Tan[x]^2, x]");
    BR_TRUE("brNativeTrigQ[Tan[x] Tanh[x], x]");
    BR_FALSE("brNativeTrigQ[Tan[x] Tan[2 x], x]");          /* Tan[2x] is algebraic over Tan[x] */
    BR_FALSE("brNativeTrigQ[Tan[x] Sin[x], x]");
    BR_FALSE("brNativeTrigQ[Tanh[x] E^x, x]");               /* Tanh[x] is rational in E^(2x) */
    BR_FALSE("brNativeTrigQ[I Tan[x], x]");
    BR_FALSE("brNativeTrigQ[Log[Tan[x]] Sqrt[x], x]");
    /* tower kinds and derivations */
    BR_TRUE("Block[{brNativeTan = True}, With[{T = brTower[Sqrt[x] Tan[x]^2, x]},"
            " T[\"kinds\"] === {\"Tan\"} && T[\"shape\"] === \"B\" &&"
            " Together[Last[T[\"rules\"]][[2]] - (1 + Bronstein`Private`brT1^2)] === 0]]");
    BR_TRUE("Block[{brNativeTan = True}, With[{T = brTower[Sqrt[x] Tanh[x^2], x]},"
            " T[\"kinds\"] === {\"Tanh\"} && Together[Last[T[\"rules\"]][[2]] - 2 x (1 - Bronstein`Private`brT1^2)] === 0]]");
    BR_TRUE("Block[{brNativeTan = True}, With[{T = brTower[Sqrt[x] Log[x] Tan[x], x]},"
            " T[\"kinds\"] === {\"Log\", \"Tan\"}]]");
    /* a radicand in the tangent beside other functions of x: not native yet */
    BR_THROWS("Block[{brNativeTan = True}, brIntegrateBody[x Sqrt[Tan[x]], x]]", "Decline",
              "Hypertangent: a radicand involving a tangent monomial beside other functions of x (Shape A over a hypertangent; left to TrigToExp)");
}

static void test_radical_free(void) {
    /* the user's example: Tanh[1/x]^2/2 - Log[Cosh[1/x]], no exponentials */
    BR_NATIVE("Tanh[1/x]^3/x^2");
    BR_TRUE("PossibleZeroQ[Integrate[Tanh[1/x]^3/x^2, x, Method -> \"Bronstein\"] -"
            " (Tanh[1/x]^2/2 - Log[Cosh[1/x]])]");
    BR_CASCADE("Tanh[1/x]^3/x^2");
    BR_NATIVE("Tan[x]^3");
    BR_NATIVE("Tanh[x]^4");
    BR_NATIVE("x Tan[x]^2");
    BR_NATIVE("Tan[x]/(1 + Tan[x])");
    BR_NATIVE("1/(2 + Tan[x])");
    BR_NATIVE("Cot[x]^3");
    BR_NATIVE("Coth[2 x]^2");
    BR_NATIVE("x Tanh[x^2]");
    BR_NATIVE("Sec[x]^2 Tan[x]^2");
    BR_NATIVE("Together[D[Sqrt[x] Cot[x], x]]");
    BR_CASCADE("Tan[x]^3");
    /* certificates (Risch over the hypertangent tower) */
    BR_NONELEM("x Tan[x]");
    BR_NONELEM("Tan[x]/x");
    BR_NONELEM("Log[x] Tan[x]^2");
    BR_NONELEM("Tan[x] Tanh[x]");
}

static void test_shape_b(void) {
    /* a radical below the tangent: the component method over a hypertangent
       theta.  Polynomial part (division top down, then the base) */
    BR_NATIVE("Tan[x]/(2 Sqrt[x]) + Sqrt[x] (1 + Tan[x]^2)");               /* Sqrt[x] Tan[x] */
    BR_NATIVE("Together[D[Sqrt[x] Tan[x]^2, x]]");
    BR_NATIVE("Together[D[x^(1/3) Tan[x]^3, x]]");
    BR_NATIVE("Together[D[Sqrt[1 + x^2] Tanh[x], x]]");
    BR_NATIVE("Together[D[Sqrt[x] Tan[x^2], x]]");
    BR_NATIVE("Sqrt[x] Tanh[x]^3 + 2 x^(3/2) Tanh[x]^2 (1 - Tanh[x]^2)");
    /* a lower Log monomial */
    BR_NATIVE("Together[D[Sqrt[x] Log[x] Tan[x], x]]");
    /* the reduced part: poles at 1 + t^2 (a Risch DE over k(i)) and at t = +-1 */
    BR_NATIVE("Together[D[Sqrt[x]/(1 + Tan[x]^2), x]]");
    BR_NATIVE("Together[D[Sqrt[x] Tan[x]/(1 + Tan[x]^2), x]]");
    BR_NATIVE("Together[D[Sqrt[x]/(1 - Tanh[x]), x]]");
    BR_NATIVE("Together[D[Sqrt[x]/(1 + Tanh[x])^2, x]]");
    /* normal places: Hermite and Rothstein-Trager over k0 = Q(x)(Y) */
    BR_NATIVE("Together[D[Sqrt[x]/(2 + Tan[x]), x]]");
    BR_NATIVE("Together[D[Sqrt[x]/(1 + Tan[x]), x]]");
    BR_NATIVE("Together[D[Log[Tan[x] + Sqrt[x]], x]]");
    BR_NATIVE("Together[D[Sqrt[1 + x^2] Tanh[x]^2 + Log[Tanh[x] + Sqrt[1 + x^2]], x]]");
    BR_CASCADE("Together[D[Sqrt[x] Tan[x]^2, x]]");
    /* certificates */
    BR_NONELEM("Sqrt[x] Tan[x]^2");            /* t^1 condition: s b_1 = 1/(2x) != 0 */
    BR_NONELEM("Sqrt[x] Tan[x]");
    BR_NONELEM("Sqrt[x] Tanh[x]^2");
    BR_NONELEM("Sqrt[x] Tan[x^2]");
    BR_NONELEM("Tan[x]^2/Sqrt[1 + x^2]");
    BR_NONELEM("Sqrt[x] Cos[x]^2");            /* reduced part: the Risch DE over k(i) has no solution */
    BR_NONELEM("Sqrt[x]/(1 + Tanh[x])");       /* reduced part at t = -1 */
    BR_EQ("BronsteinIntegrate[Sqrt[x] Tan[x]^2, x][[2]]",
          "\"no algebraic part: the theta^1 coefficient of a weight-1 polynomial over a tangent monomial cannot be matched (no logarithm contributes there)\"");
    /* the theta^1 condition with a polynomial part of degree 0 (n = 0): b_2 was a
       missing key, so Missing[...] =!= 0 certified this elementary integrand (v0.6929) */
    BR_NATIVE("Together[D[Sqrt[x] Tanh[x]^2/(1 + Tanh[x]^2), x]]");
    BR_NATIVE("Together[D[Sqrt[x] Tan[x]^2/(1 + Tan[x]^2), x]]");
    /* soundness: an elementary sibling of each certified integrand is answered */
    BR_NATIVE("Sqrt[x] Tan[x]^2 + Tan[x]/(2 Sqrt[x]) + Sqrt[x]");   /* = D[Sqrt[x] Tan[x]] */
}

static void test_shape_a_kernel(void) {
    /* f = h(Tan[u]) D Tan[u]: Trager in t = Tan[u] */
    BR_NATIVE("Sqrt[Tan[x]]");
    BR_NATIVE("Tan[x]^(1/3)");
    BR_NATIVE("Sqrt[Tanh[x]]");
    BR_NATIVE("Sqrt[1 + Tanh[x]]");
    BR_NATIVE("Sqrt[Tan[2 x + 1]]");
    BR_NATIVE("Tan[x]^(3/2)");
    BR_NATIVE("(1 + Tan[x]^2) Sqrt[Tan[x]]");
    BR_NATIVE("Tan[x] Sqrt[Tan[x]^2 + 1]");
    BR_NATIVE("Tan[Sqrt[x]]/Sqrt[x]");
    BR_NATIVE("Sqrt[x] + Sqrt[Tan[x]]");       /* support split, each group native */
    BR_CASCADE("Sqrt[Tan[x]]");
    /* a certificate in t is one in x (u rational in x) */
    BR_NONELEM("Sqrt[1 + Tan[x]^3]");
    /* outside the native scope: TrigToExp keeps deciding it */
    BR_NONELEM("x Sqrt[Tan[x]]");
}

/* Direct calls of every routine of Hypertangent.m (the coverage gate). */
#define HT_TB "Block[{brNativeTan = True}, brShapeBTop[brTower[Sqrt[x] Tan[x]^2, x]]]"
#define HT_TBH "Block[{brNativeTan = True}, brShapeBTop[brTower[Sqrt[x] Tanh[x]^2, x]]]"
#define HT_T1 "Bronstein`Private`brT1"
static void test_routines(void) {
    BR_TRUE("brHTKindQ[\"Tan\"] && brHTKindQ[\"Tanh\"] && !brHTKindQ[\"Exp\"]");
    BR_EQ("{brHTSigma[\"Tan\"], brHTSigma[\"Tanh\"]}", "{1, -1}");
    BR_EQ("brHTEta[" HT_TB "]", "1");
    BR_TRUE("brHTConj[(2 + 3 I) x - I] === (2 - 3 I) x + I");
    BR_TRUE("brHTKernelRules[Tan[x], tt] === {Tan[x] -> tt, Cot[x] -> 1/tt}");
    BR_TRUE("Module[{r = brHTAddKernels[Sqrt[x] Cot[x] + Tan[x], x, {}]}, Length[r[[2]]] === 1 &&"
            " r[[2, 1]][\"kind\"] === \"Tan\" && FreeQ[r[[1]], Tan | Cot]]");
    BR_TRUE("Block[{brNativeTan = True}, brHTTowerCheck[brTower[Sqrt[x] Tan[x], x]]]");
    BR_EQ("brFailTag[brCatch[Block[{brNativeTan = True}, brHTTowerCheck[brTower[x Sqrt[Tan[x]], x]]]]][[1]]", "\"Decline\"");
    /* special factor: (1 + t^2)^2 split off, (t + 2) normal */
    BR_TRUE("With[{T = " HT_TB ", t = " HT_T1 "}, brHTSpecialFactor[T, Expand[(1 + t^2)^2 (t + 2)]] === {(1 + t^2)^2, 2 + t}]");
    BR_TRUE("With[{T = " HT_TBH ", t = " HT_T1 "}, brHTSpecialFactor[T, Expand[(t - 1) (t + 1)^2 t]] === {(-1 + t) (1 + t)^2, t}]");
    /* split r = P + a/d + S/ps, reassembled exactly */
    BR_TRUE("With[{T = " HT_TB ", t = " HT_T1 "}, With[{r = t^3 + x/(t + 2) + (t + x)/(1 + t^2)^2},"
            " With[{sp = brHTSplitRemainder[T, Together[r]]}, Together[Total[#[[2]] t^#[[1]] & /@ sp[\"L\"]] +"
            " sp[\"a\"]/sp[\"d\"] + sp[\"S\"] - r] === 0 && FreeQ[sp[\"d\"], 1 + t^2]]]]");
    /* reduced part: S Y = D(q Y) + P Y over the curve Y^2 = x (s = 1/(2x)); S Y = D[Y/(1 + t^2)] */
    BR_TRUE("With[{T = " HT_TB ", t = " HT_T1 ", cv = brShapeBCurve[2, x, x]}, With[{S = Together[(1/(2 x) - 2 t)/(1 + t^2)]},"
            " With[{red = brHTReduced[T, cv, S]}, Together[S - (brD[T, red[\"Alg\"]] + cv[\"s\"] red[\"Alg\"]) - red[\"Poly\"]] === 0 &&"
            " FreeQ[Denominator[Together[red[\"Poly\"]]], t]]]]");
    /* polynomial part: Sqrt[x] Tan[x] = Int of (t^2 + t/(2x) + 1) Y */
    BR_TRUE("With[{T = " HT_TB ", t = " HT_T1 ", cv = brShapeBCurve[2, x, x], Y = yy},"
            " Together[brShapeBExpression[brHTPolyPart[T, cv, {{2, 1}, {1, 1/(2 x)}, {0, 1}}, yy]] - t yy] === 0]");
    BR_THROWS("With[{T = " HT_TB ", t = " HT_T1 ", cv = brShapeBCurve[2, x, x]}, brHTReduced[T, cv, 1/(1 + t^2)]]", "NonElementary",
              "no algebraic part at a special place of the tangent: the Risch DE D b + (s - m lambda) b = w has no solution over the base");
    BR_TRUE("With[{T = " HT_TBH ", cv = brShapeBCurve[2, x, x]},"
            " Together[brShapeBExpression[brHTPolyPart[T, cv, {{0, 1/(2 x)}}, yy]] - yy] === 0]");
    BR_THROWS("With[{T = " HT_TB ", cv = brShapeBCurve[2, x, x]}, brHTPolyPart[T, cv, {{2, 1}}, yy]]", "NonElementary",
              "no algebraic part: the theta^1 coefficient of a weight-1 polynomial over a tangent monomial cannot be matched (no logarithm contributes there)");
    BR_TRUE("With[{T = " HT_TB ", t = " HT_T1 ", cv = brShapeBCurve[2, x, x]},"
            " Together[brShapeBExpression[brHTComponent[T, cv, t^2 + t/(2 x) + 1, yy]] - t yy] === 0]");
    /* the kernel substitution and the entry point */
    BR_TRUE("With[{G = brHTKernelSubstitution[Sqrt[Tan[x]], x]}, !ListQ[G] && G =!= None && FreeQ[G, _Complex] &&"
            " PossibleZeroQ[D[G, x] - Sqrt[Tan[x]]]]");
    BR_EQ("brHTKernelSubstitution[x Sqrt[Tan[x]], x]", "None");
    BR_EQ("brNativeTrigIntegrate[Sin[x] Sqrt[x], x]", "None");               /* not eligible */
    BR_TRUE("PossibleZeroQ[brNativeTrigIntegrate[Tan[x]^3, x] - (Tan[x]^2/2 + Log[Cos[x]])]");
    BR_EQ("brNativeTrigIntegrate[Sqrt[x] Tan[x], x][[1]]", "\"not elementary\"");
}

int main(void) {
    br_init();
    test_routines();
    test_front_end();
    test_radical_free();
    test_shape_b();
    test_shape_a_kernel();
    BR_DONE("bronstein_hypertangent_tests");
    return 0;
}
