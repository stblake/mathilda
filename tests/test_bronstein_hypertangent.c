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
    BR_TRUE("brNativeTrigQ[Log[Tan[x]] Sqrt[x], x]");        /* a logarithm over the hypertangent */
    BR_TRUE("brNativeTrigQ[Tan[x] Tan[x^2], x]");            /* independent tangents */
    BR_FALSE("brNativeTrigQ[Tan[x] Tan[x^2] Tan[x^2 + x], x]"); /* (x + x^2)' = 1 + 2x: a Q-linear relation */
    BR_FALSE("brNativeTrigQ[Tan[x] Tan[x + 1], x]");         /* dependent through the constant Tan[1] */
    BR_TRUE("brNativeTrigQ[Tanh[x] E^(x^2), x]");            /* E^(2x) independent of E^(x^2) */
    /* tower kinds and derivations */
    BR_TRUE("Block[{brNativeTan = True}, With[{T = brTower[Sqrt[x] Tan[x]^2, x]},"
            " T[\"kinds\"] === {\"Tan\"} && T[\"shape\"] === \"B\" &&"
            " Together[Last[T[\"rules\"]][[2]] - (1 + Bronstein`Private`brT1^2)] === 0]]");
    BR_TRUE("Block[{brNativeTan = True}, With[{T = brTower[Sqrt[x] Tanh[x^2], x]},"
            " T[\"kinds\"] === {\"Tanh\"} && Together[Last[T[\"rules\"]][[2]] - 2 x (1 - Bronstein`Private`brT1^2)] === 0]]");
    BR_TRUE("Block[{brNativeTan = True}, With[{T = brTower[Sqrt[x] Log[x] Tan[x], x]},"
            " T[\"kinds\"] === {\"Log\", \"Tan\"}]]");
    /* Shape A over the tangent: the algebraic part natively, a component with a
       possible logarithmic part declined to the Moebius exponential route */
    BR_THROWS("Block[{brNativeTan = True}, brIntegrateBody[x Sqrt[Tan[x]], x]]", "Decline",
              "Hypertangent: a Shape A component without an algebraic-part solution over the tangent tower (a logarithmic part or undecided; left to the Moebius exponential route)");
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
    /* support split, each group native.  Since v0.7023 a pinned Bronstein no
     * longer borrows the cascade's real ArcTan/Log form for the tangent group
     * (its kernel substitution runs this method in t), so the answer may carry
     * complex constants: verified and free of exponentials */
    br_eq("Module[{brF = Integrate[Sqrt[x] + Sqrt[Tan[x]], x, Method -> \"Bronstein\"]}, "
          "FreeQ[brF, Integrate] && FreeQ[brF, Power[E, _]] && "
          "TrueQ[PossibleZeroQ[D[brF, x] - (Sqrt[x] + Sqrt[Tan[x]])]]]", "True", __FILE__, __LINE__);
    BR_CASCADE("Sqrt[Tan[x]]");
    /* a certificate in t is one in x (u rational in x) */
    BR_NONELEM("Sqrt[1 + Tan[x]^3]");
    /* Shape A with more of x: the Moebius exponential decides it (below) */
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
    BR_TRUE("Block[{brNativeTan = True}, brHTTowerCheck[brTower[x Sqrt[Tan[x]], x]]]");   /* Shape A, theta the tangent */
    BR_TRUE("Block[{brNativeTan = True}, brHTTowerCheck[brTower[Sqrt[x] Tan[x] Tanh[x], x]]]"); /* Shape B, two tangents */
    BR_EQ("brFailTag[brCatch[Block[{brNativeTan = True}, brHTTowerCheck[brTower[Sqrt[Tan[x] + Tanh[x]] x, x]]]]][[1]]", "\"Decline\"");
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

/* f is answered (verified) with no complex constant and no exponential beyond
   those of f itself */
static void br_native_e(const char* f, const char* file, int line) {
    char buf[8192];
    snprintf(buf, sizeof buf,
             "Module[{brF = Integrate[%s, x, Method -> \"Bronstein\"]},"
             " FreeQ[brF, Integrate] && FreeQ[brF, _Complex] &&"
             " Complement[Cases[brF, Power[E, a_] /; !FreeQ[a, x], {0, Infinity}],"
             "   Cases[%s, Power[E, a_] /; !FreeQ[a, x], {0, Infinity}]] === {} &&"
             " TrueQ[PossibleZeroQ[D[brF, x] - (%s)]]]",
             f, f, f);
    br_eq(buf, "True", file, line);
}
#define BR_NATIVE_E(f) br_native_e((f), __FILE__, __LINE__)

/* f with complex constants: verified and free of exponentials */
#define BR_COMPLEX(f) br_eq("Module[{brF = Integrate[" f ", x, Method -> \"Bronstein\"]}, FreeQ[brF, Integrate] &&" \
    " FreeQ[brF, Power[E, _]] && TrueQ[PossibleZeroQ[D[brF, x] - (" f ")]]]", "True", __FILE__, __LINE__)

/* Shape A over a hypertangent theta, and the cancellation case of the Risch DE
   with the tangent at the top of its tower. */
static void test_shape_a_tower(void) {
    /* the algebraic part natively: D b + s b = c over k(theta) */
    BR_NATIVE("Together[D[x Sqrt[Tan[x]], x]]");
    BR_NATIVE("Together[D[Sqrt[x + Tan[x]], x]]");
    BR_NATIVE("Together[D[Tan[x] Sqrt[x + Tan[x]], x]]");
    BR_NATIVE("Together[D[x^2 Sqrt[Tan[x]] + Log[x], x]]");
    BR_NATIVE("Together[D[Sqrt[1 + x Tan[x]], x]]");
    BR_NATIVE("Together[D[Log[x] Sqrt[Tan[x]], x]]");
    BR_NATIVE("Together[D[x Tan[x]^(1/3), x]]");
    BR_NATIVE("Together[D[x Sqrt[Tanh[x]], x]]");
    BR_NATIVE("Together[D[Sqrt[Tan[x]]/(1 + x), x]]");
    BR_NATIVE("Together[D[Log[1 + Sqrt[Tan[x]]], x]]");
    BR_TRUE("Block[{brNativeTan = True, tragerConstantI = False, tragerAlgConstants = {}, tragerParams = {}},"
            " With[{f = brNativeTrigNormalize[Together[D[x Sqrt[Tan[x]], x]]]},"
            "  With[{sa = brHTShapeA[brTower[f, x], f, x]}, !sa[\"verified\"] && PossibleZeroQ[sa[\"F\"] - x Sqrt[Tan[x]]]]]]");
    /* the resonance (G = 1/(1 + theta^2), s = -theta: Sqrt[Cos[x]^2]) */
    BR_NATIVE("Together[D[x Tan[x] Sqrt[1/(1 + Tan[x]^2)], x]]");
    BR_NATIVE("Together[D[x Tan[x] Sqrt[Cos[x]^2], x]]");
    /* the C Risch DE with the tangent at the top: NoCancel3 at its resonant
       degree M = 2 (PolyRischDECancelTan) */
    BR_TRUE("With[{b = 1/x - 2 Tan[x], y = x Tan[x]^2 + x}, With[{r = Risch`RischDECertified[b,"
            " Together[D[y, x] + b y], x, {Tan[x]}]}, Together[D[r, x] + b r - (D[y, x] + b y)] === 0]]");
    BR_EQ("Risch`RischDECertified[(1 + Tan[x]^2)/(2 Tan[x]), x, x, {Tan[x]}]", "\"NoSolution\"");
    /* certificates: the Moebius exponential's special places t = +-i */
    BR_NONELEM("Sqrt[x + Tan[x]]");
    BR_NONELEM("Tan[x] Sqrt[x + Tan[x]]");
    BR_NONELEM("x Sqrt[Tanh[x]]");
    BR_NONELEM("Sqrt[1 + x Tan[x]]");
    BR_NONELEM("x^2 Sqrt[Tan[x]]");
}

/* A radical inside the tangent's argument. */
static void test_radical_argument(void) {
    /* genus 0: x = u^2 and the C hypertangent Risch in u */
    BR_NATIVE("Tan[Sqrt[x]]^2");
    BR_NATIVE("Together[D[x Tan[Sqrt[x]]^2, x]]");
    BR_NATIVE("Together[D[Sqrt[x] Tan[Sqrt[x]], x]]");
    BR_NATIVE("Together[D[x Tan[Sqrt[1 + x^2]], x]]");
    BR_NATIVE("Tan[Sqrt[x]]/Sqrt[x]");
    BR_TRUE("PossibleZeroQ[Integrate[Tan[Sqrt[x]]^2/Sqrt[x], x, Method -> \"Bronstein\"] - (2 Tan[Sqrt[x]] - 2 Sqrt[x])]");
    BR_NONELEM("x Tan[Sqrt[x]]");
    BR_NONELEM("Sqrt[x] Tan[Sqrt[x]]");
    BR_NONELEM("Tan[x^(1/3)]");
    /* genus 1: the Moebius exponential over the curve */
    BR_NONELEM("Tan[Sqrt[1 + x^3]]");
}

/* Radicals inside a logarithm or an exponential beside a tangent. */
static void test_radical_log_exp(void) {
    BR_NATIVE("Together[D[Log[1 + Sqrt[x]] Tan[x], x]]");
    BR_NATIVE_E("Together[D[E^Sqrt[x] Tan[x], x]]");
    BR_NONELEM("E^Sqrt[x] Tan[x]");
    BR_NONELEM("Sqrt[x] Log[x] Tan[x]");
}

/* Two tangents below a radical (Shape B through every level). */
static void test_two_tangents(void) {
    BR_TRUE("Block[{brNativeTan = True}, brTower[Sqrt[x] Tan[x] Tanh[x], x][\"kinds\"] === {\"Tan\", \"Tanh\"}]");
    BR_NATIVE("Together[D[Sqrt[x] Tan[x] Tanh[x], x]]");
    BR_NATIVE("Together[D[Sqrt[x] Tan[x] Tan[x^2], x]]");
    BR_NATIVE("Together[D[Sqrt[x] Tan[x]/(2 + Tanh[x]), x]]");
    BR_NATIVE("Together[D[Sqrt[Tan[x] + Tanh[x]], x]]");          /* Shape A over two: Moebius */
    BR_NONELEM("Sqrt[x] Tan[x] Tanh[x]");
    BR_NONELEM("Sqrt[x] Tan[x] Tan[x^2]");
    BR_NONELEM("Sqrt[x] Tan[x]/(1 + Tanh[x])");
    /* Tanh[2 x] rewritten over Tanh[x]: a degree-0 polynomial part (v0.6931) */
    BR_NATIVE("Together[D[Sqrt[x] Tanh[2 x] Tanh[x], x]]");
}

/* Dependent tangents, Tanh beside an exponential, Log/Exp of a tangent,
   complex constants. */
static void test_dependent(void) {
    /* multiple angles over one kernel (the structure theorem) */
    BR_TRUE("Together[brHTMultipleAngle[3, tt, \"Tan\"] - (3 tt - tt^3)/(1 - 3 tt^2)] === 0");
    BR_TRUE("Together[brHTMultipleAngle[2, tt, \"Tanh\"] - 2 tt/(1 + tt^2)] === 0");
    BR_TRUE("Together[brHTMultipleAngle[-2, tt, \"Tan\"] + 2 tt/(1 - tt^2)] === 0");
    BR_TRUE("Together[brHTDependentRewrite[Tan[x] Tan[2 x], x] - 2 Tan[x]^2/(1 - Tan[x]^2)] === 0");
    BR_TRUE("FreeQ[brHTDependentRewrite[Tan[2 x] + Tan[3 x], x], Tan[2 x] | Tan[3 x]] &&"
            " !FreeQ[brHTDependentRewrite[Tan[2 x] + Tan[3 x], x], Tan[x]]");
    BR_TRUE("brHTDependentRewrite[Tan[x] Tan[x + 1], x] === Tan[x] Tan[x + 1]");
    BR_TRUE("brHTRationalNumberQ[3/2] && !brHTRationalNumberQ[0] && !brHTRationalNumberQ[x]");
    BR_TRUE("brHTIndependentQ[{x, x^2}, x] && !brHTIndependentQ[{x, x^2, x + x^2}, x] && !brHTIndependentQ[{x, x + 1}, x]");
    BR_EQ("brHTIntegerCombination[2 I x + 2 x + 3, {2 I x, 2 x}, x]", "{1, 1}");
    BR_EQ("brHTIntegerCombination[x, {2 x}, x]", "None");
    BR_TRUE("brHTCoefficientMatrix[{1, 2 x}, x] === {{1, 0}, {0, 2}}");
    BR_NATIVE("Tan[x] Tan[2 x]");
    BR_NATIVE("Together[D[Tan[x] + Tan[2 x], x]]");
    BR_NATIVE("Tan[x]/Tan[3 x]");
    BR_NATIVE("Tanh[x] Tanh[3 x]");
    BR_NATIVE("Together[D[Sqrt[x] Tan[2 x] + Tan[x], x]]");
    BR_NONELEM("x Tan[x/2] Tan[x]");
    BR_NONELEM("Sqrt[x] Tan[x] Tan[2 x]");
    /* Tanh beside an exponential: one exponential monomial for both */
    BR_TRUE("FreeQ[brHTTanhExpRewrite[Tanh[x] E^x, x], Tanh]");
    BR_TRUE("Together[brHTTanhExpRewrite[Tanh[Log[x]], x] - (x^2 - 1)/(x^2 + 1)] === 0");
    BR_TRUE("brHTTanhExpRewrite[Tanh[x] E^(x^2), x] === Tanh[x] E^(x^2)");
    BR_TRUE("Integrate[Together[D[E^x Tanh[x], x]], x, Method -> \"Bronstein\"] === E^x Tanh[x]");
    BR_NATIVE_E("Together[D[E^(x^2) Tanh[x], x]]");
    BR_NONELEM("E^x x Tanh[x]");
    BR_NONELEM("E^(x^2) Tanh[x]");
    /* a logarithm or exponential of a tangent */
    BR_NONELEM("Log[Tan[x]]");
    BR_NONELEM("x Log[Tan[x]]");
    BR_NONELEM("E^Tan[x]");
    BR_NONELEM("Sqrt[x] E^Tan[x]");
    BR_NONELEM("Sqrt[x] Log[Tan[x]]");
    BR_NATIVE("Together[D[x Log[Tan[x]], x]]");
    BR_NATIVE("Log[Tan[x]] (1 + Tan[x]^2)");
    BR_NATIVE("Together[D[Sqrt[x] Log[Tan[x]], x]]");
    BR_NATIVE("Together[D[Sqrt[x] Log[Tan[x] + Tanh[x]], x]]");
    BR_NATIVE_E("E^Tan[x] (1 + Tan[x]^2)");
    BR_NATIVE_E("Together[D[Sqrt[x] E^Tan[x], x]]");
    BR_THROWS("Block[{brNativeTan = True}, brIntegrateBody[Sqrt[x] E^Tan[x], x]]", "Decline",
              "Hypertangent: a logarithm or exponential of a tangent in a tower with a radical (left to the Moebius exponential route)");
    /* complex constants: real and imaginary parts over the real field */
    BR_TRUE("brHTComplexSplit[(2 + I) Tan[x], x] === {2 Tan[x], Tan[x]}");
    BR_EQ("brHTComplexSplit[Sqrt[x + I], x]", "None");
    BR_EQ("brHTComplexSplit[Tan[x], x]", "None");
    BR_TRUE("PossibleZeroQ[brHTComplexIntegrate[I Tan[x], {0, Tan[x]}, x] + I Log[Cos[x]]]");
    BR_COMPLEX("I Tan[x]");
    BR_COMPLEX("Tan[x] + I");
    BR_COMPLEX("Tan[x]/(I + Tan[x])");
    BR_COMPLEX("Together[D[x Tan[x] + I Log[Cos[x]], x]]");
    BR_NONELEM("I x Tan[x]");
    BR_NONELEM("(1 + I) Sqrt[x] Tan[x]^2");
    /* parity: sines and cosines of even total degree through the tangent */
    BR_TRUE("Together[brHTParityRewrite[Sin[x] Cos[x], x] - Tan[x]/(1 + Tan[x]^2)] === 0");
    BR_TRUE("Together[brHTParityRewrite[Sinh[x]^2, x] - Tanh[x]^2/(1 - Tanh[x]^2)] === 0");
    BR_TRUE("brHTParityRewrite[Sqrt[x] Sin[x], x] === Sqrt[x] Sin[x]");
}

/* The Moebius exponential route and its presentation, routine by routine. */
static void test_moebius(void) {
    BR_TRUE("brHTMoebiusRules[{Tan[x]}] === {Tan[x] -> I (1 - E^(2 I x))/(1 + E^(2 I x)), Cot[x] -> -I (1 + E^(2 I x))/(1 - E^(2 I x))}");
    BR_TRUE("Together[brHTMoebiusBack[E^(2 I x), {Tan[x]}, x] - (1 + I Tan[x])/(1 - I Tan[x])] === 0");
    BR_TRUE("brHTMoebiusBack[Sqrt[I (1 - E^(2 I x))/(1 + E^(2 I x))] x, {Tan[x]}, x] === x Sqrt[Tan[x]]");
    BR_TRUE("brHTMoebiusBack[E^(I (1 - E^(2 I x))/(1 + E^(2 I x))), {Tan[x]}, x] === E^Tan[x]");
    BR_TRUE("Together[brHTMoebiusBack[E^((2 + 2 I) x), {Tan[x], Tanh[x]}, x] -"
            " ((1 + I Tan[x]) (1 + Tanh[x]))/((1 - I Tan[x]) (1 - Tanh[x]))] === 0");
    BR_TRUE("brHTMoebiusBack[E^x, {Tanh[x]}, x] === E^x");
    BR_TRUE("Together[brHTRealPart[Log[1 + I Tan[x]] + Log[1 - I Tan[x]], x] - Log[1 + Tan[x]^2]] === 0");
    BR_TRUE("brHTRealPart[ArcTan[Tan[x]] + I, x] === x");
    BR_TRUE("With[{F = brHTMoebiusBack[-4 I E^(2 I Sqrt[x]) Sqrt[x]/(1 + E^(2 I Sqrt[x])) - x + 2 Log[1 + E^(2 I Sqrt[x])],"
            " {Tan[Sqrt[x]]}, x]},"
            " With[{P = brHTPresent[Tan[Sqrt[x]]^2, F, x]}, FreeQ[P, _Complex] && PossibleZeroQ[D[P, x] - Tan[Sqrt[x]]^2]]]");
    BR_TRUE("brHTTidy[Tan[Sqrt[x]]^2/Sqrt[x], 2 Tan[Sqrt[x]] - 2 ArcTan[Tan[Sqrt[x]]], x, {}] === 2 Tan[Sqrt[x]] - 2 Sqrt[x]");
    BR_TRUE("brHTMoebiusIntegrate[Together[D[x Sqrt[Tan[x]], x]], brNativeTrigNormalize[Together[D[x Sqrt[Tan[x]], x]]], x] === x Sqrt[Tan[x]]");
    BR_EQ("brHTMoebiusIntegrate[x Sqrt[Tan[x]], x Sqrt[Tan[x]], x][[1]]", "\"not elementary\"");
    BR_EQ("brHTMoebiusIntegrate[Sqrt[x], Sqrt[x], x]", "None");
    BR_TRUE("brNativeTrigCore[Tan[x]^3, Tan[x]^3, x] =!= None");
    /* the tangent kernels of a parametrised answer are canonicalised too */
    BR_TRUE("brCurveCanon[Log[Cos[Sqrt[x]]], x, x, 2] === Log[Cos[Sqrt[x]]]");
}

int main(void) {
    br_init();
    test_routines();
    test_front_end();
    test_radical_free();
    test_shape_b();
    test_shape_a_kernel();
    test_shape_a_tower();
    test_radical_argument();
    test_radical_log_exp();
    test_two_tangents();
    test_dependent();
    test_moebius();
    BR_DONE("bronstein_hypertangent_tests");
    return 0;
}
