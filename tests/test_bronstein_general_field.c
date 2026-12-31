/* test_bronstein_general_field.c -- the field layer of the general Bronstein
 * engine (algebraic functions at any level of the tower): factorisation and
 * adjunction over Q(vars)[al]/(mu) and the DField records (DField.m), and the
 * level records of GeneralCurve.m.  docs/notes/bronstein_extensions.tex, G1-G2.
 */
#include "bronstein_test_utils.h"

/* brFnField, brDFExtendVars, brFieldSquareFree, brFieldNormShift,
 * brFieldFactorList, brFieldAdjoin. */
static void test_field_factor(void) {
    br_run("zF0 = brFnField[{x}, None]; zF1 = brFnField[{x}, {zal, zal^2 - x}]; True");
    BR_TRUE("brFnField[{}, None] === fieldQ[]");
    BR_EQ("brFnField[{}, {zal, zal^2 - 2}][\"Type\"]", "\"NF\"");
    BR_TRUE("zF1 === fieldFn[{x}, {zal, zal^2 - x, None}]");
    BR_TRUE("With[{E1 = brDFExtendVars[zF1, {x, zt}]}, E1[\"mu\"] === zF1[\"mu\"] && fieldExtQ[E1] && MemberQ[fieldScalarSymbols[E1], zt]]");
    BR_FALSE("fieldExtQ[brDFExtendVars[zF0, {x, zt}]]");
    BR_EQ("brFieldSquareFree[zF0, x (z - x)^3 (z + 1)^2 (z^2 + x), z]", "{{x + z^2, 1}, {1 + z, 2}, {-x + z, 3}}");
    BR_EQ("brFieldSquareFree[zF0, x + 1, z]", "{}");
    /* z^2 - x splits over Q(x)(Sqrt[x]) and is irreducible over Q(x) */
    BR_EQ("Length[brFieldFactorList[zF0, z^2 - x, z]]", "1");
    BR_TRUE("Sort[brFieldFactorList[zF1, z^2 - x, z]] === Sort[{{z - zal, 1}, {z + zal, 1}}]");
    BR_TRUE("brFieldFactorList[zF1, z^2 - x - 1, z] === {{kc[zF1, z^2 - x - 1], 1}}");
    BR_TRUE("With[{p = kc[zF1, (z - zal)^2 (z^2 + zal z + 1) (z + x)]}, With[{fl = brFieldFactorList[zF1, p, z]},"
            " Sort[Last /@ fl] === {1, 1, 2} && kc[zF1, (Times @@ (#[[1]]^#[[2]] & /@ fl)) - p] === 0]]");
    /* the norm of z^2 - x (over al^2 = x) is (z^2 - x)^2: shift 0 is refused */
    BR_TRUE("With[{s = brFieldNormShift[zF1, z^2 - x, z]}, s[[1]] =!= 0 && Exponent[s[[2]], z] === 4 && Discriminant[s[[2]], z] =!= 0]");
    BR_TRUE("brFieldNormShift[zF1, z - zal, z] === {0, z^2 - x}");
    /* adjoining Sqrt[x + 1] to Q(x)(Sqrt[x]) */
    br_run("zad = brFieldAdjoin[zF1, zs^2 - x - 1, zs]; True");
    BR_EQ("fieldDegree[zad[\"F\"]]", "4");
    BR_TRUE("rc[zad[\"F\"], zad[\"root\"]^2 - x - 1] === 0");
    BR_TRUE("rc[zad[\"F\"], (zal /. zad[\"old\"])^2 - x] === 0");
    BR_TRUE("rc[zad[\"F\"], zad[\"F\"][\"t\"] - zad[\"root\"] - zad[\"gen\"][[1]] (zal /. zad[\"old\"])] === 0");
    BR_TRUE("With[{a = brFieldAdjoin[zF1, zs - 3 zal, zs]}, a[\"F\"] === zF1 && a[\"root\"] === 3 zal && a[\"gen\"] === None]");
    BR_TRUE("fieldDegree[brFieldAdjoin[zF0, zs^3 - x, zs][\"F\"]] === 3");
}

/* The records and their derivation. */
static void test_dfield(void) {
    br_run("zK0 = brDFConstants[x]; zK = brDFNew[x]; True");
    BR_TRUE("zK0[\"vars\"] === {} && zK0[\"monos\"] === {} && zK0[\"lower\"] === {}");
    BR_TRUE("KeyDrop[brDFAddX[zK0], {}] === zK && zK[\"monos\"][[1, \"kind\"]] === \"Var\" && zK[\"monos\"][[1, \"eta\"]] === 1");
    BR_TRUE("RationalQ[brDFSampleX[]] || Head[brDFSampleX[]] === Rational");
    BR_TRUE("Abs[brDFExact[Log[x]^2, x] - N[Log[brDFSampleX[]]^2, 60]] < 10^-50");
    BR_EQ("brDFD[zK, x^3 + 1/x]", "(-1 + 3 x^4)/x^2");
    BR_TRUE("brDFConstantQ[zK, 7/3]");
    BR_FALSE("brDFConstantQ[zK, x]");
    /* t = Log[x], then E^(x t) */
    br_run("{zK1, zt} = brDFAddMonomial[zK, \"Log\", x, Log[x]]; {zK2, zu} = brDFAddMonomial[zK1, \"Exp\", x zt, E^(x Log[x])]; True");
    BR_TRUE("brDFD[zK1, zt^2] === rc[zK1[\"F\"], 2 zt/x]");
    BR_TRUE("brDFD[zK2, zu] === rc[zK2[\"F\"], zu (1 + zt)]");
    BR_TRUE("brDFSurface[zK2, zu + zt] === E^(x Log[x]) + Log[x]");
    BR_TRUE("Length[zK2[\"lower\"]] === 3 && zK2[\"lower\"][[3, 1, \"vars\"]] === {x, zt}");
    BR_TRUE("{brDFMonoLog[zK2[\"monos\"][[2]]], brDFMonoUnit[zK2[\"monos\"][[2]]]} === {zt, x}");
    BR_TRUE("{brDFMonoLog[zK2[\"monos\"][[3]]], brDFMonoUnit[zK2[\"monos\"][[3]]]} === {x zt, zu}");
    /* an algebraic function over the tower: s^2 = t + x */
    br_run("zr = brDFAdjoin[zK1, zs^2 - zt - x, zs, Sqrt[Log[x] + x]]; zK3 = zr[\"K\"]; True");
    BR_TRUE("rc[zK3[\"F\"], brDFD[zK3, zr[\"root\"]] - (1 + 1/x)/(2 zr[\"root\"])] === 0");
    BR_TRUE("Abs[(zr[\"root\"] /. zK3[\"num\"]) - brDFExact[Sqrt[Log[x] + x], x]] < 10^-40");
    /* a second radical: the derivation survives the change of generator */
    br_run("zr2 = brDFAdjoin[zK3, zs^2 - zr[\"root\"] - 1, zs, Sqrt[1 + Sqrt[Log[x] + x]]]; zK4 = zr2[\"K\"]; True");
    BR_TRUE("rc[zK4[\"F\"], brDFD[zK4, zr2[\"root\"]^2] - brDFD[zK3, zr[\"root\"]] /. zr2[\"old\"]] === 0");
    BR_TRUE("rc[zK4[\"F\"], (brDFD[zK3, zr[\"root\"]] /. zr2[\"old\"]) - brDFD[zK4, zr[\"root\"] /. zr2[\"old\"]]] === 0");
    /* brDFAlgebraic picks the branch at the sample point: Sqrt[x^2] = x there */
    BR_TRUE("brDFAlgebraic[zK, zs^2 - x^2, zs, Sqrt[x^2]][\"root\"] === x");
    BR_TRUE("brDFAlgebraic[zK, zs^2 - x^2, zs, -Sqrt[x^2]][\"root\"] === -x");
    BR_THROWS("brDFAlgebraic[zK, zs^2 - x^2, zs, zzUndefined]", "Unimplemented", "a kernel of the integrand has no value at the sample point");
    BR_THROWS("brDFAlgebraic[zK, zs^2 - x^2, zs, Sqrt[x^2] + 1]", "Unimplemented", "the branch of an algebraic function was not identified at the sample point");
    BR_TRUE("brDFNearZeroQ[zK, zs - x, {zs -> brDFExact[x, x]}]");
    BR_FALSE("brDFNearZeroQ[zK, zs - x, {zs -> brDFExact[x + 1, x]}]");
    /* the structure theorem's test */
    BR_EQ("brDFSpanOf[zK1, 3/(2 x)]", "{3/2}");
    BR_FALSE("brDFSpanOf[zK1, 1/(x + 1)]");
    BR_EQ("brDFSpanOf[zK1, 0]", "{0}");
    BR_FALSE("brDFSpanOf[zK, 1/x]");
    /* Log[x^2] = 2 Log[x], x^(1/2) = E^(Log[x]/2), a new monomial otherwise */
    BR_TRUE("brDFAddKernel[zK1, \"Log\", x^2, Log[x^2]][\"root\"] === 2 zt");
    BR_TRUE("With[{r = brDFAddKernel[zK1, \"Exp\", zt/2, E^(Log[x]/2)]}, rc[r[\"K\"][\"F\"], r[\"root\"]^2 - x] === 0]");
    BR_TRUE("Length[brDFAddKernel[zK1, \"Log\", x + 1, Log[x + 1]][\"K\"][\"monos\"]] === 3");
    BR_THROWS("brDFAddKernel[zK1, \"Log\", 2 x, Log[2 x]]", "Unimplemented", "a logarithm that differs from a combination of the others by a nonzero constant");
    BR_THROWS("brDFAddKernel[zK1, \"Exp\", zt + 1, E^(Log[x] + 1)]", "Unimplemented", "an exponential that differs from a product of the others by a transcendental constant");
    BR_THROWS("brDFAddKernel[zK1, \"Log\", 0, Log[0]]", "Unimplemented", "a logarithm or exponential of zero");
    BR_TRUE("brDFFromSurface[zK1, Log[x]^2/x] === rc[zK1[\"F\"], zt^2/x]");
    /* exponentials are read by the structure theorem */
    BR_TRUE("Module[{T = brDFTower[E^x + E^(x^2) + x^x, x], K, r}, K = T[\"K\"];"
            " r = brDFFromSurface[K, #] & /@ {E^(x + x^2), x^(2 + x), E^(3 x)/x};"
            " AllTrue[Transpose[{r, {E^(x + x^2), x^(2 + x), E^(3 x)/x}}], PossibleZeroQ[brDFSurface[K, #[[1]]] - #[[2]]] &]]");
    /* E^x and x^x are not in K, their product is */
    BR_TRUE("With[{K = brDFTower[E^(x + x Log[x]), x][\"K\"]}, brDFFromSurface[K, x E^x x^x] === rc[K[\"F\"], x Last[K[\"monos\"]][\"sym\"]]]");
    BR_EQ("brFailTag[brCatch[brDFFromSurface[brDFTower[E^x, x][\"K\"], E^(x^2)]]]", "{\"Internal\", \"brDFFromSurface\"}");
    /* the constants taken: no two with a relation the field does not know */
    BR_EQ("brDFClass[#, x] & /@ {x, a, E, Log[x], Sqrt[2], x^Sqrt[2], 1/2 + I/3, (-1)^(1/3) x, x^x, E^x}",
          "{\"Field\", \"Field\", \"Field\", \"Field\", \"Field\", \"Field\", \"Field\", \"Field\", \"Field\", \"Field\"}");
    BR_EQ("Union[brDFClass[#, x] & /@ {Pi, E^2, Log[2], 2^Sqrt[2], 2^x, Cosh[1], Cos[1] x, Degree, GoldenRatio, EulerGamma, 0.5 x, Root[#^5 - # - 1 &, 1] x, Log[Pi x]}]",
          "{\"Constant\"}");
    BR_EQ("brDFClass[#, x] & /@ {Sinh[x], x + Erf[x], zg[x]}", "{\"Head\", \"Head\", \"Head\"}");
    BR_EQ("brFailTag[brCatch[brDFTower[(Cosh[1]^2 - Sinh[1]^2 - 1) Sqrt[x^3 + 1], x]]]",
          "{\"Unimplemented\", \"a constant outside the algebraic numbers, or a Root object, in the integrand\"}");
}

/* Kernels of a surface expression. */
static void test_tower(void) {
    BR_TRUE("brDFExponentialQ[E^x] && brDFExponentialQ[x^x] && brDFExponentialQ[x^Sqrt[2]]");
    BR_FALSE("brDFExponentialQ[x^(1/2)] || brDFExponentialQ[x^2] || brDFExponentialQ[x]");
    BR_TRUE("brDFExponent[x^Sqrt[2]] === Sqrt[2] Log[x] && brDFExponent[E^(x^2)] === x^2");
    BR_TRUE("brDFKernelQ[Log[x]] && brDFKernelQ[Sqrt[x]] && brDFKernelQ[x^x]");
    BR_FALSE("brDFKernelQ[x^2] || brDFKernelQ[x + 1]");
    /* each kernel after the ones it holds; E^x and E^(x/2) share E^(x/2) */
    BR_EQ("brDFAtoms[Log[1 + Sqrt[x]], x]", "{{\"Rad\", x, 2}, {\"Log\", 1 + Sqrt[x]}}");
    BR_TRUE("brDFAtoms[E^x + E^(x/2), x] === {{\"Exp\", x/2}}");
    BR_TRUE("Sort[brDFAtoms[x^Sqrt[2], x]] === Sort[{{\"Rad\", 2, 2}, {\"Log\", x}, {\"Exp\", Sqrt[2] Log[x]}}]");
    BR_TRUE("brDFConvert[Log[x]^2 + E^(2 x) + 3 I, <|{\"Log\", x} -> zp, {\"Exp\", x} -> zq, {\"I\"} -> zi|>] === zp^2 + zq^2 + 3 zi");
    BR_EQ("brDFConvert[Log[x + 1], <|{\"Log\", x} -> zp|>]", "None");
    br_run("zT = brDFTower[Sqrt[Log[x] + Sqrt[Log[x]]]/(x (1 + Log[x])), x]; True");
    BR_TRUE("Length[zT[\"K\"][\"vars\"]] === 2 && fieldDegree[zT[\"K\"][\"F\"]] === 4");
    BR_TRUE("PossibleZeroQ[brDFSurface[zT[\"K\"], brDFD[zT[\"K\"], zT[\"f\"]]] - D[Sqrt[Log[x] + Sqrt[Log[x]]]/(x (1 + Log[x])), x]]");
    /* the constants lie below x: Sqrt[2] and I */
    BR_TRUE("With[{T = brDFTower[I Sqrt[2] Sqrt[x], x]}, brDFConstantQ[T[\"K\"], T[\"vals\"][{\"I\"}]] && fieldDegree[T[\"K\"][\"F\"]] === 8]");
    /* dependent kernels: E^(Log[x]/2) and Sqrt[x] are one function */
    BR_TRUE("brDFTower[Log[x^2] - 2 Log[x], x][\"f\"] === 0");
    BR_THROWS("brDFTower[Pi Sqrt[x], x]", "Unimplemented", "a constant outside the algebraic numbers, or a Root object, in the integrand");
    BR_THROWS("brDFTower[2^x, x]", "Unimplemented", "a constant outside the algebraic numbers, or a Root object, in the integrand");
}

/* Linear algebra helpers and the level records. */
static void test_level(void) {
    BR_EQ("brGMatrixInverse[zF0, {{x, 1}, {0, 1}}]", "{{1/x, -1/x}, {0, 1}}");
    BR_EQ("brGMatrixInverse[zF0, {{x, 1}, {x, 1}}]", "None");
    BR_TRUE("brGFlatCoords[<|\"F\" -> zF1|>, (1 + zal)^2] === {1 + x, 2}");
    BR_TRUE("brGMinPoly[zF0, Function[v, {x v[[2]], v[[1]]}], {1, 0}, zs] === zs^2 - x");
    BR_EQ("brGIntegralFactor[zF0, {1/zth^3, 1}, zth]", "zth^2");
    BR_EQ("brGIntegralFactor[zF0, {zth, 1}, zth]", "1");
    /* Y^2 - th: th = 0 is a branch point; 0 refused for an exponential anyway */
    BR_EQ("brGShift[zF0, zY^2 - zth, zY, zth, 1, False]", "1");
    BR_EQ("brGShift[zF0, zY^2 - zth - 1, zY, zth, 1, False]", "0");
    BR_TRUE("brGShift[zF0, zY^2 - zth - 1, zY, zth, zth - 1, True] =!= 0");
    br_run("mk[f_] := (brGLevelMemo = <||>; brPlaceMemo = <||>; zT = brDFTower[f, x]; zK = zT[\"K\"]; zL = brGLevel[zK, {zT[\"f\"]}]; zc = brGIn[zL, zT[\"f\"]]);"
           " ident[] := {rc[zK[\"F\"], brGOut[zL, zc] - zT[\"f\"]], rc[zK[\"F\"], brGOut[zL, brGD[zL, zc]] - brDFD[zK, zT[\"f\"]]], brGOut[zL, brGOne[zL]]}; True");
    const char* fs[] = {
        "Sqrt[Log[x] + Sqrt[Log[x]]]/(x (1 + Log[x]))", "E^x/Sqrt[1 + Sqrt[1 + E^x]]",
        "Log[x] Sqrt[x + Sqrt[1 + x]]", "1/(Log[x] + Sqrt[Log[x] + Sqrt[x]])", "1/Sqrt[x + Sqrt[x]]", "E^x/(x + E^x)" };
    for (size_t i = 0; i < sizeof fs / sizeof *fs; i++) {
        char b[256];
        snprintf(b, sizeof b, "mk[%s]; ident[]", fs[i]);
        BR_EQ(b, "{0, 0, 1}");
    }
    /* the last: n = 1, two special primes for the exponential */
    BR_TRUE("zL[\"n\"] === 1 && zL[\"kind\"] === \"Exp\" && Length[brGSpecials[zL]] === 2");
    BR_TRUE("brGLevel[zK, {zT[\"f\"]}] === zL && Length[brGLevelMemo] === 1");
    BR_TRUE("brGRegularAtShiftQ[zL, zT[\"f\"]]");
    BR_TRUE("brGRegularAtShiftQ[zL, 1/(zL[\"th\"] - zL[\"a\"])] === False");
    BR_TRUE("AssociationQ[brGLevelBuild[zK, {zT[\"f\"]}, {}, None]]");
    /* Sqrt[x] lies in k, not in the curve: Log[x] Sqrt[x + Sqrt[1 + x]] has n = 1 over k = Q(x)(..) */
    br_run("mk[Log[x] Sqrt[x + Sqrt[1 + x]]]; True");
    BR_EQ("{zL[\"n\"], fieldDegree[zL[\"low\"][\"F\"]]}", "{1, 4}");
    BR_TRUE("brGBelow[zL, brGIn[zL, brGUp[zL, zL[\"low\"][\"F\"][\"t\"]]]] === zL[\"low\"][\"F\"][\"t\"]");
    BR_EQ("brGBelow[zL, zc]", "None");
    /* Sqrt[Log[x]] + Sqrt[x]: k grows by Sqrt[x] (brGClosureElement, brGGenShift) */
    br_run("mk[Sqrt[Log[x]] + Sqrt[x]]; True");
    BR_EQ("{zL[\"n\"], fieldDegree[zL[\"low\"][\"F\"]], zL[\"B\"][\"dimL1\"]}", "{2, 2, 1}");
    BR_TRUE("(rc[zL[\"F\"], #] & /@ brGRelative[zL, brGUp[zL, zL[\"low\"][\"F\"][\"t\"]]]) === {zL[\"low\"][\"F\"][\"t\"], 0}");
    BR_TRUE("With[{c = brGClosureElement[zL]}, Exponent[c[[2]], c[[3]]] === 1]");
    BR_TRUE("With[{a = brDFAdjoin[brDFAdjoin[brDFNew[x], zs^2 - x, zs, Sqrt[x]][\"K\"], zs^2 - x - 1, zs, Sqrt[x + 1]], l = brDFAdjoin[brDFNew[x], zs^2 - x, zs, Sqrt[x]][\"K\"]},"
            " IntegerQ[brGGenShift[l, brDFAdjoin[l, zs^2 - x - 1, zs, Sqrt[x + 1]], zs]]]");
    BR_TRUE("brGPrimitive[zK, zL[\"low\"], zL[\"rule\"], 2, {1}] === None");
    BR_TRUE("ListQ[brGPrimitive[zK, zL[\"low\"], zL[\"rule\"], 2, {1, zL[\"y\"]}]]");
    /* denominators: z^2 (z - 1) over {z, ...} splits into normal and special */
    BR_TRUE("With[{z = zL[\"z\"]}, brGSplitSpecial[zL, Expand[z^2 (z - x)]] === {z - x, z^2}]");
    BR_TRUE("With[{z = zL[\"z\"]}, brGDenominator[zL, {z/(z - x), 1/(z - x)}] === {z - x, {z, 1}}]");
}

int main(void) {
    br_init();
    TEST(test_field_factor);
    TEST(test_dfield);
    TEST(test_tower);
    TEST(test_level);
    BR_DONE("bronstein_general_field");
    return 0;
}
