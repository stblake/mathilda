/* test_bronstein_general_places.c -- places and expansions (Places.m), the
 * oracles of the general engine (Oracles.m: primitives; GeneralRDE.m: the
 * Risch equation over any field of the tower).  Notes G1, G4, G8.
 */
#include "bronstein_test_utils.h"

static void setup(void) {
    br_run("mk[f_] := (brGLevelMemo = <||>; brPlaceMemo = <||>; zT = brDFTower[f, x]; zK = zT[\"K\"]; zL = brGLevel[zK, {zT[\"f\"]}]; zc = brGIn[zL, zT[\"f\"]]);"
           /* D of the expansion against the expansion of D, at every place */
           " dcheck[] := Total[Flatten[Table[Module[{F = P[\"K\"][\"F\"], s = brPlaceSeries[zL, P, zc, 5], sd = brPlaceSeries[zL, P, brGD[zL, zc], 5]},"
           "   Table[If[rc[F, brDFD[P[\"K\"], Lookup[s, i, 0]] + i P[\"eps\"] Lookup[s, i, 0] - If[zL[\"kind\"] === \"Exp\", 0, (i - P[\"e\"])/P[\"e\"] P[\"eta\"] Lookup[s, i - P[\"e\"], 0]] - Lookup[sd, i, 0]] === 0, 0, 1],"
           "     {i, Min[Append[Keys[s], 0]], 5}]], {P, brPlaces[zL]}]]];"
           " ef[] := Sort[{#[\"at\"], #[\"e\"], #[\"f\"]} & /@ brPlaces[zL]]; zF0 = fieldFn[{x}]; True");
}

static void test_series(void) {
    BR_EQ("brSerTimes[zF0, {1, x}, {1, -x}, 3]", "{1, 0, -x^2}");
    BR_EQ("brSerInverse[zF0, {1, -x}, 4]", "{1, x, x^2, x^3}");
    BR_EQ("brRatSeries[zF0, 1/(th - x), th, \"Inf\", 3]", "{1, {1, x, x^2}}");
    BR_EQ("brRatSeries[zF0, th^2/(1 - th), th, \"Zero\", 4]", "{2, {1, 1, 1}}");
    BR_EQ("brRatSeries[zF0, 0, th, \"Inf\", 3]", "{Infinity, {}}");
    BR_EQ("brRatSeries[zF0, 1/th^5, th, \"Inf\", 3]", "{5, {}}");
    BR_EQ("brPuiseuxShape[u^2 - x t^3 + t^4 u, t, u]", "{{-t^3 x, t^4, 1}, {3, 4, 0}}");
    BR_EQ("brPuiseuxEdges[{3, 4, 0}, 2, False]", "{{0, 2, 3/2}}");
    BR_EQ("brPuiseuxEdges[{3, 1, 0}, 2, False]", "{{0, 1, 2}, {1, 2, 1}}");
    BR_EQ("brPuiseuxEdges[{0, Infinity, 0}, 2, True]", "{{0, 2, 0}}");
}

static void test_places(void) {
    /* Sqrt[L + Sqrt[L]] at L = infinity: Y^4 - 2 L Y^2 + L^2 - L, one place, e = 2, two conjugate
       signs over k (the leading coefficients +-1 are rational: two places) */
    br_run("mk[Sqrt[Log[x] + Sqrt[Log[x]]]]; True");
    BR_EQ("ef[]", "{{\"Inf\", 2, 1}, {\"Inf\", 2, 1}}");
    BR_EQ("dcheck[]", "0");
    BR_EQ("brPlaceOrder[zL, First[brPlaces[zL]], zc]", "-1");
    BR_EQ("brPlaceOrder[zL, First[brPlaces[zL]], 0 zc]", "Infinity");
    BR_TRUE("brPlacesAt[zL, \"Inf\"][[All, \"e\"]] === brPlaces[zL][[All, \"e\"]]");
    BR_TRUE("brPlaceSeriesTh[zL, First[brPlaces[zL]], brGThetaCoords[zL, zc], 3] === brPlaceSeries[zL, First[brPlaces[zL]], zc, 3]");
    BR_TRUE("With[{P = First[brPlaces[zL]]}, brPlaceYPower[P, 2, 5] === brSerTimes[P[\"K\"][\"F\"], brPlaceY[P, 5], brPlaceY[P, 5], 5]]");
    BR_TRUE("With[{P = First[brPlaces[zL]]}, brPlaceYPower[P, 0, 3] === {1, 0, 0} && Length[brPlaceY[P, 9]] === 9]");
    /* E^x under nested roots: places over th = infinity and th = 0; at 0 a residue
       field k(Sqrt[2]) of two conjugate places */
    br_run("mk[Sqrt[1 + Sqrt[1 + E^x]] E^x]; True");
    BR_EQ("ef[]", "{{\"Inf\", 4, 1}, {\"Zero\", 1, 2}, {\"Zero\", 2, 1}}");
    BR_EQ("dcheck[]", "0");
    br_run("mk[1/(Log[x] + Sqrt[Log[x] + Sqrt[x]])]; True");
    BR_EQ("dcheck[]", "0");
    br_run("mk[(1 + (x + E^x)^(1/3))^(1/2)/(E^x - 2)]; True");
    BR_EQ("dcheck[]", "0");
    BR_EQ("Total[#[\"e\"] #[\"f\"] & /@ brPlaces[zL]]/zL[\"n\"]", "2");
    /* the engine of the walk: one step of Y^2 = x t */
    br_run("zst = <|\"K\" -> brDFNew[x], \"K0F\" -> zF0, \"e\" -> 1, \"f\" -> 1, \"A\" -> {}, \"M\" -> 0, \"P\" -> u^2 - x t, \"t\" -> t, \"u\" -> u, \"rule\" -> {}|>; True");
    BR_TRUE("With[{r = brPuiseuxRun[zst, True]}, Length[r] === 1 && r[[1, \"e\"]] === 2 && rc[r[[1, \"K\"]][\"F\"], (1 /. r[[1, \"A\"]])^2 - x] === 0]");
    BR_TRUE("brPuiseuxDescend[zst, T - x, T, c, 1, 2][\"e\"] === 2");
}

static void test_linear(void) {
    BR_TRUE("brC0Field[] === fieldQ[]");
    BR_EQ("brNullBasis[zF0, {{1, x, 0}}, 3]", "{{-x, 1, 0}, {0, 0, 1}}");
    /* over C0, not over k: 1 and x are independent */
    BR_EQ("brC0Null[brDFNew[x], {{1, x, 2}}, 3]", "{{-2, 0, 1}}");
    BR_EQ("brC0Combine[zF0, {2, 3}, {x, 1}]", "3 + 2 x");
    BR_EQ("brC0Combine[zF0, {1, -1}, {{x, 1}, {1, 1}}]", "{-1 + x, 0}");
    /* x a = c1 x^2 + c2, 0 = c2: a = x */
    BR_EQ("brKParamSolve[brDFNew[x], {{x}, {0}}, {{x^2, 1}, {0, 1}}, 1, 2]", "{{{1, 0}}, {{x}}}");
    br_run("mk[I Sqrt[2] Sqrt[x]]; True");
    BR_TRUE("With[{b = brConstBasis[zK]}, Length[b] === 4 && AllTrue[b, brDFConstantQ[zK, #] &]]");
    BR_EQ("brConstBasis[brDFNew[x]]", "{1}");
}

/* D G has the primitive G, for G of every shape; non-derivatives have none. */
static void test_primitives(void) {
    br_run("back[G_] := Block[{brGLevelMemo = <||>, brPlaceMemo = <||>}, Module[{T = brDFTower[G, x], r}, r = brPrimitive[T[\"K\"], brDFD[T[\"K\"], T[\"f\"]]];"
           " r =!= None && brDFConstantQ[T[\"K\"], rc[T[\"K\"][\"F\"], r - T[\"f\"]]]]];"
           " noprim[f_] := Block[{brGLevelMemo = <||>, brPlaceMemo = <||>}, With[{T = brDFTower[f, x]}, brPrimitive[T[\"K\"], T[\"f\"]] === None]]; True");
    const char* gs[] = { "x^2 + 1/x", "Sqrt[x + Sqrt[x]]", "Log[x]^2 + x Log[x]", "Log[x] Sqrt[x + Sqrt[1 + x]]",
        "Sqrt[Log[x] + Sqrt[Log[x]]]", "x Log[x] Sqrt[Log[x] + Sqrt[Log[x]]]/(1 + Log[x])", "Sqrt[1 + Sqrt[1 + E^x]] E^x/(E^x - 2)",
        "Log[x] Sqrt[Log[x] + Sqrt[x]]", "Log[1 + Sqrt[Log[x]]] Sqrt[Log[x]]", "E^Sqrt[x + Sqrt[x]] Sqrt[x]",
        "I Sqrt[1 + Log[x]]/x", "x^Sqrt[2] Sqrt[1 + x^Sqrt[2]]" };
    const char* ns[] = { "1/x", "Sqrt[Log[x] + Sqrt[Log[x]]]/x^2", "Sqrt[1 + Sqrt[1 + E^x]]", "1/Sqrt[x^3 + 1]",
        "E^x/Sqrt[1 + Sqrt[1 + E^x]]/x", "E^Sqrt[x + Sqrt[x]]" };
    char b[256];
    for (size_t i = 0; i < sizeof gs / sizeof *gs; i++) { snprintf(b, sizeof b, "back[%s]", gs[i]); BR_TRUE(b); }
    for (size_t i = 0; i < sizeof ns / sizeof *ns; i++) { snprintf(b, sizeof b, "noprim[%s]", ns[i]); BR_TRUE(b); }
    /* the parametric form: c1/x + c2 (1 + 2/x) + c3 x needs c1 + 2 c2 = 0 */
    BR_TRUE("With[{r = brPrimitives[brDFNew[x], {1/x, 1 + 2/x, x}]}, With[{cs = Select[First /@ r, # =!= {0, 0, 0} &]}, Length[cs] === 2 && AllTrue[cs, #[[1]] + 2 #[[2]] === 0 &]]]");
    /* its parts, on Sqrt[Log[x] + Sqrt[Log[x]]] */
    br_run("mk[Sqrt[Log[x] + Sqrt[Log[x]]]]; zd = brGD[zL, zc]; True");
    BR_TRUE("Dimensions[brGTraceForm[zL]] === {4, 4} && brGTraceForm[zL] === Transpose[brGTraceForm[zL]]");
    BR_EQ("Length[brGNormalConditions[zL, {zd, zc}]]", "2");
    BR_EQ("brGBelowConditions[zL, {brGOne[zL], zc}]", "{{1, 0}}");
    BR_EQ("brGZeroConditions[zL, {zc, 2 zc}]", "{{-2, 1}}");
    BR_TRUE("With[{r = brGPrincipal[zL, {zd}, {brGIn[zL, 0]}, True]}, AnyTrue[r, #[[1, 1]] =!= 0 &]]");
    BR_TRUE("brGPolarAtInfinity[zL, brGOne[zL]] === 0 brGOne[zL]");
    BR_TRUE("With[{P = First[brPlaces[zL]]}, AnyTrue[brGPlaceParts[zL, P, {brPlaceSeries[zL, P, zd, 1]}, -1, 1], #[[1, 1]] =!= 0 &]]");
}

/* D v + f v = Sum c_i g_i.  Each v is recovered from its own right-hand side;
 * every returned pair is substituted back. */
static void test_rde(void) {
    br_run("rde[w_, v_] := Block[{brGLevelMemo = <||>, brPlaceMemo = <||>}, Module[{T = brDFTower[zz1 w + zz2 v /. {zz1 -> 1, zz2 -> 1}, x], K, F, f, u, g, r},"
           " K = T[\"K\"]; F = K[\"F\"]; f = brDFD[K, brDFConvert[w, T[\"vals\"]]]; u = brDFConvert[v, T[\"vals\"]]; g = rc[F, brDFD[K, u] + f u];"
           " r = brPRDE[K, f, {g}];"
           " AllTrue[r, rc[F, brDFD[K, #[[2]]] + f #[[2]] - #[[1, 1]] g] === 0 &] && AnyTrue[r, #[[1, 1]] =!= 0 &]]]; True");
    const char* ws[][2] = {
        {"x^2", "x + 1/x"}, {"Sqrt[x]", "1/x"}, {"Sqrt[x + Sqrt[x]]", "Sqrt[x]"}, {"Sqrt[x^3 + 1]/x", "(x + Sqrt[x^3 + 1])/(x - 1)"},
        {"Sqrt[Log[x]]", "Log[x]"}, {"Log[x]^2 + Sqrt[Log[x]]", "1/x"}, {"Sqrt[1 + E^x]", "E^x + Sqrt[1 + E^x]"},
        {"Sqrt[x] Log[x]", "Sqrt[x]/Log[x]"}, {"Log[Sqrt[x] + 1]", "1/(Sqrt[x] + 1)^3"},
        /* exceptional residues: v has the pole that f allows and g does not show */
        {"3 Log[x - 1]", "Sqrt[x]/(x - 1)^3"}, {"Log[Sqrt[x] - 1]/1", "1/(Sqrt[x] - 1)"} };
    char b[256];
    for (size_t i = 0; i < sizeof ws / sizeof *ws; i++) { snprintf(b, sizeof b, "rde[%s, %s]", ws[i][0], ws[i][1]); BR_TRUE(b); }
    /* f = 3/(x - 1): the solution of the homogeneous equation is (x - 1)^-3 */
    BR_TRUE("With[{K = brDFNew[x]}, With[{r = brPRDE[K, 3/(x - 1), {}]}, Length[r] === 1 && rc[K[\"F\"], r[[1, 2]] (x - 1)^3 // Together] =!= 0 && FreeQ[Together[r[[1, 2]] (x - 1)^3], x]]]");
    BR_EQ("brPRDE[brDFNew[x], 1/(3 (x - 1)), {}]", "{}");
    BR_EQ("brPRDE[brDFNew[x], 2 x, {1}]", "{}");
    BR_TRUE("With[{r = brPRDEMono[brDFNew[x], 2 x, {1, 2 x^2 + 1}]}, Length[r] === 1 && r[[1, 1, 1]] === 0 && Together[r[[1, 2]]/r[[1, 1, 2]]] === x]");
    BR_TRUE("brPRDE[brDFConstants[x], 2, {6}] === {{{1}, 3}}");
    BR_EQ("brGRationalRoots[brDFNew[x], Expand[(zs - x) (zs^2 - 2)], zs]", "{}");
    BR_TRUE("Sort[brGRationalRoots[brDFNew[x], Expand[(zs - 1/2) (zs + 3) (zs^2 - 2)], zs]] === {-3, 1/2}");
    /* the pieces on n = 2: f = D[3 Log[th]] and g with a double pole */
    br_run("mk[1/(Log[x] - 1) + Sqrt[Log[x] + 1]]; zp = First[Select[First /@ brFieldFactorList[zL[\"F\"], First[brGDenominator[zL, zc]], zL[\"z\"]], True &]];"
           " zf = brGIn[zL, rc[zK[\"F\"], 3 brDFD[zK, zL[\"th\"] - 1]/(zL[\"th\"] - 1)]]; True");
    BR_EQ("brGExceptionalResidue[zL, zf, First[brGSplitSpecial[zL, First[brGDenominator[zL, zf]]]]]", "3");
    BR_EQ("brGExceptionalResidue[zL, rc[zL[\"F\"], -#] & /@ zf, First[brGSplitSpecial[zL, First[brGDenominator[zL, zf]]]]]", "0");
    BR_TRUE("Exponent[brGRDEDenominator[zL, zf, {zc}], zL[\"z\"]] === 3");
    BR_TRUE("Exponent[brGRDEDenominator[zL, 0 zf, {brGD[zL, zc]}], zL[\"z\"]] === 1");
    BR_TRUE("AllTrue[brPlaces[zL], brGRDESpecialBound[zL, #, zf, {zc}] <= -1 &]");
    BR_TRUE("With[{r = brGRDESolve[zL, zf, {brGOne[zL]}, 1, brPlaces[zL], -2 & /@ brPlaces[zL]]}, ListQ[r]]");
    BR_TRUE("With[{P = First[brPlaces[zL]]}, brGRDEStep[P[\"K\"], {{{1}, <||>}}, 0, 0, -1, P[\"e\"], False, 0, P[\"eta\"], <|-1 -> 2|>, {<|-1 -> 6|>}] === {{{1}, <|0 -> 3|>}}]");
    /* exceptional orders of an exponential: a = -q eps */
    BR_EQ("brGLogDerivativeOrder[<|\"K\" -> brDFNew[x], \"eps\" -> 2 x|>, 6 x]", "-3");
    BR_EQ("brGLogDerivativeOrder[<|\"K\" -> brDFNew[x], \"eps\" -> 2 x|>, -6 x]", "0");
    BR_EQ("brGLogDerivativeOrder[<|\"K\" -> brDFNew[x], \"eps\" -> 2 x|>, 3 x]", "0");
/* a = 6 x + 1/x = -(-3) eps + D(x)/x: order -3; with x^Sqrt[2] there is none; Log t: D t = 1/x */
    BR_EQ("brGLogDerivativeOrder[<|\"K\" -> brDFNew[x], \"eps\" -> 2 x|>, 6 x + 1/x]", "-3");
    BR_EQ("brGLogDerivativeOrder[<|\"K\" -> brDFNew[x], \"eps\" -> 2 x|>, 6 x + 1/(2 (x - 1))]", "-3");
    BR_EQ("brGLogDerivativeOrder[<|\"K\" -> brDFNew[x], \"eps\" -> 2 x|>, 6 x + 1/(x^2 - 2)]", "0");
    /* an irrational multiple of a logarithm in w (note, Lemma G-pld and its correction) */
    BR_EQ("With[{T = brDFTower[Sqrt[2]/x, x]}, brGRun[brGLogDerivativeOrder[<|\"K\" -> T[\"K\"], \"eps\" -> T[\"f\"]|>, rc[T[\"K\"][\"F\"], 3 T[\"f\"] + #]] & /@ {1/(1 + x), 1/(2 x), 1}]]", "{-3, -3, 0}");
    BR_EQ("brGLogDerivativeOrder[<|\"K\" -> brDFNew[x], \"eps\" -> 2 x|>, 6 x + x^2]", "0");
    BR_EQ("brGLogDerivativeOrder[<|\"K\" -> brDFNew[x], \"eps\" -> 2 x|>, -6 x + 1/x]", "0");
    BR_TRUE("With[{T = brDFTower[Sqrt[x + Log[x]] + E^x, x]}, Module[{K = T[\"K\"], F, s}, F = K[\"F\"]; s = T[\"f\"] - Last[K[\"vars\"]] /. {}; brGLogDerivativeOrder[<|\"K\" -> K, \"eps\" -> x|>, rc[F, 5 x + 1 - brDFD[K, s]/(2 s)]] === -5]]");
    /* the same through the whole equation: v = E^(-2 w) c */
    BR_TRUE("rde[2 x^2 + Log[x], E^(-2 x^2) x + E^(x^2)]");
    BR_TRUE("rde[2 Sqrt[x] + Log[1 + Sqrt[x]], E^(-2 Sqrt[x]) Sqrt[x]/(1 + Sqrt[x]) + E^Sqrt[x]]");
}

int main(void) {
    br_init();
    setup();
    TEST(test_series);
    TEST(test_places);
    TEST(test_linear);
    TEST(test_primitives);
    TEST(test_rde);
    BR_DONE("bronstein_general_places");
    return 0;
}
