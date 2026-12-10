/* test_flint_polymat.c -- the FLINT` polynomial-matrix kernels
 * (src/poly/flint_polymat.c): PolynomialHermiteForm (with "DeterminantMultiple",
 * "Denominator", "Products"), PolynomialDetAdjugate, PolynomialWeakPopovForm,
 * PolynomialQuotientRemainder and PolynomialExtendedGCD over Q, GF(p) and
 * Q(theta); PolynomialWeakPopovForm's multi-modular route and
 * PolynomialPrincipalRow; PolynomialCharacteristicPolynomial and PolynomialLinearSolve
 * against Det; the out-of-scope contract of PolynomialStructureConstants and
 * PolynomialReducedCoordinates (their agreement with the package is checked
 * in test_trager_general_curve.c).
 *
 * Two independent checks for every kernel, on seeded random inputs:
 *   - agreement with the Trager package's own routines (hnf, hnfModDet,
 *     idealReduce, idealTimes, reducedRows, elementInverse, kDivRemNF,
 *     kExtGCDEuclid) run with tragerOption["NativeKernels"] = False -- the
 *     reference implementation the kernels replace;
 *   - the defining invariants, computed without either: the Hermite form is
 *     upper triangular with monic pivots and reduced entries above them and
 *     every input row reduces to zero modulo it (same module); adj . M = det Id;
 *     a = q b + r with deg r < deg b; s a + t b = g, g monic dividing a and b.
 * Plus the out-of-scope contract: the call stays unevaluated.  And
 * FLINT`FiniteFieldReduce (flint_ffreduce.c), the scalar reduction over GF(p)
 * and GF(p^f), against gfModQRef and kc with "NativeScalars" off.
 */
#include "trager_test_utils.h"

static void setup(void) {
    char* r = tr_eval(
        /* the reference: package routines with the native kernels switched off */
        "SetAttributes[pmRef, HoldAll];"
        "pmRef[e_] := Module[{v}, tragerOption[\"NativeKernels\"] = False;"
        "  v = Catch[e, \"TragerFail\"]; tragerOption[\"NativeKernels\"] = True; v];"
        /* fields */
        "pmQ = fieldQ[];"
        "pmNF2 = fieldNF[t, t^2 - 2, Sqrt[2]];"
        "pmNF3 = fieldNF[t, t^3 - t - 1, Root[#^3 - # - 1 &, 1]];"
        "pmNF6 = fieldNF[t, t^6 - 3, 3^(1/6)];"
        "pmFields = {pmQ, fieldGF[2], fieldGF[3], fieldGF[101], fieldGF[1000003], pmNF2, pmNF3, pmNF6};"
        /* the package reference is slow over the sextic field: compared against
         * it on these, the sextic field checked by the invariants */
        "pmRefFields = {pmQ, fieldGF[2], fieldGF[3], fieldGF[101], fieldGF[1000003], pmNF2, pmNF3};"
        /* random field elements and polynomials (seeded by the caller) */
        "pmCoef[F_] := Switch[F[\"Type\"],"
        "  \"Q\", RandomInteger[{-9, 9}]/RandomInteger[{1, 4}],"
        "  \"GF\", RandomInteger[{0, F[\"p\"] - 1}],"
        "  \"NF\", Sum[RandomInteger[{-5, 5}]/RandomInteger[{1, 3}] F[\"t\"]^k, {k, 0, fieldDegree[F] - 1}]];"
        "pmPoly[F_, d_] := kc[F, Sum[If[RandomInteger[{0, 3}] === 0, 0, pmCoef[F]] x^k, {k, 0, d}]];"
        "pmMat[F_, r_, c_, d_] := Table[pmPoly[F, RandomInteger[{0, d}]], {r}, {c}];"
        /* invariants of a Hermite form H of the module of `rows` */
        "pmHermiteQ[F_, H_] := Module[{n = Length[H]},"
        "  Length[First[H]] === n &&"
        "  AllTrue[Range[n], Function[j, kLC[F, H[[j, j]], x] === 1 &&"
        "    AllTrue[Range[j + 1, n], H[[#, j]] === 0 &] &&"
        "    AllTrue[Range[j - 1], kDeg[F, H[[#, j]], x] < kDeg[F, H[[j, j]], x] &]]]];"
        /* row reduces to zero modulo the upper-triangular H: same module */
        "pmInModuleQ[F_, H_, row0_] := Module[{row = kc[F, #] & /@ row0, q},"
        "  Do[If[row[[j]] =!= 0,"
        "      q = kDivRem[F, row[[j]], H[[j, j]], x];"
        "      If[q[[2]] =!= 0, Return[False, Module]];"
        "      row = MapThread[kc[F, #1 - q[[1]] #2] &, {row, H[[j]]}]],"
        "    {j, Length[H]}];"
        "  AllTrue[row, # === 0 &]];"
        "pmSameModuleQ[F_, H_, rows_] := pmHermiteQ[F, H] && AllTrue[rows, pmInModuleQ[F, H, #] &];"
        "True");
    free(r);
}

/* ---------------------------------------------------- Hermite normal form */
static void test_hermite_random(void) {
    /* For every field, 12 random matrices of several shapes: the native form
     * satisfies the invariants and equals the package's hnf. */
    TR_TRUE("SeedRandom[11];"
            "AllTrue[pmRefFields, Function[F, AllTrue[Range[6], Function[k,"
            "  Module[{r = {3, 4, 5, 6, 4, 3}[[Mod[k, 6] + 1]], c, M, H, ref},"
            "    c = Min[r, {2, 3, 3, 4, 2, 1}[[Mod[k, 6] + 1]]];"
            "    M = pmMat[F, r, c, 3];"
            "    H = FLINT`PolynomialHermiteForm[M, x, Sequence @@ nativeOpts[F]];"
            "    ref = pmRef[hnf[F, M, x]];"
            "    If[Head[ref] === tragerFail, Head[H] === FLINT`PolynomialHermiteForm,"
            "      H === ref && pmSameModuleQ[F, H, M]]]]]]]");
    /* the sextic field: invariants only (same module, Hermite shape) */
    TR_TRUE("SeedRandom[13];"
            "AllTrue[Range[4], Function[k, Module[{M = pmMat[pmNF6, 4, 2, 2], H},"
            "  H = FLINT`PolynomialHermiteForm[M, x, Sequence @@ nativeOpts[pmNF6]];"
            "  Head[H] === FLINT`PolynomialHermiteForm || pmSameModuleQ[pmNF6, H, M]]]]");
    /* the determinant of the module is the monic product of the pivots */
    TR_TRUE("SeedRandom[12];"
            "AllTrue[{pmQ, fieldGF[101], pmNF3}, Function[F, AllTrue[Range[6], Function[k,"
            "  Module[{M = pmMat[F, 3, 3, 3], H},"
            "    H = FLINT`PolynomialHermiteForm[M, x, Sequence @@ nativeOpts[F]];"
            "    kc[F, Times @@ Diagonal[H]] === kMonic[F, kc[F, Det[M]], x]]]]]]");
    /* worked example over Q and Q(Sqrt[2]) */
    TR_EQ("FLINT`PolynomialHermiteForm[{{x^2 + 1, x}, {x, 1 + x}}, x]", "{{1, -x^2}, {0, 1 + x + x^3}}");
    TR_EQ("FLINT`PolynomialHermiteForm[{{x^2 + t, t x}, {x, 1 + t}}, x, Extension -> {t, t^2 - 2}]",
          "{{1, -1/2 t x}, {0, 2 + t + x^2}}");
    TR_EQ("FLINT`PolynomialHermiteForm[{{2 x + 4, 6}, {3, x}}, x, Modulus -> 5]",
          "{{1, 2 x}, {0, 1 + 2 x + x^2}}");
}

static void test_hermite_moddet(void) {
    /* "DeterminantMultiple" -> D (a multiple of det): same form as plain hnf */
    TR_TRUE("SeedRandom[21];"
            "AllTrue[pmRefFields, Function[F, AllTrue[Range[4], Function[k,"
            "  Module[{M = pmMat[F, 4, 3, 3], ref, D, H},"
            "    ref = pmRef[hnf[F, M, x]];"
            "    If[Head[ref] === tragerFail, True,"
            "      D = kc[F, (Times @@ Diagonal[ref]) pmPoly[F, 2]];"
            "      If[D === 0, True,"
            "        H = FLINT`PolynomialHermiteForm[M, x, \"DeterminantMultiple\" -> D, Sequence @@ nativeOpts[F]];"
            "        H === ref && H === pmRef[hnfModDet[F, M, x, D]]]]]]]]]");
    /* deg D <= 0: ignored */
    TR_EQ("FLINT`PolynomialHermiteForm[{{x, 1}, {1, x}}, x, \"DeterminantMultiple\" -> 3]",
          "{{1, x}, {0, -1 + x^2}}");
}

static void test_hermite_denominator(void) {
    /* "Denominator": common prime-field factors of den and every entry go */
    TR_EQ("FLINT`PolynomialHermiteForm[{{x (x - 1), 0}, {0, x (x + 1)}}, x, \"Denominator\" -> x^2]",
          "{{{-1 + x, 0}, {0, 1 + x}}, x}");
    TR_EQ("FLINT`PolynomialHermiteForm[{{x^2, 0}, {0, x^2}}, x, \"Denominator\" -> x^3]",
          "{{{1, 0}, {0, 1}}, x}");                        /* a square: two passes */
    TR_EQ("FLINT`PolynomialHermiteForm[{{x + 1, 0}, {0, 1}}, x, \"Denominator\" -> 2 x + 2]",
          "{{{1 + x, 0}, {0, 1}}, 1 + x}");                  /* no common factor; den made monic */
    /* over Q(Sqrt[2]): x^2 - 2 = (x - t)(x + t) splits, but only a factor over
     * Q may be removed -- x - t divides every entry, x^2 - 2 does not */
    TR_EQ("FLINT`PolynomialHermiteForm[{{x - t, 0}, {0, x - t}}, x, \"Denominator\" -> x^2 - 2,"
          " Extension -> {t, t^2 - 2}]",
          "{{{-t + x, 0}, {0, -t + x}}, -2 + x^2}");
    TR_EQ("FLINT`PolynomialHermiteForm[{{x^2 - 2, 0}, {0, t x^2 - 2 t}}, x, \"Denominator\" -> x^3 - 2 x,"
          " Extension -> {t, t^2 - 2}]",
          "{{{1, 0}, {0, 1}}, x}");
    /* agreement with the package's idealReduce over every field */
    TR_TRUE("SeedRandom[31];"
            "AllTrue[pmFields, Function[F, AllTrue[Range[6], Function[k,"
            "  Module[{g = kMonic[F, Expand[x^2 + RandomInteger[{1, 5}] x + 1] /. t -> 0, x],"
            "          M0 = pmMat[F, 3, 3, 2], M, den, ref, nat},"
            "    ref = pmRef[hnf[F, M0, x]];"
            "    If[Head[ref] === tragerFail || kDeg[F, g, x] < 1, True,"
            "      M = Map[kc[F, # g] &, ref, {2}];"
            "      den = kc[F, g^2 (x + 7)];"
            "      nat = FLINT`PolynomialHermiteForm[M, x, \"Denominator\" -> den, Sequence @@ nativeOpts[F]];"
            "      ref = pmRef[idealReduce[F, <|\"x\" -> x|>, <|\"M\" -> M, \"den\" -> den|>]];"
            "      nat === {ref[\"M\"], ref[\"den\"]}]]]]]]");
}

static void test_hermite_products(void) {
    /* "Products" -> {gens, table}: ideal products on real curve bases agree with
     * the package's idealTimes / idealTimesGenerators (products formed in .m) */
    TR_TRUE("Module[{ok = True},"
            "  Do[Module[{B = cb[[1]], F = cb[[2]], I1, I2, nat, ref},"
            "    I1 = residueIdeal[F, B, 1, 1, kc[F, D[B[\"G\"], x]], kc[F, B[\"G\"] + 7]];"
            "    I2 = idealFromGenerators[F, B, {PadRight[{kc[F, x - 3]}, B[\"m\"]], PadRight[{0, 1}, B[\"m\"]]}];"
            "    nat = idealTimes[F, B, I1, I2];"
            "    ref = pmRef[idealTimes[F, B, I1, I2]];"
            "    ok = ok && nat === ref],"
            "   {cb, {{curveBasis[2, x^3 + 1, x], fieldQ[]}, {curveBasis[3, x^2 + 1, x], fieldQ[]},"
            "         {basisMod[curveBasis[4, x^3 - 2 x, x], 101], fieldGF[101]},"
            "         {curveBasis[3, x^2 (x - 1), x], fieldQ[]}}}];"
            "  ok]");
}

/* -------------------------------------------------- determinant / adjugate */
static void test_det_adjugate(void) {
    TR_TRUE("SeedRandom[41];"
            "AllTrue[pmFields, Function[F, AllTrue[Range[8], Function[k,"
            "  Module[{n = 1 + Mod[k, 4], M, r},"
            "    M = pmMat[F, n, n, 3];"
            "    r = FLINT`PolynomialDetAdjugate[M, x, Sequence @@ nativeOpts[F]];"
            "    r[[1]] === kc[F, Det[M]] &&"
            "    Map[kc[F, #] &, r[[2]] . M, {2}] === Map[kc[F, #] &, r[[1]] IdentityMatrix[n], {2}] &&"
            "    r[[2]] === pmRef[polyAdjugate[F, M, x]]]]]]]");
    /* larger, over Q and GF(p) (FLINT's fmpz_poly_mat / nmod_poly_mat route,
     * rational coefficients cleared and restored) against cofactors */
    TR_TRUE("SeedRandom[42];"
            "AllTrue[{pmQ, fieldGF[3], fieldGF[101], fieldGF[1000003]}, Function[F, AllTrue[Range[3], Function[k,"
            "  Module[{n = 4 + k, M, r},"
            "    M = pmMat[F, n, n, 5];"
            "    r = FLINT`PolynomialDetAdjugate[M, x, Sequence @@ nativeOpts[F]];"
            "    r[[1]] === kc[F, Det[M]] &&"
            "    Map[kc[F, #] &, r[[2]] . M, {2}] === Map[kc[F, #] &, r[[1]] IdentityMatrix[n], {2}]]]]]]");
    /* singular: the generic route (the adjugate is still defined) */
    TR_TRUE("Module[{M = {{1 + x, 2 + 2 x, 3}, {x, 2 x, 1}, {1, 2, x}}, r},"
            "  r = FLINT`PolynomialDetAdjugate[M, x];"
            "  r[[1]] === 0 && r[[2]] === pmRef[polyAdjugate[pmQ, M, x]] && !AllTrue[Flatten[r[[2]]], # === 0 &]]");
    TR_TRUE("Module[{M = {{1 + x, 2 + 2 x}, {x, 2 x}}, r},"
            "  r = FLINT`PolynomialDetAdjugate[M, x, Modulus -> 7];"
            "  r[[1]] === 0 && r[[2]] === {{2 x, 5 + 5 x}, {6 x, 1 + x}}]");
    /* characteristic polynomial over K[x] (Berkowitz) against Det */
    TR_TRUE("SeedRandom[43];"
            "AllTrue[{pmQ, fieldGF[101], pmNF2}, Function[F, AllTrue[Range[4], Function[k,"
            "  Module[{n = 1 + k, M, cs},"
            "    M = pmMat[F, n, n, 3];"
            "    cs = FLINT`PolynomialCharacteristicPolynomial[M, x, Sequence @@ nativeOpts[F]];"
            "    Length[cs] === n + 1 && Last[cs] === 1 &&"
            "    kc[F, Sum[cs[[i + 1]] tT^i, {i, 0, n}] - Det[tT IdentityMatrix[n] - M]] === 0]]]]]");
    /* fraction-free solve over Q and GF(p): A . X == d B, d != 0 */
    TR_TRUE("SeedRandom[44];"
            "AllTrue[{pmQ, fieldGF[3], fieldGF[101]}, Function[F, AllTrue[Range[4], Function[k,"
            "  Module[{n = 1 + k, A, B, r},"
            "    A = pmMat[F, n, n, 3] + IdentityMatrix[n] x^4; B = pmMat[F, n, 2, 3];"
            "    r = FLINT`PolynomialLinearSolve[A, B, x, Sequence @@ nativeOpts[F]];"
            "    ListQ[r] && kc[F, r[[2]]] =!= 0 &&"
            "    Map[kc[F, #] &, A . r[[1]] - r[[2]] B, {2}] === ConstantArray[0, {n, 2}]]]]]]");
    TR_TRUE("Head[FLINT`PolynomialLinearSolve[{{x, 1}, {x, 1}}, {{1}, {2}}, x]] === FLINT`PolynomialLinearSolve");
    TR_TRUE("Head[FLINT`PolynomialLinearSolve[{{x, 1}, {1, x}}, {{1}, {2}}, x, Extension -> {t, t^2 - 2}]] ==="
            " FLINT`PolynomialLinearSolve");
    TR_EQ("FLINT`PolynomialDetAdjugate[{{x^2 + 1, x}, {x, 1 + x}}, x]",
          "{1 + x + x^3, {{1 + x, -x}, {-x, 1 + x^2}}}");
    TR_EQ("FLINT`PolynomialDetAdjugate[{{x + 3}}, x, Modulus -> 5]", "{3 + x, {{1}}}");
    /* "Products": the multiplication matrix of h, as elementInverse uses it */
    TR_TRUE("Module[{B = curveBasis[3, x^2 + 1, x], h = {x, 1, x + 2}, Mh},"
            "  Mh = Table[afTimesPoly[fieldQ[], B, afUnit[B, k], h], {k, 0, 2}];"
            "  FLINT`PolynomialDetAdjugate[IdentityMatrix[3], x, \"Products\" -> {{h}, B[\"mult\"]}] ==="
            "  FLINT`PolynomialDetAdjugate[Mh, x]]");
    TR_TRUE("Module[{B = curveBasis[2, x^3 - 2, x], h = {x - 3, 1}},"
            "  elementInverse[fieldQ[], B, h] === pmRef[elementInverse[fieldQ[], B, h]]]");
}

/* ------------------------------------------------------- weak Popov form */
static void test_weak_popov(void) {
    /* the package's reducedRows on frame bases, native against reference */
    TR_TRUE("SeedRandom[51];"
            "Module[{ok = True},"
            "  Do[Module[{Bt = curveBasisOver[F, m, G, x], rows, nat, ref},"
            "    Do["
            "      rows = Table[pmPoly[F, RandomInteger[{0, 3}]], {m}, {m}];"
            "      If[kc[F, Det[rows]] =!= 0,"
            "        nat = reducedRows[F, Bt, rows];"
            "        ref = pmRef[reducedRows[F, Bt, rows]];"
            "        ok = ok && nat === ref && DuplicateFreeQ[leadingColumn[F, Bt, #] & /@ nat]],"
            "      {6}]],"
            "   {F, {fieldQ[], fieldGF[101]}}, {mG, {{2, x^3 + 2}, {3, x^2 + 1}, {4, x^3 - 2 x}}},"
            "   {m, {mG[[1]]}}, {G, {mG[[2]]}}];"
            "  ok]");
    /* shifted degrees: leading columns distinct afterwards */
    TR_EQ("FLINT`PolynomialWeakPopovForm[{{x^2, x}, {x, 1}}, x, {0, 0}]", "{{0, 0}, {x, 1}}");
    /* det 1: (1, 0) after one step, then (x, 1) - x (1, 0) = (0, 1) */
    TR_EQ("FLINT`PolynomialWeakPopovForm[{{x^2 + 1, x}, {x, 1}}, x, {0, 0}]", "{{1, 0}, {0, 1}}");
    TR_EQ("FLINT`PolynomialWeakPopovForm[{{x, 1}, {1, x}}, x, {0, 5}, \"DegreeScale\" -> 2]",
          "{{x, 1}, {1 - x^2, 0}}");
}

/* ---------------------------------- weak Popov forms from images mod primes */
/* "Modular" -> True (ff_wpopov_modular): on a triangular input over Q and
 * Q(theta) the images follow the direct reduction's steps, so the form is the
 * same expression.  FLINT`PolynomialPrincipalRow: None exactly when no row of
 * the form has key <= deg den, otherwise that first row, reconstructed alone.
 * Inputs with large heights (the situation the kernels are for: Hermite forms
 * of ideals over number fields), seeded. */
static void test_weak_popov_modular(void) {
    TR_TRUE("Module[{ok = True},"
            " pmBig[F_] := kc[F, pmCoef[F] RandomInteger[{10^20, 10^30}]/RandomInteger[{1, 10^25}]];"
            " pmTri[F_, n_, d_] := Table[Which[i > j, 0,"
            "     i === j, kc[F, x^RandomInteger[{1, d}] + pmPoly[F, 0]],"
            "     True, kc[F, pmPoly[F, RandomInteger[{0, d}]] + pmBig[F] x^RandomInteger[{0, d}]]],"
            "   {i, n}, {j, n}];"
            " pmKeys[w_, s_] := Table[Max[Table[If[w[[i, j]] === 0, -Infinity, Exponent[w[[i, j]], x] + s[[j]]],"
            "   {j, Length[s]}]], {i, Length[w]}];"
            " Do[SeedRandom[100 + seed];"
            "   Module[{n = RandomInteger[{2, 4}], m, s, w1, w2, ks, d, pr1, pr2, i0},"
            "     m = pmTri[F, n, 3]; s = RandomInteger[{0, 3}, n];"
            "     w1 = FLINT`PolynomialWeakPopovForm[m, x, s, \"Modular\" -> True, Sequence @@ nativeOpts[F]];"
            "     w2 = FLINT`PolynomialWeakPopovForm[m, x, s, \"Modular\" -> False, Sequence @@ nativeOpts[F]];"
            "     ok = ok && ListQ[w1] && w1 === w2;"
            "     ks = pmKeys[w2, s]; d = Min[ks];"
            "     pr1 = FLINT`PolynomialPrincipalRow[m, x, s, x^d + 1, Sequence @@ nativeOpts[F]];"
            "     pr2 = FLINT`PolynomialPrincipalRow[m, x, s, x^(d - 1) + 1, Sequence @@ nativeOpts[F]];"
            "     i0 = First[FirstPosition[ks, d]];"
            "     ok = ok && pr1 === {i0, w2[[i0]]} && pr2 === None;"
            "     If[!ok, Print[\"weak Popov modular mismatch: \", F[\"Type\"], \" seed \", seed]]],"
            "   {F, {pmQ, pmNF2, pmNF3, pmNF6}}, {seed, 6}];"
            " ok]");
    /* out of scope: not triangular, GF(p), the regular row of no row */
    TR_TRUE("Head[FLINT`PolynomialPrincipalRow[{{x, 1}, {1, x}}, x, {0, 0}, x]] === FLINT`PolynomialPrincipalRow");
    TR_TRUE("Head[FLINT`PolynomialPrincipalRow[{{x, 1}, {0, x}}, x, {0, 0}, x, Modulus -> 7]] === FLINT`PolynomialPrincipalRow");
    TR_EQ("FLINT`PolynomialPrincipalRow[{{x, 1}, {0, x}}, x, {0, 0}, x]", "{1, {x, 1}}");
    TR_EQ("FLINT`PolynomialPrincipalRow[{{x^2, 1}, {0, x^2}}, x, {0, 0}, x]", "None");
    /* the least principal power: on y^2 = x (w_1 w_1 = x w_0), I = (x, y) has
     * I^2 = (x); with den x and shifts {0, 1} the element x/x^2 of I^2/x^2 is
     * regular at infinity, and N = 2 is found from images */
    TR_EQ("FLINT`PolynomialPowerPrincipalRow[{{x, 0}, {0, 1}}, x, {2, 4}, {0, 1}, x,"
          " {{{0, 1}, {1, 1}}, {{1, 1}, {0, x}}}]", "{2, {x, 0}}");
    TR_TRUE("Head[FLINT`PolynomialPowerPrincipalRow[{{x, 0}, {0, 1}}, x, {1, 4}, {0, 1}, x,"
            " {{{0, 1}, {1, 1}}, {{1, 1}, {0, x}}}]] === FLINT`PolynomialPowerPrincipalRow");   /* nmin < 2 */
    /* "Modular" is an opt-in: a non-triangular input is reduced directly */
    TR_EQ("FLINT`PolynomialWeakPopovForm[{{x^2 + 1, x}, {x, 1}}, x, {0, 0}, \"Modular\" -> True]", "{{1, 0}, {0, 1}}");
    TR_TRUE("AllTrue[{FLINT`PolynomialPrincipalRow, FLINT`PolynomialPowerPrincipalRow}, MemberQ[Attributes[#], Protected] &]");
}

/* ------------------------------------------------ division, extended gcd */
static void test_division_gcd(void) {
    TR_TRUE("SeedRandom[61];"
            "AllTrue[pmFields, Function[F, AllTrue[Range[10], Function[k,"
            "  Module[{a = pmPoly[F, 6], b = pmPoly[F, 3], qr, eg},"
            "    If[b === 0, True,"
            "      qr = FLINT`PolynomialQuotientRemainder[a, b, x, Sequence @@ nativeOpts[F]];"
            "      eg = FLINT`PolynomialExtendedGCD[a, b, x, Sequence @@ nativeOpts[F]];"
            "      kc[F, qr[[1]] b + qr[[2]]] === kc[F, a] && kDeg[F, qr[[2]], x] < kDeg[F, b, x] &&"
            "      kc[F, eg[[2, 1]] a + eg[[2, 2]] b] === eg[[1]] && kLC[F, eg[[1]], x] === 1 &&"
            "      kRem[F, a, eg[[1]], x] === 0 && kRem[F, b, eg[[1]], x] === 0 &&"
            "      If[F[\"Type\"] === \"NF\","
            "        qr === pmRef[kDivRemNF[F, a, b, x]] &&"
            "        eg[[1]] === pmRef[kExtGCDEuclid[F, a, b, x]][[1]], True]]]]]]]");
    TR_EQ("FLINT`PolynomialExtendedGCD[x^2 - 2, x - t, x, Extension -> {t, t^2 - 2}]", "{-t + x, {0, 1}}");
    TR_EQ("FLINT`PolynomialExtendedGCD[0, 0, x]", "{0, {0, 0}}");
    /* the modular gcd over Q(theta): equals the Euclidean one, including a
     * non-integral mu (theta scaled to an algebraic integer internally) */
    TR_TRUE("SeedRandom[62];"
            "AllTrue[{pmNF2, pmNF3, pmNF6, fieldNF[t, t^2 - 1/3, None], fieldNF[t, t^3 - t/4 - 1/8, None]},"
            " Function[F, AllTrue[Range[5], Function[k,"
            "  Module[{g = kMonic[F, pmPoly[F, 2] + x^3, x], a, b, r},"
            "    a = kc[F, g pmPoly[F, 3]]; b = kc[F, g pmPoly[F, 2]];"
            "    r = FLINT`PolynomialFieldGCD[a, b, x, Sequence @@ nativeOpts[F]];"
            "    r === pmRef[First[kExtGCD[F, a, b, x]]] && kRem[F, r, g, x] === 0]]]]]");
    TR_EQ("FLINT`PolynomialFieldGCD[x^2 - 2, x^2 - t x, x, Extension -> {t, t^2 - 2}]", "-t + x");
    TR_EQ("FLINT`PolynomialFieldGCD[x^2 - 1, x^2 + 2 x + 1, x, Modulus -> 7]", "1 + x");
    TR_EQ("FLINT`PolynomialFieldGCD[x^2 - 1, 0, x]", "-1 + x^2");
    TR_TRUE("Module[{qr = FLINT`PolynomialQuotientRemainder[x^3 + 1, 2 x + 1, x, Modulus -> 7]},"
            " gfMod[qr[[1]] (2 x + 1) + qr[[2]] - (x^3 + 1), 7] === 0 && Exponent[qr[[2]], x] <= 0]");
    /* t of degree >= deg mu is reduced on input */
    TR_EQ("FLINT`PolynomialQuotientRemainder[t^2 x, 1, x, Extension -> {t, t^2 - 2}]", "{2 x, 0}");
    /* rationals over GF(p): 1/2 = 4 mod 7 */
    TR_EQ("FLINT`PolynomialQuotientRemainder[x/2, 1, x, Modulus -> 7]", "{4 x, 0}");
}

/* ------------------------------------------------------------ out of scope */
static void test_out_of_scope(void) {
    TR_TRUE("Head[FLINT`PolynomialHermiteForm[{{x, 1}, {2 x, 2}}, x]] === FLINT`PolynomialHermiteForm");   /* rank 1 */
    TR_TRUE("Head[FLINT`PolynomialHermiteForm[{{x, y}, {1, x}}, x]] === FLINT`PolynomialHermiteForm");     /* symbol y */
    TR_TRUE("Head[FLINT`PolynomialHermiteForm[{{Sin[x], 1}, {1, x}}, x]] === FLINT`PolynomialHermiteForm");
    TR_TRUE("Head[FLINT`PolynomialHermiteForm[{{x, 1}, {1, x}}, x, Modulus -> 8]] === FLINT`PolynomialHermiteForm");
    TR_TRUE("Head[FLINT`PolynomialHermiteForm[{{x, 1}, {1, x}}, x, Extension -> {t, t^2 - 1}]] === FLINT`PolynomialHermiteForm");
    TR_TRUE("Head[FLINT`PolynomialHermiteForm[{{x, 1}, {1, x}}, x, Modulus -> 7, Extension -> {t, t^2 - 2}]] === FLINT`PolynomialHermiteForm");
    TR_TRUE("Head[FLINT`PolynomialHermiteForm[{{x, 1}, {1, x}}, x, \"Bogus\" -> 1]] === FLINT`PolynomialHermiteForm");
    TR_TRUE("Head[FLINT`PolynomialHermiteForm[{{x, 1}, {1}}, x]] === FLINT`PolynomialHermiteForm");          /* ragged */
    TR_TRUE("Head[FLINT`PolynomialHermiteForm[{}, x]] === FLINT`PolynomialHermiteForm");
    TR_TRUE("Head[FLINT`PolynomialHermiteForm[{{x, 1}, {1, x}}, 3]] === FLINT`PolynomialHermiteForm");
    TR_TRUE("Head[FLINT`PolynomialHermiteForm[{{1/x, 1}, {1, x}}, x]] === FLINT`PolynomialHermiteForm");
    TR_TRUE("Head[FLINT`PolynomialHermiteForm[{{x, 1}, {1, x}}, x, \"Denominator\" -> x - t,"
            " Extension -> {t, t^2 - 2}]] === FLINT`PolynomialHermiteForm");                                   /* den not over Q */
    /* a constant of K is a unit of K[x]: M/(t x) is M/x */
    TR_EQ("FLINT`PolynomialHermiteForm[{{x, 1}, {1, x}}, x, \"Denominator\" -> t x, Extension -> {t, t^2 - 2}]",
          "{{{1, x}, {0, -1 + x^2}}, x}");
    TR_TRUE("Head[FLINT`PolynomialDetAdjugate[{{x, 1}}, x]] === FLINT`PolynomialDetAdjugate");               /* not square */
    TR_TRUE("Head[FLINT`PolynomialQuotientRemainder[x, 0, x]] === FLINT`PolynomialQuotientRemainder");
    TR_TRUE("Head[FLINT`PolynomialQuotientRemainder[x/2, 1, x, Modulus -> 2]] === FLINT`PolynomialQuotientRemainder");
    TR_TRUE("Head[FLINT`PolynomialExtendedGCD[x, 1.5, x]] === FLINT`PolynomialExtendedGCD");
    TR_TRUE("MemberQ[Attributes[FLINT`PolynomialHermiteForm], Protected]");
    TR_TRUE("AllTrue[{FLINT`PolynomialDetAdjugate, FLINT`PolynomialWeakPopovForm, FLINT`PolynomialQuotientRemainder,"
            " FLINT`PolynomialExtendedGCD, FLINT`PolynomialFieldGCD}, MemberQ[Attributes[#], Protected] &]");
    /* the general-curve record kernels */
    TR_TRUE("Head[FLINT`PolynomialStructureConstants[{{1, 0}, {0, 1}}, {{1, 0}, {0, 1}}, {-x, 0, x}, 1, x]] ==="
            " FLINT`PolynomialStructureConstants");                               /* g not monic in y */
    TR_TRUE("Head[FLINT`PolynomialStructureConstants[{{1, 0}, {0, 1}}, {{1, 0}, {0, 1}}, {-x, 0}, 1, x]] ==="
            " FLINT`PolynomialStructureConstants");                               /* gl too short */
    TR_TRUE("Head[FLINT`PolynomialStructureConstants[{{x, 0}, {0, 1}}, {{1, 0}, {0, 1}}, {-x, 0, 1}, x, x]] ==="
            " FLINT`PolynomialStructureConstants");                     /* (y/x)^2 = 1/x: not integral */
    TR_EQ("FLINT`PolynomialStructureConstants[{{1, 0}, {0, 1}}, {{1, 0}, {0, 1}}, {-x^3 - 1, 0, 1}, 1, x]",
          "{{{1, 0}, {0, 1}}, {{0, 1}, {1 + x^3, 0}}}");                          /* y^2 = x^3 + 1 */
    TR_TRUE("Head[FLINT`PolynomialReducedCoordinates[{{1, x}, {1, x}}, {0, 0}, {{1, x}}, x]] ==="
            " FLINT`PolynomialReducedCoordinates");                               /* not reduced */
    TR_TRUE("Head[FLINT`PolynomialReducedCoordinates[{{x, 0}, {0, x}}, {0, 0}, {{1, 0}}, x]] ==="
            " FLINT`PolynomialReducedCoordinates");                               /* not in the module */
    TR_EQ("FLINT`PolynomialReducedCoordinates[{{x, 1}, {0, x}}, {0, 0}, {{x^2, 2 x}, {0, 0}}, x]",
          "{{x, 1}, {0, 0}}");
    /* large word-size prime */
    TR_EQ("FLINT`PolynomialHermiteForm[{{x, 1}, {1, x}}, x, Modulus -> 2305843009213693951]",
          "{{1, x}, {0, 2305843009213693950 + x^2}}");
}

#include <time.h>
/* per-section wall time on stderr, to keep the suite on the push tier */
#define PM_TIMED(fn) do { clock_t c0 = clock(); fn(); \
    fprintf(stderr, "  %-26s %6.2f s\n", #fn, (double)(clock() - c0) / CLOCKS_PER_SEC); } while (0)

/* GF(p^f) = GF(p)[t]/(mu): Modulus -> p with Extension -> {t, mu} (fq_nmod).
 * Each result is checked against the package's own routines over fieldGFq
 * with the kernels off (tragerOption["NativeGFq"] -> False), and by its
 * defining identities. */
static void test_finite_field_extension(void) {
    char* s = tr_eval(
        "pmF = fieldGFq[7, s, s^2 + 1]; pmO = Sequence[Modulus -> 7, Extension -> {s, s^2 + 1}];"
        "pmRows = {{x + s, 1, 0}, {x^2, s x, 3}, {s, x^3 + 2 s, x + 1}, {1, 2, s}};"
        "pmRef[e_] := Block[{}, tragerOption[\"NativeGFq\"] = False;"
        "  With[{r = ReleaseHold[e]}, tragerOption[\"NativeGFq\"] = True; r]];"
        "True");
    free(s);
    /* Hermite form: the package's hnf over GF(49) */
    TR_TRUE("FLINT`PolynomialHermiteForm[pmRows, x, pmO] === pmRef[Hold[hnf[pmF, pmRows, x]]]");
    /* modulo a determinant multiple, and with a denominator over GF(7) */
    TR_TRUE("With[{D = kc[pmF, Det[pmRows[[;; 3]]]]}, FLINT`PolynomialHermiteForm[pmRows[[;; 3]], x, "
            "\"DeterminantMultiple\" -> D, pmO] === pmRef[Hold[hnfModDet[pmF, pmRows[[;; 3]], x, D]]]]");
    TR_TRUE("MatchQ[FLINT`PolynomialHermiteForm[{{x^2 + 1, 0}, {0, x^2 + 1}}, x, \"Denominator\" -> x^2 + 1, pmO], "
            "{{{1, 0}, {0, 1}}, 1}]");
    /* det and adjugate: adj M . M = det I */
    TR_TRUE("Module[{r = FLINT`PolynomialDetAdjugate[pmRows[[;; 3]], x, pmO]},"
            " Map[kc[pmF, #] &, r[[2]] . pmRows[[;; 3]], {2}] === kc[pmF, r[[1]]] IdentityMatrix[3] &&"
            " r === pmRef[Hold[polyDetAdjugate[pmF, pmRows[[;; 3]], x]]]]");
    /* division, extended gcd, gcd */
    TR_TRUE("Module[{qr = FLINT`PolynomialQuotientRemainder[x^5 + s x + 1, x^2 + s x + 3, x, pmO]},"
            " kc[pmF, qr[[1]] (x^2 + s x + 3) + qr[[2]]] === kc[pmF, x^5 + s x + 1] && Exponent[qr[[2]], x] < 2]");
    TR_TRUE("Module[{g = FLINT`PolynomialExtendedGCD[x^3 + s x + 1, x^2 + s, x, pmO]},"
            " kc[pmF, g[[2, 1]] (x^3 + s x + 1) + g[[2, 2]] (x^2 + s)] === g[[1]]]");
    TR_TRUE("FLINT`PolynomialFieldGCD[Expand[(x + s) (x^2 + 3)], Expand[(x + s) (x + 2 s)], x, pmO] === x + s");
    /* weak Popov form: the package's reducedRows over the frame shifts */
    TR_TRUE("Module[{w = FLINT`PolynomialWeakPopovForm[pmRows[[;; 3]], x, {0, 1, 2}, \"DegreeScale\" -> 1, pmO]},"
            " ListQ[w] && Length[w] === 3 && hnf[pmF, w, x] === hnf[pmF, pmRows[[;; 3]], x]]");
    /* out of scope: mu reducible mod p (s^2 + 1 = (s - 2)(s + 2) mod 5), a
     * denominator divisible by p */
    TR_TRUE("Head[FLINT`PolynomialHermiteForm[pmRows, x, Modulus -> 5, Extension -> {s, s^2 + 1}]] === FLINT`PolynomialHermiteForm");
    TR_TRUE("Head[FLINT`PolynomialHermiteForm[{{x/7, 1}, {0, x}}, x, pmO]] === FLINT`PolynomialHermiteForm");
}

/* FLINT`FiniteFieldReduce (src/poly/flint_ffreduce.c): the scalar reduction
 * over GF(p) and GF(p^f) behind the package's kc and gfModQ.  Checked against
 * the package's reference (gfModQRef; PolynomialRemainder modulo mu) on seeded
 * random multivariate polynomials with rational coefficients (denominators
 * prime to every test modulus), against kc with
 * tragerOption["NativeScalars"] = False, and on the out-of-scope contract. */
static void test_finite_field_reduce(void) {
    char* s = tr_eval(
        "SeedRandom[4711];"
        "ffrPoly[d_] := Sum[RandomInteger[{-40, 40}]/RandomChoice[{1, 11, 13, 17}] x^i y^j s^k,"
        "  {i, 0, d}, {j, 0, 2}, {k, 0, 3}];"
        "ffrRefQ[e_, p_] := gfModQRef[e, p];"
        "ffrRefX[e_, p_, mu_] := gfModQRef[PolynomialRemainder[gfModQRef[e, p], mu, s], p];"
        "ffrMu = {{7, s^2 + 1}, {5, s^2 + 2}, {101, s^3 + s + 1}, {2, s^2 + s + 1}, {3, s^4 + s + 2}};"
        "True");
    free(s);
    /* GF(p): agreement with the reference on random data, several primes */
    TR_TRUE("AllTrue[Flatten[Table[{p, ffrPoly[RandomInteger[{0, 4}]]}, {p, {2, 3, 7, 101, 1000003}}, {5}], 1],"
            " FLINT`FiniteFieldReduce[#[[2]], Modulus -> #[[1]]] === ffrRefQ[#[[2]], #[[1]]] &]");
    /* GF(p^f): agreement, including products that raise the t-degree */
    TR_TRUE("AllTrue[Flatten[Table[{pm, Expand[ffrPoly[2] ffrPoly[1]]}, {pm, ffrMu}, {4}], 1],"
            " FLINT`FiniteFieldReduce[#[[2]], Modulus -> #[[1, 1]], Extension -> {s, #[[1, 2]]}] ==="
            "   ffrRefX[#[[2]], #[[1, 1]], #[[1, 2]]] &]");
    /* unexpanded input: powers and products are expanded first */
    TR_TRUE("FLINT`FiniteFieldReduce[(s x + 3/2)^5 (y - s)^2, Modulus -> 7, Extension -> {s, s^2 + 1}] ==="
            " ffrRefX[(s x + 3/2)^5 (y - s)^2, 7, s^2 + 1]");
    /* a non-monic mu: the remainder modulo mu / lc */
    TR_TRUE("FLINT`FiniteFieldReduce[x + s^3, Modulus -> 5, Extension -> {s, 2 s^2 + 1}] === 2 s + x");
    /* atoms */
    TR_TRUE("FLINT`FiniteFieldReduce[-12, Modulus -> 7] === 2 && FLINT`FiniteFieldReduce[3/4, Modulus -> 7] === 6 &&"
            " FLINT`FiniteFieldReduce[x - x, Modulus -> 5] === 0 &&"
            " FLINT`FiniteFieldReduce[10^30 + 1, Modulus -> 101] === Mod[10^30 + 1, 101]");
    /* out of scope: unevaluated */
    TR_TRUE("Head[FLINT`FiniteFieldReduce[1/7, Modulus -> 7]] === FLINT`FiniteFieldReduce");
    TR_TRUE("Head[FLINT`FiniteFieldReduce[x/7 + 1, Modulus -> 7]] === FLINT`FiniteFieldReduce");
    TR_TRUE("Head[FLINT`FiniteFieldReduce[Sqrt[2] x, Modulus -> 7]] === FLINT`FiniteFieldReduce");
    TR_TRUE("Head[FLINT`FiniteFieldReduce[I x, Modulus -> 5]] === FLINT`FiniteFieldReduce");
    TR_TRUE("Head[FLINT`FiniteFieldReduce[1/x, Modulus -> 5]] === FLINT`FiniteFieldReduce");
    TR_TRUE("Head[FLINT`FiniteFieldReduce[x, Modulus -> 8]] === FLINT`FiniteFieldReduce");
    TR_TRUE("Head[FLINT`FiniteFieldReduce[x, Modulus -> 7, Extension -> {s, x + s}]] === FLINT`FiniteFieldReduce");
    TR_TRUE("Head[FLINT`FiniteFieldReduce[x, Modulus -> 7, Extension -> {s, 7 s^2 + 1}]] === FLINT`FiniteFieldReduce");
    TR_TRUE("Head[FLINT`FiniteFieldReduce[x, Modulus -> 7, Extension -> {s, 3}]] === FLINT`FiniteFieldReduce");
    /* the package's kc: native and reference agree over GF(p) and GF(p^f) */
    TR_TRUE("Module[{F = fieldGFq[7, s, s^2 + 1], G = fieldGF[101], es, a, b},"
            " es = Table[Expand[ffrPoly[2] (x + s)], {6}];"
            " a = {kc[F, #] & /@ es, kc[G, # /. s -> 3] & /@ es};"
            " tragerOption[\"NativeScalars\"] = False;"
            " b = {kc[F, #] & /@ es, kc[G, # /. s -> 3] & /@ es};"
            " tragerOption[\"NativeScalars\"] = True; a === b]");
}

int main(void) {
    tr_init();
    setup();
    PM_TIMED(test_hermite_random);
    PM_TIMED(test_hermite_moddet);
    PM_TIMED(test_hermite_denominator);
    PM_TIMED(test_hermite_products);
    PM_TIMED(test_det_adjugate);
    PM_TIMED(test_weak_popov);
    PM_TIMED(test_weak_popov_modular);
    PM_TIMED(test_division_gcd);
    PM_TIMED(test_out_of_scope);
    PM_TIMED(test_finite_field_extension);
    PM_TIMED(test_finite_field_reduce);
    printf("flint_polymat: %d assertions passed\n", tr_assertions);
    return 0;
}
