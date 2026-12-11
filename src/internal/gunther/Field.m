(* ========================================================================== *)
(* gunther/Field.m -- univariate polynomial arithmetic over the coefficient    *)
(* fields of GeneralisedGunther.                                               *)
(*                                                                            *)
(* Read INTO GeneralisedGunther`Private` by GeneralisedGunther.m.  gunther.py   *)
(* works with sympy Poly objects over QQ, QQ(a, b, ...), number fields and      *)
(* GF(p); here a field is an Association and a polynomial is an ordinary       *)
(* expression in the variable x with coefficients in that field:               *)
(*                                                                            *)
(*   fQ[]           Q                                                         *)
(*   fP[params]     Q(params): coefficients are rational functions of the       *)
(*                  parameter symbols (Together-normal)                        *)
(*   fNF[t, mu]     Q[t]/(mu(t)), mu monic irreducible over Q: coefficients are *)
(*                  polynomials in the symbol t of degree < deg mu              *)
(*   fFF[p]         GF(p): integer coefficients in {0, ..., p - 1}             *)
(*                                                                            *)
(* Every operation goes to the FLINT kernels where they apply                  *)
(* (FLINT`PolynomialQuotientRemainder / PolynomialFieldGCD /                    *)
(* PolynomialExtendedGCD with Modulus -> p or Extension -> {t, mu},             *)
(* FLINT`Resultant, FLINT`FiniteFieldReduce): one call per operation, no        *)
(* coefficient swell over the number field, no generic Together.  Over          *)
(* Q(params) the generic multivariate routines are used, the parameters being   *)
(* treated as further variables and the answer made monic in x (Gauss's lemma). *)
(* A FLINT call that comes back unevaluated falls back to the generic route.   *)
(* ========================================================================== *)

fQ[] := <|"kind" -> "Q"|>;
fP[ps_List] := <|"kind" -> "P", "params" -> ps|>;
fNF[t_Symbol, mu_] := <|"kind" -> "NF", "t" -> t, "mu" -> Expand[mu]|>;
fFF[p_Integer] := <|"kind" -> "FF", "p" -> p|>;

kind[K_] := K["kind"];
charZeroQ[K_] := kind[K] =!= "FF";
fOpts[K_] := Switch[kind[K], "NF", {Extension -> {K["t"], K["mu"]}}, "FF", {Modulus -> K["p"]}, _, {}];
flintQ[K_] := kind[K] =!= "P";

(* ---- scalars ------------------------------------------------------------- *)
(* kc: canonical form of a polynomial (in x and the field symbols) over K. *)
kc[K_, e_] := Switch[kind[K],
  "Q", Expand[e],
  "P", With[{t = Together[e]}, If[FreeQ[t, xVar[]], t, Collect[Expand[Numerator[t]], xVar[], Together]/Denominator[t]]],
  "NF", nfReduce[K, e],
  "FF", ffReduce[K["p"], e]];

(* the polynomial variable of the current computation (set by the driver) *)
xVar[] := $gx;

nfReduce[K_, e_] := Module[{t = K["t"], mu = K["mu"], r = Together[e], num, den},
  num = Numerator[r]; den = Denominator[r];
  If[!FreeQ[den, t], num = num kInv[K, den]; den = 1];
  If[!PolynomialQ[num, t], gInternal["nfReduce: not a polynomial in the generator"]];
  Expand[PolynomialRemainder[Expand[num], mu, t]/den]];

ffReduce[p_, e_] := Module[{r},
  If[MatchQ[e, _Integer], Return[Mod[e, p]]];
  If[MatchQ[e, _Rational],
    If[Mod[Denominator[e], p] == 0, Throw[gBadPrime[], "GuntherBadPrime"]];
    Return[Mod[Numerator[e] PowerMod[Denominator[e], -1, p], p]]];
  If[!FreeQ[e, Rational[_, d_] /; Mod[d, p] == 0], Throw[gBadPrime[], "GuntherBadPrime"]];
  r = FLINT`FiniteFieldReduce[e, Modulus -> p];
  If[Head[r] === FLINT`FiniteFieldReduce, r = PolynomialMod[Expand[e], p]];
  r];

kInv[K_, c_] := Switch[kind[K],
  "Q", 1/c,
  "P", Together[1/c],
  "FF", With[{cc = ffReduce[K["p"], c]},
    If[cc === 0, Throw[gBadPrime[], "GuntherBadPrime"]]; PowerMod[cc, -1, K["p"]]],
  "NF", Module[{t = K["t"], r},
    If[FreeQ[c, t], Return[1/c]];
    r = FLINT`PolynomialExtendedGCD[c, K["mu"], t];
    If[Head[r] === FLINT`PolynomialExtendedGCD, r = PolynomialExtendedGCD[c, K["mu"], t]];
    If[r[[1]] =!= 1, gInternal["kInv: zero divisor in the number field"]];
    Expand[r[[2, 1]]]]];

kZeroQ[K_, c_] := kc[K, c] === 0;

(* c^e for an integer e (negative: the inverse) *)
kPow[K_, c_, e_Integer] := If[e >= 0, kc[K, c^e], kc[K, kInv[K, c]^(-e)]];

(* ---- polynomials ---------------------------------------------------------- *)
pDeg[a_] := If[a === 0, -Infinity, Exponent[a, xVar[]]];
pLC[a_] := If[a === 0, 0, Coefficient[a, xVar[], Exponent[a, xVar[]]]];
pConstQ[a_] := FreeQ[a, xVar[]];
pMonic[K_, a_] := If[a === 0, 0, kc[K, a kInv[K, pLC[a]]]];

(* {q, r}, a = q b + r *)
pQR[K_, a_, b_] := Module[{x = xVar[], r},
  If[pConstQ[b], Return[{kc[K, a kInv[K, b]], 0}]];
  If[flintQ[K],
    r = FLINT`PolynomialQuotientRemainder[a, b, x, Sequence @@ fOpts[K]];
    If[Head[r] =!= FLINT`PolynomialQuotientRemainder, Return[r]]];
  pQRSchool[K, kc[K, a], kc[K, b]]];

(* schoolbook division, the fallback (and the route over Q(params)) *)
pQRSchool[K_, a0_, b_] := Module[{x = xVar[], a = a0, q = 0, db = pDeg[b], lb, c, k},
  lb = kInv[K, pLC[b]];
  While[a =!= 0 && pDeg[a] >= db,
    k = pDeg[a] - db;
    c = kc[K, pLC[a] lb];
    q = q + c x^k;
    a = kc[K, a - c x^k b]];
  {kc[K, q], a}];

pRem[K_, a_, b_] := pQR[K, a, b][[2]];
pQuo[K_, a_, b_] := pQR[K, a, b][[1]];
pMulMod[K_, a_, b_, M_] := pRem[K, kc[K, a b], M];

(* monic gcd *)
pGCD[K_, a_, b_] := Module[{x = xVar[], r},
  Which[a === 0, Return[pMonic[K, b]], b === 0, Return[pMonic[K, a]]];
  If[pConstQ[a] || pConstQ[b], Return[1]];
  If[flintQ[K],
    r = FLINT`PolynomialFieldGCD[a, b, x, Sequence @@ fOpts[K]];
    If[Head[r] =!= FLINT`PolynomialFieldGCD, Return[r]]];
  If[kind[K] === "P",
    r = PolynomialGCD[Numerator[Together[a]], Numerator[Together[b]]];
    Return[If[pConstQ[r], 1, pMonic[K, r]]]];
  pXGCDSchool[K, a, b][[1]]];

(* {g, {s, t}}, g monic, s a + t b = g *)
pXGCD[K_, a_, b_] := Module[{x = xVar[], r},
  If[flintQ[K],
    r = FLINT`PolynomialExtendedGCD[a, b, x, Sequence @@ fOpts[K]];
    If[Head[r] =!= FLINT`PolynomialExtendedGCD, Return[r]]];
  pXGCDSchool[K, kc[K, a], kc[K, b]]];

pXGCDSchool[K_, a_, b_] := Module[{r0 = a, r1 = b, s0 = 1, s1 = 0, t0 = 0, t1 = 1, q, rr, l},
  While[r1 =!= 0,
    {q, rr} = pQR[K, r0, r1];
    {r0, r1} = {r1, rr};
    {s0, s1} = {s1, kc[K, s0 - q s1]};
    {t0, t1} = {t1, kc[K, t0 - q t1]}];
  If[r0 === 0, Return[{0, {0, 0}}]];
  l = kInv[K, pLC[r0]];
  {kc[K, l r0], {kc[K, l s0], kc[K, l t0]}}];

(* a^(-1) mod M, or $Failed when gcd(a, M) is not 1 *)
pInvMod[K_, a_, M_] := Module[{r},
  If[pConstQ[M], Return[0]];
  r = pXGCD[K, pRem[K, a, M], M];
  If[r[[1]] =!= 1, $Failed, pRem[K, r[[2, 1]], M]]];

pInvModOrFail[K_, a_, M_] := With[{r = pInvMod[K, a, M]},
  If[r === $Failed, Throw[gNoInverse[], "GuntherNoInverse"], r]];

(* a^e mod M, e an integer (negative: the inverse) *)
pPowMod[K_, a_, e_Integer, M_] := Module[{b, res = 1, k = Abs[e]},
  b = If[e < 0, pInvModOrFail[K, a, M], pRem[K, a, M]];
  While[k > 0,
    If[OddQ[k], res = pMulMod[K, res, b, M]];
    k = Quotient[k, 2];
    If[k > 0, b = pMulMod[K, b, b, M]]];
  pRem[K, res, M]];

pDiff[K_, a_] := kc[K, D[a, xVar[]]];

(* lcm and exact quotient *)
pLCM[K_, a_, b_] := pMonic[K, pQuo[K, kc[K, a b], pGCD[K, a, b]]];

(* squarefree factorisation (Yun), characteristic 0: {c, {{f1, 1}, {f2, 2}, ...}}, fi monic *)
pSqfList[K_, a0_] := Module[{a = kc[K, a0], c, b, cc, dd, out = {}, i = 1, g, ad},
  If[pConstQ[a], Return[{a, {}}]];
  c = pLC[a]; a = pMonic[K, a];
  ad = pDiff[K, a];
  g = pGCD[K, a, ad];
  b = pQuo[K, a, g];
  cc = pQuo[K, ad, g];
  dd = kc[K, cc - pDiff[K, b]];
  While[!pConstQ[b],
    g = pGCD[K, b, dd];
    If[!pConstQ[g], AppendTo[out, {g, i}]];
    b = pQuo[K, b, g];
    cc = pQuo[K, dd, g];
    dd = kc[K, cc - pDiff[K, b]];
    i++];
  {c, out}];

pSquarefreeQ[K_, a_] := pConstQ[pGCD[K, a, pDiff[K, a]]];

(* ---- factorisation into monic irreducibles: {{f1, e1}, ...} --------------- *)
pFactorList[K_, a_] := Module[{x = xVar[], fl},
  If[pConstQ[a], Return[{}]];
  Switch[kind[K],
    "Q" | "P",
      fl = FactorList[Numerator[Together[a]]];
      {pMonic[K, #[[1]]], #[[2]]} & /@ Select[fl, !FreeQ[#[[1]], x] &],
    "FF",
      fl = FactorList[a, Modulus -> K["p"]];
      {pMonic[K, #[[1]]], #[[2]]} & /@ Select[fl, !FreeQ[#[[1]], x] &],
    "NF",
      Join @@ (Function[sf, {#, sf[[2]]} & /@ nfFactorSqf[K, sf[[1]]]] /@ pSqfList[K, a][[2]])]];

(* Trager's algorithm: the irreducible factors over Q[t]/(mu) of a squarefree  *)
(* a, from the factorisation over Q of its norm Res_t(mu, a(x - s t)) for the   *)
(* least shift s that makes the norm squarefree.                                *)
nfFactorSqf[K_, a_] := Module[{x = xVar[], t = K["t"], mu = K["mu"], s, nrm, fl, out = {}, g, rest},
  If[pDeg[a] == 1, Return[{pMonic[K, a]}]];
  If[FreeQ[a, t], (* defined over Q: factor over Q, then each factor over K *)
    Return[Join @@ (nfFactorSqfQ[K, #[[1]]] & /@ Select[FactorList[a], !FreeQ[#[[1]], x] &])]];
  s = 0;
  While[True,
    nrm = resultantQ[mu, Expand[a /. x -> x - s t], t];
    If[pSquarefreeQ[fQ[], nrm], Break[]];
    s++;
    If[s > 50, gInternal["nfFactor: no squarefree norm"]]];
  fl = Select[FactorList[nrm], !FreeQ[#[[1]], x] &];
  rest = a;
  Do[g = pGCD[K, rest, kc[K, Expand[fq[[1]] /. x -> x + s t]]];
     If[!pConstQ[g], AppendTo[out, g]; rest = pQuo[K, rest, g]],
     {fq, fl}];
  out];

nfFactorSqfQ[K_, a_] := Module[{x = xVar[], t = K["t"], mu = K["mu"], s, nrm, fl, out = {}, g, rest = a},
  If[pDeg[a] == 1, Return[{pMonic[K, a]}]];
  (* a over Q, squarefree: a(x - s t) has norm a(x)-related; shift to separate *)
  s = 1;
  While[True,
    nrm = resultantQ[mu, Expand[a /. x -> x - s t], t];
    If[pSquarefreeQ[fQ[], nrm], Break[]];
    s++;
    If[s > 50, gInternal["nfFactor: no squarefree norm"]]];
  fl = Select[FactorList[nrm], !FreeQ[#[[1]], x] &];
  Do[g = pGCD[K, rest, kc[K, Expand[fq[[1]] /. x -> x + s t]]];
     If[!pConstQ[g], AppendTo[out, g]; rest = pQuo[K, rest, g]],
     {fq, fl}];
  out];

(* resultant over Q (FLINT, else the generic routine) *)
resultantQ[a_, b_, v_] := With[{r = FLINT`Resultant[a, b, v]},
  If[Head[r] === FLINT`Resultant, Resultant[a, b, v], r]];

(* ---- the trace from Q[t]/(mu)(x) down to Q(x) ----------------------------- *)
(* power sums s_0 .. s_(k-1) of the roots of mu (Newton's identities) *)
powerSums[mu_, t_] := Module[{c = Reverse[CoefficientList[mu, t]], k, s},
  k = Length[c] - 1;
  s = ConstantArray[0, 2 k];
  s[[1]] = k;  (* s_0 *)
  Do[s[[j + 1]] = -(j c[[j + 1]] + Sum[c[[i + 1]] s[[j - i + 1]], {i, 1, j - 1}]),
     {j, 1, k - 1}];
  Take[s, k]];

(* Tr(a), a a polynomial in x (and t) reduced mod mu *)
traceNF[K_, a_] := Module[{t = K["t"], ps = powerSums[K["mu"], K["t"]], cl},
  cl = CoefficientList[a, t];
  Expand[Sum[cl[[i]] ps[[i]], {i, Length[cl]}]]];

(* Tr(num/den) as a rational function over Q, num, den polynomials over K *)
traceRatNF[K_, num_, den_] := Module[{t = K["t"], nrm, cof},
  If[FreeQ[den, t], Return[Together[traceNF[K, kc[K, num]]/den]]];
  nrm = resultantQ[K["mu"], den, t];
  cof = pQuo[K, nrm, den];
  Together[traceNF[K, pMulMod0[K, num, cof]]/nrm]];
pMulMod0[K_, a_, b_] := kc[K, a b];
