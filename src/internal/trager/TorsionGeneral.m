(* ::Package:: *)

(* ========================================================================== *)
(* TorsionGeneral.m -- the torsion decision on a GENERAL curve (Trager plan   *)
(*                     P7b): is some multiple N delta of a residue divisor    *)
(*                     principal?  [T] Ch 6 Sec 2-3, with the class group of  *)
(*                     the reduced curve from its zeta function.              *)
(*                                                                            *)
(* Reduction.  At a prime p of good reduction the divisor class group maps    *)
(* homomorphically to Jac(C_p)(GF(p)), injectively on classes of order prime  *)
(* to p ([T] Theorem p.67).  So with two good primes p < q and o_p, o_q the   *)
(* orders of the reduced class: if the prime-to-pq parts of o_p and o_q       *)
(* differ, delta has infinite order (NonElementary); otherwise the only        *)
(* possible order is N = n0 p^v_p(o_q) q^v_q(o_p), and one exact principality *)
(* test of N delta over Q decides (TorsionModP.m, the radical analogue).     *)
(*                                                                            *)
(* Good prime (Trager pp.66-69; Schultz 2015 Sec 6; docs/notes): p > n; the   *)
(* coefficients of the remainder and the residue data have denominators prime *)
(* to p; the residue polynomial stays squarefree with no zero root; the      *)
(* residue field has a prime of degree 1 over p (rho); the reduced curve has  *)
(* the SAME genus and stays absolutely irreducible (its GF(p) record,         *)
(* IntegralBasis Modulus -> p); every reduced residue divisor has the degree  *)
(* of its characteristic-0 counterpart.                                       *)
(*                                                                            *)
(* Frame mod p.  The curve g(z, Y) of the general record is re-shifted over   *)
(* GF(p): z = b + 1/u with g(b, Y) irreducible of degree n mod p, so that     *)
(* u = infinity is ONE inert place P of degree n, where the record's basis is *)
(* normal and ord_P is read off degrees (Jacobian.m, placeOrder for general   *)
(* records).  Every degree-0 class is then [A - s P] with A >= 0 finite of    *)
(* degree s n (Hess 2002 Def 8.1 with the reduction divisor P), zero iff s =  *)
(* 0: jacReduce / jacAdd / jacMultiple of Jacobian.m run unchanged.  P has    *)
(* degree n > 1 in general, so the reduced form is not unique (no BSGS keys); *)
(* the order comes from the class number instead.                             *)
(*                                                                            *)
(* Class number.  h = #Jac(C_p)(GF(p)) = L(1), L the numerator of the zeta    *)
(* function, from the counts N_1..N_g of places of degree 1 over GF(p^k)      *)
(* (c["PlaceCounts", g, Modulus -> p], src/alg_curves/ac_zeta.c) by Newton's  *)
(* identities.  The order of a class divides h: strip each prime of h while   *)
(* the class stays annihilated -- O(log h) class operations, no search.       *)
(* ========================================================================== *)

generalClassNumber::usage = "generalClassNumber[g, y, z, p, genus] is the order of the degree-0 divisor class group of the curve g(z, y) = 0 reduced mod p, h = L(1) with L the L-polynomial of its zeta function (from the place counts over GF(p^k), k <= genus), or None when the counts are not available. Hasse-Weil bounds are asserted.";
generalClassNumber[g_, y_Symbol, z_Symbol, p_Integer, genus_Integer] := Module[{Nk, s, a, h},
  If[genus === 0, Return[1, Module]];
  If[p^genus > 4*10^7, Return[None, Module]];
  Nk = Quiet[AlgebraicCurve[g, {z, y}]["PlaceCounts", genus, Modulus -> p]];
  If[!VectorQ[Nk, IntegerQ], Return[None, Module]];
  (* log L(T) = Sum_k (N_k - 1 - p^k) T^k / k; a_(2g-k) = p^(g-k) a_k *)
  s = Table[Nk[[k]] - 1 - p^k, {k, genus}];
  a = ConstantArray[0, 2 genus + 1]; a[[1]] = 1;
  Do[a[[k + 1]] = Sum[s[[i]] a[[k - i + 1]], {i, 1, k}]/k, {k, 1, genus}];
  Do[a[[genus + i + 1]] = p^i a[[genus - i + 1]], {i, 1, genus}];
  If[!AllTrue[a, IntegerQ], throwInternal["generalClassNumberNonIntegral", <|"p" -> p, "N" -> Nk|>]];
  h = Total[a];
  If[!((Sqrt[p] - 1)^(2 genus) <= h <= (Sqrt[p] + 1)^(2 genus)),
    throwInternal["generalClassNumberHasseWeil", <|"p" -> p, "h" -> h, "N" -> Nk|>]];
  h];

residueRhoModP::usage = "residueRhoModP[K, p] is the image rho in GF(p) of the generator of the residue field K at a prime of degree 1 over p (Null over Q), or None when K has no such prime (or p divides the discriminant of its minimal polynomial). The choice is compatible with the images gfMod gives the literal I and radical constants, as goodPrime requires.";
residueRhoModP[K_Association, p_Integer] := Module[{lin, rhos},
  If[K["Type"] =!= "NF", Return[Null, Module]];
  If[!denominatorsPrimeToQ[K["mu"], p] || !nonzeroModQ[Discriminant[K["mu"], K["t"]], p], Return[None, Module]];
  lin = Select[FactorList[gfMod[K["mu"], p], Modulus -> p], Exponent[#[[1]], K["t"]] === 1 &];
  If[lin === {}, Return[None, Module]];
  rhos = gfMod[-Coefficient[#[[1]], K["t"], 0] PowerMod[Coefficient[#[[1]], K["t"], 1], -1, p], p] & /@ lin;
  If[KeyExistsQ[K, "I"], rhos = Select[rhos, gfMod[K["I"] /. K["t"] -> #, p] === gfImageI[p] &]];
  If[KeyExistsQ[K, "consts"],
    rhos = Select[rhos, Function[r0, AllTrue[K["consts"],
      gfMod[#[[2]] /. K["t"] -> r0, p] === gfConstImage[#[[1]], p] &]]]];
  If[rhos === {}, None, First[rhos]]];

generalFrameModP::usage = "generalFrameModP[B, Dn, p] re-shifts the curve of the general record B (variables B[\"x\"] = z, B[\"y\"]) over GF(p): z = b + 1/u with b in GF(p) such that Dn(b) != 0 and g(b, y) is irreducible of degree n mod p (u = infinity one inert place), y = V/u^k. Returns <|\"Bp\" -> the general record over fieldGF[p] (variables u, V), \"b\", \"k\", \"u\", \"V\"|>, or None when no such b exists (or the record cannot be built: a bad prime).";
generalFrameModP[B_Association, Dn_, p_Integer] := Module[
  {g = B["g"], y = B["y"], z = B["x"], m = B["m"], gp, b, k, u = Unique["u"], V = Unique["V"], gu, Bp},
  gp = gfMod[g, p];
  If[Exponent[gp, y] =!= m, Return[None, Module]];
  b = SelectFirst[Range[0, p - 1],
    Function[b0, gfMod[Dn /. z -> b0, p] =!= 0 &&
      With[{fl = Select[FactorList[gfMod[gp /. z -> b0, p], Modulus -> p], !FreeQ[#[[1]], y] &]},
        Length[fl] === 1 && fl[[1, 2]] === 1 && Exponent[fl[[1, 1]], y] === m]], None];
  If[b === None, Return[None, Module]];
  (* y regular over u = infinity (z = b) after y = V/u^k: deg_z of the
     coefficient of y^j at most k (m - j) *)
  k = Max[0, Max[Table[Ceiling[Exponent[Coefficient[gp, y, j], z]/(m - j)], {j, 0, m - 1}]]];
  gu = gfMod[Expand[Together[u^(m k) (gp /. {z -> b + 1/u, y -> V/u^k})]], p];
  Bp = catchTrager[generalCurve[gu, V, u, k, fieldGF[p]]];
  If[tragerFailQ[Bp], Return[None, Module]];
  <|"Bp" -> Bp, "b" -> b, "k" -> k, "u" -> u, "V" -> V|>];

generalModPData::usage = "generalModPData[ctx, p] reduces the residue-divisor data ctx of generalLogPart (keys \"B\", \"r\", \"Dn\", \"K\", \"roots\", \"R\", \"Z\", \"degs\", \"coeffs\") at the prime p: <|\"p\", \"F\" -> fieldGF[p], \"Bp\", \"deltas\" -> the residue divisors over GF(p) in the re-shifted frame, \"h\" -> the class number|>, or None when p is not a good prime.";
generalModPData[ctx_Association, p_Integer] := Module[
  {B = ctx["B"], m, rho, alphas, polys, fr, Fp = fieldGF[p], Bp, u, V, z, Y, rexpr, ru, el, dens, Dnp, Gp, nrm, disc, Z = ctx["Z"],
   deltas, h, R = ctx["R"]},
  m = B["m"]; z = B["x"]; Y = B["y"];
  If[p <= m, Return[None, Module]];
  (* the residue data *)
  If[!denominatorsPrimeToQ[{ctx["r"], R}, p], Return[None, Module]];
  If[R =!= 1 && (!nonzeroModQ[Discriminant[R, Z], p] || !nonzeroModQ[R /. Z -> 0, p] ||
                 !nonzeroModQ[Coefficient[R, Z, Exponent[R, Z]], p]), Return[None, Module]];
  rho = residueRhoModP[ctx["K"], p];
  If[rho === None, Return[None, Module]];
  (* the residue divisors as monic factors over K: a residue alpha is Z - alpha
     (the Q-basis construction), a factor f_k of R over Q(gamma) itself (the
     trace certificate); their reductions must stay squarefree, coprime and
     free of the root 0 *)
  polys = If[KeyExistsQ[ctx, "polys"], ctx["polys"], (Z - #) & /@ ctx["roots"]];
  If[!denominatorsPrimeToQ[polys, p], Return[None, Module]];
  alphas = Table[Expand[Sum[reduceResidue[ctx["K"], Coefficient[f, Z, i], p, rho] Z^i, {i, 0, Exponent[f, Z]}]], {f, polys}];
  If[MemberQ[gfMod[alphas /. Z -> 0, p], 0] ||
     Exponent[PolynomialGCD[Times @@ alphas, D[Times @@ alphas, Z], Modulus -> p], Z] > 0, Return[None, Module]];
  (* the frame and the reduced curve: same genus, absolutely irreducible *)
  fr = generalFrameModP[B, ctx["Dn"], p];
  If[fr === None, Return[None, Module]];
  Bp = fr["Bp"]; u = fr["u"]; V = fr["V"];
  If[Bp["genus"] =!= B["genus"] || Bp["dimL1"] =!= 1, Return[None, Module]];
  (* the remainder r dz in the frame: z = b + 1/u, Y = V/u^k, dz = -du/u^2 *)
  rexpr = afToY[B, ctx["r"], Y];
  ru = rc[Fp, Together[-(rexpr /. {z -> fr["b"] + 1/u, Y -> V/u^fr["k"]})/u^2]];
  el = elementFromExpr[Fp, Bp, ru, V];
  dens = Denominator[rc[Fp, #]] & /@ el;
  Dnp = kMonic[Fp, gfMod[PolynomialLCM[Sequence @@ Join[{1}, dens], Modulus -> p], p], u];
  Gp = kc[Fp, rc[Fp, # Dnp]] & /@ el;
  If[!AllTrue[Gp, PolynomialQ[#, u] &], throwInternal["generalModPRemainderNotPolynomial", <|"p" -> p|>]];
  nrm = kc[Fp, generalResidueNorm[Fp, Bp, Gp, Dnp, Z]];
  disc = curveDiscriminant[Fp, Bp];
  deltas = Table[
    With[{Da = residueFactorSupport[Fp, Bp, nrm, Dnp, alphas[[i]], Z]},
      residueFactorIdeal[Fp, Bp, Gp, Dnp, Da, alphas[[i]], Z,
        If[kDeg[Fp, kGCD[Fp, Da, disc, u], u] <= 0, 1, m]]],
    {i, Length[alphas]}];
  (* each reduced divisor has the degree of its characteristic-0 counterpart *)
  If[(idealNormDegree[Fp, Bp, #] & /@ deltas) =!= ctx["degs"], Return[None, Module]];
  (* the class number: now when its place counts are cheap (as before), on
     demand otherwise (generalModPClassNumber) -- an order found by the small
     multiples, or a prime used only to confirm an order (generalOrderModPGiven),
     never needs it.  The range test stays here, so the primes accepted are
     the same *)
  h = If[TrueQ[tragerOption["LazyClassNumber"]] && p^B["genus"] > tragerOption["EagerClassNumberMaxOrder"],
    If[p^B["genus"] > 4*10^7, None, Missing["Lazy"]],
    generalClassNumber[gfMod[B["g"], p], Y, z, p, B["genus"]]];
  If[h === None, Return[None, Module]];
  <|"p" -> p, "F" -> Fp, "Bp" -> Bp, "deltas" -> deltas, "h" -> h, "g" -> gfMod[B["g"], p], "Y" -> Y, "z" -> z,
    "genus" -> B["genus"]|>];

generalModPClassNumber::usage = "generalModPClassNumber[md] is the class number h of the reduced curve of md (generalModPData): md[\"h\"] when it was computed with the prime, otherwise generalClassNumber now (memoised on the curve and prime). A Decline when the place counts are not available.";
generalModPClassNumber[md_Association] := Module[{h = md["h"]},
  If[IntegerQ[h], Return[h, Module]];
  h = generalClassNumberMemo[md["g"], md["Y"], md["z"], md["p"], md["genus"]];
  If[!IntegerQ[h], throwDecline["general torsion: no class number modulo " <> ToString[md["p"]]]];
  h];

generalClassNumberMemo::usage = "generalClassNumberMemo[g, y, z, p, genus] is generalClassNumber, memoised (the curve g is reduced mod p, so the key identifies the curve).";
generalClassNumberMemo[g_, y_Symbol, z_Symbol, p_Integer, genus_Integer] := generalClassNumberMemo[g, y, z, p, genus] =
  generalClassNumber[g, y, z, p, genus];

generalClassModP::usage = "generalClassModP[md, c] is the reduced class over GF(p) (md from generalModPData) of the divisor Sum_i c_i delta_i. Small c: the ideal Prod delta_i^c_i, reduced once. Large c (trace functionals reach c_i ~ 10^4): the degree-0 lattice route, generalClassModPLattice.";
generalClassModP[md_Association, c_List] := Module[{Fp = md["F"], Bp = md["Bp"], J},
  If[TrueQ[tragerOption["ModularIdeals"]] && Max[Abs[c]] > tragerOption["DirectClassMaxCoefficient"],
    Return[generalClassModPLattice[md, c], Module]];
  generalClassModPDirect[md, c]];

generalClassModPDirect::usage = "generalClassModPDirect[md, c] is generalClassModP by one ideal product Prod delta_i^c_i and one reduction.";
generalClassModPDirect[md_Association, c_List] := Module[{Fp = md["F"], Bp = md["Bp"], J},
  J = idealUnit[Bp];
  Do[If[c[[i]] =!= 0, J = idealTimes[Fp, Bp, J, idealPower[Fp, Bp, md["deltas"][[i]], c[[i]]]]], {i, Length[c]}];
  jacClass[Fp, Bp, J, 0]];

degreeZeroBasis::usage = "degreeZeroBasis[d] is {U, g} for an integer vector d (r >= 1 entries): U unimodular (r x r, integer) with U . d = {g, 0, ..., 0}, g = gcd(d) up to sign; rows 2..r of U are then a basis of the lattice {v in Z^r : v . d = 0}. Built by extended Euclid steps on pairs, as a Hermite form of the column d.";
degreeZeroBasis[d_List] := Module[{r = Length[d], U = IdentityMatrix[Length[d]], w = d, g, s, t, a, b, r1, ri},
  Do[
    Which[
      w[[i]] === 0, Null,
      w[[1]] === 0, U[[{1, i}]] = U[[{i, 1}]]; w[[{1, i}]] = w[[{i, 1}]],
      True,
        a = w[[1]]; b = w[[i]];
        {g, {s, t}} = ExtendedGCD[a, b];
        r1 = U[[1]]; ri = U[[i]];
        U[[1]] = s r1 + t ri; U[[i]] = (b/g) r1 - (a/g) ri;
        w[[1]] = g; w[[i]] = 0],
    {i, 2, r}];
  {U, w[[1]]}];

generalClassModPLattice::usage = "generalClassModPLattice[md, c] is generalClassModP for large c without the ideal Prod delta_i^c_i (degree ~ Sum |c_i| deg delta_i, whose one reduction is a weak Popov form of that degree). The integer vectors v with Sum v_i deg delta_i = 0 form a lattice with basis u_2..u_r (degreeZeroBasis), c = Sum lambda_k u_k, and the class of c is Sum lambda_k [u_k]: each [u_k] (small entries) by the direct route, then multiples and sums of reduced classes (jacMultiple, jacAdd), whose degrees stay bounded. The class is the same; its reduced representative may differ (P has degree n, the reduced form is not unique), which no caller reads: the order mod p is a class invariant.";
generalClassModPLattice[md_Association, c_List] := Module[
  {Fp = md["F"], Bp = md["Bp"], degs, U, g, lam, acc = None, cls},
  degs = idealNormDegree[Fp, Bp, #] & /@ md["deltas"];
  If[c . degs =!= 0, throwInternal["generalClassModPDegree", <|"c" -> c, "degs" -> degs|>]];
  {U, g} = degreeZeroBasis[degs];
  lam = LinearSolve[Transpose[U], c];
  If[!VectorQ[lam, IntegerQ] || (lam[[1]] =!= 0 && g =!= 0) || lam . U =!= c,
    throwInternal["generalClassModPLattice", <|"c" -> c, "U" -> U|>]];
  Do[
    If[lam[[k]] =!= 0,
      cls = jacMultiple[Fp, Bp, generalClassModPDirect[md, Sign[lam[[k]]] U[[k]]], Abs[lam[[k]]]];
      acc = If[acc === None, cls, jacAdd[Fp, Bp, acc, cls]]],
    {k, Length[lam]}];
  If[acc === None, generalClassModPDirect[md, 0 c], acc]];

generalOrderModP::usage = "generalOrderModP[md, c] is the order of the class of Sum_i c_i delta_i in Jac(C_p)(GF(p)): a divisor of the class number h, found by removing primes of h while the class stays annihilated. h c != 0 is an internal error (Lagrange). When h was not computed with the prime (generalModPData), the multiples k cl, k <= tragerOption[\"SmallOrderSearch\"], are tried first: the least k with k cl = 0 is the order, and h is never needed.";
generalOrderModP[md_Association, c_List] := Module[{Fp = md["F"], Bp = md["Bp"], cl, h, o = 1, Q, k},
  cl = jacWithGenerators[Fp, Bp, generalClassModP[md, c]];
  If[jacZeroQ[cl], Return[1, Module]];
  If[!IntegerQ[md["h"]],
    With[{os = generalSmallOrderModP[md, cl, tragerOption["SmallOrderSearch"]]},
      If[os =!= None, Return[os, Module]]]];
  h = generalModPClassNumber[md];
  (* The order one prime at a time: for h = Prod pr^e, the pr-part of the
     order is the least pr^k with pr^k (h/pr^e) cl = 0, k <= e.  One multiple
     by h/pr^e and at most e multiplications by pr per prime, instead of a
     multiple by o/pr for every prime factor stripped from o.  Lagrange
     (h cl = 0) is asserted at every prime: pr^e (h/pr^e) cl = h cl. *)
  Do[
    With[{pr = pe[[1]], e = pe[[2]]},
      Q = If[h === pr^e, cl, jacMultiple[Fp, Bp, cl, h/pr^e]];
      k = 0;
      While[!jacZeroQ[Q] && k < e, Q = jacMultiple[Fp, Bp, Q, pr]; k++];
      If[!jacZeroQ[Q], throwInternal["generalTorsionLagrange", <|"p" -> md["p"], "h" -> h|>]];
      o *= pr^k],
    {pe, FactorInteger[h]}];
  o];

generalSmallOrderModP::usage = "generalSmallOrderModP[md, cl, bound] is the least k <= bound with k cl = 0 (cl a nonzero reduced class over md's prime, carrying its generators), by successive additions; None when there is none. Exact: k cl is formed for every k in turn.";
generalSmallOrderModP[md_Association, cl_Association, bound_Integer] := Module[{Fp = md["F"], Bp = md["Bp"], Q = cl},
  Do[
    Q = jacAdd[Fp, Bp, Q, cl];
    If[jacZeroQ[Q], Return[k, Module]],
    {k, 2, bound}];
  None];

generalClassTimes::usage = "generalClassTimes[md, cl, N] is the class N cl over md's prime (N >= 0).";
generalClassTimes[md_Association, cl_Association, N_Integer] :=
  If[N === 0, <|"J" -> idealUnit[md["Bp"]], "d" -> 0, "H" -> {}|>, If[N === 1, cl, jacMultiple[md["F"], md["Bp"], cl, N]]];

generalOrderModPGiven::usage = "generalOrderModPGiven[md, c, op, p] is {n0q, pq}, the prime-to-pq part and the p-part of the order o_q of the class cl of Sum_i c_i delta_i at md's prime q, as far as generalTorsionOrder reads them, given the order op of the same divisor at the prime p -- without the class number at q. With M the prime-to-pq part of op and W = weilBound[q, genus] >= o_q: S = q^a M cl, q^a > W, has the order o_q / gcd(o_q, q^a M); pq is the least p^b <= W with p^b S = 0, and n0q = M exactly when such a b exists and (M/l) q^a pq cl != 0 for every prime l of M. Otherwise n0q is reported as None (the prime-to-pq parts differ).";
generalOrderModPGiven[md_Association, c_List, op_Integer, p_Integer] := Module[
  {q = md["p"], W, cl, M, a, S, b = 0, T},
  cl = jacWithGenerators[md["F"], md["Bp"], generalClassModP[md, c]];
  W = weilBound[q, md["genus"]];
  M = op/(pPart[op, p] pPart[op, q]);
  a = 1; While[q^a <= W, a++];
  S = generalClassTimes[md, cl, q^a M];
  While[!jacZeroQ[S] && p^b <= W, S = generalClassTimes[md, S, p]; b++];
  (* a prime other than p, q left in o_q beyond M: the parts differ *)
  If[!jacZeroQ[S], Return[{None, None}, Module]];
  (* o_q divides q^a M p^b; its l-part for a prime l of M is M's exactly
     when (M/l) q^a p^b cl != 0 *)
  Do[
    T = generalClassTimes[md, cl, (M/l) q^a p^b];
    If[jacZeroQ[T], Return[{None, None}, Module]],
    {l, First /@ FactorInteger[M] /. {1} -> {}}];
  (* p^b is the p-part of o_q: q^a M is prime to p *)
  {M, p^b}];

generalGoodPrimes::usage = "generalGoodPrimes[ctx, k] is a list of k reductions (generalModPData) at the least good primes, in increasing order; a decline when fewer exist below the search bound.";
generalGoodPrimes[ctx_Association, k_Integer, p0_Integer : 0] := Module[{found = {}, p = NextPrime[Max[ctx["B"]["m"], p0]], md, tries = 0},
  While[Length[found] < k,
    If[++tries > 60 || p^ctx["B"]["genus"] > 4*10^7,
      throwDecline["general torsion: no good primes in range", <|"found" -> Length[found]|>]];
    md = generalModPData[ctx, p];
    If[md =!= None, AppendTo[found, md]];
    p = NextPrime[p]];
  found];

generalTorsionScreen::usage = "generalTorsionScreen[ctx, mds, c, N] tests the only possible order N of the divisor Sum_i c_i delta_i (generalTorsionOrder at the primes of mds) at one further good prime p3 before the exact test of N delta, whose ideal power is costly for a large N: a torsion divisor of order N reduces to a class whose order o3 divides N and has the same prime-to-p3 part (reduction is injective on prime-to-p3 torsion). A mismatch is a NonElementary certificate; otherwise (or when no further good prime is found) Null.";
generalTorsionScreen[ctx_Association, mds_List, c_List, N_Integer] := Module[{md3, p3, o3},
  If[N <= 1, Return[Null, Module]];
  md3 = catchTrager[generalGoodPrimes[ctx, 1, Max[#["p"] & /@ mds]]];
  If[tragerFailQ[md3], If[tragerRetryableQ[md3], Return[Null, Module], Throw[md3, "TragerFail"]]];
  md3 = First[md3]; p3 = md3["p"];
  (* without the class number at p3: o3 | N iff N cl = 0, and then the
     prime-to-p3 parts agree iff (N/l) cl != 0 for every prime l != p3 of N *)
  If[!IntegerQ[md3["h"]],
    Module[{cl = jacWithGenerators[md3["F"], md3["Bp"], generalClassModP[md3, c]], ok},
      ok = jacZeroQ[generalClassTimes[md3, cl, N]] &&
        AllTrue[DeleteCases[First /@ FactorInteger[N], p3], !jacZeroQ[generalClassTimes[md3, cl, N/#]] &];
      If[!ok,
        throwNonElementary["residue divisor of infinite order: its only possible order " <> ToString[N] <>
          " is refuted modulo " <> ToString[p3], <|"N" -> N, "Prime" -> p3|>]];
      Return[Null, Module]]];
  o3 = generalOrderModP[md3, c];
  If[Mod[N, o3] =!= 0 || o3/pPart[o3, p3] =!= N/pPart[N, p3],
    throwNonElementary["residue divisor of infinite order: its only possible order " <> ToString[N] <>
      " is refuted modulo " <> ToString[p3], <|"N" -> N, "Order" -> o3, "Prime" -> p3|>]]];

generalTorsionOrder::usage = "generalTorsionOrder[ctx, mds, c] is the only possible order N of the residue divisor Sum_i c_i delta_i, from its orders modulo the two good primes of mds ([T] Ch 6 Sec 3): N = n0 p^v_p(o_q) q^v_q(o_p) when the prime-to-pq parts n0 of o_p and o_q agree; otherwise a NonElementary certificate (the divisor has infinite order).";
generalTorsionOrder[ctx_Association, mds_List, c_List] := Module[{p, q, op, oq, n0p, n0q},
  {p, q} = #["p"] & /@ mds;
  op = generalOrderModP[mds[[1]], c];
  (* the second prime without its class number: only n0q and the p-part of
     o_q are read (generalOrderModPGiven); the same N or the same certificate *)
  If[!IntegerQ[mds[[2]]["h"]],
    Module[{gv = generalOrderModPGiven[mds[[2]], c, op, p]},
      n0p = op/(pPart[op, p] pPart[op, q]);
      If[gv[[1]] =!= n0p,
        throwNonElementary["residue divisor of infinite order: its orders modulo " <> ToString[p] <> " and " <>
          ToString[q] <> " disagree", <|"Orders" -> {op, "prime-to-" <> ToString[p q] <> " part differs"}, "Primes" -> {p, q}|>]];
      Return[n0p gv[[2]] pPart[op, q], Module]]];
  oq = generalOrderModP[mds[[2]], c];
  n0p = op/(pPart[op, p] pPart[op, q]);
  n0q = oq/(pPart[oq, p] pPart[oq, q]);
  If[n0p =!= n0q,
    throwNonElementary["residue divisor of infinite order: its orders modulo " <> ToString[p] <> " and " <>
      ToString[q] <> " disagree", <|"Orders" -> {op, oq}, "Primes" -> {p, q}|>]];
  n0p pPart[oq, p] pPart[op, q]];
