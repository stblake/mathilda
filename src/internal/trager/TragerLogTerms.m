(* ::Package:: *)

(* ========================================================================== *)
(* TragerLogTerms.m -- the logarithmic part by Trager's construction,          *)
(*                     [T] Ch 5 Sec 1-3 and Ch 6; [B] Sec 2.5.                 *)
(*                                                                            *)
(* Remainder r = (N/E) Y dx, residues alpha_i in K with alpha_i =              *)
(* Sum_j b_ij beta_j (b_ij integers).  For each j the divisor                  *)
(*     delta_j = Sum_i b_ij Delta(alpha_i)                                     *)
(* has degree 0 (the residues sum to zero) and no place at infinity.  If      *)
(* N_j delta_j = div(u_j), then Sum_j beta_j/N_j du_j/u_j has residue          *)
(* Sum_j beta_j b_ij = alpha_i at every place with residue alpha_i, so        *)
(*     omega = r - Sum_j (beta_j/N_j) du_j/u_j                                 *)
(* has no residues and at most simple poles: it is holomorphic.  It is zero   *)
(* iff the integral is elementary ([T] p.71, [B] p.19), and then              *)
(*     Int r = Sum_j (beta_j/N_j) Log[u_j].                                    *)
(* ========================================================================== *)

tragerLogTerms::usage = "tragerLogTerms[ctx] constructs the logarithmic part of the component ctx (keys \"B\", \"F\", \"genus\", \"residues\", \"basis\", \"coeffs\", \"N\", \"E\", \"Ep\", \"Bp\"). It returns {{c, u}, ...} with c in K and u an element of K(x)(Y) (coordinate list) such that Sum c du/u has the residues of the remainder. For each basis divisor delta_j the order N_j comes from torsionOrderSpec and the generator of N_j delta_j from generatorTerms -- possibly as a short product Prod h^e, each factor its own term. Throws a NonElementary certificate when a residue divisor has infinite order.";
tragerLogTerms[ctx0_Association] := Module[
  {ctx = withFrameAlpha[ctx0], F = ctx0["F"], b = ctx0["coeffs"], out = {}, spec, Nj, terms},
  Do[
    spec = <|"res" -> ctx["residues"], "b" -> b[[All, j]], "ref" -> None|>;
    Nj = torsionOrderSpec[ctx, spec];
    terms = generatorTerms[ctx, spec, Nj];
    tragerVerbose[1, "basis divisor delta_" <> ToString[j] <> " = Sum_i b_i Delta(alpha_i)", "basis element beta_j" -> ctx["basis"][[j]],
      "b" -> spec["b"], "order N (torsionOrderSpec)" -> Nj,
      "generator of N delta (generatorTerms)" -> If[terms === $Failed, "none: N delta is not principal", terms]];
    If[terms === $Failed,
      If[ctx["genus"] === 0, throwInternal["Genus0DivisorNotPrincipal"]];
      throwNonElementary["residue divisor is not a torsion point of the Jacobian",
        <|"CandidateOrder" -> Nj|>]];
    out = Join[out, {kc[F, ctx["basis"][[j]] #[[1]]/Nj], #[[2]]} & /@ terms],
    {j, Length[ctx["basis"]]}];
  out];

withFrameAlpha::usage = "withFrameAlpha[ctx] adds ctx[\"alpha\"]: a rational root of G of multiplicity prime to m, the centre of the characteristic-0 reduced frame (Jacobian.m), or None when G has none.";
withFrameAlpha[ctx_Association] := If[KeyExistsQ[ctx, "alpha"], ctx,
  Join[ctx, <|"alpha" -> First[Join[frameRoots[baseField[], ctx["B"]["G"], ctx["B"]["m"], ctx["B"]["x"]], {None}]]|>]];

generatorTerms::usage = "generatorTerms[ctx, spec, Nn] is a generator of Nn delta (delta the divisor spec, Nn >= 1) as a list {{e, u}, ...}, u elements of the working frame (coordinate lists), with div(Prod u^e) = Nn delta; $Failed when Nn delta is not principal (decided first by reduction at a few further good primes, torsionScreen, then over the residue field). For Nn up to tragerOption[\"DirectPowerMaxOrder\"], or without a characteristic-0 frame, the ideal of Nn delta is formed and tested directly ([T] Ch 6 Sec 1); for larger Nn with a frame -- the root ctx[\"alpha\"], else the place at infinity when gcd(deg G, m) = 1 (infinityFrameQ) -- Nn delta is formed by doubling and adding in reduced form (Jacobian.m) and the generator is the product of the principal factors met.";
generatorTerms[ctx_Association, spec_Association, Nn_Integer] := Module[
  {F = ctx["F"], B = ctx["B"], x, fr, fc, Jn, c1, cN, I, u, Yt = Unique["Yt"], Yw = Unique["Yw"]},
  x = B["x"];
  (* N delta principal => N delta-bar principal at every good prime: refute  *)
  (* it cheaply over GF(r) before paying for characteristic-0 arithmetic,    *)
  (* whose heights grow quadratically in N when delta is not torsion.        *)
  If[!torsionScreen[ctx, spec, Nn], Return[$Failed]];
  (* In characteristic 0 the direct ideal power (Hermite form modulo the     *)
  (* determinant) is cheap for moderate Nn, while reduced arithmetic pays    *)
  (* norms and adjugates over the residue field at every step: use the       *)
  (* reduced classes (and the compact generator) only for large orders.      *)
  (* The frame: the rational root ctx["alpha"] when there is one, else the   *)
  (* single place at infinity when gcd(deg G, m) = 1 (Jacobian.m, "Frame at *)
  (* infinity"; Combot's I5: order 29 on an irreducible quintic, 8.8 s by    *)
  (* the ideal power).                                                      *)
  fc = Which[ctx["alpha"] =!= None, ctx["alpha"], infinityFrameQ[F, B["G"], B["m"], x], Infinity, True, None];
  If[fc =!= None && Nn > tragerOption["DirectPowerMaxOrder"],
    fr = jacFrame[F, B["m"], B["G"], rc[F, ctx["N"]/ctx["E"]], x, fc];
    Jn = specFrameIdeal[F, fr, spec, Identity];
    c1 = jacClass[F, fr["B"], Jn[[1]], Jn[[2]], True];
    cN = If[Nn === 1, c1, jacMultiple[F, fr["B"], c1, Nn, True]];
    If[!jacZeroQ[cN], Return[$Failed]];
    (* Nn delta + div(Prod h^e) = 0, so Prod h^(-e) generates Nn delta *)
    Return[combineGenerator[F, B,
      {-#[[2]], afFromY[F, B, Together[frameToX[fr, afToY[fr["B"], #[[1]], Yt], Yt, Yw]], Yw]} & /@ cN["H"]]]];
  (* Nn delta built directly from its residue coefficients (Nn b_i): one     *)
  (* Hensel-lifted two-generator product per residue, no repeated squaring  *)
  I = specIdealX[ctx, scaleSpec[spec, Nn]];
  u = principalGenerator[F, B, I];
  tragerVerbose[2, "divisor ideal of N delta (specIdealX) and its principality (principalGenerator)", "N" -> Nn, "Hermite form" -> I["M"],
    "denominator" -> I["den"], "generator" -> If[u === None, "none: not principal", u]];
  If[u === None, $Failed, {{1, u}}]];

logSumResidual::usage = "logSumResidual[F, B, r, logs] is r - Sum c_j u_j'/u_j for log terms {{c_j, u_j}} (u_j coordinate lists, possibly rational), each logarithmic derivative formed with the inverse of u_j (rationalElementInverse); zero exactly when r = Sum c_j du_j/u_j. Unlike logPartResidual it never multiplies the u_j together, which matters for compact generators with many factors.";
logSumResidual[F_Association, B_Association, r_List, logs_List] := Module[{acc = r},
  Do[
    acc = afMinus[F, acc, afScale[F, lg[[1]],
      afTimes[F, B, afD[F, B, lg[[2]]], rationalElementInverse[F, B, lg[[2]]]]]],
    {lg, logs}];
  acc];

logPartResidual::usage = "logPartResidual[F, B, r, logs] is the element P (r - Sum c_j u_j'/u_j) with P = Prod_j u_j, computed without division; it is zero exactly when r = Sum c_j du_j/u_j.";
logPartResidual[F_Association, B_Association, r_List, logs_List] := Module[{us, P, acc},
  us = Last /@ logs;
  P = Fold[afTimes[F, B, #1, #2] &, afOne[B], us];
  acc = afTimes[F, B, r, P];
  Do[
    acc = afMinus[F, acc,
      afScale[F, logs[[j, 1]],
        afTimes[F, B, afD[F, B, us[[j]]],
          Fold[afTimes[F, B, #1, #2] &, afOne[B], Delete[us, j]]]]],
    {j, Length[us]}];
  acc];

(* -------------------------------------------------------------------------- *)
(* The logarithmic part one Galois orbit at a time.                           *)
(*                                                                            *)
(* The Q-basis construction above needs the field generated by ALL residues,  *)
(* whose degree can be the product of the factorials of the factor degrees of *)
(* R.  For a root gamma of an irreducible factor q of R, the divisor          *)
(*     delta_gamma = m Delta(gamma) - kappa (x - c)_0,                         *)
(* (kappa = deg Delta(gamma), (x - c)_0 the m places over an ordinary point   *)
(* x = c, a divisor over Q) has degree 0 and is defined over K = Q[Z]/(q), of  *)
(* degree deg q only.  If N delta_gamma = div(u_gamma), then                  *)
(*     Sum_q Sum_{q(gamma) = 0} gamma/(m N_q) Log[u_gamma]                     *)
(*       = Sum_q 1/(m N_q) RootSum[q, # Log[u(#)] &]                           *)
(* has residue gamma at the places with residue gamma, and at the places over *)
(* x = c the residue -(1/m) Sum gamma kappa_gamma = 0 (all residues together   *)
(* sum to zero).  On a curve of genus 0 every delta_gamma is principal, so    *)
(* this succeeds; in higher genus it may fail because an individual           *)
(* delta_gamma has infinite order while the Q-basis combinations are torsion. *)
(* That failure is NOT a certificate: the caller falls back to the complete   *)
(* Q-basis construction.                                                      *)
(* -------------------------------------------------------------------------- *)

residueSymmetry::usage = "residueSymmetry[R, Z] is the largest e with R(Z) a polynomial in Z^e: the set of residues (the roots of R) is closed under multiplication by the e-th roots of unity. On a radical curve Y^m = G every remainder has R(Z) = S(Z^m') with m' | m: the automorphism Y -> zeta Y multiplies the residues by powers of zeta.";
residueSymmetry[R_, Z_Symbol] := Module[{cl = CoefficientList[Expand[R], Z]},
  Max[1, GCD @@ (Flatten[Position[cl, c_ /; c =!= 0, {1}, Heads -> False]] - 1)]];

referencePoint::usage = "referencePoint[ctx] is a rational c with G(c) != 0 and E(c) != 0 in the working variable: the places over x = c are ordinary (unramified, outside the support of every residue divisor).";
referencePoint[ctx_Association] := firstOrdinaryInteger[{ctx["B"]["G"], ctx["E"]}, ctx["B"]["x"]];

idealDegree::usage = "idealDegree[F, B, I] is the degree of the divisor of the integral ideal I (den = 1): the degree in x of the determinant of its Hermite form.";
idealDegree[F_Association, B_Association, I_Association] :=
  Exponent[kc[F, Times @@ Table[I["M"][[i, i]], {i, B["m"]}]], B["x"]];

scaleSpec::usage = "scaleSpec[spec, k] is the divisor spec of k times the divisor spec.";
scaleSpec[spec_Association, k_Integer] := Join[spec, <|"b" -> k spec["b"],
  "ref" -> Which[spec["ref"] === None, None,
                 spec["ref"][[1]] === "Pinf", {"Pinf", k spec["ref"][[2]]},
                 True, {"R0", spec["ref"][[2]], k spec["ref"][[3]]}]|>];

combineGenerator::usage = "combineGenerator[F, B, terms] multiplies a compact generator {{e, u}, ...} (div(Prod u^e) = N delta) out in the function field (afTimes, afPower; an inverse by rationalElementInverse) into a single element {{1, U}}, its rational constant content stripped (Log[c U] - Log[U] is a constant), which gives one logarithm in the answer and a canonical logand for the presentation (Schultz's order-29 example: -Log[p + q y], degrees 29 and 26, where the factor list was a quotient of seven factors); when Total[Abs[e]] exceeds tragerOption[\"CompactGeneratorMaxOrder\"] (a very large torsion order) the list is left as it is -- a sum of logarithms of small elements instead of one huge one.";
tragerOption["CompactGeneratorMaxOrder"] = 128;
combineGenerator[F_Association, B_Association, terms_List] := Module[{U = afOne[B], inv},
  If[Length[terms] <= 1 && MatchQ[terms, {{1, _}} | {}], Return[terms, Module]];
  If[Total[Abs[First /@ terms]] > tragerOption["CompactGeneratorMaxOrder"], Return[terms, Module]];
  Do[
    If[e > 0,
      U = afTimes[F, B, U, afPower[F, B, u, e]],
      inv = rationalElementInverse[F, B, u];
      U = afTimes[F, B, U, afPower[F, B, inv, -e]]],
    {t0, terms}, {e, {t0[[1]]}}, {u, {t0[[2]]}}];
  {{1, stripRationalContent[F, U]}}];

stripRationalContent::usage = "stripRationalContent[F, U] is the element U (a coordinate list) divided by the rational number content of its coordinates -- the gcd of the numeric contents of their numerators over the lcm of those of their denominators --, when every coordinate's numeric content is rational (over Q, or a number field whose coefficients happen to be rational); else U.  Log[c U] - Log[U] is a constant.";
stripRationalContent[F_Association, U_List] := Module[{cs},
  cs = Function[c, If[TrueQ[c === 0], None, With[{t = Together[c]},
      With[{n = Quiet[FactorTermsList[Expand[Numerator[t]]]], d = Quiet[FactorTermsList[Expand[Denominator[t]]]]},
        If[ListQ[n] && ListQ[d] && rationalNumberQ[n[[1]]] && rationalNumberQ[d[[1]]] && n[[1]] =!= 0, n[[1]]/d[[1]], $Failed]]]]] /@ U;
  cs = DeleteCases[cs, None];
  If[cs === {} || MemberQ[cs, $Failed], Return[U, Module]];
  With[{g = (GCD @@ (Abs[Numerator[#]] & /@ cs))/(LCM @@ (Denominator /@ cs))},
    If[g === 1 || g === 0, U, rc[F, #/g] & /@ U]]];

radicalBinomialInverse::usage = "radicalBinomialInverse[F, B, u] is 1/u in closed form when B is a radical record (Y^m = G, w_i = Y^i/d_i) and u = a + b Y^j has at most two nonzero coordinates, one of them the constant w_0: with g = gcd(j, m) and L = m/g, u Sum_{i<L} a^(L-1-i) (-b Y^j)^i = a^L - (-b)^L G^(j/g), each Y^(j i) written Y^(j i mod m) G^Floor[j i/m]. None for any other element (the caller takes the adjugate).";
(* The commonest logand on a radical curve, Y - gamma in some frame.  The
   adjugate of its m x m multiplication matrix is O(m^3) ring operations over
   K[x] (2.8-3.8 s an inverse at m = 50 over Q(zeta_25), 20 such in the exact
   residual of (x + 1)^(1/50)/x: C03); this is L products. *)
radicalBinomialInverse[F_Association, B_Association, u_List] := Module[
  {m = B["m"], nz, j, a, b, g, L, Nn, out, k, pa, pb, inv},
  If[generalCurveQ[B] || Length[u] =!= m || m < 2, Return[None, Module]];
  nz = Flatten[Position[u, c_ /; !rcZeroQ[F, c], {1}, Heads -> False]] - 1;
  If[nz === {} || nz[[1]] =!= 0 || Length[nz] > 2, Return[None, Module]];
  a = rc[F, u[[1]]/B["d"][[1]]];
  If[Length[nz] === 1, Return[PadRight[{rc[F, 1/a]}, m], Module]];
  j = nz[[2]];
  b = rc[F, u[[j + 1]]/B["d"][[j + 1]]];
  g = GCD[j, m]; L = m/g;
  (* the powers one step at a time, each reduced (a literal (-b)^50 over a
     degree-20 field expanded to degree 950 in the generator first: 6.7 s),
     and 1/N formed once (its norm), not once per coordinate *)
  pa = NestList[rc[F, # a] &, 1, L]; pb = NestList[rc[F, -# b] &, 1, L];
  Nn = rc[F, pa[[L + 1]] - pb[[L + 1]] B["G"]^(j/g)];
  If[rcZeroQ[F, Nn], Return[None, Module]];
  inv = rc[F, 1/Nn];
  out = Table[0, {m}];
  Do[k = Mod[j i, m];
    out[[k + 1]] = rc[F, B["d"][[k + 1]] pa[[L - i]] pb[[i + 1]] B["G"]^Quotient[j i, m] inv],
    {i, 0, L - 1}];
  out];

rationalElementInverse::usage = "rationalElementInverse[F, B, u] is 1/u for an element with rational coordinates over F: u = P/d with P polynomial and d over the prime field, so 1/u = d adj(P)/Norm(P) (elementInverse).";
rationalElementInverse[F_Association, B_Association, u_List] := Module[{d, P, inv, bi},
  bi = radicalBinomialInverse[F, B, u];
  If[bi =!= None, Return[bi, Module]];
  d = Fold[PolynomialLCM, 1, Denominator[rc[F, #]] & /@ u];
  P = kc[F, Together[# d]] & /@ u;
  inv = elementInverse[F, B, P];
  rc[F, # d/inv[[2]]] & /@ inv[[1]]];

tragerOrbitLogTerms::usage = "tragerOrbitLogTerms[ctx] (or tragerOrbitLogTerms[ctx, sym]) is the logarithmic part one Galois orbit of residues at a time (see the comment above): {{q, k, p}, ...} in the format of kauersLogTerms (contribution (1/k) Sum_{q(gamma)=0} gamma Log[p(gamma)]), or $Failed when some orbit divisor has no principal multiple (the caller then uses the Q-basis construction). Factors of R whose roots are rational multiples of each other (q_j(Z) = c_j^d q(Z/c_j), orbitScaleGroups) form one orbit class over Q(gamma), gamma a root of the first: the residues c_j gamma, the divisor Sum_j L c_j Delta(c_j gamma) (L the common denominator of the c_j). With a characteristic-0 frame root the divisor is completed to degree 0 by a multiple of the place P over the root (degree 1); otherwise by a multiple of (x - c)_0 after scaling by m. With sym True the divisor is symmetrised instead (residueSymmetry, msym = e): Sum_j L c_j Sum_{d | rad e} (rad e/d) mu(d) Delta(W^d - (c_j gamma)^d), of degree 0 without a reference.";
tragerOrbitLogTerms[ctx0_Association] := tragerOrbitLogTerms[ctx0, False];
(* a context built by hand (from componentResiduePolynomial and curveBasis) need
   not name the curve generator: the terms are then written in Trager`Y.  Without
   this the Missing[...] of ctx["Ysym"] was taken for the generator, and the public
   value came back full of private symbols after a $RecursionLimit overflow *)
tragerOrbitLogTerms[ctx0_Association, sym_] /; !KeyExistsQ[ctx0, "Ysym"] :=
  tragerOrbitLogTerms[Append[ctx0, "Ysym" -> Trager`Y], sym];
tragerOrbitLogTerms[ctx0_Association, sym_] := Module[
  {ctx = withFrameAlpha[ctx0], B = ctx0["B"], Z = ctx0["Z"], c, facs, groups, out = {}, failed = False,
   msym, rad, W = Unique["W"]},
  c = referencePoint[ctx];
  (* the symmetrised orbit divisor (residueSymmetry) *)
  If[TrueQ[sym], msym = residueSymmetry[ctx["R"], Z]; rad = Times @@ (First /@ FactorInteger[msym])];
  facs = tragerMonic[#, Z] & /@ (First /@ Select[tragerFactorList[ctx["R"]], !FreeQ[#[[1]], Z] &]);
  (* the scaled grouping exists for positive genus, where Delta(gamma) and
     Delta(3 gamma) can each have infinite order while their combination is
     torsion.  In genus 0 every degree-0 divisor is principal, so each factor
     alone succeeds -- and its generator is sparse (Y - gamma), where the
     grouped divisor Delta(gamma) - Delta(-gamma) has the generator
     (Y - gamma)/(Y + gamma), DENSE in the integral basis once 1/(Y + gamma)
     is cleared: on (x + 1)^(1/10)/x it carried all ten coordinates, and the
     exact residual and the presentation ground on it for over a minute (C03:
     every index n whose residue factors pair up as q(Z), q(-Z), n = 10, 12,
     20, ...) *)
  groups = If[TrueQ[tragerOption["ScaledOrbits"]] && ctx0["genus"] =!= 0, orbitScaleGroups[facs, Z], {#, {{1, #}}} & /@ facs];
  Do[
    (* the factored logands (FactoredLogands.m), asked for by the second
       integration of TragerIntegrate when the single logand is badly
       conditioned; $Failed keeps the single logand *)
    If[!failed && !TrueQ[sym] && Exponent[grp[[1]], Z] > 1 && tragerParams === {} &&
       tragerAlgConstants === {} && !TrueQ[tragerConstantI] && !TrueQ[tragerGeneralConstants] && factoredFrameRoot[B] =!= None,
      (* a second, factored integration can change this group (factoredAlternative) *)
      tragerFactorableSeen = True;
      If[TrueQ[tragerFactoredMode],
        With[{fac = catchTrager[factoredOrbitGroup[ctx, grp[[1]], grp[[2, All, 1]]]]},
          If[ListQ[fac], out = Join[out, fac]; Continue[]]]]];
    If[!failed,
      Module[{qm = grp[[1]], cs = grp[[2, All, 1]], K, gamma, gs, octx, kappas, L, bs, spec, scale, Nq, r},
        (* a linear factor over a general constant field is no residue over Q:
           its root carries the constants (I, Sqrt[1 + Sqrt[2]]), and Q with
           literal constants beside it is not a field the arithmetic reduces
           in (internal jacReduceNegativeDegree on 1/((x - I) (x - Sqrt[1 +
           Sqrt[2]]) Sqrt[x^3 + 1])): the absolute field over K0, as for a
           factor of higher degree (tragerOption["GeneralConstantsAbsoluteRoot"]) *)
        (* the same under absolute fields (tragerAbsoluteFields: the orbit
           attempt over I or radical constants, MinimalFieldConstants), where
           Q with literal I Sqrt[3] beside the absolute orbit fields left a
           non-canonical zero (internal kExactQuoRemainder on
           (x - 1 - I Sqrt[3])/((x + 1 + I Sqrt[3]) (8 + x^3)^(1/3))) *)
        If[Exponent[qm, Z] === 1 && !((TrueQ[tragerGeneralConstants] && TrueQ[tragerOption["GeneralConstantsAbsoluteRoot"]] ||
               TrueQ[tragerAbsoluteFields]) &&
             !FreeQ[qm, (_Power | _Root | _Complex)?(tragerConstAtomQ[#] || Head[#] === Complex &)]),
          K = baseField[]; gamma = -Coefficient[qm, Z, 0],
          (* the generator is Z itself, as the orbit construction below assumes *)
          With[{fr = kauersFieldOfRoot[qm, Z]}, K = fr["F"]; gamma = fr["gamma"]]];
        gs = kc[K, # gamma] & /@ cs;
        kappas = idealDegree[K, B, residueIdeal[K, B, #, ctx["N"], ctx["Ep"], ctx["Bp"]]] & /@ gs;
        L = LCM @@ (Denominator /@ cs);
        bs = L cs;
        Which[
          TrueQ[sym],
            (* Sum_j b_j Sum_{d | rad} (rad/d) mu(d) Delta(W^d - (c_j gamma)^d): degree 0, over K *)
            spec = <|"facs" -> Flatten[Table[W^d - kc[K, g^d], {g, gs}, {d, Divisors[rad]}]], "Z" -> W,
                     "b" -> Flatten[Table[b (rad/d) MoebiusMu[d], {b, bs}, {d, Divisors[rad]}]], "ref" -> None|>;
            scale = L rad,
          ctx["alpha"] =!= None,
            spec = <|"res" -> gs, "b" -> bs, "ref" -> {"Pinf", -bs . kappas}|>; scale = L,
          True,
            spec = <|"res" -> gs, "b" -> B["m"] bs, "ref" -> {"R0", c, -bs . kappas}|>; scale = B["m"] L];
        octx = Join[ctx, <|"F" -> K, "residues" -> gs, "refc" -> If[ctx["alpha"] === None, c, None]|>];
        r = catchTrager[
          Nq = torsionOrderSpec[octx, spec];
          generatorTerms[octx, spec, Nq]];
        tragerVerbose[1, "orbit divisor of the factor " <> ToString[qm, InputForm] <> " (tragerOrbitLogTerms)", "gamma" -> gamma,
          "residues c gamma" -> gs, "degrees kappa of the residue divisors" -> kappas, "reference" -> spec["ref"],
          "order N" -> If[IntegerQ[Nq], Nq, "not found"],
          "generator" -> Which[tragerFailQ[r], r, r === $Failed, "none: not torsion (not a certificate)", True, r],
          If[tragerVerboseQ[2], "divisor spec" -> spec, Sequence @@ {}]];
        Which[
          tragerFailQ[r] && r[[1]] === "NonElementary", failed = True,
          tragerFailQ[r], Throw[r, "TragerFail"],
          r === $Failed, failed = True,
          True,
            (* gamma/(scale Nq) Log[Prod u^e]: one term per factor *)
            (* over a number field of constants the generator is absolute:
               the log argument is written relative to K0, a polynomial in
               the root symbol Z of qm (relToZ), as the orbit sum requires *)
            out = Join[out, {qm, scale Nq/#[[1]],
              With[{pe = Together[afToY[B, #[[2]], ctx["Ysym"]]]},
                (* K0's generator as its radical (16^(1/3) for Root[-16 + #^3 &, 1]) *)
                If[KeyExistsQ[K, "rel"],
                  relToZ[K, pe] /. rt_Root :> With[{v = binomialRootRadical[rt]}, If[v === None, rt, v]],
                  pe]]} & /@ r]]]],
    {grp, groups}];
  If[failed, $Failed, out]];

orbitScaleGroups::usage = "orbitScaleGroups[facs, Z] groups the monic irreducible factors facs of the residue polynomial whose roots are rational multiples of one another: {{q, {{1, q}, {c2, q2}, ...}}, ...} with q_j(Z) = c_j^d q(Z/c_j), c_j rational (orbitScale). Factors with algebraic coefficients stay alone. Such residues c_j gamma all lie in Q(gamma), and a Q-linear relation among them (gamma and 3 gamma) would make the separate orbit divisors fail where their combination is torsion.";
orbitScaleGroups[facs_List, Z_Symbol] := Module[{groups = {}, pos, sc},
  Do[
    pos = 0; sc = None;
    If[AllTrue[CoefficientList[q, Z], rationalNumberQ],
      Do[With[{s0 = orbitScale[groups[[i, 1]], q, Z]}, If[s0 =!= None, pos = i; sc = s0; Break[]]],
        {i, Length[groups]}]];
    If[pos === 0,
      AppendTo[groups, {q, {{1, q}}}],
      groups[[pos, 2]] = Append[groups[[pos, 2]], {sc, q}]],
    {q, facs}];
  groups];

orbitScale::usage = "orbitScale[q1, q2, Z] is a rational c with q2(Z) = c^d q1(Z/c) (q1, q2 monic of degree d over Q), so that the roots of q2 are c times those of q1; None when there is none.";
orbitScale[q1_, q2_, Z_Symbol] := Module[{a = CoefficientList[q1, Z], b = CoefficientList[q2, Z], d, k, e, rho, cands},
  d = Length[a] - 1;
  If[Length[b] - 1 =!= d || d < 1 || !AllTrue[a, rationalNumberQ], Return[None]];
  (* the zero pattern must agree; the lowest nonzero non-leading coefficient fixes c^(d - k) *)
  If[Map[# === 0 &, a] =!= Map[# === 0 &, b], Return[None]];
  k = SelectFirst[Range[0, d - 1], a[[# + 1]] =!= 0 &];
  If[!IntegerQ[k], Return[None]];
  e = d - k; rho = b[[k + 1]]/a[[k + 1]];
  cands = Select[{Abs[rho]^(1/e), -Abs[rho]^(1/e)}, rationalNumberQ];
  SelectFirst[DeleteCases[cands, 1], Function[c0, AllTrue[Range[0, d], b[[# + 1]] === c0^(d - #) a[[# + 1]] &]], None]];
