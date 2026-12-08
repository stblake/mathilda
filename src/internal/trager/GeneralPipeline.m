(* ::Package:: *)

(* ========================================================================== *)
(* GeneralPipeline.m -- Trager's algorithm on a GENERAL curve F(x, y) = 0,     *)
(*                      [T] Ch 2-6 (design: docs/notes/TRAGER_PLAN.md,        *)
(*                      "General curves").                                    *)
(*                                                                            *)
(* The simple-radical engine (Pipeline.m) stays the fast path; this one runs  *)
(* only when the radical, Kummer and Unnest routes decline, or on an explicit *)
(* curve.  For f(x, y) dx on F(x, y) = 0 (F over Q, irreducible, absolutely   *)
(* irreducible):                                                              *)
(*   1. shift x = a + 1/z, a an integer with lc_y F(a), disc_y F(a) and the   *)
(*      denominator of f nonzero ([T] p.44): z = infinity is x = a, an        *)
(*      ordinary point where f dx is regular; y is kept;                      *)
(*   2. the record of g(z, y) = z^(deg_x F) F(a + 1/z, y) (CurveGeneral.m):   *)
(*      integral basis normal at infinity, structure constants, derivation;   *)
(*   3. Hermite reduction on the coupled system ([T] eq. (11), Hermite.m);    *)
(*   4. a pole at infinity left in the remainder proves non-elementarity      *)
(*      ([T] Ch 4 Sec 3 Theorem 1);                                           *)
(*   5. residues: the remainder is G/D dz, G integral, D squarefree, and the  *)
(*      values (G/D')(P) at the places over the roots of D are the roots of   *)
(*          R(Z) = Res_z( Norm(Z D' - G), D )      ([T] eq. (7) p.58);        *)
(*   6. divisors: for a root alpha, J = <D, G - alpha D'> and                 *)
(*          delta_alpha = <D> + J^e    (e the largest ramification index      *)
(*      over the roots of D, 1 when they are unramified) has order r_P at     *)
(*      every place P with (G/D')(P) = alpha and 0 elsewhere, so the residue  *)
(*      divisor is Sum alpha delta_alpha (the derivation: TRAGER_PLAN.md);    *)
(*   7. one divisor per direction of a Q-basis of the residues ([T] Ch 5      *)
(*      Sec 1), a principal multiple of each ([T] Ch 6 Sec 1), the residual   *)
(*      checked exactly ([T] p.71): a nonzero holomorphic difference proves   *)
(*      non-elementarity;                                                     *)
(*   8. back to x (z = 1/(x - a)).                                            *)
(* Every answer is also checked by differentiation by the caller.             *)
(* ========================================================================== *)

generalShiftPoint::usage = "generalShiftPoint[Fxy, y, x, den] is the integer a of least absolute value (0, 1, -1, 2, ...) with lc_y F(a), disc_y F(a) and den(a) all nonzero (den a polynomial in x, or in x and y, when Res_y(den, F) is used): x = a is an ordinary point of the curve, not under a pole of the integrand.";
generalShiftPoint[Fxy_, y_Symbol, x_Symbol, den0_] := Module[{lc, disc, den, a = 0, k = 0},
  lc = Coefficient[Fxy, y, Exponent[Fxy, y]];
  disc = Discriminant[Fxy, y];
  (* the x-coordinates of the poles of the integrand: those of a denominator *)
  (* Q(x, y) are the roots of Res_y(Q, F)                                    *)
  den = If[FreeQ[den0, y], den0, Resultant[Expand[den0], Fxy, y]];
  While[True,
    a = If[OddQ[k], (k + 1)/2, -k/2];
    If[(lc /. x -> a) =!= 0 && (disc /. x -> a) =!= 0 && Together[den /. x -> a] =!= 0, Return[a, Module]];
    If[++k > 10000, throwInternal["generalShiftPoint"]]]];

shiftedCurve::usage = "shiftedCurve[Fxy, y, x, a, z] is g(z, y) = z^(deg_x F) F(a + 1/z, y), expanded: the curve in the coordinate z = 1/(x - a).";
shiftedCurve[Fxy_, y_Symbol, x_Symbol, a_, z_Symbol] :=
  Expand[Together[z^Exponent[Fxy, x] (Fxy /. x -> a + 1/z)]];

elementFromExpr::usage = "elementFromExpr[F, B, e, y] is the element of the function field of the general record B given by the expression e, a rational function of B[\"x\"] and y (y may appear in the denominator: the quotient is taken in the field, afDivide).";
elementFromExpr[F_Association, B_Association, e_, y_Symbol] := Module[{t = Together[e], num, den},
  num = Numerator[t]; den = Denominator[t];
  If[FreeQ[den, y], afFromY[F, B, e, y],
    afDivide[F, B, afFromY[F, B, num, y], afFromY[F, B, den, y]]]];

differentialRegularAtInfinityQ::usage = "differentialRegularAtInfinityQ[F, B, r] is True when the differential r dz (r a coordinate list on the general record B, whose basis is normal at infinity with z = infinity unramified) has no pole at infinity: z^(-delta_i) w_i is a local integral basis there and dz has order -2 at every place over z = infinity, so r dz is regular iff deg c_i + delta_i <= -2 for every nonzero coordinate c_i.";
differentialRegularAtInfinityQ[F_Association, B_Association, r_List] :=
  AllTrue[Range[B["m"]], rcZeroQ[F, r[[#]]] || rcDeg[F, r[[#]], B["x"]] + B["delta"][[#]] <= -2 &];

curveDiscriminant::usage = "curveDiscriminant[F, B] is the discriminant of the integral basis of the general record B: Det of the trace form Tr(w_i w_j), a polynomial in B[\"x\"] whose roots are exactly the finite branch points.";
curveDiscriminant[F_Association, B_Association] := Module[{m = B["m"], tr},
  tr = Table[kc[F, Total[Diagonal[afMultMatrix[F, B, afUnit[B, i]]]]], {i, 0, m - 1}];
  kc[F, Det[Table[
    kc[F, Sum[tr[[k[[1]] + 1]] k[[2]], {k, B["tensor"][[i, j]]}]], {i, m}, {j, m}]]]];

idealSum::usage = "idealSum[F, B, I, J] is the sum I + J of two fractional ideals (the divisor min(delta_I, delta_J)): the Hermite form of their stacked rows over a common denominator.";
idealSum[F_Association, B_Association, I_Association, J_Association] := Module[{x = B["x"], L, rows},
  L = kLCM[F, {I["den"], J["den"]}, x];
  rows = Join[Map[kc[F, # kExactQuo[F, L, I["den"], x]] &, I["M"], {2}],
              Map[kc[F, # kExactQuo[F, L, J["den"], x]] &, J["M"], {2}]];
  idealReduce[F, B, <|"M" -> hnf[F, rows, x], "den" -> L|>]];

residueDivisorIdeal::usage = "residueDivisorIdeal[K, B, G, Dn, Da, alpha, e] is the ideal of the divisor delta_alpha = <Da> + <Da, G - alpha Dn'>^e over the field K of alpha (Dn the squarefree denominator of the remainder G/Dn, Da a factor of Dn under all the places with value alpha -- residueSupport; Da = Dn when omitted): the places P with (G/Dn')(P) = alpha, each with multiplicity its ramification index (e >= every ramification index over the roots of Da; see TRAGER_PLAN.md).";
residueDivisorIdeal[K_Association, B_Association, G_List, Dn_, alpha_, e_Integer] :=
  residueDivisorIdeal[K, B, G, Dn, Dn, alpha, e];
residueDivisorIdeal[K_Association, B_Association, G_List, Dn_, Da_, alpha_, e_Integer] := Module[
  {x = B["x"], Dp, gen, J},
  (* the value G/Dn' uses the derivative of the FULL squarefree denominator *)
  Dp = D[Dn, x];
  gen = MapIndexed[kc[K, #1 - If[First[#2] === 1, alpha Dp, 0]] &, G];
  J = idealFromGenerators[K, B, {kc[K, Da] afOne[B], gen}];
  If[e === 1, J, idealPowerPlusD[K, B, J, e, Da]]];

idealPowerPlusD::usage = "idealPowerPlusD[K, B, J, e, Da] is J^e + <Da> for an integral ideal J containing Da, formed as P -> P J + <Da> (e - 1 times): every intermediate ideal contains Da O, so its Hermite form stays reduced modulo Da instead of growing with e (J^6 in full over a residue field took 50 s a divisor on a degree-6 curve).";
idealPowerPlusD[K_Association, B_Association, J_Association, e_Integer, Da_] := Module[
  {DaO = <|"M" -> kc[K, Da] IdentityMatrix[B["m"]], "den" -> 1|>, P = J},
  Do[P = idealSum[K, B, DaO, idealTimes[K, B, P, J]], {e - 1}];
  P];

residueFactorIdeal::usage = "residueFactorIdeal[K, B, G, Dn, Df, f, Z, e] is the residue divisor of a whole monic factor f(Z) over K: the places over the roots of Df (residueFactorSupport) where the value G/Dn' is a root of f, each with multiplicity its ramification index -- the ideal <Df, Dn'^d f(G/Dn')> (d = deg f; the element is formed by Horner's rule in G with polynomial coordinates), and, when Df meets the discriminant (e = m), <Df> + J^e as for one residue. For f = Z - alpha it is residueDivisorIdeal: Delta(f) is the sum of delta_alpha over the roots alpha of f, without the field of those roots.";
residueFactorIdeal[K_Association, B_Association, G_List, Dn_, Df_, f_, Z_Symbol, e_Integer] := Module[
  {x = B["x"], Dp, d, cs, H, J},
  d = Exponent[f, Z];
  cs = kc[K, #] & /@ CoefficientList[f, Z];
  If[d === 1, Return[residueDivisorIdeal[K, B, G, Dn, Df, -kc[K, cs[[1]] kInv[K, cs[[2]]]], e], Module]];
  Dp = D[Dn, x];
  (* H_d = c_d, H_i = H_(i+1) G + c_i Dn'^(d - i); coordinates kept mod Df *)
  H = afScale[K, cs[[d + 1]], afOne[B]];
  Do[
    H = afPlus[K, afTimes[K, B, H, G], afScale[K, kc[K, cs[[i + 1]] Dp^(d - i)], afOne[B]]];
    H = kRem[K, #, kc[K, Df], x] & /@ H,
    {i, d - 1, 0, -1}];
  J = idealFromGenerators[K, B, {kc[K, Df] afOne[B], H}];
  If[e === 1, J, idealPowerPlusD[K, B, J, e, Df]]];

residueFactorSupport::usage = "residueFactorSupport[K, B, nrm, Dn, f, Z] is D_f = gcd(Dn, Res_Z(nrm, f)) over K: the factor of Dn under the places whose value G/Dn' is a root of the monic f (residueSupport for a linear f).";
residueFactorSupport[K_Association, B_Association, nrm_, Dn_, f_, Z_Symbol] := If[Exponent[f, Z] === 1,
  residueSupport[K, B, nrm, Dn, -kc[K, Coefficient[f, Z, 0] kInv[K, Coefficient[f, Z, 1]]], Z],
  kMonic[K, kGCD[K, kc[K, Dn], kc[K, Resultant[nrm, f, Z]], B["x"]], B["x"]]];

generalTraceCertificate::usage = "generalTraceCertificate[B, r, Dn, G, nrm, R, Z] looks for a non-elementarity certificate over the field Q(gamma) of ONE residue, as traceCertificate does on radical curves: if r = Sum c_j du_j/u_j then for every Q-linear lambda on the residues' span Sum lambda(alpha) delta_alpha is torsion.  lambda_j(alpha) = Tr(alpha gamma^j) is constant on the roots of each irreducible factor f_k of R over Q(gamma), so its divisor Sum_k lambda_k Delta(f_k) (residueFactorIdeal) is defined over Q(gamma), of degree deg q instead of that of the splitting field. Each is tested by two good primes (generalTorsionOrder: orders that disagree are a certificate) and, when it is not principal, by one exact test of its only possible multiple N; a certificate is thrown, otherwise Null (no verdict). Not over Q(i), radical constants or parameters, where the trace is not Q-valued.";
generalTraceCertificate[B_Association, r_List, Dn_, G_List, nrm_, R_, Z_Symbol] := Module[{qs, disc},
  If[TrueQ[tragerConstantI] || tragerAlgConstants =!= {} || tragerParams =!= {}, Return[Null, Module]];
  If[baseField[]["Type"] =!= "Q", Return[Null, Module]];
  qs = SortBy[tragerMonic[#, Z] & /@ (First /@ Select[tragerFactorList[R], !FreeQ[#[[1]], Z] &]), Exponent[#, Z] &];
  disc = curveDiscriminant[baseField[], B];
  Do[generalTraceCertificateAt[B, r, Dn, G, nrm, R, Z, q, qs, disc], {q, qs}]];

generalTraceCertificateAt::usage = "generalTraceCertificateAt[B, r, Dn, G, nrm, R, Z, q, qs, disc] is one step of generalTraceCertificate: gamma a root of q, the factors f_k of every q' in qs over Q(gamma), and the trace functionals lambda_j, j < deg q (traceCertificateAt).";
generalTraceCertificateAt[B_Association, r_List, Dn_, G_List, nrm_, R_, Z_Symbol, q_, qs_List, disc_] := Module[
  {x = B["x"], m = B["m"], n = Exponent[q, Z], t = Unique["tg"], K, gamma, facs, lams, deltas, degs, ctx, mds},
  If[n === 1,
    K = fieldQ[]; gamma = -Coefficient[q, Z, 0]; facs = qs,
    K = fieldNF[t, q /. Z -> t, None]; gamma = t;
    facs = kMonic[K, #, Z] & /@ (Join @@ (factorOverField[K, #, Z] & /@ qs))];
  lams = Table[
    Table[With[{d = Exponent[f, Z]}, kTrace[K, gamma^j (-Coefficient[f, Z, d - 1])]/(n d)], {f, facs}],
    {j, 0, n - 1}];
  lams = DeleteDuplicates[
    (With[{v = # LCM @@ (Denominator /@ #)}, v/(GCD @@ v) Sign[First[Select[v, # =!= 0 &]]]] &) /@
      Select[lams, !AllTrue[#, # === 0 &] &]];
  If[lams === {}, Return[Null, Module]];
  (* short functionals first: an exact principality pre-check is affordable
     only for small entries (generalTraceDivisorPrincipalQ) *)
  lams = SortBy[lams, Norm];
  deltas = Table[
    With[{Df = residueFactorSupport[K, B, nrm, Dn, f, Z]},
      residueFactorIdeal[K, B, G, Dn, Df, f, Z, If[kDeg[K, kGCD[K, Df, kc[K, disc], x], x] <= 0, 1, m]]],
    {f, facs}];
  degs = idealNormDegree[K, B, #] & /@ deltas;
  ctx = <|"B" -> B, "r" -> r, "Dn" -> Dn, "K" -> K, "polys" -> facs, "R" -> R, "Z" -> Z, "degs" -> degs|>;
  mds = None;
  Do[
    Module[{Nb},
      If[b . degs =!= 0, throwInternal["generalTraceDivisorDegree", <|"b" -> b, "degs" -> degs|>]];
      (* a principal divisor proves nothing: checked exactly first only while
         the ideal power is cheap (small b); a large one goes to the primes *)
      If[!(Max[Abs[b]] <= 6 && generalTraceDivisorPrincipalQ[K, B, deltas, b]),
      If[mds === None,
        mds = catchTrager[generalGoodPrimes[ctx, 2]];
        If[tragerFailQ[mds], If[tragerRetryableQ[mds], Return[Null, Module], Throw[mds, "TragerFail"]]]];
      (* orders mod two primes that disagree, or the only possible order
         refuted at a third: a certificate; otherwise no verdict for b (the
         divisor itself, delta^b over Q(gamma), is never formed: with b like
         {917, ...} its ideal power did not finish) *)
      Nb = catchTrager[Module[{n0 = generalTorsionOrder[ctx, mds, b]}, generalTorsionScreen[ctx, mds, b, n0]; n0]];
      If[tragerFailQ[Nb],
        If[Nb[[1]] === "NonElementary",
          throwNonElementary["a trace functional of the residues gives a divisor of infinite order over Q(gamma), deg " <>
            ToString[n] <> " (" <> Nb[[2]] <> ")", Nb[[3]]],
          Throw[Nb, "TragerFail"]]]]],
    {b, lams}]];

generalTraceDivisorPrincipalQ::usage = "generalTraceDivisorPrincipalQ[K, B, deltas, b] is True when Sum_k b_k Delta_k (the ideals deltas over K) is principal.";
generalTraceDivisorPrincipalQ[K_Association, B_Association, deltas_List, b_List] := Module[{Ib = idealUnit[B]},
  Do[If[b[[k]] =!= 0, Ib = idealTimes[K, B, Ib, idealPower[K, B, deltas[[k]], b[[k]]]]], {k, Length[b]}];
  principalGenerator[K, B, Ib] =!= None];

generalResidueNorm::usage = "generalResidueNorm[F, B, G, Dn, Z] is Norm(Z Dn' - G) as a polynomial in Z and B[\"x\"] (the determinant of the multiplication matrix of Z Dn' - G, G a coordinate list): at a root x0 of Dn its roots in Z are the values (G/Dn')(P) at the places P over x0.";
generalResidueNorm[F_Association, B_Association, G_List, Dn_, Z_Symbol] := Module[{x = B["x"], Dp, el},
  Dp = D[Dn, x];
  el = MapIndexed[#1 + If[First[#2] === 1, Z Dp, 0] &, -G];          (* Z D' - G *)
  Expand[Det[Table[afTensorProduct[B, afUnit[B, i], el], {i, 0, B["m"] - 1}]]]];

generalResiduePolynomial::usage = "generalResiduePolynomial[F, B, G, Dn, Z] is the monic squarefree polynomial over Q whose roots are the distinct nonzero values (G/Dn')(P) at the places over the roots of Dn: the squarefree part of Res_z(Norm(Z Dn' - G), Dn) ([T] eq. (7) p.58), zero roots removed; 1 when there is none.";
generalResiduePolynomial[F_Association, B_Association, G_List, Dn_, Z_Symbol] :=
  residueFromNorm[B, generalResidueNorm[F, B, G, Dn, Z], Dn, Z];

residueFromNorm::usage = "residueFromNorm[B, nrm, Dn, Z] is the residue polynomial from the norm nrm = Norm(Z Dn' - G) (see generalResiduePolynomial).";
residueFromNorm[B_Association, nrm_, Dn_, Z_Symbol] := Module[{x = B["x"], S, k, sf},
  S = Expand[Resultant[nrm, Dn, x]];
  If[S === 0, throwInternal["generalResidueResultantZero"]];
  k = Exponent[S, Z, Min];
  S = Expand[tragerTogether[S/Z^k]];
  If[Exponent[S, Z] <= 0, Return[1, Module]];
  sf = Times @@ (First /@ Select[tragerFactorList[S], !FreeQ[#[[1]], Z] &]);
  tragerMonic[sf, Z]];

residueSupport::usage = "residueSupport[K, B, nrm, Dn, alpha, Z] is D_alpha = gcd(Dn, Norm(alpha Dn' - G)) over K: the factor of Dn under the places where (G/Dn')(P) = alpha. Building delta_alpha over D_alpha instead of Dn keeps branch points that carry other (zero) values out of it, so the ramification exponent e is 1 whenever the places of alpha are unramified.";
residueSupport[K_Association, B_Association, nrm_, Dn_, alpha_, Z_Symbol] :=
  kMonic[K, kGCD[K, kc[K, Dn], kc[K, nrm /. Z -> alpha], B["x"]], B["x"]];


(* -------------------------------------------------------------------------- *)
(* The logarithmic part: two constructions, as for radical curves            *)
(* (Pipeline.m, tragerComponentLogPart).                                      *)
(*                                                                            *)
(* Q-BASIS (generalBasisLogPart): over the field of ALL residues -- the       *)
(* splitting field of R(Z) -- the residue divisor Sum_alpha alpha delta_alpha *)
(* is split along a Q-basis of the residues' span; complete (a divisor of     *)
(* infinite order there is a certificate), but the splitting field of an      *)
(* irreducible factor of degree d may have degree d!: 720 for the genus-0     *)
(* y^3 - y = x and (3x - 1)/((2x^2 + 2x + 2) y), which FriCAS does in 0.2 s.  *)
(*                                                                            *)
(* ORBIT (generalOrbitLogPart): one Galois orbit of residues at a time.  For  *)
(* each irreducible factor q of R over Q, over K = Q(gamma) = Q[Z]/(q) only,  *)
(* delta_gamma (residueDivisorIdeal) has degree kappa and                      *)
(*     n delta_gamma - kappa (z - c)_0              (degree 0)                *)
(* with c an integer off the poles of the remainder.  If it is principal,     *)
(* div(u_gamma), the term (1/n) RootSum[q, # Log[u(#)] &] has residue gamma   *)
(* r_p at every place p of delta_gamma (ord_p u = n r_p), and at a place over *)
(* z = c (ramification e_p) the residue -(e_p/n) Sum_gamma gamma kappa_gamma  *)
(* = 0: the residues of the remainder sum to zero.  So when every orbit       *)
(* divisor is principal the construction is complete, and a nonzero          *)
(* remainder minus it is a nonzero holomorphic differential: a certificate.   *)
(* Genus 0: every degree-0 divisor is principal, the orbits always close.     *)
(* Positive genus: an orbit divisor may have infinite order while the Q-basis *)
(* combinations are torsion (residues with Q-linear relations), so a         *)
(* non-principal orbit is NOT a certificate: the Q-basis construction runs.   *)
(* -------------------------------------------------------------------------- *)

generalLogPart::usage = "generalLogPart[B, r, Y] is the logarithmic part of the Hermite remainder r on the general record B, as expressions in B[\"x\"] and Y: {{coef, arg}, ...} (coef Log[arg]) and {{coef, RootSum[q, Function[# Log[arg]]], \"RootSum\"}, ...}, the sum checked exactly against r. Chooses between the orbit construction (generalOrbitLogPart, over Q(gamma) one factor of R at a time) and the Q-basis one (generalBasisLogPart, over the splitting field) as the radical path does. Throws a NonElementary certificate when the remainder is a nonzero holomorphic differential, the residual of a complete construction is nonzero, or (positive genus) a residue divisor has infinite order.";
generalLogPart[B_Association, r_List, Y_Symbol] := Module[
  {F0 = baseField[], x = B["x"], Dn, G, Z = Unique["Z"], R, nrm, degs, crude, basisFirst, attempt, orb},
  Dn = commonDenominator[r, x];
  G = kc[F0, Together[# Dn]] & /@ r;
  nrm = generalResidueNorm[F0, B, G, Dn, Z];
  R = residueFromNorm[B, nrm, Dn, Z];
  If[R === 1, throwNonElementary["the Hermite remainder is a nonzero holomorphic differential (no residues)"]];
  degs = Exponent[#, Z] & /@ (First /@ Select[tragerFactorList[R], !FreeQ[#[[1]], Z] &]);
  crude = Times @@ (Factorial /@ degs);
  (* the same policy as tragerComponentLogPart: genus 0 takes the orbits      *)
  (* unless the splitting field is tiny (simplest logands); positive genus    *)
  (* takes the complete Q-basis construction unless it is hopeless           *)
  basisFirst = Max[degs] === 1 || If[B["genus"] === 0, Max[degs] <= 2 && crude <= 8, crude <= 5040];
  (* a certificate first when the field of all residues may be larger than
     that of one: trace functionals over Q(gamma) (throws, or no verdict) *)
  If[B["genus"] =!= 0 && crude > Max[degs], generalTraceCertificate[B, r, Dn, G, nrm, R, Z]];
  If[basisFirst,
    attempt = catchTrager[generalBasisLogPart[B, r, Dn, G, nrm, R, Z]];
    If[!tragerFailQ[attempt], Return[tragerLogExpressions[attempt[[1]], B, attempt[[2]], Y], Module]];
    If[!tragerRetryableQ[attempt] || Max[degs] === 1, Throw[attempt, "TragerFail"]]];
  orb = generalOrbitLogPart[B, r, Dn, G, nrm, R, Z];
  If[orb =!= $Failed, Return[generalOrbitExpressions[B, orb, Z, Y], Module]];
  If[B["genus"] === 0, throwInternal["generalGenus0DivisorNotPrincipal"]];
  If[basisFirst, Throw[attempt, "TragerFail"]];
  attempt = generalBasisLogPart[B, r, Dn, G, nrm, R, Z];
  tragerLogExpressions[attempt[[1]], B, attempt[[2]], Y]];

generalOrbitLogPart::usage = "generalOrbitLogPart[B, r, Dn, G, nrm, R, Z] is the orbit construction (see the comment above): {{q, K, gamma, u}, ...}, one entry per monic irreducible factor q of R over Q, with K = Q(gamma) = Q[Z]/(q) and div(u) = n delta_gamma - kappa (z - c)_0, the term being (1/n) Sum_{q(gamma) = 0} gamma Log[u(gamma)]; checked exactly against r by traces (a nonzero residual is a NonElementary certificate: the construction is complete). $Failed when some orbit divisor is not principal.";
generalOrbitLogPart[B_Association, r_List, Dn_, G_List, nrm_, R_, Z_Symbol] := Module[
  {F0 = baseField[], x = B["x"], m = B["m"], disc, c, facs, out, acc},
  disc = curveDiscriminant[F0, B];
  c = firstOrdinaryInteger[{Dn}, x];
  facs = tragerMonic[#, Z] & /@ (First /@ Select[tragerFactorList[R], !FreeQ[#[[1]], Z] &]);
  out = Catch[
    Map[Function[q, Module[{K, gamma, Da, delta, kappa, Ik, u},
      If[Exponent[q, Z] === 1,
        K = F0; gamma = -Coefficient[q, Z, 0],
        With[{fr = kauersFieldOfRoot[q, Z]}, K = fr["F"]; gamma = fr["gamma"]]];
      Da = residueSupport[K, B, nrm, Dn, gamma, Z];
      delta = residueDivisorIdeal[K, B, G, Dn, Da, gamma,
        If[kDeg[K, kGCD[K, Da, kc[K, disc], x], x] <= 0, 1, m]];
      kappa = idealNormDegree[K, B, delta];
      Ik = idealPower[K, B, delta, m];
      Ik = <|"M" -> Ik["M"], "den" -> kc[K, Ik["den"] (x - c)^kappa]|>;
      u = principalGenerator[K, B, Ik];
      If[u === None, Throw[$Failed, "generalOrbit"]];
      {q, K, gamma, u}]], facs],
    "generalOrbit"];
  If[out === $Failed, Return[$Failed, Module]];
  (* r - Sum_q (1/n) Tr_{K/Q}(gamma u'/u) *)
  acc = r;
  Do[
    With[{K = o[[2]], L = afScale[o[[2]], o[[3]]/m, afTimes[o[[2]], B, afD[o[[2]], B, o[[4]]],
                                    rationalElementInverse[o[[2]], B, o[[4]]]]]},
      acc = afMinus[F0, acc, If[Exponent[o[[1]], Z] === 1, L, generalTraceToQ[K, L]]]],
    {o, out}];
  If[!afZeroQ[F0, acc],
    throwNonElementary["the remainder minus the logarithmic part is a nonzero holomorphic differential"]];
  out];

generalTraceToQ::usage = "generalTraceToQ[K, L] is the coordinatewise trace from K = Q[t]/(mu) down to Q of the element L (coordinates rational functions over K): Sum_j c_j Tr(t^j), the power sums by the companion matrix.";
generalTraceToQ[K_Association, L_List] := Module[{t = K["t"], d, tr},
  d = Exponent[K["mu"], t];
  tr = With[{comp = companionMatrix[K["mu"], t]}, Table[Tr[MatrixPower[comp, j]], {j, 0, d - 1}]];
  Table[With[{nd = rcNumDen[K, L[[i]]]},
      Together[(PadRight[CoefficientList[nd[[1]], t], d] . tr)/nd[[2]]]],
    {i, Length[L]}]];

generalOrbitExpressions::usage = "generalOrbitExpressions[B, orb, Z, Y] presents the orbit terms of generalOrbitLogPart in B[\"x\"] and Y: {gamma/n, u} for a rational residue, {1/n, RootSum[q, Function[# Log[u(#)]]], \"RootSum\"} otherwise.";
generalOrbitExpressions[B_Association, orb_List, Z_Symbol, Y_Symbol] := Map[
  Function[o, With[{q = o[[1]], K = o[[2]], m = B["m"]},
    If[Exponent[q, Z] === 1,
      {o[[3]]/m, Together[afToY[B, o[[4]], Y]]},
      With[{qf = q /. Z -> Slot[1],
            body = Slot[1] Log[Together[afToY[B, o[[4]], Y]] /. K["t"] -> Slot[1]]},
        {1/m, RootSum[Function[qf], Function[body]], "RootSum"}]]]],
  orb];

generalBasisLogPart::usage = "generalBasisLogPart[B, r, Dn, G, nrm, R, Z] is the Q-basis construction over the field of all residues: {F, {{c_j, u_j}, ...}} with r = Sum c_j du_j/u_j checked exactly (F the splitting field of R). Throws a NonElementary certificate when the residual of the complete construction is nonzero, and, in positive genus, decides torsion by reduction modulo two good primes (TorsionGeneral.m): a residue divisor of infinite order is a NonElementary certificate.";
generalBasisLogPart[B_Association, r_List, Dn_, G_List, nrm_, R_, Z_Symbol] := Module[
  {F0 = baseField[], x = B["x"], m = B["m"], t = Unique["t"], rf, K, qb,
   deltas, logs = {}, Ij, Nj, u, disc, mds, ctx},
  rf = residueField[R, Z, t];
  K = rf["F"];
  qb = qBasis[K, rf["roots"]];
  (* each delta_alpha over D_alpha, the part of Dn under the places of value
     alpha; ramification over D_alpha only when it meets the discriminant *)
  disc = curveDiscriminant[F0, B];
  deltas = Table[
    With[{Da = residueSupport[K, B, nrm, Dn, al, Z]},
      residueDivisorIdeal[K, B, G, Dn, Da, al,
        If[kDeg[K, kGCD[K, Da, kc[K, disc], x], x] <= 0, 1, m]]],
    {al, rf["roots"]}];
  (* the reductions mod two good primes, computed once, on demand: most
     residue divisors are principal outright (genus 0, or a principal one) *)
  mds = None;
  ctx = <|"B" -> B, "r" -> r, "Dn" -> Dn, "K" -> K, "roots" -> rf["roots"], "R" -> R, "Z" -> Z,
          "degs" -> (idealNormDegree[K, B, #] & /@ deltas)|>;
  Do[
    Ij = idealUnit[B];
    Do[If[qb["coeffs"][[i, j]] =!= 0,
         Ij = idealTimes[K, B, Ij, idealPower[K, B, deltas[[i]], qb["coeffs"][[i, j]]]]],
       {i, Length[deltas]}];
    Nj = 1; u = principalGenerator[K, B, Ij];
    If[B["genus"] === 0 && u === None, throwInternal["generalGenus0DivisorNotPrincipal"]];
    (* positive genus, not principal: the only possible order N from two good
       primes ([T] Ch 6 Sec 3, TorsionGeneral.m), then one exact test of N delta *)
    If[u === None,
      If[mds === None, mds = catchTrager[generalGoodPrimes[ctx, 2]]];
      If[tragerFailQ[mds],
        (* no frame mod p: a curve whose monodromy has no n-cycle (the
           biquadratic sqrt(x^2 + sqrt(x^4 + 1))) never has an inert fibre.
           No order N can be derived; the small multiples are tried exactly
           (an antiderivative found so is verified), and otherwise the
           decline stands -- never a certificate *)
        If[!tragerRetryableQ[mds], Throw[mds, "TragerFail"]];
        Nj = SelectFirst[Range[2, 12], principalGenerator[K, B, idealPower[K, B, Ij, #]] =!= None &, None];
        If[Nj === None, Throw[mds, "TragerFail"]];
        u = principalGenerator[K, B, idealPower[K, B, Ij, Nj]],
        Nj = generalTorsionOrder[ctx, mds, qb["coeffs"][[All, j]]];
        generalTorsionScreen[ctx, mds, qb["coeffs"][[All, j]], Nj];
        If[Nj > 1, u = principalGenerator[K, B, idealPower[K, B, Ij, Nj]]];
        If[u === None,
          throwNonElementary["residue divisor of infinite order: N delta is not principal for the only possible order N",
            <|"N" -> Nj, "Primes" -> (#["p"] & /@ mds)|>]]]];
    AppendTo[logs, {kc[K, qb["basis"][[j]]/Nj], u}],
    {j, Length[qb["basis"]]}];
  If[!afZeroQ[K, logSumResidual[K, B, r, logs]],
    throwNonElementary["the remainder minus the logarithmic part is a nonzero holomorphic differential"]];
  {K, logs}];

integrateGeneralCurve::usage = "integrateGeneralCurve[f, Fxy, y, x, method] integrates f(x, y) dx on the curve Fxy(x, y) = 0 (Fxy over Q, irreducible, of degree n >= 2 in y; f a rational function of x and y) by Trager's algorithm on the general curve. method is \"Trager\". It returns <|\"Algebraic\" -> v, \"Logs\" -> {{coef, arg}, ...}|>, the integral v + Sum coef Log[arg] as expressions in x and y, or throws NonElementary / Decline / Unimplemented / Internal failures.";
integrateGeneralCurve[f_, Fxy0_, y_Symbol, x_Symbol, method_String] := Module[
  {F = baseField[], Fxy = Expand[Fxy0], n, lc, Fm, yh = Unique["yh"], fm, k, a, z = Unique["z"], Yv = Unique["Yv"],
   g, B, fe, her, v, r, logs, back, Y = Unique["Y"]},
  If[method =!= "Trager", throwUnimplemented["TragerGeneral:method", "general curves: only Method -> \"Trager\" so far"]];
  n = Exponent[Fxy, y];
  If[n < 2, throwInternal["generalCurveDegree"]];
  (* monic in y ([T] Ch 2): yh = lc(x) y, Fm = lc^(n-1) F(x, yh/lc) *)
  lc = Coefficient[Fxy, y, n];
  Fm = Expand[Together[lc^(n - 1) (Fxy /. y -> yh/lc)]];
  fm = Together[f /. y -> yh/lc];
  (* yh grows at most like x^k at infinity: deg a_j <= k (n - j) *)
  k = Max[0, Max[Table[Ceiling[Exponent[Coefficient[Fm, yh, j], x]/(n - j)], {j, 0, n - 1}]]];
  a = generalShiftPoint[Fxy, y, x, Denominator[Together[f]]];
  (* x = a + 1/z, yh = Yv / z^k: g(z, Yv) = z^(n k) Fm(a + 1/z, Yv/z^k) is   *)
  (* monic in Yv (no monic-model blow-up at z = 0), and yh = Yv z^(-k) is   *)
  (* regular over z = infinity (x = a), where z^(-k j) Yv^j is a local       *)
  (* integral basis                                                         *)
  g = Expand[Together[z^(n k) (Fm /. {x -> a + 1/z, yh -> Yv/z^k})]];
  B = generalCurve[g, Yv, z, k];
  If[B["dimL1"] =!= 1,
    throwUnimplemented["TragerGeneral:constantField",
      "general curve not absolutely irreducible (constant field extension, [T] Ch 3)", <|"dimL1" -> B["dimL1"]|>]];
  (* f(x, y) dx = -f(a + 1/z, y) / z^2 dz *)
  fe = elementFromExpr[F, B, Together[-(fm /. {x -> a + 1/z, yh -> Yv/z^k})/z^2], Yv];
  her = hermiteReduce[B, fe];
  v = her["Algebraic"]; r = her["Remainder"];
  If[!differentialRegularAtInfinityQ[F, B, r],
    throwNonElementary["the Hermite remainder has a pole at infinity"]];
  logs = {};
  If[!afZeroQ[F, r], logs = generalLogPart[B, r, Y]];
  (* back: Yv = z^k yh = z^k lc(x) y, z = 1/(x - a) *)
  back = {Y -> (x - a)^(-k) lc y, z -> 1/(x - a)};
  <|"Algebraic" -> Together[afToY[B, v, Yv] /. Yv -> Y /. back],
    "Logs" -> (If[Length[#] === 3,
        {#[[1]], tidyRootSum[#[[2]] /. back, Together], "RootSum"},
        {#[[1]], Together[#[[2]] /. back]}] & /@ logs)|>];

generalAntiderivative::usage = "generalAntiderivative[res] is the expression v + Sum coef Log[arg] + Sum coef RootSum[...] of an integrateGeneralCurve result.";
generalAntiderivative[res_Association] := res["Algebraic"] +
  Total[If[Length[#] === 3, #[[1]] #[[2]], #[[1]] Log[#[[2]]]] & /@ res["Logs"]];
