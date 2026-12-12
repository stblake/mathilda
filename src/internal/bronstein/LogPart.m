(* ::Package:: *)

(* ========================================================================== *)
(* LogPart.m -- the logarithmic part of a component and its weight-1 form.    *)
(*                                                                            *)
(* L = Sum_j (beta_j/N_j) Log[u_j] has the residues of the component c Y      *)
(* ([B] Prop 2.13).  Its derivative has coordinates on every basis element;   *)
(* the component lives in coordinate 1 (weight 1 under sigma: Y -> zeta Y).   *)
(* The weight-1 projection L1 = (1/m) Sum_k zeta^-k sigma^k(L) has the same   *)
(* residues and derivative = coordinate 1 of L'.  The coordinate-0 part of    *)
(* u'/u is (1/m) Norm(u)'/Norm(u) (the trace of a logarithmic derivative), so *)
(* when coordinates 2..m-1 of L' vanish (always for m = 2),                   *)
(*     L1 = Sum_j (beta_j/N_j) (Log[u_j] - (1/m) Log[Norm(u_j)]),            *)
(* for m = 2 the familiar (beta/(2N)) Log[u/sigma(u)].                        *)
(* The remainder c - [L']_1 is then the algebraic part's right-hand side.     *)
(* ========================================================================== *)

brAfD::usage = "brAfD[T, cv, F, B, u] is the TOWER derivative of the element u (coordinates on the basis w_i = Y^i/d_i of B over F): (D u_i + u_i (i s - D d_i/d_i)), s = cv[\"s\"].";
brAfD[T_Association, cv_Association, F_Association, B_Association, u_List] := Module[{s = cv["s"]},
  Table[rc[F, brD[T, u[[i + 1]]] + u[[i + 1]] (i s - brD[T, B["d"][[i + 1]]]/B["d"][[i + 1]])], {i, 0, B["m"] - 1}]];

brLogDerivative::usage = "brLogDerivative[T, cv, F, B, u] is u'/u (tower derivative) as a coordinate list.";
brLogDerivative[T_Association, cv_Association, F_Association, B_Association, u_List] :=
  afTimes[F, B, brAfD[T, cv, F, B, u], rationalElementInverse[F, B, u]];

brLogPartDerivative::usage = "brLogPartDerivative[T, cv, F, B, terms] is Sum c (u'/u) over the log terms {{c, u}, ...} (coordinate list).";
brLogPartDerivative[T_Association, cv_Association, F_Association, B_Association, terms_List] :=
  Fold[afPlus[F, #1, afScale[F, #2[[1]], brLogDerivative[T, cv, F, B, #2[[2]]]]] &, afZero[B], terms];

brNormalizeGenerator::usage = "brNormalizeGenerator[F, B, u, vars] divides the generator u (coordinates over F) by the common content of its coordinates -- the lcm of their denominators over the gcd of their numerators, a polynomial in vars (x, the tower symbols, theta) and the residue-field generator. The weight-1 log term Log[u] - (1/m) Log[Norm(u)] is unchanged by scaling u by any element of k(theta) (Log[g] and (1/m) Log[g^m] cancel), so this only shrinks the answer.";
brNormalizeGenerator[F_Association, B_Association, u_List, vars_List] := Module[{t = Together /@ u, dens, L, nums, g},
  dens = Denominator /@ t;
  L = Fold[PolynomialLCM, 1, dens];
  nums = Expand[Together[# L]] & /@ t;
  g = Fold[PolynomialGCD, 0, Select[nums, # =!= 0 &]];
  If[g === 0, Return[u]];
  rc[F, Together[#/g]] & /@ nums];

brComponentLogPart::usage = "brComponentLogPart[T, cv, c] is the log part of the normal (reduced) component c Y: <|\"terms\" -> {{coef, u, normU}, ...} (L1 = Sum coef (Log[u] - Log[normU]/m), u a coordinate list, normU its norm), \"remainder\" -> c - [L']_1 (in k(theta)), \"F\" -> field, \"B\" -> basis|>. Throws NonElementary from the resultant criterion or a residue divisor of infinite order, Decline when special-place residues are nonzero (not yet supported) or a residue/specialization step is undecided.";
brComponentLogPart[T_Association, cv_Association, c_] := Module[
  {nr, spec, rs, F, B, terms = {}, Nj, u, Lp, rem, vars},
  If[Together[c] === 0, Return[<|"terms" -> {}, "remainder" -> 0, "F" -> None, "B" -> cv["B"]|>]];
  nr = brNormalResidues[T, cv, c];
  spec = If[T["kind"] === "Log", brLogInfinityResidues[T, cv, c], brExpSpecialResidues[T, cv, c]];
  brVerbose[1, "residues: nonzero-residue polynomial P(z) and the special places ([B] Def 2.10, 2.21)", "P(z)" -> nr["P"], "special places" -> spec, "all special residues zero" -> brSpecialResiduesZeroQ[T, spec]];
  If[!brSpecialResiduesZeroQ[T, spec],
    Return[brComponentLogPartSpecial[T, cv, c, nr, spec]]];
  If[nr["P"] === 1, Return[<|"terms" -> {}, "remainder" -> Together[c], "F" -> None, "B" -> cv["B"]|>]];
  (* the field of all residues may be much larger than that of one orbit:
     try one orbit at a time first; $Failed (an orbit divisor of infinite
     order) is not a verdict, the Q-basis construction below decides *)
  If[brOrbitFirstQ[nr],
    With[{orb = brVerboseValue[1, "log part one Galois orbit at a time (brOrbitLogPart; $Failed: not a verdict)", brOrbitLogPart[T, cv, c, nr]]}, If[orb =!= $Failed, Return[orb, Module]]]];
  rs = brResidueSetup[T, cv, c, nr];
  F = rs["Fk"]; B = rs["B"];
  brVerbose[1, "residue field and Q-basis of the residues (residueField, qBasis)", "residues" -> rs["roots"], "Q-basis" -> rs["basis"], "coefficients b_ij" -> rs["coeffs"]];
  Do[
    Nj = brVerboseTrager["torsion order of delta_" <> ToString[j] <> " by specialisation (brTorsionOrder)", brTorsionOrder[T, cv, rs, rs["coeffs"][[All, j]]]];
    u = brVerboseTrager["principal generator of N delta_" <> ToString[j], brPrincipalGenerator[rs, rs["coeffs"][[All, j]], Nj]];
    brVerbose[1, "divisor delta_" <> ToString[j] <> " = Sum_i b_ij Delta(alpha_i): torsion order and principality (Trager's principalGenerator, basis normal at infinity)", "N" -> Nj, "N delta principal" -> (u =!= None), If[brVerboseQ[2] && u =!= None, "generator u" -> u, Sequence @@ {}]];
    If[u === None,
      throwNonElementary["residue divisor is not torsion (N delta not principal at the only possible order N)",
        <|"N" -> Nj|>]];
    u = brNormalizeGenerator[F, B, u, rs["vars"]];
    AppendTo[terms, {kc[F, rs["basis"][[j]]/Nj], u, afNorm[F, B, u]}],
    {j, Length[rs["basis"]]}];
  brLogPartFinish[T, cv, c, F, B, terms, False]];

(* -------------------------------------------------------------------------- *)
(* The log part one Galois orbit of residues at a time (Trager's per-orbit    *)
(* construction, TragerLogTerms.m, on the curve over k(theta)).               *)
(*                                                                            *)
(* For an irreducible factor q of the residue polynomial and gamma a root of  *)
(* q, the orbit divisor                                                       *)
(*     delta_gamma = m Delta(gamma) - kappa (theta - c)_0,                    *)
(* kappa = deg Delta(gamma), c an ordinary integer, has degree 0 and is      *)
(* defined over k(gamma), of degree deg q -- not over the field of all       *)
(* residues (degree 36 for P(z) = Q(z^3), Q quadratic, where deg q = 6).     *)
(* If N delta_gamma = div(u_gamma), the weight-1 log part                     *)
(*     Sum_q Sum_{q(gamma)=0} gamma/(m N_q) (Log[u_gamma] - Log[Norm u]/m)    *)
(* has residue gamma at Delta(gamma); over theta = c the residues sum to      *)
(* -(1/m) Sum gamma kappa_gamma = 0 (the residue theorem: every special-place *)
(* residue is zero on this path).  The automorphism sigma: Y -> omega Y maps  *)
(* Delta(gamma) to Delta(omega gamma); all m of these lie over the roots of   *)
(* A_gamma = gcd(Bp, N^m G - gamma^m Ep^m), which is defined over k(gamma),   *)
(* so Norm(u) = Prod sigma^k(u) is an element of k(gamma)(theta) and omega is *)
(* never adjoined.  An orbit's contribution to the derivative is the trace    *)
(* from k(gamma) of gamma/(m N) [u'/u] (coordinate 0 cancels against the norm *)
(* term); its log terms are RootSums over q.                                  *)
(* -------------------------------------------------------------------------- *)

brOrbitFirstQ::usage = "brOrbitFirstQ[nr] is True when the per-orbit construction should run before the Q-basis one: the residue polynomial nr[\"P\"] has an irreducible factor of degree >= 2 and the crude bound Prod deg(q)! on the degree of the field of all residues exceeds the largest orbit field Max deg(q), or (Phase 4.4) symbolic parameters are present.";
brOrbitFirstQ[nr_Association] := Module[{degs},
  degs = Exponent[#[[1]], nr["z"]] & /@ Select[tragerFactorList[nr["P"]], !FreeQ[#[[1]], nr["z"]] &];
  (* over Q(params) the field of all residues has no numeric embedding to
     present its elements by: the orbits, as RootSums, first (Phase 4.4) *)
  degs =!= {} && Max[degs] >= 2 && (tragerParams =!= {} || Times @@ (Factorial /@ degs) > Max[degs])];

brOrbitTerm::usage = "brOrbitTerm[T, cv, rd, nr, q, refc] is the log term of the orbit of the roots of the monic irreducible factor q(z) of the residue polynomial (residue data rd, brResidueData; reference point theta = refc): <|\"ext\" -> deg q > 1, \"Fk\" -> k(gamma), \"t\" -> the generator (gamma = t, or the rational root), \"coef\" -> gamma/(m N), \"u\" -> generator of N delta_gamma (coordinates over Fk), \"normU\", \"D\" -> the orbit's contribution to the derivative of the weight-1 log part (coordinate list over k(theta), coordinate 0 zero)|>, or $Failed when N delta_gamma is not principal (not a certificate).";
brOrbitTerm[T_Association, cv_Association, rd_Association, nr_Association, q_, refc_] := Module[
  {z = nr["z"], m = cv["m"], B = rd["B"], t = Unique["Bronstein`Private`brTo"], ext, F0, Fk, g, rs, kappa, spec, Nq, I, u, coef, Lp, D},
  ext = Exponent[q, z] > 1;
  If[ext,
    Which[
      (* over Q(params) (Phase 4.4): Q(params)[t]/(q) *)
      tragerParams =!= {}, F0 = extField[t, q /. z -> t]; Fk = brFieldOver[rd["vars"], F0]; g = t,
      tragerAlgConstants === {} || FreeQ[q, Power[b_, _Rational] /; rationalNumberQ[b]],
      F0 = fieldNF[t, q /. z -> t, None];
      Fk = fieldFn[rd["vars"], {t, q /. z -> t, Root[Function[Evaluate[q /. z -> #]], 1]}]; g = t,
      True,
      (* radical constants in q (Phase 4.3b): the absolute field of one root *)
      With[{fr = fieldOfRoot[q, z, t]}, F0 = fr["F"]; Fk = brFieldOver[rd["vars"], F0]; g = fr["gamma"]]],
    F0 = baseField[]; Fk = brFn[rd["vars"]]; g = -Coefficient[q, z, 0]];
  rs = Join[rd, <|"F0" -> F0, "Fk" -> Fk, "roots" -> {g}|>];
  kappa = brPlaceDegree[rs, g];
  spec = <|"res" -> {g}, "b" -> {m}, "ref" -> {"R0", refc, -kappa}|>;
  Nq = brOrbitOrder[T, cv, rs, spec, refc, nr];
  If[Nq === $Failed, Return[$Failed, Module]];
  I = specIdealX[<|"F" -> Fk, "B" -> B, "N" -> rd["N"], "Ep" -> rd["Ep"], "Bp" -> rd["Bp"]|>, scaleSpec[spec, Nq]];
  u = principalGenerator[Fk, B, I];
  If[u === None, Return[$Failed, Module]];
  u = brNormalizeGenerator[Fk, B, u, rd["vars"]];
  coef = g/(m Nq);
  Lp = brLogDerivative[T, cv, Fk, B, u];
  (* the trace of the orbit is down to K0 = Q(constants), not to Q
     (relTrace): an absolute trace adds the conjugate orbit (review of 4.3b) *)
  D = Which[!ext, Together[coef #] & /@ Lp,
    KeyExistsQ[Fk, "rel"], relTrace[Fk, rc[Fk, coef #]] & /@ Lp,
    True, brK0Trace[Fk, rc[Fk, coef #]] & /@ Lp];
  <|"ext" -> ext, "Fk" -> Fk, "t" -> t, "q" -> q, "z" -> z, "coef" -> coef, "u" -> u,
    "normU" -> afNorm[Fk, B, u], "D" -> ReplacePart[D, 1 -> 0]|>];

brOrbitLogPart::usage = "brOrbitLogPart[T, cv, c, nr] is brComponentLogPart one Galois orbit of residues at a time (see above): the rational orbits as ordinary \"terms\" (F None), the others in \"orbits\" (brOrbitTerm records, rendered as RootSums), \"orbitD\" -> the derivative contribution of those (coordinate list over k(theta)), and the remainder c - [L']_1; or $Failed when some orbit divisor has no principal multiple. Declines (as the Q-basis construction does) when coordinates 2..m-1 of L' are nonzero.";
brOrbitLogPart[T_Association, cv_Association, c_, nr_Association] := Module[
  {rd = brResidueData[T, cv, c], th = T["theta"], m = cv["m"], z = nr["z"], refc, facs, recs = {}, r, Dall, Dext},
  refc = firstOrdinaryInteger[Join[{Expand[cv["G"]], rd["E"]}, If[T["kind"] === "Exp", {th}, {}]], th];
  facs = (tragerMonic[#, z] &) /@ (First /@ Select[tragerFactorList[nr["P"]], !FreeQ[#[[1]], z] &]);
  Do[
    r = brOrbitTerm[T, cv, rd, nr, q, refc];
    If[r === $Failed, Return[$Failed, Module]];
    AppendTo[recs, r],
    {q, facs}];
  Dall = Together /@ Total[#["D"] & /@ recs];
  Dext = Together /@ Total[Append[#["D"] & /@ Select[recs, #["ext"] &], Table[0, {m}]]];
  (* weights 2..m-1 vanish by theorem E6e (exact residues, sigma-equivariance) *)
  If[m > 2 && !AllTrue[Dall[[3 ;;]], # === 0 &],
    throwInternal["LogPartWeightNonzero", <|"path" -> "orbit"|>]];
  <|"terms" -> ({#["coef"], #["u"], #["normU"]} & /@ Select[recs, !#["ext"] &]),
    "orbits" -> Select[recs, #["ext"] &], "orbitD" -> Dext,
    "remainder" -> Together[c - Dall[[2]]], "F" -> None, "B" -> cv["B"]|>];

brOrbitLogExpression::usage = "brOrbitLogExpression[B, rec, Y] is the weight-1 log term of the orbit record rec (brOrbitTerm) as {1, RootSum[q, (#/(m N)) (Log[u(#)] - Log[Norm u(#)]/m) &], \"RootSum\"}, u written in the curve generator Y.";
brOrbitLogExpression[B_Association, rec_Association, Y_Symbol] := Module[
  {t = rec["t"], m = B["m"], uY, nU, body, Fk = rec["Fk"]},
  uY = Together[afToY[B, rec["u"], Y]]; nU = Together[rec["normU"]];
  body = rec["coef"] (Log[uY] - Log[nU]/m);
  (* an absolute orbit field (constants): the summand written relative to K0
     in the root symbol z of q, which the RootSum then runs over *)
  If[KeyExistsQ[Fk, "rel"],
    body = relToZ[Fk, rec["coef"]] (Log[relToZ[Fk, uY]] - Log[relToZ[Fk, nU]]/m); t = rec["z"]];
  With[{qf = rec["q"] /. rec["z"] -> Slot[1], bf = body /. t -> Slot[1]},
    {1, RootSum[Function[qf], Function[bf]], "RootSum"}]];

brLogPartFinish::usage ="brLogPartFinish[T, cv, c, F, B, terms, special] checks the log terms {{coef, u, normU}, ...} (coordinates on the theta-basis B over F) of the component c Y and returns the brComponentLogPart Association: coordinates 2..m-1 of L' must vanish (Theorem E6e: an Internal error when they do not, unless special is True -- special-place residues -- where it stays LogPart:weights), and the remainder c - [L']_1 must be free of the residue-field generator (else Internal).";
brLogPartFinish[T_Association, cv_Association, c_, F_Association, B_Association, terms_List, special_ : True] := Module[{Lp, rem},
  Lp = brLogPartDerivative[T, cv, F, B, terms[[All, {1, 2}]]];
  (* Theorem E6e: when the log terms have exactly the residues of c Y at every
     place, the weight-k coordinates (k = 0, 2..m-1) of L' vanish, so a nonzero
     one is an invariant violation.  At special places of an exponential,
     Bronstein's residues (Def 2.21) are not ordinary residues and the theorem
     is not proved there yet: that path keeps the site (a logarithm's special
     residues, at theta = infinity, are ordinary residues of c Y dtheta/eta). *)
  If[B["m"] > 2 && !AllTrue[Lp[[3 ;;]], rcZeroQ[F, #] &],
    If[special,
      throwUnimplemented["LogPart:weights", "log part with special-place residues: components of other weights (m >= 3)"],
      throwInternal["LogPartWeightNonzero", <|"path" -> "Q-basis"|>]]];
  (* c carries the constant field's literal I (Q(i)); L' carries it as the
     residue-field generator: write c in the generator too (fieldSubI), or the
     two never cancel.  The remainder lies in k(theta) with constants in k's
     constant field, so a generator left in it (I = t/2, say) is mapped back to
     its value; only a generator that does not reduce to a constant of the
     field (a Root) is an invariant violation. *)
  rem = rc[F, If[fieldExtQ[F], fieldSubI[F, c], c] - Lp[[2]]];
  If[fieldExtQ[F] && !FreeQ[rem, F["t"]],
    rem = Together[rem /. F["t"] -> F["theta"]];
    If[!FreeQ[rem, Root | F["t"]], throwInternal["brLogPartRemainderNotRational", <|"rem" -> rem|>]]];
  <|"terms" -> terms, "remainder" -> Together[rem], "F" -> F, "B" -> B|>];

brRelevantLocations::usage = "brRelevantLocations[T, locs] keeps the special locations carrying a nonzero residue. Logarithm: those with lambda != 0. Exponential ([B] Def 2.21, pbar the first place above 0): with cbar = the value coefficient at pbar (nonzero only when 0 is unramified with c_0 != 0), every location when cbar != 0, else the unramified ones with c != 0.";
brRelevantLocations[T_Association, locs_List] := Module[{z, cbarNonzero},
  If[T["kind"] === "Log", Return[Select[locs, #["coef"] =!= 0 &]]];
  z = SelectFirst[locs, #["where"] === "zero" &, None];
  cbarNonzero = z =!= None && !z["ramified"] && z["coef"] =!= 0;
  If[cbarNonzero, locs, Select[locs, !#["ramified"] && #["coef"] =!= 0 &]]];

brComponentLogPartSpecial::usage = "brComponentLogPartSpecial[T, cv, c, nr, spec] is brComponentLogPart when some residue at a special place is nonzero: residues at the finite and special places, a Q-basis of all of them, divisors on the shifted frame (brSpecialDivisorIdeal), principal generators mapped back to the theta-basis. Genus 0: every such divisor is principal. Positive genus: the only possible order N by specialization and reduction mod p (brSpecialTorsionOrder, bronstein_extensions.tex E3); N delta not principal is a certificate.";
brSpecialSetup::usage = "brSpecialSetup[T, cv, c, nr, spec] is the data of the log part of the component c Y with nonzero residues at special places: <|\"genus\", \"locs\" (relevant special locations), \"rhoLists\" (the roots rho of z^m - kappa per unramified location), \"finRoots\" (finite residues), \"F0\" / \"Fk\" (the residue field over Q / over k), \"qb\" (Q-basis of all residues, finite then special), \"fr\" (the shifted frame theta = a + 1/u), \"rsF\" (finite residue data in theta for the specialization), \"vars\"|>, or \"Zero\" when every residue vanishes.";
brSpecialSetup[T_Association, cv_Association, c_, nr_Association, spec_Association] := Module[
  {th = T["theta"], m = cv["m"], G = cv["G"], locs, z = nr["z"], polys, Pall, t = Unique["Bronstein`Private`brTau"],
   rf, F0, Fk, vars, finRoots, rhoLists, taus, allRes, qb, tc, N, E, Ep, En, Bp, a, u = Unique["Bronstein`Private`brU"]},
  locs = brRelevantLocations[T, brSpecialLocations[T, cv, spec]];
  If[AnyTrue[locs, !#["ramified"] && #["kappa"] === None &],
    throwUnimplemented["LogPart:special-radical", "residue at a special place over a radical extension of k"]];
  (* the field: finite residues and the m-th roots of every kappa *)
  polys = Join[If[nr["P"] === 1, {}, {nr["P"]}],
    (z^m - #["kappa"]) & /@ Select[locs, !#["ramified"] &]];
  Pall = Expand[Times @@ (First /@ Select[tragerFactorList[Times @@ polys], !FreeQ[#[[1]], z] &])];
  rf = residueField[Pall, z, t];
  F0 = rf["F"];
  vars = Prepend[T["lower"], T["x"]];
  Fk = brFieldOver[vars, F0];
  finRoots = If[nr["P"] === 1, {}, Select[rf["roots"], kc[F0, nr["P"] /. z -> #] === 0 &]];
  rhoLists = MapThread[If[#1["ramified"], {}, Select[rf["roots"], Function[r, kc[F0, r^m - #1["kappa"]] === 0]]] &,
    {locs, locs}];
  taus = kc[F0, #] & /@ brSpecialTaus[T, cv, locs, rhoLists];
  allRes = Join[finRoots, taus];
  If[AllTrue[allRes, # === 0 &], Return["Zero"]];
  qb = qBasis[F0, allRes];
  (* residue data in theta and the frame *)
  tc = Together[c]; N = Expand[Numerator[tc]]; E = Expand[Denominator[tc]];
  Ep = Together[brD[T, E]];
  En = Numerator[Together[First[brSplit[T, E]]]];
  Bp = If[FreeQ[En, th], 1, Expand[Numerator[tragerTogether[En/tragerGCD[En, G]]]]];
  a = firstOrdinaryInteger[Join[{Expand[G], E}, If[T["kind"] === "Exp", {th}, {}]], th];
  If[a === 0, a = firstOrdinaryInteger[{Expand[G] , E, th}, th]];
  <|"genus" -> curveGenus[m, G, th], "locs" -> locs, "rhoLists" -> rhoLists, "finRoots" -> finRoots,
    "F0" -> F0, "Fk" -> Fk, "qb" -> qb, "vars" -> vars,
    "fr" -> brShiftFrame[T, cv, <|"N" -> N, "Ep" -> Ep, "Bp" -> Bp|>, a, u],
    "rsF" -> <|"N" -> N, "E" -> E, "Ep" -> Ep, "Bp" -> Bp, "F0" -> F0, "Fk" -> Fk, "B" -> cv["B"],
      "roots" -> finRoots, "vars" -> vars|>|>];

brComponentLogPartSpecial[T_Association, cv_Association, c_, nr_Association, spec_Association] := Module[
  {th = T["theta"], ss, fr, F, Bth, I, gen, Yh = Unique["Bronstein`Private`brYh"], Y = Unique["Bronstein`Private`brYs"],
   expr, terms = {}, cj, Nj, u, a},
  ss = brSpecialSetup[T, cv, c, nr, spec];
  If[ss === "Zero", Return[<|"terms" -> {}, "remainder" -> Together[c], "F" -> None, "B" -> cv["B"]|>]];
  fr = ss["fr"]; u = fr["u"]; a = fr["a"];
  F = ss["Fk"]; Bth = cv["B"];
  Do[
    cj = ss["qb"]["coeffs"][[All, j]];
    I = brSpecialDivisorIdeal[F, fr, ss["finRoots"], ss["locs"], ss["rhoLists"], cj];
    (* genus 0: every degree-0 divisor is principal; positive genus: the only
       possible order by specialization and reduction mod p (E3) *)
    Nj = If[ss["genus"] === 0, 1, brSpecialTorsionOrder[T, cv, ss["rsF"], fr, ss["locs"], ss["rhoLists"], cj]];
    gen = principalGenerator[F, fr["Bu"], idealPower[F, fr["Bu"], I, Nj]];
    If[gen === None,
      If[ss["genus"] === 0, throwInternal["brGenus0DivisorNotPrincipal"],
        throwNonElementary["residue divisor with special places is not torsion (N delta not principal at the only possible order N)",
          <|"N" -> Nj|>]]];
    (* back to theta: u -> 1/(theta - a), Yh -> Y (theta - a)^(-k) *)
    expr = Together[(afToY[fr["Bu"], gen, Yh] /. {u -> 1/(th - a)}) /. Yh -> Y (th - a)^(-fr["k"])];
    gen = brNormalizeGenerator[F, Bth, afFromY[F, Bth, expr, Y], ss["vars"]];
    AppendTo[terms, {kc[F, ss["qb"]["basis"][[j]]/Nj], gen, afNorm[F, Bth, gen]}],
    {j, Length[ss["qb"]["basis"]]}];
  brLogPartFinish[T, cv, c, F, Bth, terms, T["kind"] === "Exp"]];
