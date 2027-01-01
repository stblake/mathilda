(* ::Package:: *)

(* ========================================================================== *)
(* Witness.m -- replayable proof witnesses for "not elementary" certificates. *)
(*                                                                            *)
(* A certificate is thrown as tragerFail["NonElementary", reason, info].  A   *)
(* site that can state the hypotheses of the theorem it applies puts          *)
(*     info["witness"] = certificateWitness[kind, data, hypotheses]           *)
(* beside it: the objects the theorem is applied to (data) and the facts the  *)
(* witness does NOT re-prove (hypotheses: "tower of monomials", "Hermite      *)
(* reduction", "Schanuel", "generic parameters", ...).  failToList, the one   *)
(* boundary where a certificate becomes the list Integrate reads, asks        *)
(* certificateCheck before it lets the certificate out:                       *)
(*     "accepted"            the certificate goes out;                        *)
(*     {"rejected", why}     the decider and its witness disagree: Internal,  *)
(*                           never a verdict;                                 *)
(*     {"undecided", why}    the checker could not finish (time, a sample    *)
(*                           point at a pole): no verdict, implementation     *)
(*                           incomplete.                                      *)
(* A certificate without a witness goes out as before; the sites that throw   *)
(* one are counted by tools/check_certificate_witnesses.py, which ratchets    *)
(* them to zero (campaign II, Phase 0, BRONSTEIN_PLAN.md).                    *)
(*                                                                            *)
(* Independence.  The checkers share no code with the deciders beyond the    *)
(* kernel's arithmetic (Together, Resultant, PolynomialGCD, D): the tower     *)
(* derivation, the split into normal and special parts and the constancy test *)
(* are re-implemented here, from the statements in [B] and [SI], so that a    *)
(* canonicalisation bug of the decider (an unreduced coefficient, a renamed   *)
(* generator, a wrong kernel derivative) shows as a rejection.               *)
(* ========================================================================== *)

certificateWitness::usage = "certificateWitness[kind, data, hypotheses] is the witness record <|\"kind\" -> kind, \"data\" -> data, \"hypotheses\" -> hypotheses|> a certificate site puts in the info of throwNonElementary (key \"witness\"): data the objects the theorem is applied to, hypotheses the list of facts the checker takes as given (strings). certificateCheck replays it.";
certificateWitness[kind_String, data_Association, hyps_List : {}] :=
  <|"kind" -> kind, "data" -> data, "hypotheses" -> hyps|>;

certificateRelay::usage = "certificateRelay[r] is the witness of a certificate re-thrown from an inner one: r = {\"not elementary\", reason} returned by an inner public call (a Kummer piece, the algebraic base, Trager inside Bronstein; its witness is read from Trager`$LastCertificate, which failToList set when r came out), or r = tragerFail[\"NonElementary\", reason, info] caught inside (its witness is info[\"witness\"]). Replaying the relay replays the inner witness; a relay of an unwitnessed certificate is unwitnessed. The reduction from the outer integrand to the inner one is the relaying site's own: a hypothesis of the relay.";
certificateRelay[r : {"not elementary", reason_, ___}] := certificateWitness["relay",
  <|"inner" -> r, "innerWitness" -> If[AssociationQ[Trager`$LastCertificate] && Trager`$LastCertificate["Reason"] === reason,
      Trager`$LastCertificate["Witness"], None]|>, {"reduction to the inner integrand"}];
certificateRelay[tragerFail["NonElementary", reason_, info_]] := certificateWitness["relay",
  <|"inner" -> {"not elementary", reason}, "innerWitness" -> If[AssociationQ[info], Lookup[info, "witness", None], None]|>,
  {"reduction to the inner integrand"}];

certificateRelayInfo::usage = "certificateRelayInfo[e, info] is the info association info (default <||>) with the relay witness certificateRelay[e] added under \"witness\".";
certificateRelayInfo[e_, info_ : <||>] := Append[If[AssociationQ[info], info, <||>], "witness" -> certificateRelay[e]];

certificateCheckTime::usage = "certificateCheckTime is the CPU time limit (seconds) of one certificateCheck; past it the check is undecided.";
certificateCheckTime = 30;

certificateCheck::usage = "certificateCheck[w] replays the witness w: \"accepted\", \"unwitnessed\" (a relay of an inner certificate that has no witness), {\"rejected\", why} (the decider's certificate contradicts its witness: an internal error) or {\"undecided\", why} (the checker could not finish). Kinds: \"relay\", \"resultant-radical\" ([B] Prop 2.6 and 2.9 for a component c Y, Y^m = G, over a tower of monomials).";
certificateCheck[w_Association] := Module[{r},
  r = TimeConstrained[Catch[wCheck[Lookup[w, "kind", None], Lookup[w, "data", <||>]], "WitnessCheck"],
    certificateCheckTime, {"undecided", "time limit"}];
  Which[r === "accepted" || r === "unwitnessed" || MatchQ[r, {"rejected" | "undecided", _String}], r,
    True, {"rejected", "malformed checker result"}]];
certificateCheck[_] := {"rejected", "not a witness record"};

wReject::usage = "wReject[why] ends the current witness check with {\"rejected\", why} (Throw to certificateCheck).";
wReject[why_String] := Throw[{"rejected", why}, "WitnessCheck"];
wUndecided::usage = "wUndecided[why] ends the current witness check with {\"undecided\", why} (Throw to certificateCheck).";
wUndecided[why_String] := Throw[{"undecided", why}, "WitnessCheck"];

wCheck::usage = "wCheck[kind, data] is the checker of the witness kind kind on its data: \"accepted\", \"unwitnessed\", {\"rejected\", why} or {\"undecided\", why}. One definition per kind (relay, resultant-radical).";
wCheck[kind_, _] := {"rejected", "unknown witness kind " <> ToString[kind]};

(* ---- relay --------------------------------------------------------------- *)
wCheck["relay", d_Association] := Which[
  !MatchQ[Lookup[d, "inner", None], {"not elementary", __}], {"rejected", "relay of something that is not a certificate"},
  Lookup[d, "innerWitness", None] === None, "unwitnessed",
  True, certificateCheck[d["innerWitness"]]];

(* ---- the tower, re-derived ----------------------------------------------- *)
(* data["monos"] = {{sym, Dsym, kernel}, ...}, bottom to top; Dsym is written *)
(* in x and the symbols below sym.  The derivation is d/dx + Sum Dsym d/dsym. *)
wDerivation::usage = "wDerivation[x, monos][e] is the tower derivation d/dx + Sum Dt d/dt of e, monos = {{t, Dt, kernel}, ...}: the checker's own, independent of Risch`Derivation.";
wDerivation[x_Symbol, monos_List][e_] :=
  Together[D[e, x] + Total[(#[[2]] D[e, #[[1]]]) & /@ monos]];

(* every kernel's derivative, computed on the surface, must be the monomial's *)
(* stated derivative written back: the tower record really is the tower of    *)
(* the integrand's kernels                                                    *)
wCheckKernels::usage = "wCheckKernels[x, monos] rejects the witness unless every monomial's stated derivative Dt, written back on the surface, is the derivative of its kernel.";
wCheckKernels[x_Symbol, monos_List] := Module[{back = (#[[1]] -> #[[3]]) & /@ monos},
  Do[
    If[Length[mo] =!= 3, wReject["a monomial record is not {sym, D, kernel}"]];
    With[{dk = D[mo[[3]], x] /. Exp[a_] :> E^a, ds = (mo[[2]] //. back) /. Exp[a_] :> E^a},
      If[Together[dk - ds] =!= 0,
        If[!TrueQ[PossibleZeroQ[dk - ds]],
          wReject["the stated derivative of " <> ToString[mo[[1]]] <> " is not the derivative of its kernel " <> ToString[mo[[3]], InputForm]]]]],
    {mo, monos}]];

(* Bronstein's SplitFactor ([SI] Lemma 3.5.1): p = pn ps, ps special (every  *)
(* factor divides its derivative), pn normal; by gcds only, no factoring.     *)
wSplitFactor::usage = "wSplitFactor[p, th, Dv] is {pn, ps}, the normal and special parts of the polynomial p in th for the derivation Dv ([SI] Lemma 3.5.1), by gcds only.";
wSplitFactor[p_, th_Symbol, Dv_] := Module[{g1, g2, S, r},
  g1 = PolynomialGCD[p, Numerator[Together[Dv[p]]]];
  g2 = PolynomialGCD[p, D[p, th]];
  S = Together[g1/g2];
  If[!PolynomialQ[Numerator[S], th] || Exponent[Numerator[S], th] <= 0 || !FreeQ[Denominator[S], th], Return[{p, 1}]];
  S = Numerator[S];
  r = wSplitFactor[Together[p/S], th, Dv];
  {r[[1]], S r[[2]]}];

(* Is the rational function c in x, the monomials and the parameters a       *)
(* constant of the derivation?  Over a tower of monomials with constant field *)
(* C (the hypothesis "tower of monomials"), c is constant iff it is free of x *)
(* and the monomials, as a reduced rational function.  The exact answer is    *)
(* confirmed numerically: two rational sample points of (x, monomials) at     *)
(* which c takes different values prove it non-constant.                      *)
wNonConstantQ::usage = "wNonConstantQ[c, vars, params] is True when the rational function c depends on the variables vars (x and the monomials) as a reduced fraction and takes two different values at rational sample points (the parameters fixed): positive evidence that c is not a constant of the derivation.";
wNonConstantQ[c_, vars_List, params_List] := Module[{t = Together[c], pts, vals, pv},
  If[FreeQ[t, Alternatives @@ vars], Return[False]];
  pv = Thread[params -> (Prime[20 + #] / (3 + #) & /@ Range[Length[params]])];
  pts = Table[Thread[vars -> ((Prime[5 + 3 j + #] + 1/(7 + j + #)) & /@ Range[Length[vars]])], {j, 0, 3}];
  vals = Quiet[Check[Together[(t /. pv) /. #], $Failed] & /@ pts];
  vals = Select[vals, NumericQ[#] && FreeQ[#, ComplexInfinity | Indeterminate | DirectedInfinity] &];
  Length[DeleteDuplicates[vals]] >= 2];

(* ---- [B] Prop 2.6 + 2.9 for a component c Y, Y^m = G --------------------- *)
(* data: "x", "theta", "monos" (theta last), "m", "G" (in theta and below),  *)
(* "c" (the Hermite-reduced coefficient), "params".  The residues of c Y at  *)
(* the unramified normal places over Bp = Dn / gcd(Dn, G) are the roots of    *)
(* R(z) = Res_theta((c Dn)^m G - z^m (D Dn)^m, Bp) (up to a factor free of z, *)
(* z = residue: (c Y)^m = c^m G and u'/u = z Dn'/Dn near a simple zero).  If  *)
(* the integral is elementary every residue is constant (Prop 2.9), so a     *)
(* coefficient of the monic R that is not constant is a certificate.          *)
wCheck["resultant-radical", d_Association] := Module[
  {x, th, monos, m, G, c, params, Dv, den, pth, split, Dn, Bp, z, Ex, R, lc, cs, vars},
  {x, th, monos, m, G, c, params} = Lookup[d, {"x", "theta", "monos", "m", "G", "c", "params"}, None];
  If[!MatchQ[x, _Symbol] || !MatchQ[th, _Symbol] || !ListQ[monos] || monos === {} ||
     monos[[-1, 1]] =!= th || !IntegerQ[m] || m < 2, wReject["malformed resultant-radical data"]];
  If[params === None, params = {}];
  wCheckKernels[x, monos];
  Dv = wDerivation[x, monos];
  vars = Prepend[First /@ monos, x];
  (* the normal part of c's denominator in theta must be squarefree: c is a  *)
  (* Hermite remainder ([B] Sec 2.1), else Prop 2.6 does not apply           *)
  den = Denominator[Together[c]];
  If[FreeQ[den, th], wReject["c has no pole in theta: no normal residue to certify"]];
  (* the theta-primitive part of the denominator (its content is a unit of k[theta]) *)
  pth = Together[den/(PolynomialGCD @@ CoefficientList[Expand[den], th])];
  If[!FreeQ[Denominator[pth], th], wReject["malformed denominator of c"]];
  pth = Numerator[pth];
  split = wSplitFactor[Expand[pth], th, Dv];
  Dn = split[[1]];
  If[FreeQ[Dn, th], wReject["the denominator of c has no normal part"]];
  If[!FreeQ[PolynomialGCD[Dn, D[Dn, th]], th], wReject["the normal part of c's denominator is not squarefree (no Hermite remainder)"]];
  Bp = Together[Dn/PolynomialGCD[Dn, Expand[Numerator[Together[G]]]]];
  If[!FreeQ[Denominator[Bp], th], wReject["the gcd with G is not a factor of the normal denominator"]];
  Bp = Numerator[Bp];
  If[FreeQ[Bp, th], wReject["every normal place of c is ramified: no residue there"]];
  z = Unique["Trager`Private`wz"];
  Ex = Expand[Numerator[Together[(Together[c Dn])^m G - z^m Dv[Dn]^m]]];
  R = Together[Resultant[Ex, Bp, th]];
  R = Expand[Numerator[R]];
  If[R === 0 || FreeQ[R, z], wReject["the resultant is zero or free of z"]];
  lc = Coefficient[R, z, Exponent[R, z]];
  cs = Together[#/lc] & /@ CoefficientList[R, z];
  If[AnyTrue[cs, wNonConstantQ[#, vars, params] &], "accepted",
    {"rejected", "every coefficient of the monic residue polynomial is constant: Prop 2.9 gives no certificate"}]];
