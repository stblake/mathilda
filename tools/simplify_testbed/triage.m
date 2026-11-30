(* triage.m -- per-case diagnostics for the Simplify testbed's failures (triage.py).

   stSig[id, f, "F"]      the structural signature of r = D[F, x] - f:
     @@G <TAB> id <TAB> kernels <TAB> xrad <TAB> crad <TAB> nxrad <TAB> leaves
       kernels  the non-arithmetic heads of r, sorted (Log, ArcTan, RootSum, Hypergeometric2F1, ...);
                "Exp" for a power of E with x in its exponent
       xrad     the denominators q of the radicals b^(p/q) whose base contains x ("2,3")
       crad     constant radicals: "none", "flat" (2^(1/3)) or "nested" (a radical in a radical)
       nxrad    the number of distinct radicands that contain x

   stOracle[id, f, "F"]   the oracle ladder: which cheaper mechanism reaches 0 on r.
     @@O <TAB> id <TAB> name-of-first-oracle-that-gives-0 (or "none") <TAB> cpu of that oracle
     Each oracle is held to 5 s CPU; the order is cheapest and most specific first.

   stConfirm[id, f, "F"]  for an UNSOUND case: N[r, 50] at three points.
     @@C <TAB> id <TAB> max |N[r, 50]| over the points (a number, or "nonnumeric") *)
stResidual[f_, s_String] := Module[{F = Quiet[Check[ToExpression[s], $Failed]]},
  If[F === $Failed, $Failed, TimeConstrained[Quiet[D[F, x] - f], 60, $Failed]]];

stArith = {Plus, Times, Power, List, Rational, Complex, Rule, Function, Slot};
stSig[id_String, f_, s_String] := Module[{r = stResidual[f, s], ks, xr, cr, nb},
  If[r === $Failed, Print["@@G\t", id, "\tPARSE\t\t\t0\t0"]; Return[Null]];
  ks = Union[Cases[r, h_Symbol[___] /; !MemberQ[stArith, h] :> ToString[h], {0, Infinity}, Heads -> False],
    If[!FreeQ[r, Power[E, e_] /; !FreeQ[e, x]], {"Exp"}, {}]];
  xr = Union[Cases[r, Power[b_, q_Rational] /; !FreeQ[b, x] :> Denominator[q], {0, Infinity}]];
  nb = Length[Union[Cases[r, Power[b_, q_Rational] /; !FreeQ[b, x] :> b, {0, Infinity}]]];
  cr = Which[
    !FreeQ[r, Power[b_?NumericQ, _Rational] /; !FreeQ[b, Power[_, _Rational]]], "nested",
    !FreeQ[r, Power[_?NumericQ, _Rational]], "flat",
    True, "none"];
  Print["@@G\t", id, "\t", StringRiffle[ks, ","], "\t", StringRiffle[ToString /@ xr, ","], "\t", cr, "\t",
    nb, "\t", LeafCount[r]]];

(* the oracles: name -> function of r; the first that returns 0 names the route *)
stLogFactor[e_] := e /. Log[u_] :> PowerExpand[Log[Factor[u]]];
stOracles = {
  "Together"            -> (Together[#] &),
  "TogetherExtension"   -> (Together[#, Extension -> Automatic] &),
  "ConstantFieldReduce" -> (Together[Internal`ConstantFieldReduce[#]] &),
  "TogetherTrigToExp"   -> (Together[TrigToExp[#]] &),
  "SimplifyTogether"    -> (Simplify[Together[#]] &),
  "LogFactorSimplify"   -> (Simplify[stLogFactor[#]] &),
  "PowerExpandSimplify" -> (Simplify[PowerExpand[#]] &),
  "FunctionExpandSimplify" -> (Simplify[FunctionExpand[#]] &)};
stOracle[id_String, f_, s_String] := Module[{r = stResidual[f, s], hit = "none", tt = 0, t, v},
  If[r === $Failed, Print["@@O\t", id, "\tPARSE\t0"]; Return[Null]];
  Do[
    {t, v} = Timing[TimeConstrained[MemoryConstrained[Quiet[o[[2]][r]], 10^9, $Failed], 5, $Failed]];
    If[v === 0, hit = o[[1]]; tt = t; Break[]],
    {o, stOracles}];
  Print["@@O\t", id, "\t", hit, "\t", tt]];

stConfirm[id_String, f_, s_String] := Module[{r = stResidual[f, s], vs},
  vs = Quiet[N[r /. x -> #, 50] & /@ {37/19, 5/7, 23/11}];
  Print["@@C\t", id, "\t", If[VectorQ[vs, NumberQ], ToString[CForm[N[Max[Abs[vs]], 5]]], "nonnumeric"]]];
