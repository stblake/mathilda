(* trager_form_metrics.m -- shape metrics of an antiderivative, for
   tools/trager_form_compare.py.  Loaded with Get; defines FormCompare`Metrics.

   FormCompare`Metrics[e, x, rhoDefs] prints one line per metric, "@@M key value":
     leaf        LeafCount[e] with every named algebraic number (rhoDefs) written
                 out at each occurrence, as in the system's own input form
     leafNamed   LeafCount with each distinct algebraic number (Root object or
                 named rootOf) counted once, plus its definition once
     nLog        Log terms outside RootSum (an x-dependent argument)
     nAtan       ArcTan / ArcTanh / ArcCot / ArcCoth terms (x-dependent)
     rootSums    the degrees of the RootSum polynomials (each a family of logs)
     fieldMax    the largest degree over Q of the constant field one additive
                 term of the answer needs: its explicit constants (radicals of
                 rationals, I, Root objects, named roots) and, for a RootSum,
                 one root of each irreducible factor of its polynomial
     fieldAll    the degree of the field of ALL the constants together
     presentation  "real" (no I, every Root real, no RootSum), "rootsum"
                 (otherwise real, with RootSum families), "complex"
   rhoDefs is {{rho, p(rho), deg, real}, ...} for the named roots of an
   answer from another system (nested definitions allowed; deg the relative
   degree, real True when the root may be taken real); {} for Mathilda's own
   answers.  The degree of a field is that of MinimalPolynomial of a random
   integer combination of its generators (exact with probability ~1); past
   20 s the product of the generators' degrees is reported instead, marked
   with a trailing "+". *)

FormCompare`terms[e_, x_] := Which[
  Head[e] === Plus, Join @@ (FormCompare`terms[#, x] & /@ List @@ e),
  Head[e] === Times && Count[List @@ e, _Plus] === 1 &&
    FreeQ[Select[List @@ e, Head[#] =!= Plus &], x],
    With[{c = Times @@ Select[List @@ e, Head[#] =!= Plus &]},
      (c #) & /@ FormCompare`terms[First[Cases[List @@ e, _Plus]], x]],
  True, {e}];

FormCompare`radicalQ[a_] := MatchQ[a, Power[b_, _Rational] /; NumericQ[b] && FreeQ[b, Power[_, _Rational] | Root]];

FormCompare`atoms[e_, rhos_] := Union[
  Cases[e, _Root, {0, Infinity}],
  Cases[e /. _Root -> 0, a_Power /; FormCompare`radicalQ[a], {0, Infinity}],
  If[!FreeQ[e /. _Root -> 0, Complex | I], {I}, {}],
  Cases[e, s_Symbol /; MemberQ[rhos, s], {0, Infinity}]];

(* the closure of a set of named roots under "defined over" *)
FormCompare`rhoClosure[rs_List, defs_List] := FixedPoint[
  Union[#, Cases[Cases[defs, {r_ /; MemberQ[#, r], p_, _, _} :> p], s_Symbol /; MemberQ[First /@ defs, s], {0, Infinity}]] &, rs];

FormCompare`degreeOf[{}] := {1, ""};
FormCompare`degreeOf[gens_List] := FormCompare`degreeOf[gens] = Module[{c, mp, t, bound},
  bound = Times @@ (FormCompare`atomDegree /@ gens);
  If[Length[gens] === 1 && Head[First[gens]] === Root, Return[{bound, ""}, Module]];
  If[bound > 512, Return[{bound, "+"}, Module]];
  c = Total[MapIndexed[Prime[#2[[1]] + 3] #1 &, gens]];
  mp = TimeConstrained[Quiet[MinimalPolynomial[c, t]], 10, $Aborted];
  If[PolynomialQ[mp, t] && FreeQ[mp, MinimalPolynomial],
    {Exponent[mp, t], ""},
    {bound, "+"}]];

FormCompare`atomDegree[a_] := Which[
  Head[a] === Root, Exponent[a[[1]][Global`fcT], Global`fcT],
  a === I, 2,
  Head[a] === Power, Denominator[a[[2]]] If[Negative[a[[1]]], 2, 1],
  True, 1];

(* field of one additive term: explicit constants, one root of each RootSum
   polynomial factor, and the named roots (degree = product of relative degrees
   over their closure, times the explicit part) *)
FormCompare`termField[t_, x_, defs_] := Module[{rhos = First /@ defs, rs, rsDeg, ex, d1, rhoDeg, rr},
  rs = Cases[t, RootSum[f_, _] :> f, {0, Infinity}];
  rsDeg = Times @@ (Max[Exponent[#[[1]], Global`fcZ] & /@
      Select[FactorList[#[Global`fcZ]], !FreeQ[#[[1]], Global`fcZ] &]] & /@ rs);
  ex = FormCompare`atoms[t /. RootSum[__] -> 0, rhos];
  rhoDeg = Times @@ Cases[defs, {r_ /; MemberQ[FormCompare`rhoClosure[Select[ex, MemberQ[rhos, #] &], defs], r], _, d_, _} :> d];
  d1 = FormCompare`degreeOf[Select[ex, !MemberQ[rhos, #] &]];
  (* radicals of constant expressions in named roots: a factor Denominator[p] each *)
  rr = Union[Cases[t /. RootSum[__] -> 0, Power[b_, p_Rational] /; FreeQ[b, x] && !NumericQ[b] && !FreeQ[b, Alternatives @@ rhos] :> {b, Denominator[p]}, {0, Infinity}]];
  rhoDeg = rhoDeg Times @@ (Last /@ rr);
  {d1[[1]] rhoDeg rsDeg, If[(rs =!= {} && d1[[1]] > 1) || rr =!= {}, "+", d1[[2]]]}];

FormCompare`realRootQ[r_Root] := TrueQ[Quiet[Abs[Im[N[r, 30]]] < 10^-20]];

FormCompare`Metrics[e0_, x_, defs_List] := Module[
  {e = e0, rhos = First /@ defs, inline, named, roots, ts, fmax, fall, nlog, natan, rsd, cplx, allAtoms},
  inline = e //. (Rule[#[[1]], Global`fcRootOf[#[[2]] /. #[[1]] -> Global`fcVar]] & /@ defs);
  roots = Union[Cases[e, _Root, {0, Infinity}]];
  named = LeafCount[e /. (Rule[#, Global`fcNamed] & /@ roots)] + Total[LeafCount /@ roots] +
    Total[LeafCount[#[[2]]] & /@ defs];
  ts = FormCompare`terms[e, x];
  fmax = MaximalBy[FormCompare`termField[#, x, defs] & /@ ts, First][[1]];
  allAtoms = FormCompare`atoms[e /. RootSum[__] -> 0, rhos];
  fall = FormCompare`termField[e, x, defs];
  nlog = Count[e /. RootSum[__] -> 0, Log[a_] /; !FreeQ[a, x], {0, Infinity}];
  natan = Count[e /. RootSum[__] -> 0, (ArcTan | ArcTanh | ArcCot | ArcCoth)[a__] /; !FreeQ[{a}, x], {0, Infinity}];
  rsd = Cases[e, RootSum[f_, _] :> Exponent[f[Global`fcZ], Global`fcZ], {0, Infinity}];
  cplx = !FreeQ[e /. RootSum[__] -> 0, Complex | I] ||
    AnyTrue[roots, !FormCompare`realRootQ[#] &] ||
    AnyTrue[Cases[defs, {r_, _, _, re_} /; !FreeQ[e, r] :> re], # =!= True &];
  Print["@@M leaf ", LeafCount[inline]];
  Print["@@M leafNamed ", named];
  Print["@@M nLog ", nlog];
  Print["@@M nAtan ", natan];
  Print["@@M rootSums ", InputForm[rsd]];
  Print["@@M fieldMax ", fmax[[1]], fmax[[2]]];
  Print["@@M fieldAll ", fall[[1]], fall[[2]]];
  Print["@@M presentation ", Which[cplx, "complex", rsd =!= {}, "rootsum", True, "real"]]];
