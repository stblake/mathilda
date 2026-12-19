(* ::Package:: *)

(* ========================================================================== *)
(* Conditions.m -- the exceptional parameter locus of an antiderivative over   *)
(*                 Q(params) (Trager parameters, round 2).                    *)
(*                                                                            *)
(* An antiderivative F(x, p) of f(x, p) computed over Q(p) holds at the       *)
(* generic point: D_x F - f is zero as a function of (x, p).  At a special    *)
(* value p = s it can fail: a coefficient of F has a pole there, a radicand   *)
(* stops being squarefree, a radical of a parameter degenerates (Sqrt[a] at   *)
(* a = 0).  GenericConditions[f, F, x] lists polynomials c_1(p), ..., c_m(p)  *)
(* with this property: at every s with all c_i(s) != 0, F(x, s) is an         *)
(* antiderivative of f(x, s) (Theorem C, docs/notes/TRAGER_PARAMETERS.md,     *)
(* section 13.3).                                                             *)
(*                                                                            *)
(* The ATOMS of an expression are the subexpressions at which a value can be  *)
(* singular or branched: the base of a negative or fractional power and the   *)
(* argument of Log, ArcTan or ArcTanh.  Every flat radical b^(k/q) is named   *)
(* s_b^k with s_b^q = b, so an atom is a rational function N/D of x, p and    *)
(* the names, N and D reduced modulo the relations.  The locus collects:      *)
(*   - an atom free of x (Sqrt[a], 1/(4 + a)): N and D;                       *)
(*   - an atom depending on x: the content of N and of D (the gcd of their   *)
(*     coefficients in x and the names).  At a point off its zeros N(x, s)   *)
(*     and D(x, s) are nonzero reduced polynomials, hence nonzero functions  *)
(*     on the curve (y^q - b irreducible, below);                            *)
(*   - the flat radicands b(x, p): the leading and trailing coefficients in *)
(*     x of their numerators and denominators and of the radical-free        *)
(*     denominator of f; and, on a GCD-FREE BASE beta_1, ..., beta_k of all  *)
(*     these polynomials (squarefree, primitive in x, pairwise coprime over  *)
(*     Q(p), every one of them c(p) Prod beta_j^e_j), the leading            *)
(*     coefficient and the discriminant in x of every beta_j and the         *)
(*     resultant of every pair.  Off their zeros the beta_j keep their       *)
(*     degrees, stay squarefree and pairwise coprime, so every radicand keeps *)
(*     its squarefree profile (its exponents e_j): y^q - b stays irreducible  *)
(*     and the radicals multiplicatively independent (Kummer: both are read   *)
(*     off the exponent vectors modulo q).  A radicand that is not            *)
(*     squarefree ((x - a)^2 (x - b), discriminant identically 0) and a       *)
(*     collision between denominators (Sqrt[x/(x - a)] beside                 *)
(*     Sqrt[x/(x - b)], a = b) are both seen there;                          *)
(*   - a RootSum[q, Function[g]]: the leading coefficient and the             *)
(*     discriminant in Z of q (its roots stay simple and finite), and for     *)
(*     every atom h(Z, x) of g the resultant in Z of q with the leading       *)
(*     coefficient in x of N and of D (no root makes h identically 0 or      *)
(*     infinite).                                                             *)
(* Off the union of their zeros every atom of F and f is analytic and nonzero *)
(* at (x0, s) for x0 off a nowhere dense set, so D_x F - f, zero at the       *)
(* generic points of a neighbourhood of (x0, s), is zero at (x0, s).          *)
(*                                                                            *)
(* Scope: flat radicals only (a nested radical's reduction is a tower, whose  *)
(* relations the content test above does not see), and at most one radical   *)
(* of the parameters (its principal value on its cut is the limit from       *)
(* Im c > 0, which one parameter path realises for one constant radical, not  *)
(* in general for several).  Outside it: None, the generic convention.        *)
(* ========================================================================== *)

condFlatRadicalQ::usage = "condFlatRadicalQ[b] is True when the radicand b holds no radical.";
condFlatRadicalQ[b_] := FreeQ[b, Power[_, _Rational]];

condAtoms::usage = "condAtoms[e] is the list of atoms of e outside its RootSums: the bases of the fractional and negative integer powers and the arguments of Log, ArcTan and ArcTanh.";
condAtoms[e_] := With[{g = e /. RootSum[__] -> 0},
  DeleteDuplicates[Join[
    Cases[{g}, Power[b_, r_Rational] :> b, {0, Infinity}],
    Cases[{g}, Power[b_, r_Integer /; r < 0] :> b, {0, Infinity}],
    Cases[{g}, (Log | ArcTan | ArcTanh)[u__] :> Sequence[u], {0, Infinity}]]]];

condNamed::usage = "condNamed[h, rad] is {N, D, ok}: h with each flat radical b^r written as s_b^(r q_b) (rad: the association b -> {s_b, q_b}), over a common denominator, N and D reduced modulo s_b^q_b = b; ok is False when h holds anything else (a function, a nested radical).";
condNamed[h_, rad_Association] := Module[{g, t, n, d, red},
  g = h /. Power[b_, r_Rational] /; KeyExistsQ[rad, b] :> rad[b][[1]]^(r rad[b][[2]]);
  If[!FreeQ[g, Power[_, _Rational] | Log | ArcTan | ArcTanh | RootSum | Function], Return[{0, 0, False}, Module]];
  t = Together[g];
  red = Function[p, Module[{r = Expand[p]},
    Do[With[{s = v[[1]], q = v[[2]], b = k},
        r = Expand[r /. s^e_Integer /; e >= q :> b^Quotient[e, q] s^Mod[e, q]]],
      {k, Keys[rad]}, {v, {rad[k]}}];
    Together[r]]];
  n = red[Numerator[t]]; d = red[Denominator[t]];
  (* a reduction through a rational radicand can bring a denominator back *)
  t = Together[n/d];
  {Numerator[t], Denominator[t], True}];

condContent::usage = "condContent[p, ps] is the content of the polynomial p in all variables but the parameters ps (the gcd of its coefficients), a polynomial in ps; p itself when it involves only ps.";
condContent[p_, ps_List] := Module[{vs = Complement[Variables[p], ps], cs},
  If[vs === {}, Return[p, Module]];
  cs = DeleteCases[Flatten[{CoefficientList[p, vs]}], 0];
  If[cs === {}, 0, PolynomialGCD @@ cs]];

condFactors::usage = "condFactors[polys, ps] are the distinct irreducible factors involving the parameters ps of the polynomials polys (rational functions are read through their numerator and denominator), each primitive with a positive leading coefficient.";
condFactors[polys_List, ps_List] := Module[{ps2, fs},
  ps2 = Flatten[{Numerator[#], Denominator[#]} & /@ (Together /@ polys)];
  fs = Flatten[Function[p, If[p === 0 || NumberQ[p] || !PolynomialQ[p, ps], {},
        First /@ Select[FactorList[p], !FreeQ[#[[1]], Alternatives @@ ps] &]]] /@ ps2];
  fs = Function[p, With[{pp = Expand[p/First[FactorTermsList[p]]]},
      If[First[CoefficientRules[pp, ps]][[2]] < 0, -pp, pp]]] /@ fs;
  DeleteDuplicates[fs]];

condPrimitiveX::usage = "condPrimitiveX[p, x] is the primitive part in x of the polynomial p (p divided by the gcd of its coefficients in x, those being polynomials in the other variables), normalised to a positive leading numerical coefficient; 1 when p is free of x.";
condPrimitiveX[p_, x_Symbol] := Module[{q = Expand[p], c},
  If[FreeQ[q, x], Return[1, Module]];
  c = PolynomialGCD @@ CoefficientList[q, x];
  q = Expand[Cancel[q/c]];
  If[First[CoefficientRules[q]][[2]] < 0, Expand[-q], q]];

condGcdFreeBase::usage = "condGcdFreeBase[polys, x] is a gcd-free base of the polynomials polys in x (and the parameters): a list of polynomials beta_j, each squarefree in x, primitive in x and of positive degree, pairwise coprime, such that every element of polys is a factor free of x times a product of powers of the beta_j. The factors of the squarefree decompositions first, then a pair with a common factor g is replaced by its two cofactors and g until no pair has one (each step lowers the total degree).";
condGcdFreeBase[polys_List, x_Symbol] := Module[{L, i, j, g, found},
  (* the squarefree DECOMPOSITION, not the squarefree part: x^2 (x - 1)^3
     must give x and x - 1 apart, or the base loses the multiplicities *)
  L = DeleteDuplicates[DeleteCases[condPrimitiveX[#, x] & /@
    Flatten[Function[p, First /@ Select[FactorSquareFreeList[p], !FreeQ[#[[1]], x] &]] /@
      Select[Expand /@ polys, !FreeQ[#, x] &]], 1]];
  found = True;
  While[found,
    found = False;
    Do[
      g = PolynomialGCD[L[[i]], L[[j]]];
      If[!FreeQ[g, x],
        L = DeleteDuplicates[DeleteCases[condPrimitiveX[#, x] & /@
              Join[Delete[L, {{i}, {j}}], {Cancel[L[[i]]/g], Cancel[L[[j]]/g], g}], 1]];
        found = True; Break[]],
      {i, Length[L]}, {j, i + 1, Length[L]}]];
  L];

(* GenericConditions::usage is set in Trager.m (a public symbol of Trager`) *)
GenericConditions[f_, F_, x_Symbol] := Module[{ps, all, rads, consts, rad, polys = {}, nd, den, pxs, base, z, qn},
  ps = tragerParamsOf[{f, F}, x];
  If[ps === {}, Return[{}, Module]];
  all = DeleteDuplicates[Cases[{f, F}, Power[b_, _Rational] :> b, {0, Infinity}]];
  If[!AllTrue[all, condFlatRadicalQ], Return[None, Module]];
  (* radicals of the PARAMETERS: a numeric radical (Sqrt[3]) has no special
     locus and does not count against the one-radical scope *)
  consts = Select[all, FreeQ[#, x] && !FreeQ[#, Alternatives @@ ps] &];
  If[Length[DeleteDuplicates[Together /@ consts]] > 1, Return[None, Module]];
  rads = Select[all, !FreeQ[#, x] &];
  rad = Association[(# -> {Unique["cs"], LCM @@ Cases[{f, F}, Power[#, r_Rational] :> Denominator[r], {0, Infinity}]}) & /@ all];
  (* atoms outside the RootSums *)
  Do[
    nd = condNamed[h, rad];
    If[!nd[[3]], Return[None, Module]];
    polys = Join[polys, If[FreeQ[h, x] && FreeQ[nd[[1 ;; 2]], Alternatives @@ (First /@ Values[rad])],
      nd[[1 ;; 2]], condContent[#, ps] & /@ nd[[1 ;; 2]]]],
    {h, DeleteDuplicates[Join[condAtoms[F], condAtoms[f]]]}];
  (* radicands and the radical-free denominator of f: degrees, and the
     squarefree profile of all of them together, read on a gcd-free base
     (condGcdFreeBase) -- a discriminant of a radicand that is not squarefree
     is identically 0, and a resultant of numerators alone misses two
     radicands that share a factor of their denominators *)
  den = Denominator[Together[f /. Power[_, _Rational] -> 1]];
  pxs = Select[Join[Flatten[{Numerator[#], Denominator[#]} & /@ (Together /@ rads)], {den}], !FreeQ[#, x] &];
  Do[polys = Join[polys, {Coefficient[p, x, Exponent[p, x]], Coefficient[p, x, 0]}], {p, pxs}];
  base = condGcdFreeBase[pxs, x];
  Do[
    AppendTo[polys, Coefficient[base[[i]], x, Exponent[base[[i]], x]]];
    If[Exponent[base[[i]], x] >= 2, AppendTo[polys, Discriminant[base[[i]], x]]];
    Do[AppendTo[polys, Resultant[base[[i]], base[[j]], x]], {j, i + 1, Length[base]}],
    {i, Length[base]}];
  (* RootSums: simple finite roots, and no root kills an atom of the summand *)
  Do[
    z = Unique["cz"];
    With[{qz = Together[rs[[1]][z]], body = rs[[2]][z]},
      qn = Numerator[qz];
      If[!PolynomialQ[qn, z] || !FreeQ[qn, x] || Exponent[qn, z] < 1, Return[None, Module]];
      polys = Join[polys, {Coefficient[qn, z, Exponent[qn, z]], Denominator[qz]}];
      If[Exponent[qn, z] >= 2, AppendTo[polys, Discriminant[qn, z]]];
      Do[
        nd = condNamed[h, rad];
        If[!nd[[3]], Return[None, Module]];
        Do[With[{lc = If[FreeQ[p, x], p, Coefficient[p, x, Exponent[p, x]]]},
            If[!FreeQ[lc, Alternatives @@ (First /@ Values[rad])],
              (* a radical in the leading coefficient: its content *)
              AppendTo[polys, Resultant[condContent[lc, Append[ps, z]], qn, z]],
              If[!FreeQ[lc, z], AppendTo[polys, Resultant[lc, qn, z]], AppendTo[polys, lc]]]],
          {p, nd[[1 ;; 2]]}],
        {h, condAtoms[body]}]],
    {rs, Cases[{F}, RootSum[q_Function, g_Function] :> {q, g}, {0, Infinity}]}];
  tragerVerboseValue[1, "GenericConditions (the exceptional parameter locus)",
    condFactors[Select[polys, FreeQ[#, x] && FreeQ[#, Alternatives @@ (First /@ Values[rad])] &], ps]]];
