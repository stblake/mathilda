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
(*     denominator of f (the norm over the names of the denominator of f     *)
(*     written in them: its zeros hold every pole of f on every sheet); and,  *)
(*     on a GCD-FREE BASE beta_1, ..., beta_k of all  *)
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
(* Radicals of the parameters.  A parameter p with radicals p^(k/n) of its    *)
(* own (Sqrt[a], a^(3/2) inside a radicand) is first written p = kappa^n:     *)
(* p^(k/n) -> kappa^k, the principal p^(1/n) being one root of kappa^n = p,   *)
(* so the parameter field becomes Q(kappa), rational again, and a radical    *)
(* nested over Sqrt[a] (Sqrt[1/(2 a^(3/2) - a)]) becomes flat over it.  Each  *)
(* radical t = c^(1/q) of the parameters left is a name with t^q = c; an     *)
(* atom holding names is a polynomial P in them, and its condition is the   *)
(* NORM of P over the names (the resultant with Den[c] t^q - Num[c], name by  *)
(* name): nonzero at s, P is nonzero at every choice of the roots, the       *)
(* principal one included.  (The content over the names missed zeros:        *)
(* Log[x]/(Sqrt[a] - 1) was conditioned on a alone, not a - 1.)  A          *)
(* condition in kappa is mapped back by the resultant with kappa^n - p, and *)
(* p itself is kept (the radical's branch point).                            *)
(*                                                                            *)
(* Scope.  Flat radicals only after the kappa step (a nested radical's      *)
(* reduction is a tower, whose relations the content test above does not   *)
(* see).  One radical of the parameters left, with no kappa: Theorem C's     *)
(* path argument (its principal value on its cut is the limit from           *)
(* Im c > 0).  Several, or any after a kappa step: they must be              *)
(* multiplicatively independent -- [Q(p)(t_1, ..., t_r) : Q(p)] = Prod q_j,  *)
(* read off the exponent vectors of their radicands on the irreducible       *)
(* factors over Q involving the parameters, scaled to Z/N with N = lcm q_j:  *)
(* the valuations at those factors give a lower bound on the degree over     *)
(* Qbar(p), the group they generate (condIndependentQ).  Then the ring of   *)
(* the names modulo t_j^q_j = c_j is a field, any choice of the roots is a   *)
(* homomorphism, and the proof of SI II Theorem ch14:thm:locus (evaluation  *)
(* at s followed by principal branches) applies to them as to the radicals  *)
(* of x, with no path to choose.  Two radicals of one radicand up to a       *)
(* square (Sqrt[c] beside Sqrt[1/c]) are dependent and stay outside.         *)
(* Outside the scope: None, and Integrate[..., GenerateConditions -> True]   *)
(* says so (Integrate::gencond) instead of returning a bare answer.          *)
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

condKappa::usage = "condKappa[{f, F}, ps] is {f1, F1, kap}: every parameter p of ps with radicals p^r of its own (r a non-integer rational) written p = k^n, n the least common denominator of those exponents (p^r -> k^(r n), then p -> k^n everywhere), k a fresh symbol; kap is the list {p, k, n}. The principal p^(1/n) is a root of k^n = p, so the parameter field Q(p) becomes Q(k), rational again.";
condKappa[{f_, F_}, ps_List] := Module[{g = {f, F}, kap = {}},
  Do[With[{ds = Cases[g, Power[p, r_Rational] :> Denominator[r], {0, Infinity}]},
      If[ds =!= {},
        With[{n = LCM @@ ds, k = Unique["ck"]},
          g = (g /. Power[p, r_Rational] :> k^(r n)) /. p -> k^n;
          AppendTo[kap, {p, k, n}]]]],
    {p, ps}];
  {g[[1]], g[[2]], kap}];

condNormFactor::usage = "condNormFactor[p] is the polynomial p made primitive with a positive leading numerical coefficient (one representative of p up to a rational factor).";
condNormFactor[p_] := With[{pp = Expand[p/First[FactorTermsList[p]]]},
  If[First[CoefficientRules[pp]][[2]] < 0, Expand[-pp], pp]];

condIndependentQ::usage = "condIndependentQ[bq, ps] is True when the radicals b_j^(1/q_j) ({b_j, q_j} in bq, b_j rational functions of the parameters ps) are multiplicatively independent: the exponent vectors of the b_j on the irreducible factors over Q that involve ps, scaled by N/q_j and read modulo N = lcm q_j, generate a group of order Prod q_j. The valuations at those factors are a lower bound for the degree of Qbar(ps)(b_1^(1/q_1), ...) over Qbar(ps) (a factor that splits over Qbar repeats its exponent), so the degree is then Prod q_j. False when the product exceeds 4096.";
condIndependentQ[bq_List, ps_List] := Module[{fl, keys, nn, tot, vecs, grp},
  tot = Times @@ bq[[All, 2]];
  If[tot > 4096, Return[False, Module]];
  fl = Function[b, With[{t = Together[b]}, Join[
      {condNormFactor[#[[1]]], #[[2]]} & /@ Select[FactorList[Numerator[t]], !FreeQ[#[[1]], Alternatives @@ ps] &],
      {condNormFactor[#[[1]]], -#[[2]]} & /@ Select[FactorList[Denominator[t]], !FreeQ[#[[1]], Alternatives @@ ps] &]]]] /@ bq[[All, 1]];
  keys = DeleteDuplicates[Flatten[Map[First, fl, {2}]]];
  nn = LCM @@ bq[[All, 2]];
  vecs = MapThread[Function[{l, q}, Mod[(nn/q) (Total[Cases[l, {#, e_} :> e]] & /@ keys), nn]], {fl, bq[[All, 2]]}];
  grp = {ConstantArray[0, Length[keys]]};
  Do[grp = DeleteDuplicates[Flatten[Table[Mod[g + k v, nn], {g, grp}, {k, 0, nn - 1}], 1]], {v, vecs}];
  Length[grp] === tot];

condNorm::usage = "condNorm[P, cn] is the norm of the polynomial P over the names of the radicals of the parameters, cn the list {t, q, c} (t^q = c): the resultant in t of P with Den[c] t^q - Num[c], name by name. Nonzero at a parameter value s (with c(s) finite and nonzero), P is nonzero at every choice of the roots t(s), the principal one included.";
condNorm[P_, cn_List] := Fold[Function[{acc, t}, If[FreeQ[acc, t[[1]]], acc,
    With[{c = Together[t[[3]]]}, Resultant[acc, Expand[Denominator[c] t[[1]]^t[[2]] - Numerator[c]], t[[1]]]]]], P, cn];

condLeading::usage = "condLeading[P, vs] is one nonzero coefficient of the polynomial P in the variables vs (its first in CoefficientRules order), a polynomial in the others: nonzero at s, P stays a nonzero polynomial in vs there.";
condLeading[P_, vs_List] := With[{r = CoefficientRules[Expand[P], vs]}, If[r === {}, 0, r[[1, 2]]]];

(* GenericConditions::usage is set in Trager.m (a public symbol of Trager`) *)
GenericConditions[f_, F_, x_Symbol] := Module[{ps, kap, f1, F1, ps1, all, rads, consts, rad, cn, cnames, xnames, polys = {}, nd, den, pxs, base, z, qn, out},
  ps = tragerParamsOf[{f, F}, x];
  If[ps === {}, Return[{}, Module]];
  (* a parameter with radicals of its own: p = kappa^n (condKappa) *)
  {f1, F1, kap} = condKappa[{f, F}, ps];
  ps1 = Join[Complement[ps, kap[[All, 1]]], kap[[All, 2]]];
  all = DeleteDuplicates[Cases[{f1, F1}, Power[b_, _Rational] :> b, {0, Infinity}]];
  If[!AllTrue[all, condFlatRadicalQ], Return[None, Module]];
  (* radicals of the PARAMETERS: a numeric radical (Sqrt[3]) has no special
     locus and does not count *)
  consts = Select[all, FreeQ[#, x] && !FreeQ[#, Alternatives @@ ps1] &];
  rads = Select[all, !FreeQ[#, x] &];
  rad = Association[(# -> {Unique["cs"], LCM @@ Cases[{f1, F1}, Power[#, r_Rational] :> Denominator[r], {0, Infinity}]}) & /@ all];
  cn = {rad[#][[1]], rad[#][[2]], #} & /@ consts;
  cnames = cn[[All, 1]];
  xnames = rad[#][[1]] & /@ rads;
  (* one radical of the parameters: Theorem C (the path argument); several,
     or any left after a kappa step: multiplicatively independent, or none *)
  If[(kap =!= {} && consts =!= {}) || Length[DeleteDuplicates[Together /@ consts]] > 1,
    If[!condIndependentQ[cn[[All, {3, 2}]], ps1], Return[None, Module]]];
  (* atoms outside the RootSums: an atom free of x by its norm over the
     names; one depending on x by the content of N and D in x and the names
     of the radicals of x, or, when they hold radicals of the parameters,
     by the norm of one coefficient *)
  Do[
    nd = condNamed[h, rad];
    If[!nd[[3]], Return[None, Module]];
    polys = Join[polys, Which[
      FreeQ[h, x], condNorm[#, cn] & /@ nd[[1 ;; 2]],
      FreeQ[nd[[1 ;; 2]], Alternatives @@ cnames], condContent[#, ps1] & /@ nd[[1 ;; 2]],
      True, condNorm[condLeading[#, Prepend[xnames, x]], cn] & /@ nd[[1 ;; 2]]]],
    {h, DeleteDuplicates[Join[condAtoms[F1], condAtoms[f1]]]}];
  (* radicands and the radical-free denominator of f: degrees, and the
     squarefree profile of all of them together, read on a gcd-free base
     (condGcdFreeBase) -- a discriminant of a radicand that is not squarefree
     is identically 0, and a resultant of numerators alone misses two
     radicands that share a factor of their denominators *)
  (* the radical-free denominator of f: the norm over the names of the
     denominator of f written in them, every radical of x and of the
     parameters.  Its zeros hold every pole of f on every sheet.  (Setting the
     radicals to 1 instead gave a polynomial unrelated to the poles: for
     1/(Sqrt[a] + x + Sqrt[x^3 + 1]) it gave 1 + kappa + x, whence the spurious
     a^2 - 3 a + 9, and it missed the true pole polynomial (kappa + x)^2 -
     x^3 - 1, whose resultant with x^3 + 1 gives a^2 + a + 1.) *)
  nd = condNamed[f1, rad];
  If[!nd[[3]], Return[None, Module]];
  den = condNorm[nd[[2]], Join[{rad[#][[1]], rad[#][[2]], #} & /@ rads, cn]];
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
      If[!PolynomialQ[qn, z] || !FreeQ[qn, x] || Exponent[qn, z] < 1 || !FreeQ[qn, Power[_, _Rational]], Return[None, Module]];
      polys = Join[polys, {Coefficient[qn, z, Exponent[qn, z]], Denominator[qz]}];
      If[Exponent[qn, z] >= 2, AppendTo[polys, Discriminant[qn, z]]];
      Do[
        nd = condNamed[h, rad];
        If[!nd[[3]], Return[None, Module]];
        Do[With[{lc = condNorm[If[FreeQ[p, x], p, Coefficient[p, x, Exponent[p, x]]], cn]},
            If[!FreeQ[lc, Alternatives @@ xnames],
              (* a radical of x in the leading coefficient: its content *)
              AppendTo[polys, Resultant[condContent[lc, Append[ps1, z]], qn, z]],
              If[!FreeQ[lc, z], AppendTo[polys, Resultant[lc, qn, z]], AppendTo[polys, lc]]]],
          {p, nd[[1 ;; 2]]}],
        {h, condAtoms[body]}]],
    {rs, Cases[{F1}, RootSum[q_Function, g_Function] :> {q, g}, {0, Infinity}]}];
  out = Select[polys, FreeQ[#, x] && FreeQ[#, Alternatives @@ (First /@ Values[rad])] &];
  (* back from kappa: the resultant with kappa^n - p (nonzero at s: nonzero at
     every n-th root of p(s)), and p itself *)
  Do[out = Prepend[Function[P, If[FreeQ[P, k[[2]]], P, Resultant[Numerator[Together[P]], k[[2]]^k[[3]] - k[[1]], k[[2]]]]] /@ out, k[[1]]],
    {k, kap}];
  tragerVerboseValue[1, "GenericConditions (the exceptional parameter locus)", condFactors[out, ps]]];
