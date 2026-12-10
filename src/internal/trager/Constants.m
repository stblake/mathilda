(* ::Package:: *)

(* ========================================================================== *)
(* Constants.m -- a general number field of constants K = Q(theta).          *)
(*                                                                            *)
(* Phase 4.3 took the constants of the integrand to be radicals of rationals  *)
(* (Sqrt[2], 2^(1/3)).  Here the constants may be any exact algebraic         *)
(* numbers: nested radicals (Sqrt[1 + Sqrt[2]]), Root objects, AlgebraicNumber *)
(* objects, together with I.                                                  *)
(*                                                                            *)
(* prepareConstantField runs once, before validation:                         *)
(*   1. AlgebraicNumber[g, c] is written c . g^k, so g is an atom;           *)
(*   2. the constant atoms of f (tragerConstAtomQ: radicals b^q of exact      *)
(*      algebraic b, Root objects) are collected, innermost first, and a      *)
(*      GENERATING SET gens is chosen greedily: an atom is kept when it        *)
(*      raises [Q(kept) : Q].  The degrees come from ToNumberField (the qqbar *)
(*      primitive element of src/poly/flint_qqbar.c), so the dependence of     *)
(*      Sqrt[23 + 17 Sqrt[2]] = (3 + Sqrt[2]) Sqrt[1 + Sqrt[2]] on the others *)
(*      is found, not assumed;                                                *)
(*   3. K = Q(gens) = Q(gamma) is gfConstField[gens] (Field.m): gamma a       *)
(*      primitive element with its minimal polynomial mu, each generator a    *)
(*      polynomial in gamma (ToNumberField, certified by qqbar and checked    *)
(*      again here exactly by RootReduce);                                    *)
(*   4. every dependent atom is expressed in K and read back in the TOWER      *)
(*      BASIS of the generators (prod g_i^e_i, e_i below the relative degree), *)
(*      so the integrand carries the generators only.                         *)
(*                                                                            *)
(* The pipeline then runs with tragerAlgConstants = gens and                  *)
(* tragerGeneralConstants = True.  All arithmetic in K goes through the field  *)
(* layer exactly as for radicals of rationals: kc / rc map every atom into     *)
(* Q[g]/(mu) (fieldConstRep), reduce there -- FLINT nf kernels for the         *)
(* polynomial algebra, nfrat for Together / gcds with the atoms -- and read    *)
(* back through constFieldReadback, in the tower basis.                       *)
(* ========================================================================== *)

algebraicNumberExpression::usage = "algebraicNumberExpression[a] is the AlgebraicNumber a = AlgebraicNumber[g, {c_0, ..., c_(n-1)}] written as the explicit polynomial Sum c_k g^k in its generator g (a radical or Root object).";
algebraicNumberExpression[AlgebraicNumber[g_, c_List]] := c . (g^Range[0, Length[c] - 1]);
algebraicNumberExpression[a_] := a;

constRawAtoms::usage = "constRawAtoms[f, x] is the list of the constant atoms of f as prepareConstantField sees them: radicals b^q (q a non-integer rational) of exact algebraic constants b free of x, and exact Root objects free of x, DeleteDuplicates'd and sorted by LeafCount (inner atoms first).";
constRawAtoms[f_, x_Symbol] := SortBy[DeleteDuplicates[Join[
    Cases[{f}, p : Power[b_, _Rational] /; FreeQ[b, x] && algebraicNumberQ[b], Infinity],
    Cases[{f}, r_Root /; FreeQ[r, x] && NumericQ[r] && algebraicNumberQ[r], Infinity]]],
  {LeafCount, Identity}];

constFieldDegree::usage = "constFieldDegree[gens] is [Q(gens) : Q], read off the primitive element ToNumberField builds for gens. An Unimplemented stop when ToNumberField gives none.";
constFieldDegree[{}] := 1;
constFieldDegree[gens_List] := constFieldDegree[gens] = Module[{nf = Quiet[ToNumberField[gens]], an},
  If[!ListQ[nf] || Length[nf] =!= Length[gens],
    throwUnimplemented["Trager:algebraic-constant", "algebraic constant in the integrand (the number field of the constants: no primitive element from ToNumberField)"]];
  an = SelectFirst[nf, Head[#] === AlgebraicNumber &, None];
  If[an === None, 1, Length[an[[2]]]]];

constTowerMonomials::usage = "constTowerMonomials[gens] is the tower basis of K = Q(gens) over Q: the products g_1^e_1 ... g_k^e_k with 0 <= e_i < [Q(g_1..g_i) : Q(g_1..g_(i-1))]. It has [K : Q] elements and spans K (a tower of simple extensions).";
constTowerMonomials[gens_List] := Module[{degs, rel},
  degs = constFieldDegree[Take[gens, #]] & /@ Range[0, Length[gens]];
  rel = Rest[degs]/Most[degs];
  If[!AllTrue[rel, IntegerQ[#] && # >= 1 &], throwInternal["ConstTowerDegrees", <|"gens" -> gens, "degs" -> degs|>]];
  Flatten[Outer[Times, Sequence @@ MapThread[#1^Range[0, #2 - 1] &, {gens, rel}]]]];

constToPoly::usage = "constToPoly[c, gamma, g] is the algebraic constant c as a polynomial in the symbol g standing for the primitive element gamma: ToNumberField[c, gamma] (qqbar, certified) and the identity checked exactly by RootReduce. An Unimplemented stop when c is not in Q(gamma).";
constToPoly[c_?rationalNumberQ, _, _Symbol] := c;
constToPoly[c_, gamma_, g_Symbol] := Module[{nf = Quiet[ToNumberField[c, gamma]], p},
  If[Head[nf] =!= AlgebraicNumber,
    (* every dependent atom lies in Q(gens): gens is chosen greedily, an atom
       left out because it does not raise [Q(kept) : Q], i.e. it lies in Q(kept) *)
    throwInternal["ConstantOutsideField", <|"c" -> c|>]];
  If[nf[[1]] =!= gamma && RootReduce[nf[[1]] - gamma] =!= 0,
    throwInternal["ConstToPolyGenerator", <|"c" -> c, "gamma" -> gamma, "g" -> nf[[1]]|>]];
  p = algebraicToPoly[nf, gamma, g];
  (* the identity c = p(gamma), exactly (qqbar), not numerically *)
  If[RootReduce[(p /. g -> gamma) - c] =!= 0, throwInternal["ConstToPolyCheck", <|"c" -> c|>]];
  p];

constFieldRender::usage = "constFieldRender[cf, gens] is the read-back data of the constant field cf = gfConstField[gens] in the tower basis of gens (constTowerMonomials): <|\"monos\" -> the basis, \"Pinv\" -> the inverse of the matrix of the basis in the powers of the primitive element, \"pows\" -> {render of g^0, ..., g^(D-1)}|>.";
constFieldRender[cf_Association, gens0_List] := Module[
  {g = cf["g"], mu = cf["mu"], gamma = cf["theta"], D, gens, monos, P},
  D = Exponent[mu, g];
  (* I is a generator of the field like any other (Q(i) with nested radicals) *)
  gens = gens0;
  monos = constTowerMonomials[gens];
  If[Length[monos] =!= D, throwInternal["ConstFieldRenderDegree", <|"gens" -> gens, "D" -> D|>]];
  P = Table[PadRight[CoefficientList[constToPoly[m, gamma, g], g], D], {m, monos}];
  If[Det[P] === 0, throwInternal["ConstFieldRenderSingular", <|"gens" -> gens|>]];
  With[{Pinv = Inverse[P]},
    <|"monos" -> monos, "Pinv" -> Pinv,
      "pows" -> Table[Expand[(UnitVector[D, k + 1] . Pinv) . monos], {k, 0, D - 1}]|>]];

constFieldReadback::usage = "constFieldReadback[F, e] maps the element e of the constant field written in its generator symbol (F[\"t\"], or cf[\"g\"] of gfConstField; e may be a rational function in other variables with the generator in its numerator and denominator) back to explicit algebraic numbers: in the tower basis of the generators when F carries \"render\" (a general constant field), by the generator's value theta otherwise.";
constFieldReadback[F_Association, e_] := Module[{t = Lookup[F, "t", F["g"]], rb},
  If[!KeyExistsQ[F, "render"], Return[e /. t -> F["theta"], Module]];
  rb[p_] := With[{q = Expand[PolynomialRemainder[Expand[p], F["mu"], t]]},
    Expand[Sum[Coefficient[q, t, k] F["render"]["pows"][[k + 1]], {k, 0, Length[F["render"]["pows"]] - 1}]]];
  If[FreeQ[e, t], e, rb[Numerator[e]]/rb[Denominator[e]]]];

prepareConstantField::usage = "prepareConstantField[f, x] presents the number field of constants of f when it is not given by radicals of rationals alone (nested radicals, Root objects, AlgebraicNumber): <|\"f\" -> f', \"gens\" -> gens|>, f' equal to f with every constant atom a polynomial in the generating set gens of K = Q(constants) (tower basis), or None when every constant of f is a radical of a rational (the Phase 4.3 path applies unchanged).";
prepareConstantField[f0_, x_Symbol] := Module[
  {f = f0 /. a_AlgebraicNumber :> algebraicNumberExpression[a], atoms, cands, chosen = {}, deg = 1, nd,
   cI, gens, cf, dep, reps},
  atoms = constRawAtoms[f, x];
  If[AllTrue[atoms, MatchQ[#, Power[_?rationalNumberQ, _Rational]] &] && f === f0, Return[None, Module]];
  If[atoms === {}, Return[<|"f" -> f, "gens" -> {}|>, Module]];
  cI = !FreeQ[f, _Complex];
  (* greedy generating set, I first when it is a constant of the data *)
  cands = Join[If[cI, {I}, {}], atoms];
  Do[
    nd = constFieldDegree[Append[chosen, a]];
    If[nd > deg, chosen = Append[chosen, a]; deg = nd],
    {a, cands}];
  gens = DeleteCases[chosen, I];
  (* K in the field layer's own presentation (the list constNF[] will use) *)
  cf = gfConstField[Join[If[cI, {I}, {}], gens]];
  dep = Complement[atoms, gens];
  reps = (# -> constFieldReadback[cf, constToPoly[#, cf["theta"], cf["g"]]]) & /@ dep;
  <|"f" -> (f /. reps), "gens" -> gens|>];

complexRadicalRoots::usage = "complexRadicalRoots[f, x] is {f1, back}: f with every complex radical constant written as a power of a Root object, and the rules back -> the radicals. A complex radical is b^r (r a non-integer rational, b free of x) with b a negative rational other than -1 and Denominator[r] even, or b a non-rational algebraic number with I in it. The evaluator writes a power of such a radical in other atoms -- ((-3)^(1/4))^2 = I Sqrt[3], Sqrt[3] outside Q((-3)^(1/4)) -- so the constant field of the atoms is not closed under the arithmetic; a Root object is one atom whose powers stay powers of it. b^(p/q) = (b^(1/q))^p on the principal branch, and b^(1/q) is RootReduce'd to the Root object of the same number (a quadratic one is a radical in I and rationals, which the constant field takes as it is). {f, {}} when f has none.";
complexRadicalRoots[f_, x_Symbol] := Module[{atoms, rules},
  If[!TrueQ[tragerOption["ComplexRadicalRoots"]], Return[{f, {}}, Module]];
  atoms = DeleteDuplicates[Cases[{f}, Power[b_, r_Rational] /; FreeQ[b, x] && NumericQ[b] && algebraicNumberQ[b] &&
      ((rationalNumberQ[b] && b < 0 && b =!= -1 && EvenQ[Denominator[r]]) ||
       (!rationalNumberQ[b] && !FreeQ[b, _Complex] && FreeQ[b, Root])) :> {b, Denominator[r]}, Infinity]];
  If[atoms === {}, Return[{f, {}}, Module]];
  rules = Map[Function[bq, With[{rt = RootReduce[bq[[1]]^(1/bq[[2]])]},
      If[Head[rt] === Root || (FreeQ[rt, Power[_, _Rational]] || FreeQ[rt, Power[b0_, _Rational] /; !rationalNumberQ[b0]]),
        bq -> rt, Nothing]]], atoms];
  If[rules === {}, Return[{f, {}}, Module]];
  {f /. Power[b_, r_Rational] /; MemberQ[First /@ rules, {b, Denominator[r]}] :>
      (({b, Denominator[r]} /. rules)^Numerator[r]),
   DeleteDuplicates[Select[(Last[#] -> First[#][[1]]^(1/First[#][[2]])) & /@ rules, Head[First[#]] === Root &]]}];

constRadicalTidy::usage = "constRadicalTidy[e, x] rewrites every radical c^r of e (r a non-integer rational, c a non-rational algebraic constant free of x, written in the tower basis) as (s^n c)^r / s^(n r), n = Denominator[r] and s > 0 the least integer making s^n times the rational coefficients of c integral: an identity for the principal branch, since s^n > 0 leaves the argument of c unchanged. A RootSum (a held body) is left as it is. Presentation only (Sqrt[-5/108 - 1/(108 Sqrt[2]) + ...] becomes Sqrt[-60 - 6 Sqrt[2] + ...]/36).";
constRadicalTidy[e_, x_Symbol] := e /. {
    (* a RootSum holds its body: left as it is (the first rule stops the walk) *)
    rs_RootSum :> rs,
    p : Power[c_, r_Rational] /; FreeQ[c, x] && NumericQ[c] && !rationalNumberQ[c] && algebraicNumberQ[c] :>
      With[{v = constRadicalContent[c, r]}, v]};

constRadicalContent::usage = "constRadicalContent[c, r] is c^r with the content of c taken out (constRadicalTidy).";
constRadicalContent[c_, r_Rational] := Module[{n = Denominator[r], ce = Expand[c], ts, dens, d, s},
  ts = If[Head[ce] === Plus, List @@ ce, {ce}];
  dens = Denominator[If[rationalNumberQ[#], #, If[Head[#] === Times, Times @@ Select[List @@ #, rationalNumberQ], 1]]] & /@ ts;
  d = LCM @@ dens;
  If[d === 1, Return[c^r, Module]];
  s = Times @@ (#[[1]]^Ceiling[#[[2]]/n] & /@ FactorInteger[d]);
  Expand[s^n ce]^r/s^(n r)];
