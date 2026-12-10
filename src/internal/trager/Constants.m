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

constFieldDegree::usage = "constFieldDegree[gens] is [Q(gens) : Q], read off the primitive element ToNumberField builds for gens, or, when ToNumberField gives none (a compositum it gives up on: a quintic and a septic Root object), off Trager's primitive element (constPrimitiveElement).";
constFieldDegree[{}] := 1;
constFieldDegree[gens_List] := constFieldDegree[gens] = Module[{nf = Quiet[ToNumberField[gens]], an, pe},
  If[!ListQ[nf] || Length[nf] =!= Length[gens],
    If[!TrueQ[tragerOption["ConstantPrimitiveElement"]],
      throwUnimplemented["Trager:algebraic-constant", "algebraic constant in the integrand (the number field of the constants: no primitive element from ToNumberField)"]];
    pe = constPrimitiveElement[gens];
    Return[Exponent[pe["mu"], pe["t"]], Module]];
  an = SelectFirst[nf, Head[#] === AlgebraicNumber &, None];
  If[an === None, 1, Length[an[[2]]]]];

constPrimitiveElement::usage = "constPrimitiveElement[gens] is Trager's primitive element of K = Q(gens), gens exact algebraic numbers, built one generator at a time without ToNumberField: <|\"t\" -> t, \"mu\" -> mu(t), \"theta\" -> theta (a Root object), \"reps\" -> {g -> P_g(t), ...}|> with theta a root of the irreducible mu and every g = P_g(theta). Step: K = Q(theta) and the next generator a with minimal polynomial mu_a; if mu_a has a linear factor over K vanishing at a, a is in K already; otherwise theta' = theta + k a for the least k = 1, -1, 2, ... whose norm N(T) = Res_Y(mu_a(Y), mu(T - k Y)) is squarefree, mu' the irreducible factor of N vanishing at theta' (all of N when mu_a stays irreducible over K), and a = the root of gcd(mu_a(Y), mu(theta' - k Y)) over Q(theta'), which is linear since N is squarefree (an exact gcd over the number field, FLINT kernels). theta is the Root object of mu' at the numerical value of theta + k a. Each representation is checked numerically at 60 digits (an invariant: the algebra is exact). Memoised on gens.";
constPrimitiveElement[gens_List] := constPrimitiveElement[gens] = Module[
  {t = Unique["Trager`Private`cpt"], Y = Unique["Trager`Private`cpY"], T = Unique["Trager`Private`cpT"],
   theta, mu, reps = {}, K, mua, lin, k, Nk, sub, g, rep, thetaNum, cand, newMu, newTheta, kk, back},
  theta = First[gens];
  mu = minimalPolynomialIn[theta, t];
  reps = {theta -> t};
  Do[
    mua = minimalPolynomialIn[a, Y];
    K = fieldNF[t, mu, theta];
    (* a in K already: a linear factor of mu_a over K vanishing at a *)
    lin = Select[factorOverField[K, mua, Y], Exponent[#, Y] === 1 &];
    lin = SelectFirst[lin, cpNumZeroQ[(-Coefficient[#, Y, 0]/Coefficient[#, Y, 1]), t, theta, a] &, None];
    If[lin =!= None,
      AppendTo[reps, a -> kc[K, -Coefficient[lin, Y, 0]/Coefficient[lin, Y, 1]]];
      Continue[]];
    (* theta' = theta + k a with a squarefree norm *)
    (* (no local function with DownValues here: it would be left behind in
       the package context, outside the public library) *)
    {k, Nk} = Catch[
      Do[With[{nk = Expand[Resultant[mua, Expand[mu /. t -> (T - kk Y)], Y]]},
          If[Exponent[PolynomialGCD[nk, D[nk, T]], T] === 0, Throw[{kk, nk}, "cpShift"]]],
        {kk, {1, -1, 2, -2, 3, -3, 4, -4, 5, -5, 6, -6, 7, -7}}];
      {None, None}, "cpShift"];
    If[k === None, throwInternal["ConstPrimitiveElementNoShift", <|"gens" -> gens|>]];
    thetaNum = N[theta + k a, 80];
    newMu = SelectFirst[First /@ FactorList[Nk], !FreeQ[#, T] && Abs[N[# /. T -> thetaNum, 60]] < 10^-30 &, None];
    If[newMu === None, throwInternal["ConstPrimitiveElementFactor", <|"gens" -> gens|>]];
    newMu = Expand[newMu/Coefficient[newMu, T, Exponent[newMu, T]]] /. T -> t;
    cand = Select[rootObjects[newMu, t], Abs[N[#, 60] - thetaNum] < 10^-40 &];
    If[Length[cand] =!= 1, throwInternal["ConstPrimitiveElementRoot", <|"gens" -> gens|>]];
    newTheta = First[cand];
    (* a in Q(theta'): the linear gcd of mu_a(Y) and mu(theta' - k Y) *)
    With[{K2 = fieldNF[t, newMu, newTheta]},
      g = kGCD[K2, kc[K2, mua], kc[K2, Expand[mu /. t -> (t - k Y)]], Y];
      If[Exponent[g, Y] =!= 1, throwInternal["ConstPrimitiveElementGCD", <|"gens" -> gens|>]];
      rep = kc[K2, -Coefficient[g, Y, 0]/Coefficient[g, Y, 1]];
      (* the old theta = theta' - k a; every former representation moves along *)
      back = kc[K2, t - k rep];
      reps = Map[#[[1]] -> kc[K2, #[[2]] /. t -> back] &, reps];
      AppendTo[reps, a -> rep]];
    theta = newTheta; mu = newMu,
    {a, Rest[gens]}];
  (* the representations, checked at 60 digits *)
  Scan[If[!cpNumZeroQ[#[[2]], t, theta, #[[1]]],
      throwInternal["ConstPrimitiveElementCheck", <|"g" -> #[[1]]|>]] &, reps];
  <|"t" -> t, "mu" -> mu, "theta" -> theta, "reps" -> reps|>];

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
  (* a compositum ToNumberField gives up on: every atom written in Trager's
     primitive element theta, a single Root object, which is then the one
     generator of K (its ToNumberField is trivial); the answer maps theta back
     to its expression in the atoms (TragerIntegrate) *)
  If[!cI && Length[gens] >= 2 && TrueQ[tragerOption["ConstantPrimitiveElement"]] &&
     (With[{nf = Quiet[ToNumberField[gens]]}, !ListQ[nf] || Length[nf] =!= Length[gens]]),
    (* first the field of the integrand's COEFFICIENTS (as a rational function
       of x and its radicals): often a single number whose minimal polynomial
       is small (c = r1 r2 in 1/((x - r1 r2) Sqrt[x^3 + 1]): degree 35, 3-digit
       coefficients), where Trager's primitive element of the atoms has a heavy
       one and the engine over it stalled *)
    With[{cf = constCoefficientField[f, x]}, If[AssociationQ[cf], Return[cf, Module]]];
    With[{pe = constPrimitiveElement[gens]},
      With[{f1 = f /. ((#[[1]] -> (#[[2]] /. pe["t"] -> pe["theta"])) & /@ pe["reps"])},
        Return[<|"f" -> f1, "gens" -> {pe["theta"]},
          "back" -> {pe["theta"] -> constPrimitiveBack[pe, gens]}|>, Module]]]];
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

constCoefficientField::usage = "constCoefficientField[f, x] presents f over the field of its coefficients: f written as a rational function of x and its x-radicals (fresh symbols), the distinct irrational numeric coefficients of numerator and denominator, and their number field -- by ToNumberField when it gives a primitive element, otherwise by Trager's (constPrimitiveElement) -- with each coefficient a polynomial in ONE Root object theta. Returns <|\"f\" -> f', \"gens\" -> {theta}, \"back\" -> {theta -> c}|> (c the coefficient theta is, when it is one; theta is an explicit number either way), or None when f has no such presentation (a coefficient that is no explicit algebraic number).";
constCoefficientField[f_, x_Symbol] := Module[
  {pows, syms, g, num, den, vars, coeffs, nf, gen, theta, t = Unique["Trager`Private`ccf"], reps, f1, pe},
  pows = DeleteDuplicates[Cases[{f}, Power[b_, _Rational] /; !FreeQ[b, x], Infinity]];
  syms = Table[Unique["Trager`Private`ccy"], {Length[pows]}];
  g = Together[f /. Thread[pows -> syms]];
  If[!FreeQ[g, Power[_, _Rational]?(!FreeQ[#, x] &)], Return[None, Module]];
  num = Expand[Numerator[g]]; den = Expand[Denominator[g]]; vars = Join[{x}, syms];
  If[!PolynomialQ[num, vars] || !PolynomialQ[den, vars], Return[None, Module]];
  coeffs = DeleteDuplicates[Select[Flatten[{CoefficientList[num, vars], CoefficientList[den, vars]}],
    NumericQ[#] && !rationalNumberQ[#] &]];
  If[coeffs === {} || !AllTrue[coeffs, algebraicNumberQ], Return[None, Module]];
  nf = Quiet[ToNumberField[coeffs]];
  If[ListQ[nf] && Length[nf] === Length[coeffs] && AllTrue[nf, Head[#] === AlgebraicNumber &],
    theta = nf[[1, 1]];
    reps = MapThread[#1 -> algebraicToPoly[#2, theta, t] &, {coeffs, nf}],
    pe = constPrimitiveElement[coeffs]; theta = pe["theta"]; t = pe["t"]; reps = pe["reps"]];
  If[Head[theta] =!= Root, Return[None, Module]];
  (* the coefficients replaced in the polynomials themselves (a rule on the
     expression could also hit a rational multiple of one) *)
  f1 = With[{cl = Function[pp, Expand[Sum[With[{m = Times @@ (vars^e[[1]])}, (e[[2]] /. reps /. t -> theta) m],
      {e, CoefficientRules[pp, vars]}]]]},
    cl[num]/cl[den] /. Thread[syms -> pows]];
  (* theta back as the coefficient it is, when it is one (c itself) *)
  <|"f" -> f1, "gens" -> {theta},
    "back" -> With[{hit = SelectFirst[reps, #[[2]] === t &, None]}, If[hit === None, {}, {theta -> hit[[1]]}]]|>];

cpNumZeroQ::usage = "cpNumZeroQ[p, t, theta, a] is True when the polynomial p(t) at the algebraic number theta equals a to 40 digits: p evaluated at a 300-digit value of theta (its coefficients can be large), never the exact difference (N of an exact zero warns).";
cpNumZeroQ[p_, t_Symbol, theta_, a_] := Quiet[Module[{th = N[theta, 300], v},
  v = (p /. t -> th) - N[a, 300];
  NumericQ[v] && Abs[v] < 10^-40]];

constPrimitiveBack::usage = "constPrimitiveBack[pe, gens] is the primitive element pe[\"theta\"] of constPrimitiveElement written in the generators gens: theta = Sum k_i g_i, the shifts of its construction, read off by solving theta = c . gens with the representations (an exact linear identity, checked at 60 digits).";
constPrimitiveBack[pe_Association, gens_List] := Module[{t = pe["t"], mu = pe["mu"], d, M, rhs, c},
  d = Exponent[mu, t];
  (* the coordinates of each g_i in the power basis of theta, and of theta itself *)
  M = Table[PadRight[CoefficientList[Expand[PolynomialRemainder[g /. pe["reps"], mu, t]], t], d], {g, gens}];
  rhs = PadRight[{0, 1}, d];
  c = Quiet[LinearSolve[Transpose[M], rhs]];
  If[!VectorQ[c, rationalNumberQ] || !cpNumZeroQ[c . gens, Unique["cpz"], pe["theta"], pe["theta"]] ||
     Quiet[Abs[N[c . gens, 60] - N[pe["theta"], 60]]] > 10^-40,
    throwInternal["ConstPrimitiveBack", <|"gens" -> gens|>]];
  c . gens];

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
