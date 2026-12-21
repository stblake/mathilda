(* ::Package:: *)

(* ========================================================================== *)
(* GroebnerLogPart.m -- the logarithmic part by Groebner bases: a complete     *)
(*                      decision procedure on one-point models.               *)
(*                                                                            *)
(* Kauers' heuristic [K] looks for the least power of a residue ideal that is *)
(* principal by searching the reduced basis of J^k, k <= a fixed bound.  It   *)
(* is incomplete in four ways: a generator need not be a basis element, no    *)
(* bound on k is proved, affine principality is not divisor principality when *)
(* there are several places at infinity, and per-value divisors are not       *)
(* Trager's Q-basis divisors.  The last is fatal: on y^2 = x^3 - 2 the        *)
(* integrand of Log[(y - x - 2)/(y - 2 x + 1)] has residues +1 and -1 whose   *)
(* per-value divisors both have infinite order, so no power is ever          *)
(* principal, while the Q-basis divisor is principal at k = 1.               *)
(*                                                                            *)
(* The completion, on a curve with ONE rational place P at infinity whose     *)
(* affine ring O = Q[x, Y]/(F) is the integral closure and has a monomial      *)
(* basis of distinct pole orders at P (a C_ab curve, an order domain):        *)
(*                                                                            *)
(*   1. Q-basis split (Trager): residues alpha_i = Sum_j b_ij beta_j, b_ij in  *)
(*      Z; delta_j = Sum_i b_ij Delta(alpha_i) = A_j - B_j, A_j, B_j          *)
(*      effective.  Factors of the residue polynomial are combined only when  *)
(*      a Q-linear relation ties their roots (LLL on the numerical residues); *)
(*      each group's field is the field of its own residues.                  *)
(*   2. Residue ideals: the ideal of e Delta(alpha) is <A^e, Y - Phi_e>, A the *)
(*      polynomial whose roots carry the places with residue alpha and Phi_e   *)
(*      the Hensel lift of Y there (residueData, henselRoot; the places lie    *)
(*      off the branch points, Bp).                                           *)
(*   3. The only possible order N_j of delta_j from its reductions at two     *)
(*      good primes ([T] Ch 6, torsionOrderSpec); unequal prime-to-pq parts   *)
(*      prove infinite order.  One test at k = N_j, no search.                *)
(*   4. The weighted-order criterion.  Let w(x) = m, w(Y) = n be the pole     *)
(*      orders at P (Y^m = G, n = deg G, gcd(m, n) = 1) and < the weighted    *)
(*      order, ties broken by the degree in Y.  For a nonzero ideal a of O    *)
(*      with f the <-least element of its reduced basis,                      *)
(*          a is principal  <=>  w(f) = dim_K O/a,   and then a = f O.         *)
(*      (deg div_0 f = -ord_P f >= deg a for f in a, with equality iff        *)
(*      div_0 f = div a; the <-least basis element has the least leading      *)
(*      monomial in a, and on O the leading monomial's weight is -ord_P.)     *)
(*      For delta = A - B: g the <-least element of b = I(N B), then          *)
(*      T = (g a : b) = a (g O : b) is integral, and N delta is principal      *)
(*      iff T is; then u = f/g with f the <-least element of T.               *)
(*   5. The remainder r - Sum_j (beta_j/N_j) du_j/u_j has no residues and no   *)
(*      poles: it is zero (elementary) or a nonzero holomorphic differential, *)
(*      which proves the integral is not elementary ([T] p.71).               *)
(*                                                                            *)
(* A cheaper first stage works one factor q of the residue polynomial at a    *)
(* time over K(gamma) (deg q, not the field of all residues): the per-value   *)
(* divisor Delta(gamma) - kappa P, its order, one weighted test.  When every  *)
(* factor passes, the answer (or the holomorphic remainder certificate) is    *)
(* final; a failure there is no verdict and hands over to the Q-basis stage.  *)
(*                                                                            *)
(* Models.  A model is an Association (gbCabModel) carrying the ring          *)
(* presentation (variables, relation), the pole-order weights and the frame   *)
(* that maps the integrand's x to the model's; every routine reads the model  *)
(* only through it, so further one-point models plug in.  Here: Y^m = G with *)
(* G squarefree over Q and gcd(m, deg G) = 1, in the integrand's own x or     *)
(* after x = a + 1/z for a rational root a of G of multiplicity prime to m    *)
(* (then the single place over x = a is the place at infinity).  Any other     *)
(* curve: Verdict "Decline", reason "NoOnePointModel".                        *)
(* ========================================================================== *)

tragerOption["GroebnerPerFactor"] = True;
tragerOption["GroebnerRelationDigits"] = 60;
tragerOption["GroebnerKauersBudget"] = 30;
tragerOption["GroebnerFieldDegreeMax"] = 720;

gbConstantFieldQ::usage = "gbConstantFieldQ[] is True when the constant field of the integration is Q (no parameters, no algebraic constants): the field the one-point models are built over.";
gbConstantFieldQ[] := tragerParams === {} && tragerAlgConstants === {} &&
  !TrueQ[tragerConstantI] && !TrueQ[tragerGeneralConstants] && baseField[]["Type"] === "Q";

(* -------------------------------------------------------------------------- *)
(* One-point models and the weighted order.                                   *)
(* -------------------------------------------------------------------------- *)

gbCabModel::usage = "gbCabModel[m, G, x] is the one-point model of the curve Y^m = G(x) when it is of C_ab type -- G squarefree over Q (the affine curve is smooth, so Q[x, Y]/(Y^m - G) is the integral closure of Q[x]) and gcd(m, deg G) = 1 (one place P over x = Infinity, rational, where x and Y have pole orders m and deg G) -- as <|\"Type\" -> \"Cab\", \"m\" -> m, \"n\" -> deg G, \"G\" -> G, \"x\" -> x|>; None otherwise.";
gbCabModel[m_Integer, G_, x_Symbol] := Module[{n},
  If[!PolynomialQ[G, x] || !AllTrue[CoefficientList[G, x], rationalNumberQ], Return[None, Module]];
  n = Exponent[G, x];
  If[m < 2 || n < 1 || GCD[m, n] =!= 1, Return[None, Module]];
  If[Exponent[PolynomialGCD[G, D[G, x]], x] > 0, Return[None, Module]];
  <|"Type" -> "Cab", "m" -> m, "n" -> n, "G" -> Expand[G], "x" -> x|>];

gbWeightMatrix::usage = "gbWeightMatrix[model, k] is the weight matrix of the weighted order on the variables {x, Y, t_1, ..., t_k} (t_i the generators of a residue field, a lower block): first row the pole orders {m, n, 0, ...}, then the degree in Y, then the t_i. An elimination order for {x, Y}; on the monomials x^a Y^b, b < m, the first row alone decides (distinct weights).";
gbWeightMatrix[model_Association, k_Integer] := Module[{d = 2 + k},
  Join[{Join[{model["m"], model["n"]}, Table[0, {k}]]},
    Table[UnitVector[d, i], {i, 2, d}]]];

gbElimMatrix::usage = "gbElimMatrix[W] is the weight matrix W with one more variable s in front, eliminated first (the block [s] > [the variables of W]).";
gbElimMatrix[W_List] := Module[{d = Length[W]},
  Join[{UnitVector[d + 1, 1]}, Prepend[#, 0] & /@ W]];

gbLeadExponent::usage = "gbLeadExponent[p, vars, W] is the exponent vector of the leading monomial of the polynomial p under the weight-matrix order W.";
gbLeadExponent[p_, vars_List, W_List] := Module[{es = First /@ CoefficientRules[Expand[p], vars]},
  If[es === {}, Return[None, Module]];
  Fold[If[gbKeyGreater[W . #2, W . #1], #2, #1] &, First[es], Rest[es]]];

gbKeyGreater::usage = "gbKeyGreater[u, v] is True when the integer vector u is lexicographically greater than v.";
gbKeyGreater[u_List, v_List] := Module[{i = 1},
  While[i <= Length[u] && u[[i]] === v[[i]], i++];
  i <= Length[u] && u[[i]] > v[[i]]];

gbBasis::usage = "gbBasis[polys, vars, W] is the reduced Groebner basis of polys under the weight-matrix order W, every element monic (leading coefficient 1), sorted by leading monomial (smallest first), so that bases compare with ===.";
gbBasis[polys_List, vars_List, W_List] := Module[{gb, lc},
  gb = GroebnerBasis[DeleteCases[Expand[polys], 0], vars, MonomialOrder -> W];
  If[!ListQ[gb], throwDecline["Groebner: no Groebner basis", <|"gbReason" -> "GroebnerBasis"|>]];
  lc[p_] := With[{e = gbLeadExponent[p, vars, W]}, Lookup[Association[CoefficientRules[Expand[p], vars]], Key[e], 1]];
  gb = Expand[#/lc[#]] & /@ gb;
  SortBy[gb, W . gbLeadExponent[#, vars, W] &]];

gbWeight::usage = "gbWeight[model, p, vars] is the pole order at the place at infinity of the polynomial p (in the model's x and Y and field generators): p is reduced modulo Y^m - G first, and then the weight m a + n b of its heaviest monomial x^a Y^b is -ord_P(p) (distinct weights on b < m).";
gbWeight[model_Association, p_, vars_List] := Module[{x = vars[[1]], Y = vars[[2]], r},
  r = Expand[PolynomialRemainder[Expand[p], Y^model["m"] - (model["G"] /. model["x"] -> x), Y]];
  If[r === 0, Return[-Infinity, Module]];
  Max[(model["m"] #[[1]] + model["n"] #[[2]]) & /@ (Take[#, 2] & /@ (First /@ CoefficientRules[r, vars]))]];

gbStandardCount::usage = "gbStandardCount[gb, vars, W] is dim_E E[x, Y]/a for the ideal a whose reduced basis over Q[x, Y, t...] (t the residue-field generators, a lower block, their relations in gb) is gb: the number of monomials x^a Y^b divisible by no leading monomial of an element free of the t in its leading monomial. Infinity when a is not zero-dimensional.";
gbStandardCount[gb_List, vars_List, W_List] := Module[{leads, xy, cnt = 0, b = 0, col},
  leads = gbLeadExponent[#, vars, W] & /@ gb;
  xy = Cases[leads, e_ /; Total[Drop[e, 2]] === 0 && (e[[1]] + e[[2]]) > 0 :> Take[e, 2]];
  If[MemberQ[leads, e_ /; Total[e] === 0], Return[0, Module]];  (* the unit ideal *)
  While[True,
    col = Cases[xy, {a_, bb_} /; bb <= b :> a];
    If[col === {}, Return[Infinity, Module]];
    If[Min[col] === 0, Return[cnt, Module]];
    cnt += Min[col]; b++]];

(* -------------------------------------------------------------------------- *)
(* The principality test (PrincipalGenerator in the book).                    *)
(* -------------------------------------------------------------------------- *)

gbPrincipal::usage = "gbPrincipal[gens, model, vars] decides whether the ideal of the model's ring generated by gens (polynomials in vars = {x, Y, t...}, the curve and the residue-field relations among them) is principal, by the weighted-order criterion: <|\"Basis\" -> the reduced basis under the weighted order, \"Generator\" -> f, the <-least element of the basis with a pole at infinity, \"Weight\" -> w(f) = -ord_P(f), \"Degree\" -> dim O/a (standard monomials), \"Principal\" -> (w(f) == dim O/a)|>. Then a = f O.";
gbPrincipal[gens_List, model_Association, vars_List] := Module[{W, gb, dim, cands, f, w},
  W = gbWeightMatrix[model, Length[vars] - 2];
  gb = gbBasis[gens, vars, W];
  dim = gbStandardCount[gb, vars, W];
  If[dim === 0, Return[<|"Basis" -> gb, "Generator" -> 1, "Weight" -> 0, "Degree" -> 0, "Principal" -> True|>, Module]];
  If[dim === Infinity, throwInternal["GroebnerIdealNotZeroDimensional", <|"gb" -> gb|>]];
  (* the elements with an x or Y in the leading monomial, other than the curve
     (leading monomial Y^m, zero in O) *)
  cands = Select[gb, Function[p, With[{e = gbLeadExponent[p, vars, W]},
    e[[1]] + e[[2]] > 0 && !(e[[1]] === 0 && e[[2]] >= model["m"])]]];
  If[cands === {}, throwInternal["GroebnerNoCandidate", <|"gb" -> gb|>]];
  f = First[cands];   (* gb is sorted: the <-least leading monomial *)
  w = gbWeight[model, f, vars];
  <|"Basis" -> gb, "Generator" -> f, "Weight" -> w, "Degree" -> dim, "Principal" -> (w === dim)|>];

(* -------------------------------------------------------------------------- *)
(* Ideal arithmetic: products and the ideal quotient, by Groebner bases.      *)
(* -------------------------------------------------------------------------- *)

gbProper::usage = "gbProper[gb, base] is the list of the elements of gb other than the base relations (the curve and the residue-field polynomials).";
gbProper[gb_List, base_List] := Complement[gb, Expand[base]];

gbProduct::usage = "gbProduct[I, J, base, vars, W] is the reduced basis of the product of the ideals with bases I and J modulo base: the products of their proper generators, with base.";
gbProduct[I_List, J_List, base_List, vars_List, W_List] :=
  gbBasis[Join[Flatten[Outer[Times, gbProper[I, base], gbProper[J, base]]], base], vars, W];

gbQuotientElement::usage = "gbQuotientElement[I, h, vars, W] is the reduced basis of the ideal quotient I : h in Q[vars]: (I meet <h>)/h, the intersection by elimination of s from s I + (1 - s) h.";
gbQuotientElement[I_List, h_, vars_List, W_List] := Module[{s = Unique["gbs"], gb, q},
  gb = GroebnerBasis[Join[s # & /@ I, {(1 - s) h}], Prepend[vars, s], MonomialOrder -> gbElimMatrix[W]];
  q = Together[#/h] & /@ Select[gb, FreeQ[#, s] &];
  If[!AllTrue[q, PolynomialQ[#, vars] &], throwInternal["GroebnerQuotientNotExact"]];
  gbBasis[q, vars, W]];

gbIntersect::usage = "gbIntersect[I, J, vars, W] is the reduced basis of the intersection of the ideals with bases I and J (elimination of s from s I + (1 - s) J).";
gbIntersect[I_List, J_List, vars_List, W_List] := Module[{s = Unique["gbs"], gb},
  gb = GroebnerBasis[Join[s # & /@ I, (1 - s) # & /@ J], Prepend[vars, s], MonomialOrder -> gbElimMatrix[W]];
  gbBasis[Select[gb, FreeQ[#, s] &], vars, W]];

gbColon::usage = "gbColon[I, J, base, vars, W] is the reduced basis of the ideal quotient I : J (J given by a basis; its base relations are skipped, I : base = 1): the intersection of I : h over the proper generators h of J.";
gbColon[I_List, J_List, base_List, vars_List, W_List] :=
  Fold[gbIntersect[#1, #2, vars, W] &, gbQuotientElement[I, #, vars, W] & /@ gbProper[J, base]];

(* -------------------------------------------------------------------------- *)
(* Residue ideals (ResidueDivisorIdeals in the book).                         *)
(* -------------------------------------------------------------------------- *)

gbPlaceGenerators::usage = "gbPlaceGenerators[F, ctx, alpha, e, Y] is {gens, degree}: the generators {A^e, Y - Phi_e} of the ideal of e Delta(alpha) (the places of the remainder with residue alpha, which lie over the roots of A off the branch points, Y = phi there; Phi_e the Hensel lift modulo A^e) over the field F, coefficients reduced in F, and its degree e deg A; {{}, 0} when no place has residue alpha or e = 0.";
gbPlaceGenerators[F_Association, ctx_Association, alpha_, e_Integer, Y_Symbol] := Module[{B = ctx["B"], x, A, phi, Phi},
  x = B["x"];
  If[e === 0, Return[{{}, 0}, Module]];
  {A, phi} = residueData[F, B, alpha, ctx["N"], ctx["Ep"], ctx["Bp"]];
  If[A === 1, Return[{{}, 0}, Module]];
  Phi = If[e === 1, phi, henselRoot[F, B["G"], B["m"], phi, A, e, x]];
  {{kc[F, A^e], Y - kc[F, Phi]}, e Exponent[A, x]}];

gbConjugateGenerators::usage = "gbConjugateGenerators[F, ctx, alpha, e, Y] is {gens, degree, A^e}: the generators {A^e, H_e} of the ideal of e Delta'(alpha), Delta'(alpha) the m - 1 other places over the roots of A (all unramified: A divides Bp), H_e = (Y^m - G)/(Y - Phi_e) = Sum_j Y^j Phi_e^(m-1-j) modulo A^e; then A^e O = I(e Delta(alpha)) I(e Delta'(alpha)). {{}, 0, 1} when no place has residue alpha or e = 0.";
gbConjugateGenerators[F_Association, ctx_Association, alpha_, e_Integer, Y_Symbol] := Module[{B = ctx["B"], x, m, A, phi, Phi, Ae, pw},
  x = B["x"]; m = B["m"];
  If[e === 0, Return[{{}, 0, 1}, Module]];
  {A, phi} = residueData[F, B, alpha, ctx["N"], ctx["Ep"], ctx["Bp"]];
  If[A === 1, Return[{{}, 0, 1}, Module]];
  Phi = If[e === 1, phi, henselRoot[F, B["G"], m, phi, A, e, x]];
  Ae = kc[F, A^e];
  pw = NestList[kRem[F, kc[F, # Phi], Ae, x] &, 1, m - 1];
  {{Ae, Expand[Sum[Y^j pw[[m - j]], {j, 0, m - 1}]]}, (m - 1) e Exponent[A, x], Ae}];

gbIdealFromPieces::usage = "gbIdealFromPieces[pieces, base, vars, W] is the reduced basis of the product of the ideals given by generator lists pieces (each with base), one Groebner basis per factor; {1} for no piece.";
gbIdealFromPieces[pieces_List, base_List, vars_List, W_List] := Module[{I = None},
  Do[If[pc =!= {},
      With[{J = gbBasis[Join[pc, base], vars, W]}, I = If[I === None, J, gbProduct[I, J, base, vars, W]]]],
    {pc, pieces}];
  If[I === None, {1}, I]];

gbDivisorIdeal::usage = "gbDivisorIdeal[F, ctx, alphas, es, base, vars, W] is {basis, degree} of the ideal of the effective divisor Sum_i es_i Delta(alphas_i) (es_i >= 0) over F: the product of the place ideals (gbPlaceGenerators), one Groebner basis per factor.";
gbDivisorIdeal[F_Association, ctx_Association, alphas_List, es_List, base_List, vars_List, W_List] := Module[
  {I = gbBasis[base, vars, W], deg = 0, pg, unit = True},
  Do[
    If[es[[i]] > 0,
      pg = gbPlaceGenerators[F, ctx, alphas[[i]], es[[i]], vars[[2]]];
      If[pg[[1]] =!= {},
        deg += pg[[2]];
        I = If[unit, gbBasis[Join[pg[[1]], base], vars, W], gbProduct[I, gbBasis[Join[pg[[1]], base], vars, W], base, vars, W]];
        unit = False]],
    {i, Length[alphas]}];
  {If[unit, {1}, I], deg}];

(* -------------------------------------------------------------------------- *)
(* The torsion order (GroebnerTorsionOrder in the book): the reduction of the *)
(* divisor modulo two good primes, [T] Ch 6 Sec 3 (torsionOrderSpec).          *)
(* -------------------------------------------------------------------------- *)

gbTorsionOrder::usage = "gbTorsionOrder[gctx, spec] is {N, certificate}: N the only possible order of the divisor spec over the component data gctx (its orders modulo two good primes, torsionOrderSpec, frame at the place at infinity), certificate None; or {Infinity, {\"NonTorsion\", <|\"Primes\" -> {p, q}, \"Orders\" -> ...|>}} when the prime-to-pq parts of the two orders differ (a proof of infinite order); or {$Failed, failure} when the search declined.";
gbTorsionOrder[gctx_Association, spec_Association] := Module[{r},
  r = catchTrager[torsionOrderSpec[gctx, spec]];
  Which[
    IntegerQ[r], {r, None},
    MatchQ[r, tragerFail["NonElementary", _, _]],
      {Infinity, {"NonTorsion", Join[<|"Reason" -> r[[2]]|>,
        KeyTake[If[AssociationQ[r[[3]]], r[[3]], <||>], {"Primes", "Orders", "OrderModP"}]]}},
    True, {$Failed, r}]];

(* -------------------------------------------------------------------------- *)
(* Relations among the residues: which factors of R must share a field.       *)
(* -------------------------------------------------------------------------- *)

gbRelationGroups::usage = "gbRelationGroups[facs, Z] groups the irreducible factors facs of the residue polynomial whose roots are tied by a Q-linear relation: an LLL-reduced basis of the lattice of integer relations among the numerical residues (tragerOption[\"GroebnerRelationDigits\"] digits), every short vector with a negligible value a relation, its support joining its factors (union-find). A spurious relation only merges groups; a missed one is caught before any verdict that depends on it (gbQBasisStage reruns with one group).";
gbRelationGroups[facs_List, Z_Symbol] := Module[{dig = tragerOption["GroebnerRelationDigits"], roots, owner, n, C, M, L, parent, find, rels},
  If[Length[facs] <= 1, Return[{facs}, Module]];
  roots = {}; owner = {};
  Do[With[{rs = N[Z /. Solve[facs[[k]] == 0, Z], dig]},
      roots = Join[roots, rs]; owner = Join[owner, Table[k, {Length[rs]}]]],
    {k, Length[facs]}];
  n = Length[roots];
  If[n =!= Length[owner] || !AllTrue[roots, NumericQ], Return[{Flatten[facs]}, Module]];
  C = 10^(dig - 15);
  M = Table[Join[UnitVector[n, i], {Round[C Re[roots[[i]]]], Round[C Im[roots[[i]]]]}], {i, n}];
  L = LatticeReduce[M];
  rels = Select[L, Max[Abs[Take[#, -2]]] <= 10 n Max[1, Max[Abs[Take[#, n]]]] && Max[Abs[Take[#, n]]] < 10^((dig - 15)/3) &];
  parent = Range[Length[facs]];
  find[i_] := If[parent[[i]] === i, i, find[parent[[i]]]];
  Do[With[{sup = DeleteDuplicates[owner[[Flatten[Position[Take[rel, n], c_ /; c =!= 0, {1}, Heads -> False]]]]]},
      Do[With[{a = find[sup[[1]]], b = find[s]}, If[a =!= b, parent[[b]] = a]], {s, Rest[sup]}]],
    {rel, rels}];
  Values[GroupBy[Range[Length[facs]], find]] /. k_Integer :> facs[[k]]];

(* -------------------------------------------------------------------------- *)
(* Stage 1: one factor at a time over K(gamma) (per-value divisors).          *)
(* -------------------------------------------------------------------------- *)

gbFactors::usage = "gbFactors[ctx] is the list of the monic irreducible factors of the residue polynomial ctx[\"R\"] in ctx[\"Z\"].";
gbFactors[ctx_Association] := tragerMonic[#, ctx["Z"]] & /@ (First /@ Select[tragerFactorList[ctx["R"]], !FreeQ[#[[1]], ctx["Z"]] &]);

gbPerFactorStage::usage = "gbPerFactorStage[ctx, r, model] is the first stage of the decision: for each irreducible factor q of the residue polynomial, over K = Q(gamma), q(gamma) = 0, the per-value divisor Delta(gamma) - kappa P (P the place at infinity, kappa = deg Delta(gamma)), its only possible order N_q (two good primes) and one weighted test of N_q Delta(gamma) (gbPrincipal). An Association with the stage's data and \"Logs\" -> {{q, N_q, p_q(x, Y, Z)}, ...} (the format of kauersLogTerms: (1/N_q) Sum_gamma gamma Log[p_q(gamma)]), or with \"Failed\" -> reason when some factor's divisor is not shown torsion (no verdict: the Q-basis stage decides).";
gbPerFactorStage[ctx_Association, r_List, model_Association] := Module[
  {B = ctx["B"], Z = ctx["Z"], Y = ctx["Ysym"], x, curve, facs, rows = {}, failed = None},
  x = B["x"]; curve = Y^model["m"] - model["G"];
  facs = gbFactors[ctx];
  Do[
    If[failed === None,
      Module[{K, gamma, A, kappa, spec, octx, tor, Nq, gens, deg, base, vars, pg},
        If[Exponent[q, Z] === 1,
          K = baseField[]; gamma = -Coefficient[q, Z, 0],
          With[{fr = kauersFieldOfRoot[q, Z]}, K = fr["F"]; gamma = fr["gamma"]]];
        A = First[residueData[K, B, gamma, ctx["N"], ctx["Ep"], ctx["Bp"]]];
        kappa = Exponent[A, x];
        spec = <|"res" -> {gamma}, "b" -> {1}, "ref" -> {"Pinf", -kappa}|>;
        octx = Join[ctx, <|"F" -> K, "residues" -> {gamma}, "alpha" -> None|>];
        tor = gbTorsionOrder[octx, spec];
        Nq = tor[[1]];
        If[!IntegerQ[Nq],
          failed = If[Nq === Infinity, "the per-value divisor of " <> ToString[q, InputForm] <> " has infinite order",
            "the order search declined"];
          AppendTo[rows, <|"Factor" -> q, "Divisor" -> {{gamma, 1}}, "Kappa" -> kappa, "Order" -> Nq, "Certificate" -> tor[[2]]|>],
          vars = If[K["Type"] === "NF", {x, Y, K["t"]}, {x, Y}];
          base = If[K["Type"] === "NF", {curve, K["mu"]}, {curve}];
          {gens, deg} = gbPlaceGenerators[K, ctx, gamma, Nq, Y];
          pg = gbPrincipal[Join[gens, base], model, vars];
          AppendTo[rows, <|"Factor" -> q, "Field" -> K, "Gamma" -> gamma, "Divisor" -> {{gamma, 1}}, "Kappa" -> kappa, "Order" -> Nq,
            "Ideal" -> Join[gens, base], "Variables" -> vars, "Test" -> pg|>];
          If[!pg["Principal"], failed = "N Delta(gamma) - N kappa P is not principal for " <> ToString[q, InputForm]]]]],
    {q, facs}];
  If[failed =!= None, Return[<|"Rows" -> rows, "Failed" -> failed|>, Module]];
  (* the logands as polynomials in x, Y and the generator Z of K (= the root
     symbol of q: kauersFieldOfRoot) *)
  <|"Rows" -> rows, "Logs" -> ({#["Factor"], #["Order"],
      If[#["Field"]["Type"] === "NF", #["Test"]["Generator"] /. #["Field"]["t"] -> Z, #["Test"]["Generator"]]} & /@ rows)|>];

(* -------------------------------------------------------------------------- *)
(* Stage 2: the Q-basis divisors (complete).                                  *)
(* -------------------------------------------------------------------------- *)

gbGroupData::usage = "gbGroupData[ctx, R] is the residue data of the factor product R over the field of its roots: <|\"F\", \"residues\", \"basis\", \"coeffs\"|> (residueField, qBasis).";
gbGroupData[ctx_Association, R_] := Module[{rf = residueField[R, ctx["Z"], ctx["t"]], qb},
  qb = qBasis[rf["F"], rf["roots"]];
  <|"F" -> rf["F"], "residues" -> rf["roots"], "basis" -> qb["basis"], "coeffs" -> qb["coeffs"]|>];

gbBasisDivisor::usage = "gbBasisDivisor[gctx, j, model] runs the decision for the j-th Q-basis divisor delta_j = A_j - B_j of the group data gctx: its order N_j, the ideals a = I(N_j A_j) and b = I(N_j B_j), g the <-least element of b, the tested ideal T = (g a : b) and its weighted test. An Association (\"Order\", \"Certificate\", \"Positive\", \"Negative\", \"Ideals\", \"Test\", \"g\", \"Variables\", ...).";
gbBasisDivisor[gctx_Association, j_Integer, model_Association] := Module[
  {F = gctx["F"], B = gctx["B"], Y = gctx["Ysym"], x, b, spec, tor, Nj, vars, base, W, pos, neg, aI, bI, gpr, g, T, pg, out},
  x = B["x"];
  b = gctx["coeffs"][[All, j]];
  pos = Select[Transpose[{gctx["residues"], b}], #[[2]] > 0 &];
  neg = Select[Transpose[{gctx["residues"], -b}], #[[2]] > 0 &];
  out = <|"Basis" -> gctx["basis"][[j]], "b" -> b, "Positive" -> pos, "Negative" -> neg|>;
  spec = <|"res" -> gctx["residues"], "b" -> b, "ref" -> None|>;
  tor = gbTorsionOrder[gctx, spec];
  Nj = tor[[1]];
  out = Join[out, <|"Order" -> Nj, "Certificate" -> tor[[2]]|>];
  If[!IntegerQ[Nj], Return[out, Module]];
  vars = If[F["Type"] === "NF", {x, Y, F["t"]}, {x, Y}];
  base = If[F["Type"] === "NF", {Y^model["m"] - model["G"], F["mu"]}, {Y^model["m"] - model["G"]}];
  W = gbWeightMatrix[model, Length[vars] - 2];
  aI = gbDivisorIdeal[F, gctx, pos[[All, 1]], Nj pos[[All, 2]], base, vars, W];
  bI = gbDivisorIdeal[F, gctx, neg[[All, 1]], Nj neg[[All, 2]], base, vars, W];
  (* the negative part: g = Prod A_i^(N b_i) has divisor N B + C - deg(g) m P,
     C = Sum_i N b_i Delta'(alpha_i) the conjugate places, so that
     N delta = div(f/g) for f a generator of I(N A) I(C) when that is principal
     (the ideal quotient g O : I(N B) = I(C), here in closed form) *)
  If[neg === {},
    g = 1; T = aI[[1]],
    With[{cj = gbConjugateGenerators[F, gctx, #[[1]], Nj #[[2]], Y] & /@ neg},
      g = kc[F, Times @@ cj[[All, 3]]];
      T = gbIdealFromPieces[Join[
        If[aI[[1]] === {1}, {}, {gbProper[aI[[1]], base]}], cj[[All, 1]]], base, vars, W]]];
  pg = gbPrincipal[T, model, vars];
  Join[out, <|"Variables" -> vars, "Base" -> base, "Ideals" -> {aI[[1]], bI[[1]]}, "IdealDegrees" -> {aI[[2]], bI[[2]]},
    "g" -> g, "Test" -> pg|>]];

gbLogDerivative::usage = "gbLogDerivative[F, B, p, Y] is p'/p as an element over F for the polynomial p in x, Y (and the generator of F).";
gbLogDerivative[F_Association, B_Association, p_, Y_Symbol] := Module[{pa},
  If[FreeQ[p, B["x"]] && FreeQ[p, Y], Return[afZero[B], Module]];
  pa = afFromY[F, B, kc[F, p], Y];
  afTimes[F, B, afD[F, B, pa], rationalElementInverse[F, B, pa]]];

gbGroupLogDifferential::usage = "gbGroupLogDifferential[gctx, rows] is Sum_j (beta_j/N_j) (f_j'/f_j - g_j'/g_j) over the group's field, taken down to Q: the log part of a Galois-stable set of residues is invariant (sigma permutes the Q-basis divisors and their generators up to constants), so its coordinates are rational; an internal error otherwise.";
gbGroupLogDifferential[gctx_Association, rows_List] := Module[{F = gctx["F"], B = gctx["B"], Y = gctx["Ysym"], acc, c},
  acc = afZero[B];
  Do[
    c = kc[F, rw["Basis"]/rw["Order"]];
    acc = afPlus[F, acc, afScale[F, c, gbLogDerivative[F, B, rw["Test"]["Generator"], Y]]];
    If[rw["g"] =!= 1, acc = afMinus[F, acc, afScale[F, c, gbLogDerivative[F, B, rw["g"], Y]]]],
    {rw, rows}];
  acc = rc[F, #] & /@ acc;
  If[F["Type"] === "NF",
    If[!FreeQ[acc, F["t"]], throwInternal["GroebnerLogPartNotRational", <|"acc" -> acc|>]]];
  acc];

gbQBasisStage::usage = "gbQBasisStage[ctx, r, model] is the complete stage of the decision: the factors of the residue polynomial grouped by Q-linear relations (gbRelationGroups), each group's Q-basis divisors over the field of its residues decided by gbBasisDivisor. An Association with \"Groups\" (a list of {group data, rows}) and \"Verdict\" -> \"Torsion\" (every divisor principal at its order; \"LogDifferential\" the log part as an element over Q), \"NotElementary\" (\"Certificate\": NonTorsion or NotPrincipal for one divisor -- with one group only, else the stage reruns with all factors together), or \"Decline\".";
gbQBasisStage[ctx_Association, r_List, model_Association] := gbQBasisStage[ctx, r, model, Automatic];
gbQBasisStage[ctx_Association, r_List, model_Association, grouping_] := Module[{facs, groups, res = {}, verdict = "Torsion", cert = None},
  facs = gbFactors[ctx];
  groups = If[grouping === Automatic, gbRelationGroups[facs, ctx["Z"]], {facs}];
  Catch[
    Do[
      Module[{gd, gctx, rows = {}, crude = Times @@ (Factorial[Exponent[#, ctx["Z"]]] & /@ grp)},
        (* the field of the group's residues has degree up to crude (the
           splitting field): past tragerOption["GroebnerFieldDegreeMax"] no
           verdict (the trace certificate over Q(gamma) ran before) *)
        If[crude > tragerOption["GroebnerFieldDegreeMax"],
          verdict = "Decline"; cert = {"Decline", "the field of the residues may have degree " <> ToString[crude] <>
            " (past tragerOption[\"GroebnerFieldDegreeMax\"])"};
          Throw[Null, "gbStop"]];
        gd = gbGroupData[ctx, Expand[Times @@ grp]];
        gctx = Join[ctx, gd, <|"alpha" -> None|>];
        Do[
          With[{rw = gbBasisDivisor[gctx, j, model]},
            AppendTo[rows, rw];
            Which[
              rw["Order"] === $Failed,
                verdict = "Decline"; cert = {"Decline", rw["Certificate"]},
              rw["Order"] === Infinity,
                verdict = "NotElementary"; cert = {"NonTorsion", Join[rw["Certificate"][[2]], <|"Divisor" -> Length[res] + 1 -> j|>]},
              !TrueQ[rw["Test"]["Principal"]],
                verdict = "NotElementary";
                cert = {"NotPrincipal", <|"Divisor" -> Length[res] + 1 -> j, "Order" -> rw["Order"],
                  "Weight" -> rw["Test"]["Weight"], "Degree" -> rw["Test"]["Degree"]|>}];
            If[verdict =!= "Torsion", AppendTo[res, {gctx, rows}]; Throw[Null, "gbStop"]]],
          {j, Length[gd["basis"]]}];
        AppendTo[res, {gctx, rows}]],
      {grp, groups}],
    "gbStop"];
  (* a group's divisor not torsion is a certificate only when the groups are
     the whole residue set (a missed relation would make it wrong) *)
  If[verdict === "NotElementary" && Length[groups] > 1, Return[gbQBasisStage[ctx, r, model, "One"], Module]];
  If[verdict =!= "Torsion",
    Return[<|"Groups" -> res, "Verdict" -> verdict, "Certificate" -> cert, "GroupFactors" -> groups|>, Module]];
  <|"Groups" -> res, "Verdict" -> "Torsion", "GroupFactors" -> groups,
    "LogDifferential" -> Fold[afPlus[baseField[], #1, #2] &, afZero[ctx["B"]], gbGroupLogDifferential @@@ res]|>];

(* -------------------------------------------------------------------------- *)
(* The decision on one component.                                             *)
(* -------------------------------------------------------------------------- *)

gbRootShift::usage = "gbRootShift[c, m, G, x, z, a] moves the place over the root a of G (multiplicity e prime to m: one place, totally ramified, rational) to infinity: x = a + 1/z, Y = Y1/z^k (k = Ceiling[deg G/m]), as shiftCurve does for an ordinary point. <|\"a\" -> a, \"k\" -> k, \"G\" -> Gz, \"c\" -> cz|>; Gz has degree k m - e, prime to m.";
gbRootShift[c_, m_Integer, G_, x_Symbol, z_Symbol, a_] := Module[{M = Exponent[G, x], k},
  k = Ceiling[M/m];
  <|"a" -> a, "k" -> k,
    "G" -> Expand[z^(k m - M) Expand[z^M (G /. x -> a + 1/z)]],
    "c" -> tragerTogether[-(c /. x -> a + 1/z)/z^(k + 2)]|>];

gbComponentFrame::usage = "gbComponentFrame[c, x, m, G] chooses the one-point model for the component c(x) Y dx on Y^m = G(x): the curve itself when it is of C_ab type (gbCabModel) and the differential is regular at infinity, else the first rational root a of G of multiplicity prime to m for which x = a + 1/z gives a C_ab curve on which it is regular at infinity (gbRootShift). <|\"Model\", \"B\", \"f\", \"Shift\" (None or the shift record), \"w\" (the model's variable)|>; a Decline \"NoOnePointModel\" when there is none.";
gbComponentFrame[c_, x_Symbol, m_Integer, G_] := Module[{F = baseField[], mod, B0, f0, z = gbShiftSymbol},
  If[!gbConstantFieldQ[],
    throwDecline["Groebner: the constant field is not Q", <|"gbReason" -> "ConstantField"|>]];
  mod = gbCabModel[m, G, x];
  If[mod =!= None,
    B0 = curveBasis[m, G, x]; f0 = PadRight[{0, tragerTogether[c]}, m];
    If[regularAtInfinityQ[F, B0, f0],
      Return[<|"Model" -> Join[mod, <|"Frame" -> "Identity"|>], "B" -> B0, "f" -> f0, "Shift" -> None, "w" -> x|>, Module]]];
  Do[
    With[{sh = gbRootShift[c, m, G, x, z, a]},
      With[{md = gbCabModel[m, sh["G"], z]},
        If[md =!= None,
          With[{Bz = curveBasis[m, sh["G"], z], fz = PadRight[{0, sh["c"]}, m]},
            If[regularAtInfinityQ[F, Bz, fz],
              Return[<|"Model" -> Join[md, <|"Frame" -> {"Root", a}|>], "B" -> Bz, "f" -> fz, "Shift" -> sh, "w" -> z|>, Module]]]]]],
    {a, frameRoots[F, G, m, x]}];
  throwDecline["Groebner: no one-point model of C_ab type (gcd(m, deg G) > 1 or G not squarefree, and no rational branch point to move to infinity)",
    <|"gbReason" -> "NoOnePointModel"|>]];
gbShiftSymbol::usage = "gbShiftSymbol is the variable z of the one-point model after a shift x = a + 1/z (a fixed symbol).";

gbDecideComponent::usage = "gbDecideComponent[c, x, m, G, stages] decides the integral of the component c(x) Y dx on Y^m = G(x) on a one-point model: frame (gbComponentFrame), Hermite reduction, the pole-at-infinity and no-residue certificates, then the stages (a list of \"PerFactor\" and \"QBasis\", in order; the first that decides wins). An Association with \"Verdict\" (\"Elementary\", \"NotElementary\", \"Decline\"), \"Certificate\", \"Engine\", \"Stage\", the stage data, the Hermite part (\"Algebraic\", coordinates in the model), the remainder \"r\", the context \"ctx\" and the frame. Throws only internal errors.";
gbDecideComponent[c_, x_Symbol, m_Integer, G_, stages_List] := Module[
  {fr, model, B, F = baseField[], her, v, r, cr, w, res, ctx, out, st, Y = gbYSymbol},
  fr = catchTrager[gbComponentFrame[c, x, m, G]];
  If[tragerFailQ[fr],
    Return[<|"Verdict" -> "Decline", "Certificate" -> {"Decline", fr[[2]]}, "Reason" -> Lookup[fr[[3]], "gbReason", "Decline"],
      "Engine" -> None|>, Module]];
  model = fr["Model"]; B = fr["B"]; w = fr["w"];
  her = hermiteReduce[B, fr["f"]];
  v = her["Algebraic"]; r = her["Remainder"];
  If[!AllTrue[Delete[r, 2], # === 0 &] || !AllTrue[Delete[v, 2], # === 0 &], throwInternal["ComponentLeftCoordinateOne"]];
  out = <|"Frame" -> fr, "Model" -> model, "Algebraic" -> v, "r" -> r, "Y" -> Y|>;
  If[!regularAtInfinityQ[F, B, r],
    Return[Join[out, <|"Verdict" -> "NotElementary", "Certificate" -> {"PoleAtInfinity", <|"Remainder" -> afToY[B, r, Y]|>},
      "Engine" -> "Hermite"|>], Module]];
  cr = tragerTogether[r[[2]]];
  If[cr === 0, Return[Join[out, <|"Verdict" -> "Elementary", "Certificate" -> {"Principal", <||>}, "Engine" -> "Hermite",
    "Stage" -> None, "Logs" -> {}, "Remainder" -> afZero[B]|>], Module]];
  res = componentResiduePolynomial[Numerator[cr], Denominator[cr], m, B["G"], w];
  If[res["R"] === 1,
    assertHolomorphic[F, B, r, "groebnerNoResidues"];
    Return[Join[out, <|"Verdict" -> "NotElementary", "Certificate" -> {"NonzeroRemainder", <|"Remainder" -> afToY[B, r, Y], "Residues" -> {}|>},
      "Engine" -> "Hermite", "Remainder" -> r|>], Module]];
  ctx = Join[res, <|"B" -> B, "genus" -> curveGenus[m, B["G"], w], "N" -> Numerator[cr], "E" -> Denominator[cr],
    "Ep" -> Expand[D[Denominator[cr], w]], "Ysym" -> Y, "alpha" -> None|>];
  out = Join[out, <|"ctx" -> ctx|>];
  Do[
    Switch[stage,
      "PerFactor",
        st = gbPerFactorStage[ctx, r, model];
        If[!KeyExistsQ[st, "Failed"],
          With[{resid = kauersResidual[ctx, r, st["Logs"]]},
            Return[Join[out, <|"Stage" -> "PerFactor", "StageData" -> st, "Remainder" -> resid, "Engine" -> "GroebnerPerFactor",
              If[afZeroQ[F, resid],
                <|"Verdict" -> "Elementary", "Certificate" -> {"Principal", <|"Orders" -> st["Logs"][[All, 2]]|>}|>,
                assertHolomorphic[F, B, resid, "groebnerPerFactorRemainder"];
                <|"Verdict" -> "NotElementary", "Certificate" -> {"NonzeroRemainder", <|"Remainder" -> afToY[B, resid, Y]|>}|>]|>], Module]]];
        out = Join[out, <|"PerFactor" -> st|>],
      "QBasis",
        (* a field of all residues larger than one residue's: first the trace
           functionals over Q(gamma) ([T]; traceCertificate), a certificate
           that needs no splitting field (any Q-linear functional of the
           residues maps the Q-basis divisors to a torsion divisor when the
           integral is elementary) *)
        If[Times @@ (Factorial[Exponent[#, ctx["Z"]]] & /@ gbFactors[ctx]) > 2,
          With[{tc = catchTrager[traceCertificate[ctx]]},
            If[MatchQ[tc, tragerFail["NonElementary", _, _]],
              Return[Join[out, <|"Stage" -> "Trace", "Engine" -> "GroebnerQBasis", "Verdict" -> "NotElementary",
                "Certificate" -> {"NonTorsion", Join[<|"Functional" -> "Trace", "Reason" -> tc[[2]]|>,
                  KeyTake[If[AssociationQ[tc[[3]]], tc[[3]], <||>], {"Primes", "Orders", "OrderModP"}]]}|>], Module]];
            If[tragerFailQ[tc] && tc[[1]] === "Internal", Throw[tc, "TragerFail"]]]];
        st = gbQBasisStage[ctx, r, model];
        Switch[st["Verdict"],
          "Torsion",
            With[{resid = afMinus[F, r, st["LogDifferential"]]},
              Return[Join[out, <|"Stage" -> "QBasis", "StageData" -> st, "Remainder" -> resid, "Engine" -> "GroebnerQBasis",
                If[afZeroQ[F, resid],
                  <|"Verdict" -> "Elementary", "Certificate" -> {"Principal",
                    <|"Orders" -> Flatten[Map[Function[rw, rw["Order"]], #[[2]]] & /@ st["Groups"]]|>}|>,
                  assertHolomorphic[F, B, resid, "groebnerQBasisRemainder"];
                  <|"Verdict" -> "NotElementary", "Certificate" -> {"NonzeroRemainder", <|"Remainder" -> afToY[B, resid, Y]|>}|>]|>], Module]],
          "NotElementary",
            Return[Join[out, <|"Stage" -> "QBasis", "StageData" -> st, "Engine" -> "GroebnerQBasis", "Verdict" -> "NotElementary",
              "Certificate" -> st["Certificate"]|>], Module],
          _,
            Return[Join[out, <|"Stage" -> "QBasis", "StageData" -> st, "Engine" -> None, "Verdict" -> "Decline",
              "Certificate" -> st["Certificate"],
              "Reason" -> If[StringQ[st["Certificate"][[2]]] && StringContainsQ[st["Certificate"][[2]], "GroebnerFieldDegreeMax"],
                "ResidueFieldTooLarge", "TorsionSearch"]|>], Module]]],
    {stage, stages}];
  Join[out, <|"Verdict" -> "Decline", "Certificate" -> {"Decline", "no stage decided"}, "Reason" -> "Stages", "Engine" -> None|>]];
gbYSymbol::usage = "gbYSymbol is the curve generator Y of the one-point model (a fixed symbol).";

gbLogExpressions::usage = "gbLogExpressions[d, Yexpr] is the log part of the decided component d as pipeline log terms {{coef, arg}, ..., {coef, rootsum, \"RootSum\"}} in the model's variable and Yexpr for the curve generator: (1/N_q) RootSum[q, # Log[p_q(#)] &] per factor (stage PerFactor), (beta_j/N_j) Log[f_j/g_j] per Q-basis divisor, with explicit algebraic numbers (stage QBasis).";
gbLogExpressions[d_Association, Yexpr_] := Switch[d["Stage"],
  None, {},
  "PerFactor", kauersLogExpressions[d["ctx"], d["StageData"]["Logs"], gbYSymbol] /. gbYSymbol -> Yexpr,
  "QBasis", Flatten[Function[grp, Function[rw,
      {fieldValue[grp[[1]]["F"], rw["Basis"]/rw["Order"]],
       Together[fieldValue[grp[[1]]["F"], rw["Test"]["Generator"]]/fieldValue[grp[[1]]["F"], rw["g"]]] /. gbYSymbol -> Yexpr}] /@ grp[[2]]] /@
      d["StageData"]["Groups"], 1]];

(* -------------------------------------------------------------------------- *)
(* The pipeline entries: Method -> "Groebner" and TragerKauers.               *)
(* -------------------------------------------------------------------------- *)

groebnerIntegrateComponent::usage = "groebnerIntegrateComponent[c, x, m, G] integrates the component c(x) Y dx on Y^m = G for Method -> \"Groebner\" (and TragerKauers first): the decision on a one-point model (gbDecideComponent, stages PerFactor then QBasis). <|\"Algebraic\", \"Logs\", \"Y\", \"Engine\"|> in the pipeline format (integrateComponent), the answer exactly verified; throws the NonElementary certificate, or a Decline (no one-point model, a declined order search).";
groebnerIntegrateComponent[c_, x_Symbol, m_Integer, G_] := Module[{d, Y = Unique["Y"], sh, w, vExpr, logs},
  d = gbDecideComponent[c, x, m, G, gbStages[]];
  gbNoteEngine[{m, G, x}, d];
  Switch[d["Verdict"],
    "Decline", throwDecline["Groebner: " <> ToString[d["Reason"]], <|"gbReason" -> d["Reason"]|>],
    "NotElementary", throwNonElementary[
      If[d["Engine"] === "Hermite", gbCertificateText[d["Certificate"]],
        "Groebner decision (" <> ToString[d["Engine"]] <> "): " <> gbCertificateText[d["Certificate"]]],
      <|"Certificate" -> d["Certificate"]|>]];
  sh = d["Frame"]["Shift"]; w = d["Frame"]["w"];
  vExpr = afToY[d["Frame"]["B"], d["Algebraic"], Y];
  logs = gbLogExpressions[d, Y];
  If[sh =!= None,
    vExpr = unshift[vExpr, sh, x, w, Y];
    logs = ReplacePart[#, 2 -> unshift[#[[2]], sh, x, w, Y]] & /@ logs];
  <|"Algebraic" -> Together[vExpr], "Logs" -> logs, "Y" -> Y, "Engine" -> d["Engine"]|>];

gbStages::usage = "gbStages[] is the list of stages of the decision: {\"PerFactor\", \"QBasis\"}, or {\"QBasis\"} when tragerOption[\"GroebnerPerFactor\"] is False.";
gbStages[] := If[TrueQ[tragerOption["GroebnerPerFactor"]], {"PerFactor", "QBasis"}, {"QBasis"}];

gbCertificateText::usage = "gbCertificateText[cert] is a one-line description of a non-elementarity certificate of the decision.";
gbCertificateText[cert_] := Switch[cert[[1]],
  "NonTorsion", If[AssociationQ[cert[[2]]] && KeyExistsQ[cert[[2]], "Functional"],
    "a trace functional of the residues gives a divisor of infinite order over Q(gamma)",
    "a Q-basis residue divisor has infinite order (two good primes disagree)"],
  "NotPrincipal", "N delta is not principal at its only possible order N (least pole order " <>
    ToString[cert[[2]]["Weight"]] <> " > degree " <> ToString[cert[[2]]["Degree"]] <> ")",
  "NonzeroRemainder", If[MatchQ[cert, {_, a_Association /; Lookup[a, "Residues", None] === {}}],
    "the Hermite remainder is a nonzero holomorphic differential (no residues)",
    "the residues are matched and the remainder is a nonzero holomorphic differential"],
  "PoleAtInfinity", "the Hermite remainder has a pole at infinity",
  _, ToString[cert]];

gbNoteEngine::usage = "gbNoteEngine[curve, d] appends {curve, engine, verdict} to Trager`$LogPartEngineLog when that is a list (the record of which engine answered each component).";
gbNoteEngine[curve_, d_Association] :=
  If[ListQ[Trager`$LogPartEngineLog],
    Trager`$LogPartEngineLog = Append[Trager`$LogPartEngineLog,
      <|"Curve" -> curve, "Engine" -> d["Engine"], "Verdict" -> d["Verdict"]|>]];
gbNoteEngine[curve_, engine_String] :=
  If[ListQ[Trager`$LogPartEngineLog],
    Trager`$LogPartEngineLog = Append[Trager`$LogPartEngineLog, <|"Curve" -> curve, "Engine" -> engine|>]];

kauersGroebnerComponent::usage = "kauersGroebnerComponent[c, x, m, G] is the TragerKauers route of a component: the Groebner decision (groebnerIntegrateComponent: Kauers' per-factor ideals under the weighted order, then the complete Q-basis core) within tragerOption[\"GroebnerKauersBudget\"] CPU seconds; None when it declines (no one-point model, the budget), so that the caller runs Kauers' lexicographic heuristic and Trager's construction. A certificate is thrown (the decision is complete).";
kauersGroebnerComponent[c_, x_Symbol, m_Integer, G_] := Module[{k},
  k = catchTrager[Internal`CPUTimeConstrained[groebnerIntegrateComponent[c, x, m, G], tragerOption["GroebnerKauersBudget"],
        tragerFail["Decline", "Groebner: past tragerOption[\"GroebnerKauersBudget\"]", <||>]]];
  Which[
    AssociationQ[k], k,
    tragerRetryableQ[k], None,
    True, Throw[k, "TragerFail"]]];

(* -------------------------------------------------------------------------- *)
(* The public driver.                                                          *)
(* -------------------------------------------------------------------------- *)

gbPublicSymbols::usage = "gbPublicSymbols[e, extra] replaces the working symbols of the decision (the model's Y and z, the residue-field generators, the residue variable) by the fixed public symbols Trager`Y, Trager`z, Trager`t, Trager`Z, so that the value is the same in every session.";
gbPublicSymbols[e_, extra_List] := e /. Join[{gbYSymbol -> Trager`Y, gbShiftSymbol -> Trager`z}, extra];

gbComponentOf::usage = "gbComponentOf[f, x] is the one algebraic component of the integrand f: <|\"c\", \"m\", \"G\", \"Yexpr\" (the curve generator Y as an expression in the integrand's radical), \"rho\" (a locally constant unit, 1 on an exact curve), \"a0\" (the rational part)|>, or a Decline record (an Association with \"Verdict\" -> \"Decline\") when f is not a rational function times one radical power on a curve Y^m = G.";
gbComponentOf[f_, x_Symbol] := Module[{cf, n, coeffs, idx, i, cc, yexpr},
  cf = catchTrager[canonicalForm[f, x]];
  If[tragerFailQ[cf], Return[gbDeclineRecord["Integrand", cf[[2]]], Module]];
  n = cf["n"]; coeffs = cf["coeffs"];
  If[n === 1, Return[gbDeclineRecord["NoRadical", "a rational function (no curve)"], Module]];
  idx = Select[Range[1, n - 1], coeffs[[# + 1]] =!= 0 &];
  If[Length[idx] =!= 1, Return[gbDeclineRecord["SeveralComponents",
    "the integrand has " <> ToString[Length[idx]] <> " algebraic components"], Module]];
  i = First[idx];
  cc = componentCurve[n, cf["g"], i, x];
  yexpr = radicalExpression[cf];
  If[cc["m"] === 1, Return[gbDeclineRecord["NoRadical", "the component is a rational function"], Module]];
  <|"c" -> Together[coeffs[[i + 1]] cc["s"]], "m" -> cc["m"], "G" -> cc["G"], "a0" -> coeffs[[1]],
    "Yexpr" -> If[cc["exact"], yexpr^i/cc["s"], cc["G"]^(1/cc["m"])],
    "rho" -> If[cc["exact"], 1, (yexpr^i/cc["s"])/cc["G"]^(1/cc["m"])]|>];

gbDeclineRecord::usage = "gbDeclineRecord[reason, text] is the record of a declined decision: <|\"Verdict\" -> \"Decline\", \"Reason\" -> reason, \"Certificate\" -> {\"Decline\", text}, \"Engine\" -> None|>.";
gbDeclineRecord[reason_String, text_] := <|"Verdict" -> "Decline", "Reason" -> reason, "Certificate" -> {"Decline", text}, "Engine" -> None|>;

gbLogPartData::usage = "gbLogPartData[f, x, stages] is the record of the decision for the integrand f (one algebraic component on a curve Y^m = G, plus a rational part): the Association returned by Trager`GroebnerLogPart.";
gbLogPartData[f_, x_Symbol, stages_List] := Module[{co, Yexpr, rho, d, ctx, symRules, logExpr, st, rowsAll, model, alg, back, rat},
  co = gbComponentOf[f, x];
  If[KeyExistsQ[co, "Verdict"], Return[co, Module]];
  Yexpr = co["Yexpr"]; rho = co["rho"];
  d = gbDecideComponent[co["c"], x, co["m"], co["G"], stages];
  model = Lookup[d, "Model", None];
  ctx = Lookup[d, "ctx", None];
  symRules = If[AssociationQ[ctx], {ctx["Z"] -> Trager`Z, ctx["t"] -> Trager`t}, {}];
  st = Lookup[d, "StageData", None];
  rowsAll = Which[
    Lookup[d, "Stage", None] === "QBasis", Flatten[#[[2]] & /@ st["Groups"], 1],
    Lookup[d, "Stage", None] === "PerFactor", st["Rows"],
    KeyExistsQ[d, "PerFactor"], d["PerFactor"]["Rows"],
    True, {}];
  (* back to the integrand's x and radical *)
  back = If[KeyExistsQ[d, "Frame"] && d["Frame"]["Shift"] =!= None,
    Function[e, unshift[e, d["Frame"]["Shift"], x, d["Frame"]["w"], gbYSymbol] /. gbYSymbol -> Yexpr],
    Function[e, e /. gbYSymbol -> Yexpr]];
  logExpr = If[d["Verdict"] === "Elementary",
    back[rho Total[If[Length[#] === 3, #[[1]] #[[2]], #[[1]] Log[#[[2]]]] & /@ gbLogExpressions[d, gbYSymbol]]],
    None];
  alg = If[KeyExistsQ[d, "Algebraic"], rho Together[back[afToY[d["Frame"]["B"], d["Algebraic"], gbYSymbol]]], None];
  rat = If[d["Verdict"] === "Elementary", rationalIntegral[co["a0"], x], None];
  gbPublicSymbols[
    <|"Curve" -> {gbYSymbol^co["m"] == co["G"]},
      "Model" -> If[AssociationQ[model], gbModelRecord[model], None],
      "Residues" -> If[AssociationQ[ctx], gbResidueList[ctx], {}],
      "QBasis" -> gbRowValue[d, rowsAll, "Basis"],
      "Divisors" -> gbRowValue[d, rowsAll, "Divisor"],
      "Ideals" -> gbRowValue[d, rowsAll, "Ideals"],
      "Orders" -> gbRowValue[d, rowsAll, "Order"],
      "Bases" -> gbRowValue[d, rowsAll, "BasisGB"],
      "Weights" -> gbRowValue[d, rowsAll, "Weight"],
      "Degrees" -> gbRowValue[d, rowsAll, "Degree"],
      "Generators" -> gbRowValue[d, rowsAll, "Generator"],
      "LogPart" -> logExpr,
      "AlgebraicPart" -> alg,
      "Remainder" -> If[KeyExistsQ[d, "Remainder"] && ListQ[d["Remainder"]],
        rho Together[back[afToY[d["Frame"]["B"], d["Remainder"], gbYSymbol]]], None],
      "Antiderivative" -> If[d["Verdict"] === "Elementary", rat + alg + logExpr, None],
      "Verdict" -> d["Verdict"],
      "Certificate" -> d["Certificate"],
      "Engine" -> Lookup[d, "Engine", None],
      "Stage" -> Lookup[d, "Stage", None],
      "Reason" -> Lookup[d, "Reason", None]|>,
    symRules]];

gbResidueDivisorIdeals::usage = "gbResidueDivisorIdeals[f, x, k] is, for the integrand f on a one-point model, the Q-basis divisors delta_j = A_j - B_j of its residues (all residues in one field) as pairs of ideals {I(k A_j), I(k B_j)} (reduced bases under the weighted order): <|\"Curve\", \"Model\", \"Residues\", \"QBasis\", \"Divisors\", \"Ideals\", \"Degrees\"|>, or the decline / certificate record of the front end (no model, a pole at infinity, no residues).";
gbResidueDivisorIdeals[f_, x_Symbol, k_Integer] := Module[{co, d, ctx, model, gd, gctx, F, vars, base, W, rows},
  co = gbComponentOf[f, x];
  If[KeyExistsQ[co, "Verdict"], Return[co, Module]];
  d = gbDecideComponent[co["c"], x, co["m"], co["G"], {}];
  If[!KeyExistsQ[d, "ctx"], Return[gbPublicSymbols[KeyTake[d, {"Verdict", "Certificate", "Engine", "Reason"}], {}], Module]];
  ctx = d["ctx"]; model = d["Model"];
  gd = gbGroupData[ctx, ctx["R"]];
  gctx = Join[ctx, gd, <|"alpha" -> None|>];
  F = gd["F"];
  vars = If[F["Type"] === "NF", {ctx["B"]["x"], gbYSymbol, F["t"]}, {ctx["B"]["x"], gbYSymbol}];
  base = If[F["Type"] === "NF", {gbYSymbol^model["m"] - model["G"], F["mu"]}, {gbYSymbol^model["m"] - model["G"]}];
  W = gbWeightMatrix[model, Length[vars] - 2];
  rows = Table[
    With[{b = gd["coeffs"][[All, j]]},
      With[{pos = Select[Transpose[{gd["residues"], b}], #[[2]] > 0 &], neg = Select[Transpose[{gd["residues"], -b}], #[[2]] > 0 &]},
        With[{aI = gbDivisorIdeal[F, gctx, pos[[All, 1]], k pos[[All, 2]], base, vars, W],
              bI = gbDivisorIdeal[F, gctx, neg[[All, 1]], k neg[[All, 2]], base, vars, W]},
          {fieldValue[F, gd["basis"][[j]]],
           {{fieldValue[F, #[[1]]], #[[2]]} & /@ pos, {fieldValue[F, #[[1]]], #[[2]]} & /@ neg},
           {aI[[1]], bI[[1]]}, {aI[[2]], bI[[2]]}}]]],
    {j, Length[gd["basis"]]}];
  gbPublicSymbols[<|"Curve" -> {gbYSymbol^co["m"] == co["G"]}, "Model" -> gbModelRecord[model], "Residues" -> gbResidueList[ctx],
    "QBasis" -> rows[[All, 1]], "Divisors" -> rows[[All, 2]], "Ideals" -> rows[[All, 3]], "Degrees" -> rows[[All, 4]]|>,
    {ctx["Z"] -> Trager`Z, ctx["t"] -> Trager`t}]];

gbTorsionOrders::usage = "gbTorsionOrders[f, x] is the list of the only possible orders of the Q-basis divisors of the residues of f (all residues in one field), each <|\"Basis\" -> beta_j, \"Order\" -> N_j or Infinity, \"Certificate\" -> None or {\"NonTorsion\", <|primes, orders|>}|>, by reduction at two good primes; or the decline / certificate record of the front end.";
gbTorsionOrders[f_, x_Symbol] := Module[{co, d, ctx, gd, gctx},
  co = gbComponentOf[f, x];
  If[KeyExistsQ[co, "Verdict"], Return[co, Module]];
  d = gbDecideComponent[co["c"], x, co["m"], co["G"], {}];
  If[!KeyExistsQ[d, "ctx"], Return[gbPublicSymbols[KeyTake[d, {"Verdict", "Certificate", "Engine", "Reason"}], {}], Module]];
  ctx = d["ctx"];
  gd = gbGroupData[ctx, ctx["R"]];
  gctx = Join[ctx, gd, <|"alpha" -> None|>];
  Table[
    With[{tor = gbTorsionOrder[gctx, <|"res" -> gd["residues"], "b" -> gd["coeffs"][[All, j]], "ref" -> None|>]},
      <|"Basis" -> fieldValue[gd["F"], gd["basis"][[j]]], "Order" -> tor[[1]], "Certificate" -> tor[[2]]|>],
    {j, Length[gd["basis"]]}]];

gbPrincipalPublic::usage = "gbPrincipalPublic[gens, model] is the weighted-order principality test (gbPrincipal) for the public model record model (gbModelRecord): the variables are the model's {x, Y} followed by the other symbols of gens (residue-field generators, whose minimal polynomials are among gens) in canonical order.";
gbPrincipalPublic[gens_List, model_Association] := Module[{xv, Yv, m, n, G, vars, extra, mi},
  {xv, Yv} = model["Variables"]; {m, n} = model["Weights"];
  G = Expand[Yv^m - model["Relation"]];
  extra = Sort[Complement[Select[Variables[gens], Head[#] === Symbol &], {xv, Yv}]];
  vars = Join[{xv, Yv}, extra];
  mi = <|"Type" -> model["Type"], "m" -> m, "n" -> n, "G" -> G, "x" -> xv|>;
  gbPrincipal[Join[gens, If[MemberQ[Expand[gens], Expand[model["Relation"]]], {}, {model["Relation"]}]], mi, vars]];

gbModelRecord::usage = "gbModelRecord[model] is the public record of a one-point model: type, frame, variables, relation, pole-order weights and the weight matrix of the order.";
gbModelRecord[model_Association] := <|"Type" -> model["Type"], "Frame" -> model["Frame"],
  "Variables" -> {model["x"], gbYSymbol}, "Relation" -> gbYSymbol^model["m"] - model["G"],
  "Weights" -> {model["m"], model["n"]}, "WeightMatrix" -> gbWeightMatrix[model, 0]|>;

gbResidueList::usage = "gbResidueList[ctx] is the list of the residues of the component, explicit algebraic numbers (the roots of its residue polynomial).";
gbResidueList[ctx_Association] := Flatten[Function[q, gbRootsOf[q, ctx["Z"]]] /@ gbFactors[ctx]];

gbRootsOf::usage = "gbRootsOf[q, Z] is the list of the roots of the irreducible polynomial q(Z): the rational root of a linear q, Root objects otherwise.";
gbRootsOf[q_, Z_Symbol] := If[Exponent[q, Z] === 1, {-Coefficient[q, Z, 0]/Coefficient[q, Z, 1]},
  With[{body = q /. Z -> Slot[1]}, Table[Root[Function[body], k], {k, Exponent[q, Z]}]]]

gbRowValue::usage = "gbRowValue[d, rows, key] is the list over the divisors of the decided stage of the value key: Basis (beta_j, or the generic residue Root[q, 1] of a factor), Divisor ({A_j, B_j} as lists {{alpha, mult}, ...}), Ideals ({a, b} bases), Order, BasisGB (the reduced basis of the tested ideal), Weight, Degree, Generator (f_j/g_j, field generator explicit).";
gbRowValue[d_Association, rows_List, key_String] := Module[{stage = Lookup[d, "Stage", None], F},
  Map[Function[rw,
    F = Which[KeyExistsQ[rw, "Field"], rw["Field"], stage === "QBasis", gbRowField[d, rw], True, fieldQ[]];
    Switch[key,
      "Basis", If[KeyExistsQ[rw, "Factor"],
        With[{q = rw["Factor"], Z = d["ctx"]["Z"]}, First[gbRootsOf[q, Z]]],
        fieldValue[F, rw["Basis"]]],
      "Divisor", If[KeyExistsQ[rw, "Factor"],
        With[{q = rw["Factor"], Z = d["ctx"]["Z"]},
          {{{First[gbRootsOf[q, Z]], 1}}, {{Infinity, rw["Kappa"]}}}],
        {{fieldValue[F, #[[1]]], #[[2]]} & /@ rw["Positive"], {fieldValue[F, #[[1]]], #[[2]]} & /@ rw["Negative"]}],
      "Ideals", If[KeyExistsQ[rw, "Ideals"], rw["Ideals"], If[KeyExistsQ[rw, "Ideal"], {rw["Ideal"], {1}}, Missing["NotComputed"]]],
      "Order", rw["Order"],
      "BasisGB", If[KeyExistsQ[rw, "Test"], rw["Test"]["Basis"], Missing["NotComputed"]],
      "Weight", If[KeyExistsQ[rw, "Test"], rw["Test"]["Weight"], Missing["NotComputed"]],
      "Degree", If[KeyExistsQ[rw, "Test"], rw["Test"]["Degree"], Missing["NotComputed"]],
      "Generator", If[KeyExistsQ[rw, "Test"],
        If[KeyExistsQ[rw, "Factor"], rw["Test"]["Generator"] /. If[F["Type"] === "NF", F["t"] -> d["ctx"]["Z"], {}],
          Together[fieldValue[F, rw["Test"]["Generator"]]/fieldValue[F, rw["g"]]]],
        Missing["NotComputed"]]]],
    rows]];

gbRowField::usage = "gbRowField[d, rw] is the field of the group a Q-basis row belongs to.";
gbRowField[d_Association, rw_Association] := Module[{g},
  g = SelectFirst[d["StageData"]["Groups"], MemberQ[#[[2]], rw] &, None];
  If[g === None, fieldQ[], g[[1]]["F"]]];
