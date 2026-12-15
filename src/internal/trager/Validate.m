(* ::Package:: *)

(* ========================================================================== *)
(* Validate.m -- recognise the radical and put the integrand in the canonical *)
(*               form f = Sum_{i=0}^{n-1} a_i(x) yh^i.                        *)
(*                                                                            *)
(* Input: an expression in x built from rational operations, rational numbers *)
(* and powers b^r (r a non-integer rational) of ONE radicand b in Q(x).       *)
(* Different powers of the same radicand are merged: b^(1/2) and b^(1/3) are  *)
(* y^3 and y^2 for y = b^(1/6).                                               *)
(*                                                                            *)
(* The radicand is then cleared of its denominator.  With b = p/q (p, q in    *)
(* Q[x]) the algebraic function yh = q y satisfies                            *)
(*        yh^n = q^n b = q^(n-1) p   in Q[x],                                 *)
(* an exact algebraic identity (no branch is chosen: yh is defined as q y).   *)
(* The integrand, rational in (x, y), is rational in (x, yh), and reducing     *)
(* modulo yh^n - g and inverting its denominator in the field                 *)
(* Q(x)[yh]/(yh^n - g) gives the unique coordinates a_i in the power basis.   *)
(* ========================================================================== *)

radicalPowers::usage = "radicalPowers[f, x] lists the distinct subexpressions b^r of f with r a non-integer rational and b depending on x.";
radicalPowers[f_, x_Symbol] := DeleteDuplicates[
  Cases[f, Power[b_, r_Rational] /; !FreeQ[b, x], {0, Infinity}]];

detectRadical::usage = "detectRadical[f, x] finds the single radical of f. It returns <|\"b\" -> b, \"n\" -> n|>, b in Q(x) and n >= 2, such that every radical subexpression of f is a power of b^(1/n); None when f has no radical; or throws: Incomplete outside one simple radical over Q(x) (two different radicands, nested radicals, a transcendental function), Unimplemented for an in-scope case not yet handled (a non-rational constant).";
detectRadical[f_, x_Symbol] := Module[{pows, bases, b0, exps, n},
  If[!FreeQ[f, (Sin | Cos | Tan | Cot | Sec | Csc | Exp | Log | ArcTan | ArcSin |
        ArcCos | Sinh | Cosh | Tanh | Erf | Gamma | Power[E, _])],
    throwIncomplete["transcendental function in the integrand (outside Trager's class; Method -> \"Bronstein\" takes Log/Exp towers)",
      <|"outside" -> "Bronstein"|>]];
  (* an inexact complex number is an atom: _Real does not see inside it *)
  If[!FreeQ[f, _Real | Complex[_Real, _] | Complex[_, _Real]], throwDecline["approximate number in the integrand"]];
  If[!FreeQ[f, c_Complex /; !(TrueQ[tragerConstantI] && constantFieldNumberQ[c])],
    throwUnimplemented["Trager:constants", "complex coefficients (constant field Q(i))"]];
  pows = radicalPowers[f, x];
  (* no radical in x: a rational function, over Q or over a number field Q(theta)
     (algebraic constants are fine there -- canonicalForm routes it to the
     rational integrator) *)
  If[pows === {}, Return[None]];
  If[!FreeQ[f, pc : Power[c_, _Rational] /; FreeQ[c, x] && !(tragerAlgConstants =!= {} && tragerConstAtomQ[pc])],
    throwUnimplemented["Trager:algebraic-constant", "algebraic constant in the integrand (a number-field constant field)"]];
  (* a radical of a CONSTANT inside a radicand (Sqrt[x + Sqrt[2]]) is a
     number-field constant, not nesting *)
  If[!FreeQ[First /@ pows, Power[b_, _Rational] /; !FreeQ[b, x]],
    (* with parameters, name the limitation: Unnest found no exact change of
       variable over Q(params) (the Euler step needs a square root of the
       inner conic's leading coefficient -- one parameter of odd multiplicity
       is taken as kappa^2, two are not -- or a rational point), and the
       general-curve engine does not take symbolic parameters *)
    If[tragerParams =!= {},
      throwIncomplete["nested radicals over Q(parameters): no exact unnesting over Q(params), and the general-curve engine does not take symbolic parameters"],
      throwIncomplete["nested radicals"]]];
  (* Normalise each base; a base that is the reciprocal of another base is    *)
  (* the same radicand with the exponent negated.                             *)
  bases = Together[First[#]] & /@ pows;
  b0 = First[bases];
  If[!rationalFunctionQ[b0, x], throwUnimplemented["Trager:radicand-not-rational", "radicand is not a rational function over Q (symbolic parameter)"]];
  exps = MapThread[
    Which[
      Together[#1 - b0] === 0, #2,
      (* 1/b beside b is NOT b^-1 under the principal branch (Sqrt[1/x]
         = -1/Sqrt[x] for x < 0; R4-B01): a second radicand, which
         radicalBasisReduce takes with a locally constant unit *)
      True, throwIncomplete[If[tragerParams =!= {},
                "more than one radicand (a radical compositum) over Q(parameters): the general-curve engine does not take symbolic parameters",
                "more than one radicand (a radical compositum)"],
              <|"Radicands" -> DeleteDuplicates[bases]|>]] &,
    {bases, Last /@ pows}];
  n = LCM @@ (Denominator /@ exps);
  <|"b" -> b0, "n" -> n|>];

substituteRadical::usage = "substituteRadical[f, x, b, n, y] replaces every power b^r (and (1/b)^r) of the radicand in f by the corresponding power y^(r n) of the symbol y, so that the result is rational in x and y.";
substituteRadical[f_, x_Symbol, b_, n_Integer, y_Symbol] :=
  f /. Power[c_, r_Rational] /; !FreeQ[c, x] :>
    Which[tragerTogether[c - b] === 0, y^(r n),
          True, Power[c, r]];

reduceYDegree::usage = "reduceYDegree[p, y, n, g] rewrites the polynomial p in y modulo y^n - g, so that every power of y is below n.";
reduceYDegree[p_, y_Symbol, n_Integer, g_] := Module[{cl = CoefficientList[Expand[p], y], out},
  If[Length[cl] <= n, Return[Expand[p]]];
  out = Table[0, {n}];
  Do[out[[Mod[k, n] + 1]] += cl[[k + 1]] g^Quotient[k, n], {k, 0, Length[cl] - 1}];
  Expand[out . (y^Range[0, n - 1])]];

powerBasisCoords::usage = "powerBasisCoords[p, y, n, g] is the coordinate list {c_0, ..., c_(n-1)} of the polynomial p in y reduced modulo y^n - g.";
powerBasisCoords[p_, y_Symbol, n_Integer, g_] :=
  PadRight[CoefficientList[reduceYDegree[p, y, n, g], y], n];

powerBasisInverse::usage = "powerBasisInverse[q, y, n, g, x] is the coordinate list of 1/q in the power basis 1, y, ..., y^(n-1) of Q(x)[y]/(y^n - g), q a nonzero polynomial in y with coefficients in Q(x). It solves the linear system c.M = e_0 with M the multiplication-by-q matrix. Throws an Unimplemented stop when q is a zero divisor (y^n - g reducible over Q(x)).";
powerBasisInverse[q_, y_Symbol, n_Integer, g_, x_Symbol] := Module[{M, sol, j, c, k, r},
  (* a denominator free of y, or a monomial c y^j, is inverted directly:
     y^j = g^k y^r (j = k n + r), and 1/(c y^r) = y^(n - r)/(c g); the n x n
     system below is the general case, and on a degree-30 Kummer curve its
     determinant alone did not finish (G-perf-1) *)
  If[FreeQ[q, y], Return[PadRight[{tragerTogether[1/q]}, n]]];
  (* the monomial read structurally: q/y^j free of y.  Expand[q] is no test --
     it distributes the x-polynomial of c over the y^j, and 2 y^5 (1 + x^3)^2
     (3 + x^4)^3 (260 two-elem-49, through the compositum) went to the 6 x 6
     symbolic system, 2.8 s of a 2.9 s integral *)
  j = Exponent[q, y];
  If[IntegerQ[j] && j > 0,
    c = tragerTogether[q/y^j];
    If[FreeQ[c, y],
      {k, r} = QuotientRemainder[j, n];
      Return[If[r === 0,
        PadRight[{tragerTogether[1/(c g^k)]}, n],
        ReplacePart[ConstantArray[0, n], (n - r + 1) -> tragerTogether[1/(c g^(k + 1))]]]]]];
  M = Table[powerBasisCoords[y^k q, y, n, g], {k, 0, n - 1}];
  (* a zero divisor of Q(x)[y]/(y^n - g): y^n - g is reducible and the
     denominator vanishes identically on one of its components (1/(Sqrt[x^2]
     - x) on y = x), so the integrand is not a function on the curve and no
     expression is an antiderivative on every component -- outside the class
     the algorithm decides, a decline *)
  If[tragerTogether[Det[M]] === 0,
    throwDecline["outside Trager's class: the denominator vanishes identically on a component of the reducible radical (the integrand is not a function on the curve)",
      <|"outside" -> "plain"|>]];
  sol = LinearSolve[Transpose[M], UnitVector[n, 1]];
  tragerTogether /@ sol];

nonAlgebraicDecline::usage = "nonAlgebraicDecline[f, x] declines (throwDecline: outside the class Trager's algorithm decides, not an unimplemented branch) when f is not an algebraic function of x: a power of an expression in x with an exponent that is not a rational number (x^Sqrt[2], x^a, x^Pi), or x inside a function that is not Plus, Times or Power (an unknown f[x], a special function). Otherwise Null: the caller's site stands.";
nonAlgebraicDecline[f_, x_Symbol] := Module[{bad},
  bad = Which[
    !FreeQ[f, Power[b_, e_] /; !FreeQ[b, x] && !rationalNumberQ[e]],
      "a power of x with an exponent that is not a rational number",
    !FreeQ[f, h_[args___] /; !MemberQ[{Plus, Times, Power, List}, h] && !FreeQ[{args}, x] && h =!= Rational && h =!= Complex],
      "x inside a function other than Plus, Times and Power",
    True, None];
  If[bad =!= None,
    throwDecline["outside Trager's class: the integrand is not an algebraic function of x (" <> bad <> ")", <|"outside" -> "plain"|>]]];

canonicalForm::usage = "canonicalForm[f, x] validates the integrand f and returns <|\"x\" -> x, \"b\" -> b, \"n\" -> n, \"q\" -> q, \"g\" -> g, \"y\" -> yh, \"coeffs\" -> {a_0, ..., a_(n-1)}|> with f = Sum a_i yh^i, yh = q b^(1/n) (q the denominator of b), yh^n = g = q^(n-1) Numerator[b] in Q[x], and yh a fresh symbol standing for q b^(1/n). For an integrand with no radical it returns n = 1 and coeffs = {f}. Throws a Decline outside the scope.";
canonicalForm[f_, x_Symbol] := Module[{rad, b, n, p, q, g, y, yh, fy, t, num, den, numC, denInv, coeffs},
  rad = detectRadical[f, x];
  If[rad === None,
    (* over Q(params) a rational function with parameters in its coefficients
       (the rational piece of a Kummer split, KummerIntegrate) is in the class:
       the rational integrator takes it *)
    If[!algebraicRationalFunctionQ[f, x] && !(tragerParams =!= {} && rationalInXYQ[f, x, Unique["ry"]]),
      nonAlgebraicDecline[f, x];
      throwUnimplemented["Trager:not-algebraic", "integrand is not algebraic over Q(x) (irrational exponent or symbolic parameter)"]];
    Return[<|"x" -> x, "b" -> 1, "n" -> 1, "q" -> 1, "g" -> 1, "y" -> None, "coeffs" -> {Together[f]}|>]];
  b = rad["b"]; n = rad["n"];
  p = Numerator[Together[b]]; q = Denominator[Together[b]];
  g = Expand[q^(n - 1) p];
  y = Unique["y"]; yh = Unique["Y"];
  fy = substituteRadical[f, x, b, n, y];
  If[!rationalInXYQ[fy, x, y],
    nonAlgebraicDecline[f, x];
    throwUnimplemented["Trager:not-algebraic", "integrand is not a rational function of x and the radical over Q"]];
  (* y = yh/q *)
  t = tragerTogether[fy /. y -> yh/q];
  num = Numerator[t]; den = Denominator[t];
  numC = powerBasisCoords[num, yh, n, g];
  denInv = powerBasisInverse[den, yh, n, g, x];
  coeffs = tragerTogether /@ powerBasisCoords[(numC . (yh^Range[0, n - 1])) (denInv . (yh^Range[0, n - 1])), yh, n, g];
  <|"x" -> x, "b" -> b, "n" -> n, "q" -> q, "g" -> g, "y" -> yh, "coeffs" -> coeffs|>];

radicalExpression::usage = "radicalExpression[cf] is the explicit expression for the symbol cf[\"y\"] of a canonical form: q b^(1/n).";
radicalExpression[cf_Association] := cf["q"] cf["b"]^(1/cf["n"]);

(* -------------------------------------------------------------------------- *)
(* The real root Surd[u, n] (fix C12).                                         *)
(*                                                                            *)
(* Surd[u, n] is algebraic: y = Surd[u, n] satisfies y^n = u, and so does the *)
(* principal radical u^(1/n).  The two differ only in the branch: for odd n   *)
(* Surd is the real root (-(-u)^(1/n) for u < 0), for even n it is u^(1/n) on *)
(* u >= 0 and undefined elsewhere.  The algorithm never chooses a branch: an  *)
(* answer is a rational expression R(x, y) (with Log, ArcTan, RootSum of such) *)
(* that satisfies D[R] = f as an identity in the function field              *)
(* Q(x)[y]/(y^n - u), where the derivation is y' = u' y/(n u).  Every         *)
(* differentiable solution of y^n = u -- the principal branch or the real one *)
(* -- satisfies that derivation, so the identity holds for either once the     *)
(* answer is written in y.  Hence: Surd[u, n] -> u^(1/n), integrate, then     *)
(* every power of u in the answer back to a power of Surd[u, n].  The mapping *)
(* back is only trusted when it is complete (no other radical related to u is *)
(* left), and the result is verified twice: exactly (PossibleZeroQ, reading   *)
(* Surd as the principal radical, which checks the identity in the function   *)
(* field), and numerically on the real line with Surd's own values, at points *)
(* with u < 0 as well as u > 0.                                               *)
(* -------------------------------------------------------------------------- *)

surdRadicals::usage = "surdRadicals[f, x] is {f1, surds}: f with every real root Surd[u, n] (n >= 2 an integer, u depending on x) written as the principal radical u^(1/n), and surds the list of the Surd[u, n] replaced. None when f has no such Surd.";
surdRadicals[f_, x_Symbol] := Module[{surds},
  surds = DeleteDuplicates[Cases[f, Surd[u_, n_Integer] /; n >= 2 && !FreeQ[u, x], {0, Infinity}]];
  If[surds === {}, None,
    {f /. (s : Surd[u_, n_Integer] /; MemberQ[surds, s]) :> Power[u, 1/n], surds}]];

surdMapBack::usage = "surdMapBack[F, surds, allowed, x] writes every radical b^r of the answer F whose base is a positive rational multiple k u of the radicand u of some Surd[u, n] in surds (r n an integer) as k^r Surd[u, n]^(r n) -- the identity (k u)^r = k^r u^r holds on every branch for k > 0. It returns the mapped answer, or None when a radical of x is left whose base is not one of allowed (the integrand's own principal radicals): the answer is then not written in the real roots alone.";
surdMapBack[F_, surds_List, allowed_List, x_Symbol] := Module[{one, G, left},
  one[b_, r_] := Module[{hit = None},
    Do[With[{u = s[[1]], n = s[[2]]},
         If[hit === None && IntegerQ[r n],
           With[{k = Together[b/u]},
             If[MatchQ[k, _Integer | _Rational] && k > 0,
               hit = k^r Surd[u, n]^(r n),
               With[{k2 = Together[b u]},
                 If[MatchQ[k2, _Integer | _Rational] && k2 > 0,
                   hit = k2^r Surd[u, n]^(-r n)]]]]]],
       {s, surds}];
    If[hit === None, Power[b, r], hit]];
  G = F /. Power[b_, r_Rational] /; !FreeQ[b, x] && FreeQ[b, Surd] :> one[b, r];
  left = Cases[G, Power[b_, r_Rational] /; !FreeQ[b, x] && FreeQ[b, Surd], {0, Infinity}];
  If[AllTrue[left, MemberQ[allowed, Together[#[[1]]]] &], G, None]];

surdRealLineQ::usage = "surdRealLineQ[f, F, x] is True when D[F, x] agrees with f numerically, reading Surd as the real root, at every one of a fixed set of rational sample points on the real line where both are finite (at least two such points are required).";
surdRealLineQ[f_, F_, x_Symbol] := Module[{dF = D[F, x], pts, vals},
  pts = {-37/10, -13/7, -3/7, -1/9, 2/9, 5/7, 11/10, 29/7};
  vals = Quiet[Table[With[{a = N[dF /. x -> t, 30], b = N[f /. x -> t, 30]},
      If[NumberQ[a] && NumberQ[b], Abs[a - b] <= 10^-12 (1 + Abs[b]), None]], {t, pts}]];
  Count[vals, True] >= 2 && FreeQ[vals, False]];

surdIntegrate::usage = "surdIntegrate[f, x, integrate] integrates f, whose radicals include real roots Surd[u, n] of x, by integrate[f1] on the integrand f1 = f with each Surd written as the principal radical (surdRadicals), and maps the answer back (surdMapBack). The answer is returned only when it checks exactly in the function field (PossibleZeroQ on the principal reading) and numerically on the real line (surdRealLineQ); a failure list from integrate (a certificate holds for the same function field) is returned as it is; None when f has no Surd of x.";
surdIntegrate[f_, x_Symbol, integrate_] := Module[{sr, r, allowed, G},
  sr = surdRadicals[f, x];
  If[sr === None, Return[None, Module]];
  tragerVerbose[1, "route: real roots Surd[u, n] as principal radicals (surdIntegrate)", "Surd" -> sr[[2]], "integrand" -> sr[[1]]];
  r = integrate[sr[[1]]];
  If[ListQ[r], Return[r, Module]];
  allowed = Together /@ (First /@ radicalPowers[f /. _Surd -> 1, x]);
  G = surdMapBack[r, sr[[2]], allowed, x];
  tragerVerbose[1, "Surd: the answer mapped back", "answer" -> r, "in Surd" -> G];
  Which[
    G === None,
      {"failed", "Surd: the answer has a radical of x that is not a power of a real root of the integrand"},
    !TrueQ[Quiet[PossibleZeroQ[(D[G, x] - f) /. Surd[u_, n_Integer] :> Power[u, 1/n]]]],
      {"failed", "Surd: the answer written in the real roots does not check in the function field"},
    !surdRealLineQ[f, G, x],
      {"failed", "Surd: the answer written in the real roots does not check on the real line"},
    True, G]];
