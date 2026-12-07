(* ::Package:: *)

(* ========================================================================== *)
(* LogToArcTan.m -- presentation of the logarithmic part: tidy logarithms,    *)
(*                  expand small RootSums, and rewrite complex logarithms in   *)
(*                  real form with ArcTan.                                    *)
(*                                                                            *)
(* Real form.  Treat x and every radical as real symbols and write each       *)
(* coefficient and logand as c = c1 + I c2, u = A + I B (A, B, c1, c2 free of  *)
(* I).  Formally                                                              *)
(*     Re(c Log[u]) = c1/2 Log[A^2 + B^2] - c2 ArcTan[B/A],                   *)
(* and d/dx of Log[A^2+B^2]/2 and ArcTan[B/A] are the formal real and         *)
(* imaginary parts of u'/u.  Because the integrand is free of I, the formal   *)
(* real part of an antiderivative is again an antiderivative, so the rewrite  *)
(* is applied to the whole answer at once; the caller re-checks the result    *)
(* and keeps the complex form if the check fails.  (This replaces the         *)
(* package's paired-term rules A/B, which were applied one after the other    *)
(* rather than jointly and missed unpaired terms.)                            *)
(* ========================================================================== *)

togetherAtoms::usage = "togetherAtoms[e] is Together[e] with every radical (Power[_, _Rational]) first replaced by a fresh symbol and restored afterwards: the same result for expressions in which the radicals are independent atoms, computed by polynomial arithmetic.";
togetherAtoms[e_] := Module[{atoms, rules},
  atoms = DeleteDuplicates[Cases[e, Power[_, _Rational], {0, Infinity}]];
  rules = Thread[atoms -> Table[Unique["ra"], {Length[atoms]}]];
  Together[e /. rules] /. (Reverse /@ rules)];

tidyLog::usage = "tidyLog[u, x] simplifies a logand u: Together, then the numeric content of numerator and denominator is dropped (Log[c u] - Log[u] is a constant).";
tidyLog[u_, x_Symbol] := Module[{t = togetherAtoms[u], num, den},
  num = Numerator[t]; den = Denominator[t];
  If[tragerParams === {},
    num = dropNumericContent[num]; den = dropNumericContent[den],
    num = dropConstantContent[num, x]; den = dropConstantContent[den, x]];
  num/den];

dropConstantContent::usage = "dropConstantContent[p, x] divides p by a content free of x (Phase 4.4, symbolic parameters; Log[c u] - Log[u] is a constant for any such c): every radical is made a fresh symbol, p is put over a common denominator, and the numerator is divided by the PolynomialGCD of its coefficients as a polynomial in x and the radicals of x (the denominator, when free of x, is dropped). p is returned unchanged when the denominator involves x.";
dropConstantContent[p_, x_Symbol] := Module[{atoms, rules, xs, q, num, den, cr, g},
  atoms = DeleteDuplicates[Cases[{p}, Power[_, _Rational], {0, Infinity}]];
  rules = Thread[atoms -> Table[Unique["rx"], {Length[atoms]}]];
  xs = Join[{x}, Last /@ Select[rules, !FreeQ[First[#], x] &]];
  q = Together[p /. rules];
  num = Expand[Numerator[q]]; den = Denominator[q];
  If[!FreeQ[den, Alternatives @@ xs] || num === 0, Return[p, Module]];
  cr = CoefficientRules[num, xs];
  g = If[Length[cr] == 1, cr[[1, 2]], PolynomialGCD @@ (Last /@ cr)];
  If[g === 0, Return[p, Module]];
  Expand[Total[(Times @@ (xs^#[[1]])) Together[#[[2]]/g] & /@ cr]] /. (Reverse /@ rules)];

dropNumericContent::usage = "dropNumericContent[p] divides the expression p by its numeric content (FactorTermsList), leaving a primitive expression; p is returned unchanged when the content is not a nonzero rational number.";
dropNumericContent[p_] := Module[{ftl = Quiet[FactorTermsList[Expand[p]]], c},
  c = If[ListQ[ftl] && Length[ftl] >= 1, First[ftl], 1];
  If[NumberQ[c] && c =!= 0 && FreeQ[c, Complex], Expand[p/c], p]];

expandRootSums::usage = "expandRootSums[e] replaces every RootSum[q, body] whose polynomial q has degree <= 2 by the explicit sum of body over the roots of q.";
expandRootSums[e_] := e /. RootSum[q_, body_] :> Module[{s = Unique["s"], rts},
  If[Exponent[q[s], s] <= 2,
    rts = s /. Solve[q[s] == 0, s];
    Total[body /@ rts],
    RootSum[q, body]]];

complexSplit::usage = "complexSplit[e] is {re, im} with e = re + I im formally, treating every symbol and radical as real: I is replaced by a symbol ii, the numerator is reduced modulo ii^2 + 1 and the denominator rationalised by its conjugate.";
complexSplit[e_] := Module[{ii = Unique["ii"], t, num, den, red, nr, ni, dr, di, d2, atoms, rules, back},
  red[p_] := Expand[PolynomialRemainder[Expand[p], ii^2 + 1, ii]];
  (* Every radical (of x or of a number) is a real atom here: replace them by *)
  (* symbols so that Together is plain polynomial arithmetic, then restore.  *)
  atoms = DeleteDuplicates[Cases[e, Power[_, _Rational], {0, Infinity}]];
  rules = Thread[atoms -> Table[Unique["ra"], {Length[atoms]}]];
  back = Reverse /@ rules;
  t = Together[(e /. rules) /. Complex[a_, b_] :> a + b ii];
  num = red[Numerator[t]]; den = red[Denominator[t]];
  {nr, ni} = {Coefficient[num, ii, 0], Coefficient[num, ii, 1]};
  {dr, di} = {Coefficient[den, ii, 0], Coefficient[den, ii, 1]};
  d2 = Expand[dr^2 + di^2];
  {Together[(nr dr + ni di)/d2] /. back, Together[(ni dr - nr di)/d2] /. back}];

realFormTerm::usage = "realFormTerm[c, u, x] is the formal real part of c Log[u] (see the file header): c1/2 Log[A^2 + B^2] - c2 ArcTan[B/A] with c = c1 + I c2, u = A + I B; terms free of I are returned as c Log[tidyLog[u]].";
realFormTerm[c_, u_, x_Symbol] := Module[{c1, c2, A, B},
  If[FreeQ[{c, u}, Complex], Return[c Log[tidyLog[u, x]]]];
  {c1, c2} = complexSplit[c];
  {A, B} = complexSplit[u];
  Which[
    Together[B] === 0, c1 Log[tidyLog[A, x]],
    Together[A] === 0, c1 Log[tidyLog[B, x]],
    True, c1/2 Log[tidyLog[A^2 + B^2, x]] + arcTanTerm[c2, A, B, x]]];

arcTanTerm::usage = "arcTanTerm[c2, A, B, x] is -c2 ArcTan[B/A] up to an additive constant: either -c2 ArcTan[B/A] or c2 ArcTan[A/B], whichever quotient's denominator (in lowest terms) changes sign fewer times on a sample of the real line. The two differ by the piecewise constant c2 Pi/2 Sign[A B], so either is an antiderivative; the choice only keeps a definite integral's Newton-Leibniz evaluation away from spurious jumps.";
arcTanTerm[c2_, A_, B_, x_Symbol] := Module[{ab = togetherAtoms[A/B], ba = togetherAtoms[B/A]},
  (* ArcTan[f] jumps where f passes through infinity: where the denominator  *)
  (* of f (in lowest terms) changes sign, not where A or B do.               *)
  If[signChanges[Denominator[ab], x] < signChanges[Denominator[ba], x],
    c2 ArcTan[ab],
    -c2 ArcTan[ba]]];

signChanges::usage = "signChanges[e, x] counts the sign changes of the real-valued expression e at 15 sample points spread over [-10, 10] (denser near 0; points where e is not a real number are skipped). A heuristic for the ArcTan orientation only -- the answer is re-verified either way.";
signChanges[e_, x_Symbol] := Module[{vals, pts = {-10, -5, -3, -2, -1, -1/2, -1/5, 1/97, 1/5, 1/2, 1, 2, 3, 5, 10} + 1/193},
  (* machine numbers: substituting exact rationals into exact radicals is   *)
  (* two orders of magnitude slower, and a sign needs no precision          *)
  vals = Select[Quiet[N[e /. x -> N[#]]] & /@ pts, NumberQ[#] && Im[#] == 0 && # != 0 &];
  Count[Partition[Sign[Re[vals]], 2, 1], {a_, b_} /; a =!= b]];

realForm::usage = "realForm[F, x] rewrites the antiderivative F (a sum of algebraic terms, coef Log[u] terms and RootSums) in real form: small RootSums are expanded, every coef Log[u] term with complex numbers is replaced by its formal real part, and the remaining terms are kept. It returns F unchanged when it has no complex numbers.";
realForm[F_, x_Symbol] := Module[{G = expandRootSums[F], terms},
  If[FreeQ[G, Complex] && FreeQ[G, RootSum], Return[G /. Log[u_] :> Log[tidyLog[u, x]]]];
  terms = If[Head[Expand[G]] === Plus, List @@ Expand[G], {Expand[G]}];
  Total[Function[t,
    Which[
      MatchQ[t, Log[_]], realFormTerm[1, First[t], x],
      MatchQ[t, c_ Log[_] /; FreeQ[c, Log]],
        With[{lg = First[Cases[t, Log[_], {0, 1}]]}, realFormTerm[Together[t/lg], First[lg], x]],
      FreeQ[t, Complex], t,
      (* a RootSum keeps its held Function: complexSplit's I -> ii rule would
         rewrite inside it and ii would leak (review of E4.1, 2026-11-14) *)
      !FreeQ[t, RootSum], t,
      True, With[{cs = complexSplit[t]}, cs[[1]]]]] /@ terms]];

(* ========================================================================== *)
(* Collected arguments.  The logands and ArcTan arguments the construction    *)
(* writes are correct but raw: powers of the radical above its degree         *)
(* ((x^3 - 1)^(4/3)), terms that cancel once those are reduced (a logand that *)
(* is identically -1), and numerators and denominators spread over every      *)
(* monomial.  Each argument a that involves a generator b^(1/n) of the        *)
(* integrand is rewritten as N/D with                                         *)
(*   - a Simplify'd (no assumptions: the same value on every branch), and the *)
(*     unsimplified a as a second candidate;                                  *)
(*   - every power b^(k/n) written y^k for a symbol y (b^(k/n) = (b^(1/n))^k  *)
(*     for every complex b and integer k, principal branches included);       *)
(*   - N and D reduced modulo y^n = b (exact: (b^(1/n))^n = b) and collected  *)
(*     in the powers of y, coefficients factored when that is smaller.        *)
(* Every step is an identity in the argument, so h[a] and h[N/D] are the same *)
(* function for h = Log or ArcTan.  An argument that reduces to a constant     *)
(* makes c h[a] (c free of x) a constant of integration, and that summand is  *)
(* dropped.  The rewrite is kept per argument only when it is no larger, and  *)
(* for the whole answer only when no larger and verified again               *)
(* (antiderivativeQ).  Simplify is bounded by collectArgTime[] per argument   *)
(* and arguments above collectArgMaxLeaves[] leaves are left alone.           *)
(* ========================================================================== *)

collectArgMaxLeaves::usage = "collectArgMaxLeaves[] is the largest argument (LeafCount) collectLogArgs rewrites; larger ones are kept as they are.";
collectArgMaxLeaves[] := 400;

collectArgTime::usage = "collectArgTime[] is the CPU time (seconds) Simplify may take on one argument in collectLogArgs; past it the unsimplified argument is collected instead.";
collectArgTime[] := 0.5;

radicalGenerators::usage = "radicalGenerators[f, x] is the list {{b, n}, ...} of the radical generators b^(1/n) of f: one per distinct radicand b depending on x, n the least common multiple of the denominators of the exponents b carries in f.";
radicalGenerators[f_, x_Symbol] := With[{rp = radicalPowers[f, x]},
  {#, LCM @@ (Denominator[#[[2]]] & /@ Cases[rp, Power[#, _]])} & /@ DeleteDuplicates[First /@ rp]];

collectRadicalArg::usage = "collectRadicalArg[a, gens, x] is the argument a with numerator and denominator reduced and collected in the powers of the radical generators gens ({{b, n}, ...}): every b^(k/n) becomes y^k, numerator and denominator are reduced modulo y^n = b, their content free of x and of the y's is taken out in front, the rest is collected in the y's (coefficients factored when smaller), and y is put back as b^(1/n). An identity in a.";
collectRadicalArg[a_, gens_List, x_Symbol] := Module[
  {ys, toY, back, atoms, asyms, t, num, den, cn, cd, vars, cf, content},
  ys = Table[Unique["ly"], {Length[gens]}];
  toY = MapThread[With[{b = #1[[1]], n = #1[[2]], y = #2},
      Power[b, p_Rational] /; IntegerQ[p n] :> y^(p n)] &, {gens, ys}];
  back = MapThread[#2 -> #1[[1]]^(1/#1[[2]]) &, {gens, ys}];
  t = a /. toY;
  (* a Root (as in reduceRadicalPowers) and a radical of a constant
     (Sqrt[3]) are opaque atoms here: plain polynomial arithmetic, and the
     constant radicals can be taken out as content *)
  atoms = DeleteDuplicates[Cases[t, _Root | Power[c_, _Rational] /; FreeQ[c, x], {0, Infinity}]];
  asyms = Table[Unique["lc"], {Length[atoms]}];
  t = Together[t /. Thread[atoms -> asyms]];
  num = Numerator[t]; den = Denominator[t];
  Do[With[{b = gens[[i, 1]], n = gens[[i, 2]], y = ys[[i]]},
      num = reduceYDegree[num, y, n, b]; den = reduceYDegree[den, y, n, b]], {i, Length[gens]}];
  t = Together[num/den];
  num = Expand[Numerator[t]]; den = Expand[Denominator[t]];
  vars = Join[{x}, ys];
  content[p_] := If[p === 0, 1, With[{cs = Last /@ CoefficientRules[p, vars]},
    If[Length[cs] === 1, cs[[1]], PolynomialGCD @@ cs]]];
  cn = content[num]; cd = content[den];
  num = Expand[Together[num/cn]]; den = Expand[Together[den/cd]];
  cf[c_] := With[{fc = Factor[c]}, If[LeafCount[fc] < LeafCount[c], fc, c]];
  num = Collect[num, ys, cf]; den = Collect[den, ys, cf];
  ((Together[cn/cd] (num /. back))/(den /. back)) /. Thread[asyms -> atoms]];

collectArg::usage = "collectArg[a, gens, x] is the smallest (LeafCount; a collected form wins a tie with a) of a and collectRadicalArg of Simplify[a] (bounded by collectArgTime[]) and of a itself; a when it involves none of the generators or exceeds collectArgMaxLeaves[] leaves.";
collectArg[a_, gens_List, x_Symbol] := Module[{gs, s, cands},
  gs = Select[gens, !FreeQ[a, Power[#[[1]], _Rational]] &];
  If[gs === {} || LeafCount[a] > collectArgMaxLeaves[], Return[a]];
  s = Quiet[Internal`CPUTimeConstrained[Simplify[a], collectArgTime[], a]];
  cands = DeleteDuplicates[{collectRadicalArg[s, gs, x], collectRadicalArg[a, gs, x]}];
  First[SortBy[Append[Select[cands, LeafCount[#] <= LeafCount[a] &], a], LeafCount]]];

dropConstantLogTerms::usage = "dropConstantLogTerms[e, x] removes the summands c collectedArg[h, a] of the sum e (also inside a constant multiple of a sum) with c and a free of x: constants of integration.";
dropConstantLogTerms[e_Plus, x_Symbol] := dropConstantLogTerms[#, x] & /@ e;
dropConstantLogTerms[Times[c_, p_Plus], x_Symbol] /; FreeQ[c, x] := c dropConstantLogTerms[p, x];
dropConstantLogTerms[c_. collectedArg[_, a_], x_Symbol] /; FreeQ[{c, a}, x] := 0;
dropConstantLogTerms[e_, x_Symbol] := e;

collectLogArgs::usage = "collectLogArgs[f, F, x] is the verified antiderivative F of f with every Log and ArcTan argument that involves a radical generator of f (radicalGenerators) simplified and collected (collectArg), the summands whose argument became constant dropped, when that form is no larger and verifies again (antiderivativeQ, within collectArgTime[] times the number of arguments); else F. RootSum bodies are left as they are.";
collectLogArgs[f_, F_, x_Symbol] := Module[{gens, G, nargs},
  If[FreeQ[F, Log | ArcTan], Return[F]];
  gens = radicalGenerators[f, x];
  If[gens === {}, Return[F]];
  G = F /. {r_RootSum :> r, (h : Log | ArcTan)[a_] /; !FreeQ[a, x] :> collectedArg[h, collectArg[a, gens, x]]};
  If[FreeQ[G, collectedArg], Return[F]];
  nargs = Count[G, collectedArg[__], {0, Infinity}];
  G = dropConstantLogTerms[G, x] /. collectedArg[h_, a_] :> h[a];
  If[G =!= F && LeafCount[G] <= LeafCount[F] &&
     TrueQ[Quiet[Internal`CPUTimeConstrained[antiderivativeQ[f, G, x], Max[2, nargs] collectArgTime[], False]]],
    G, F]];
