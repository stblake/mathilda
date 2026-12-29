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
expandRootSums[e_] := e /. RootSum[q_, body_] :> Module[{s = Unique["s"], rts, cl},
  If[Exponent[q[s], s] <= 2,
    (* the quadratic formula, so that a negative discriminant gives I Sqrt[d]
       (a Complex the real form rewrites), not the (-1)^(1/3) of Solve, which
       stays a complex constant in the answer (tragerOption["LogPresentation"]) *)
    rts = If[TrueQ[tragerOption["LogPresentation"]] && Exponent[q[s], s] === 2,
      cl = CoefficientList[q[s], s];
      {(-cl[[2]] + Sqrt[cl[[2]]^2 - 4 cl[[1]] cl[[3]]])/(2 cl[[3]]), (-cl[[2]] - Sqrt[cl[[2]]^2 - 4 cl[[1]] cl[[3]]])/(2 cl[[3]])},
      s /. Solve[q[s] == 0, s]];
    Total[body /@ rts],
    RootSum[q, body]]];

complexSplit::usage = "complexSplit[e] is {re, im} with e = re + I im formally, treating every symbol and radical as real: I is replaced by a symbol ii, the numerator is reduced modulo ii^2 + 1 and the denominator rationalised by its conjugate.  A radical of a number that is not real (Sqrt[(10 + I Sqrt[21])/2], (-2)^(1/3)) is first written as its real part plus I times its imaginary part (splitComplexRadicals), so that every radical left is real.";
complexSplit[e_] := complexSplit0[splitComplexRadicals[e]];

(* A numeric radical whose value is not real, as re + I im with re and im real *)
(* (adversarial S1: Bertrand's residues Sqrt[(-5/4 + I Sqrt[3/2])/2] stayed in *)
(* complex-Log form, because the real form took such a radical for a real atom *)
(* and its result did not verify).  Innermost radicals first.  A square root   *)
(* by the half-angle formula, Sqrt[p + I q] = Sqrt[(m + p)/2] + I Sign[q]      *)
(* Sqrt[(m - p)/2], m = Sqrt[p^2 + q^2] (the principal root, q != 0), and      *)
(* b^(n/2) = Sqrt[b]^n; any other index by the real and imaginary parts of its *)
(* RootReduce, in radicals when ToRadicals gives a real expression.  The        *)
(* radical is kept when it cannot be split within splitTime[].                 *)
splitTime::usage = "splitTime[] is the CPU seconds splitComplexRadicals spends on one radical (1).";
splitTime[] := 1;
complexNumberQ::usage = "complexNumberQ[c] is True when c is a number (NumericQ) whose value is not real.";
complexNumberQ[c_] := NumericQ[c] && With[{v = Quiet[N[c]]}, NumberQ[v] && Abs[Im[v]] > 10^-12 (1 + Abs[v])];
splitComplexRadicals::usage = "splitComplexRadicals[e] is e with every numeric radical whose value is not real written as re + I im, re and im real (splitRadical), innermost first; a radical that cannot be split within splitTime[] is kept.";
splitComplexRadicals[e_] := If[FreeQ[e, c : Power[b_, _Rational] /; NumericQ[b] && complexNumberQ[c]], e,
  e /. c : Power[b_, r_Rational] /; NumericQ[b] && complexNumberQ[c] :>
    With[{v = Quiet[Internal`CPUTimeConstrained[splitRadical[splitComplexRadicals[b], r], splitTime[], $Failed]]},
      If[v === $Failed || !FreeQ[v, $Failed | Re | Im | Arg | Cos | Sin], c, v]]];
splitRadical::usage = "splitRadical[b, r] is b^r (b a number free of non-real radicals, r rational, b^r not real) as re + I im with re and im real: a square root by the half-angle formula, b^(n/2) as Sqrt[b]^n, any other index by the real and imaginary parts of its RootReduce (in radicals when ToRadicals gives a real expression); $Failed when it cannot.";
splitRadical[b_, r_Rational] := Module[{pq, p, q, m, z},
  If[Denominator[r] === 2,
    pq = complexSplit0[b]; {p, q} = Together /@ pq;
    If[!NumericQ[p] || !NumericQ[q] || complexNumberQ[p] || complexNumberQ[q], Return[$Failed]];
    If[PossibleZeroQ[q],
      (* a negative real b *)
      Return[(I Sqrt[-p])^Numerator[r]]];
    m = Sqrt[Together[p^2 + q^2]];
    Return[Expand[(Sqrt[(m + p)/2] + I Sign[N[q]] Sqrt[(m - p)/2])^Numerator[r]]]];
  z = RootReduce[b^r];
  If[!MatchQ[z, _Root], Return[$Failed]];
  With[{ri = Function[w, With[{rr = RootReduce[w]},
      With[{tr = Quiet[ToRadicals[rr]]}, If[FreeQ[tr, Root | Complex] && !complexNumberQ[tr], tr, rr]]]] /@ {Re[z], Im[z]}},
    If[complexNumberQ[ri[[1]]] || complexNumberQ[ri[[2]]], $Failed, ri[[1]] + I ri[[2]]]]];

complexSplit0::usage = "complexSplit0[e] is complexSplit[e] without splitting the non-real radicals first: every radical is taken as a real atom.";
complexSplit0[e_] := Module[{ii = Unique["ii"], t, num, den, red, nr, ni, dr, di, d2, atoms, rules, back},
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
  (* the summands without expanding them: Expand distributes the algebraic
     part over its numerator, one fraction per monomial, which the
     presentation pass then cannot afford to collect again
     (tragerOption["LogPresentation"]; the former split otherwise) *)
  terms = If[TrueQ[tragerOption["LogPresentation"]],
    Join @@ (If[FreeQ[#, Log | ArcTan | ArcTanh | RootSum], {#},
               With[{ex = Expand[#]}, If[Head[ex] === Plus, List @@ ex, {ex}]]] & /@ presentTerms[G, x]),
    If[Head[Expand[G]] === Plus, List @@ Expand[G], {Expand[G]}]];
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
  (* not over a caller's formal radicals (the presentation's symbols for the
     roots of a RootSum, in a private context): Simplify there is a
     multivariate computation that its CPU budget does not stop under the
     pinned entry, whose TimeConstrained is cooperative (Integrate`Trager
     defers the asynchronous interrupt): 55 s of the 61 s of
     ((2 x + 1)/(x + a))^(1/6), on one argument in a, x and a formal radical.
     The collected form alone is an identity as well (TRAGER_PARAMETERS
     section 23.1).  Over the parameters alone it still runs: it is what
     makes D[Log[x - b + (x^3 + a)^(1/3)] + ..., x] a single logarithm *)
  s = If[!FreeQ[a, sy_Symbol /; StringEndsQ[Context[sy], "Private`"] && Context[sy] =!= "Trager`Private`"], a,
    Quiet[Internal`CPUTimeConstrained[Simplify[a], collectArgTime[], a]]];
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

(* ========================================================================== *)
(* The logarithmic part as FriCAS and Goursat present it                      *)
(* (tragerOption["LogPresentation"]).  The construction writes each logand as *)
(* the generator of a divisor relative to its reference: the poles at the     *)
(* shifted infinity ((x - a)^k), the fibre of an ordinary point, and, for a   *)
(* pair of residues +-gamma, the logands of both members.  The identities     *)
(* below (each exact up to an additive constant) remove that; presentLogsRaw  *)
(* also collects the algebraic part (collectAlgebraic), writes logands in the *)
(* radical alone (radicalOnlyArg), reduces logarithms of perfect powers       *)
(* (logPower) and orients ArcTanh to be real (arcTanhOrient):                 *)
(*   1. RootSum content.  Sum_q c(gamma) Log[h(x) u(gamma)] =                  *)
(*      Sum_q c(gamma) Log[u(gamma)] + (Sum_q c(gamma)) Log[h(x)]: a factor of *)
(*      the logand free of the root leaves the family, weighted by the trace   *)
(*      (0 for a residue set closed under negation).                           *)
(*   2. Combination.  c Log[a] + c Log[b] = c Log[a b] and c Log[a] - c Log[b] *)
(*      = c Log[a/b]: terms whose coefficients agree up to sign are merged, so *)
(*      common factors (the reference poles) cancel.                           *)
(*   3. ArcTanh.  c Log[(A + r B)/(A - r B)] = 2 c ArcTanh[r B/A], r a square  *)
(*      root (of a constant or of the radicand), A, B free of r: the pair of   *)
(*      logands of residues +-gamma, or of the two sheets y, -y.              *)
(*   4. Half angle.  ArcTanh[P/Q] = 2 ArcTanh[(Q - h)/P] when Q^2 - P^2 = h^2, *)
(*      and ArcTan[P/Q] = 2 ArcTan[(h - Q)/P] when Q^2 + P^2 = h^2 (h in        *)
(*      Q(constants)(x) after reduction modulo the radicals' relations), from  *)
(*      tanh 2t = 2 tanh t/(1 + tanh^2 t), tan 2t = 2 tan t/(1 - tan^2 t).    *)
(*      The generator of a divisor relative to the reference fibre is often a *)
(*      square up to a function of x ((y + c)^2 / (x^3 + 1/2) on y^2 = x^3 +   *)
(*      3); the half angle recovers y + c.                                    *)
(* presentLogs keeps the result only when it is no larger and verifies again. *)
(* ========================================================================== *)

presentLogs::usage = "presentLogs[f, F, x] is the verified antiderivative F with its algebraic part collected in the powers of the radicals (collectAlgebraic) and its logarithmic part rewritten by the identities above (RootSum content, combination of logarithms with coefficients equal up to sign, ArcTanh of a conjugate pair, half angle), each argument collected again (collectArg); kept when it is no larger (LeafCount) and verifies again (antiderivativeQ), else F. tragerOption[\"LogPresentation\"] -> False returns F.";
presentLogs[f_, F_, x_Symbol] := Module[{gens, G},
  (* up to three times the real form's size limit: the pass is bounded by
     tragerOption["RealFormTime"] (one second per combined group), and the
     answers it shrinks most are the large ones (conjugate ArcTan pairs) *)
  If[!TrueQ[tragerOption["LogPresentation"]] || LeafCount[F] > 3 tragerOption["RealFormMaxLeaves"], Return[F]];
  gens = radicalGenerators[f, x];
  G = presentLogsPre[f, F, x];
  tragerVerbose[2, "presentLogs: presentLogsPre (radicands, tower normal form, RootSum normal form)", "leaves" -> {LeafCount[F], LeafCount[G]}];
  (* the rewrites below can expand what the first part has normalised: the
     smaller of the two stages *)
  G = With[{G2 = Quiet[Internal`CPUTimeConstrained[presentLogsRaw[G, gens, x], tragerOption["RealFormTime"], G]]},
    tragerVerbose[2, "presentLogs: presentLogsRaw (RootSum content, combination, ArcTanh, half angle)", "leaves" -> LeafCount[G2],
      "kept" -> (LeafCount[G2] <= LeafCount[G])];
    If[LeafCount[G2] <= LeafCount[G], G2, G]];
  (* the arguments on the y-line as rational integration writes them *)
  G = With[{G3 = Quiet[Internal`CPUTimeConstrained[lineLogands[f, G, x], tragerOption["RealFormTime"], G]]},
    tragerVerbose[2, "presentLogs: lineLogands (a rational line: factors over the constants, ArcTans of linear factors)",
      "leaves" -> {LeafCount[G], LeafCount[G3]}, "form" -> G3];
    If[FreeQ[G3, $Failed | $Aborted] && lineBetterQ[G3, G, x], G3, G]];
  G = If[G =!= F && LeafCount[G] <= LeafCount[F] &&
     TrueQ[Quiet[Internal`CPUTimeConstrained[antiderivativeQ[f, G, x], 4 tragerOption["RealFormTime"], False]]],
    G, F];
  tragerVerbose[1, "presentLogs: the identities of LogToArcTan.m", If[G === F, "unchanged (no smaller form that verifies)",
    "kept: " <> ToString[LeafCount[F]] <> " -> " <> ToString[LeafCount[G]] <> " leaves"]];
  (* small RootSums (degree <= 2 in #^k; binomials and quadratics over
     Q(params)) as explicit real ArcTan/ArcTanh/Log terms, and the jumps of
     the ArcTans on the real line repaired, shared with GeneralisedGoursat
     (algebraic/RootSumPresent.m), verified again *)
  (* I k Log[u] with |u| = 1 as an ArcTan (fix C13), repaired below *)
  G = unitLogArcTan[f, G, x];
  If[FreeQ[G, RootSum | ArcTan] || !TrueQ[LoadModule["algebraic/RootSumPresent.m"]], G,
    lineAfterRootSums[f, G, tragerVerboseRootSums[f, G, x, RootSumPresent`PresentRootSums[f, G, x, Function[H, antiderivativeQ[f, H, x]]]], x]]];

(* The families PresentRootSums writes out (a cubic residue polynomial as its  *)
(* real root and complex pair) arrive after lineLogands has run: they are put  *)
(* on their rational line too.  H is verified already, so only the summands   *)
(* that changed are checked: D[new - old] = 0 (PossibleZeroQ), and the jumps  *)
(* of the new summands on the real domain of f must be no more than those of  *)
(* the old ones (RootSumPresent`RealJumps, per summand) -- the whole answer is *)
(* neither differentiated nor sampled again (on a 1300-leaf answer that was    *)
(* five seconds).                                                             *)
lineAfterRootSums::usage = "lineAfterRootSums[f, G, H, x] is H, the presented form of G (PresentRootSums), with the explicit sums it wrote out put on their rational line (lineLogands), when the summands that changed have a zero difference of derivatives (PossibleZeroQ), no more jumps on the real domain of f (RootSumPresent`RealJumps) and the result is better (lineBetterQ); else H.";
lineAfterRootSums[f_, G_, H_, x_Symbol] := Module[{H2, old, new, dOld, dNew, j0, j1, t = 4 tragerOption["RealFormTime"]},
  If[H === G || FreeQ[G, RootSum] || !FreeQ[H, RootSum] || !TrueQ[tragerOption["LineLogands"]], Return[H, Module]];
  (* only when a summand the expansion wrote is a candidate (radical constants) *)
  If[!AnyTrue[Complement[presentTerms[H, x], presentTerms[G, x]], lineTerm[#, x] =!= None &], Return[H, Module]];
  H2 = Quiet[Internal`CPUTimeConstrained[lineLogands[f, H, x], tragerOption["RealFormTime"], H]];
  If[H2 === H || !FreeQ[H2, $Failed | $Aborted] || !lineBetterQ[H2, H, x], Return[H, Module]];
  old = presentTerms[H, x]; new = presentTerms[H2, x];
  dOld = Total[Complement[old, new]]; dNew = Total[Complement[new, old]];
  If[!TrueQ[Quiet[Internal`CPUTimeConstrained[PossibleZeroQ[D[dNew - dOld, x], Assumptions -> Element[x, Complexes]], t, False]]],
    Return[H, Module]];
  j0 = Quiet[Internal`CPUTimeConstrained[Length[RootSumPresent`RealJumps[f, dOld, x]], tragerOption["RealFormTime"], $Failed]];
  j1 = Quiet[Internal`CPUTimeConstrained[Length[RootSumPresent`RealJumps[f, dNew, x]], tragerOption["RealFormTime"], $Failed]];
  tragerVerbose[2, "presentLogs: lineLogands on the explicit sums", "leaves" -> {LeafCount[H], LeafCount[H2]}, "jumps of the summands changed" -> {j0, j1}, "form" -> H2];
  If[IntegerQ[j0] && IntegerQ[j1] && j1 <= j0, H2, H]];

(* Like every rewrite of presentLogs, the line form is kept when no larger.   *)
lineBetterQ::usage = "lineBetterQ[G, F, x] is True when the line form G (lineLogands) is to replace F: when it is no larger (LeafCount).";
lineBetterQ[G_, F_, x_Symbol] := LeafCount[G] <= LeafCount[F];

(* ---- I k Log[u] with |u| constant as an ArcTan (fix C13) ------------------ *)
(* The general-curve and orbit constructions return the log part as it comes  *)
(* (Surface.m, Pipeline.m kauersResidual, TragerIntegrateCurve): presentLogs   *)
(* (presentCurveAnswer on a plane curve) is their only pass, and presentReal is *)
(* not on their path, so the answer for D[ArcTan[Sqrt[x^2 + 1] Sqrt[x^2 + 2]], *)
(* x] (Together'd) was (-I/2) Log[(A - 2 I B)/C] with A^2 + 4 B^2 = C^2: real  *)
(* and continuous, but written as a complex logarithm; D[ArcTan[y], x] on a     *)
(* plane curve likewise.  When u = A + I B (radicals and y real atoms,          *)
(* complexSplit) has A^2 + B^2 = m constant and k is real,                     *)
(*   I k Log[u]' = I k (A' + I B') (A - I B)/m = I k (A A' + B B')/m - k (A B' - B A')/m *)
(*              = -k ArcTan[B/A]'     (A A' + B B' = m'/2 = 0),                *)
(* an identity for every complex x, so the term is replaced by -k ArcTan[B/A]  *)
(* (or k ArcTan[A/B], arcTanTerm), and the continuity repair that follows      *)
(* (PresentRootSums) removes any jump; the half angle 2 ArcTan[B/(r + A)],     *)
(* r = Sqrt[m], is among its forms.  Only such terms are rewritten: the        *)
(* imaginary part of each, k Log[m], is constant, so no varying part is        *)
(* dropped.  The result is verified again (antiderivativeQ).                   *)
unitModulusQ::usage = "unitModulusQ[A, B, x] is True when A^2 + B^2 is a constant (a logarithm ignores a constant factor of its argument): Together free of x, else its derivative is zero by PossibleZeroQ within one CPU second. unitModulusQ[A, B, x, zeroQ] decides with the derivative given to zeroQ instead (on a plane curve: the derivative along the curve and curveZeroQ).";
unitModulusQ[A_, B_, x_Symbol] := unitModulusQ[A, B, x, TrueQ[Quiet[Internal`CPUTimeConstrained[PossibleZeroQ[D[#, x]], 1, False]]] &];
unitModulusQ[A_, B_, x_Symbol, zeroQ_] := With[{s = Together[Expand[A^2 + B^2]]},
  FreeQ[s, x] || TrueQ[zeroQ[s]]];
unitLogTerm::usage = "unitLogTerm[t, x] is the summand t = c Log[u] (c = I k, k real and free of x) as -k ArcTan[B/A] (arcTanTerm) when u = A + I B has A^2 + B^2 constant (unitModulusQ); else t. unitLogTerm[t, x, zeroQ] decides the modulus by zeroQ (unitModulusQ).";
unitLogTerm[t_, x_Symbol] := unitLogTerm[t, x, Automatic];
unitLogTerm[t_, x_Symbol, zeroQ_] := Module[{lg = Cases[{t}, Log[u_] /; !FreeQ[u, x], {0, Infinity}], c, c1, c2, A, B},
  If[Length[lg] =!= 1, Return[t]];
  c = Together[t/lg[[1]]];
  If[!FreeQ[c, x] || FreeQ[c, Complex] || !NumericQ[c], Return[t]];
  {c1, c2} = Together /@ complexSplit[c];
  If[!PossibleZeroQ[c1] || complexNumberQ[c2], Return[t]];
  {A, B} = Together /@ complexSplit[lg[[1, 1]]];
  If[A === 0 || B === 0 || !FreeQ[{A, B}, Complex] ||
     !If[zeroQ === Automatic, unitModulusQ[A, B, x], unitModulusQ[A, B, x, zeroQ]], Return[t]];
  arcTanTerm[c2, A, B, x]];
unitLogArcTan::usage = "unitLogArcTan[f, F, x] is the verified antiderivative F with every summand I k Log[u] whose argument has constant modulus (u = A + I B, A^2 + B^2 constant, k real) written -k ArcTan[B/A] (unitLogTerm), when that verifies again (antiderivativeQ); else F.  F unchanged when f has complex constants or F has none, and under tragerOption[\"RealForm\"] -> False.  unitLogArcTan[f, F, x, zeroQ, okQ] decides the modulus by zeroQ and the result by okQ (a plane curve: curveZeroQ, curveAntiderivativeQ).";
unitLogArcTan[f_, F_, x_Symbol] := unitLogArcTan[f, F, x, Automatic,
  TrueQ[Quiet[Internal`CPUTimeConstrained[antiderivativeQ[f, #, x], 4 tragerOption["RealFormTime"], False]]] &];
unitLogArcTan[f_, F_, x_Symbol, zeroQ_, okQ_] := If[!TrueQ[tragerOption["RealForm"]] || !FreeQ[f, Complex] || FreeQ[F /. _RootSum -> 0, Complex], F,
  Module[{ts = presentTerms[F, x], us, G},
    us = unitLogTerm[#, x, zeroQ] & /@ ts;
    If[us === ts, Return[F, Module]];
    G = Total[us];
    If[TrueQ[okQ[G]], G, F]]];

presentLogsPre::usage = "presentLogsPre[f, F, x] is the first part of presentLogs, before the rewrites of presentLogsRaw and without verification: the radicals written over the integrand's own radicands (RadicandNormal), the algebraic part in the normal form of the radical tower (towerNormalAlgebraic), the RootSum families over monic integral polynomials with primitive logands (rootSumNormalize).";
presentLogsPre[f_, F_, x_Symbol] := Module[{G},
  (* every radical of the answer written over the integrand's own radicand
     ((-((1 + x) (2 + x)))^(1/3) is (-2 - 3 x - x^2)^(1/3)): equal arguments
     can then be recognised and merged (tragerOption["RadicandNormal"]) *)
  G = If[TrueQ[tragerOption["RadicandNormal"]],
    With[{rads = Select[DeleteDuplicates[Expand[First[#]] & /@ Cases[{f}, Power[bb_, _Rational] /; !FreeQ[bb, x], Infinity]],
                  PolynomialQ[#, x] &]},
      (* a static replacement list: a delayed right-hand side is not
         evaluated inside the held body of a RootSum, which left
         Power[Expand[b], e] unevaluated there (its derivative then never
         verified) *)
      With[{reps = DeleteDuplicates[Cases[{F}, pw : Power[bb_, e_Rational] /; !FreeQ[bb, x] && MemberQ[rads, Expand[bb]] &&
             Expand[bb] =!= bb :> (pw -> Power[Expand[bb], e]), Infinity]]},
        If[reps === {}, F, F /. Dispatch[reps]]]], F];
  (* radicals of the image written as the integrand's (towerRadicands), then
     the algebraic part and the logarithm arguments in the normal form of the
     radical tower (towerNormalAlgebraic), each under its own budget *)
  If[TrueQ[tragerOption["TowerNormalAlgebraic"]],
    G = Quiet[Internal`CPUTimeConstrained[towerRadicands[f, G, x], tragerOption["RealFormTime"], G]];
    G = Quiet[Internal`CPUTimeConstrained[towerNormalAlgebraic[f, G, x], tragerOption["RealFormTime"], G]]];
  (* the root of every RootSum body in lowest form: each coefficient of a
     logand reduced modulo the RootSum polynomial (rootSumReduceBodies) *)
  If[TrueQ[tragerOption["RootSumReduceBodies"]],
    G = Quiet[Internal`CPUTimeConstrained[rootSumReduceBodies[G, x], tragerOption["RealFormTime"], G]]];
  (* RootSum families whose roots correspond under a rational map merged
     over one polynomial (rootSumMerge) *)
  If[TrueQ[tragerOption["RootSumMerge"]],
    G = Quiet[Internal`CPUTimeConstrained[rootSumMerge[G, x], tragerOption["RealFormTime"], G]]];
  (* RootSum families over a monic integral polynomial, logands primitive
     (rootSumNormalize) *)
  If[TrueQ[tragerOption["RootSumNormalize"]],
    G = Quiet[Internal`CPUTimeConstrained[rootSumNormalize[G, x], tragerOption["RealFormTime"], G]]];
  (* logands that are powers on a weighted-homogeneous curve, the power taken
     out (logandWeightedRoot, R6-D03) *)
  If[TrueQ[tragerOption["LogandWeightedRoot"]],
    G = With[{G2 = Quiet[Internal`CPUTimeConstrained[logandWeightedRoot[f, G, x], tragerOption["RealFormTime"], G]]},
      tragerVerbose[2, "presentLogs: logandWeightedRoot (logands that are powers on a weighted-homogeneous curve)",
        "leaves" -> {LeafCount[G], LeafCount[G2]}, "form" -> G2];
      G2]];
  G];

(* -------------------------------------------------------------------------- *)
(* Logands that are powers on the curve (R6-D03).  On y^n = alpha x^m + beta   *)
(* with n | m (w = m/n), t = y/x^w generates the functions invariant under     *)
(* x -> zeta_m x, y -> zeta_m^w y, a RATIONAL field: x^m = beta/(t^n - alpha). *)
(* A logand a(x, y) whose monomials x^i y^j all have i + w j = d (mod m) is    *)
(* x^d R(t), R rational in t.  Trager's generator is often that of a multiple *)
(* k D of the divisor D of a smaller function -- the logand of                *)
(* (x^4 - Sqrt[3])/((x^4 + Sqrt[3]) (x^4 + 1)^(1/4)) over r^4 = (3 + Sqrt[3])/32 *)
(* is -2 (x - 2 r y)^4 reduced modulo y^4 = x^4 + 1, a fourth power that no   *)
(* literal factorisation sees (logPower works before reduction) --, and the    *)
(* real presentation of the unreduced family needs pinned cuts (2341 leaves   *)
(* against 60).  In t the power is visible: the numerator and denominator of  *)
(* R are tested for a k-th power, k | deg, modulo the RootSum polynomial q     *)
(* (the root computed from the end whose coefficient is free of the root, so   *)
(* no inverse modulo q is needed), and written back,                          *)
(*   g(t) = x^(-w deg g) G(x, y),  G = x^(w deg g) g(y/x^w) reduced mod y^n,    *)
(* so c Log[a] = c (kappa Log[x] + Sum e_i Log[G_i]) + constant.  Exact up to  *)
(* an additive constant; presentLogs verifies the result again.               *)
(* -------------------------------------------------------------------------- *)

tragerOption["LogandWeightedRoot"] = True;

logandWeightedRoot::usage = "logandWeightedRoot[f, F, x] is F with every logarithm Log[a] (in a RootSum body, with the root's polynomial q, or outside one) whose argument is, on the single radical y^n = alpha x^m + beta of f (n | m), x^d R(t), t = y/x^(m/n), with the numerator or denominator of R a k-th power (k >= 2) modulo q, written as kappa Log[x] + Sum e_i Log[G_i] (G_i polynomials in x and y); a family or term is replaced only when it gets no larger. Equal to F up to an additive constant.";
logandWeightedRoot[f_, F_, x_Symbol] := Module[{gens, b, n, m, w, al, be, cr},
  gens = radicalGenerators[f, x];
  If[Length[gens] =!= 1 || FreeQ[F, Log], Return[F]];
  {b, n} = gens[[1]];
  b = Expand[b];
  If[!PolynomialQ[b, x], Return[F]];
  cr = CoefficientRules[b, {x}];
  If[Length[cr] =!= 2 || Min[cr[[All, 1, 1]]] =!= 0, Return[F]];
  m = Max[cr[[All, 1, 1]]];
  If[m < 1 || Mod[m, n] =!= 0, Return[F]];
  w = m/n;
  al = Coefficient[b, x, m]; be = Coefficient[b, x, 0];
  If[!FreeQ[{al, be}, x], Return[F]];
  F /. {RootSum[q_Function, bd_Function] :> lwrFamily[q, bd, {b, n, m, w, al, be}, x],
        c_. Log[a_] /; FreeQ[c, x] && !FreeQ[a, x] :> With[{s = lwrLog[c, a, None, None, {b, n, m, w, al, be}, x]},
          If[s === $Failed || LeafCount[s] > LeafCount[c Log[a]], c Log[a], s]]}];

lwrFamily::usage = "lwrFamily[q, body, data, x] is logandWeightedRoot for the one family RootSum[q, body].";
lwrFamily[q_Function, bd_Function, data_List, x_Symbol] := Catch[Module[
  {r = Unique["Trager`Private`lwr"], P, B, terms, new, old = RootSum[q, bd], changed = False},
  P = Expand[q[r]];
  If[!PolynomialQ[P, r] || Exponent[P, r] < 1 || !FreeQ[P, x], Throw[old, "lwr"]];
  P = Expand[P/Coefficient[P, r, Exponent[P, r]]];
  B = Expand[slotSubstitute[bd[[1]], r]];
  terms = If[Head[B] === Plus, List @@ B, {B}];
  new = Total[Function[tm, Module[{lg = Cases[{tm}, _Log, {0, Infinity}], c, s},
      If[Length[lg] =!= 1 || FreeQ[lg[[1]], x], Throw[old, "lwr"]];
      c = Together[tm/lg[[1]]];
      If[!FreeQ[c, x] || !FreeQ[c, Log], Throw[old, "lwr"]];
      s = lwrLog[c, lg[[1, 1]], P, r, data, x];
      If[s === $Failed, tm, changed = True; s]]] /@ terms];
  If[!changed, Throw[old, "lwr"]];
  new = With[{bf = Function[Evaluate[new /. r -> Slot[1]]]}, RootSum[q, bf]];
  If[LeafCount[new] <= LeafCount[old], new, old]], "lwr"];

lwrLog::usage = "lwrLog[c, a, P, r, data, x] is c Log[a] written as c (kappa Log[x] + Sum e_i Log[G_i]) up to a constant when a is x^d R(t) on the weighted-homogeneous curve data and the numerator or denominator of R is a k-th power (k >= 2) modulo P(r) (P = None outside a RootSum); $Failed otherwise.";
lwrLog[c_, a_, P_, r_, {b_, n_, m_, w_, al_, be_}, x_Symbol] := Catch[Module[
  {Y = Unique["Trager`Private`lwy"], t = Unique["Trager`Private`lwt"], at, atoms, asyms, toA, fromA, kap = 0, parts = {},
   plain = {}, R = 1, any = False, back, pp, Pa, rules, ex, d0, fl, rest},
  at = a /. Power[bb_, p_Rational] /; !FreeQ[bb, x] && Expand[bb] === b && IntegerQ[p n] :> Y^(p n);
  If[!FreeQ[at /. Y -> 0, Power[bb_, _Rational] /; !FreeQ[bb, x]], Throw[$Failed, "lwrl"]];
  (* constant radicals and Root objects as opaque symbols, for FactorList *)
  atoms = DeleteDuplicates[Cases[{at, P}, _Root | Power[cc_, _Rational] /; FreeQ[cc, x], {0, Infinity}]];
  asyms = Table[Unique["Trager`Private`lwa"], {Length[atoms]}];
  toA = Thread[atoms -> asyms]; fromA = Thread[asyms -> atoms];
  at = Together[at /. toA];
  Pa = If[P === None, None, P /. toA];
  (* each irreducible factor of the numerator and denominator: x^d R_i(t) when
     its monomials x^i y^j have i + w j = d (mod m), else kept as it is *)
  Do[With[{sg = If[i == 1, 1, -1]},
      Do[If[FreeQ[fm[[1]], x | Y], Continue[]];
        pp = Expand[reduceYDegree[Expand[fm[[1]]], Y, n, b /. toA]];
        rules = CoefficientRules[pp, {x, Y}];
        ex = #[[1, 1]] + w #[[1, 2]] & /@ rules;
        d0 = Min[ex];
        If[FreeQ[pp, Y] || !AllTrue[ex, Mod[# - d0, m] === 0 &],
          AppendTo[plain, {sg fm[[2]], fm[[1]]}]; Continue[]];
        kap += sg fm[[2]] d0;
        R = R (Total[(#[[2]] t^#[[1, 2]] ((be/(t^n - al)) /. toA)^((#[[1, 1]] + w #[[1, 2]] - d0)/m)) & /@ rules])^(sg fm[[2]]),
        {fm, Quiet[FactorList[Expand[If[i == 1, Numerator[at], Denominator[at]]]]]}]],
    {i, 2}];
  R = Together[R];
  (* g(t) back to a polynomial in x and the radical, with its power of x *)
  back[g_] := Module[{dg = Exponent[g, t], G},
    G = Expand[Expand[x^(w dg) (g /. t -> Y/x^w)]];
    G = Expand[reduceYDegree[G, Y, n, b /. toA]];
    {G, -w dg}];
  rest = {1, 1};   (* a list, not rest[i] = ...: DownValues on a Module local outlive the call *)
  (* each factor of R's numerator and denominator over Q(constants)[t, root],
     a k-th power modulo q taken out (lwrPower) *)
  Do[With[{sg = If[i == 1, 1, -1]},
      Do[With[{g = Expand[fm[[1]]]},
          If[FreeQ[g, t], Continue[]];
          (* R in lowest terms is a gain of its own: the caller keeps the
             form only when it is no larger *)
          any = True;
          With[{pw = lwrPower[g, t, Pa, r]},
            If[pw === $Failed, rest[[i]] = rest[[i]] g^fm[[2]],
              any = True; AppendTo[parts, {sg fm[[2]] pw[[2]], pw[[1]]}]]]],
        {fm, fl = Quiet[FactorList[Expand[If[i == 1, Numerator[R], Denominator[R]]]]]}];
      (* the factors that are no power stay together: written back as one
         polynomial, t^4 - 1 is y^4 - x^4 = 1 on y^4 = x^4 + 1 *)
      If[!FreeQ[rest[[i]], t], AppendTo[parts, {sg, Expand[rest[[i]]]}]]],
    {i, 2}];
  If[!any, Throw[$Failed, "lwrl"]];
  With[{bks = back[#[[2]]] & /@ parts},
    (c ((kap + Total[parts[[All, 1]] bks[[All, 2]]]) Log[x] + Total[parts[[All, 1]] (If[FreeQ[#, x | Y], 0, Log[#]] & /@ bks[[All, 1]])] +
       Total[plain[[All, 1]] (Log /@ plain[[All, 2]])])) /. Y -> b^(1/n) /. fromA]], "lwrl"];

lwrPower::usage = "lwrPower[g, t, P, r] is {v, k}, g = c v^k modulo P(r) (P = None: exactly) with k >= 2 maximal dividing deg_t g and c free of t, v computed from the end of g whose coefficient is free of r (no inverse modulo P); $Failed when g is no such power.";
lwrPower[g_, t_, P_, r_] := Catch[Module[{cl = CoefficientList[g, t], D, red, s = Unique["Trager`Private`lws"]},
  D = Length[cl] - 1;
  If[D < 2, Throw[$Failed, "lwrp"]];
  red[e_] := If[P === None, Expand[e], Expand[PolynomialRemainder[Expand[e], P, r]]];
  Do[If[k < 2 || Mod[D, k] =!= 0, Continue[]];
    Do[With[{h = If[fromTop, Reverse[cl], cl], e = D/k},
        If[h[[1]] === 0 || (P =!= None && !FreeQ[h[[1]], r]), Continue[]];
        (* g/c0 = 1 + ..., in s = t (fromTop: 1/t); its k-th root 1 + v_1 s + ... *)
        Module[{c0 = h[[1]], gs, v = 1, dd},
          gs = Expand[Sum[h[[i + 1]] s^i, {i, 0, D}]/c0];
          Do[v = v + red[Coefficient[red[gs - Expand[v^k]], s, j]/k] s^j, {j, e}];
          dd = red[gs - Expand[v^k]];
          If[AllTrue[Flatten[{CoefficientList[dd, If[P === None, {s}, {s, r}]]}], TrueQ[Quiet[PossibleZeroQ[#]]] &],
            Throw[{If[fromTop, Expand[t^e (v /. s -> 1/t)], v /. s -> t], k}, "lwrp"]]]],
      {fromTop, {False, True}}],
    {k, Reverse[Divisors[D]]}];
  $Failed], "lwrp"];

(* -------------------------------------------------------------------------- *)
(* Logarithms on a rational line: the uniformiser's presentation.  On the      *)
(* single radical y^n = alpha x^k + beta of f (beta != 0) two subfields of the *)
(* function field are RATIONAL, each generated by one uniformiser u:           *)
(*   "y": Q(x^k, y) = Q(u), u = y, x^k = (u^n - beta)/alpha -- the whole field *)
(*        on every curve y^n = alpha x + beta, so also on the image of every    *)
(*        reduction u = x^k (xPowerReduce);                                    *)
(*   "t": when n | k (w = k/n), the functions invariant under x -> zeta_k x,   *)
(*        y -> zeta_k^w y, Q(u) with u = y/x^w, x^k = beta/(u^n - alpha).       *)
(* An argument whose monomials x^i y^j all have the same weight d mod k (i,    *)
(* resp. i + w j) is x^d R(u), R rational.  When the integral lives on such a  *)
(* line the answer is, there, the integral of a RATIONAL function of u, and    *)
(* its natural form is the one rational integration gives (Rioboo;             *)
(* GeneralisedGoursat reaches it through its uniformisers): logarithms of the  *)
(* irreducible factors over the constant field, ArcTans of linear polynomials  *)
(* in u.  Trager's construction does not see the parametrisation: its logand   *)
(* of t^(-4)/(t^3 - 1)^(1/3) is (1 + y)^3 written modulo y^3 = t^3 - 1         *)
(* (t^3 + 3 y + 3 y^2), and its ArcTan is the argument of a square,            *)
(* (Sqrt[3] + I) (y - (1 + I Sqrt[3])/2)^2, collected into one quotient of     *)
(* degree 6 in t (177 leaves against GeneralisedGoursat's 71); the logand of   *)
(* 1/(x^3 - 1)^(1/3) is x^3 (1 - u)^3, u = y/x, written 1 - 3 x^2 y + 3 x y^2. *)
(* lineLogands, for each uniformiser that applies:                             *)
(*   1. c Log[x^d R(u)] = c d Log[x] + c Sum e_i Log[g_i(u)], g_i^e_i the      *)
(*      factors of R over the constants of the term (Factor, Extension);       *)
(*      c ArcTanh[a] is read as c/2 Log[(1 + a)/(1 - a)];                     *)
(*   2. c ArcTan[x^(k q) R(u)] = c arg(Q + I P) (P/Q its value as a rational   *)
(*      function of u) = c Sum e_i arg(h_i) (mod Pi: the same derivative), h_i^e_i *)
(*      the factors of Q + I P over the constants and I; a linear              *)
(*      h = u - p - I q contributes ArcTan[(u - p)/q] (a polynomial argument,   *)
(*      continuous in u), a higher one h = A + I B Rioboo's ArcTans of         *)
(*      polynomials for ArcTan[B/A], a real one (B/A constant) nothing; the    *)
(*      factorisation over a large field is bounded (lineFactorTime[]);        *)
(*   3. the terms are collected over the factors: coefficients of a factor    *)
(*      add, conjugate factors cancel (arg(h~) = -arg(h));                     *)
(*   3b. two factors of opposite coefficients and one degree are one ArcTanh, *)
(*      c Log[g1/g2] = 2 c ArcTanh[(g1 - g2)/(g1 + g2)], when that is smaller  *)
(*      (the sheets y and -y, the conjugates of a constant square root),      *)
(*      oriented to be real (arcTanhOrient);                                  *)
(*   4. the fibre relation Prod_j phi_j(u) = c x^(s k) (phi_j the factors of   *)
(*      u^n - beta, s = 1, resp. of u^n - alpha, s = -1) moves lambda           *)
(*      Sum_j Log[phi_j] into s k lambda Log[x]; lambda is chosen among 0 and  *)
(*      the values that remove one Log[phi_j] or Log[x];                       *)
(*   5. back in x and y: g(y/x^w) = x^(-w deg g) G(x, y), G a polynomial.     *)
(* The smallest form over the uniformisers and lambda is returned.  Exact up  *)
(* to an additive (piecewise) constant: presentLogs keeps the result only     *)
(* when it is no larger, verifies it, and repairs the jumps of its ArcTans on *)
(* the real domain of f (PresentRootSums).  Terms off the line (an ArcTan      *)
(* argument x^d R(u) with k not dividing d, a logand with another radical,     *)
(* complex coefficients, RootSums) are kept as they are, and so is an answer   *)
(* over Q(params).  tragerOption["LineLogands"] -> False skips the pass.       *)
(* -------------------------------------------------------------------------- *)

tragerOption["LineLogands"] = True;

lineLogands::usage = "lineLogands[f, F, x] is F with its Log and ArcTan terms whose arguments lie on a rational line of the single radical y^n = alpha x^k + beta of f (x^d times a rational function of the uniformiser u = y, x^k = (u^n - beta)/alpha, or, when n | k, u = y/x^(k/n), x^k = beta/(u^n - alpha)) written as rational integration writes them: logarithms of the irreducible factors over the constants and Log[x], ArcTans of the factors of Q + I P (linear ones as ArcTan of a polynomial in u), collected over the factors, the fibre relation used to shorten; the smallest form over the uniformisers (see LogToArcTan.m). Unverified (presentLogs verifies); F when nothing applies.";
lineLogands[f_, F_, x_Symbol] := Catch[Module[{gens, b, n, cr, k, al, be, data, forms},
  (* over Q(params) the factors, the orientation (a numeric jump count) and   *)
  (* the answer's exceptional locus (GenericConditions) depend on the values:  *)
  (* left as it is, like canonicalLogands *)
  If[!TrueQ[tragerOption["LineLogands"]] || FreeQ[F, Log | ArcTan | ArcTanh] || tragerParamsOf[f, x] =!= {}, Throw[F, "ll"]];
  gens = radicalGenerators[f, x];
  If[Length[gens] =!= 1, Throw[F, "ll"]];
  {b, n} = gens[[1]]; b = Expand[b];
  If[!PolynomialQ[b, x] || n < 2, Throw[F, "ll"]];
  cr = CoefficientRules[b, {x}];
  If[Length[cr] =!= 2 || Min[cr[[All, 1, 1]]] =!= 0, Throw[F, "ll"]];
  k = Max[cr[[All, 1, 1]]];
  al = Coefficient[b, x, k]; be = Coefficient[b, x, 0];
  If[!FreeQ[{al, be}, x] || !FreeQ[{al, be}, Complex], Throw[F, "ll"]];
  data = Join[{{"y", b, n, k, 0, al, be}}, If[Mod[k, n] === 0, {{"t", b, n, k, k/n, al, be}}, {}]];
  forms = DeleteCases[lineForm[f, F, #, x] & /@ data, None];
  If[forms === {}, F, First[SortBy[forms, LeafCount]]]], "ll"];

lineForm::usage = "lineForm[f, F, data, x] is lineLogands for the one uniformiser data = {kind, b, n, k, w, al, be} (kind \"y\": u = y; \"t\": u = y/x^w); None when no term lies on its line.";
lineForm[f_, F_, {kind_, b_, n_, k_, w_, al_, be_}, x_Symbol] := Module[
  {U = Unique["Trager`Private`llu"], ts, rest = 0, logs = <||>, atans = <||>, xc = 0, any = False, fib, s, cands, build,
   yr = b^(1/n), back, atanBack, data = {kind, b, n, k, w, al, be}},
  ts = presentTerms[F, x];
  Do[Module[{lt = lineTerm[t, x], la},
      If[lt === None, rest += t; Continue[]];
      la = lineArg[lt[[3]], data, x, U];
      Which[
        la === $Failed, rest += t,
        lt[[1]] === Log,
          (* a logand free of u other than x^d stays as it is *)
          If[FreeQ[la[[2]], U] && la[[1]] === 0, rest += t; Continue[]];
          With[{fl = lineFactors[la[[2]], U, False]},
            If[fl === $Failed, rest += t; Continue[]];
            any = True;
            xc += lt[[2]] la[[1]];
            Do[With[{key = lineMonic[fe[[1]], U]}, logs[key] = Lookup[logs, key, 0] + lt[[2]] fe[[2]]], {fe, fl}]],
        True,
          (* ArcTan: the argument must be a rational function of u *)
          If[Mod[la[[1]], k] =!= 0 || FreeQ[la[[2]], U], rest += t; Continue[]];
          With[{R = Together[la[[2]] lineXk[data, U]^(la[[1]]/k)]},
            With[{hs = lineFactors[Expand[Denominator[R] + I Numerator[R]], U, True]},
              If[hs === $Failed, rest += t; Continue[]];
              any = True;
              Do[Do[With[{key = lineAtanKey[am[[1]], U]}, atans[key[[1]]] = Lookup[atans, key[[1]], 0] + key[[2]] am[[2]] lt[[2]] h[[2]]],
                  {am, lineArgOf[h[[1]], U]}],
                {h, hs}]]]]],
    {t, ts}];
  If[!any, Return[None, Module]];
  (* back in x and y: g(u) = x^(-w deg g) G(x, y) *)
  back[g_] := If[w === 0, {0, g /. U -> yr},
    With[{e = Exponent[g, U]}, {-w e, Expand[x^(w e) (g /. U -> yr/x^w)]}]];
  (* c ArcTan[P(u)/Q(u)] back in x and y.  On u = y a polynomial stays one.    *)
  (* On u = y/x^w a polynomial in u has its pole at x = 0; for a linear factor *)
  (* u - p - I q the same derivative is also ArcTan[(v - p')/q'], a polynomial *)
  (* in v = 1/u = x^w/y (p' + I q' = 1/(p + I q); arg(u - r) = arg(v - 1/r) -   *)
  (* arg(v) + const), whose pole is at y = 0, the branch points; a quotient    *)
  (* P/Q also has its reciprocal form -ArcTan[Q/P].  Of these the one with the *)
  (* fewest jumps on the real domain of f (RootSumPresent`RealJumps, the       *)
  (* repair's own count, a few hundredths of a second), on a tie the first.    *)
  atanBack[a_, c_] := If[w === 0, c ArcTan[a /. U -> yr],
    Module[{t = Together[a], P, Q, e, Px, Qx, cands, js, p, q, r},
      P = Numerator[t]; Q = Denominator[t];
      e = Max[Exponent[P, U], Exponent[Q, U]];
      {Px, Qx} = Expand[x^(w e) (# /. U -> yr/x^w)] & /@ {P, Q};
      cands = {c ArcTan[Together[Px/Qx]]};
      If[FreeQ[Q, U] && Exponent[P, U] === 1,
        (* (u - p)/q: the polynomial in v *)
        q = Together[Q/Coefficient[P, U, 1]]; p = Together[-Coefficient[P, U, 0]/Coefficient[P, U, 1]];
        r = Together[1/(p + I q)];
        With[{pq = Together /@ complexSplit[r]},
          If[FreeQ[pq, Complex] && !PossibleZeroQ[pq[[2]]],
            AppendTo[cands, c ArcTan[Together[(x^w - pq[[1]] yr)/(pq[[2]] yr)]]]]],
        AppendTo[cands, -c ArcTan[Together[Qx/Px]]]];
      If[Length[cands] === 1, Return[cands[[1]], Module]];
      js = Quiet[Internal`CPUTimeConstrained[Length[RootSumPresent`RealJumps[f, #, x]], 1, Infinity]] & /@ cands;
      cands[[First[Ordering[js, 1]]]]]];
  (* the fibre relation: Sum_j Log[phi_j] = s k Log[x] + constant *)
  {fib, s} = If[kind === "y", {Expand[U^n - be], 1}, {Expand[U^n - al], -1}];
  (* factored over the constants of the logarithms' factors: y^3 - 3 splits    *)
  (* over Q(3^(1/3)) into the factors the logarithms carry                     *)
  fib = With[{ext = DeleteDuplicates[Cases[Keys[logs], Power[c_, _Rational] /; NumericQ[c], {0, Infinity}]]},
    With[{fl = If[ext === {}, FactorList[fib],
        Quiet[Internal`CPUTimeConstrained[FactorList[fib, Extension -> ext], lineFactorTime[], FactorList[fib]]]]},
      lineMonic[#[[1]], U] & /@ Select[fl, !FreeQ[#[[1]], U] &]]];
  build[l_] := Module[{lg = logs, xx = xc + s k l, out = 0, pairs},
    Do[lg[p] = Lookup[lg, p, 0] - l, {p, fib}];
    lg = Select[Map[Together, lg], # =!= 0 &];
    (* two factors of opposite coefficients and one degree: c Log[g1/g2] =    *)
    (* 2 c ArcTanh[(g1 - g2)/(g1 + g2)] (the sheets y, -y; the conjugates of a *)
    (* constant square root), when that is smaller                            *)
    pairs = lineArcTanhPairs[lg, U];
    Do[With[{g1 = pr[[1]], g2 = pr[[2]], c = lg[pr[[1]]]},
        out += 2 c ArcTanh[Together[(g1 - g2)/(g1 + g2)] /. U -> If[w === 0, yr, yr/x^w]];
        lg = KeyDrop[lg, {g1, g2}]],
      {pr, pairs}];
    KeyValueMap[Function[{g, c}, With[{bg = back[g]}, xx += c bg[[1]]; out += c Log[bg[[2]]]]], lg];
    Together[xx] Log[x] + arcTanhOrient[out, x] + Total[KeyValueMap[atanBack[#1, Together[#2]] &, atans]]];
  cands = If[fib === {}, {0}, DeleteDuplicates[Join[{0}, Lookup[logs, #, 0] & /@ fib, {-xc/(s k)}]]];
  rest + First[SortBy[build /@ cands, LeafCount]]];

lineArcTanhPairs::usage = "lineArcTanhPairs[lg, U] is a list of disjoint pairs {g1, g2} of the factors (keys of the association lg of logarithm coefficients) with opposite coefficients and equal degree in U for which 2 c ArcTanh[(g1 - g2)/(g1 + g2)] is smaller than c Log[g1] - c Log[g2]; the largest gain first.";
lineArcTanhPairs[lg_Association, U_Symbol] := Module[{ks = Keys[lg], cands = {}, used = {}, out = {}},
  Do[With[{g1 = ks[[i]], g2 = ks[[j]]},
      If[Exponent[g1, U] === Exponent[g2, U] && Together[lg[g1] + lg[g2]] === 0,
        With[{t = Together[(g1 - g2)/(g1 + g2)]},
          With[{gain = LeafCount[{Log[g1], Log[g2]}] - LeafCount[2 ArcTanh[t]]},
            If[gain > 0 && !FreeQ[t, U], AppendTo[cands, {gain, {g1, g2}}]]]]]],
    {i, Length[ks]}, {j, i + 1, Length[ks]}];
  Do[If[!IntersectingQ[cd[[2]], used], AppendTo[out, cd[[2]]]; used = Join[used, cd[[2]]]],
    {cd, Reverse[SortBy[cands, First]]}];
  out];

lineXk::usage = "lineXk[data, U] is x^k as a rational function of the uniformiser U: (U^n - be)/al (u = y) or be/(U^n - al) (u = y/x^w).";
lineXk[{kind_, b_, n_, k_, w_, al_, be_}, U_Symbol] := If[kind === "y", (U^n - be)/al, be/(U^n - al)];

lineTerm::usage = "lineTerm[t, x] is {Log, c, u} for the summand t = c Log[u], {Log, c/2, (1 + a)/(1 - a)} for t = c ArcTanh[a] and {ArcTan, c, a} for t = c ArcTan[a], c a real constant free of x and the argument depending on x, constants in radicals only (no trigonometric or Root constants); None otherwise.";
lineTerm[t_, x_Symbol] := Module[{h = Cases[{t}, (Log | ArcTan | ArcTanh)[a_] /; !FreeQ[a, x], {1, 2}], c},
  If[Length[h] =!= 1 || !FreeQ[t, RootSum], Return[None, Module]];
  c = Together[t/h[[1]]];
  If[!FreeQ[c, x] || !FreeQ[c, Log | ArcTan | ArcTanh] || !FreeQ[c, Complex] || !FreeQ[h[[1, 1]], Complex], Return[None, Module]];
  (* constants in radicals only: a family written with Viete's trigonometric  *)
  (* roots (Cos[(Pi - ArcTan[2])/3]) or with Root objects has no field to      *)
  (* factor over, and its spelling is the cubic's own                          *)
  If[!FreeQ[{c, h[[1, 1]]}, Sin | Cos | Root | Pi | E | ArcTan | Log], Return[None, Module]];
  If[Head[h[[1]]] === ArcTanh, {Log, c/2, (1 + h[[1, 1]])/(1 - h[[1, 1]])}, {Head[h[[1]]], c, h[[1, 1]]}]];

lineArg::usage = "lineArg[a, data, x, U] is {d, R} with the argument a = x^d R(U) exactly, R a rational function of the uniformiser U of data (lineForm); $Failed when a is not of that shape.";
lineArg[a_, data : {kind_, b_, n_, k_, w_, al_, be_}, x_Symbol, U_Symbol] := Module[{Y = Unique["Trager`Private`lly"], at, num, den, part, pn, pd, xk = lineXk[data, U], atoms, toA, fromA},
  at = a /. Power[bb_, p_Rational] /; !FreeQ[bb, x] && Expand[bb] === b && IntegerQ[p n] :> Y^(p n);
  If[!FreeQ[at, Power[bb_, _Rational] /; !FreeQ[bb, x]], Return[$Failed, Module]];
  (* the numeric radicals as symbols while the argument is put over one      *)
  (* denominator: plain polynomial arithmetic (Together over the radicals took *)
  (* seconds on a 500-leaf logand); the shape test reads monomials only       *)
  atoms = DeleteDuplicates[Cases[{at}, Power[c_, _Rational] /; NumericQ[c], {0, Infinity}]];
  toA = Thread[atoms -> Table[Unique["Trager`Private`lla"], {Length[atoms]}]]; fromA = Reverse /@ toA;
  at = Together[at /. toA]; num = Expand[Numerator[at]]; den = Expand[Denominator[at]];
  If[!PolynomialQ[num, {x, Y}] || !PolynomialQ[den, {x, Y}], Return[$Failed, Module]];
  (* p = x^d0 P(U): x^i Y^j = x^(i + w j) U^j, i + w j = d0 mod k *)
  part[p_] := Module[{rules = CoefficientRules[p, {x, Y}], wt, d0},
    wt = #[[1, 1]] + w #[[1, 2]] & /@ rules;
    d0 = Min[wt];
    If[!AllTrue[wt, Mod[# - d0, k] === 0 &], Return[$Failed, Module]];
    {d0, Expand[Total[MapThread[(#1[[2]] xk^((#2 - d0)/k) U^#1[[1, 2]]) &, {rules, wt}]]]}];
  pn = part[num]; pd = part[den];
  If[pn === $Failed || pd === $Failed, Return[$Failed, Module]];
  {pn[[1]] - pd[[1]], Together[Together[pn[[2]]/pd[[2]]] /. fromA]}];

lineFactors::usage = "lineFactors[R, U, complexQ] is the list {{g, e}} of the factors of the numerator (e > 0) and denominator (e < 0) of the rational function R of U that depend on U, over the numeric radicals of R (and I when complexQ). A factorisation over an extension is given lineFactorTime[] CPU seconds; past it a polynomial of degree <= 2 is split by the quadratic formula when complexQ (its roots are all ArcTan needs) and any other is kept whole. $Failed when the factorisation fails.";
lineFactorTime::usage = "lineFactorTime[] is the CPU seconds lineFactors gives one factorisation over an algebraic extension (0.1): Factor over a field of degree 16 can take seconds on a quadratic.";
lineFactorTime[] := 0.1;
lineFactors[R_, U_Symbol, complexQ_] := Module[{t = Together[R], ext, one, fl},
  ext = DeleteDuplicates[Cases[{t}, Power[c_, _Rational] /; NumericQ[c], {0, Infinity}]];
  If[complexQ, ext = Prepend[ext, I]];
  one[p_] := Module[{e = Expand[p], r},
    If[ext === {}, Return[FactorList[e], Module]];
    r = Quiet[Internal`CPUTimeConstrained[FactorList[e, Extension -> ext], lineFactorTime[], $Failed]];
    If[r =!= $Failed, Return[r, Module]];
    Which[
      !PolynomialQ[e, U] || Exponent[e, U] < 1, {{e, 1}},
      complexQ && Exponent[e, U] <= 2, lineQuadraticSplit[e, U],
      True, {{e, 1}}]];
  fl = Quiet[Join[one[Numerator[t]], {#[[1]], -#[[2]]} & /@ one[Denominator[t]]]];
  If[!MatchQ[fl, {{_, _Integer} ...}], Return[$Failed, Module]];
  Select[fl, !FreeQ[#[[1]], U] &]];

lineQuadraticSplit::usage = "lineQuadraticSplit[p, U] is the factor list of the polynomial p of degree 1 or 2 in U into linear factors over the complex numbers: its leading coefficient and U - r for each root r of the quadratic formula.";
lineQuadraticSplit[p_, U_Symbol] := Module[{a, b, c, d},
  If[Exponent[p, U] === 1, Return[{{p, 1}}, Module]];
  {c, b, a} = Coefficient[p, U, #] & /@ {0, 1, 2};
  d = Sqrt[Together[b^2 - 4 a c]];
  {{a, 1}, {U - (-b + d)/(2 a), 1}, {U - (-b - d)/(2 a), 1}}];

lineMonic::usage = "lineMonic[g, U] is the polynomial g of U divided by its leading coefficient, coefficients together: one representative of g up to the constant factor a logarithm ignores.";
lineMonic[g_, U_Symbol] := With[{e = Expand[g]},
  If[FreeQ[e, U], e, With[{lc = Coefficient[e, U, Exponent[e, U]]},
    Expand[Total[(Together[Coefficient[e, U, #]/lc] U^#) & /@ Range[0, Exponent[e, U]]]]]]];

lineArgOf::usage = "lineArgOf[h, U] is the list {{a_i, m_i}} with Sum m_i ArcTan[a_i] of the derivative of arg(h), h a factor of Q + I P over Q(constants, I): {{(U - p)/q, 1}} for h linear with root p + I q (a polynomial argument); for h = A + I B of higher degree Rioboo's sum of ArcTans of polynomials (RootSumPresent`Private`rioboo: ArcTan[B/A] = -1/2 Sum 2 ArcTan[p_i] up to a constant) when it is at most twice the size of ArcTan[B/A], else {{B/A, 1}}; {} when h is real up to a constant (arg(h) constant).";
lineArgOf[h_, U_Symbol] := Module[{m = lineMonic[h, U], A, B, r, p, q, rb},
  If[Exponent[m, U] === 1,
    r = -Coefficient[m, U, 0];
    {p, q} = Together /@ complexSplit[r];
    If[PossibleZeroQ[q], Return[{}, Module]];
    Return[{{Expand[(U - p)/q], 1}}, Module]];
  {A, B} = Together /@ complexSplit[m];
  If[FreeQ[Together[B/A], U], Return[{}, Module]];
  (* a quotient's pole is a jump, and canonicalLogands rationalises a radical *)
  (* denominator (169 -> 259 leaves on (x + 1)^(1/12)/x): polynomials instead *)
  rb = Quiet[Internal`CPUTimeConstrained[RootSumPresent`Private`rioboo[Expand[Numerator[Together[A]]], Expand[Numerator[Together[B]] Denominator[Together[A]]/Denominator[Together[B]]], U], 1, $Failed]];
  rb = If[rb === $Failed || !FreeQ[rb, $Failed | Complex], {},
    (* the summands c ArcTan[p(U)]; Rioboo's constant ArcTans are dropped *)
    With[{e = Expand[-rb/2]}, Cases[If[Head[e] === Plus, List @@ e, {e}], c_. ArcTan[a_] /; !FreeQ[a, U] && FreeQ[c, U] :> {a, c}]]];
  If[rb =!= {} && LeafCount[rb] <= 2 LeafCount[{B/A, 1}], rb, {{Together[B/A], 1}}]];

lineAtanKey::usage = "lineAtanKey[a, U] is {a', s}, ArcTan[a] = s ArcTan[a'] with s = +-1 and the leading coefficient of a' (of its numerator, for a fraction) positive.";
lineAtanKey[a_, U_Symbol] := Module[{t = Together[a], nm, lc},
  nm = Expand[Numerator[t]];
  lc = Coefficient[nm, U, Exponent[nm, U]];
  If[NumericQ[lc] && TrueQ[Quiet[N[lc] < 0]], {If[PolynomialQ[a, U], Expand[-a], Together[-a]], -1}, {a, 1}]];

(* -------------------------------------------------------------------------- *)
(* RootSum bodies in lowest form.  A family RootSum[q, c(#) Log[A(#)] &] is a  *)
(* sum over the roots r of q, so its body is an element of the algebra        *)
(* K[r]/(q), K = Q(params)(x, radicals): every coefficient that is rational in *)
(* r has one representative of degree < deg q.  The log part's native field  *)
(* arithmetic can return any associate of a logand -- gc-06,                   *)
(* (Sqrt[x] + (x + a)^(1/3))/(x + 2), gave Log[(a - 2 - (a + x)^(1/3) r^2)/     *)
(* (a - 2)] over r^3 = a - 2, which is Log[(a + x)^(1/3) - r] up to the       *)
(* constant Log[-r^2/(a - 2)] (r^2/(a - 2) = 1/r).  rootSumReduceOne:          *)
(*   1. the logand A = N/D is made monic in the curve data: N divided by its   *)
(*      leading coefficient l(r) as a polynomial in x and the radicals (lex    *)
(*      order), D likewise; Sum_r c(r) Log[A(r)] changes by the constant      *)
(*      Sum_r c(r) Log[l_D(r)/l_N(r)];                                        *)
(*   2. every coefficient, now in K0(r) (K0 = Q(params)), is reduced modulo q: *)
(*      its denominator inverted modulo q (extended gcd in r over K0), the     *)
(*      product taken mod q.  An identity at every root of q;                 *)
(*   3. the outer coefficient c(r) likewise.                                  *)
(* Exact up to an additive constant, and kept only when it is no larger; the  *)
(* presentation pass verifies its result again (presentLogs).                *)
(* A coefficient whose denominator is not invertible modulo q (q reducible    *)
(* and the denominator a zero divisor) leaves the family as it was.           *)
(* tragerOption["RootSumReduceBodies"] -> False skips the pass.               *)
(* -------------------------------------------------------------------------- *)

tragerOption["RootSumReduceBodies"] = True;

rootSumReduceBodies::usage = "rootSumReduceBodies[F, x] writes the body of every RootSum[q, c(#) Log[A(#)] &] of F in lowest form: A made monic in x and the radicals, every coefficient (rational in the root) reduced modulo q, c(#) likewise; a family is replaced only when it gets no larger. Equal to F up to an additive constant (see above).";
rootSumReduceBodies[F_, x_Symbol] := F /. RootSum[q_Function, b_Function] :> rootSumReduceOne[q, b, x];

rootSumReduceOne::usage = "rootSumReduceOne[q, b, x] is rootSumReduceBodies for the one family RootSum[q, b].";
rootSumReduceOne[q_Function, b_Function, x_Symbol] := Catch[Module[
  {r = Unique["Trager`Private`rr"], old = RootSum[q, b], P, B, terms, red, inv, monic, new, body},
  P = Together[q[r]];
  P = Expand[Numerator[P]];
  If[!PolynomialQ[P, r] || Exponent[P, r] < 2 || !FreeQ[P, x], Throw[old, "rsReduce"]];
  (* families over Q(params) only: over Q, rootSumNormalize already makes the
     logands primitive, and a second normalisation in front of it changed the
     later explicit forms (q4-12/a: leaf 3418 -> 4056) *)
  If[AllTrue[CoefficientList[P, r], NumericQ], Throw[old, "rsReduce"]];
  P = Expand[P/Coefficient[P, r, Exponent[P, r]]];
  (* c(r) rational in r over K0 reduced modulo P *)
  inv[d_] := Module[{eg = PolynomialExtendedGCD[Expand[d], P, r]},
    If[!FreeQ[eg[[1]], r] || Together[eg[[1]]] === 0, Throw[old, "rsReduce"]];
    Together[eg[[2, 1]]/eg[[1]]]];
  red[c_] := Module[{t = Together[c], n, d},
    n = Numerator[t]; d = Denominator[t];
    If[!FreeQ[d, r], n = n inv[d]; d = 1];
    Collect[PolynomialRemainder[Expand[n], P, r], r, Together]/d];
  (* a polynomial in x and the radicals: its leading coefficient (lex), then
     every coefficient reduced *)
  monic[p_] := Module[{rads, syms, rules, pe, cr, lead},
    rads = DeleteDuplicates[Cases[{p}, Power[bb_, _Rational] /; !FreeQ[bb, x], {0, Infinity}]];
    syms = Table[Unique["Trager`Private`rsg"], {Length[rads]}];
    rules = Thread[rads -> syms];
    pe = Expand[p /. rules];
    cr = CoefficientRules[pe, Join[{x}, syms]];
    If[!ListQ[cr] || cr === {}, Throw[old, "rsReduce"]];
    lead = Last[SortBy[cr, First]][[2]];
    If[!FreeQ[lead, x] || Together[lead] === 0, Throw[old, "rsReduce"]];
    Total[(red[#[[2]]/lead] Times @@ (Join[{x}, syms]^#[[1]])) & /@ cr] /. Thread[syms -> rads]];
  B = Expand[b[r]];
  terms = If[Head[B] === Plus, List @@ B, {B}];
  body = Total[Function[t, Module[{lg = Cases[{t}, _Log, {0, Infinity}], c, a},
      If[Length[lg] =!= 1 || FreeQ[lg[[1]], x], Throw[old, "rsReduce"]];
      c = Together[t/lg[[1]]];
      If[!FreeQ[c, x] || !FreeQ[c, Log], Throw[old, "rsReduce"]];
      a = Together[lg[[1, 1]]];
      red[c] Log[If[FreeQ[Denominator[a], x | Power[_, _Rational]], monic[Numerator[a]],
        monic[Numerator[a]]/monic[Denominator[a]]]]]] /@ terms];
  new = With[{bf = Function[Evaluate[body /. r -> Slot[1]]]}, RootSum[q, bf]];
  If[LeafCount[new] <= LeafCount[old], new, old]], "rsReduce"];

(* -------------------------------------------------------------------------- *)
(* Merging RootSum families (R4 workstream 7, "a pass that merges RootSum      *)
(* families over the same polynomial"; TRAGER_PLAN, the tower example        *)
(* x^4/(1 - x Sqrt[x^2 + 1] Sqrt[1 - x^2 - Sqrt[x^2 + 1]])).  Two families     *)
(* RootSum[P1, b1] and RootSum[P2, b2] of the same degree often run over the   *)
(* same residues written twice: the unnested answer of the tower example has  *)
(* a rational component Sum_alpha c(alpha) Log[t - alpha], P1(alpha) = 0, and *)
(* the Rothstein-Trager family of the image, whose residues Z are the roots   *)
(* of P2 = 94958271409 Z^12 - ... and are exactly 2 c(alpha).  When a map     *)
(* phi(alpha) = mu c(alpha) (c a coefficient of b1, or the root itself; mu a  *)
(* rational read off numerically) satisfies P2(phi(alpha)) = 0 modulo P1 --   *)
(* exactly, phi reduced to a polynomial modulo P1 -- and takes distinct values *)
(* on the roots of P1, it is a bijection from the roots of P1 to those of P2,  *)
(* so Sum_{P2(Z) = 0} b2(Z) = Sum_{P1(alpha) = 0} b2(phi(alpha)): the second   *)
(* family is written over P1, every power of the root reduced modulo P1, and  *)
(* the two bodies are added.  The identity is exact term by term (the same    *)
(* summands, reindexed; a logand divided by a positive rational, which moves *)
(* it by a constant and not its argument), so branches and real-line          *)
(* continuity are                                                             *)
(* unchanged; the merged family is kept only when it prints shorter with     *)
(* smaller integers, and only for degree >= 4 (a cubic or quadratic family is *)
(* written out in radicals later, family by family).                         *)
(* -------------------------------------------------------------------------- *)

tragerOption["RootSumMerge"] = True;

rootSumMerge::usage = "rootSumMerge[F, x] merges RootSum families of F (summands k RootSum[P, b], k a constant) of the same degree whose roots correspond under a rational map phi of the roots of one (rootSumMap): RootSum[P1, b1] + RootSum[P2, b2] = RootSum[P1, b1 + b2(phi)], each logand of b2(phi) with the powers of the root reduced modulo P1 and its positive rational content removed (rootSumSubstitute), a coefficient common to all logarithms of the merged body taken out (rootSumCommonFactor).  An identity up to an additive constant; only families of degree >= 4 (lower degrees are written out in radicals, family by family), and F unchanged unless the result prints shorter and its largest integer has fewer digits.";
rootSumMerge[F_, x_Symbol] := Module[{terms, fams = {}, rest = {}, Z = Unique["Trager`Private`rmz"], i, j, phi, merged, G},
  terms = If[Head[F] === Plus, List @@ F, {F}];
  Scan[Function[t, Module[{rs = Cases[{t}, _RootSum, {0, Infinity}], k},
      If[Length[rs] === 1 && MatchQ[rs[[1]], RootSum[_Function, _Function]] &&
         FreeQ[k = Together[t/rs[[1]]], x] && FreeQ[k, RootSum] && NumericQ[k] &&
         With[{P = Expand[Numerator[Together[rs[[1, 1]][Z]]]]},
           PolynomialQ[P, Z] && FreeQ[P, x] && AllTrue[CoefficientList[P, Z], rationalNumberQ]],
        AppendTo[fams, {Expand[Numerator[Together[rs[[1, 1]][Z]]]], k rs[[1, 2]][Z]}],
        AppendTo[rest, t]]]], terms];
  If[Length[fams] < 2, Return[F, Module]];
  fams = {Expand[#[[1]]/Coefficient[#[[1]], Z, Exponent[#[[1]], Z]]], #[[2]]} & /@ fams;
  (* the family over the polynomial with the smallest integers first: the
     others are written over it *)
  fams = SortBy[fams, {StringLength[ToString[InputForm[#[[1]]]]] &}];
  merged = True;
  While[merged, merged = False;
    (* degree >= 4 only: a family of degree <= 3 is written out in radicals
       later (ExplicitRoots: Cardano, Viete), each family on its own -- one
       merged cubic body with two logands came out 35 times larger
       (x^7 (2 + x^3)^(4/3)/(1 + x^3) under GeneralisedGunther) *)
    Do[If[!merged && i =!= j && Exponent[fams[[i, 1]], Z] === Exponent[fams[[j, 1]], Z] && Exponent[fams[[i, 1]], Z] >= 4,
        phi = rootSumMap[fams[[i, 1]], fams[[i, 2]], fams[[j, 1]], Z, x];
        If[phi =!= None,
          fams[[i, 2]] = rootSumCommonFactor[fams[[i, 2]] + rootSumSubstitute[fams[[j, 2]], phi, fams[[i, 1]], Z, x], x];
          fams = Delete[fams, j]; merged = True]],
      {i, Length[fams]}, {j, Length[fams]}]];
  G = Total[rest] + Total[Map[Function[fm, With[{qf = Function[Evaluate[fm[[1]] /. Z -> Slot[1]]], bf = Function[Evaluate[fm[[2]] /. Z -> Slot[1]]]},
      RootSum[qf, bf]]], fams]];
  (* judged by the printed size, as rootSumNormalize: the merge shrinks the
     integers of the logands more than their leaf count *)
  (* and only when the integers shrink: the point of the merge is a family
     written with the other's small integers *)
  If[StringLength[ToString[InputForm[G]]] < StringLength[ToString[InputForm[F]]] &&
     rootSumMaxDigits[G] < rootSumMaxDigits[F], G, F]];

rootSumMaxDigits::usage = "rootSumMaxDigits[e] is the largest number of digits of an integer in e (of a numerator or denominator of a rational), 0 for none.";
rootSumMaxDigits[e_] := Max[0, IntegerLength /@ Cases[{e /. Rational[a_, b_] :> {a, b}}, _Integer, Infinity]];

rootSumMap::usage = "rootSumMap[P1, b1, P2, Z, x] is {phi, rho}: phi(Z) a polynomial of degree below deg P1 with P2(phi(alpha)) = 0 for every root alpha of P1 (exactly: P2(phi) = 0 modulo P1) taking distinct values on those roots, so that alpha -> phi(alpha) is a bijection onto the roots of P2, and rho = mu c(Z) the rational function phi is modulo P1, c a coefficient of a logarithm in the body b1 (or Z itself) and mu a rational matched numerically.  None when there is none.  P1 and P2 monic, squarefree, of the same degree, rational.";
rootSumMap[P1_, b1_, P2_, Z_Symbol, x_Symbol] := Catch[Module[{n = Exponent[P1, Z], r1, r2, cands, tol = 10^-25},
  If[Exponent[PolynomialGCD[P1, D[P1, Z]], Z] > 0 || Exponent[PolynomialGCD[P2, D[P2, Z]], Z] > 0, Throw[None, rootSumMap]];
  r1 = Quiet[N[Table[Root[Function[Evaluate[P1 /. Z -> Slot[1]]], k], {k, n}], 50]];
  r2 = Quiet[N[Table[Root[Function[Evaluate[P2 /. Z -> Slot[1]]], k], {k, n}], 50]];
  If[!VectorQ[r1, NumericQ] || !VectorQ[r2, NumericQ], Throw[None, rootSumMap]];
  (* the coefficient of each logarithm of b1 (b1 is linear in its logarithms) *)
  cands = With[{lg = DeleteDuplicates[Cases[{b1}, _Log, {0, Infinity}]]},
    With[{ls = Table[Unique["Trager`Private`rml"], {Length[lg]}]},
      With[{e = Expand[b1 /. Thread[lg -> ls]]}, Together[Coefficient[e, #]] & /@ ls]]];
  cands = DeleteDuplicates[Join[{Z}, cands]];
  cands = Select[cands, FreeQ[#, x | Log] && !FreeQ[#, Z] &];
  Do[Module[{vals = Quiet[N[c /. Z -> #, 50]] & /@ r1, k0, mu, phi},
      If[!VectorQ[vals, NumericQ] || Min[Abs[vals]] < tol ||
         Min[Flatten[Table[Abs[vals[[a]] - vals[[b]]], {a, n}, {b, a + 1, n}]]] < tol, Continue[]];
      Do[mu = Rationalize[r2[[1]]/vals[[k0]], 10^-30];
        If[!rationalNumberQ[mu] || mu === 0 || IntegerLength[Denominator[mu]] > 12, Continue[]];
        If[!AllTrue[vals, Min[Abs[r2 - mu #]] < tol &], Continue[]];
        phi = rootSumPolyMod[mu c, P1, Z];
        If[phi =!= None && rootSumComposeZeroQ[P2, phi, P1, Z], Throw[{phi, mu c}, rootSumMap]],
        {k0, n}]],
    {c, cands}];
  None], rootSumMap];

rootSumPolyMod::usage = "rootSumPolyMod[c, P, Z] is the rational function c(Z) as a polynomial of degree below deg P modulo P (the denominator inverted by the extended Euclidean algorithm), or None when the denominator is not invertible.";
rootSumPolyMod[c_, P_, Z_Symbol] := Module[{t = Together[c], n, d, eg},
  n = Expand[Numerator[t]]; d = Expand[Denominator[t]];
  If[FreeQ[d, Z], Return[Expand[PolynomialRemainder[n, P, Z]/d], Module]];
  eg = PolynomialExtendedGCD[d, P, Z];
  If[!FreeQ[eg[[1]], Z] || eg[[1]] === 0, Return[None, Module]];
  Expand[PolynomialRemainder[Expand[n eg[[2, 1]]], P, Z]/eg[[1]]]];

rootSumComposeZeroQ::usage = "rootSumComposeZeroQ[P2, phi, P1, Z] is True when P2(phi(Z)) = 0 modulo P1, by Horner's rule with a reduction modulo P1 at every step.";
rootSumComposeZeroQ[P2_, phi_, P1_, Z_Symbol] := Module[{cl = Reverse[CoefficientList[P2, Z]], acc = 0},
  Do[acc = Expand[PolynomialRemainder[Expand[acc phi + c], P1, Z]], {c, cl}];
  acc === 0];

rootSumSubstitute::usage = "rootSumSubstitute[b, {phi, rho}, P1, Z, x] is the body b(Z) with Z replaced by phi(Z) (a polynomial modulo P1; rho the rational function equal to it modulo P1, rootSumMap): each coefficient of a logarithm written in rho; each Log argument put over one denominator whose numerator and denominator are reduced modulo P1 as polynomials in Z, their coefficients kept as the products of x-dependent factors they were (frozen, so (x + Sqrt[1 + x^2])^2 is not multiplied out), and divided by their positive rational content (Log[k A] = Log[k] + Log[A] for k > 0: a constant).";
rootSumSubstitute[b_, {phi_, rho_}, P1_, Z_Symbol, x_Symbol] := Module[{n = Exponent[P1, Z], pw, sub},
  pw = NestList[Expand[PolynomialRemainder[Expand[# phi], P1, Z]] &, 1, 3 n];
  (* a Log argument n/d: n and d as polynomials in Z whose coefficients are
     products of powers of x-dependent factors, each factor frozen to a symbol
     (so (x + Sqrt[1 + x^2])^2 is not multiplied out) *)
  sub[a_] := Module[{fr = {}, fz, frz, red, nq, dq, r},
    fz[e_] := With[{hit = SelectFirst[fr, #[[1]] === e &, None]},
      If[hit =!= None, hit[[2]], With[{sy = Unique["Trager`Private`rmf"]}, AppendTo[fr, {e, sy}]; sy]]];
    frz[e_] := Times @@ Map[Function[u, Which[NumericQ[u], u,
        MatchQ[u, Power[_, _Integer]], fz[u[[1]]]^u[[2]], True, fz[u]]], If[Head[e] === Times, List @@ e, {e}]];
    (* the powers of the root reduced modulo P1, the positive rational content removed *)
    red[p_] := Module[{pe = Expand[p, Z], ts, q, d, g},
      ts = If[Head[pe] === Plus, List @@ pe, {pe}];
      q = Total[(With[{k = Exponent[#, Z]}, frz[#/Z^k] Z^k]) & /@ ts];
      d = Exponent[q, Z];
      q = If[d > 3 n, Expand[PolynomialRemainder[Expand[q /. Z -> phi], P1, Z]],
        Expand[Sum[Coefficient[q, Z, k] pw[[k + 1]], {k, 0, d}]]];
      g = Quiet[FactorTermsList[q]];
      If[ListQ[g] && rationalNumberQ[g[[1]]] && g[[1]] =!= 0, Expand[q/Abs[g[[1]]]], q]];
    nq = red[Numerator[a]]; dq = red[Denominator[a]];
    (* a common factor of numerator and denominator in the frozen symbols and
       the root cancelled: the same value of the argument *)
    r = Quiet[Cancel[nq/dq]];
    If[Head[r] === Cancel, r = nq/dq];
    (* each coefficient of a power of the root factored in the frozen factors *)
    (Collect[Numerator[r], Z, Factor]/Collect[Denominator[r], Z, Factor]) /. Dispatch[(#[[2]] -> #[[1]]) & /@ fr]];
  Expand[b] /. {Log[a_] :> Log[sub[a]],
                (* a coefficient as the rational function rho gives: it then shares
                   its form with the coefficients of the family it joins *)
                c_ /; FreeQ[c, x | Log] && !FreeQ[c, Z] :> Together[c /. Z -> rho]}];

rootSumCommonFactor::usage = "rootSumCommonFactor[b, x] is the body b = Sum c_i(Z) Log[A_i] written c_1 Sum (c_i/c_1) Log[A_i] when every ratio c_i/c_1 is rational; b otherwise.";
rootSumCommonFactor[b_, x_Symbol] := Module[{lg = DeleteDuplicates[Cases[{b}, _Log, {0, Infinity}]], ls, e, cs, rs},
  If[Length[lg] < 2, Return[b, Module]];
  ls = Table[Unique["Trager`Private`rmc"], {Length[lg]}];
  e = Expand[b /. Thread[lg -> ls]];
  cs = Together[Coefficient[e, #]] & /@ ls;
  If[Together[e - cs . ls] =!= 0 || MemberQ[cs, 0], Return[b, Module]];
  rs = Together[#/First[cs]] & /@ cs;
  If[!VectorQ[rs, rationalNumberQ], Return[b, Module]];
  First[cs] (rs . lg)];

rootSumNormalize::usage ="rootSumNormalize[F, x] rewrites each RootSum[q, Function[b]] of F with q of degree d over Q: the root is scaled, Z = W/c with the least positive integer c making c^d q(W/c)/lc(q) monic with integer coefficients, and every logarithm Log[A] in the body (a rational function of the root, x and the radicals) is replaced by Log of the primitive part of A's numerator over the primitive part of its denominator. Both are identities up to an additive constant: the first renames the roots, the second changes Sum_gamma c(gamma) Log[k A] by (Sum c(gamma)) Log[k] only when k is free of the root -- the content is taken over Z only. A family is replaced only when it is smaller.";
rootSumNormalize[F_, x_Symbol] := F /. RootSum[q_Function, b_Function] :> rootSumNormalizeOne[q, b, x];
rootSumNormalizeOne::usage = "rootSumNormalizeOne[q, b, x] is rootSumNormalize for the one family RootSum[q, b].";
rootSumNormalizeOne[q_Function, b_Function, x_Symbol] := Module[
  {Z = Unique["Trager`Private`rz"], W = Unique["Trager`Private`rw"], p, d, lc, cs, c = 1, pr, e, q2, body, body2, old},
  old = RootSum[q, b];
  p = Expand[q[Z]];
  If[!PolynomialQ[p, Z] || !FreeQ[p, x] || !AllTrue[CoefficientList[p, Z], rationalNumberQ], Return[old, Module]];
  d = Exponent[p, Z]; lc = Coefficient[p, Z, d];
  cs = CoefficientList[p/lc, Z];                (* cs[[i + 1]]: coefficient of Z^i *)
  (* the least c with c^(d - i) cs_i integral for every i *)
  pr = DeleteDuplicates[Join @@ (First /@ FactorInteger[Denominator[#]] & /@ Select[cs, # =!= 0 &])];
  pr = DeleteCases[pr, 1];
  Do[e = Max[Table[If[cs[[i + 1]] === 0 || i === d, 0,
        Ceiling[IntegerExponent[Denominator[cs[[i + 1]]], pp]/(d - i)]], {i, 0, d}]];
    c = c pp^e, {pp, pr}];
  q2 = Expand[c^d (p /. Z -> W/c)/lc];
  If[!AllTrue[CoefficientList[q2, W], IntegerQ], Return[old, Module]];
  (* the scaling only when the polynomial's integers do not grow: the least
     common denominator of the monic q against the scaled coefficients *)
  With[{q1 = Expand[(LCM @@ (Denominator /@ cs)) p/lc]},
    If[Max[IntegerLength /@ Select[CoefficientList[q2, W], # =!= 0 &]] >
       Max[IntegerLength /@ Select[CoefficientList[q1, Z], # =!= 0 &]],
      c = 1; q2 = q1 /. Z -> W]];
  body = b[W/c];
  body2 = body /. Log[a_] /; !FreeQ[a, x] :> Log[rsPrimitive[a, W, x]];
  With[{qf = Function[Evaluate[q2 /. W -> Slot[1]]], bf = Function[Evaluate[body2 /. W -> Slot[1]]]},
    (* judged by the printed size: content removal shrinks the integers, not
       the leaf count *)
    With[{new = RootSum[qf, bf]}, If[StringLength[ToString[InputForm[new]]] < StringLength[ToString[InputForm[old]]], new, old]]]];

rsPrimitive::usage = "rsPrimitive[a, W, x] is a with the rational content of its numerator and denominator, as polynomials in x, the radicals and W, removed: the numerator's and denominator's primitive parts over Z.";
rsPrimitive[a_, W_, x_Symbol] := Module[{t = Together[a], n, dd, cn, cd},
  n = Expand[Numerator[t]]; dd = Expand[Denominator[t]];
  cn = Quiet[FactorTermsList[n]]; cd = Quiet[FactorTermsList[dd]];
  n = If[ListQ[cn] && rationalNumberQ[cn[[1]]] && cn[[1]] =!= 0, Expand[n/cn[[1]]], n];
  dd = If[ListQ[cd] && rationalNumberQ[cd[[1]]] && cd[[1]] =!= 0, Expand[dd/cd[[1]]], dd];
  n/dd];

towerData::usage = "towerData[f, x] is the radical tower of f: {bases, ns, syms, rels, rules}, the radicals b_i^(1/n_i) of f ordered innermost first, a symbol s_i for each with the relation s_i^(n_i) - b_i(s_1, ..., s_(i-1)), and the rules that write a power of b_i as a power of s_i; None when f has no radical.";
towerData[f_, x_Symbol] := Module[{pows, bases, ord, syms, ns, rules = {}, rels = {}},
  pows = Cases[{f}, Power[bb_, e_Rational] /; !FreeQ[bb, x], Infinity];
  bases = DeleteDuplicates[{#[[1]], Denominator[#[[2]]]} & /@ pows];
  bases = {#[[1, 1]], LCM @@ #[[All, 2]]} & /@ GatherBy[bases, First];
  If[bases === {}, Return[None, Module]];
  ord = SortBy[bases, Count[#[[1]], Power[_, _Rational], {0, Infinity}] &];
  syms = Table[Unique["Trager`Private`tw"], {Length[ord]}];
  ns = ord[[All, 2]];
  Do[
    With[{b = Expand[ord[[i, 1]] /. rules], n = ns[[i]], sy = syms[[i]]},
      AppendTo[rels, sy^n - b];
      rules = Append[rules, Power[bb_, e_Rational] /; Expand[bb] === b && IntegerQ[e n] :> sy^(e n)]],
    {i, Length[ord]}];
  {ord[[All, 1]], ns, syms, rels, rules}];

towerReduce::usage = "towerReduce[e, td] is the rational expression e (in x and the radicals of the tower td = towerData[f, x]) in the tower's normal form, still in the symbols s_i: the denominator made free of the s_i by inverting it modulo the relations, outermost first (PolynomialExtendedGCD), then the numerator reduced by the triangular relations, so each exponent of s_i is below n_i. $Failed when e holds a radical outside the tower or an inversion fails.";
towerReduce[e_, td_List] := Module[{syms = td[[3]], rels = td[[4]], rules = td[[5]], es, t, num, den, eg},
  es = e;
  Do[es = es //. rules, {Length[syms]}];
  If[!FreeQ[es, Power[_, _Rational]], Return[$Failed, Module]];
  t = Together[es]; num = Expand[Numerator[t]]; den = Expand[Denominator[t]];
  Do[
    If[!FreeQ[den, syms[[k]]],
      eg = Quiet[PolynomialExtendedGCD[den, rels[[k]], syms[[k]]]];
      If[!ListQ[eg] || !FreeQ[eg[[1]], syms[[k]]], Return[$Failed, Module]];
      (* the Bezout identity checked, the coefficients being rational
         functions of x and the lower symbols *)
      If[Together[eg[[2, 1]] den + eg[[2, 2]] rels[[k]] - eg[[1]]] =!= 0 || Together[eg[[1]]] === 0,
        Return[$Failed, Module]];
      num = Expand[num eg[[2, 1]]];
      den = Together[eg[[1]]];
      With[{tt = Together[num/den]}, num = Expand[Numerator[tt]]; den = Expand[Denominator[tt]]]],
    {k, Length[syms], 1, -1}];
  If[!FreeQ[den, Alternatives @@ syms], Return[$Failed, Module]];
  Do[Do[num = Expand[PolynomialRemainder[num, rels[[k]], syms[[k]]]], {k, Length[syms], 1, -1}], {2}];
  num/den];

towerBack::usage = "towerBack[e, td] writes the tower symbols of e back as the radicals of f, each basis monomial over its own denominator.";
towerBack[e_, td_List] := Module[{syms = td[[3]], t, num, den, cr},
  t = Together[e]; num = Expand[Numerator[t]]; den = Denominator[t];
  cr = If[FreeQ[num, Alternatives @@ syms], {{ConstantArray[0, Length[syms]], num}}, CoefficientRules[num, syms]];
  Total[(Together[#[[2]]/den] Times @@ (syms^#[[1]])) & /@ cr] /.
    Thread[syms -> Table[td[[1, i]]^(1/td[[2, i]]), {i, Length[syms]}]]];

towerRadicands::usage = "towerRadicands[f, F, x] rewrites every radical b^e of F whose radicand is not one of f's: when b, reduced in the tower of f (towerReduce), is k^n times a radicand B of f of index n with k > 0 rational, b^e is k^(n e) B^e -- an identity, both sides on the principal branch since arg b = arg B.  On x^4/(1 - x Sqrt[x^2 + 1] Sqrt[1 - x^2 - Sqrt[x^2 + 1]]), whose image was integrated on t = x + Sqrt[1 + x^2], Sqrt[q(t)/t^2] is 2 Sqrt[1 - x^2 - Sqrt[1 + x^2]].";
towerRadicands[f_, F_, x_Symbol] := Module[{td = towerData[f, x], rads, reps, hit},
  If[td === None, Return[F, Module]];
  rads = Transpose[{td[[1]], td[[2]], td[[3]]}];
  reps = DeleteDuplicates[Cases[{F}, Power[bb_, e_Rational] /; !FreeQ[bb, x] && !MemberQ[Expand /@ td[[1]], Expand[bb]], Infinity]];
  reps = Map[Function[pw, Module[{bn = towerReduce[pw[[1]], td]},
      If[bn === $Failed, Nothing,
        (* the ratio bn / B_i, B_i the radicand of rd written in the lower symbols *)
        hit = SelectFirst[Range[Length[rads]], Function[i,
            With[{qq = Together[bn/towerReduce[td[[1, i]], td]]},
              rationalNumberQ[qq] && qq > 0 && Denominator[pw[[2]]] === td[[2, i]] &&
                With[{k = qq^(1/td[[2, i]])}, rationalNumberQ[k]]]], None];
        If[hit === None, Nothing,
          pw -> With[{k = Together[bn/towerReduce[td[[1, hit]], td]]^(1/td[[2, hit]])},
            k^(pw[[2]] td[[2, hit]]) td[[1, hit]]^pw[[2]]]]]]], reps];
  If[reps === {}, F, F /. Dispatch[reps]]];

towerNormalAlgebraic::usage = "towerNormalAlgebraic[f, F, x] is F with its algebraic part (the summands free of Log, ArcTan, ArcTanh and RootSum) and its logarithm arguments written in the normal form of the radical tower of f (towerData, towerReduce): the numerator reduced by the triangular relations, the denominator inverted modulo them, each basis monomial over its own denominator (towerBack); an x-free summand of the algebraic part, an additive constant, is dropped, and a logarithm argument keeps the primitive parts of its numerator and denominator. A part that leaves the tower is left as it is (the caller, presentLogs, verifies the result).";
towerNormalAlgebraic[f_, F0_, x_Symbol] := Module[{td, F = F0, logQ, terms, alg, rest, red, newAlg},
  td = towerData[f, x];
  If[td === None, Return[F, Module]];
  logQ = !FreeQ[#, Log | ArcTan | ArcTanh | RootSum] &;
  terms = presentTerms[F, x];
  alg = Total[Select[terms, !logQ[#] &]];
  rest = Total[Select[terms, logQ]];
  newAlg = alg;
  If[alg =!= 0,
    red = towerReduce[alg, td];
    If[red =!= $Failed,
      (* the constant monomial's x-free part is an additive constant *)
      red = Module[{t = Together[red], n, d, syms = td[[3]], c0},
        n = Expand[Numerator[t]]; d = Denominator[t];
        c0 = Together[(n /. Thread[syms -> 0])/d];
        If[FreeQ[c0, x], Together[red - c0], red]];
      With[{b = towerBack[red, td]}, If[LeafCount[b] < LeafCount[alg], newAlg = b]]]];
  (* logarithm arguments: their tower normal form, primitive *)
  (* a static replacement list (see presentLogsPre: no delayed right-hand
     side inside held RootSum bodies) *)
  rest = With[{reps = DeleteDuplicates[Cases[{rest}, lg : Log[a_] /; !FreeQ[a, x] && FreeQ[a, Slot] :>
        With[{ra = towerReduce[a, td]},
          If[ra === $Failed, Nothing,
            With[{b = rsPrimitive[towerBack[ra, td], None, x]}, If[LeafCount[b] < LeafCount[a], lg -> Log[b], Nothing]]]],
        Infinity]]},
    If[reps === {}, rest, rest /. Dispatch[reps]]];
  newAlg + rest];

presentLogsRaw::usage = "presentLogsRaw[F, gens, x] applies the rewrites of presentLogs to F, in order (algebraic part, RootSum content, combination, logands in the radical alone, logarithms of powers, ArcTanh, half angles, collected arguments, constant terms dropped, ArcTanh orientation), without verification.";
presentLogsRaw[F_, gens_List, x_Symbol] := Module[{e, ts, alg},
  (* the algebraic part collected in the powers of the radicals, as one
     fraction with factored coefficients ((2 x^2 + x + 2) y, not 2 y + x y +
     2 x^2 y): identity 0, collectRadicalArg on the sum of the algebraic terms *)
  ts = presentTerms[F, x];
  alg = Total[Select[ts, FreeQ[#, Log | ArcTan | ArcTanh | RootSum] &]];
  e = Total[Select[ts, !FreeQ[#, Log | ArcTan | ArcTanh | RootSum] &]] + collectAlgebraic[alg, gens, x];
  e = e /. RootSum[q_, Function[b_]] :> rootSumContent[q, b, gens, x];
  e = e /. RootSum[q_, Function[b_]] :> rootSumLogandPower[q, b, gens, x];
  e = combineLogs[e, x, gens];
  e = e /. {r_RootSum :> r, (h : Log | ArcTanh | ArcTan)[a_] /; !FreeQ[a, x] :> h[radicalOnlyArg[a, gens, x]]};
  e = e /. {r_RootSum :> r, c_. Log[u_] /; FreeQ[c, x] && !FreeQ[u, x] :> logPower[c, u, gens, x]};
  e = e /. {r_RootSum :> r, c_. Log[u_] /; FreeQ[c, x] && !FreeQ[u, x] :> arcTanhPair[c, u, gens, x]};
  e = e /. {r_RootSum :> r, (h : ArcTanh | ArcTan)[a_] /; !FreeQ[a, x] :> halfAngle[h, a, gens, x, 3]};
  e = e /. {r_RootSum :> r, (h : Log | ArcTan | ArcTanh)[a_] /; !FreeQ[a, x] :> collectedArg[h, collectArg[a, gens, x]]};
  arcTanhOrient[dropConstantLogTerms[e, x] /. collectedArg[h_, a_] :> h[a], x]];

collectAlgebraic::usage = "collectAlgebraic[a, gens, x] is the algebraic part a of an antiderivative (free of logarithms) written as one fraction collected in the powers of the radical generators gens (collectRadicalArg), or as Together[a] without generators, when that is smaller (LeafCount); else a.";
collectAlgebraic[a_, gens_List, x_Symbol] := Module[{gs = Select[gens, !FreeQ[a, Power[#[[1]], _Rational]] &]},
  If[FreeQ[a, x], Return[a]];
  First[SortBy[{If[gs === {}, Together[a], collectRadicalArg[a, gs, x]], a}, LeafCount]]];

presentAtoms::usage = "presentAtoms[e, gens, x] is {e', rel, back}: e with every radical of x (gens, {{b, n}}) and every radical of a rational constant replaced by a power of a fresh symbol y, rel the list {{y, n, b}} of their relations y^n = b, back the substitution back.";
presentAtoms[e_, gens_List, x_Symbol] := Module[{cs, all, ys, toY},
  cs = DeleteDuplicates[Cases[e, Power[c_, p_Rational] /; (Head[c] === Integer || Head[c] === Rational) :> {c, Denominator[p]}, {0, Infinity}]];
  cs = {#[[1]], LCM @@ (Last /@ Cases[cs, {#[[1]], _}])} & /@ DeleteDuplicatesBy[cs, First];
  all = Join[gens, cs];
  ys = Table[Unique["pa"], {Length[all]}];
  toY = Flatten[MapThread[With[{b = #1[[1]], n = #1[[2]], y = #2},
      {Power[b, p_Rational] /; IntegerQ[p n] :> y^(p n)}] &, {all, ys}]];
  {e /. toY, MapThread[{#2, #1[[2]], #1[[1]]} &, {all, ys}], MapThread[#2 -> #1[[1]]^(1/#1[[2]]) &, {all, ys}]}];

presentReduce::usage = "presentReduce[p, rel] is the polynomial p reduced modulo the relations rel ({{y, n, b}}: y^n = b).";
presentReduce[p_, rel_List] := Fold[reduceYDegree[#1, #2[[1]], #2[[2]], #2[[3]]] &, Expand[p], rel];

rootSumContent::usage = "rootSumContent[q, body, gens, x] is RootSum[q, Function[body]] with, in each term c Log[a] of the body (c free of x), the factors of numerator and denominator of a that are free of the root taken out of the family: RootSum[q, c Log[a/h]] + RootSum[q, c] Log[h] (identity 1 of presentLogs).";
rootSumContent[q_, body_, gens_List, x_Symbol] := Module[{s = Unique["s"], b, terms, out = 0, fam = 0},
  b = Expand[slotSubstitute[body, s]];
  terms = If[Head[b] === Plus, List @@ b, {b}];
  Do[
    Module[{lg = Cases[{rsTerm}, Log[_], {2}], c, a, at, rel, back, num, den, hn, hd, w, tr},
      If[Length[lg] =!= 1, fam += rsTerm; Continue[]];
      c = Together[rsTerm/lg[[1]]];
      If[!FreeQ[c, x], fam += rsTerm; Continue[]];
      a = lg[[1, 1]];
      {at, rel, back} = presentAtoms[a, gens, x];
      at = Together[at]; num = Expand[Numerator[at]]; den = Expand[Denominator[at]];
      hn = rootContent[num, s]; hd = rootContent[den, s];
      w = Together[(num/hn)/(den/hd)] /. back;
      tr = Together[RootSum[q, Function[Evaluate[c /. s -> Slot[1]]]]];
      fam += c Log[w];
      With[{h = Together[hn/hd]}, If[tr =!= 0 && !FreeQ[h, x], out += tr Log[h /. back]]]],
    {rsTerm, terms}];
  With[{fb = fam /. s -> Slot[1]}, RootSum[q, Function[fb]]] + out];

rootSumLogandPower::usage = "rootSumLogandPower[q, body, gens, x] is RootSum[q, Function[body]] with each term c Log[L] of the body (c free of x, L a polynomial in one radical y of x, y^m = G, over a denominator free of y) whose logand is u (y + A)^k exactly -- modulo y^m = G and modulo q at the root -- written k c Log[y + A] + c Log[u]: k = m when L has degree m - 1 in y (m >= 3: A and u from the two leading coefficients, (y + A)^m reduced by the curve), or k = deg L for a plain power. A c Log[u] with u free of the root leaves the family as RootSum[q, c] Log[u], 0 when that trace is 0 (the content of the generator of N Delta, chapter 15). Log[u M^k] - k Log[M] - Log[u] is constant where it is defined; the RootSum is unchanged when no logand is such a power.";
rootSumLogandPower[q_, body_, gens_List, x_Symbol] := Module[{s = Unique["s"], qp, b, terms, fam = 0, out = 0, changed = False},
  qp = Expand[Numerator[Together[q[s]]]];
  If[!PolynomialQ[qp, s] || !FreeQ[qp, x] || Exponent[qp, s] < 2, Return[RootSum[q, Function[body]], Module]];
  b = Expand[slotSubstitute[body, s]];
  terms = If[Head[b] === Plus, List @@ b, {b}];
  Do[With[{r = Quiet[logandPowerTerm[t, s, qp, gens, x]]},
      If[!ListQ[r], fam += t,
        changed = True; fam += r[[1]];
        With[{tr = If[r[[3]] === 0, 0, Together[RootSum[q, Function[Evaluate[r[[3]] /. s -> Slot[1]]]]]]},
          If[tr =!= 0, out += tr r[[2]]]]]],
    {t, terms}];
  If[!changed, Return[RootSum[q, Function[body]], Module]];
  With[{fb = fam /. s -> Slot[1]}, If[fb === 0, 0, RootSum[q, Function[fb]]]] + out];

logandPowerTerm::usage = "logandPowerTerm[t, s, qp, gens, x] is {family part, L0, c0} for the term t = c Log[L] of a RootSum body in the root s of qp (rootSumLogandPower): the family part k c Log[y + A] (+ c Log[u] when u depends on s) and c0 Log[L0] the part to be summed as a trace (c0 = 0 for none); None when L is not such a power.";
logandPowerTerm[t_, s_Symbol, qp_, gens_List, x_Symbol] := Module[
  {lg = Cases[{t}, Log[_], {2}], c, at, rel, back, xr, y, m, G, num, den, cl, dd, ks, red, try},
  If[Length[lg] =!= 1, Return[None, Module]];
  c = Together[t/lg[[1]]];
  If[!FreeQ[c, x], Return[None, Module]];
  {at, rel, back} = presentAtoms[lg[[1, 1]], gens, x];
  xr = Select[rel, !FreeQ[#[[3]], x] &];
  If[Length[xr] =!= 1, Return[None, Module]];
  {y, m, G} = xr[[1]];
  at = Together[at]; den = Denominator[at];
  If[!FreeQ[den, y], Return[None, Module]];
  num = presentReduce[Expand[Numerator[at]], rel];
  If[!PolynomialQ[num, y], Return[None, Module]];
  dd = Exponent[num, y];
  cl = CoefficientList[num, y];
  (* the remainder of a polynomial in y and s by the curve, the constant  *)
  (* radicals and q: exact zero test of the candidate                     *)
  red[e_] := Expand[PolynomialRemainder[presentReduce[Expand[e], rel], qp, s]];
  try[k_, mod_] := Module[{A, u, A0, u0, d},
    If[mod,
      A = Together[2 cl[[m - 1]]/((m - 1) cl[[m]])]; u = Together[cl[[m]]/(m A)],
      u = Together[cl[[k + 1]]]; A = Together[cl[[k]]/(k u)]];
    {A0, u0} = rootSumPolyMod[#, qp, s] & /@ {A, u};
    If[!FreeQ[{A0, u0}, None] || u0 === 0 || FreeQ[A0, x], Return[None, Module]];
    d = Numerator[Together[num - u0 (y + A0)^k]];
    If[red[d] =!= 0, Return[None, Module]];
    (* the spelling of A of least degree in the root (then size): x/(2 s)  *)
    (* and not -384 x s^7, whose explicit roots are seven times larger     *)
    A = First[SortBy[{A, A0}, {Max[Exponent[Numerator[Together[#]], s], Exponent[Denominator[Together[#]], s]] &, LeafCount}]];
    If[FreeQ[u0, s],
      {k c Log[(y + A) /. back], Together[u0/den] /. back, c},
      {k c Log[(y + A) /. back] + c Log[Together[u0/den] /. back], 0, 0}]];
  ks = Join[If[m >= 3 && dd === m - 1, {{m, True}}, {}], If[2 <= dd < m, {{dd, False}}, {}]];
  Do[With[{r = try @@ kk}, If[ListQ[r], Return[r, Module]]], {kk, ks}];
  None];

rootContent::usage = "rootContent[p, s] is the content of the polynomial p as a polynomial in s: the gcd of its coefficients, a polynomial in the other variables.";
rootContent[p_, s_Symbol] := With[{cl = DeleteCases[CoefficientList[p, s], 0]},
  If[cl === {}, 1, If[Length[cl] === 1, cl[[1]], PolynomialGCD @@ cl]]];

combineLogs::usage = "combineLogs[e, x] merges the summands of e (also inside a constant multiple of a sum) by identity 2 of presentLogs: logarithms whose coefficients are rational multiples of one another, c r_i Log[u_i], become (c/L) Log[Prod f^E_f] over the squarefree factors f of the numerators and denominators of the u_i (radicals as symbols, common factors cancelled, L the common denominator of the r_i); ArcTan (ArcTanh) terms whose coefficients agree up to sign become one ArcTan (ArcTanh) by the addition formula. A group is replaced only when the result is smaller (LeafCount); each group has one second of CPU time.";
combineLogs[e_, x_Symbol] := combineLogs[e, x, {}];
combineLogs[e_, x_Symbol, gens_List] := Module[{ts = presentTerms[e, x], logQ, arcQ, lg, arcs, rest, groups},
  logQ = MatchQ[#, c_. Log[u_] /; FreeQ[c, x] && !FreeQ[u, x]] &;
  arcQ = MatchQ[#, c_. (ArcTan | ArcTanh)[u_] /; FreeQ[c, x] && !FreeQ[u, x]] &;
  lg = Cases[ts, c_. Log[u_] /; FreeQ[c, x] && !FreeQ[u, x] :> {c, u}];
  arcs = Cases[ts, c_. (h : ArcTan | ArcTanh)[u_] /; FreeQ[c, x] && !FreeQ[u, x] :> {c, h, u}];
  (* ArcTan and ArcTanh are odd: each argument up to sign, equal ones summed *)
  arcs = arcCanonical /@ arcs;
  arcs = DeleteCases[{Together[Total[#[[All, 1]]]], #[[1, 2]], #[[1, 3]]} & /@ GatherBy[arcs, Rest], {0, __}];
  (* coefficients in a small integer ratio (2 k ArcTan[a] beside k ArcTan[b]):
     n k h[a] is written as |n| terms +-k h[a], so the addition formula below
     merges them too (tragerOption["ArcIntegerMultiples"]) *)
  If[TrueQ[tragerOption["ArcIntegerMultiples"]] && !TrueQ[tragerFactoredMode] && Length[arcs] >= 2,
    arcs = Join @@ Function[hGroup, With[{k0 = First[SortBy[hGroup[[All, 1]], LeafCount[#] &]]},
        Join @@ (With[{n = Together[#[[1]]/k0]},
            If[IntegerQ[n] && 2 <= Abs[n] <= 3, ConstantArray[{Sign[n] k0, #[[2]], #[[3]]}, Abs[n]], {#}]] & /@ hGroup)]] /@
      GatherBy[arcs, #[[2]] &]];
  rest = Total[Select[ts, !logQ[#] && !arcQ[#] &]];
  groups = ratioGroups[lg];
  (* factored logands (FactoredLogands.m): only coefficients equal up to sign
     are merged -- the conjugate pairs of one factor; factors whose exponents
     are rational multiples of each other stay apart, as the factorisation
     needs for machine evaluation *)
  If[TrueQ[tragerFactoredMode],
    groups = Join @@ (Function[g, GatherBy[g, Function[p, Abs[Together[p[[1]]/g[[1, 1]]]]]]] /@ groups)];
  rest +
    Total[Function[lgGroup, If[Length[lgGroup] === 1, lgGroup[[1, 1]] Log[lgGroup[[1, 2]]],
      With[{old = Total[#[[1]] Log[#[[2]]] & /@ lgGroup], k = lgGroup[[1, 1]]},
        (* coefficients equal up to sign: the quotient by polynomial arithmetic
           first (fast, and the common reference poles cancel); the squarefree
           factor merge, bounded, for rational ratios *)
        First[SortBy[DeleteCases[{old,
          Sequence @@ If[AllTrue[lgGroup, MemberQ[{1, -1}, Together[#[[1]]/k]] &],
            Quiet[Internal`CPUTimeConstrained[
              With[{q = togetherAtoms[Times @@ (If[Together[#[[1]]/k] === 1, #[[2]], 1/#[[2]]] & /@ lgGroup)]},
                (* the quotient of a conjugate pair is larger than its two
                   logarithms until it is written as one ArcTanh *)
                {k Log[q], arcTanhPair[k, q, gens, x]}], 2, {$Failed}]],
            {$Failed}],
          Quiet[Internal`CPUTimeConstrained[mergeLogGroup[lgGroup], 1, $Failed]]}, $Failed], LeafCount]]]]] /@ groups] +
    Total[Function[arcGroup, If[Length[arcGroup] === 1, arcGroup[[1, 1]] arcGroup[[1, 2]][arcGroup[[1, 3]]],
      With[{old = Total[#[[1]] #[[2]][#[[3]]] & /@ arcGroup]},
        Quiet[Internal`CPUTimeConstrained[
          With[{new = mergeArcGroup[arcGroup]}, If[LeafCount[new] < LeafCount[old], new, old]], 1, old]]]]] /@
      Join @@ (GatherBy[#, First[Sort[{#[[1]], -#[[1]]}]] &] & /@ GatherBy[arcs, #[[2]] &])]];

arcCanonical::usage = "arcCanonical[{c, h, a}] is {c, h, a} or {-c, h, -a} (h ArcTan or ArcTanh, both odd), whichever has the argument that orders first among a and -a (radicals as symbols, Together).";
arcCanonical[{c_, h_, a_}] := Module[{at = togetherAtoms[a], na},
  na = togetherAtoms[-a];
  If[First[Sort[{at, na}]] === at, {c, h, at}, {-c, h, na}]];

ratioGroups::usage = "ratioGroups[lg] groups the pairs {c, u} by the class of c under rational multiples: {{c1, u1}, {c2, u2}, ...} with every c_i/c_1 rational.";
ratioGroups[lg_List] := Module[{groups = {}, pos},
  Do[
    pos = SelectFirst[Range[Length[groups]], rationalNumberQ[Together[lgTerm[[1]]/groups[[#, 1, 1]]]] &, 0];
    If[pos === 0, AppendTo[groups, {lgTerm}], groups[[pos]] = Append[groups[[pos]], lgTerm]],
    {lgTerm, lg}];
  groups];

mergeLogGroup::usage = "mergeLogGroup[g] is the single logarithm (c/L) Log[Prod f^E_f] of a ratio group g = {{c r_i, u_i}} (ratioGroups): every radical a symbol, the squarefree factors f of the numerators and denominators of the u_i normalised (primitive, canonical sign) and their exponents L r_i e summed, so common factors cancel without expanding the product.";
mergeLogGroup[g_List] := Module[{k = g[[1, 1]], rs, L, atoms, rules, back, ex = <||>, add},
  rs = Together[#[[1]]/k] & /@ g;
  L = LCM @@ (Denominator /@ rs);
  atoms = DeleteDuplicates[Cases[g[[All, 2]], Power[_, _Rational], {0, Infinity}]];
  rules = Thread[atoms -> Table[Unique["lm"], {Length[atoms]}]];
  back = Reverse /@ rules;
  add[p_, e_] := Do[
    If[!NumberQ[fe[[1]]],
      With[{f = logFactorNormal[fe[[1]]]}, ex[f] = Lookup[ex, f, 0] + e fe[[2]]]],
    {fe, FactorSquareFreeList[p]}];
  Do[With[{t = Together[g[[i, 2]] /. rules], e = L rs[[i]]},
      add[Numerator[t], e]; add[Denominator[t], -e]],
    {i, Length[g]}];
  (k/L) Log[(Times @@ KeyValueMap[#1^#2 &, ex]) /. back]];

logFactorNormal::usage = "logFactorNormal[f] is the polynomial f divided by its numeric content, with the sign that orders first among f and -f: a canonical representative up to a constant factor, which a logarithm ignores.";
logFactorNormal[f_] := Module[{c = Quiet[FactorTermsList[Expand[f]]], g},
  g = If[ListQ[c] && Length[c] >= 1 && NumberQ[c[[1]]] && c[[1]] =!= 0, Expand[f/c[[1]]], Expand[f]];
  First[Sort[{g, Expand[-g]}]]];

mergeArcGroup::usage = "mergeArcGroup[g] is the single k h[T] of a group g = {{s_i k, h, a_i}} (h ArcTan or ArcTanh, s_i = +-1): T by the addition formula, tan(A + B) = (tan A + tan B)/(1 - tan A tan B), tanh(A + B) = (tanh A + tanh B)/(1 + tanh A tanh B), radicals as symbols.";
mergeArcGroup[g_List] := Module[{k = g[[1, 1]], h = g[[1, 2]], atoms, rules, back, T},
  atoms = DeleteDuplicates[Cases[g[[All, 3]], Power[_, _Rational], {0, Infinity}]];
  rules = Thread[atoms -> Table[Unique["la"], {Length[atoms]}]];
  back = Reverse /@ rules;
  T = Fold[Function[{arcAcc, arcNext}, Together[(arcAcc + arcNext)/(1 + If[h === ArcTan, -1, 1] arcAcc arcNext)]], 0,
    (Together[#[[1]]/k] (#[[3]] /. rules)) & /@ g];
  If[T === 0, 0, k h[T /. back]]];

presentTerms::usage = "presentTerms[e, x] is the list of summands of e, a constant multiple of a sum distributed over it.";
presentTerms[e_, x_Symbol] := Which[
  Head[e] === Plus, Join @@ (presentTerms[#, x] & /@ List @@ e),
  Head[e] === Times && Count[List @@ e, _Plus] === 1 && FreeQ[Select[List @@ e, Head[#] =!= Plus &], x],
    With[{c = Times @@ Select[List @@ e, Head[#] =!= Plus &]},
      (c #) & /@ presentTerms[First[Cases[List @@ e, _Plus]], x]],
  True, {e}];

arcTanhPair::usage = "arcTanhPair[c, u, gens, x] is 2 c ArcTanh[r B/A] when u = lambda (A + r B)/(A - r B) with r a square root (of a rational constant or a radical of x of index 2), A and B free of r and lambda free of x (identity 3 of presentLogs); otherwise c Log[u].";
arcTanhPair[c_, u_, gens_List, x_Symbol] := Module[{at, rel, back, num, den, res = None},
  {at, rel, back} = presentAtoms[u, gens, x];
  at = Together[at];
  num = presentReduce[Numerator[at], rel]; den = presentReduce[Denominator[at], rel];
  Do[With[{r = rr[[1]]},
      Module[{a1 = Coefficient[num, r, 0], b1 = Coefficient[num, r, 1], a2 = Coefficient[den, r, 0],
               b2 = Coefficient[den, r, 1], lam},
        If[b1 =!= 0 && a1 =!= 0 && Together[a2 b1 + a1 b2] === 0,
          lam = Together[a2/a1];
          If[FreeQ[lam, x] && FreeQ[lam, Alternatives @@ (First /@ rel)],
            res = 2 c ArcTanh[Together[r b1/a1] /. back]; Break[]]]]],
    {rr, Select[rel, #[[2]] === 2 &]}];
  (* otherwise Log[N/D] = 2 ArcTanh[(N - D)/(N + D)] + const for any N, D:
     kept only when smaller ((y - 1)/(y + 1) gives -2 ArcTanh[1/y]) *)
  If[res === None && FreeQ[c, Complex],
    With[{n0 = Numerator[at], d0 = Denominator[at]},
      If[!FreeQ[n0, Alternatives @@ Join[{x}, First /@ rel]] && !FreeQ[d0, Alternatives @@ Join[{x}, First /@ rel]],
        (* N + D = 0 modulo the relations (u = -1, a constant on the curve)
           has no ArcTanh form: ArcTanh[ComplexInfinity] was emitted for
           (3 x - 3 (1 + x^3)^(1/3))/(2 (1 + x^3)^(2/3)) under TragerKauers
           (R4-E04).  Likewise a reduced N - D = 0 (u = 1) *)
        With[{sp = Together[presentReduce[n0 + d0, rel]], sm = Together[presentReduce[n0 - d0, rel]]},
          If[sp =!= 0 && sm =!= 0,
            With[{t = Together[sm/sp] /. back},
              If[t =!= 0 && FreeQ[t, ComplexInfinity | Indeterminate | DirectedInfinity] &&
                 LeafCount[2 c ArcTanh[t]] < LeafCount[c Log[u]], res = 2 c ArcTanh[t]]]]]]]];
  If[res === None, c Log[u], res]];

arcTanhOrient::usage = "arcTanhOrient[e, x] replaces every ArcTanh[t] of e by ArcTanh[1/t] (the same derivative: the two differ by a constant on each interval) when |t| > 1 on every interval of the real line where t is real (arcTanhOrientation), so that the presentation is real-valued where the integrand is: ArcTanh[(x^4 + 1)^(1/4)] becomes ArcTanh[(x^4 + 1)^(-1/4)]. An ArcTanh[t] with |t| < 1 on one interval and |t| > 1 on another is left to realArcTanhForm, the last presentation pass (a logarithm written earlier would be split again by the passes after this one).";
arcTanhOrient[e_, x_Symbol] := e /. ArcTanh[atArg_] /; !FreeQ[atArg, x] :>
  If[arcTanhReciprocalQ[atArg, x], ArcTanh[Together[1/atArg]], ArcTanh[atArg]];

arcTanhReciprocalQ::usage = "arcTanhReciprocalQ[t, x] is True when ArcTanh[1/t] is the spelling to keep before the last pass: arcTanhOrientation[t, x] is \"Reciprocal\", or \"Log\" (no spelling real everywhere, realArcTanhForm decides at the end) and |t| > 1 at most of 13 sample points, the spelling the later passes were written for (canonicalLogands keeps 2 Sqrt[2] ArcTanh[Sqrt[2] x/Sqrt[1 + x^3]] for Schultz's E05, and falls back to a logarithm from the other).";
arcTanhReciprocalQ[t_, x_Symbol] := Switch[arcTanhOrientation[t, x],
  "Reciprocal", True,
  "Log", With[{vals = Select[Quiet[N[t /. x -> N[#]]] & /@ ({-7, -3, -2, -1, -1/2, -1/5, 1/7, 1/3, 1/2, 1, 2, 3, 7} + 1/193),
                      NumberQ[#] && Abs[Im[#]] < 10^-12 &]},
    Length[vals] > 0 && 2 Count[vals, v_ /; Abs[Re[v]] > 1] > Length[vals]],
  _, False];

realArcTanhForm::usage = "realArcTanhForm[f, F, x] is the antiderivative F with every ArcTanh[t] oriented on the intervals where both t and f are real (arcTanhOrientation[t, x, f]): ArcTanh[1/t] when |t| > 1 on all of them; when no orientation makes it real on all of them (\"Log\": |t| < 1 on one, |t| > 1 on another), ArcTanh[2 t/(1 + t^2)]/2 (arcTanhRealForm), real wherever t is, with the same derivative; kept when it verifies (antiderivativeQ), else F. Nothing while $realArcTanhHold is True (an integration in a substituted variable). The last pass of presentable: 1/(x Sqrt[x^5 + 1]) gives -ArcTanh[2 Sqrt[1 + x^5]/(2 + x^5)]/5, where -2/5 ArcTanh[1/Sqrt[1 + x^5]] was complex on (-1, 0).";
(* $realArcTanhHold: True inside an integration in a substituted variable    *)
(* (u = x^k), whose real line is not the user's: 1/(x (x^4 + 1)^(1/4)) in    *)
(* u = x^4 has ArcTanh[1/(1 + u)^(1/4)], mixed on (-1, 0), which u = x^4      *)
(* never reaches.  The caller applies the pass in x after the substitution.  *)
$realArcTanhHold = False;
realArcTanhForm[f_, F_, x_Symbol] := Module[{G, reps},
  If[TrueQ[$realArcTanhHold] || FreeQ[F, ArcTanh] || !FreeQ[f, Complex], Return[F, Module]];
  (* the ArcTanh that change, replaced alone: F rebuilt by a rule that changes
     nothing is re-evaluated, and a sum c (Log[a] - Log[b]) comes back expanded *)
  reps = DeleteCases[Function[a, a -> Switch[arcTanhOrientation[a[[1]], x, f],
        "Log", arcTanhRealForm[a[[1]], x],
        (* |t| > 1 wherever f is real (t alone was mixed) *)
        "Reciprocal", ArcTanh[Together[1/a[[1]]]],
        _, a]] /@ DeleteDuplicates[Cases[F, ArcTanh[t_] /; !FreeQ[t, x], {0, Infinity}]], r_ /; r[[1]] === r[[2]]];
  If[reps === {}, Return[F, Module]];
  G = F /. reps;
  If[TrueQ[Quiet[Internal`CPUTimeConstrained[antiderivativeQ[f, G, x], 4 tragerOption["RealFormTime"], False]]], G, F]];

(* The orientation of ArcTanh (SI II, Lemma ch15:lem:orient, T9).  For real t *)
(* with |t| != 1, ArcTanh[1/t] - ArcTanh[t] = +-I Pi/2, so the two spellings  *)
(* have one derivative and at most one of them is real at a point.  On an     *)
(* interval where t is real and continuous and 1 - t^2 has no zero, |t| - 1   *)
(* has one sign: one sample decides the interval.  The intervals are cut at   *)
(* the exact critical points of t -- the real zeros of the norms of D - N and *)
(* D + N (t = N/D, so 1 - t^2 = 0) and the real roots of the radicands (where *)
(* t stops being real) -- so the rule is exact up to the sign test at one    *)
(* interior point per interval.  When the intervals disagree no single       *)
(* ArcTanh is real on all of them, and the doubled argument is used:         *)
(* ArcTanh[2 t/(1 + t^2)]/2 is real wherever t is (|t| != 1), and has the    *)
(* derivative t'/(1 - t^2) (realArcTanhForm).  1/(x Sqrt[x^5 + 1]) had        *)
(* -2/5 ArcTanh[1/Sqrt[1 + x^5]], -0.967 + 0.628 I at x = -1/2 (the 13-point *)
(* majority vote it replaces saw mostly x > 0).                               *)
(* A sample of 41 points is the fallback when the critical points cannot be  *)
(* computed (a nested radical) within arcTanhOrientTime[] CPU seconds.       *)
arcTanhOrientTime::usage = "arcTanhOrientTime[] is the CPU time (seconds) for the exact critical points of one ArcTanh argument (arcTanhOrientation); past it the sample vote decides.";
arcTanhOrientTime[] := 1;

(* ---- removable 0/0 in an argument (SI II ch15, the realform example) ---- *)
(* An argument N/D of ArcTan, ArcTanh or Log, with N and D polynomials in x   *)
(* and the radicals, can vanish to 0/0 at a real point where it has a finite   *)
(* limit: the presented answer is then undefined at a point of its real       *)
(* domain.  (3 - x^2)/((1 - x^2)(x^4 - 6 x^2 + 1)^(1/4)) gave                   *)
(* ArcTan[w^3 (1 + x^2 - w^2)/(2 x w^4)] (w the radical) + ..., Indeterminate *)
(* at x = 0 inside |x| < Sqrt[2] - 1.  The zero of the denominator is a zero  *)
(* of its norm; multiplying N and D by the conjugate cofactor of N (or of D)  *)
(* makes that one free of the radicals, and the factor of x common to it and  *)
(* the other then cancels: 4 x/(w (1 + x^2 + w^2)), the same function, 0 at   *)
(* x = 0.  removableForm takes the smaller of the two respellings that has no *)
(* such point (removablePoints) and keeps the argument when neither has.     *)
removableForm::usage = "removableForm[f, F, x] is the antiderivative F with every argument of ArcTan, ArcTanh and Log that is 0/0 at a real point where f is real on both sides (removablePoints) respelled as the same function without that point (removableArg: numerator or denominator made free of the radicals by its conjugate cofactor, the common factor cancelled); kept when it verifies (antiderivativeQ), else F.";
removableForm[f_, F_, x_Symbol] := Module[{G, reps},
  If[FreeQ[F, ArcTan | ArcTanh | Log] || !FreeQ[f, Complex] || tragerParamsOf[f, x] =!= {}, Return[F, Module]];
  (* only the arguments that change (a rule that changes nothing would still
     rebuild F, and the evaluator expands c (Log[a] - Log[b])) *)
  reps = DeleteCases[Function[e, e -> Head[e][Quiet[Internal`CPUTimeConstrained[removableArg[f, e[[1]], x], tragerOption["RealFormTime"], e[[1]]]]]] /@
    DeleteDuplicates[Cases[F, (ArcTan | ArcTanh | Log)[a_] /; !FreeQ[a, x] && !FreeQ[a, Power[_, _Rational]], {0, Infinity}]], r_ /; r[[1]] === r[[2]]];
  If[reps === {}, Return[F, Module]];
  G = F /. reps;
  If[TrueQ[Quiet[Internal`CPUTimeConstrained[antiderivativeQ[f, G, x], 4 tragerOption["RealFormTime"], False]]], G, F]];

removableArg::usage = "removableArg[f, a, x] is the argument a respelled without a removable 0/0 at a real point where f is real (see removableForm), or a when it has none or no respelling removes it.";
removableArg[f_, a_, x_Symbol] := Module[{at, rel, back, xrel, tt, n0, d0, cands},
  {at, rel, back} = presentAtoms[a, radicalGenerators[a, x], x];
  xrel = Select[rel, !FreeQ[#[[3]], x] &];
  If[xrel === {}, Return[a, Module]];
  tt = Together[at]; n0 = Expand[Numerator[tt]]; d0 = Expand[Denominator[tt]];
  If[removablePoints[f, n0, d0, rel, back, x] === {}, Return[a, Module]];
  (* the respellings: N's cofactor (numerator free of the radicals), D's *)
  cands = DeleteCases[{
      With[{iv = relInverse[n0, rel]}, If[iv === $Failed, $Failed,
        {iv[[2]], presentReduce[Expand[d0 iv[[1]]], rel]}]],
      With[{iv = relInverse[d0, rel]}, If[iv === $Failed, $Failed,
        {presentReduce[Expand[n0 iv[[1]]], rel], iv[[2]]}]]}, $Failed];
  (* each over its common factor, then those without a 0/0 point *)
  cands = Function[nd, With[{q = Together[nd[[1]]/nd[[2]]]},
      {Expand[Numerator[q]], Expand[Denominator[q]]}]] /@ cands;
  cands = Select[cands, removablePoints[f, #[[1]], #[[2]], rel, back, x] === {} &];
  If[cands === {}, a,
    First[SortBy[collectRadicalArg[(#[[1]]/#[[2]]) /. back, radicalGenerators[a, x], x] & /@ cands, LeafCount]]]];

relInverse::usage = "relInverse[p, rel] is {s, q} with s p = q modulo the relations rel ({{y, n, b}}: y^n = b) and q free of every y (q p^-1 = s: the conjugate cofactor of p over its norm), from PolynomialExtendedGCD one relation at a time, outermost first; $Failed when an inversion fails.";
relInverse[p_, rel_List] := Module[{s = 1, q = Expand[p], ys = First /@ rel, eg},
  If[!FreeQ[Last /@ rel, Alternatives @@ ys], Return[$Failed, Module]];
  Do[With[{y = r[[1]], m = Numerator[Together[r[[1]]^r[[2]] - r[[3]]]]},
      If[!FreeQ[q, y],
        eg = Quiet[PolynomialExtendedGCD[q, m, y]];
        If[!ListQ[eg] || !FreeQ[eg[[1]], y] || Together[eg[[1]]] === 0, Return[$Failed, Module]];
        (* s p = g; g's denominator moved into s *)
        With[{g = Together[eg[[1]]]}, s = s eg[[2, 1]] Denominator[g]; q = Expand[Numerator[g]]]]],
    {r, Reverse[rel]}];
  If[!FreeQ[q, Alternatives @@ ys], $Failed, {s, q}]];

removablePoints::usage = "removablePoints[f, n, d, rel, back, x] is the list of the real points where the argument n/d (polynomials in x and the symbols of rel, written back by back) is 0/0 and f is real on both sides: the real roots of the norm of d (resultants with the relations) at which n and d both vanish numerically.";
removablePoints[f_, n_, d_, rel_List, back_List, x_Symbol] := Module[{xrel, cb, nd, rs, nn, dn},
  xrel = Select[rel, !FreeQ[#[[3]], x] &];
  cb = Select[back, FreeQ[#[[2]], x] &];
  nd = Fold[Function[{q, r}, If[FreeQ[q, r[[1]]], q, Resultant[q, Numerator[Together[r[[1]]^r[[2]] - r[[3]]]], r[[1]]]]],
    Expand[d], Reverse[xrel]] /. cb;
  rs = If[FreeQ[nd, x] || !PolynomialQ[nd, x], {}, arcTanhRealRoots[Expand[nd], x]];
  nn = N[n /. back]; dn = N[d /. back];
  Select[rs, Function[r, With[{h = 10^-4 (1 + Abs[r])},
      With[{vn = Quiet[nn /. x -> r], vd = Quiet[dn /. x -> r], sc = Quiet[Abs[nn /. x -> r + h]] + Quiet[Abs[dn /. x -> r + h]]},
        NumberQ[vn] && NumberQ[vd] && NumberQ[sc] && Abs[vd] < 10^-7 (1 + sc) && Abs[vn] < 10^-7 (1 + sc) &&
        AllTrue[{r - h, r + h}, With[{v = Quiet[N[f /. x -> #]]}, NumberQ[v] && Abs[Im[v]] <= 10^-9 (1 + Abs[v])] &] &&
        (* f finite at r: at a pole of f (Euler's 1/((1 + x) (2 x^2 - 1)^(1/4)) at
           x = -1) the 0/0 is a logarithmic singularity, no point of the domain *)
        With[{a1 = Quiet[Abs[N[f /. x -> r + h]]], a2 = Quiet[Abs[N[f /. x -> r + 10 h]]]},
          NumberQ[a1] && NumberQ[a2] && a1 <= 3 a2 + 1]]]]]];

arcTanhRealForm::usage = "arcTanhRealForm[t, x] is ArcTanh[2 t/(1 + t^2)]/2 for t = N/D, its argument 2 N D/(D^2 + N^2) reduced modulo the radicals' relations: ArcTanh[t] up to a constant on each interval where t is real and |t| != 1 (tanh 2a = 2 tanh a/(1 + tanh^2 a)), and real wherever t is, since |2 t/(1 + t^2)| < 1 for real t with |t| != 1. A single ArcTanh, so the logarithm passes after it (canonicalLogands) leave it whole, where Log[((1 + t)/(1 - t))^2]/4 was split into Log[A] and Log[-B^2], complex by a constant.";
arcTanhRealForm[t_, x_Symbol] := Module[{at, rel, back, tt, n0, d0, q},
  {at, rel, back} = presentAtoms[t, radicalGenerators[t, x], x];
  tt = Together[at]; n0 = Numerator[tt]; d0 = Denominator[tt];
  q = Together[presentReduce[Expand[2 n0 d0], rel]/presentReduce[Expand[d0^2 + n0^2], rel]] /. back;
  ArcTanh[collectRadicalArg[q, radicalGenerators[q, x], x]]/2];

arcTanhOrientation::usage = "arcTanhOrientation[t, x] is \"Direct\" when |t| < 1 on every interval of the real line where t is real (or t is real nowhere it was tested), \"Reciprocal\" when |t| > 1 on every such interval, \"Log\" when both occur. The intervals are cut at arcTanhCriticalPoints[t, x] and each is decided at one interior point; when the critical points cannot be computed (a nested radical) or take longer than arcTanhOrientTime[], a sample of 41 points decides the same way.";
(* Not memoised: a memo keyed on {t, x} kept the integration variable of a  *)
(* substitution (ParallelMixedTower's u = E^x, a Unique symbol) alive, so    *)
(* every call interned one more symbol.                                     *)
arcTanhOrientation[t_, x_Symbol] := arcTanhOrientation[t, x, None];
(* with f: only the intervals where f is real count (an ArcTanh need not be  *)
(* real where the integrand is not: x Log[x] Sqrt[1 + x] is real on x > 0     *)
(* alone, where |Sqrt[1 + x]| > 1)                                            *)
arcTanhOrientation[t_, x_Symbol, f_] := Module[{cp, samples, cls, r, fReal},
  fReal[p_] := f === None || With[{v = Quiet[N[f /. x -> p]]},
    !NumericQ[v] || (NumberQ[v] && Abs[Im[v]] <= 10^-10 (1 + Abs[v]))];
  cp = If[FreeQ[t, Root], Quiet[Internal`CPUTimeConstrained[arcTanhCriticalPoints[t, x], arcTanhOrientTime[], $Failed]], $Failed];
  r = If[ListQ[cp] && VectorQ[cp, NumberQ],
    (* one point inside each interval, and one beyond each end *)
    samples = If[cp === {}, {1/193},
      Join[{cp[[1]] - 1 - Abs[cp[[1]]]}, (0.4627 #[[1]] + 0.5373 #[[2]]) & /@ Partition[cp, 2, 1], {cp[[-1]] + 1 + Abs[cp[[-1]]]}]];
    cls = DeleteDuplicates[Select[arcTanhSide[t, x, #] & /@ Select[samples, fReal], # =!= None &]];
    Which[cls === {1}, "Reciprocal", Length[cls] === 2, "Log", True, "Direct"],
    (* the fallback (nested radicals, or past the budget): a fixed sample of 41
       points.  Two real samples on either side of |t| = 1 prove that no
       orientation is real at both; one class only is a guess from the sample *)
    cls = DeleteDuplicates[Select[arcTanhSide[t, x, #] & /@ Select[N[Range[-10, 10, 1/2] + 1/193], fReal], # =!= None &]];
    Which[cls === {1}, "Reciprocal", Length[cls] === 2, "Log", True, "Direct"]];
  r];

arcTanhSide::usage = "arcTanhSide[t, x, p] is 1 when t is real at x = p with |t| > 1, -1 when it is real with |t| < 1, None when it is not real there (or too close to |t| = 1 to tell).";
arcTanhSide[t_, x_Symbol, p_] := With[{v = Quiet[N[t /. x -> p]]},
  If[!NumberQ[v] || Abs[Im[v]] > 10^-10 (1 + Abs[v]) || Abs[Abs[Re[v]] - 1] < 10^-8, None,
    If[Abs[Re[v]] > 1, 1, -1]]];

arcTanhCriticalPoints::usage = "arcTanhCriticalPoints[t, x] is the sorted list of the real numbers where |t| - 1 can change sign or t can stop being real: the real roots of the norms of D - N, D + N and D (t = N/D, the radicals of x as symbols; resultants with their relations, one radical at a time) and of the numerators and denominators of the radicands. Radicals of constants are numbers here.";
arcTanhCriticalPoints[t_, x_Symbol] := Module[{at, rel, back, xrel, tt, n0, d0, norm, rads, polys, pts},
  {at, rel, back} = presentAtoms[t, radicalGenerators[t, x], x];
  xrel = Select[rel, !FreeQ[#[[3]], x] &];
  (* a nested radical (a radicand with a radical of x): not handled *)
  If[!FreeQ[Last /@ xrel, Power[bb_, _Rational] /; !FreeQ[bb, x]], Return[$Failed, Module]];
  back = Select[back, FreeQ[#[[2]], x] &];
  tt = Together[at]; n0 = Numerator[tt]; d0 = Denominator[tt];
  norm[p_] := Fold[Function[{q, r},
      If[FreeQ[q, r[[1]]], q, Resultant[q, Numerator[Together[r[[1]]^r[[2]] - r[[3]]]], r[[1]]]]],
      Expand[p], Reverse[xrel]] /. back;
  rads = Join @@ ({Numerator[Together[#[[3]]]], Denominator[Together[#[[3]]]]} & /@ xrel);
  (* the poles of t too (norm of D): |t| > 1 on both sides, but a sample there
     is no value (the one sample of (-Sqrt[2], Sqrt[2]) for Sqrt[2/3] y/x was
     its pole 0) *)
  polys = Select[Expand /@ Join[{norm[d0 - n0], norm[d0 + n0], norm[d0]}, rads /. back],
    !FreeQ[#, x] && FreeQ[#, Alternatives @@ (First /@ rel)] && PolynomialQ[#, x] &];
  pts = Sort[Join @@ (arcTanhRealRoots[#, x] & /@ polys)];
  Fold[If[#1 =!= {} && Abs[#2 - Last[#1]] <= 10^-12 (1 + Abs[#2]), #1, Append[#1, #2]] &, {}, pts]];

arcTanhRealRoots::usage = "arcTanhRealRoots[p, x] is the list of the real roots of the polynomial p (numeric coefficients) as machine numbers, from NRoots of its squarefree part when its coefficients are rational.";
arcTanhRealRoots[p_, x_Symbol] := Module[{sq, rs},
  sq = If[AllTrue[CoefficientList[p, x], rationalNumberQ],
    Times @@ (First /@ Select[FactorSquareFreeList[p], !FreeQ[#[[1]], x] &]), p];
  If[!PolynomialQ[sq, x] || Exponent[sq, x] < 1 || !AllTrue[CoefficientList[sq, x], NumericQ], Return[{}, Module]];
  rs = Cases[{Quiet[NRoots[sq == 0, x]]}, Equal[x, v_] :> v, {0, Infinity}];
  N[Re /@ Select[rs, NumberQ[#] && Abs[Im[#]] <= 10^-6 (1 + Abs[#]) &]]];


halfAngle::usage = "halfAngle[h, a, gens, x, k] is h[a] (h = ArcTanh or ArcTan) rewritten by identity 4 of presentLogs, at most k times, as the smallest of h[a], s 2 h[t]: for a = P/Q and for the reciprocal orientation (ArcTan[P/Q] = -ArcTan[Q/P] and ArcTanh[P/Q] = ArcTanh[Q/P] up to constants), when Q^2 - P^2 (ArcTanh) or Q^2 + P^2 (ArcTan), reduced modulo the radicals' relations, is the square of h0 free of every radical, t = (Q -+ h0)/P (ArcTanh) or (-Q +- h0)/P (ArcTan).";
halfAngle[h_, a_, gens_List, x_Symbol, k_Integer] := Module[{at, rel, back, P, Q, cands = {h[a]}},
  If[k <= 0, Return[h[a]]];
  {at, rel, back} = presentAtoms[a, gens, x];
  at = Together[at]; P = Numerator[at]; Q = Denominator[at];
  Do[With[{p = pq[[1]], q = pq[[2]], sg = pq[[3]]},
      Module[{S, r, ts},
        (* the square root is looked for before and after the reduction modulo
           the radicals' relations: 1 + 2 y^2 + y^4 is (1 + y^2)^2 as it stands *)
        S = Expand[If[h === ArcTanh, q^2 - p^2, q^2 + p^2]];
        r = squareRootPoly[Together[S]];
        If[r === None,
          S = Together[presentReduce[S, rel]];
          r = If[FreeQ[S, Alternatives @@ (First /@ rel)], squareRootPoly[S], None]];
        If[r =!= None,
          ts = DeleteCases[{Together[presentReduce[If[h === ArcTanh, q - r, r - q], rel]/p],
                            Together[presentReduce[If[h === ArcTanh, q + r, -r - q], rel]/p]}, 0];
          cands = Join[cands, (sg 2 halfAngle[h, # /. back, gens, x, k - 1]) & /@ ts]]]],
    {pq, {{P, Q, 1}, {Q, P, If[h === ArcTan, -1, 1]}}}];
  First[SortBy[cands, {LeafCount[#], Count[#, Power[_, _?Negative], {0, Infinity}]} &]]];

logPower::usage = "logPower[c, u, gens, x] is c k Log[v] when u = v^k up to a constant factor, k >= 2 the gcd of the multiplicities of the squarefree factorisations of the numerator and denominator of u (radicals as symbols, before reduction); else c Log[u]. Log[v^k] - k Log[v] is constant (identity 2 of presentLogs read backwards).";
logPower[c_, u_, gens_List, x_Symbol] := Module[{at, rel, back, fls, k},
  {at, rel, back} = presentAtoms[u, gens, x];
  at = Together[at];
  fls = Select[FactorSquareFreeList[#], !NumberQ[#[[1]]] &] & /@ {Numerator[at], Denominator[at]};
  If[Flatten[fls] === {}, Return[c Log[u]]];
  k = GCD @@ (Last /@ Join @@ fls);
  If[k < 2, Return[logContentFree[c, u, at, back]]];
  c k Log[((Times @@ (#[[1]]^(#[[2]]/k) & /@ fls[[1]]))/(Times @@ (#[[1]]^(#[[2]]/k) & /@ fls[[2]]))) /. back]];

logContentFree::usage = "logContentFree[c, u, at, back] is c Log[v], v the full factorisation of u (at its form with radicals as symbols, back the substitution back) without its numeric content, when that is smaller than c Log[u]; else c Log[u]. Log[a v] - Log[v] is constant for a number a. The logand (3 + 3 x + 2 y + 2 x y)/3 becomes (1 + x) (3 + 2 y) (R5-B07: a generator found for the divisor itself rather than for a multiple of it, so not a perfect power for logPower).";
logContentFree[c_, u_, at_, back_] := Module[{fl, v, cand},
  fl = Quiet[FactorList /@ {Numerator[at], Denominator[at]}];
  If[!MatchQ[fl, {{__List}, {__List}}], Return[c Log[u], Module]];
  (* the content is every factor that is a number once the atoms are put back: a
     radical of a constant is an atom here, and Log[-((-Sqrt[2] + x + y)/Sqrt[2])]
     kept its 1/Sqrt[2] (R6-B06) *)
  v = (Times @@ (#[[1]]^#[[2]] & /@ Select[fl[[1]], !NumericQ[#[[1]] /. back] &]))/
      (Times @@ (#[[1]]^#[[2]] & /@ Select[fl[[2]], !NumericQ[#[[1]] /. back] &]));
  cand = c Log[v /. back];
  If[LeafCount[cand] < LeafCount[c Log[u]], cand, c Log[u]]];

radicalOnlyArg::usage = "radicalOnlyArg[a, gens, x] is the argument a written in the radical y = b^(1/n) alone, when the integrand has one radical generator whose radicand is linear in x^k, b = alpha x^k + beta, and a involves x only through x^k: x^k = (y^n - beta)/alpha, numerator and denominator cancelled in Q[y] (the logand (2 + x^4 - 2 y + 2 y^2 - 2 y^3)/x^4 on y^4 = x^4 + 1 is (y - 1)/(y + 1)); a when that is larger or the shape does not apply. An identity in a.";
radicalOnlyArg[a_, gens_List, x_Symbol] := Module[{b, n, k, cl, al, be, at, rel, back, y, X, num, den, sub, t},
  If[Length[gens] =!= 1, Return[a]];
  {b, n} = gens[[1]];
  If[!PolynomialQ[b, x], Return[a]];
  cl = CoefficientRules[Expand[b], {x}];
  If[Length[cl] =!= 2, Return[a]];
  k = Max[cl[[All, 1, 1]]];
  If[Min[cl[[All, 1, 1]]] =!= 0 || k < 1, Return[a]];
  al = Coefficient[Expand[b], x, k]; be = Coefficient[Expand[b], x, 0];
  {at, rel, back} = presentAtoms[a, gens, x];
  y = rel[[1, 1]];
  If[Length[rel] =!= 1 && !FreeQ[at, Alternatives @@ (First /@ Rest[rel])], Return[a]];
  at = Together[at]; num = Expand[Numerator[at]]; den = Expand[Denominator[at]];
  If[!AllTrue[Join[CoefficientRules[num, {x}], CoefficientRules[den, {x}]][[All, 1, 1]], Mod[#, k] === 0 &], Return[a]];
  X = (y^n - be)/al;
  sub = Function[roPoly, Expand[Total[(#[[2]] X^(#[[1, 1]]/k)) & /@ CoefficientRules[roPoly, {x}]]]];
  t = Together[sub[num]/sub[den]];
  If[!FreeQ[t, x], Return[a]];
  t = t /. back;
  If[LeafCount[t] < LeafCount[a], t, a]];

squareRootPoly::usage = "squareRootPoly[S] is a square root of the rational function S whose numerator and denominator are squares up to a rational square, from their squarefree factorisations; None otherwise.";
squareRootPoly[S_] := Module[{sq = sqrtPolyPart /@ {Numerator[S], Denominator[S]}},
  If[MemberQ[sq, None], None, sq[[1]]/sq[[2]]]];

sqrtPolyPart::usage = "sqrtPolyPart[p] is the square root of the polynomial p when every non-constant factor of its squarefree factorisation has an even exponent and its numeric content is the square of a positive rational; None otherwise.";
sqrtPolyPart[p_] := Module[{fl = FactorSquareFreeList[p], c, rest},
  c = Times @@ (Power @@@ Select[fl, NumberQ[#[[1]]] &]);
  rest = Select[fl, !NumberQ[#[[1]]] &];
  If[!AllTrue[rest, EvenQ[#[[2]]] &] || !(Head[c] === Integer || Head[c] === Rational) || c <= 0 ||
     !IntegerQ[Sqrt[Numerator[c]]] || !IntegerQ[Sqrt[Denominator[c]]], Return[None]];
  Sqrt[c] Times @@ (#[[1]]^(#[[2]]/2) & /@ rest)];

(* ========================================================================== *)
(* Canonical logands (Schultz 2015; TRAGER_ADVERSARIAL_R4 E08, E05).           *)
(*                                                                            *)
(* Every Log, ArcTan and ArcTanh argument is written as ONE element of the     *)
(* function field, Sum_i q_i(x) y^i over the basis monomials y^i of the       *)
(* radical tower of f (towerData), each radical power once, over at most a    *)
(* polynomial denominator d(x) -- not a product or quotient of several        *)
(* factors that each carry their own radical.  The construction's logands     *)
(* (a compact generator from the Jacobian, combineLogs' merged groups, the    *)
(* norm / generator of the curve engine) are correct but come as such         *)
(* products: Schultz's order-29 example was -Log of a quotient of seven       *)
(* factors (radical factors to the powers 8, 8, 4, 2) where the same function *)
(* is -Log[p + q y] with p, q of degrees 29 and 26.                           *)
(*                                                                            *)
(* For each summand c Log[u] (c free of x, outside RootSums):                  *)
(*   1. the radicals of u are spelled as f's (towerRadicands), the constant    *)
(*      radicals (Sqrt[3], (-1)^(1/3), (3 + 2 Sqrt[3])^(1/4)) made atoms, one  *)
(*      per radicand, reduced modulo their relations a^n = c; Root objects     *)
(*      and other numbers (Cos[2 ArcTan[k]/3]) are atoms too (clConstantAtoms); *)
(*   2. u = P/d in the tower's normal form (towerReduce: the denominator made  *)
(*      free of the radicals by its norm, the numerator reduced below each     *)
(*      index) -- an identity in u.  When the norm is not found within         *)
(*      clReduceTime[] or its numerator is larger than the numerator N and    *)
(*      denominator D of u reduced apart, c Log[u] is c Log[N] - c Log[D]      *)
(*      instead, each reduced (clReduceLog);                                   *)
(*   3. g = the content of P over the basis monomials (a polynomial in x),     *)
(*      and c Log[u] = c Log[P/g] + c Log[g] - c Log[d] + 2 Pi I k: the        *)
(*      rational logarithms c Log[g/d] are factored into a pool shared with   *)
(*      the answer's other rational logarithms, so equal factors merge and     *)
(*      reference poles cancel; each ratio class of coefficients is written as *)
(*      one Log of a product of polynomials (or one Log per factor, when       *)
(*      smaller); factors free of x are constants of integration;             *)
(*   4. (R4-E05) on a square-root tower, P/g = r(x) h^2 is detected from its   *)
(*      norm (clSquareCandidates): P/g = a + b y with N = a^2 - b^2 B a square *)
(*      m^2 gives (a +- m)/2 = r s^2, h = s + (b/(2 r s)) y, checked by the    *)
(*      identity r (s^2 + t^2 B) = a; then c Log[P/g] = 2 c Log[h] + c Log[r]  *)
(*      (+ 2 Pi I k), h canonicalised again (its degree is half); of the two  *)
(*      signs the one whose rational part cancels most in the pool is taken    *)
(*      (Schultz p.7: Log[x (1 + 2 x + 2 y)] = 2 Log[x + y]); over a field of  *)
(*      constants K the square roots are taken in K[x] (clPolySqrt).  When the *)
(*      pool then holds (c/2) Log[Norm h], c Log[h] - (c/2) Log[h hbar] is     *)
(*      c ArcTanh[b y/a] for h = a + b y, oriented to be real (clArcTanhTerm); *)
(*   5. P/g is printed as Sum q_i y^i, primitive, the sign of its leading      *)
(*      coefficient positive, each q_i factored when that is smaller -- no     *)
(*      leaf cap.                                                             *)
(* Steps 3 and 4 only change the answer by locally constant multiples of       *)
(* 2 Pi I c, so they are taken only for a real numeric c: the imaginary part  *)
(* may then jump where a factor changes sign, never the real part (the         *)
(* principal-branch convention RootSumPresent`RealJumps reads).  A non-real or *)
(* symbolic c keeps ONE logarithm, c Log[(g/d) Sum q_i y^i], the same value.   *)
(* Such a jump still makes a definite integral's Newton-Leibniz step decline, *)
(* so when the result has more jumps of its imaginary part on the real domain *)
(* of f than F (clImJumps, a sample), every logand is only respelled in place *)
(* (canonicalLogandsRaw[f, F, x, False]: P/d, nothing split off, no squares:  *)
(* the same value term by term).  Schultz's witness so stays Log[p + q y]:     *)
(* p + q y = h^2/(2 x) would give 2 ArcTanh[h12 y/(x g14)], whose imaginary    *)
(* part jumps where x g14 changes sign.                                        *)
(* An ArcTan or ArcTanh argument (not a two-argument ArcTan, the continuity  *)
(* repair's form) gets step 2 only (its content is not a constant of integration): the same  *)
(* value, respelled as Sum q_i y^i / d, or (g/d) Sum (q_i/g) y^i, with d as   *)
(* it comes or rationalised in the constant atoms (1/(12 - 7 Sqrt[3]), R4-E06), *)
(* or N / (c y^k) when its denominator is a monomial in the radicals          *)
(* (ArcTanh[Sqrt[2] x/y]), the smallest (clRespell).  An argument that no     *)
(* candidate makes smaller keeps its spelling when it is canonical          *)
(* (canonicalArgQ) or a quotient of two elements of the function field      *)
(* (clQuotientArgQ): the normal form of a radical denominator is over its    *)
(* norm, and can be twice the size (a degree-12 denominator where the       *)
(* quotient has half the leaves).  A logand free of rational factors keeps  *)
(* its spelling too.                                                         *)
(* complexStretchForm (Pipeline.m) runs after this pass and deliberately       *)
(* splits logands into factors in y on the complex stretches of an odd root,   *)
(* where the factors' arguments vary less: a documented exception, taken only  *)
(* when it removes jumps.  The parameter lifts (tragerParamConstantsLift,     *)
(* tragerCurveParamConstantsLift) integrate their sample points without the    *)
(* pass: they read Logs only.  The pass is skipped over Q(params), with        *)
(* "LogPresentation" -> False, for answers with pinned cuts (UnitStep: the    *)
(* repair's steps are certified on its summands as built), and for answers   *)
(* whose radicals are not in f's                                             *)
(* tower; it runs under twice tragerOption["RealFormTime"] (the answer stays   *)
(* as it was on expiry).  The result is verified by the caller's verifier      *)
(* (verify), with no LeafCount gate.  Callers: Pipeline.m presentable (after   *)
(* presentLogs, so after its continuity repair; GeneralisedGunther through    *)
(* it), the u = (x + c)^k route of tragerIntegrateBodyRun, and                *)
(* GeneralisedGoursat's ggPresent (goursat/Present.m) after its repair.  The  *)
(* respelling keeps every ArcTan's value, so a repaired answer stays           *)
(* continuous; Integrate's final pass (intsimp.c it_keep_radical_quotient)    *)
(* does not distribute an argument when that would repeat a radical.          *)
(* ========================================================================== *)

tragerOption["CanonicalLogands"] = True;

canonicalLogands::usage = "canonicalLogands[F, f, x, verify] is the verified antiderivative F of f with every Log, ArcTan and ArcTanh argument written as one element Sum q_i(x) y^i of the function field of f over a polynomial denominator (see LogToArcTan.m, canonical logands): rational factors of the logands split off, factored and merged into the answer's rational logarithms, a logand that is r(x) h^2 on a square-root curve written 2 Log[h] + Log[r]; kept when verify[G] is True (no size test), else F. canonicalLogands[F, f, x] verifies with antiderivativeQ. tragerOption[\"CanonicalLogands\"] -> False (or \"LogPresentation\" -> False, the former presentation) returns F.";
canonicalLogands[F_, f_, x_Symbol] := canonicalLogands[F, f, x, antiderivativeQ[f, #, x] &];
canonicalLogands[F_, f_, x_Symbol, verify_] := Module[{G},
  (* an answer with pinned cuts (UnitStep, the continuity repair's steps,
     whose certificate and the definite integral's Newton-Leibniz step read
     its summands as built: R6-C04's (x^4 (x^2 - 1)^(1/4))/(3 x^4 - 4) on
     {2, 10}) is left as it is *)
  If[!TrueQ[tragerOption["CanonicalLogands"]] || !TrueQ[tragerOption["LogPresentation"]] ||
     FreeQ[F /. _RootSum -> 0, Log | ArcTan | ArcTanh] || !FreeQ[F, UnitStep] ||
     tragerParamsOf[f, x] =!= {}, Return[F, Module]];
  (* twice the real form's budget: the norms of large logands (cube roots
     over a field of constants) take seconds; on expiry F stays *)
  G = Quiet[Internal`CPUTimeConstrained[canonicalLogandsRaw[f, F, x], 2 tragerOption["RealFormTime"], F]];
  If[G === F || !FreeQ[G, $Failed | $Aborted], Return[F, Module]];
  (* the same summands (a common factor only distributed): F as it was *)
  If[Sort[presentTerms[G, x]] === Sort[presentTerms[F, x]], Return[F, Module]];
  (* splitting a logand moves its imaginary part by locally constant multiples
     of 2 Pi I c; where that adds jumps on the real domain of f (a definite
     integral's Newton-Leibniz step then declines: R6-C04's
     (x^4 (x^2 - 1)^(1/4))/(3 x^4 - 4) on {2, 10}), every logand is only
     respelled in place instead: the same value term by term, so the same
     jumps (a sample cannot tell that better than the identity) *)
  (* each count samples F numerically: under the real form's budget, and an
     expired count keeps F (a large answer's count took tens of seconds) *)
  With[{j0 = Quiet[Internal`CPUTimeConstrained[clImJumps[f, F, x], 4 tragerOption["RealFormTime"], $Aborted]]},
    If[j0 === $Aborted, Return[F, Module]];
    If[IntegerQ[j0] && !TrueQ[Quiet[Internal`CPUTimeConstrained[clImJumps[f, G, x], 4 tragerOption["RealFormTime"], $Aborted]] <= j0],
      G = Quiet[Internal`CPUTimeConstrained[canonicalLogandsRaw[f, F, x, False], tragerOption["RealFormTime"], F]];
      If[G === F || !FreeQ[G, $Failed | $Aborted], Return[F, Module]]]];
  If[TrueQ[Quiet[Internal`CPUTimeConstrained[verify[G], 4 tragerOption["RealFormTime"], False]]], G, F]];

clImJumps::usage = "clImJumps[f, F, x] is the number of jumps of the imaginary part of the antiderivative F between neighbouring points of a sample of the real line (realLogandPoints[]) where f is real and finite: on such a stretch a continuous F has a constant imaginary part. A numeric diagnostic (jumps above 10^-4; a point where F does not evaluate to a number is skipped). Each point is evaluated at 40 and 80 digits with the branch arguments chopped (clChopBranch), and exactly where the two disagree, so the count is that of the exact evaluation.";
clImJumps[f_, F_, x_Symbol] := Module[{pts, fv, Fv, cnt = 0, F40, F80},
  (* F at each sample point.  Evaluated exactly (an exact point, then 20
     digits), F cost seconds when its constants are radicals: the exact
     arithmetic of 2^(1/3), 7^(1/6), ... redone at every point.  So F's
     constants are numericised once and each point is plain arithmetic, at 40
     and at 80 digits, with two safeguards that keep the exact answer:
       - the argument of every branch function (Log, ArcTan, ArcTanh, ArcCoth,
         a non-integer power of an x-term) is chopped when its imaginary part
         is below 10^-30 of its size (clChopBranch): an argument that is real
         exactly then stays on the side of its cut it takes exactly, where an
         inexact residue of 10^-48 would move it across and count a jump;
       - where the two precisions disagree, cancellation has used up the
         digits (a logand p + q y = 2^54/(p - q y) with p ~ 10^37 has ~58), and
         that point is evaluated exactly as before.
     The jumps are those of the exact evaluation; the time is that of a few
     exact points at most (3.6 s became 0.1 s on a square-root answer). *)
  pts = Sort[Rationalize[#, 10^-6] & /@ realLogandPoints[]];
  fv = Quiet[N[f /. x -> #]] & /@ pts;
  F40 = Quiet[N[clChopBranch[F, x], 40]];
  F80 = Quiet[N[clChopBranch[F, x], 80]];
  Fv = Function[p, Module[{a = Quiet[F40 /. x -> N[p, 40]], b = Quiet[F80 /. x -> N[p, 80]]},
      If[NumberQ[a] && NumberQ[b] && Abs[a - b] <= 10^-12 (1 + Abs[b]), b, Quiet[N[F /. x -> p, 20]]]]] /@ pts;
  Do[If[NumberQ[fv[[i]]] && NumberQ[fv[[i + 1]]] && Abs[Im[fv[[i]]]] < 10^-9 (1 + Abs[fv[[i]]]) &&
        Abs[Im[fv[[i + 1]]]] < 10^-9 (1 + Abs[fv[[i + 1]]]),
      If[NumberQ[Fv[[i]]] && NumberQ[Fv[[i + 1]]] && Abs[Im[Fv[[i + 1]]] - Im[Fv[[i]]]] > 10^-4, cnt++]],
    {i, Length[pts] - 1}];
  cnt];

clChop::usage = "clChop[z] is the number z with its imaginary part dropped when that is at most 10^-30 of its size (1 + Abs[z]); z itself when it is not a number (the chop waits for its argument to evaluate).";
clChop[z_?NumberQ] := If[Abs[Im[z]] <= 10^-30 (1 + Abs[z]), Re[z], z];

clChopBranch::usage = "clChopBranch[F, x] is F with the argument of every branch function -- Log, ArcTan, ArcTanh, ArcCoth, and a non-integer power of a term in x -- wrapped in clChop, so that an argument that is real exactly stays real when F is evaluated inexactly (clImJumps).";
clChopBranch[F_, x_Symbol] := F /. {Log[u_] :> Log[clChop[u]], ArcTan[u_] :> ArcTan[clChop[u]],
    ArcTanh[u_] :> ArcTanh[clChop[u]], ArcCoth[u_] :> ArcCoth[clChop[u]],
    Power[b_, e_] /; !IntegerQ[e] && !FreeQ[b, x] :> Power[clChop[b], e]};

clConstantAtoms::usage = "clConstantAtoms[e, x] is {rules, back, rels}: the constant atoms of e -- one symbol a per numeric radicand c (rational, or itself a number with radicals: 3 + 2 Sqrt[3]), a^n = c with n the common index of its powers, and every Root object (with its minimal polynomial) -- as replacement rules to fresh symbols, the rules back, and the relations {{a, p(a)}} that reduce them, outer radicands first (the relation of (3 + 2 Sqrt[3])^(1/4) is written in the atom of Sqrt[3], reduced after it).";
clConstantAtoms[e_, x_Symbol] := Module[{pw, groups, syms, rules = {}, back = {}, rels = {}, roots},
  pw = Cases[e, Power[c_, p_Rational] /; NumericQ[c] && FreeQ[c, x] && !MatchQ[c, _Root] :> {c, Denominator[p]}, {0, Infinity}, Heads -> True];
  groups = {#[[1, 1]], LCM @@ #[[All, 2]]} & /@ GatherBy[DeleteDuplicates[pw], First];
  (* outer radicands (those containing another one) first *)
  groups = SortBy[groups, -Count[#[[1]], Power[_, _Rational], {0, Infinity}] &];
  syms = Table[Unique["Trager`Private`cla"], {Length[groups]}];
  rules = MapThread[With[{c = #1[[1]], n = #1[[2]], a = #2}, Power[c, q_Rational] /; IntegerQ[q n] :> a^(q n)] &, {groups, syms}];
  back = MapThread[#2 -> #1[[1]]^(1/#1[[2]]) &, {groups, syms}];
  rels = MapThread[{#2, #2^#1[[2]] - (#1[[1]] /. rules)} &, {groups, syms}];
  (* Root objects, and any other number that is not a sum, product or power
     (Cos[2 ArcTan[k]/3] of a cubic's real root in trigonometric form): opaque *)
  roots = DeleteDuplicates[Cases[e, c : (_Root | _[___]) /; NumericQ[c] && !MatchQ[c, _Plus | _Times | _Power | _Complex | _Rational],
    {0, Infinity}]];
  Do[With[{a = Unique["Trager`Private`cla"]},
      PrependTo[rules, o -> a]; AppendTo[back, a -> o];
      If[Head[o] === Root && Head[o[[1]]] === Function,
        With[{p = Expand[o[[1]][a]]}, If[PolynomialQ[p, a] && Exponent[p, a] >= 1, AppendTo[rels, {a, p}]]]]],
    {o, roots}];
  {rules, back, rels}];

clRelReduce::usage = "clRelReduce[p, rels] is the polynomial p reduced modulo the constant-atom relations rels ({{a, p(a)}}).";
clRelReduce[p_, rels_List] := Fold[Expand[PolynomialRemainder[#1, #2[[2]], #2[[1]]]] &, Expand[p], rels];

(* ---- the tower normal form by the norm (adjugate), no gcd ----------------- *)
(* An element u of K(x)[s_1..s_m] (K the field of the constant atoms, each     *)
(* s_k with s_k^(n_k) = b_k in the lower symbols) is brought to P/d with d free *)
(* of the s_k, as towerReduce does, but without its rational-function          *)
(* arithmetic: towerReduce runs Together and PolynomialExtendedGCD over        *)
(* Q(x, atoms, s), every constant atom an independent variable, and its        *)
(* intermediate expressions swell with the atoms (a logand over Q(2^(1/3),     *)
(* 7^(1/6), Sqrt[3]) on a cube-root curve did not finish in 15 s; this takes    *)
(* 0.2 s).  Here:                                                              *)
(*   1. u is written N/D by fraction arithmetic alone (clNumDen: no gcd);       *)
(*   2. N and D are reduced by the monic relations, tower then atoms (clRed);   *)
(*   3. D is inverted in s_k, outermost first, by its multiplication matrix M   *)
(*      in the basis 1, s_k, ..., s_k^(n_k - 1): D adj(D) = det M, adj(D) the   *)
(*      first column of the adjugate of M -- polynomial products only;          *)
(*   4. the content of P shared with d (the coefficients of P in the s_k) is    *)
(*      cancelled, a gcd at a time while it is non-constant, and d's leading    *)
(*      coefficient in x is made rational by its inverse in K (clKInverse), so  *)
(*      a constant factor of K (32 Sqrt[7]) common to P and d is not left in. *)
(* $Failed when u leaves the tower or the norm vanishes.                        *)
clNumDen::usage = "clNumDen[e] is {N, D} with e = N/D, formed by fraction arithmetic over the sums, products and integer powers of e alone (no gcd: equal denominators shared, others multiplied); $Failed when e holds a power with a non-integer exponent.";
clNumDen[e_] := Which[
  Head[e] === Plus, Module[{ps = clNumDen /@ List @@ e, dens},
    If[MemberQ[ps, $Failed], Return[$Failed, Module]];
    dens = DeleteDuplicates[Last /@ ps];
    {Total[(#[[1]] Times @@ Delete[dens, Position[dens, #[[2]], {1}, 1]]) & /@ ps], Times @@ dens}],
  Head[e] === Times, Module[{ps = clNumDen /@ List @@ e},
    If[MemberQ[ps, $Failed], $Failed, {Times @@ (First /@ ps), Times @@ (Last /@ ps)}]],
  Head[e] === Power && IntegerQ[e[[2]]], Module[{p = clNumDen[e[[1]]]},
    Which[p === $Failed, $Failed, e[[2]] >= 0, p^e[[2]], True, Reverse[p]^(-e[[2]])]],
  Head[e] === Power, $Failed,
  True, {e, 1}];

clRed::usage = "clRed[p, td, rels] is the polynomial p reduced by the monic relations of the radical tower td (outermost symbol first, twice) and then by the constant-atom relations rels.";
clRed[p_, td_List, rels_List] := clRelReduce[clRedT[p, td], rels];

clRedT::usage = "clRedT[p, td] is the polynomial p reduced by the monic relations of the radical tower td alone (outermost symbol first, twice), the constant atoms left free.";
clRedT[p_, td_List] := Module[{q = Expand[p]},
  Do[Do[q = Expand[PolynomialRemainder[q, td[[4, k]], td[[3, k]]]], {k, Length[td[[3]]], 1, -1}], {2}];
  q];

(* the inverse of the constant c in K, up to a rational factor: c i is free of
   the atoms; None when an inversion fails *)
clKInverse::usage = "clKInverse[c, rels] is the inverse of the constant c of the field of the constant atoms up to a rational factor: c clKInverse[c, rels] is free of the atoms (an extended gcd per atom relation, inner atoms last); None when an inversion fails.";
clKInverse[c_, rels_List] := Module[{iv = 1, g = c},
  Do[If[!FreeQ[g, rl[[1]]],
      With[{eg = Quiet[PolynomialExtendedGCD[g, rl[[2]], rl[[1]]]]},
        If[ListQ[eg] && FreeQ[eg[[1]], rl[[1]]] && eg[[1]] =!= 0,
          iv = clRelReduce[Expand[iv eg[[2, 1]]], rels]; g = eg[[1]],
          Return[None, Module]]]],
    {rl, Reverse[rels]}];
  If[rels =!= {} && !FreeQ[g, Alternatives @@ (First /@ rels)], None, iv]];

clTowerReduce::usage = "clTowerReduce[e, td, rels] is {P, d} with e = P/d in the normal form of the radical tower td, d free of the tower symbols, the constant atoms reduced by rels: the denominator inverted by the adjugate of its multiplication matrix (polynomial products only, no gcd), then clCanon; $Failed when e leaves the tower or a norm vanishes. The fast form of towerReduce used by the canonical-logand pass.";
clTowerReduce[e_, td_List, rels_List] := Module[{syms = td[[3]], es = e, nd, P, d, M, nn, A, s, n},
  Do[es = es //. td[[5]], {Length[syms]}];
  If[!FreeQ[es, Power[_, _Rational]], Return[$Failed, Module]];
  nd = clNumDen[es];
  If[nd === $Failed, Return[$Failed, Module]];
  (* the atoms stay free through the inversion: a factor P and d share is then
     a common factor of polynomials, which clCanon's gcd sees; reduced modulo
     the atom relations first, it divides them only modulo those relations *)
  P = clRedT[nd[[1]], td]; d = clRedT[nd[[2]], td];
  If[clRelReduce[d, rels] === 0, Return[$Failed, Module]];
  Do[If[!FreeQ[d, syms[[k]]],
      s = syms[[k]]; n = td[[2, k]];
      M = Table[Coefficient[clRedT[d s^j, td], s, i], {i, 0, n - 1}, {j, 0, n - 1}];
      nn = clRedT[Det[M], td];
      If[clRelReduce[nn, rels] === 0, Return[$Failed, Module]];
      A = Sum[(-1)^i Det[Drop[M, {1}, {i + 1}]] s^i, {i, 0, n - 1}];
      P = clRedT[P A, td]; d = nn],
    {k, Length[syms], 1, -1}];
  If[!FreeQ[d, Alternatives @@ syms], Return[$Failed, Module]];
  clCanon[P, d, syms, rels]];

(* P/d (d free of the tower symbols syms) with the content of P shared with d
   cancelled, a constant of K common to P and d (32 Sqrt[7]) taken out by
   making d's leading coefficient rational (clKInverse), and the rational
   content of the pair removed.  The content is a gcd over K, not over
   Q[x, atoms]: P and d are kept reduced modulo the atom relations, so a factor
   h they share in K[x] divides them only modulo those relations (h's
   Sqrt[3] times another Sqrt[3] became 3), and neither a gcd with the atoms
   as variables nor one at rational values of the atoms sees it -- on
   x^4 (x^2 - 1)^(1/4)/(3 x^4 - 4) every ArcTan argument kept a degree-6
   factor of Q(Sqrt[3])[x] in its numerator and the square of it below
   (clKContent) *)
clCanon::usage = "clCanon[P, d, syms, rels] is {P, d} with the content of P (over the monomials in the tower symbols syms) shared with d cancelled, a gcd over the field of the constant atoms (clKContent; with the atoms as variables when that does not apply), the leading constant of d made rational by clKInverse when that is smaller, and the rational content of the pair removed.";
clCanon[P0_, d0_, syms_List, rels_List] := Module[{P = P0, d = d0, g, cr, cs, lc, iv, atoms = First /@ rels, P2, d2, gk, dq, pq},
  If[P === 0, Return[{0, 1}, Module]];
  (* 1. the content with the atoms as variables (P and d as clTowerReduce
     leaves them, unreduced in the atoms), skipped when a specialisation
     proves it constant *)
  cr = CoefficientRules[P, syms];
  cs = SortBy[Last /@ cr, LeafCount];
  If[clContentPossibleQ[d, cs, atoms],
    g = d;
    Do[If[Complement[Variables[g], atoms] === {}, Break[]]; g = PolynomialGCD[g, c], {c, cs}];
    If[Complement[Variables[g], atoms] =!= {},
      P = Expand[Total[(Cancel[#[[2]]/g] Times @@ (syms^#[[1]])) & /@ cr]];
      d = Cancel[d/g]]];
  (* 2. reduced modulo the atom relations; 3. the content that exists only
     modulo them, a gcd in K[x] *)
  P = clRelReduce[P, rels]; d = clRelReduce[d, rels];
  If[P === 0, Return[{0, 1}, Module]];
  cr = CoefficientRules[P, syms];
  gk = clKContent[d, Last /@ cr, rels];
  If[ListQ[gk],
    dq = clKQuotient[d, gk[[1]], gk[[2]], rels];
    pq = clKQuotient[#[[2]], gk[[1]], gk[[2]], rels] & /@ cr;
    If[dq =!= $Failed && FreeQ[pq, $Failed],
      P = Expand[Total[MapThread[#1 Times @@ (syms^#2[[1]]) &, {pq, cr}]]]; d = dq]];
  (* the constant of K common to P and d: d's leading coefficient made
     rational, kept when that is smaller *)
  If[rels =!= {},
    lc = clLeadConstant[d, rels];
    If[!FreeQ[lc, Alternatives @@ atoms] && (iv = clKInverse[lc, rels]) =!= None,
      P2 = clRelReduce[Expand[P iv], rels]; d2 = clRelReduce[Expand[d iv], rels];
      With[{q = clRatContent[{P2, d2}]}, P2 = Expand[P2/q]; d2 = Expand[d2/q]];
      If[LeafCount[P2] + LeafCount[d2] < LeafCount[P] + LeafCount[d], P = P2; d = d2]]];
  g = clRatContent[{P, d}];
  {Expand[P/g], Expand[d/g]}];

(* Can d share a non-constant factor with every polynomial of cs, as
   polynomials in the atoms (free) and one more variable?  The atoms are
   specialised to rational values and the gcd of the images taken in the one
   remaining variable: specialising free variables never lowers the degree of
   a gcd while the leading coefficient of d survives, so a constant image
   proves the content trivial and the multivariate gcd is skipped.  True (try
   the gcd) when the shape is not that, or every point tried degenerates.  It
   speaks of the gcd with the atoms free only: content that exists modulo
   their relations is clKContent's. *)
clContentPossibleQ::usage = "clContentPossibleQ[d, cs, atoms] is False when d provably shares no non-constant factor with every polynomial of cs as polynomials with the atoms free: the atoms specialised to rational values and the gcd of the images taken in the one remaining variable is constant (specialising free variables does not lower the degree of a gcd while the leading coefficient of d survives); True otherwise.";
clContentPossibleQ[d_, cs_List, atoms_List] := Module[{vs = Complement[Variables[Join[{d}, cs]], atoms], v, verdict = True, done = False},
  If[Length[vs] =!= 1, Return[True, Module]];
  v = vs[[1]];
  If[atoms === {}, Return[Exponent[PolynomialGCD @@ Prepend[cs, d], v] > 0, Module]];
  Do[If[!done,
      With[{rl = Thread[atoms -> pt]},
        With[{d0 = Expand[d /. rl], lc0 = Coefficient[d, v, Exponent[d, v]] /. rl},
          If[lc0 =!= 0 && Exponent[d0, v] === Exponent[d, v],
            Module[{g = d0},
              Do[g = PolynomialGCD[g, Expand[c /. rl]]; If[Exponent[g, v] <= 0, Break[]], {c, cs}];
              verdict = Exponent[g, v] > 0; done = True]]]]],
    {pt, {Table[Prime[i + 3]/(i + 1), {i, Length[atoms]}], Table[(-1)^i Prime[2 i + 7]/(i + 2), {i, Length[atoms]}]}}];
  verdict];

(* The gcd of d and the polynomials cs in K[v], K = Q[atoms]/(rels), v the one
   variable besides the atoms: Euclid's algorithm with every divisor made monic
   by the inverse of its leading coefficient in K (clKInverse) and every
   remainder reduced by the relations, whose triangular monic form makes that
   reduction a normal form.  When the relations do not present a field (Sqrt[2],
   Sqrt[3] and Sqrt[6] as three atoms) the ring is a product of fields; a run in
   which every inverse exists computes the gcd in each factor at once, the real
   one included, and a run that meets a zero divisor returns None.  Over Q (no
   relations) PolynomialGCD is exact and is used. *)
clKContent::usage = "clKContent[d, cs, rels] is {g, v}: g the monic gcd of d and the polynomials cs in K[v] (K the field of the constant atoms with relations rels, v the one other variable), when it is non-constant; 1 when it is constant; None when the gcd is not of that kind (no relations, another variable, a leading coefficient that is a zero divisor), for the gcd with the atoms as variables.";
clKContent[d_, cs_List, rels_List] := Module[{atoms = First /@ rels, vs, v, g},
  If[rels === {}, Return[None, Module]];
  vs = Complement[Variables[Join[{d}, cs]], atoms];
  If[Length[vs] =!= 1, Return[None, Module]];
  v = vs[[1]];
  If[Exponent[d, v] <= 0, Return[1, Module]];
  g = d;
  Do[g = clKGcd[g, c, v, rels];
    If[g === None, Return[None, Module]];
    If[g === 1, Return[1, Module]],
    {c, cs}];
  {g, v}];

clKMonic::usage = "clKMonic[p, v, rels] is the polynomial p in v over the field of the constant atoms made monic (its leading coefficient inverted by clKInverse, the product reduced by rels); None when that coefficient has no inverse.";
clKMonic[p_, v_Symbol, rels_List] := Module[{e = Exponent[p, v], lc, iv, q, lq},
  lc = Coefficient[p, v, e];
  If[FreeQ[lc, Alternatives @@ (First /@ rels)], Return[Expand[p/lc], Module]];
  iv = clKInverse[lc, rels];
  If[iv === None, Return[None, Module]];
  q = clRelReduce[Expand[p iv], rels];
  lq = Coefficient[q, v, e];
  If[Exponent[q, v] =!= e || !rationalNumberQ[lq] || lq === 0, None, Expand[q/lq]]];

clKGcd::usage = "clKGcd[a, b, v, rels] is the monic gcd of the polynomials a and b in v over the field of the constant atoms (Euclid, monic divisors by clKMonic, remainders reduced by rels), 1 when it is constant; None when a leading coefficient has no inverse.";
clKGcd[a_, b_, v_Symbol, rels_List] := Module[{p, q, r},
  If[b === 0, Return[clKMonic[a, v, rels], Module]];
  If[Exponent[b, v] <= 0 || Exponent[a, v] <= 0, Return[1, Module]];
  p = clKMonic[a, v, rels]; q = clKMonic[b, v, rels];
  If[p === None || q === None, Return[None, Module]];
  If[Exponent[p, v] < Exponent[q, v], {p, q} = {q, p}];
  While[True,
    r = clRelReduce[PolynomialRemainder[p, q, v], rels];
    If[r === 0, Return[q, Module]];
    If[Exponent[r, v] <= 0, Return[1, Module]];
    p = q; q = clKMonic[r, v, rels];
    If[q === None, Return[None, Module]]]];

clKQuotient::usage = "clKQuotient[p, g, v, rels] is the quotient of p by the monic polynomial g in v over the field of the constant atoms, reduced by rels; $Failed when the remainder does not reduce to 0.";
clKQuotient[p_, g_, v_Symbol, rels_List] := If[clRelReduce[PolynomialRemainder[p, g, v], rels] === 0,
  clRelReduce[PolynomialQuotient[p, g, v], rels], $Failed];

(* the rational content of the polynomials ps together: the positive rational
   q with every coefficient of each p/q an integer and their gcd 1 *)
clRatContent::usage = "clRatContent[ps] is the rational content of the polynomials ps together: the positive rational q such that the coefficients of every p/q are integers with gcd 1 (1 when a coefficient is not rational).";
clRatContent[ps_List] := Module[{cs = Flatten[(Last /@ CoefficientRules[#, Variables[ps]]) & /@ ps]},
  cs = Select[cs, rationalNumberQ];
  If[cs === {} || MemberQ[cs, 0], 1, (GCD @@ (Numerator /@ cs))/(LCM @@ (Denominator /@ cs))]];

(* the leading coefficient of d as a polynomial in its non-atom variables
   (lexicographic), a constant of K *)
clLeadConstant::usage = "clLeadConstant[d, rels] is the leading coefficient of d as a polynomial in its variables other than the constant atoms (lexicographic), a constant of the field of the atoms.";
clLeadConstant[d_, rels_List] := With[{vs = Complement[Variables[d], First /@ rels]},
  If[vs === {}, d, CoefficientRules[d, vs][[1, 2]]]];

clReduce::usage = "clReduce[u, td, rels] is {P, d} with u = P/d in the normal form of the tower td (towerReduce), the constant atoms reduced by rels: P a polynomial in x, the tower symbols and the atoms, d free of the tower symbols; $Failed when u leaves the tower. clReduce[u, td, rels, True] also makes d free of the atoms that have a relation (their norms: 1/(12 - 7 Sqrt[3]) = -(12 + 7 Sqrt[3])/3, R4-E06).";
clReduce[u_, td_List, rels_List] := clReduce[u, td, rels, False];
clReduce[u_, td_List, rels_List, inv_] := Module[{ra = clTowerReduce[u, td, rels], P, d, rr},
  If[ra === $Failed, Return[$Failed, Module]];
  {P, d} = ra;
  If[d === 0, Return[$Failed, Module]];
  (* a denominator in the constant atoms rationalised modulo their relations
     (1/(12 - 7 Sqrt[3]) = -(12 + 7 Sqrt[3])/3: R4-E06) *)
  If[TrueQ[inv] && rels =!= {} && !FreeQ[d, Alternatives @@ (First /@ rels)],
    rr = clAtomRationalise[P, d, td, rels];
    If[rr =!= None, {P, d} = rr]];
  {P, d}];

(* P/d with d made free of the constant atoms: d inverted modulo each atom's
   relation a^m = p(a) by its multiplication matrix in 1, a, ..., a^(m - 1)
   (the adjugate, as in clTowerReduce), outer atoms first, then clCanon.  The
   norm multiplies the degree of d by the degree of the field the atoms of d
   generate, so past clRationaliseDegree[] (8) the candidate could only be
   larger: None. *)
clRationaliseDegree::usage = "clRationaliseDegree[] is the largest degree of the field generated by the constant atoms of a denominator that clAtomRationalise makes free of them (8): past it the norm can only make the candidate larger.";
clRationaliseDegree[] := 8;
clAtomRationalise::usage = "clAtomRationalise[P, d, td, rels] is {P2, d2} = P/d with d2 free of the constant atoms: d inverted modulo each atom relation by the adjugate of its multiplication matrix, outer atoms first, then clCanon; None past clRationaliseDegree[] or when an inversion fails.";
clAtomRationalise[P0_, d0_, td_List, rels_List] := Module[{P = P0, d = d0, deg = 1, a, m, M, nn, A},
  Do[If[!FreeQ[d, rl[[1]]], deg *= Exponent[rl[[2]], rl[[1]]]], {rl, rels}];
  If[deg > clRationaliseDegree[], Return[None, Module]];
  Do[a = rl[[1]];
    If[!FreeQ[d, a],
      m = Exponent[rl[[2]], a];
      M = Table[Coefficient[clRelReduce[Expand[d a^j], rels], a, i], {i, 0, m - 1}, {j, 0, m - 1}];
      nn = clRelReduce[Expand[Det[M]], rels];
      If[nn === 0 || !FreeQ[nn, a], Return[None, Module]];
      A = Sum[(-1)^i Det[Drop[M, {1}, {i + 1}]] a^i, {i, 0, m - 1}];
      P = clRelReduce[Expand[P A], rels]; d = nn],
    {rl, rels}];
  If[!FreeQ[d, Alternatives @@ (First /@ rels)], Return[None, Module]];
  clCanon[P, d, td[[3]], rels]];

clReduceTime::usage = "clReduceTime[] is the CPU seconds clReduceLog spends inverting the denominator of one logand in the tower (2); past it the logand is written as a quotient of two elements, Log[N] - Log[D].";
clReduceTime[] := 2;

clReduceLog::usage = "clReduceLog[u, td, rels] is the logand u as a list of pieces {e, P, d} with u = Prod (P/d)^e: one piece, u = P/d in the normal form of the tower (clReduce, the denominator inverted by its norm), when that is found within clReduceTime[] and its numerator is no larger than the numerator N and denominator D of u reduced apart; else the two pieces N and D (Log[u] = Log[N] - Log[D] + const), each reduced; $Failed when u leaves the tower.";
clReduceLog[u_, td_List, rels_List] := Module[{syms = td[[3]], es, t, N0, D0, red, nr},
  es = u; Do[es = es //. td[[5]], {Length[syms]}];
  If[!FreeQ[es, Power[_, _Rational]], Return[$Failed, Module]];
  t = Together[es]; N0 = Numerator[t]; D0 = Denominator[t];
  If[FreeQ[D0, Alternatives @@ syms], With[{r = clReduce[u, td, rels]}, Return[If[r === $Failed, $Failed, {{1, r[[1]], r[[2]]}}], Module]]];
  nr[p_] := clRelReduce[Nest[Fold[Expand[PolynomialRemainder[#1, #2[[1]], #2[[2]]]] &, #, Reverse[Transpose[{td[[4]], syms}]]] &, Expand[p], 2], rels];
  N0 = nr[N0]; D0 = nr[D0];
  red = Quiet[Internal`CPUTimeConstrained[clReduce[u, td, rels], clReduceTime[], $Failed]];
  If[red =!= $Failed && LeafCount[red[[1]]] <= LeafCount[N0] + LeafCount[D0],
    {{1, red[[1]], red[[2]]}},
    {{1, N0, 1}, {-1, D0, 1}}]];

clContent::usage = "clContent[P, syms] is the content of P over the monomials in syms: the PolynomialGCD of its coefficients (polynomials in x and the atoms).";
clContent[P_, syms_List] := With[{cs = Last /@ CoefficientRules[P, syms]},
  Which[cs === {}, 1, Length[cs] === 1, cs[[1]], True, PolynomialGCD @@ cs]];

clPrimitive::usage = "clPrimitive[P, syms, x] is {Q, g}: P = g Q with Q primitive over the monomials in syms (its content, then its numeric content, taken out) and the sign of its leading coefficient (in syms, then x) positive.";
clPrimitive[P_, syms_List, x_Symbol] := Module[{g = clContent[P, syms], Q, c, lc},
  If[g === 0, Return[{0, 1}, Module]];
  Q = Expand[Total[(Together[#[[2]]/g] Times @@ (syms^#[[1]])) & /@ CoefficientRules[P, syms]]];
  c = Quiet[FactorTermsList[Q]];
  c = If[ListQ[c] && Length[c] >= 1 && rationalNumberQ[c[[1]]] && c[[1]] =!= 0, c[[1]], 1];
  Q = Expand[Q/c]; g = g c;
  lc = CoefficientRules[Q, Join[syms, {x}]];
  lc = If[lc === {}, 1, Quiet[N[lc[[1, 2]] /. Thread[Variables[lc[[1, 2]]] -> 1/3]]]];
  If[NumberQ[lc] && Re[lc] < 0, {Expand[-Q], -g}, {Q, g}]];

clPrint::usage = "clPrint[Q, syms, td, back] is the polynomial Q in the tower symbols syms written as Sum q_i y^i with the radicals of f (td), each coefficient factored when that is smaller, the constant atoms put back (back).";
clPrint[Q_, syms_List, td_List, back_List] := Module[{cf, rad},
  cf[c_] := With[{fc = Factor[c]}, If[LeafCount[fc] < LeafCount[c], fc, c]];
  rad = Thread[syms -> Table[td[[1, i]]^(1/td[[2, i]]), {i, Length[syms]}]];
  Total[(cf[#[[2]]] Times @@ ((syms /. rad)^#[[1]])) & /@ CoefficientRules[Q, syms]] /. back];

clSquareCandidates::usage = "clSquareCandidates[Q, s, B, x, rels] is the list of the decompositions {r, h} of the element Q = a + b s of Q(x)[s]/(s^2 - B) as Q = r(x) h^2 with h = s0 D + T s a polynomial element and r rational in x (R4-E05), found from the norm N = a^2 - b^2 B: when N is a square m^2, (a +- m)/2 = r s0^2 with r squarefree, h = s0 + b/(2 r s0) s, accepted when r (s0^2 + t^2 B) = a holds (the constant atoms reduced by their relations rels); {} when Q is no such square.";
clSquareCandidates[Q_, s_Symbol, B_, x_Symbol, rels_List] := Module[{a0, a1, Nn, m, out = {}, atomsQ},
  a0 = Coefficient[Q, s, 0]; a1 = Coefficient[Q, s, 1];
  If[a0 === 0 || a1 === 0 || Exponent[Q, s] =!= 1, Return[{}, Module]];
  atomsQ = If[rels === {}, False &, !FreeQ[#, Alternatives @@ (First /@ rels)] &];
  Nn = clRelReduce[a0^2 - a1^2 B, rels];
  (* over a number field of constants (the atoms): square roots in K[x] *)
  If[atomsQ[{a0, a1}] || atomsQ[Nn], Return[clSquareCandidatesK[a0, a1, s, B, x, rels], Module]];
  m = sqrtPolyPart[Nn];
  If[m === None, Return[{}, Module]];
  Do[Module[{w = Expand[(a0 + sg m)/2], fl, r, s0, t, Dd, chk},
      If[w =!= 0 && !atomsQ[w],
        fl = FactorSquareFreeList[w];
        r = Times @@ (#[[1]]^Mod[#[[2]], 2] & /@ fl) Times @@ (#[[1]]^(2 Quotient[#[[2]], 2]) & /@ Select[fl, NumberQ[#[[1]]] &]);
        s0 = Times @@ (#[[1]]^Quotient[#[[2]], 2] & /@ Select[fl, !NumberQ[#[[1]]] &]);
        t = Together[a1/(2 r s0)];
        chk = Together[r (s0^2 + t^2 B) - a0];
        If[chk === 0 || clRelReduce[Numerator[chk], rels] === 0,
          Dd = Denominator[t];
          AppendTo[out, {Together[r/Dd^2], Expand[s0 Dd + Numerator[t] s]}]]]],
    {sg, {1, -1}}];
  DeleteDuplicates[out]];

clSquareCandidatesK::usage = "clSquareCandidatesK[a0, a1, s, B, x, rels] is clSquareCandidates for a0 + a1 s with coefficients in K[x], K = Q(atoms) given by the relations rels: N = a0^2 - a1^2 B = lc m^2, then for each sign (a0 +- m)/2 = r s0^2 with r = its leading coefficient (rational) and (a0 -+ m)/2 = r t^2 B, the square roots taken in K[x] (clPolySqrt), h = s0 + t s with the sign of t that gives 2 r s0 t = a1. Only decompositions with r a rational constant are found here.";
clSquareCandidatesK[a0_, a1_, s_Symbol, B_, x_Symbol, rels_List] := Module[{Nn, m, out = {}},
  Nn = clRelReduce[a0^2 - a1^2 B, rels];
  m = clPolySqrt[Nn, x, rels];
  If[m === None, Return[{}, Module]];
  Do[Module[{w1 = clRelReduce[(a0 + sg m[[2]] Sqrt[m[[1]]])/2, rels], w2, r, s0, q, t, chk},
      w2 = clRelReduce[a0 - w1, rels];
      If[w1 =!= 0 && w2 =!= 0 && PolynomialRemainder[w2, B, x] === 0,
        s0 = clPolySqrt[w1, x, rels];
        q = clRelReduce[PolynomialQuotient[w2, B, x], rels];
        If[s0 =!= None && q =!= 0,
          r = s0[[1]];
          t = clPolySqrt[clRelReduce[q/r, rels], x, rels];
          If[t =!= None && t[[1]] === 1,
            chk = clRelReduce[2 r s0[[2]] t[[2]] - a1, rels];
            Which[
              chk === 0, AppendTo[out, {r, Expand[s0[[2]] + t[[2]] s]}],
              clRelReduce[2 r s0[[2]] t[[2]] + a1, rels] === 0, AppendTo[out, {r, Expand[s0[[2]] - t[[2]] s]}]]]]]],
    {sg, {1, -1}}];
  DeleteDuplicates[out]];

clPolySqrt::usage = "clPolySqrt[p, x, rels] is {lc, m} with p = lc m^2, lc the leading coefficient of p in x (a rational number) and m monic in K[x] (K = Q(atoms), the relations rels), by the schoolbook square root from the top, checked by squaring; {1, sqrt(p)} when p is free of x and a rational square, a rational b k^2 with b^(1/n) an atom of even index n (Sqrt[p] = a^(n/2) k), or a monomial in the atoms with even exponents and a rational square coefficient; None otherwise.";
clPolySqrt[p0_, x_Symbol, rels_List] := Module[{p = clRelReduce[p0, rels], k, lc, cl, m, mm},
  (* a constant: a rational square, or a monomial c a^(2 k) ... in the atoms *)
  If[FreeQ[p, x], Return[Which[
      rationalNumberQ[p], Which[
        p > 0 && rationalNumberQ[Sqrt[p]], {1, Sqrt[p]},
        (* Sqrt[p] = a^(n/2) Sqrt[p/b] for an atom a^n = b, n even *)
        True, With[{hit = SelectFirst[rels, Function[rl, With[{n = Exponent[rl[[2]], rl[[1]]], b = -(rl[[2]] /. rl[[1]] -> 0)},
              Length[CoefficientRules[rl[[2]], {rl[[1]]}]] === 2 && EvenQ[n] && rationalNumberQ[b] && b =!= 0 &&
              rationalNumberQ[p/b] && p/b > 0 && rationalNumberQ[Sqrt[p/b]]]], None]},
          If[hit === None, None,
            With[{n = Exponent[hit[[2]], hit[[1]]], b = -(hit[[2]] /. hit[[1]] -> 0)}, {1, hit[[1]]^(n/2) Sqrt[p/b]}]]]],
      With[{cr = CoefficientRules[p, First /@ rels]},
        Length[cr] === 1 && AllTrue[cr[[1, 1]], EvenQ] && rationalNumberQ[cr[[1, 2]]] && cr[[1, 2]] > 0 &&
          rationalNumberQ[Sqrt[cr[[1, 2]]]]],
        With[{cr = CoefficientRules[p, First /@ rels][[1]]}, {1, Sqrt[cr[[2]]] Times @@ ((First /@ rels)^(cr[[1]]/2))}],
      True, None], Module]];
  k = Exponent[p, x];
  lc = Coefficient[p, x, k];
  If[OddQ[k] || !rationalNumberQ[lc] || lc === 0, Return[None, Module]];
  cl = clRelReduce[#, rels] & /@ CoefficientList[Expand[p/lc], x];
  k = k/2;
  (* m_k = 1; m_(d-k) from the coefficient of x^d, d = 2k - 1, ..., k *)
  m = Table[0, {k + 1}]; m[[k + 1]] = 1;
  Do[With[{j = d - k},
      m[[j + 1]] = clRelReduce[(cl[[d + 1]] - Sum[If[i =!= k && d - i =!= k && d - i >= 0 && d - i <= k, m[[i + 1]] m[[d - i + 1]], 0], {i, j + 1, k}])/2, rels]],
    {d, 2 k - 1, k, -1}];
  mm = m . x^Range[0, k];
  If[clRelReduce[Expand[mm^2] - Expand[p/lc], rels] === 0, {lc, mm}, None]];

canonicalArgQ::usage = "canonicalArgQ[a, x] is True when the argument a is printed canonically: every radical of x in it to a power of modulus below 1, its numerator carrying each radical power at most once and not a product or power of several factors with radicals, its denominator free of radicals of x or a monomial in them.";
canonicalArgQ[a_, x_Symbol] := Module[{num = Numerator[a], den = Denominator[a], rq, occ},
  rq = Power[b_, r_Rational] /; !FreeQ[b, x];
  occ = Cases[num, rq, {0, Infinity}];
  AllTrue[Cases[a, rq, {0, Infinity}], Abs[#[[2]]] < 1 &] &&
  Length[occ] === Length[DeleteDuplicates[occ]] &&
  !(Head[num] === Times && Count[List @@ num, fc_ /; !FreeQ[fc, rq]] >= 2) &&
  !(Head[num] === Power && IntegerQ[num[[2]]] && !FreeQ[num[[1]], rq]) &&
  (FreeQ[den, rq] || MatchQ[den, rq | (_?(FreeQ[#, rq] &)) rq | rq^_Integer | (_?(FreeQ[#, rq] &)) rq^_Integer])];

canonicalLogandsRaw::usage = "canonicalLogandsRaw[f, F, x] is canonicalLogands without the verification.";
canonicalLogandsRaw[f_, F_, x_Symbol] := canonicalLogandsRaw[f, F, x, True];
canonicalLogandsRaw[f_, F_, x_Symbol, split_] := Module[
  {rules, back, rels, fA, FA, td, syms, ts, keep = {}, work = {}, pool = <||>, poolAdd, poolSize, realQ, poolQ,
   arcs = {}, out = {}, logs = {}, arcOut = {}, opaque},
  {rules, back, rels} = clConstantAtoms[{f, F}, x];
  (* the atoms without a relation (a radical of an irrational number) *)
  opaque = Complement[First /@ back, First /@ rels];
  fA = f /. rules;
  td = towerData[fA, x];
  If[td === None, Return[F, Module]];
  syms = td[[3]];
  (* the radicals of the answer spelled as the integrand's: a radicand equal
     to one of f's after expansion written as f's (Sqrt[-((-1 + x) (1 + 3 x^2))]
     is Sqrt[1 - x + 3 x^2 - 3 x^3]), then one that is a rational power times
     one of f's (towerRadicands) *)
  FA = With[{reps = DeleteDuplicates[Cases[{F /. rules}, pw : Power[bb_, e_Rational] /; !FreeQ[bb, x] &&
          !MemberQ[td[[1]], bb] && MemberQ[Expand /@ td[[1]], Expand[bb]] :>
          (pw -> Power[td[[1, Position[Expand /@ td[[1]], Expand[bb]][[1, 1]]]], e]), {0, Infinity}]]},
    If[reps === {}, F /. rules, (F /. rules) /. Dispatch[reps]]];
  FA = towerRadicands[fA, FA, x];
  realQ[c_] := With[{cb = c /. back}, NumericQ[cb] && FreeQ[cb, Complex] && With[{v = Quiet[N[cb]]}, NumberQ[v] && Im[v] == 0]];
  (* split = False: every logand respelled in place, nothing split off *)
  poolQ[c_] := TrueQ[split] && realQ[c];
  (* the pool of rational logarithms: normalised factor -> coefficient *)
  poolAdd[c_, r_] := (pool = clPoolWith[pool, c, r, x, {back, rules}]);
  poolSize[p_] := Count[Values[p], v_ /; !TrueQ[PossibleZeroQ[v /. back]]];
  (* the summands: logarithms reduced, arcs respelled, the rest kept *)
  ts = presentTerms[FA, x];
  Do[Which[
      !FreeQ[t, RootSum] || FreeQ[t, Log | ArcTan | ArcTanh], AppendTo[keep, t],
      MatchQ[t, c_. Log[u_] /; FreeQ[c, x] && !FreeQ[u, x]],
        With[{c = Together[t/First[Cases[{t}, Log[_], {1, 2}]]], u = First[Cases[{t}, Log[u_] :> u, {1, 2}]]},
          With[{red = clReduceLog[u, td, rels]},
            Which[
              red === $Failed, AppendTo[keep, t],
              (* a non-real coefficient keeps one logarithm: a quotient that is not
                 inverted stays as it is *)
              Length[red] > 1 && !poolQ[c], AppendTo[keep, t],
              Length[red] === 1 && FreeQ[red[[1, 2]], Alternatives @@ syms] && !poolQ[c], AppendTo[keep, t],
              True,
                Do[If[FreeQ[pc[[2]], Alternatives @@ syms] && poolQ[c], poolAdd[pc[[1]] c, pc[[2]]/pc[[3]]],
                     AppendTo[work, {pc[[1]] c, If[Length[red] === 1, u, None], {pc[[2]], pc[[3]]}}]], {pc, red}]]]],
      MatchQ[t, c_. (ArcTan | ArcTanh)[a_] /; FreeQ[c, x] && !FreeQ[a, x]] ||
      MatchQ[t, c_. ArcTan[a_, b_] /; FreeQ[c, x] && !FreeQ[{a, b}, x]], AppendTo[arcs, t],
      True, AppendTo[keep, t]],
    {t, ts}];
  (* phase 1: contents and denominators into the pool; non-real coefficients
     keep one logarithm *)
  work = Function[w, Module[{c = w[[1]], u = w[[2]], P = w[[3, 1]], d = w[[3, 2]], Q, g},
      {Q, g} = clPrimitive[P, syms, x];
      Which[
        !poolQ[c],
          (* the same value, one logarithm *)
          AppendTo[out, With[{pr = clPrint[Q, syms, td, {}] Factor[g/d]},
            If[u =!= None && canonicalArgQ[u /. back, x] && FreeQ[Together[g/d], x] && LeafCount[u] <= LeafCount[pr], c Log[u], c Log[pr]]]]; Nothing,
        True, poolAdd[c, g/d]; {c, u, Q, FreeQ[Together[g/d], x]}]]] /@ work;
  (* phase 2: squares (R4-E05) on a square-root tower, each decomposition
     chosen to cancel most in the pool; the half-degree element canonicalised
     again *)
  While[work =!= {},
    Module[{w = First[work], c, u, Q, pure, sq, cands, best},
      work = Rest[work];
      {c, u, Q, pure} = w;
      sq = clSquareRoot[Q, td, opaque];
      cands = If[sq === None, {}, clSquareCandidates[Q, sq[[1]], sq[[2]], x, rels]];
      If[cands === {},
        AppendTo[logs, w],
        best = First[SortBy[cands, {poolSize[clPoolWith[pool, c, #[[1]], x, {back, rules}]], LeafCount[#[[2]]]} &]];
        poolAdd[c, best[[1]]];
        Module[{Q2, g2}, {Q2, g2} = clPrimitive[best[[2]], syms, x];
          poolAdd[2 c, g2];
          PrependTo[work, {2 c, None, Q2, FreeQ[g2, x]}]]]]];
  (* phase 3: c Log[h] - (c/2) Log[Norm h] = c ArcTanh[b y/a] (h = a + b y on
     a square-root tower), when the pool holds the factors of the norm with
     those coefficients: the conjugate pair the construction split *)
  logs = Function[w, Module[{c = w[[1]], Q = w[[3]], sq, a0, a1, nf, req, p2},
      sq = clSquareRoot[Q, td, opaque];
      If[sq === None, Return[w, Module]];
      a0 = Coefficient[Q, sq[[1]], 0]; a1 = Coefficient[Q, sq[[1]], 1];
      If[a0 === 0 || a1 === 0, Return[w, Module]];
      nf = Together[clRelReduce[Expand[a0^2 - a1^2 sq[[2]]], rels]];
      p2 = clPoolWith[pool, c/2, nf, x, {back, rules}];
      (* every factor of the norm already in the pool, and the pool smaller *)
      req = Keys[clPoolWith[<||>, 1, nf, x, {back, rules}]];
      If[req =!= {} && AllTrue[req, KeyExistsQ[pool, #] &] && poolSize[p2] < poolSize[pool],
        pool = p2; arcOut = Append[arcOut, clArcTanhTerm[c, a0, a1, sq[[1]], td, back, x]]; Nothing,
        w]]] /@ logs;
  out = Join[out, Function[w, With[{c = w[[1]], u = w[[2]], Q = w[[3]], pure = w[[4]]},
      With[{pr = clPrint[Q, syms, td, {}]},
        If[pure && u =!= None && canonicalArgQ[u /. back, x] && LeafCount[u] <= LeafCount[pr], c Log[u], c Log[pr]]]]] /@ logs];
  (* the rational logarithms, by ratio class of their coefficients *)
  out = Join[out, clPoolTerms[Select[Normal[pool], !TrueQ[PossibleZeroQ[Last[#] /. back]] &]]];
  (* the ArcTan and ArcTanh arguments respelled (same value); the new ArcTanh
     terms oriented to be real (arcTanhOrient) *)
  out = Join[out, clArc[#, td, rels, x, back] & /@ arcs, arcOut];
  (Total[keep] + Total[out]) /. back];

clArcTanhTerm::usage = "clArcTanhTerm[c, a0, a1, s, td, back, x] is c ArcTanh[a1 y/a0] (y the radical of the tower symbol s), the common factor of a0 and a1 cancelled, each factored when smaller, written without Together (which would distribute y over a1); oriented as arcTanhOrient does (arcTanhOrientation) -- c ArcTanh[a0/(a1 y)] when |a1 y/a0| > 1 wherever it is real (one that neither spelling makes real everywhere is left to realArcTanhForm) -- so that the presentation is real where the integrand is. The two orientations differ by a locally constant multiple of I Pi/2.";
clArcTanhTerm[c_, a0_, a1_, s_Symbol, td_List, back_List, x_Symbol] := Module[{g, n, d, cf, y, t},
  cf[e_] := With[{fe = Factor[e]}, If[LeafCount[fe] < LeafCount[e], fe, e]];
  g = PolynomialGCD[a0, a1];
  n = cf[Expand[Together[a1/g]]]; d = cf[Expand[Together[a0/g]]];
  y = s /. Thread[td[[3]] -> Table[td[[1, i]]^(1/td[[2, i]]), {i, Length[td[[3]]]}]];
  t = (n y/d) /. back;
  If[arcTanhReciprocalQ[t, x], c ArcTanh[(d/(n y)) /. back], c ArcTanh[t]]];

clSquareRoot::usage = "clSquareRoot[Q, td, opaque] is {s, B} when the element Q involves exactly one tower symbol s, of index 2 with s^2 = B (B free of the tower symbols), and no constant atom without a relation (opaque); None otherwise.";
clSquareRoot[Q_, td_List, opaque_List] := Module[{syms = td[[3]], s, k, B},
  s = Select[syms, !FreeQ[Q, #] &];
  If[Length[s] =!= 1 || (opaque =!= {} && !FreeQ[Q, Alternatives @@ opaque]), Return[None, Module]];
  k = Position[syms, s[[1]]][[1, 1]];
  If[td[[2, k]] =!= 2, Return[None, Module]];
  B = Expand[-(td[[4, k]] /. s[[1]] -> 0)];
  If[!FreeQ[B, Alternatives @@ syms] || (opaque =!= {} && !FreeQ[B, Alternatives @@ opaque]), None, {s[[1]], B}]];

clPoolWith::usage = "clPoolWith[pool, c, r, x] is the pool of rational logarithms (an association: normalised factor -> coefficient) with c Log[r] added: every factor of the numerator and denominator of r that involves x, normalised (clFactorNormal), its coefficient increased by c times its multiplicity (negated in the denominator). clPoolWith[pool, c, r, x, {back, rules}] factors a polynomial in the constant atoms over their field (FactorList with Extension -> Automatic, through the substitutions back and rules).";
clPoolWith[pool_Association, c_, r_, x_Symbol] := clPoolWith[pool, c, r, x, {}];
clPoolWith[pool_Association, c_, r_, x_Symbol, ext_List] := Module[{p = pool, t = Together[r], fl},
  (* a polynomial in the constant atoms factored over their field
     (Extension -> Automatic, the atoms put back and taken out again): the
     factors (1 - Sqrt[3] x)^2 and 1 - 2 Sqrt[3] x + 3 x^2 then cancel *)
  fl[q_] := If[ext === {} || FreeQ[q, Alternatives @@ (First /@ ext[[1]])], FactorList[q],
    (* only the factors over Q that carry an atom are factored again *)
    Join @@ Function[fe, If[FreeQ[fe[[1]], Alternatives @@ (First /@ ext[[1]])] || FreeQ[fe[[1]], x], {fe},
        With[{fq = Quiet[FactorList[fe[[1]] /. ext[[1]], Extension -> Automatic]]},
          If[ListQ[fq] && FreeQ[fq, FactorList], {#[[1]] /. ext[[2]], #[[2]] fe[[2]]} & /@ fq, {fe}]]]] /@ FactorList[q]];
  Do[If[!FreeQ[fe[[1]], x],
       With[{fn = clFactorNormal[fe[[1]], x]}, p[fn] = Lookup[p, fn, 0] + c fe[[2]]]],
     {fe, Join[fl[Numerator[t]], {#[[1]], -#[[2]]} & /@ fl[Denominator[t]]]}];
  p];

clFactorNormal::usage = "clFactorNormal[p, x] is the polynomial p divided by its numeric content, with a positive leading coefficient in x when that coefficient is a number (else the sign that orders first, logFactorNormal): the pool's representative of p up to a constant factor.";
clFactorNormal[p_, x_Symbol] := Module[{c = Quiet[FactorTermsList[Expand[p]]], g, lc},
  g = If[ListQ[c] && Length[c] >= 1 && NumberQ[c[[1]]] && c[[1]] =!= 0, Expand[p/c[[1]]], Expand[p]];
  lc = Coefficient[g, x, Exponent[g, x]];
  Which[rationalNumberQ[lc] && lc < 0, Expand[-g], rationalNumberQ[lc], g, True, First[Sort[{g, Expand[-g]}]]]];

clPoolTerms::usage = "clPoolTerms[{f -> c, ...}] writes the rational logarithms of the pool: the factors grouped by rational ratios of their coefficients, each group as (k/L) Log[Prod f^E] or as Sum c Log[f], whichever is smaller (the merged form wins a tie).";
clPoolTerms[rs_List] := Module[{groups = {}, pos},
  Do[pos = SelectFirst[Range[Length[groups]], rationalNumberQ[Together[r[[2]]/groups[[#, 1, 2]]]] &, 0];
    If[pos === 0, AppendTo[groups, {r}], groups[[pos]] = Append[groups[[pos]], r]], {r, rs}];
  Function[grp, Module[{k = grp[[1, 2]], es, L, merged, sep},
      es = Together[#[[2]]/k] & /@ grp;
      L = LCM @@ (Denominator /@ es);
      k = First[SortBy[{k, Together[k], Expand[k]}, LeafCount]];
      merged = (k/L) Log[Times @@ MapThread[#1[[1]]^(L #2) &, {grp, es}]];
      sep = Total[MapThread[(k #2) Log[#1[[1]]] &, {grp, es}]];
      If[LeafCount[merged] <= LeafCount[sep], merged, sep]]] /@ groups];

clArc::usage = "clArc[t, td, rels, x, back] is the summand t = c h[a] (h ArcTan or ArcTanh) with a respelled as one element of the function field (clRespell, the same value); a two-argument ArcTan[A, B] is left as it is.";
clArc[t_, td_List, rels_List, x_Symbol, back_List] := Module[{e, c, arcs = Cases[{t}, (ArcTan | ArcTanh)[__], {1, 2}]},
  If[Length[arcs] =!= 1, Return[t, Module]];
  e = arcs[[1]]; c = Together[t/e];
  If[!FreeQ[c, x] || !FreeQ[c, ArcTan | ArcTanh], Return[t, Module]];
  (* a two-argument ArcTan[A, B] (the continuity repair's form, pinned cuts
     included) is left as it is: its components are not quotients, and the
     definite integral's Newton-Leibniz step reads that form *)
  If[Length[e] === 1, c Head[e][clRespell[e[[1]], td, rels, x, back]], t]];

clRespell::usage = "clRespell[a, td, rels, x, back] is the expression a (an ArcTan or ArcTanh argument) respelled as one element of the function field of the tower td, the same value: the smallest of Sum q_i y^i / d, (g/d) Sum (q_i/g) y^i and, when the denominator of a is a monomial c y^k in the radicals, its reduced numerator over that monomial; a itself when no candidate is smaller and a is canonical (canonicalArgQ) or a quotient of two elements of the function field (clQuotientArgQ: the normal form of a radical denominator is over its norm), or when a leaves the tower.";
clRespell[a_, td_List, rels_List, x_Symbol, back_List] := Module[
  {syms = td[[3]], red, P, d, Q, g, cf, cands = {}, es, tt, n0, d0},
  cf[e_] := With[{fe = Factor[e]}, If[LeafCount[fe] < LeafCount[e], fe, e]];
  (* the denominator as it comes, and rationalised in the constant atoms *)
  Do[red = Quiet[Internal`CPUTimeConstrained[clReduce[a, td, rels, inv], clReduceTime[], $Failed]];
    If[red === $Failed, If[cands === {}, Return[a, Module], Continue[]]];
    {P, d} = red;
    AppendTo[cands, clPrint[P, syms, td, {}]/cf[d]];
    {Q, g} = clPrimitive[P, syms, x];
    AppendTo[cands, cf[Together[g/d]] clPrint[Q, syms, td, {}]],
    (* rationalised only over a field of radicals of rationals (and Root
       objects): over nested radicands ((3 + 2 Sqrt[3])^(1/4) beside 3^(1/4))
       the norm writes every coefficient in a basis of degree 16 *)
    {inv, If[rels === {} || !AllTrue[rels, rationalNumberQ[-(#[[2]] /. #[[1]] -> 0)] || FreeQ[#[[2]] /. #[[1]] -> 0, Alternatives @@ (First /@ rels)] &],
      {False}, {False, True}]}];
  (* a denominator that is a monomial in the radicals is kept *)
  es = a; Do[es = es //. td[[5]], {Length[syms]}];
  tt = Together[es]; n0 = Expand[Numerator[tt]]; d0 = Expand[Denominator[tt]];
  If[!FreeQ[d0, Alternatives @@ syms] && Length[CoefficientRules[d0, syms]] === 1,
    With[{nr = Nest[Fold[Expand[PolynomialRemainder[#1, #2[[1]], #2[[2]]]] &, #, Reverse[Transpose[{td[[4]], syms}]]] &, n0, 2],
          cr = CoefficientRules[d0, syms][[1]]},
      If[FreeQ[nr, Power[_, _Rational]],
        AppendTo[cands, clPrint[clRelReduce[nr, rels], syms, td, {}]/(cf[cr[[2]]] Times @@ ((syms /. Thread[syms -> Table[td[[1, i]]^(1/td[[2, i]]), {i, Length[syms]}]])^cr[[1]]))]]]];
  (* the argument as it stands when no candidate is smaller and it is
     canonical, or a quotient of two elements of the function field (every
     radical to a power strictly between 0 and 1): the normal form of a
     radical denominator is over its norm, and such a quotient can be half
     its size.  A spelling with a negative power of a radical is respelled. *)
  If[LeafCount[a] <= Min[LeafCount /@ cands] && (canonicalArgQ[a /. back, x] || clQuotientArgQ[a /. back, x]), a,
    First[SortBy[cands, LeafCount]]]];

clQuotientArgQ::usage = "clQuotientArgQ[a, x] is True when the argument a is a quotient of two elements of the function field written in its basis: every radical of x in its numerator and denominator to a power strictly between 0 and 1.";
clQuotientArgQ[a_, x_Symbol] := AllTrue[Cases[{Numerator[a], Denominator[a]}, Power[b_, r_Rational] /; !FreeQ[b, x], {0, Infinity}], 0 < #[[2]] < 1 &];
