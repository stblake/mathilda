(* ::Package:: *)

(* ========================================================================== *)
(* Hypertangent.m -- tangent and hyperbolic-tangent monomials, natively.      *)
(*                                                                            *)
(* A hypertangent monomial t over k has D t = a (1 + sigma t^2), a in k:     *)
(* t = Tan[u] (sigma = +1, a = u') or t = Tanh[u] (sigma = -1, a = u').  It   *)
(* is NONLINEAR (deg_t D t = 2), and its special polynomial 1 + sigma t^2      *)
(* divides D t ([B] Def 1.3; Bronstein, Symbolic Integration I, Sec 5.10).    *)
(* Without this module the front end rewrote every trigonometric head with    *)
(* TrigToExp, so Tan became two complex exponentials and Tanh a rational      *)
(* function of E^(2u); the answers came back in exponentials.  Here the       *)
(* integrand is first tried with Tan/Tanh kept as monomials of the tower      *)
(* (Tower.m kinds "Tan" and "Tanh", under the flag brNativeTan), and the      *)
(* TrigToExp route stays as the fallback for everything this declines.       *)
(*                                                                            *)
(* 1. Radical-free: Integrate`RischTranscendental on the native integrand,    *)
(*    whose C tower has hypertangent monomials (risch_hypertangent.c:         *)
(*    IntegrateHypertangent / IntegrateHypertanh, risch_coupled.c), with       *)
(*    Risch`ElementaryIntegralQ for the certificate.                          *)
(*                                                                            *)
(* 2. Shape B (a radical Y^m = G(x) below a hypertangent theta, kernel        *)
(*    arguments free of Y), the component method for c Y, D Y = s Y:          *)
(*    - Hermite reduction at the normal places and Rothstein-Trager over      *)
(*      k0 = k(Y) are derivation-generic (Risch`SplitSquarefreeFactor sees    *)
(*      1 + sigma t^2 as special through the tower rules);                    *)
(*    - the REDUCED part (denominator a power of the special polynomial),     *)
(*      brHTReduced: at a root alpha of 1 + sigma t^2 (t = I with its         *)
(*      conjugate for Tan, t = +-1 for Tanh) and the top multiplicity m,      *)
(*        D(b Y/(t - alpha)^m) = [D b + (s - m lambda) b] Y/(t - alpha)^m,    *)
(*      lambda = D t/(t - alpha) in k[t], so the leading coefficient is the   *)
(*      Risch DE  D b + (s - m lambda(alpha)) b = w  over k(alpha)  ([B]      *)
(*      Sec 5.10 eq. (5.20) for Tan, written over k(i) as in Ch. 8.1; for     *)
(*      Tanh two real equations).  "NoSolution" (certified) proves the        *)
(*      component non-elementary: a logarithm of a function with zeros or     *)
(*      poles only at the special places is (t - alpha)^e v, v in k0, whose   *)
(*      logarithmic derivative has no pole at t = alpha;                     *)
(*    - the POLYNOMIAL part, brHTPolyPart.  With q = Sum_{j<n} b_j t^j,       *)
(*        [t^j] (D q + s q) = D b_j + s b_j + sigma (j-1) a b_(j-1)           *)
(*                          + (j+1) a b_(j+1),                                *)
(*      so for deg p = n the coefficients b_(n-1), ..., b_1 follow by         *)
(*      DIVISION (deg D t = 2: there is no cancellation case above degree 0), *)
(*      the t^1 equation is a consistency condition, and the t^0 coefficient  *)
(*      is integrated one level down.  A failed t^1 condition is a            *)
(*      certificate: no logarithm contributes a weight-1 t^1 term (D log of   *)
(*      (t - alpha)^e v is e lambda + D v/v, weight 0 plus an element of k0). *)
(*                                                                            *)
(* 3. Shape A with ONE hypertangent kernel and nothing else of x:             *)
(*    f = h(t) D t, h algebraic in t, integrated by the substitution t =      *)
(*    Tan[u] (brHTKernelSubstitution): Bronstein/Trager in t, back-           *)
(*    substituted.  When u is rational in x, x is algebraic over C(ArcTan t)  *)
(*    (resp. ArcTanh t), so a certificate in t is one for f.                  *)
(*                                                                            *)
(* Everything else with a hypertangent (Shape A with more of x, a radical in  *)
(* a kernel, two hypertangents below a radical) throws a Decline, and the     *)
(* caller falls back to TrigToExp.  Every answer is verified against the      *)
(* user's integrand (antiderivativeQ: PossibleZeroQ of D[F, x] - f).          *)
(* ========================================================================== *)

brNativeTan::usage = "brNativeTan is True (in a Block) while the native route integrates: brCheckHeads then admits Tan, Tanh, Cot and Coth, and brKernelsToSymbols adds them as hypertangent monomials on top of the tower. It has no value otherwise.";

brHTKindQ::usage = "brHTKindQ[kind] is True for the hypertangent tower kinds \"Tan\" (D t = a (1 + t^2)) and \"Tanh\" (D t = a (1 - t^2)).";
brHTKindQ[kind_] := MemberQ[{"Tan", "Tanh"}, kind];

brHTSigma::usage = "brHTSigma[kind] is sigma of the special polynomial 1 + sigma t^2: 1 for \"Tan\", -1 for \"Tanh\".";
brHTSigma["Tan"] = 1;
brHTSigma["Tanh"] = -1;

brHTEta::usage = "brHTEta[T] is a = D theta/(1 + sigma theta^2), an element of k, for the hypertangent top monomial theta of the tower record T.";
brHTEta[T_Association] := With[{d = Last[T["rules"]][[2]], th = T["theta"]},
  Together[d/(1 + brHTSigma[T["kind"]] th^2)]];

(* -------------------------------------------------------------------------- *)
(* Front end: normal form and eligibility.                                    *)
(* -------------------------------------------------------------------------- *)

brNativeTrigNormalize::usage = "brNativeTrigNormalize[f] rewrites f toward tangents, by identities that hold wherever both sides are defined: an even power of Sec, Cos, Sech or Cosh -> a power of 1 + Tan[u]^2 or 1 - Tanh[u]^2 (Sec^2 = 1 + Tan^2, Sech^2 = 1 - Tanh^2). Cot and Coth are kept (1/Tan[u] evaluates back to Cot[u]); the tower reads Cot[u] as 1/Tan[u] (brHTKernelRules).";
brNativeTrigNormalize[f_] := f /. {
    Power[Sec[u_], n_Integer?EvenQ] :> (1 + Tan[u]^2)^(n/2),
    Power[Cos[u_], n_Integer?EvenQ] :> (1 + Tan[u]^2)^(-n/2),
    Power[Csc[u_], n_Integer?EvenQ] :> (1 + 1/Tan[u]^2)^(n/2),
    Power[Sin[u_], n_Integer?EvenQ] :> (1 + 1/Tan[u]^2)^(-n/2),
    Power[Sech[u_], n_Integer?EvenQ] :> (1 - Tanh[u]^2)^(n/2),
    Power[Cosh[u_], n_Integer?EvenQ] :> (1 - Tanh[u]^2)^(-n/2)};

brNativeTrigQ::usage = "brNativeTrigQ[g, x] is True when the normalised integrand g can be integrated with its tangents as monomials: its only trigonometric or hyperbolic heads are Tan and Tanh, at most one argument each (Tan[2 x] beside Tan[x] is algebraic over it), every argument free of Tan and Tanh (a radical in an argument is left to the kernel substitution; the tower declines it), no logarithm or exponential of a tangent, no complex constant (the constant field stays Q, so 1 + t^2 is irreducible), and no exponential beside a Tanh (Tanh[u] is rational in E^(2 u)).";
brNativeTrigQ[g_, x_Symbol] := Module[{tans, tanhs, others},
  others = DeleteCases[brElementaryUnimplementedHeads[], Tan | Tanh | Cot | Coth];
  tans = Union[Cases[g, (Tan | Cot)[a_] /; !FreeQ[a, x] :> a, {0, Infinity}]];
  tanhs = Union[Cases[g, (Tanh | Coth)[a_] /; !FreeQ[a, x] :> a, {0, Infinity}]];
  And[
    tans =!= {} || tanhs =!= {},
    Length[tans] <= 1, Length[tanhs] <= 1,
    FreeQ[g, others], FreeQ[g, _Complex],
    FreeQ[g, (Tan | Tanh | Cot | Coth)[a_] /; FreeQ[a, x]],
    AllTrue[Join[tans, tanhs], FreeQ[#, Tan | Tanh | Cot | Coth] &],
    FreeQ[Cases[g, Log[a_] :> a, {0, Infinity}], Tan | Tanh | Cot | Coth],
    FreeQ[Cases[g, Power[E, a_] :> a, {0, Infinity}], Tan | Tanh | Cot | Coth],
    tanhs === {} || FreeQ[g, Power[E, a_] /; !FreeQ[a, x]]]];

(* -------------------------------------------------------------------------- *)
(* Tower: the hypertangent monomials go on top of the Log/Exp tower.          *)
(* -------------------------------------------------------------------------- *)

brHTAddKernels::usage = "brHTAddKernels[f, x, monos] adds the Tan/Tanh kernels of f (in x and the symbols of monos) as hypertangent monomials on top of the tower (kinds \"Tan\", \"Tanh\"): {f', monos'}. A kernel whose argument is not rational in the tower is a Decline (TrigToExp takes it).";
brHTAddKernels[f0_, x_Symbol, monos0_List] := Module[{f = f0, monos = monos0, vars, ks, t},
  vars = Prepend[#["sym"] & /@ monos, x];
  ks = Union[Cases[f, (hd : Tan | Tanh | Cot | Coth)[a_] /; brDependsQ[a, vars] :>
    (hd /. {Cot -> Tan, Coth -> Tanh})[a], {0, Infinity}]];
  Do[
    If[!brRationalInQ[First[k], vars] || brRadicalQ[First[k], vars],
      throwDecline["Hypertangent: a tangent whose argument is not rational in the tower (left to TrigToExp)"]];
    {monos, t} = brAddMonomial[x, monos, ToString[Head[k]], Together[First[k]], k /. brBack[monos]];
    f = f /. brHTKernelRules[k, t],
    {k, ks}];
  {f, monos}];

brHTKernelRules::usage = "brHTKernelRules[k, t] are the rules that write the kernel k = Tan[u] (or Tanh[u]) and its reciprocal Cot[u] (Coth[u]) in the symbol t: {Tan[u] -> t, Cot[u] -> 1/t}.";
brHTKernelRules[k_, t_] := With[{u = First[k]},
  If[Head[k] === Tan, {Tan[u] -> t, Cot[u] -> 1/t}, {Tanh[u] -> t, Coth[u] -> 1/t}]];

brHTTowerCheck::usage = "brHTTowerCheck[T] throws a Decline (the caller falls back to TrigToExp, so it is no verdict and no gap of the decided class) unless the hypertangent monomials of the tower record T are in a shape this module integrates: radical-free (the C transcendental integrator), or Shape B with ONE hypertangent, the top monomial.";
brHTTowerCheck[T_Association] := Module[{ks = T["kinds"], n},
  n = Count[ks, k_ /; brHTKindQ[k]];
  If[n === 0, Return[True]];
  Which[
    MemberQ[{"Rational", "Transcendental"}, T["shape"]], True,
    T["shape"] === "B" && n === 1 && brHTKindQ[Last[ks]], True,
    T["shape"] === "A",
      throwDecline["Hypertangent: a radicand involving a tangent monomial beside other functions of x (Shape A over a hypertangent; left to TrigToExp)"],
    True,
      throwDecline["Hypertangent: a tangent monomial in a tower shape not yet supported natively (" <> ToString[T["shape"]] <> "; left to TrigToExp)"]]];

(* -------------------------------------------------------------------------- *)
(* Shape B: the component c Y over a hypertangent theta.                      *)
(* -------------------------------------------------------------------------- *)

brHTSpecialFactor::usage = "brHTSpecialFactor[TB, den] is {ps, d}: den = ps d with ps the special part of the polynomial den in theta (the full power of 1 + theta^2 for Tan, of theta - 1 and theta + 1 for Tanh) and d its normal part.";
brHTSpecialFactor[TB_Association, den0_] := Module[{th = TB["theta"], den = Expand[den0], ps = 1, fs, guard},
  fs = If[TB["kind"] === "Tan", {1 + th^2}, {th - 1, th + 1}];
  Do[
    guard = 0;
    While[!FreeQ[den, th] && Together[PolynomialRemainder[den, p, th]] === 0,
      den = Expand[Together[PolynomialQuotient[den, p, th]]]; ps = ps p;
      If[++guard > 1000, throwInternal["brHTSpecialFactorBound"]]],
    {p, fs}];
  {ps, den}];

brHTSplitRemainder::usage = "brHTSplitRemainder[TB, r] splits the Hermite remainder r in k(theta) (normal denominator squarefree, theta hypertangent) as r = P + a/d + S/ps: P in k[theta] given as {{j, e_j}, ...}, d the normal part of the denominator with deg a < deg d, ps the special part with deg S < deg ps. It returns <|\"L\" -> {{j, e_j}, ...}, \"a\" -> a, \"d\" -> d, \"S\" -> S/ps|>.";
brHTSplitRemainder[TB_Association, r0_] := Module[{th = TB["theta"], r = Together[r0], A, den, ps, d, a, R2, qr, cl, P, S},
  If[r === 0, Return[<|"L" -> {}, "a" -> 0, "d" -> 1, "S" -> 0|>]];
  A = Expand[Numerator[r]]; den = Expand[Denominator[r]];
  {ps, d} = brHTSpecialFactor[TB, den];
  If[FreeQ[d, th],
    a = 0; R2 = Together[A/d]; d = 1,
    a = brHermiteSolve[TB, A, ps, d];                     (* a ps == A (mod d), deg a < deg d *)
    R2 = Together[(A - a ps)/d]];
  If[!FreeQ[Denominator[R2], th], throwInternal["brHTSplitNotExact", <|"r" -> r0|>]];
  If[FreeQ[ps, th],
    P = R2; S = 0,
    qr = PolynomialQuotientRemainder[Expand[Numerator[R2]], Expand[ps], th];
    P = Together[qr[[1]]/Denominator[R2]]; S = Together[qr[[2]]/(Denominator[R2] ps)]];
  P = Together[P];
  cl = If[P === 0, {}, CoefficientList[Expand[Numerator[P]], th]];
  <|"L" -> Select[Table[{j - 1, Together[cl[[j]]/Denominator[P]]}, {j, Length[cl]}], #[[2]] =!= 0 &],
    "a" -> a, "d" -> d, "S" -> S|>];

brHTConj::usage = "brHTConj[e] is the complex conjugate of e over the real field k (its symbols are real): every complex constant conjugated.";
brHTConj[e_] := e /. Complex[u_, v_] :> Complex[u, -v];

brHTReduced::usage = "brHTReduced[TB, cv, S] integrates the reduced part S Y (S in k(theta), denominator a power of the special polynomial) of a weight-1 component: <|\"Alg\" -> q, \"Poly\" -> P|> with S Y = D(q Y) + P Y, q in k(theta) and P in k[theta]. Each pole order is removed by one Risch DE over k(alpha) (see the header); a certified \"no solution\" throws NonElementary.";
brHTReduced[TB_Association, cv_Association, S0_] := Module[
  {th = TB["theta"], kind = TB["kind"], s = cv["s"], TL = brShapeBRest[TB], a = brHTEta[TB], h = Together[S0],
   alg = 0, guard = 0, den, num, mm, Q, w, b, q, roots, alpha, lam, p, Dth = Last[TB["rules"]][[2]]},
  If[h === 0, Return[<|"Alg" -> 0, "Poly" -> 0|>]];
  roots = If[kind === "Tan", {I}, {1, -1}];
  Do[
    p = If[kind === "Tan", 1 + th^2, th - alpha];
    lam = Together[If[kind === "Tan", Dth/(th - I), Dth/(th - alpha)]] /. th -> alpha;
    While[True,
      If[++guard > 200, throwInternal["brHTReducedBound"]];
      h = Together[h];
      den = Expand[Denominator[h]]; num = Expand[Numerator[h]];
      mm = 0; Q = den;
      While[!FreeQ[Q, th] && Together[PolynomialRemainder[Q, p, th]] === 0,
        Q = Expand[Together[PolynomialQuotient[Q, p, th]]]; mm++];
      If[mm === 0, Break[]];
      (* the leading coefficient at theta = alpha: [h (theta - alpha)^mm](alpha) *)
      w = Together[(num /. th -> alpha)/((Q /. th -> alpha) If[kind === "Tan", (2 I)^mm, 1])];
      b = brShapeBRDE[TL, Together[s - mm lam], w,
        "no algebraic part at a special place of the tangent: the Risch DE D b + (s - m lambda) b = w has no solution over the base"];
      (* Tan: q = b/(theta - I)^m + conj(b)/(theta + I)^m, put over the real
         denominator (1 + theta^2)^m |bd|^2 so that Expand cancels every I *)
      q = If[kind === "Tan",
        With[{bn = Numerator[Together[b]], bd = Denominator[Together[b]]},
          Together[Expand[bn brHTConj[bd] (th + I)^mm + brHTConj[bn] bd (th - I)^mm]/
                   (Expand[bd brHTConj[bd]] (1 + th^2)^mm)]],
        Together[b/(th - alpha)^mm]];
      If[!FreeQ[q, _Complex], throwInternal["brHTReducedNotReal", <|"q" -> q|>]];
      alg = alg + q;
      h = Together[h - (brD[TB, q] + s q)]],
    {alpha, roots}];
  If[!FreeQ[Denominator[h], th], throwInternal["brHTReducedNotPolynomial", <|"h" -> h|>]];
  <|"Alg" -> Together[alg], "Poly" -> h|>];

brHTPolyPart::usage = "brHTPolyPart[TB, cv, L, Y] integrates the weight-1 polynomial Sum_j e_j theta^j Y (L = {{j, e_j}, ...}, theta hypertangent) over the tower TB: b_(n-1), ..., b_1 by division top down, the theta^1 coefficient a consistency condition (NonElementary when it fails), the theta^0 coefficient by the component method one level down. It returns a component result.";
brHTPolyPart[TB_Association, cv_Association, L_List, Y_Symbol] := Module[
  {th = TB["theta"], s = cv["s"], TL = brShapeBRest[TB], a = brHTEta[TB], sg = brHTSigma[TB["kind"]], es, n, b, cond, e0, alg},
  If[L === {}, Return[brShapeBResult[0, {}, 0, Y]]];
  es = Association[Rule @@@ L];
  If[Min[First /@ L] < 0, throwInternal["brHTNegativePower"]];
  n = Max[First /@ L];
  (* b_(n+1) = b_(n+2) = 0: the theta^1 condition reads b_2 also when n = 0 (a
     missing key there made Missing[...] =!= 0 a false certificate, v0.6929) *)
  b = Association[Table[j -> 0, {j, 0, n + 2}]];
  Do[
    b[j - 1] = Together[(Lookup[es, j, 0] - (brD[TB, b[j]] + s b[j]) - (j + 1) a b[j + 1])/(sg (j - 1) a)],
    {j, n, 2, -1}];
  cond = Together[Lookup[es, 1, 0] - (brD[TB, b[1]] + s b[1]) - 2 a b[2]];
  If[cond =!= 0,
    throwNonElementary["no algebraic part: the theta^1 coefficient of a weight-1 polynomial over a tangent monomial cannot be matched (no logarithm contributes there)"]];
  e0 = Together[Lookup[es, 0, 0] - a b[1]];
  alg = Sum[b[j] th^j, {j, 1, n}];
  brShapeBJoin[brShapeBResult[Together[alg] Y, {}, 0, Y], brShapeBComponent[TL, cv, e0, Y]]];

brHTComponent::usage = "brHTComponent[TB, cv, c, Y] integrates the component c Y over the hypertangent top monomial of TB (brShapeBTop form): Hermite at the normal places, Rothstein-Trager over k0, the reduced part at the special places and the polynomial part (see the header). A component result, or a throw.";
brHTComponent[TB_Association, cv_Association, c_, Y_Symbol] := Module[{hr, sp, lp, lau, extra, red, poly, pr},
  hr = brHermiteReduce[TB, cv, c];
  sp = brHTSplitRemainder[TB, hr["Remainder"]];
  lp = brShapeBLogPart[TB, cv, sp["a"], sp["d"], Y];
  lau = brShapeBLaurent[TB, cv, lp["Rem"]];
  If[AnyTrue[First /@ lau[[1]], # < 0 &], throwInternal["brHTLogRemainderNotPolynomial"]];
  extra = If[Together[lau[[2]]] === 0, 0,
    brFromSurface[TB, brIntegrateTranscendental[brToSurface[TB, -lau[[2]]], TB["x"]]]];
  red = brHTReduced[TB, cv, sp["S"]];
  pr = Together[red["Poly"]];
  poly = Normal[Merge[{Association[Rule @@@ sp["L"]], Association[Rule @@@ lau[[1]]],
      Association[If[pr === 0, {}, MapIndexed[(#2[[1]] - 1) -> Together[#1/Denominator[pr]] &,
        CoefficientList[Expand[Numerator[pr]], TB["theta"]]]]]}, Together[Total[#]] &]];
  poly = Select[List @@@ poly, #[[2]] =!= 0 &];
  brShapeBJoin[
    brShapeBResult[Together[hr["Algebraic"] + red["Alg"]] Y, lp["Logs"], extra, Y],
    brHTPolyPart[TB, cv, poly, Y]]];

(* -------------------------------------------------------------------------- *)
(* Shape A, one kernel: the substitution t = Tan[u].                          *)
(* -------------------------------------------------------------------------- *)

brHTKernelSubstitution::usage = "brHTKernelSubstitution[g, x] integrates g = h(theta) D theta for the ONE hypertangent kernel theta = Tan[u] or Tanh[u] of g (h algebraic in t and free of x) by Bronstein/Trager in t: the antiderivative G(theta), verified in t and against g; {\"not elementary\", reason} when the integral in t is certified non-elementary and u is rational in x (x is then algebraic over C(ArcTan t), resp. C(ArcTanh t), so an elementary integral of g would give one in t); None otherwise.";
brHTKernelSubstitution[g_, x_Symbol] := Module[{ks, k, u, t = Bronstein`Private`brHTt, Dth, h, G},
  If[!FreeQ[g, t], Return[None]];
  ks = Union[Cases[g, (hd : Tan | Tanh | Cot | Coth)[a_] /; !FreeQ[a, x] :>
    (hd /. {Cot -> Tan, Coth -> Tanh})[a], {0, Infinity}]];
  If[Length[ks] =!= 1, Return[None]];
  k = First[ks]; u = First[k];
  Dth =Together[D[u, x] (1 + brHTSigma[ToString[Head[k]]] t^2)];
  h = Quiet[Together[(g /. brHTKernelRules[k, t])/Dth]];
  If[!FreeQ[h, x] || FreeQ[h, t] || !FreeQ[h, Tan | Tanh | Cot | Coth | Log | Power[E, _]], Return[None]];
  (* the whole cascade in t first (its real ArcTan/Log forms: Int Sqrt[t]/(1 + t^2)
     in 0.01 s), then this method in t, whose RootSum answers and certificates
     are kept *)
  G = Quiet[Internal`CPUTimeConstrained[Integrate[h, t], brOption["KernelSubstitutionTime"], $Failed]];
  If[G === $Failed || ListQ[G] || !FreeQ[G, Integrate | Inactive] || !brElementaryAnswerQ[G] ||
      !antiderivativeQ[h, G, t],
    G = Quiet[Internal`CPUTimeConstrained[BronsteinIntegrate[h, t], 4 brOption["KernelSubstitutionTime"], $Failed]]];
  Which[
    MatchQ[G, {"not elementary", _String}] && brRationalInQ[u, {x}],
      {"not elementary", "Hypertangent kernel substitution: " <> G[[2]]},
    G === $Failed || ListQ[G] || !FreeQ[G, Integrate | Inactive] || !brElementaryAnswerQ[G /. RootSum[__] -> 0], None,
    !antiderivativeQ[h, G, t], None,
    (* the construction, exactly: g is h(theta) D theta *)
    Together[h D[u, x] (1 + brHTSigma[ToString[Head[k]]] t^2) - (g /. brHTKernelRules[k, t])] =!= 0, None,
    True, G /. t -> k]];

(* -------------------------------------------------------------------------- *)
(* Entry point.                                                               *)
(* -------------------------------------------------------------------------- *)

brNativeTrigIntegrate::usage = "brNativeTrigIntegrate[f, x] integrates the trigonometric integrand f with its tangents as hypertangent monomials (see the header): a verified antiderivative, {\"not elementary\", reason} (a certificate), or None when the native route does not decide (the caller then rewrites with TrigToExp).";
brNativeTrigIntegrate[f_, x_Symbol] := Module[{g = brNativeTrigNormalize[f], F, q, r},
  If[!brNativeTrigQ[g, x], Return[None]];
  If[FreeQ[g, Power[b_, _Rational] /; !FreeQ[b, x]],
    (* radical-free: the C transcendental integrator's hypertangent towers *)
    F = Quiet[Integrate`RischTranscendental[g, x]];
    If[FreeQ[F, Integrate`RischTranscendental] && FreeQ[F, brNonElementaryHeads[]] && antiderivativeQ[f, F, x],
      Return[F]];
    q = Quiet[Risch`ElementaryIntegralQ[g, x]];
    If[q === False, Return[{"not elementary", "transcendental part has no elementary integral (Risch, hypertangent tower)"}]];
    Return[None]];
  r = brHTKernelSubstitution[g, x];
  If[MatchQ[r, {"not elementary", _}], Return[r]];
  If[r =!= None && antiderivativeQ[f, r, x], Return[r]];
  r = Block[{brNativeTan = True, tragerConstantI = False, tragerAlgConstants = brAlgConstantsOf[g],
             tragerParams = tragerParamsOf[g, x]},
    brCatch[brParamFieldCheck[]; brIntegrateBody[g, x]]];
  Which[
    !brFailQ[r] && antiderivativeQ[f, r, x], Return[r],
    brFailQ[r] && First[brFailTag[r]] === "NonElementary", Return[failToList[r]]];
  (* terms over different radicals (Sqrt[x] + Sqrt[Tan[x]]): group by group, each
     group through BronsteinIntegrate (native first); the split is linearity, so
     its answer or its certificate is one for f *)
  If[brFailQ[r] && MemberQ[{"Incomplete", "Unimplemented"}, First[brFailTag[r]]],
    r = Block[{tragerConstantI = False, tragerAlgConstants = brAlgConstantsOf[g], tragerParams = tragerParamsOf[g, x]},
      brSupportSplitIntegrate[g, x]];
    Which[
      MatchQ[r, {"not elementary", _}], Return[r],
      r =!= None && !ListQ[r] && antiderivativeQ[f, r, x], Return[r]]];
  None];
