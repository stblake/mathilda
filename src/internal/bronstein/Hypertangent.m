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
(* 4. Shape A over a hypertangent theta with more of x: the algebraic part,   *)
(*    D b + s b = c over k(theta), by the C Risch DE with the tangent at the  *)
(*    top of its tower (brHTShapeA; its NoCancel3 / CancelTan case).  Shape B *)
(*    takes any number of hypertangents (brHTComponent at every such level);  *)
(*    a radical in a tangent's argument on a genus-0 curve is parametrised    *)
(*    away (brGenus0Flatten), the tangent then native in the parameter.       *)
(*                                                                            *)
(* 5. Front-end identities that keep the tower a tower of monomials:          *)
(*    multiple angles over one kernel (brHTDependentRewrite), a Tanh rational *)
(*    in an exponential of f (brHTTanhExpRewrite), sines and cosines of even  *)
(*    degree (brHTParityRewrite); complex constants split into real and       *)
(*    imaginary parts (brHTComplexSplit).                                     *)
(*                                                                            *)
(* 6. Everything the native tower declines (a logarithmic part in Shape A,    *)
(*    two tangents in a radicand, a genus-1 radical in an argument, Log/Exp  *)
(*    of a tangent beside a radical): the Moebius exponential                 *)
(*    (brHTMoebiusIntegrate).  theta = E^(2 i u) = (1 + i t)/(1 - i t), so    *)
(*    k(i)(t) = k(i)(theta) and the special places t = +-i are theta = 0, oo: *)
(*    Bronstein's exponential case decides, its answer is written back in the *)
(*    tangents and presented real.  TrigToExp only after that.               *)
(*                                                                            *)
(* Every answer is verified against the user's integrand (antiderivativeQ:    *)
(* PossibleZeroQ of D[F, x] - f).                                             *)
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

brHTParityRewrite::usage = "brHTParityRewrite[g, x] writes the sines and cosines of one argument u in the tangent when they occur with even total degree: Sin[u] -> Tan[u] c, Cos[u] -> c, Sec[u] -> 1/c, Csc[u] -> 1/(Tan[u] c), and when the numerator and denominator of the result (over a common denominator) hold c only to even powers, c^2 -> 1/(1 + Tan[u]^2) (Sin[x] Cos[x] -> Tan[x]/(1 + Tan[x]^2)); likewise Sinh, Cosh, Sech, Csch with Tanh and c^2 -> 1/(1 - Tanh[u]^2). An identity wherever both sides are defined; g unchanged for an argument with an odd power (Sin[x] alone is not rational in Tan[x]). Bounded by 2 s of Together per argument.";
brHTParityRewrite[g0_, x_Symbol] := Module[{g = g0},
  Do[
    Module[{hs = spec[[1]], tn = spec[[2]], sg = spec[[3]], us},
      us = Union[Cases[g, (h_Symbol)[a_] /; MemberQ[hs, h] && !FreeQ[a, x] :> a, {0, Infinity}]];
      Do[
        Module[{c = Unique["Bronstein`Private`brHTc"], w = Unique["Bronstein`Private`brHTw"], e, num, den},
          e = Quiet[Internal`CPUTimeConstrained[
            Together[g /. {hs[[1]][u] -> tn[u] c, hs[[2]][u] -> c, hs[[3]][u] -> 1/c, hs[[4]][u] -> 1/(tn[u] c)}], 2, $Failed]];
          If[e =!= $Failed,
            num = Expand[Numerator[e]] /. Power[c, n_Integer?EvenQ] :> w^(n/2);
            den = Expand[Denominator[e]] /. Power[c, n_Integer?EvenQ] :> w^(n/2);
            If[FreeQ[{num, den}, c], g = Together[(num/den) /. w -> 1/(1 + sg tn[u]^2)]]]],
        {u, us}]],
    {spec, {{{Sin, Cos, Sec, Csc}, Tan, 1}, {{Sinh, Cosh, Sech, Csch}, Tanh, -1}}}];
  g];

brNativeTrigQ::usage = "brNativeTrigQ[g, x] is True when the normalised integrand g can be integrated with its tangents as monomials: its only trigonometric or hyperbolic heads are Tan and Tanh, their arguments free of Tan and Tanh and pairwise independent (no Q-linear relation between the derivatives of the arguments of one kind: Tan[2 x] beside Tan[x] is rational in it, and is rewritten first by brHTDependentRewrite), no complex constant (the constant field stays Q, so 1 + t^2 is irreducible; brHTComplexSplit takes the real and imaginary parts apart first), and no exponential E^a beside a Tanh[v] with a/(2 v) rational (Tanh[v] is then rational in it; brHTTanhExpRewrite). Logarithms and exponentials of a tangent are admitted (Log[Tan[x]]: a logarithm over the hypertangent).";
brNativeTrigQ[g_, x_Symbol] := Module[{tans, tanhs, others, exps},
  others = DeleteCases[brElementaryUnimplementedHeads[], Tan | Tanh | Cot | Coth];
  tans = Union[Cases[g, (Tan | Cot)[a_] /; !FreeQ[a, x] :> a, {0, Infinity}]];
  tanhs = Union[Cases[g, (Tanh | Coth)[a_] /; !FreeQ[a, x] :> a, {0, Infinity}]];
  exps = Union[Cases[g, Power[E, a_] /; !FreeQ[a, x] :> a, {0, Infinity}]];
  And[
    tans =!= {} || tanhs =!= {},
    FreeQ[g, others], FreeQ[g, _Complex],
    FreeQ[g, (Tan | Tanh | Cot | Coth)[a_] /; FreeQ[a, x]],
    AllTrue[Join[tans, tanhs], FreeQ[#, Tan | Tanh | Cot | Coth] &],
    brHTIndependentQ[tans, x], brHTIndependentQ[tanhs, x],
    !AnyTrue[tanhs, Function[v, AnyTrue[exps, brHTRationalNumberQ[Together[#/(2 v)]] &]]]]];

brHTRationalNumberQ::usage = "brHTRationalNumberQ[r] is True for an explicit nonzero rational number r.";
brHTRationalNumberQ[r_] := MatchQ[r, _Integer | _Rational] && r =!= 0;

brHTCoefficientMatrix::usage = "brHTCoefficientMatrix[es, x] is the matrix of the rational functions es (in x, kernels and parameters) over a common denominator, on the monomials of their numerators (kernels, radicals, parameters and the imaginary unit treated as independent variables): column j holds the coefficients of es[[j]], so a Q-linear relation between the es is a null vector of it. None when a coefficient is not a rational number.";
brHTCoefficientMatrix[es_List, x_Symbol] := Module[{den, nums, atoms, ph, vars, rules, mons},
  den = PolynomialLCM @@ (Denominator[Together[#]] & /@ es);
  (* a Gaussian coefficient p + q i as p + q ii: {1, i} is a Q-basis *)
  nums = Expand[Together[# den] /. Complex[p_, q_] :> p + q Bronstein`Private`brHTii] & /@ es;
  (* kernels, radicals and other compound atoms as opaque variables *)
  atoms = DeleteDuplicates[Cases[nums, e_ /; !AtomQ[e] && !FreeQ[e, x] &&
      !MatchQ[e, _List | _Plus | _Times | Power[_, _Integer]], {0, Infinity}]];
  ph = Table[Unique["Bronstein`Private`brHTv"], {Length[atoms]}];
  nums = Expand[nums /. Thread[atoms -> ph]];
  vars = Variables[nums];
  rules = If[vars === {}, {{} -> #} & /@ nums, CoefficientRules[#, vars] & /@ nums];
  If[!AllTrue[Flatten[Last /@ Flatten[rules]], MatchQ[#, _Integer | _Rational] &], Return[None]];
  mons = Union[Flatten[First /@ # & /@ rules, 1]];
  Table[Replace[mo, Append[rules[[j]], _ -> 0]], {mo, mons}, {j, Length[es]}]];

brHTIndependentQ::usage = "brHTIndependentQ[us, x] is True when the tangent arguments us (all of Tan, or all of Tanh) give algebraically independent kernels: no Q-linear relation Sum r_i D u_i = 0 (by the structure theorem for tangents, Tan[u_i] are algebraically dependent over the constants exactly when such a relation exists, i.e. Sum r_i u_i is constant). Decided exactly as the null space over Q of brHTCoefficientMatrix of the derivatives; False when that is not decidable here (a non-rational coefficient).";
brHTIndependentQ[us_List, x_Symbol] := Module[{ds, mat},
  If[Length[us] <= 1, Return[True]];
  ds = Together[D[#, x]] & /@ us;
  If[MemberQ[ds, 0], Return[False]];
  mat = brHTCoefficientMatrix[ds, x];
  mat =!= None && NullSpace[mat] === {}];

brHTIntegerCombination::usage = "brHTIntegerCombination[a, es, x] is {n_1, ..., n_k}, integers with a - Sum n_j es_j free of x (D a = Sum n_j D es_j, solved exactly over Q through brHTCoefficientMatrix), or None.";
brHTIntegerCombination[a_, es_List, x_Symbol] := Module[{ds = Together[D[#, x]] & /@ Prepend[es, a], mat, ns},
  mat = brHTCoefficientMatrix[ds, x];
  If[mat === None, Return[None]];
  ns = Select[NullSpace[mat], #[[1]] =!= 0 &];
  If[ns === {}, Return[None]];
  ns = -Rest[First[ns]]/First[First[ns]];
  If[AllTrue[ns, IntegerQ] && FreeQ[Together[a - ns . es], x], ns, None]];

(* -------------------------------------------------------------------------- *)
(* Front end rewrites that keep the tower a tower of monomials (the structure  *)
(* theorem), and the complex-constant split.  Each is an identity.           *)
(* -------------------------------------------------------------------------- *)

brHTMultipleAngle::usage = "brHTMultipleAngle[n, T, kind] is Tan[n w] (kind \"Tan\") or Tanh[n w] (kind \"Tanh\") as a rational function of T = Tan[w] (resp. Tanh[w]), n a nonzero integer: with p = 1 + i T, q = 1 - i T (p = 1 + T, q = 1 - T for Tanh), E^(2 i w) = p/q (E^(2 w) = p/q), so Tan[n w] = -i (p^n - q^n)/(p^n + q^n) and Tanh[n w] = (p^n - q^n)/(p^n + q^n): identities of meromorphic functions.";
brHTMultipleAngle[n_Integer, T_, kind_String] := Module[{p, q, num, den},
  {p, q} = If[kind === "Tan", {1 + I T, 1 - I T}, {1 + T, 1 - T}];
  num = Expand[p^Abs[n] - q^Abs[n]]; den = Expand[p^Abs[n] + q^Abs[n]];
  Sign[n] Together[If[kind === "Tan", Expand[-I num], num]/den]];

brHTDependentRewrite::usage = "brHTDependentRewrite[g, x] rewrites dependent tangents of g over one kernel: the arguments u_i of Tan/Cot (and separately of Tanh/Coth) whose ratios are rational numbers are grouped, w = g0 u_1 with g0 the gcd of the ratios (so u_i = n_i w, n_i integers), and every Tan[u_i] becomes brHTMultipleAngle[n_i, Tan[w], \"Tan\"] (Cot its reciprocal). Tan[x] Tan[2 x] -> 2 Tan[x]^2/(1 - Tan[x]^2). Arguments that differ by a constant (Tan[x + 1] beside Tan[x]) are left: their relation needs Tan[1] in the constant field.";
brHTDependentRewrite[g0_, x_Symbol] := Module[{g = g0},
  Do[
    Module[{hds = kd[[1]], kind = kd[[2]], args, groups = {}, pos, rules = {}},
      args = SortBy[Union[Cases[g, (h_Symbol)[a_] /; MemberQ[hds, h] && !FreeQ[a, x] :> a, {0, Infinity}]], LeafCount];
      Do[
        pos = FirstPosition[groups, grp_ /; brHTRationalNumberQ[Together[a/First[grp]]], None, {1}, Heads -> False];
        If[pos === None, AppendTo[groups, {a}], AppendTo[groups[[First[pos]]], a]],
        {a, args}];
      Do[
        If[Length[grp] >= 2,
          Module[{rs = Together[#/First[grp]] & /@ grp, gg, w},
            gg = GCD @@ rs;
            w = Together[gg First[grp]];
            Do[
              With[{n = rs[[i]]/gg, u = grp[[i]]},
                If[n =!= 1,
                  With[{val = brHTMultipleAngle[n, hds[[1]][w], kind]},
                    rules = Join[rules, {hds[[1]][u] -> val, hds[[2]][u] -> Together[1/val]}]]]],
              {i, Length[grp]}]]],
        {grp, groups}];
      If[rules =!= {}, g = g /. rules]],
    {kd, {{{Tan, Cot}, "Tan"}, {{Tanh, Coth}, "Tanh"}}}];
  g];

brHTTanhExpRewrite::usage = "brHTTanhExpRewrite[g, x] writes Tanh[v] (and Coth[v]) as (E^(2 v) - 1)/(E^(2 v) + 1) when E^(2 v) is dependent on the exponentials and logarithms of g: an exponential E^a of g with a/(2 v) rational (Tanh[x] beside E^x), or E^(2 v) reducible over the tower of the Log/Exp kernels of g (Risch`ExpReducible: Tanh[Log[x]] = (x^2 - 1)/(x^2 + 1)). The exponential tower then holds one monomial for both (the structure theorem); an identity. Otherwise g unchanged.";
brHTTanhExpRewrite[g_, x_Symbol] := Module[{vs, exps, lek, tw, dep},
  vs = Union[Cases[g, (Tanh | Coth)[a_] /; !FreeQ[a, x] :> a, {0, Infinity}]];
  If[vs === {}, Return[g]];
  exps = Union[Cases[g, Power[E, a_] /; !FreeQ[a, x] :> a, {0, Infinity}]];
  lek = Union[Cases[g, (Log[a_] | Power[E, a_]) /; !FreeQ[a, x] && FreeQ[a, Tan | Tanh | Cot | Coth], {0, Infinity}]];
  tw = If[lek === {}, None,
    With[{r = brCatch[brKernelsToSymbols[Total[lek], x]]}, If[brFailQ[r], None, r[[2]]]]];
  dep[v_] := Or[
    AnyTrue[exps, brHTRationalNumberQ[Together[#/(2 v)]] &],
    !FreeQ[v, Log],
    tw =!= None && tw =!= {} && With[{vsym = Together[2 v /. ((#["kernel"] -> #["sym"]) & /@ tw)]},
      brRationalInQ[vsym, Prepend[#["sym"] & /@ tw, x]] &&
        With[{st = brCatch[brExpRewrite[x, tw, vsym]]}, !brFailQ[st] && First[st] =!= "new"]]];
  g /. Flatten[If[dep[#], {Tanh[#] -> (E^(2 #) - 1)/(E^(2 #) + 1), Coth[#] -> (E^(2 #) + 1)/(E^(2 #) - 1)}, {}] & /@ vs]];

brHTComplexSplit::usage = "brHTComplexSplit[g, x] is {A, B} with g = A + I B and A, B free of complex constants, when every kernel argument and radicand of g is free of them (so complex conjugation sigma of the constants is an automorphism of K(i) over the real differential field K of g, commuting with D): A = (g + sigma g)/2, B = (g - sigma g)/(2 I). Then g has an elementary integral iff A and B both have (sigma maps an elementary antiderivative F of g to one of sigma g, and A = (g + sigma g)/2), so a certificate for either part is one for g. None otherwise.";
brHTComplexSplit[g_, x_Symbol] := Module[{inner, A, B},
  If[FreeQ[g, _Complex], Return[None]];
  inner = Cases[g, (h_Symbol[a_] /; MemberQ[{Tan, Tanh, Cot, Coth, Log}, h]) | Power[E, a_] | Power[a_, _Rational] :> a, {0, Infinity}];
  If[!FreeQ[inner, _Complex], Return[None]];
  A = Together[(g + brHTConj[g])/2];
  B = Together[(g - brHTConj[g])/(2 I)];
  If[!FreeQ[{A, B}, _Complex] || Together[A + I B - g] =!= 0, Return[None]];
  {A, B}];

(* -------------------------------------------------------------------------- *)
(* Tower: the hypertangent monomials go on top of the Log/Exp tower.          *)
(* -------------------------------------------------------------------------- *)

brHTAddKernels::usage = "brHTAddKernels[f, x, monos] adds the Tan/Tanh kernels of f (in x and the symbols of monos) as hypertangent monomials on top of the tower (kinds \"Tan\", \"Tanh\"): {f', monos'}. A kernel whose argument is not rational in the tower is a Decline (TrigToExp takes it).";
brHTAddKernels[f0_, x_Symbol, monos0_List] := Module[{f = f0, monos = monos0, vars, ks, t},
  (* a logarithm or exponential OF a tangent (Log[Tan[x]], E^Tan[x]) would need
     the tangent below it; the Log/Exp tower was built first, with the tangent
     an opaque atom of its argument and derivative -- not a tower *)
  If[!FreeQ[{#["arg"], #["D"]} & /@ monos, brElementaryUnimplementedHeads[]],
    throwDecline["Hypertangent: a logarithm or exponential of a tangent in a tower with a radical (left to the Moebius exponential route)"]];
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

brHTTowerCheck::usage = "brHTTowerCheck[T] throws a Decline (the caller then takes the Moebius exponential route, brHTMoebiusIntegrate, so it is no verdict and no gap of the decided class) unless the hypertangent monomials of the tower record T are in a shape this module integrates natively: radical-free (the C transcendental integrator), Shape B with any number of hypertangents anywhere in the tower (the component method recurses through brHTComponent at every hypertangent level), or Shape A with ONE hypertangent, theta itself (brHTShapeA, the algebraic part only).";
brHTTowerCheck[T_Association] := Module[{ks = T["kinds"], n},
  n = Count[ks, k_ /; brHTKindQ[k]];
  If[n === 0, Return[True]];
  Which[
    MemberQ[{"Rational", "Transcendental", "B"}, T["shape"]], True,
    T["shape"] === "A" && n === 1 && brHTKindQ[T["kind"]], True,
    T["shape"] === "A",
      throwDecline["Hypertangent: a radicand involving a monomial beside a lower tangent (Shape A; left to the Moebius exponential route)"],
    True,
      throwDecline["Hypertangent: a tangent monomial in a tower shape not integrated natively (" <> ToString[T["shape"]] <> "; left to the Moebius exponential route)"]]];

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
(* Shape A over a hypertangent theta: the algebraic part, natively.            *)
(* -------------------------------------------------------------------------- *)

brHTShapeA::usage = "brHTShapeA[T, f, x] integrates the Shape A integrand f (radicand involving the hypertangent theta) when every component has an algebraic part only: coordinate 0 by the transcendental integrator (the C hypertangent Risch), each component c Y (Y^m = G(theta), D Y = s Y) by the Risch DE D b + s b = c over the whole tower k(theta), solved by Risch`RischDECertified with theta at the top of its tower (s has theta-degree 1 when theta divides G: the NoCancel3 / PolyRischDECancelTan case, Bronstein Sec 6.5-6.6), each solution checked exactly. A component with no such b may still have a logarithmic part, so that is a Decline (the Moebius route decides it), never a certificate. Returns <|\"F\" -> antiderivative, \"verified\" -> False|> (brIntegrateBody verifies it).";
brHTShapeA[T_Association, f_, x_Symbol] := Module[{cf, n, g, a0, total, cc, cv, c, r, b, Y = Unique["Bronstein`Private`brHTY"], Yexpr, rho},
  cf = brCanonicalForm[T];
  n = cf["n"]; g = cf["g"];
  a0 = brToSurface[T, cf["coeffs"][[1]]];
  total = brIntegrateTranscendental[a0, x];
  Do[
    If[cf["coeffs"][[i + 1]] =!= 0,
      cc = brComponentCurve[T, n, g, i];
      If[cc["m"] === 1,
        rho = brToSurface[T, (cf["yexpr"]^i/cc["s"])/cc["G"]^(1/cc["m"])];
        total = total + rho brIntegrateTranscendental[brToSurface[T, Together[cf["coeffs"][[i + 1]] cc["s"] cc["G"]]], x],
        cv = brCurve[T, cc["m"], cc["G"]];
        c = Together[cf["coeffs"][[i + 1]] cc["s"]];
        r = brRischDE[brToSurface[T, cv["s"]], brToSurface[T, c], x, T["kernels"]];
        If[First[r] =!= "Solution",
          throwDecline["Hypertangent: a Shape A component without an algebraic-part solution over the tangent tower (a logarithmic part or undecided; left to the Moebius exponential route)"]];
        b = Together[brFromSurface[T, r[[2]]]];
        If[Together[brD[T, b] + cv["s"] b - c] =!= 0, throwInternal["brHTShapeAComponent", <|"i" -> i, "b" -> b|>]];
        If[cc["exact"],
          rho = 1; Yexpr = Together[cf["yexpr"]^i/cc["s"]],
          Yexpr = cc["G"]^(1/cc["m"]);
          rho = brToSurface[T, (cf["yexpr"]^i/cc["s"])/Yexpr]];
        total = total + rho brAssembleComponent[T, <|"Algebraic" -> b, "Logs" -> {}, "Y" -> Y|>, Yexpr, x]]],
    {i, 1, n - 1}];
  <|"F" -> total, "verified" -> False|>];

(* -------------------------------------------------------------------------- *)
(* The Moebius exponential: what the native tower does not decide.            *)
(* -------------------------------------------------------------------------- *)

brHTMoebiusRules::usage = "brHTMoebiusRules[ks] are the rules writing each hypertangent kernel of ks (Tan[u] or Tanh[u]) and its reciprocal in the exponential theta = E^(2 i u) (resp. E^(2 u)): Tan[u] -> i (1 - theta)/(1 + theta), Tanh[u] -> (theta - 1)/(theta + 1). With t = Tan[u], theta = (1 + i t)/(1 - i t) is a Moebius function of t, so k(i)(t) = k(i)(theta) as differential fields (Bronstein, Symbolic Integration I, p. 166): the special places t = +-i of the hypertangent are theta = 0 and theta = infinity, those of the exponential.";
brHTMoebiusRules[ks_List] := Flatten[Function[k, With[{u = First[k]},
    If[Head[k] === Tan,
      {Tan[u] -> I (1 - E^(2 I u))/(1 + E^(2 I u)), Cot[u] -> -I (1 + E^(2 I u))/(1 - E^(2 I u))},
      {Tanh[u] -> (E^(2 u) - 1)/(E^(2 u) + 1), Coth[u] -> (E^(2 u) + 1)/(E^(2 u) - 1)}]]] /@ ks];

brHTMoebiusBack::usage = "brHTMoebiusBack[F, ks, x] writes an expression F over the Moebius exponentials of the kernels ks back in the kernels: E^a with a = Sum n_j e_j + c (e_j = 2 i u_j for Tan[u_j], 2 u_j for Tanh[u_j], n_j integers, c a constant: brHTIntegerCombination) becomes E^c Prod ((1 + i t_j)/(1 - i t_j))^n_j (resp. ((1 + t_j)/(1 - t_j))^n_j), t_j the kernels; every radicand and logarithm argument is then put over a common denominator (the same function). Exponentials of any other form are kept.";
brHTMoebiusBack[F_, ks_List, x_Symbol] := Module[{toK},
  (* the exponent first (E^Tan[x] came back as E^(i (1 - theta)/(1 + theta))) *)
  toK[a0_] := Module[{es = If[Head[#] === Tan, 2 I First[#], 2 First[#]] & /@ ks, ns, a},
    a = Together[brHTMoebiusBack[a0, ks, x]];
    ns = brHTIntegerCombination[a, es, x];
    If[ns === None, E^a,
      E^Together[a - ns . es] Times @@ MapThread[
        If[Head[#1] === Tan, ((1 + I #1)/(1 - I #1))^#2, ((1 + #1)/(1 - #1))^#2] &, {ks, ns}]]];
  ReplaceAll[ReplaceAll[F, Power[E, a_] /; !FreeQ[a, x] :> toK[a]],
    {Power[b_, r_Rational] /; !FreeQ[b, x] :> Power[Together[b], r], Log[a_] :> Log[Together[a]],
     ArcTan[a_] :> ArcTan[Together[a]], ArcTanh[a_] :> ArcTanh[Together[a]]}]];

brHTRealPart::usage = "brHTRealPart[F, x] is (F + sigma F)/2, sigma the conjugation of the constants (the real symbols fixed): for a real integrand f, D sigma F = sigma f = f, so it is again an antiderivative. Conjugate logarithms are merged: (p + i q) Log[a] + (p - i q) Log[sigma a] = p Log[a sigma a] + i q (Log[a] - Log[sigma a]) up to a locally constant branch difference (p, q free of x), and ArcTan[Tan[u]] / ArcTanh[Tanh[u]] become u (the same kind of difference).";
brHTRealPart[F_, x_Symbol] := Module[{G = Expand[(F + brHTConj[F])/2], terms, lg, logQ, logs, rest, keys, out},
  terms = If[Head[G] === Plus, List @@ G, {G}];
  lg[t_] := First[Cases[t, _Log, {0, Infinity}]];
  logQ[t_] := MatchQ[t, Log[_] | Times[__, Log[_]]] && Length[Cases[t, _Log, {0, Infinity}]] === 1 &&
    FreeQ[Together[t/lg[t]], x];
  logs = Select[terms, logQ];
  rest = Complement[terms, logs];
  (* {argument, coefficient} with equal arguments added *)
  logs = {First[#][[1]], Together[Total[Last /@ #]]} & /@ GatherBy[{Together[First[lg[#]]], Together[#/lg[#]]} & /@ logs, First];
  keys = DeleteDuplicates[Sort[{#[[1]], Together[brHTConj[#[[1]]]]}] & /@ logs];
  out = Total[Function[ky, Module[{a = ky[[1]], ab = ky[[2]], ca, cb, p, q},
      ca = Total[Last /@ Select[logs, Together[#[[1]] - a] === 0 &]];
      If[Together[a - ab] === 0, ca Log[a],
        cb = Total[Last /@ Select[logs, Together[#[[1]] - ab] === 0 &]];
        If[Together[cb - brHTConj[ca]] =!= 0, ca Log[a] + cb Log[ab],
          p = Together[(ca + cb)/2]; q = Together[(ca - cb)/(2 I)];
          p Log[Together[Expand[Numerator[a] brHTConj[Numerator[a]]]/Expand[Denominator[a] brHTConj[Denominator[a]]]]] +
            I q (Log[a] - Log[ab])]]]] /@ keys];
  (Together[Total[rest]] + out) /. {ArcTan[Tan[u_]] :> u, ArcTanh[Tanh[u_]] :> u}];

brHTPresent::usage = "brHTPresent[f, F, x] presents the verified antiderivative F of f found over the Moebius exponentials (written back in the tangents by brHTMoebiusBack): for a real f, its real part brHTRealPart[F] and Trager's real form (brPresentable) of both, and the smallest candidate free of i (else the smallest) that antiderivativeQ confirms against f, each check bounded by brPresentationTime[]. F itself when none verifies.";
brHTPresent[f_, F_, x_Symbol] := Module[{cands, ok},
  cands = {F};
  If[FreeQ[f, _Complex] && !FreeQ[F, _Complex],
    With[{Fr = Quiet[brHTRealPart[F, x]]}, If[FreeQ[Fr, brHTRealPart], AppendTo[cands, Fr]]]];
  cands = Join[cands, brPresentable[f, #, x] & /@ cands] /. {ArcTan[Tan[u_]] :> u, ArcTanh[Tanh[u_]] :> u};
  cands = SortBy[DeleteDuplicates[cands], {!FreeQ[#, _Complex], !FreeQ[#, Power[E, a_] /; !FreeQ[a, x]], LeafCount[#]} &];
  ok = SelectFirst[cands, # === F || TrueQ[Quiet[Internal`CPUTimeConstrained[antiderivativeQ[f, #, x], brPresentationTime[], False]]] &, F];
  ok];

brHTMoebiusIntegrate::usage = "brHTMoebiusIntegrate[f, g, x] integrates the eligible normalised integrand g (= f) with every hypertangent kernel replaced by its Moebius exponential (brHTMoebiusRules): the tower k(i)(t) is the tower k(i)(theta), theta = E^(2 i u), so Bronstein's exponential case decides it -- Shape A's special places t = +-i are theta's 0 and infinity (Puiseux expansions and residues there, [B] Def 2.21, Prop 2.17-2.22), a radical inside a kernel argument is BCurve/BTower over theta, two tangents are two exponentials -- over the constant field Q(i) (Q for Tanh). The rewrite is an identity, so a certificate is one for f (elementarity over k(i) and over k agree, Liouville), and an answer is written back in the tangents (brHTMoebiusBack) and presented (brHTPresent), verified against f. Returns an antiderivative, {\"not elementary\", reason}, or None.";
brHTMoebiusIntegrate[f_, g_, x_Symbol] := Module[{ks, gE, r, F},
  ks = Union[Cases[g, (hd : Tan | Tanh | Cot | Coth)[a_] /; !FreeQ[a, x] :> (hd /. {Cot -> Tan, Coth -> Tanh})[a], {0, Infinity}]];
  If[ks === {}, Return[None]];
  gE = g /. brHTMoebiusRules[ks];
  If[!FreeQ[gE, Tan | Tanh | Cot | Coth], Return[None]];
  r = Quiet[BronsteinIntegrate[gE, x]];
  Which[
    MatchQ[r, {"not elementary", _String}],
      {"not elementary", "Hypertangent (Moebius exponential theta = E^(2 i u)): " <> r[[2]]},
    ListQ[r] || !FreeQ[r, BronsteinIntegrate | Integrate], None,
    True,
      F = brHTMoebiusBack[r, ks, x];
      If[!antiderivativeQ[f, F, x], F = r];
      If[!antiderivativeQ[f, F, x], None, brHTPresent[f, F, x]]]];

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
  (* h may hold logarithms and exponentials of t (Log[Tan[x]] Sec[x]^2): the
     certificate argument below does not depend on h being algebraic *)
  If[!FreeQ[h, x] || FreeQ[h, t] || !FreeQ[h, Tan | Tanh | Cot | Coth], Return[None]];
  (* the whole cascade in t first (its real ArcTan/Log forms: Int Sqrt[t]/(1 + t^2)
     in 0.01 s), then this method in t, whose RootSum answers and certificates
     are kept *)
  (* a pinned Method -> "Bronstein" skips the cascade and runs this method in t *)
  G = If[TrueQ[Integrate`PinnedMethodQ[]], $Failed,
    Quiet[Internal`CPUTimeConstrained[Integrate[h, t], brOption["KernelSubstitutionTime"], $Failed]]];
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

brNativeTrigIntegrate::usage = "brNativeTrigIntegrate[f, x] integrates the trigonometric integrand f with its tangents as hypertangent monomials (see the header): a verified antiderivative, {\"not elementary\", reason} (a certificate), or None when the hypertangent routes do not decide (the caller then rewrites with TrigToExp). Order: the identities of the front end (brNativeTrigNormalize, brHTDependentRewrite, brHTTanhExpRewrite), the complex split (brHTComplexSplit), then for an eligible integrand the C transcendental integrator (radical-free), the kernel substitution, the native tower (Shape B, Shape A's algebraic part, the genus-0 parametrisation), the Moebius exponential (brHTMoebiusIntegrate), and the support split.";
brNativeTrigIntegrate[f_, x_Symbol] := Module[{g1, g, r, tks},
  (* the parity rewrite only where a tangent or a radical makes the native
     route worth it: a radical-free integrand in Sin/Cos alone keeps its
     TrigToExp presentation *)
  g1 = brNativeTrigNormalize[f];
  If[!FreeQ[f, Tan | Tanh | Cot | Coth] || !FreeQ[f, Power[b_, _Rational] /; !FreeQ[b, x]],
    g1 = brHTParityRewrite[g1, x]];
  g1 = brHTDependentRewrite[g1, x];
  g = brHTTanhExpRewrite[g1, x];
  (* every hypertangent rewritten away (Tanh[x] beside E^x): g is free of
     trigonometric heads, so BronsteinIntegrate takes it directly *)
  r = If[FreeQ[g, brElementaryUnimplementedHeads[]] && g =!= f, BronsteinIntegrate[g, x], brNativeTrigCore[f, g, x]];
  If[!ListQ[r] && r =!= None && !antiderivativeQ[f, r, x], r = None];
  If[r === None || ListQ[r], Return[r]];
  (* the Tanh kernels written as exponentials, for the presentation *)
  tks = Complement[Union[Cases[g1, (Tanh | Coth)[a_] /; !FreeQ[a, x] :> Tanh[a], {0, Infinity}]],
    Union[Cases[g, (Tanh | Coth)[a_] /; !FreeQ[a, x] :> Tanh[a], {0, Infinity}]]];
  brHTTidy[f, r, x, tks]];

brHTTidy::usage = "brHTTidy[f, F, x, tks] is the smallest of the verified antiderivative F and its tidied forms that antiderivativeQ confirms against f: ArcTan[Tan[u]] and ArcTanh[Tanh[u]] written u (a locally constant difference), and, for the Tanh kernels tks that brHTTanhExpRewrite wrote as exponentials, F with E^(2 n v) written back as ((1 + Tanh[v])/(1 - Tanh[v]))^n over a common denominator (E^x - 2 E^x/(1 + E^(2 x)) -> E^x Tanh[x]). Each check is bounded by brPresentationTime[].";
brHTTidy[f_, F_, x_Symbol, tks_List] := Module[{cands},
  cands = {F /. {ArcTan[Tan[u_]] :> u, ArcTanh[Tanh[u_]] :> u}};
  If[tks =!= {} && !FreeQ[F, Power[E, _]],
    cands = Join[cands, With[{G = brHTMoebiusBack[F, tks, x]}, {Together[G], Factor[Together[G]]}]]];
  cands = SortBy[Select[DeleteDuplicates[cands], LeafCount[#] < LeafCount[F] &], LeafCount];
  SelectFirst[cands, TrueQ[Quiet[Internal`CPUTimeConstrained[antiderivativeQ[f, #, x], brPresentationTime[], False]]] &, F]];

brNativeTrigCore::usage = "brNativeTrigCore[f, g, x] is the body of brNativeTrigIntegrate on the rewritten integrand g (= f): an antiderivative, a certificate or None.";
brNativeTrigCore[f_, g_, x_Symbol] := Module[{F, q, r, cs},
  (* complex constants: the real and imaginary parts, each over the real field *)
  cs = brHTComplexSplit[g, x];
  If[cs =!= None && brNativeTrigQ[g /. Complex[p_, q_] :> p + q, x],
    Return[brHTComplexIntegrate[f, cs, x]]];
  If[!brNativeTrigQ[g, x], Return[None]];
  If[FreeQ[g, Power[b_, _Rational] /; !FreeQ[b, x]],
    (* radical-free: the C transcendental integrator's hypertangent towers *)
    F = Quiet[Integrate`RischTranscendental[g, x]];
    If[FreeQ[F, Integrate`RischTranscendental] && FreeQ[F, brNonElementaryHeads[]] && antiderivativeQ[f, F, x],
      Return[F]];
    q = Quiet[Risch`ElementaryIntegralQ[g, x]];
    If[q === False, Return[{"not elementary", "transcendental part has no elementary integral (Risch, hypertangent tower)"}]];
    Return[brHTMoebiusIntegrate[f, g, x]]];
  r = brHTKernelSubstitution[g, x];
  If[MatchQ[r, {"not elementary", _}], Return[r]];
  If[r =!= None && antiderivativeQ[f, r, x], Return[r]];
  r = Block[{brNativeTan = True, tragerConstantI = False, tragerAlgConstants = brAlgConstantsOf[g],
             tragerParams = tragerParamsOf[g, x]},
    brCatch[brParamFieldCheck[]; brIntegrateBody[g, x]]];
  Which[
    !brFailQ[r] && antiderivativeQ[f, r, x], Return[r],
    brFailQ[r] && First[brFailTag[r]] === "NonElementary", Return[failToList[r]]];
  (* what the native tower does not decide: the same field over Q(i) as an
     exponential tower *)
  r = brHTMoebiusIntegrate[f, g, x];
  If[r =!= None, Return[r]];
  (* terms over different radicals (Sqrt[x] + Sqrt[Tan[x]]): group by group, each
     group through BronsteinIntegrate (native first); the split is linearity, so
     its answer or its certificate is one for f *)
  r = Block[{tragerConstantI = False, tragerAlgConstants = brAlgConstantsOf[g], tragerParams = tragerParamsOf[g, x]},
    brSupportSplitIntegrate[g, x]];
  Which[
    MatchQ[r, {"not elementary", _}], Return[r],
    r =!= None && !ListQ[r] && antiderivativeQ[f, r, x], Return[r]];
  None];

brHTComplexIntegrate::usage = "brHTComplexIntegrate[f, {A, B}, x] integrates f = A + I B (brHTComplexSplit) part by part with BronsteinIntegrate: both elementary gives FA + I FB, verified against f; a certificate for either part is one for f (see brHTComplexSplit). None otherwise.";
brHTComplexIntegrate[f_, {A_, B_}, x_Symbol] := Module[{FA, FB, F},
  FA = If[Together[A] === 0, 0, BronsteinIntegrate[A, x]];
  If[MatchQ[FA, {"not elementary", _String}], Return[{"not elementary", "the real part: " <> FA[[2]]}]];
  FB = If[Together[B] === 0, 0, BronsteinIntegrate[B, x]];
  If[MatchQ[FB, {"not elementary", _String}], Return[{"not elementary", "the imaginary part: " <> FB[[2]]}]];
  If[ListQ[FA] || ListQ[FB] || !FreeQ[{FA, FB}, BronsteinIntegrate], Return[None]];
  F = FA + I FB;
  If[antiderivativeQ[f, F, x], F, None]];
