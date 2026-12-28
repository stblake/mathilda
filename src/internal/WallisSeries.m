(* WallisSeries.m -- definite integrals of a trigonometric polynomial times an
   exponential, hyperbolic or circular function of a Sin[x] + b Cos[x], over
   an interval whose endpoints are integer multiples of Pi/2.

   Loaded lazily by the definite-integration stage "WallisSeries"
   (src/calculus/integrate.c), which calls WallisSeries`Run[f, x, a, b] only
   when a and b are integer multiples of Pi/2 and f carries such a kernel.

   This is the class of the integral representations of the Bessel, modified
   Bessel, Struve and modified Struve functions (DLMF 10.9, 10.32, 11.5;
   Gradshteyn-Ryzhik 3.71-3.93):
     INT_0^Pi E^(z Sin x) dx      = Pi (I_0(z) + L_0(z)),
     INT_0^Pi Cos(n x - z Sin x) dx = Pi J_n(z)              (Bessel),
     INT_0^(2 Pi) E^(a Sin x + b Cos x) dx = 2 Pi I_0(Sqrt(a^2 + b^2)), ...

   METHOD.
   1. Every Cos, Sin, Cosh, Sinh whose argument carries Sin[x] or Cos[x] is
      written in exponentials, and the integrand is expanded into terms
        E^(c0 + I m x + alpha Sin[x] + beta Cos[x]) P(Sin[x], Cos[x]),
      m an integer and P a polynomial. E^(I m x) = (Cos x + I Sin x)^m joins
      P. Anything else (another x dependence, a non-integer frequency, a
      non-polynomial trigonometric factor) declines.
   2. alpha Sin x + beta Cos x with both non-zero is R Sin t, R^2 = alpha^2 +
      beta^2, after the reflection x = theta0 - t
        Sin x = (alpha Sin t + beta Cos t)/R,  Cos x = (beta Sin t - alpha Cos t)/R,
      which maps a whole number of periods onto a whole number of periods
      (for complex alpha, beta the shift is a contour shift of an entire
      periodic integrand). Over a part of a period this case declines.
   3. The interval [k_a Pi/2, k_b Pi/2] is cut into quarter periods. On the
      quarter starting at k Pi/2, x = k Pi/2 + t maps Sin x, Cos x to
      +-Sin t, +-Cos t, and t -> Pi/2 - t exchanges the two, so each piece is
        J(c; p, q) = INT_0^(Pi/2) E^(c Sin t) Sin^p t Cos^q t dt.
      Quarters are grouped by k mod 4, so the cost does not grow with the
      length of the interval.
   4. J by its power series in c, integrated term by term (the Wallis
      integrals INT_0^(Pi/2) Sin^k Cos^q = B((k+1)/2, (q+1)/2)/2). Split by
      the parity of k, each half is a hypergeometric series in c^2 whose term
      ratio is read off the Beta function:
        J = B((p+1)/2, (q+1)/2)/2   1F2((p+1)/2; 1/2, (p+q+2)/2; c^2/4)
          + c B((p+2)/2, (q+1)/2)/2 1F2((p+2)/2; 3/2, (p+q+3)/2; c^2/4).
      No truncation: the series is summed exactly by that recognition.
   5. Each 1F2 is reduced by FunctionExpand (Roach's formula
      representations, src/special_functions/hrep_core.c) to Bessel I / J,
      Struve L / H or elementary functions. The reduction is taken at a
      positive symbol W with argument +-W^2/4 and W is then replaced by the
      parameter: the series is entire in W^2, so the closed form is even in
      W and Sqrt[W^2] -> W is an identity. A circular kernel (c = I w) is
      reduced at -w^2/4, which is where BesselJ and StruveH come from.

   The answer is exact; it never consults a quadrature. *)

WallisSeries`savedContextPath = $ContextPath;
$ContextPath = {"System`"};
Begin["WallisSeries`Private`"];

(* an argument of a kernel function: it carries Sin[x] or Cos[x] *)
kernelArgQ[A_, x_] := !FreeQ[A, Sin[x] | Cos[x]];

(* the kernel functions in exponentials; Sin[x], Cos[x] themselves stay *)
toExp[f_, x_] := f /. {
  Cos[A_] /; kernelArgQ[A, x] :> (E^(I A) + E^(-I A))/2,
  Sin[A_] /; kernelArgQ[A, x] :> (E^(I A) - E^(-I A))/(2 I),
  Cosh[A_] /; kernelArgQ[A, x] :> (E^A + E^(-A))/2,
  Sinh[A_] /; kernelArgQ[A, x] :> (E^A - E^(-A))/2};

(* a term E^(..) P -> {alpha, beta, poly in s, c}, or $Failed *)
splitTerm[t_, x_, s_, c_] := Module[{fs, ex, rest, q, al, be, k, c0, m, poly},
  fs = If[Head[t] === Times, List @@ t, {t}];
  ex = Cases[fs, Power[E, p_] /; !FreeQ[p, x] :> p];
  rest = Times @@ DeleteCases[fs, Power[E, p_] /; !FreeQ[p, x]];
  q = Expand[Total[ex] /. {Sin[x] -> s, Cos[x] -> c}];
  al = Coefficient[q, s, 1]; be = Coefficient[q, c, 1]; k = Coefficient[q, x, 1];
  c0 = Expand[q - al s - be c - k x];
  If[!FreeQ[{al, be, k, c0}, x | s | c], Return[$Failed]];
  m = Together[k/I];
  If[!IntegerQ[m], Return[$Failed]];
  poly = Expand[(TrigExpand[rest] /. {Sin[x] -> s, Cos[x] -> c}) E^c0 *
                If[m >= 0, (c + I s)^m, (c - I s)^(-m)]];
  If[!FreeQ[poly, x] || !PolynomialQ[poly, {s, c}], Return[$Failed]];
  {Together[al], Together[be], poly}];

(* 1F2 at sigma w^2/4, with c = w (sigma = 1) or c = I w (sigma = -1); the
   series depends on w^2 only, so the sign of w is normalised *)
hypKey[c_] := Module[{sg = 1, w = c},
  If[MatchQ[c, Complex[0, _] | Times[Complex[0, _], __]], sg = -1; w = Expand[-I c]];
  If[(NumericQ[w] && TrueQ[w < 0]) || MatchQ[w, Times[_?Negative, __]], w = -w];
  {sg, w}];

(* J(c; p, q), the 1F2 as the inert hyp[a, b, sigma, w]; the factor c of
   the odd half is (c/w) wp[w], so that every occurrence of w is visible *)
jterm[c_, p_, q_] := If[c === 0, Beta[(p + 1)/2, (q + 1)/2]/2,
  With[{k = hypKey[c]},
    Beta[(p + 1)/2, (q + 1)/2]/2 hyp[{(p + 1)/2}, {1/2, (p + q + 2)/2}, k[[1]], k[[2]]] +
    Together[c/k[[2]]] wp[k[[2]]] Beta[(p + 2)/2, (q + 1)/2]/2 *
      hyp[{(p + 2)/2}, {3/2, (p + q + 3)/2}, k[[1]], k[[2]]]]];

(* Sin x, Cos x on the quarter starting at r Pi/2, in Sin t (st), Cos t (ct) *)
quarterMap[0, s_, c_, st_, ct_] := {s -> st, c -> ct};
quarterMap[1, s_, c_, st_, ct_] := {s -> ct, c -> -st};
quarterMap[2, s_, c_, st_, ct_] := {s -> -st, c -> -ct};
quarterMap[3, s_, c_, st_, ct_] := {s -> -ct, c -> st};

(* INT over [ka Pi/2, kb Pi/2] (ka < kb) of E^(cc ker) poly, ker = s or c *)
core[cc_, ker_, poly_, ka_, kb_, s_, c_] := Module[{n = kb - ka, st, ct, tot = 0, cnt, mp, kx, px, sg},
  Do[
    cnt = Quotient[n, 4] + If[Mod[r - ka, 4] < Mod[n, 4], 1, 0];
    If[cnt > 0,
      mp = quarterMap[r, s, c, st, ct];
      kx = ker /. mp; px = poly /. mp;
      If[!FreeQ[kx, ct], kx = kx /. ct -> st; px = px /. {st -> ct, ct -> st}];
      sg = Coefficient[kx, st, 1];
      tot += cnt Total[(#[[2]] jterm[sg cc, #[[1, 1]], #[[1, 2]]]) & /@
                        CoefficientRules[Expand[px], {st, ct}]]],
    {r, 0, 3}];
  tot];

(* one kernel group {alpha, beta} with its polynomial *)
group[{al_, be_}, poly_, ka_, kb_, s_, c_] := Module[{r2, rr, ai, bi},
  Which[
    al === 0 && be === 0, core[0, s, poly, ka, kb, s, c],
    be === 0, core[al, s, poly, ka, kb, s, c],
    al === 0, core[be, c, poly, ka, kb, s, c],
    Mod[kb - ka, 4] =!= 0, $Failed,
    True,
      r2 = Together[al^2 + be^2];
      ai = Together[al/I]; bi = Together[be/I];
      rr = If[FreeQ[{ai, bi}, Complex], I Sqrt[Together[-r2]], Sqrt[r2]];
      If[PossibleZeroQ[r2], $Failed,
        core[rr, s, Expand[poly /. {s -> (al s + be c)/rr, c -> (be s - al c)/rr}],
             0, kb - ka, s, c]]]];

(* the closed form of 1F2(a; b; sigma W^2/4) in the positive symbol W *)
red[a_, b_, sg_] := red[a, b, sg] = Module[{h = HypergeometricPFQ[a, b, sg W^2/4], r},
  r = FunctionExpand[h] /. {Sqrt[W^2] -> W, Power[W^2, e_] :> W^(2 e)};
  If[FreeQ[r, HypergeometricPFQ | Hypergeometric0F1 | Hypergeometric1F1 |
              Hypergeometric0F1Regularized] && FreeQ[r, Sqrt[-W^2] | Power[-W^2, _]],
     r, h]];

(* A K_0(w) + B K_1(w), K = BesselJ or BesselI, as lambda K_n(w) when it is
   one: the FunctionExpand forms read in orders 0 and 1, and Bessel's
   integral of Cos[n x - z Sin[x]] is Pi J_n(z) in that spelling. By the
   three-term recurrence K_n = P_n K_1 + Q_n K_0 with Lommel polynomials in
   1/w, and Q_n/P_n has numerator or denominator degree n - 1 in w; so the
   only candidate order is read off A/B, and it is accepted only when
   A - lambda Q_n vanishes identically. *)
lommel[h_, n_, w_] := Module[{v0 = {1, 0}, v1 = {0, 1}, v2},
  Do[v2 = Together[If[h === BesselJ, (2 k/w) v1 - v0, v0 - (2 k/w) v1]]; v0 = v1; v1 = v2, {k, 1, n - 1}];
  If[n == 0, v0, v1]];

orderUp[e_] := Module[{ks, h, w, ex, A, B, r, n, v, lam},
  ks = DeleteDuplicates[Cases[{e}, (BesselI | BesselJ | StruveL | StruveH)[_, _], Infinity]];
  If[!MatchQ[Sort[ks], {(BesselI | BesselJ)[0, _], (BesselI | BesselJ)[1, _]}], Return[e]];
  h = Head[ks[[1]]]; w = ks[[1, 2]];
  If[Head[ks[[2]]] =!= h || ks[[2, 2]] =!= w, Return[e]];
  ex = Expand[e]; A = Coefficient[ex, h[0, w]]; B = Coefficient[ex, h[1, w]];
  If[!FreeQ[{A, B}, h] || B === 0 || Together[ex - A h[0, w] - B h[1, w]] =!= 0, Return[e]];
  If[A === 0, Return[e]];
  r = Together[A/B];
  n = 1 + Max[Exponent[Numerator[r], w], Exponent[Denominator[r], w]];
  If[!IntegerQ[n] || n < 2, Return[e]];
  v = lommel[h, n, w];
  lam = Together[B/v[[2]]];
  If[Together[A - lam v[[1]]] =!= 0, Return[e]];
  Factor[lam] h[n, w]];

WallisSeries`Run[f_, x_Symbol, a_, b_] := Module[{ka, kb, s, c, terms, parts, grp, tot, hs, ws, res},
  ka = Together[2 a/Pi]; kb = Together[2 b/Pi];
  If[!IntegerQ[ka] || !IntegerQ[kb], Return[$Failed]];
  If[ka == kb, Return[0]];
  If[ka > kb, res = WallisSeries`Run[f, x, b, a]; Return[If[res === $Failed, $Failed, -res]]];
  terms = Expand[toExp[f, x]];
  terms = If[Head[terms] === Plus, List @@ terms, {terms}];
  parts = splitTerm[#, x, s, c] & /@ terms;
  If[MemberQ[parts, $Failed], Return[$Failed]];
  If[AllTrue[parts, (#[[1]] === 0 && #[[2]] === 0) &], Return[$Failed]];
  grp = GroupBy[parts, (#[[{1, 2}]]) &, Total[#[[All, 3]]] &];
  tot = group[#, grp[#], ka, kb, s, c] & /@ Keys[grp];
  If[MemberQ[tot, $Failed], Return[$Failed]];
  tot = Total[tot];
  hs = DeleteDuplicates[Cases[{tot}, _hyp, Infinity]];
  tot = Collect[Expand[tot], hs, Together];
  (* each parameter w stands as a symbol wv[k] until the end, so that the
     order recognition sees it even when w is a number *)
  ws = DeleteDuplicates[Cases[hs, hyp[_, _, _, w_] :> w]];
  res = tot /. {hyp[aa_, bb_, sg_, w_] :> (red[aa, bb, sg] /. W -> wv[First[FirstPosition[ws, w]]]),
                wp[w_] :> wv[First[FirstPosition[ws, w]]]};
  res = orderUp[Together[res]] /. wv[k_] :> ws[[k]];
  res = Collect[Expand[res], DeleteDuplicates[Cases[{res},
          (BesselI | BesselJ | StruveL | StruveH)[__], Infinity]], Factor];
  With[{sm = Simplify[res]}, If[LeafCount[sm] <= LeafCount[res], sm, res]]];

End[];
$ContextPath = WallisSeries`savedContextPath;
