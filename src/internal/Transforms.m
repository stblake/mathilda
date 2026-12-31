(* Transforms.m -- InverseLaplaceTransform, FourierTransform and its
   relatives (InverseFourierTransform, FourierSinTransform,
   FourierCosTransform, InverseFourierSinTransform, InverseFourierCosTransform).

   Loaded lazily by src/calculus/transforms_extra.c on the first call of one of
   those heads, which then calls Transforms`ILT[F, s, t] or
   Transforms`FT[f, t, w, {a, b}, kind].  Either returns $Failed for an input
   outside its coverage, and the builtin then stays unevaluated (or, for the
   Fourier family, falls back to the defining integral through Integrate).
   The forward LaplaceTransform (src/calculus/laplace.c) calls
   Transforms`LTPeriodic for periodic and step functions (end of the file).

   INVERSE LAPLACE.  F is split into terms (linearity, constant factors out).
   A term is inverted, in this order, by
     1. a delay E^(-c s), c >= 0:        HeavisideTheta[t - c] f(t - c), and
        geometric series of delays F(s)/(1 -+ E^(-T s)) (periodic and
        alternating functions), see geomILT;
     2. a proper rational function:       residues of F E^(s t), in real form;
     3. the table, after normalising the argument: for each linear
        kappa s + mu occurring in F (and each s^2 + beta s + gamma, completed
        to a square) F(s) = G(kappa s + mu) is tried with
        L^-1[G(kappa s + mu)] = (1/kappa) E^(-mu t/kappa) g(t/kappa);
        the table holds
          s^-nu                 t^(nu - 1)/Gamma[nu]
          Log[s]/s              -EulerGamma - Log[t]
          1/(Sqrt[s] (s - c))   E^(c t) Sqrt[t] Erf[Sqrt[c t]]/Sqrt[c t]
          E^(-k Sqrt[s])        k E^(-k^2/(4 t))/(2 Sqrt[Pi] t^(3/2))   (k > 0)
          E^(-k Sqrt[s])/s      Erfc[k/(2 Sqrt[t])]                     (k > 0)
          E^(-k Sqrt[s])/Sqrt[s] E^(-k^2/(4 t))/(Sqrt[Pi] Sqrt[t])      (k > 0)
          1/Sqrt[s^2 + a^2]     BesselJ[0, a t]
          s/(s^2 + a^2)^(3/2)   t BesselJ[0, a t]
          1/(s^2 + a^2)^(3/2)   t BesselJ[1, a t]/a
          1/(Sqrt[s] + a)       1/Sqrt[Pi t] - a E^(a^2 t) Erfc[a Sqrt[t]]
          E^(k/s)/s^(nu + 1)    (t/k)^(nu/2) BesselI[nu, 2 Sqrt[k t]]  (Re nu > -1;
                                BesselJ for k = -a)
        (a condition k > 0 that is not decided is kept as a
        ConditionalExpression, as the reference does);
     4. differentiation in s: when F' inverts and F -> 0 as s -> Infinity,
        f(t) = -L^-1[F'](t)/t  (Log and ArcTan of rational functions);
     5. division by s: L^-1[G/s] = Integrate[g, {tau, 0, t}];
     6. convolution: a product G1 G2 of two invertible factors gives
        Integrate[g1(tau) g2(t - tau), {tau, 0, t}];
     7. a symbolic derivative Derivative[n][F][s]: (-t)^n L^-1[F[s]].
   Integrals that Integrate cannot close are a decline.

   FOURIER.  Everything reduces to the transform with the default parameters
   {0, 1}, G[f](v) = 1/Sqrt[2 Pi] Integrate[f E^(I v t), {t, -Infinity, Infinity}]:
     FourierTransform with {a, b}         Sqrt[Abs[b]/(2 Pi)^(1 - a)] Sqrt[2 Pi] G[f](b w)
     InverseFourierTransform with {a, b}  Sqrt[Abs[b]/(2 Pi)^(1 + a)] Sqrt[2 Pi] G[F](-b t)
     FourierCosTransform                  the same factor times G[f(|t|)](b w)
     FourierSinTransform                  ... times G[Sign[t] f(|t|)](b w)/I
   (the inverse cosine and sine transforms take (2 Pi)^(1 + a)).  G itself is
   linear, takes constant factors out, rewrites Sin/Cos of t as exponentials
   and reads each term as c E^(p0 + I k t) t^n core(t), giving
   c E^p0 (-I d/dv)^n Gcore(v + k) (modulation and multiplication by t), where
   core is one of
     E^(-A t^2 + B t)          1/Sqrt[2 A] E^((B + I v)^2/(4 A))
     E^(-alpha Abs[t])         Sqrt[2/Pi] alpha/(alpha^2 + v^2)
     Sign[t] E^(-alpha Abs[t]) I Sqrt[2/Pi] v/(alpha^2 + v^2)
     HeavisideTheta[t] E^(-alpha t)  1/(Sqrt[2 Pi] (alpha - I v))
     h(alpha t + beta)         (1/Abs[alpha]) E^(-I beta v/alpha) Gh(v/alpha), for h
                               UnitBox, UnitTriangle, Sinc, DiracDelta (and its
                               derivatives), HeavisideTheta, Sign, Abs
     R(t) rational             polynomial part -> derivatives of DiracDelta;
                               proper part -> residues (upper half plane for
                               v > 0, lower for v < 0, half of each simple real
                               pole: the principal value)
   A symbolic derivative f'[t] gives -I b w FourierTransform[f[t], ...]. *)

Transforms`savedContextPath = $ContextPath;
$ContextPath = {"System`"};
Begin["Transforms`Private`"];

(* ---------------------------------------------------------------- shared *)

(* c and r with term == c r, c free of x *)
(* Simplify for a time-domain result: Simplify rewrites a sum of real
   exponentials as Cosh/Sinh where that scores lower, which the reference's
   transforms never return (InverseLaplaceTransform[Log[(s + a)/(s + b)], s, t]
   is (-E^(-a t) + E^(-b t))/t).  A hyperbolic function the input did not
   carry is written back as exponentials, in the smaller of the expanded and
   cancelled forms. *)
$tHyp = Sinh | Cosh | Tanh | Coth | Sech | Csch;
tsimp[e_] := Module[{r = Simplify[e], c},
  If[!FreeQ[e, $tHyp] || FreeQ[r, $tHyp], Return[r]];
  c = {Expand[TrigToExp[r]], Cancel[TrigToExp[r]]};
  First[SortBy[c, LeafCount]]];

splitConst[term_, x_] := Module[{fs},
  fs = If[Head[term] === Times, List @@ term, {term}];
  {Times @@ Select[fs, FreeQ[#, x] &], Times @@ Select[fs, !FreeQ[#, x] &]}];

terms[e_] := If[Head[e] === Plus, List @@ e, {e}];

(* the roots of the polynomial p in x with multiplicity, or $Failed *)
rootsOf[p_, x_] := Module[{r},
  r = Quiet[x /. Solve[p == 0, x]];
  If[!ListQ[r] || Length[r] != Exponent[p, x] || !FreeQ[r, x] || !FreeQ[r, Solve],
    $Failed,
    (* parameters are taken real, as the reference does: Sqrt[-a^2] is I a *)
    If[NumericQ[#], #, PowerExpand[#]] & /@ r]];

(* the residue of R E^(x z) at the pole p of order k: with g = (x - p)^k R,
   regular at p, it is E^(p z) Sum_j Binomial[k-1, j] g^(j)(p) z^(k-1-j)/(k-1)!,
   every g^(j)(p) a substitution (no limit) *)
residue[R_, x_, z_, p_, k_] := residueG[Cancel[(x - p)^k R], x, z, p, k];
residueG[g_, x_, z_, p_, k_] := Module[{},
  E^(p z) Sum[Binomial[k - 1, j] Together[D[g, {x, j}] /. x -> p] z^(k - 1 - j),
              {j, 0, k - 1}]/(k - 1)!];

(* ---------------------------------------------------- inverse Laplace *)

(* ------------------------------------------ delays and geometric series
   Every exponential of s whose exponent has a part linear in s, E^(e) with
   e = a s + rest (a free of s), is a shift; hyperbolic functions of a linear
   argument are first written as exponentials.  The coefficients a must be
   commensurable: with w > 0 their common unit, z = E^(-w s) and every
   E^(a s) = E^(rest) z^(-a/w), F becomes a rational function of z,
     F = Sum_j z^j c_j(s) / (D(z) Ds(s)),
   the denominator split into a z-only part D and an s-only part Ds (a factor
   carrying both is a decline: 1/(s + E^-s) is no shift of anything).  An
   advance (D(0) = 0 after cancelling) is a decline too.  With
   1/D(z) = Sum_l a_l z^(m l) and g_j = L^-1[c_j/Ds],
     f(t) = Sum_j Sum_(l >= 0) a_l g_j(t - (j + m l) w) HeavisideTheta[...],
   a finite sum for each t: l runs to Floor[(t - j w)/(m w)].  For a binomial
   D = d0 + dm z^m (the periodic and alternating cases 1 -+ E^(-T s)), a_l =
   (-dm/d0)^l/d0; otherwise m = 1 and a_l comes from the residues of
   z^(-l-1)/D at the roots of D.  The sum over l is closed by Sum with a
   symbolic upper limit n and n -> Floor[...] (the square wave
   1/(s (1 + E^-s)) -> (1 + (-1)^Floor[t])/2, the staircase 1/(s (1 - E^-s)) ->
   1 + Floor[t]); a sum Sum cannot close stays a Sum to Floor[...], still
   finite.  DiracDelta terms of g_j give the comb Sum[... DiracDelta[t - ...],
   {K[1], 0, Infinity}].  D = 1 is a plain delay: HeavisideTheta[t - c] g(t - c). *)

$sHyp = Sinh | Cosh | Tanh | Coth | Sech | Csch;

(* the s-coefficient of an exponent (0 when it has no part linear in s) *)
expLin[e_, s_] := Module[{a = Coefficient[Expand[e], s, 1]}, If[FreeQ[a, s], a, 0]];

(* hyperbolic functions of a linear argument as exponentials *)
hypToExp[F_, s_] := F /. (h : $sHyp)[u_] /; !FreeQ[u, s] && PolynomialQ[u, s] && Exponent[u, s] == 1 :>
  TrigToExp[h[u]];

hasLinExp[F_, s_] := !FreeQ[hypToExp[F, s], E^e_ /; !FreeQ[e, s] && expLin[e, s] =!= 0];

(* a coefficient that is negative by its form (-a, -a - b, -2 a) *)
negForm[x_] := Which[NumericQ[x], TrueQ[x < 0],
  Head[x] === Plus, AllTrue[List @@ x, negForm],
  Head[x] === Times, NumericQ[First[x]] && TrueQ[First[x] < 0],
  True, False];

(* the delta part and the regular part of g *)
deltaSplit[g_] := With[{ts = terms[Expand[g]]},
  If[FreeQ[g, DiracDelta], {0, g},
    {Total[Select[ts, !FreeQ[#, DiracDelta] &]], Total[Select[ts, FreeQ[#, DiracDelta] &]]}]];

(* Sum_(l = 0)^(Floor[tau/P]) cf[l] g(tau - l P), tau = t - sh, for a regular g;
   hd says whether a HeavisideTheta[tau] is needed when the closed form does
   not vanish at the empty sum *)
(* Sum[cf[k] g(t - sh - k P), {K[1], 0, top}] with the dummy K[1], unevaluated
   when top is Infinity (a DiracDelta comb) *)
kSum[cf_, g_, t_, sh_, P_, top_] := With[{body = cf[System`K[1]] (g /. t -> t - sh - System`K[1] P)},
  Sum[body, {System`K[1], 0, top}]];

geoSum[cf_, g_, t_, sh_, P_, needH_] := Module[{n, l, S, top = Floor[(t - sh)/P]},
  S = Quiet[Sum[Evaluate[cf[l] (g /. t -> t - sh - l P)], {l, 0, n}]];
  If[!FreeQ[S, Sum] || !FreeQ[S, Indeterminate | ComplexInfinity],
    Return[kSum[cf, g, t, sh, P, top]]];
  S = Simplify[S];
  If[needH || !TrueQ[Simplify[(S /. n -> -1) == 0]],
    HeavisideTheta[t - sh] (S /. n -> top),
    S /. n -> top]];

geomILT[F0_, s_, t_, depth_] := Module[{F, as, rat, gen, w, z, Fz, num, den, dfs, Dz, Ds,
                                        cl, nz, m, d0, cf, P, roots, out = 0, cj, g, gd, gr, sh},
  F = hypToExp[F0, s];
  as = DeleteCases[Union[Cases[{F}, E^e_ /; !FreeQ[e, s] :> expLin[e, s], Infinity]], 0];
  If[as === {}, Return[$Failed]];
  (* inexact coefficients: the ratios are rationalised (1.5 s and 0.5 s are
     commensurable) *)
  rat = With[{x = Together[#/as[[1]]]}, If[MatchQ[x, _Real], Rationalize[x], x]] & /@ as;
  If[!AllTrue[rat, MatchQ[#, _Integer | _Rational] &], Return[$Failed]];
  gen = as[[1]] (GCD @@ Numerator[rat])/(LCM @@ Denominator[rat]);
  w = Which[TrueQ[Simplify[gen > 0]], gen, TrueQ[Simplify[gen < 0]], -gen,
            negForm[gen], -gen, True, gen];
  If[NumericQ[w] && !TrueQ[Im[w] == 0 && Re[w] > 0] || TrueQ[Simplify[w <= 0]], Return[$Failed]];
  Fz = F /. E^e_ /; !FreeQ[e, s] && expLin[e, s] =!= 0 :>
    With[{a = expLin[e, s]},
      E^(Expand[e - a s]) z^(-With[{x = Together[a/w]}, If[MatchQ[x, _Real], Rationalize[x], x]])];
  If[!FreeQ[Fz, E^e_ /; !FreeQ[e, z]], Return[$Failed]];
  Fz = Together[Fz];
  num = Numerator[Fz]; den = Denominator[Fz];
  If[!PolynomialQ[num, z], num = Expand[num]];
  If[!PolynomialQ[num, z], Return[$Failed]];
  dfs = If[Head[den] === Times, List @@ den, {den}];
  dfs = Flatten[Map[If[!FreeQ[#, z] && !FreeQ[#, s],
      With[{f = Factor[#]}, If[Head[f] === Times, List @@ f, {f}]], {#}] &, dfs]];
  If[AnyTrue[dfs, !FreeQ[#, z] && !FreeQ[#, s] &], Return[$Failed]];
  Dz = Expand[Times @@ Select[dfs, !FreeQ[#, z] &]];
  Ds = Times @@ Select[dfs, FreeQ[#, z] &];
  If[!PolynomialQ[Dz, z] || TrueQ[(Dz /. z -> 0) == 0], Return[$Failed]];
  (* a squarefree D dividing a binomial z^M - c (all its roots of one modulus,
     their arguments commensurable): numerator and denominator times the
     cofactor, so the series has a periodic coefficient.
     (1 - z)(1 + z^2) -> 1 - z^4, numerator 1 + z *)
  If[Length[Select[CoefficientList[Dz, z], # =!= 0 &]] > 2,
    Module[{dg = Exponent[Dz, z], rem, cof},
      Do[rem = PolynomialRemainder[z^M, Dz, z];
         If[FreeQ[rem, z] && rem =!= 0,
           cof = PolynomialQuotient[z^M - rem, Dz, z];
           If[PolynomialRemainder[z^M - rem, Dz, z] === 0,
             num = Expand[num cof]; Dz = Expand[z^M - rem]; Break[]]],
        {M, dg + 1, 4 dg + 4}]]];
  (* the series 1/Dz = Sum_l cf[l] z^(m l) *)
  cl = CoefficientList[Dz, z];
  nz = Select[Range[0, Length[cl] - 1], cl[[# + 1]] =!= 0 &];
  d0 = cl[[1]];
  Which[
    Length[nz] == 1, m = 0,
    Length[nz] == 2,
      m = nz[[2]];
      With[{q = -cl[[m + 1]]/d0}, cf = Function[l, q^l/d0]],
    True,
      m = 1;
      roots = rootsOf[Dz, z];
      If[roots === $Failed, Return[$Failed]];
      With[{tl = Tally[roots]},
        cf = Function[l, Evaluate[Simplify[-Sum[
          With[{rho = pk[[1]], mu = pk[[2]], y = Unique["y"]},
            (D[Cancel[(y - rho)^mu/(Dz /. z -> y)] y^(-l - 1), {y, mu - 1}] /. y -> rho)/(mu - 1)!],
          {pk, tl}]]]]]];
  P = m w;
  Do[
    cj = Coefficient[num, z, j];
    If[cj === 0, Continue[]];
    g = iltSum[cj/Ds, s, t, depth + 1];
    If[g === $Failed, Return[$Failed, Module]];
    sh = j w;
    {gd, gr} = deltaSplit[g];
    If[m == 0,
      (* a plain delay: a DiracDelta term carries no HeavisideTheta *)
      out += ((gd /. t -> t - sh) + If[j == 0, gr, HeavisideTheta[t - sh] (gr /. t -> t - sh)])/d0,
      If[gd =!= 0,
        out += kSum[cf, gd, t, sh, P, Infinity]];
      If[gr =!= 0,
        out += geoSum[cf, gr, t, sh, P, j >= m]]],
    {j, 0, Exponent[num, z]}];
  out];

(* inverse of a rational function of s: the polynomial part gives
   derivatives of DiracDelta[t], the proper part the residues; or $Failed *)
iltRational[R0_, s_, t_] := Module[{R = Together[R0], num, den, roots, res = 0, out, q, poly = 0, tl, lc},
  num = Numerator[R]; den = Denominator[R];
  If[!PolynomialQ[num, s] || !PolynomialQ[den, s], Return[$Failed]];
  q = PolynomialQuotient[num, den, s];
  If[q =!= 0,
    poly = Sum[Coefficient[q, s, j] If[j == 0, DiracDelta[t], Derivative[j][DiracDelta][t]],
               {j, 0, Exponent[q, s]}];
    num = PolynomialRemainder[num, den, s]; R = num/den];
  If[num === 0, Return[poly]];
  roots = rootsOf[den, s];
  If[roots === $Failed, Return[$Failed]];
  tl = Tally[roots];
  (* Inexact coefficients: the roots are only approximate, so Cancel cannot
     remove (s - p)^k from R (the leftover denominator vanishes only to
     rounding, and the residue is garbage).  Build g = (s - p)^k R from the
     factored denominator instead: num / (lc Prod_{other roots} (s - r)^m). *)
  If[!FreeQ[den, _Real],
    lc = Coefficient[den, s, Exponent[den, s]];
    Do[res += residueG[num/(lc Times @@ (((s - #[[1]])^#[[2]]) & /@ DeleteCases[tl, q])),
                       s, t, q[[1]], q[[2]]], {q, tl}],
    Do[res += residue[R, s, t, q[[1]], q[[2]]], {q, tl}]];
  If[!FreeQ[res, Limit] || !FreeQ[res, Indeterminate], Return[$Failed]];
  (* complex poles of real data, as Complex numbers or as roots of -1
     ((-1)^(1/3) for 1/(s^3 + 1)): the real form *)
  out = If[FreeQ[{num, den}, Complex] &&
           !FreeQ[res, Complex | Power[-1, Rational[_, 3 | 4 | 6]]] &&
           FreeQ[res, Power[-1, Rational[_, Except[2 | 3 | 4 | 6]]]],
    If[!FreeQ[den, _Real],
      (* real data, real t: the conjugate poles give a real result, so keep
         Re (the imaginary parts cancel to rounding) and drop the 0.0 + noise
         that the complex splitting leaves in the arguments *)
      tsimp[ComplexExpand[Re[res]]] /. Plus[z_Real, x__] /; z == 0 :> Plus[x],
      ComplexExpand[res]],
    tsimp[res]];
  If[!FreeQ[out, Indeterminate], Return[$Failed]];
  poly + out];

rationalQ[e_, s_] := Module[{R = Together[e]},
  PolynomialQ[Numerator[R], s] && PolynomialQ[Denominator[R], s]];

(* a value that holds for k > 0 *)
positive[k_, val_] := Which[
  TrueQ[Simplify[k > 0]], val,
  TrueQ[Simplify[k <= 0]], Throw[$Failed, tabFail],
  True, ConditionalExpression[val, k > 0]];

sqrtOf[a2_] := PowerExpand[Sqrt[a2]];

(* L^-1[E^(k/s)/s^(nu+1)] = (t/k)^(nu/2) BesselI[nu, 2 Sqrt[k t]] for Re nu > -1;
   for k = -a (negative by its form) the BesselJ form (t/a)^(nu/2)
   BesselJ[nu, 2 Sqrt[a t]] of the same entire function of k *)
iltBessel[k_, m1_, t_] := Module[{nu = m1 - 1},
  If[!NumericQ[nu] || !TrueQ[Re[nu] > -1], Throw[$Failed, tabFail]];
  If[negForm[k],
    (t/(-k))^(nu/2) BesselJ[nu, 2 Sqrt[-k t]],
    (t/k)^(nu/2) BesselI[nu, 2 Sqrt[k t]]]];

(* BesselJ[0, a t] and BesselJ[1, a t]/a for a^2 = a2; for a negative a2
   (1/Sqrt[s^2 - b^2], 1/Sqrt[s (s + 1)]) the same functions as BesselI[0, b t]
   and BesselI[1, b t]/b, b^2 = -a2 *)
besNeg[a2_] := TrueQ[NumericQ[a2] && Im[a2] == 0 && a2 < 0] || !NumericQ[a2] && negForm[a2];
besJ0[a2_, t_] := If[besNeg[a2], BesselI[0, sqrtOf[-a2] t], BesselJ[0, sqrtOf[a2] t]];
besJ1[a2_, t_] := If[besNeg[a2], BesselI[1, sqrtOf[-a2] t]/sqrtOf[-a2], BesselJ[1, sqrtOf[a2] t]/sqrtOf[a2]];

(* the table, for r with its constant factor already removed *)
tab[r_, s_, t_] := Replace[r, {
    s^m_. /; FreeQ[m, s] && !(NumericQ[m] && TrueQ[m >= 0]) :> t^(-m - 1)/Gamma[-m],
    Log[s]/s :> -EulerGamma - Log[t],
    1/(Sqrt[s] (k_. s + m_)) /; FreeQ[{k, m}, s] :>
      E^(-m t/k) Sqrt[t] Erf[Sqrt[-m t/k]]/(k Sqrt[-m t/k]),
    E^(k_. Sqrt[s]) /; FreeQ[k, s] :>
      positive[-k, -k E^(-k^2/(4 t))/(2 Sqrt[Pi] t^(3/2))],
    E^(k_. Sqrt[s])/s /; FreeQ[k, s] :> positive[-k, Erfc[-k/(2 Sqrt[t])]],
    E^(k_. Sqrt[s])/Sqrt[s] /; FreeQ[k, s] :>
      positive[-k, E^(-k^2/(4 t))/(Sqrt[Pi] Sqrt[t])],
    (k_. Sqrt[s] + a_)^(-1) /; FreeQ[{k, a}, s] :>
      (1/(Sqrt[Pi] Sqrt[t]) - (a/k) E^(a^2 t/k^2) Erfc[a Sqrt[t]/k])/k,
    E^(k_. s^-1) /; FreeQ[k, s] :> iltBessel[k, 0, t],
    E^(k_. s^-1) s^m_ /; FreeQ[{k, m}, s] :> iltBessel[k, -m, t],
    (k_. s^2 + a2_)^(-1/2) /; FreeQ[{k, a2}, s] :> besJ0[a2/k, t]/sqrtOf[k],
    s (k_. s^2 + a2_)^(-3/2) /; FreeQ[{k, a2}, s] :> t besJ0[a2/k, t]/k^(3/2),
    (k_. s^2 + a2_)^(-3/2) /; FreeQ[{k, a2}, s] :> t besJ1[a2/k, t]/k^(3/2),
    _ :> Throw[$Failed, tabFail]}];

tabC[F_, s_, t_] := Module[{c, r},
  {c, r} = splitConst[F, s];
  If[r === 1, Throw[$Failed, tabFail]];
  c tab[r, s, t]];

(* the normalisations {kappa, mu} (F(s) = G(kappa s + mu)) worth trying *)
shifts[F_, s_] := Module[{lin, quad},
  lin = Cases[{F}, p_ /; PolynomialQ[p, s] && Exponent[p, s] == 1 :>
               {Coefficient[p, s, 1], Coefficient[p, s, 0]}, Infinity];
  (* a quadratic also as a product: Sqrt[s (s + 1)] completes to (s + 1/2)^2 - 1/4 *)
  quad = Cases[{F}, p : (_Plus | _Times) /; PolynomialQ[p, s] && Exponent[p, s] == 2 &&
                 Coefficient[Expand[p], s, 1] =!= 0 && FreeQ[Coefficient[Expand[p], s, 2], s] :>
               {1, Coefficient[Expand[p], s, 1]/(2 Coefficient[Expand[p], s, 2])}, Infinity];
  DeleteCases[DeleteDuplicates[Join[{{1, 0}}, lin, quad]], {_, c_} /; !FreeQ[c, s]]];

(* the table after a normalisation, or $Failed *)
iltTable[F_, s_, t_] := Module[{g},
  Do[
    g = Catch[
      Module[{G = (F /. s -> (s - km[[2]])/km[[1]]) /. Power[p_, e_] :> Power[Expand[p], e]},
        G = PowerExpand[G, Assumptions -> s > 0];
        tabC[G, s, t]], tabFail];
    If[g =!= $Failed,
      Return[Simplify[(1/km[[1]]) E^(-km[[2]] t/km[[1]]) (g /. t -> t/km[[1]])], Module]],
    {km, shifts[F, s]}];
  $Failed];

(* Integrate[expr, {x, 0, t}]; when the definite integral does not close, the
   antiderivative A with A(t) - A(0+) (a limit, for a singular endpoint).
   Each Integrate has a budget of $IntegrateBudget seconds: these integrals
   are candidates (a convolution that does not close is a decline), and an
   integrand Integrate grinds on must not hold the transform.  The time
   variable is positive, so the integral is taken under t > 0: without it a
   symbolic-bound integral is a ConditionalExpression on t's range (#181). *)
$IntegrateBudget = 6;
iltIntegrate[expr_, {x_, 0, t_}] := Module[{r, A, lo},
  r = TimeConstrained[Quiet[Integrate[expr, {x, 0, t}, Assumptions -> t > 0]],
        $IntegrateBudget, $Failed];
  If[r =!= $Failed && FreeQ[r, Integrate], Return[r]];
  A = TimeConstrained[Quiet[Integrate[expr, x]], $IntegrateBudget, $Failed];
  If[A === $Failed || !FreeQ[A, Integrate], Return[$Failed]];
  lo = Quiet[Limit[A, x -> 0, Direction -> "FromAbove"]];
  If[!FreeQ[lo, Limit] || !FreeQ[lo, Infinity] || !FreeQ[lo, Indeterminate] ||
     !FreeQ[lo, ComplexInfinity] || !FreeQ[lo, x], Return[$Failed]];
  (A /. x -> t) - lo];

(* one term (constant factor removed), depth bounds the recursion *)
iltTerm[F_, s_, t_, depth_] := Module[{c, r, g, Fp, fs, tau, g1, g2, n, sym},
  If[depth > 3, Return[$Failed]];
  If[F === 0, Return[0]];
  {c, r} = splitConst[F, s];
  If[r === 1, Return[c DiracDelta[t]]];
  (* 7. a symbolic derivative *)
  If[MatchQ[r, Derivative[_Integer?Positive][_Symbol][s]],
    n = r[[0, 0, 1]]; sym = r[[0, 1]];
    Return[c (-t)^n InverseLaplaceTransform[sym[s], s, t]]];
  (* 1. delays and geometric series of delays; an exponential shift that
     does not factor out is a decline, never dropped *)
  If[hasLinExp[r, s],
    g = geomILT[r, s, t, depth];
    Return[If[g === $Failed, $Failed, c g]]];
  (* 2. rational *)
  If[rationalQ[r, s], Return[With[{q = iltRational[r, s, t]}, If[q === $Failed, $Failed, c q]]]];
  (* 3. table *)
  g = iltTable[r, s, t];
  If[g =!= $Failed, Return[c g]];
  (* 4. differentiation in s *)
  If[!FreeQ[r, Log] || !FreeQ[r, ArcTan] || !FreeQ[r, ArcCot],
    Fp = Together[D[r, s]];
    If[TrueQ[Quiet[Limit[r, s -> Infinity]] == 0],
      g = iltSum[Fp, s, t, depth + 1];
      If[g =!= $Failed, Return[tsimp[-c g/t]]]]];
  (* 5. division by s: a factor s^-m peeled one power at a time *)
  If[MemberQ[If[Head[r] === Times, List @@ r, {r}], s^_?Negative],
    g1 = iltTerm[Together[r s], s, t, depth + 1];
    If[g1 =!= $Failed,
      g = iltIntegrate[g1 /. t -> tau, {tau, 0, t}];
      If[g =!= $Failed, Return[c tsimp[g]]]]];
  (* 6. convolution (and division by s for a lone 1/s factor) *)
  fs = If[Head[r] === Times, List @@ r, {r}];
  If[Length[fs] >= 2,
    Do[
      With[{A = Times @@ fs[[sub]], B = Times @@ Delete[fs, List /@ sub]},
        g1 = iltTerm[A, s, t, depth + 1];
        If[g1 =!= $Failed,
          If[B === 1/s,
            g = iltIntegrate[g1 /. t -> tau, {tau, 0, t}],
            g2 = iltTerm[B, s, t, depth + 1];
            g = If[g2 === $Failed, $Failed,
              iltIntegrate[(g1 /. t -> tau) (g2 /. t -> t - tau), {tau, 0, t}]]];
          If[g =!= $Failed, Return[c tsimp[g], Module]]]],
      {sub, Subsets[Range[Length[fs]], {1, Length[fs] - 1}]}]];
  $Failed];

iltSum[F_, s_, t_, depth_] := Module[{ts, rs, e = F, g},
  If[depth > 4, Return[$Failed]];
  (* the shifts of the whole sum first: (1 + E^-s)/(s (1 - E^-s)) is one series *)
  If[hasLinExp[e, s],
    g = geomILT[e, s, t, depth];
    If[g =!= $Failed, Return[g]]];
  If[!rationalQ[e, s], e = Expand[e]];
  ts = If[rationalQ[e, s], {e}, terms[e]];
  rs = iltTerm[#, s, t, depth] & /@ ts;
  If[!MemberQ[rs, $Failed], Return[Total[rs]]];
  (* a sum whose terms are no transforms of functions but which vanishes at
     infinity (Sqrt[s + 1] - Sqrt[s]): differentiation in s on the whole *)
  If[Length[ts] > 1 && depth < 2 && !FreeQ[F, Power[_, _Rational]] &&
     TrueQ[Quiet[Limit[F, s -> Infinity]] == 0],
    g = iltSum[Together[D[F, s]], s, t, depth + 1];
    If[g =!= $Failed, Return[tsimp[-g/t]]]];
  $Failed];

Transforms`ILT[F_List, s_, t_, opts___] := InverseLaplaceTransform[#, s, t, opts] & /@ F;
Transforms`ILT[F_, s_Symbol, t_] := Module[{r},
  r = Catch[iltSum[F, s, t, 0]];
  If[r === $Failed || !FreeQ[r, Limit], $Failed, r]];
(* the multivariate transform, one variable at a time (innermost first) *)
Transforms`ILT[F_, ss : {__Symbol}, ts_List, opts___] /; Length[ss] == Length[ts] :=
  Module[{r = F},
    Do[r = If[{opts} === {}, Transforms`ILT[r, ss[[i]], ts[[i]]],
                             Transforms`ILT[r, ss[[i]], ts[[i]], opts]];
       If[r === $Failed, Return[$Failed, Module]],
      {i, Length[ss]}];
    r];
(* options: Assumptions is added to $Assumptions; GenerateConditions and the
   others change nothing here *)
Transforms`ILT[F_, s_Symbol, t_, opts__Rule] := Module[{as = Assumptions /. {opts} /. Assumptions -> True},
  If[as === Automatic, as = True];
  Block[{$Assumptions = $Assumptions && as}, Transforms`ILT[F, s, t]]];

(* ------------------------------------------------------------- Fourier *)

(* the transform of h at unit argument, for the special heads *)
special[h_, v_] := Switch[h,
  UnitBox, Sinc[v/2]/Sqrt[2 Pi],
  UnitTriangle, Sinc[v/2]^2/Sqrt[2 Pi],
  Sinc, Sqrt[Pi/2] (Sign[1 - v] + Sign[1 + v])/2,
  DiracDelta, 1/Sqrt[2 Pi],
  HeavisideTheta, I/(Sqrt[2 Pi] v) + Sqrt[Pi/2] DiracDelta[v],
  Sign, I Sqrt[2/Pi]/v,
  Abs, -Sqrt[2/Pi]/v^2,
  _, $Failed];

linearIn[u_, x_] := PolynomialQ[u, x] && Exponent[u, x] == 1;

(* the transform at v of a rational function of t, or $Failed *)
ftRational[R0_, t_, v_] := Module[{R = Together[R0], num, den, q, rem, roots, tl,
                                    up = 0, lo = 0, re = 0, x, Ip, Im0, res, poly = 0},
  num = Numerator[R]; den = Denominator[R];
  If[!PolynomialQ[num, t] || !PolynomialQ[den, t], Return[$Failed]];
  q = PolynomialQuotient[num, den, t];
  rem = PolynomialRemainder[num, den, t];
  If[q =!= 0,
    poly = Sum[Coefficient[q, t, j] Sqrt[2 Pi] (-I)^j Derivative[j][DiracDelta][v],
               {j, 0, Exponent[q, t]}]];
  If[rem === 0 || FreeQ[den, t], Return[poly]];
  (* c/(t^2 + a^2) with a symbolic: the reference's closed form, valid for
     every complex a off the real axis *)
  If[FreeQ[rem, t] && Exponent[den, t] == 2 && Coefficient[den, t, 1] === 0 &&
     !NumericQ[Coefficient[den, t, 0]/Coefficient[den, t, 2]],
    With[{a = PowerExpand[Sqrt[Coefficient[den, t, 0]/Coefficient[den, t, 2]]],
          k = rem/Coefficient[den, t, 2]},
      Return[poly + k (Sqrt[Pi/2]*((-1 + E^(2*a*v))*Sign[v]*(-1 + Sign[Abs[Re[a]]]) +
        2*(E^(2*a*v)*HeavisideTheta[-(v*Sign[Re[a]])] + HeavisideTheta[v*Sign[Re[a]]])*
        Sign[Re[a]]))/(2*a*E^(a*v))]]];
  roots = rootsOf[den, t];
  If[roots === $Failed, Return[$Failed]];
  tl = Tally[roots];
  Do[
    With[{p = pk[[1]], k = pk[[2]], im = Im[N[pk[[1]]]]},
      If[!NumericQ[im], Return[$Failed, Module]];
      res = residue[rem/den, t, I x, p, k];
      Which[
        im > 0, up += res,
        im < 0, lo += res,
        k == 1, re += res,
        True, Return[$Failed, Module]]],
    {pk, tl}];
  If[!FreeQ[{up, lo, re}, Limit], Return[$Failed]];
  Ip = Simplify[ComplexExpand[2 Pi I (up + re/2)]] /. x -> v;   (* v > 0 *)
  Im0 = Simplify[ComplexExpand[-2 Pi I (lo + re/2)]] /. x -> v; (* v < 0 *)
  Ip = Ip/Sqrt[2 Pi]; Im0 = Im0/Sqrt[2 Pi];
  poly + Which[
    TrueQ[Simplify[(Ip /. v -> -v) - Im0] == 0], Ip /. v -> Abs[v],
    TrueQ[Simplify[(Ip /. v -> -v) + Im0] == 0], Sign[v] (Ip /. v -> Abs[v]),
    True, HeavisideTheta[v] Ip + HeavisideTheta[-v] Im0]];

(* the transform of a core (no exponential factor beyond E^(...Abs[t]) and
   the Gaussian), or $Failed *)
ftCore[r_, t_, v_] := Module[{h, u, al, be, g},
  If[r === 1, Return[Sqrt[2 Pi] DiracDelta[v]]];
  If[Head[r] === Derivative[_][DiracDelta] || (Head[r] =!= Symbol && MatchQ[Head[r], Derivative[_Integer][DiracDelta]]),
    u = r[[1]];
    If[!linearIn[u, t], Return[$Failed]];
    al = Coefficient[u, t, 1]; be = Coefficient[u, t, 0];
    With[{m = Head[r][[1]]},
      Return[(1/Abs[al]) E^(-I be v/al) (-I v/al)^m/Sqrt[2 Pi]]]];
  If[Head[r] === Symbol || Length[r] != 1, Return[$Failed]];
  h = Head[r]; u = r[[1]];
  If[!linearIn[u, t], Return[$Failed]];
  al = Coefficient[u, t, 1]; be = Coefficient[u, t, 0];
  If[h === Sinc && be === 0,
    Return[Sqrt[Pi/2] (Sign[al - v] + Sign[al + v])/(2 al)]];
  g = special[h, v/al];
  If[g === $Failed, Return[$Failed]];
  (1/Abs[al]) E^(-I be v/al) g];

(* one term c E^P t^n others of f *)
ftTerm[term_, t_, v_] := Module[{c, r, fs, ex, P = 0, n = 0, oth = {}, p0, p1, p2, k,
                                 al, core, g, w},
  {c, r} = splitConst[term, t];
  fs = If[Head[r] === Times, List @@ r, {r}];
  Do[Which[
      MatchQ[f, Power[E, _]], P += f[[2]],
      f === t, n += 1,
      MatchQ[f, Power[t, _Integer?Positive]], n += f[[2]],
      True, AppendTo[oth, f]],
    {f, fs}];
  P = Expand[P];
  (* the Abs[t] part, then a polynomial of degree <= 2 *)
  al = -Coefficient[P, Abs[t]];
  If[!FreeQ[al, t], Return[$Failed]];
  P = Expand[P + al Abs[t]];
  If[!PolynomialQ[P, t] || Exponent[P, t] > 2, Return[$Failed]];
  p2 = -Coefficient[P, t, 2]; p1 = Coefficient[P, t, 1]; p0 = Coefficient[P, t, 0];
  (* g as a function of w (the transform before modulation / t^n) *)
  Which[
    p2 =!= 0,
      If[oth =!= {} || al =!= 0, Return[$Failed]];
      g = 1/Sqrt[2 p2] E^((p1 + I w)^2/(4 p2)); k = 0,
    al =!= 0,
      k = p1/I;
      If[!FreeQ[k, Complex] || !FreeQ[k, I], Return[$Failed]];
      Which[
        oth === {}, g = Sqrt[2/Pi] al/(al^2 + w^2),
        oth === {Sign[t]}, g = I Sqrt[2/Pi] w/(al^2 + w^2),
        True, Return[$Failed]],
    MatchQ[oth, {HeavisideTheta[t]}] && p1 =!= 0 && !FreeQ[p1/I, Complex] ,
      (* a one-sided exponential E^(-alpha t + I k t): alpha the non-imaginary part *)
      With[{re1 = ComplexExpand[Re[p1]], im1 = ComplexExpand[Im[p1]]},
        g = 1/(Sqrt[2 Pi] (-re1 - I w)); k = im1],
    MatchQ[oth, {HeavisideTheta[t]}] && p1 =!= 0 && FreeQ[p1, I] && FreeQ[p1, Complex],
      g = 1/(Sqrt[2 Pi] (-p1 - I w)); k = 0,
    True,
      k = p1/I;
      If[!FreeQ[k, Complex] || !FreeQ[k, I], Return[$Failed]];
      core = Times @@ oth;
      If[n > 0 && (core === 1 || rationalQ[core, t]),
        core = core t^n; n = 0];
      g = If[core =!= 1 && rationalQ[core, t] && !MatchQ[core, _HeavisideTheta | _Sign | _Abs],
            ftRational[core, t, w], ftCore[core, t, w]];
      If[g === $Failed, Return[$Failed]]];
  g = E^p0 Nest[-I D[#, w] &, g, n];
  c (g /. w -> v + k)];

(* the default ({0, 1}) transform of f at v, or $Failed *)
ftG[f_, t_, v_] := Module[{e, rs},
  e = f /. {Cos[x_] /; !FreeQ[x, t] :> (E^(I x) + E^(-I x))/2,
            Sin[x_] /; !FreeQ[x, t] :> (E^(I x) - E^(-I x))/(2 I)};
  e = Expand[e];
  rs = ftTerm[#, t, v] & /@ terms[e];
  If[MemberQ[rs, $Failed], $Failed, Total[rs]]];

(* f(|t|) and Sign[t] f(|t|) for the cosine and sine transforms *)
absRules[t_] := {Abs[t]^n_Integer?EvenQ :> t^n, Sign[t]^n_Integer?EvenQ :> 1,
                 Sign[t] Abs[t]^n_Integer?OddQ :> t^n, Sign[t] Abs[t] :> t};
evenExt[f_, t_] := If[TrueQ[Simplify[(f /. t -> -t) - f] == 0], f,
                      Expand[f /. t -> Abs[t]] //. absRules[t]];
oddExt[f_, t_] := If[TrueQ[Simplify[(f /. t -> -t) + f] == 0], f,
                     Expand[Sign[t] (f /. t -> Abs[t])] //. absRules[t]];

(* kind: 1 forward, -1 inverse, 2 cosine, 3 sine, -2 / -3 their inverses *)
Transforms`FT[f_, t_Symbol, w_, {a_, b_}, kind_] := Module[{g, x, fac, e},
  (* a symbolic derivative: -I b w times the transform (I b w for the inverse) *)
  If[Abs[kind] == 1,
    e = Expand[f];
    If[MatchQ[e, c_. Derivative[_Integer?Positive][_Symbol][t] /; FreeQ[c, t]],
      Return[With[{c = e /. Derivative[__][_][t] -> 1, d = Cases[{e}, Derivative[__][_][t], Infinity][[1]]},
        c (-kind I b w)^(d[[0, 0, 1]]) If[kind == 1, FourierTransform, InverseFourierTransform][
          d[[0, 1]][t], t, w, Sequence @@ If[{a, b} === {0, 1}, {}, {FourierParameters -> {a, b}}]]]]]];
  fac = Sqrt[Abs[b]/(2 Pi)^(1 - Sign[kind] a)] Sqrt[2 Pi];
  g = Switch[Abs[kind],
    1, ftG[f, t, x],
    2, ftG[evenExt[f, t], t, x],
    3, With[{q = ftG[oddExt[f, t], t, x]}, If[q === $Failed, $Failed, q/I]]];
  If[g === $Failed || !FreeQ[g, Limit], Return[$Failed]];
  g = g /. x -> If[kind == -1, -b w, b w];
  (* the even heads lose a sign in their argument; the DiracDelta terms are
     simplified one by one, apart from the ordinary part *)
  g = fac g /. {(h : Sinc | UnitBox | UnitTriangle | DiracDelta)[-u_] :> h[u],
                 Derivative[n_][DiracDelta][-u_] :> (-1)^n Derivative[n][DiracDelta][u]};
  If[FreeQ[g, DiracDelta], Return[Simplify[g]]];
  g = terms[Expand[g]];
  Simplify[Total[Select[g, FreeQ[#, DiracDelta] &]]] +
    Total[Simplify /@ Select[g, !FreeQ[#, DiracDelta] &]]];

(* ------------------------------------- forward Laplace: periodic functions *)

(* Transforms`LTPeriodic[f, t, s, as]: the Laplace transform of a function
   that is periodic, or periodic up to a polynomial in the period index -- a
   step function -- called by src/calculus/laplace.c for a factor carrying
   Floor, Ceiling, Round, IntegerPart, FractionalPart, Mod, SawtoothWave,
   SquareWave, TriangleWave, or Abs / Sign / UnitStep / HeavisideTheta /
   Max / Min of a trigonometric function.  $Failed outside that class.

   1. Everything is written with Floor, Abs and Sign:  Ceiling[u] = Floor[u] + 1,
      Round[u] = Floor[u + 1/2], Mod[u, m] = u - m Floor[u/m],
      SawtoothWave[u] = u - Floor[u], SquareWave[u] = (-1)^Floor[2 u],
      TriangleWave[u] = 1 - 4 Abs[u - 1/4 - Floor[u + 1/4]],
      Max[a, b] = (a + b + Abs[a - b])/2, UnitStep[g] = (1 + Sign[g])/2 (each
      up to a set of measure zero, which the integral does not see).
   2. Each Floor[c t + d] has the lattice period 1/|c|, each Sin / Cos[c t + d]
      the period Pi/|c| up to a sign; the period T is their least common
      multiple (the periods must be commensurable).
   3. With t = k T + tau, 0 < tau < T, the period index k an integer >= 0:
      Floor[c t + d] = c T k + Floor[c tau + d] and Sin[c t + d] =
      (-1)^(c T k/Pi) Sin[c tau + d].  (0, T) is cut where some Floor jumps,
      some Sin / Cos vanishes, or the argument of an Abs / Sign changes sign;
      on each piece every Floor is a constant and every Abs / Sign is resolved
      by its sign at the midpoint, so f = phi_i(k, tau), polynomial in k up
      to factors (-1)^(j k).
   4. F(s) = Sum_k E^(-s T k) Sum_i Integrate[phi_i(k, tau) E^(-s tau),
      {tau, T x_i, T x_(i+1)}]; each term c k^m z^k sums to c (z d/dz)^m
      1/(1 - z), |z| = E^(-s T) < 1 for s > 0.  A purely periodic f has m = 0
      throughout: this is the formula F(s) = Integral over one period /
      (1 - E^(-s T)).
   5. The result is written in the smaller of its exponential form and its
      hyperbolic form (ltpHyp): LaplaceTransform[t - Floor[t], t, s] =
      (2 + s - s Coth[s/2])/(2 s^2), LaplaceTransform[Floor[t], t, s] =
      1/((-1 + E^s) s). *)

ltpRules = {
  Ceiling[u_] :> Floor[u] + 1,
  Round[u_] :> Floor[u + 1/2],
  IntegerPart[u_] :> Floor[u],
  FractionalPart[u_] :> u - Floor[u],
  Mod[u_, m_] :> u - m Floor[u/m],
  Mod[u_, m_, d_] :> u - m Floor[(u - d)/m],
  SawtoothWave[u_] :> u - Floor[u],
  SquareWave[u_] :> (-1)^Floor[2 u],
  TriangleWave[u_] :> 1 - 4 Abs[u - 1/4 - Floor[u + 1/4]],
  Max[a_, b_] :> (a + b + Abs[a - b])/2,
  Min[a_, b_] :> (a + b - Abs[a - b])/2,
  UnitStep[g_] :> (1 + Sign[g])/2,
  HeavisideTheta[g_] :> (1 + Sign[g])/2};

(* {c, d} with u == c x + d, c != 0 free of x; $Failed otherwise *)
ltpLinear[u_, x_] := Module[{e = Expand[u], c, d},
  c = Coefficient[e, x]; d = Expand[e - c x];
  If[c === 0 || !FreeQ[{c, d}, x], $Failed, {c, d}]];

(* |c| for a c whose sign the assumptions decide *)
ltpAbs[c_, as_] := Which[TrueQ[Simplify[c > 0, as]], c,
                         TrueQ[Simplify[c < 0, as]], -c, True, Throw[$Failed, ltp]];

ltpNum[e_] := With[{v = N[e]}, If[NumericQ[v] && Im[v] == 0, Re[v], Throw[$Failed, ltp]]];

(* the points x in (0, 1) where u == c (T x) + d meets off + j (j an
   integer), the lattice having the spacing per *)
ltpLattice[{c_, d_}, T_, per_, off_] := Module[{n = Together[c T/per], lo, hi, x0},
  If[!IntegerQ[n] || Abs[n] > 400, Throw[$Failed, ltp]];
  x0 = Together[(d - off)/per];
  lo = ltpNum[Min[x0, x0 + n]]; hi = ltpNum[Max[x0, x0 + n]];
  Select[Table[(j - x0)/n, {j, Ceiling[lo], Floor[hi]}],
         0 < ltpNum[#] < 1 &]];

(* the zeros in (a, b) (x units, tau = T x) of the factor q of an Abs / Sign
   argument; Automatic when q is of no recognised kind *)
ltpZeros[q_, tau_, T_, a_, b_] := Module[{lin, r, xs},
  Which[
    FreeQ[q, tau], {},
    PolynomialQ[q, tau],
      r = Quiet[tau /. Solve[q == 0, tau]];
      If[!ListQ[r] || !FreeQ[r, tau], Return[Automatic]];
      xs = Select[Together[#/T] & /@ r, NumericQ[N[#]] && Im[N[#]] == 0 &];
      Select[xs, ltpNum[a] < ltpNum[#] < ltpNum[b] &],
    MatchQ[q, (Sin | Cos)[_]] && (lin = ltpLinear[q[[1]], tau]) =!= $Failed,
      (* zeros of Sin at j Pi, of Cos at Pi/2 + j Pi *)
      xs = Table[(j Pi + If[Head[q] === Cos, Pi/2, 0] - lin[[2]])/(lin[[1]] T),
                 {j, Ceiling[ltpNum[Min[lin[[1]] T a, lin[[1]] T b] + lin[[2]]]/Pi - 1],
                     Floor[ltpNum[Max[lin[[1]] T a, lin[[1]] T b] + lin[[2]]]/Pi + 1]}];
      Select[xs, ltpNum[a] < ltpNum[#] < ltpNum[b] &],
    MatchQ[q, _^_Integer], ltpZeros[q[[1]], tau, T, a, b],
    True, Automatic]];

(* Abs[g] (sgn False) or Sign[g] (sgn True) on the piece (a, b) *)
ltpAbsSign[g0_, sgn_, k_, tau_, T_, a_, b_] := Module[{g, fs, ks, rest, z, v, pts},
  g = ltpResolveAS[g0, k, tau, T, a, b];
  fs = If[Head[g] === Times, List @@ g, {g}];
  ks = Select[fs, MatchQ[#, _ltpSgn] &];
  rest = Times @@ Select[fs, !MatchQ[#, _ltpSgn] &];
  If[!FreeQ[rest, k], rest = Expand[rest]];          (* k - k cancels *)
  If[!FreeQ[rest, k], Throw[$Failed, ltp]];
  (* a sign change inside the piece: cut it there *)
  Do[z = ltpZeros[q, tau, T, a, b];
     If[z === Automatic, Continue[]];
     If[z =!= {}, Throw[First[z], ltpSplit]],
     {q, If[Head[rest] === Times, List @@ rest, {rest}]}];
  pts = Table[a + (b - a) j/8, {j, 1, 7}];
  v = Sign[ltpNum[rest /. tau -> T #]] & /@ pts;
  If[Length[Union[v]] != 1 || v[[1]] == 0, Throw[$Failed, ltp]];
  If[sgn, v[[1]] Times @@ ks, v[[1]] rest]];

ltpResolveAS[e_, k_, tau_, T_, a_, b_] :=
  e /. {Abs[g_] :> ltpAbsSign[g, False, k, tau, T, a, b],
        Sign[g_] :> ltpAbsSign[g, True, k, tau, T, a, b]};

(* f(k T + tau) on the piece (a, b) of (0, 1), every Floor / Abs / Sign
   resolved *)
ltpPiece[h_, k_, tau_, T_, a_, b_] := Module[{h1, h2, eps = (b - a)/10^6},
  h1 = h /. Floor[u_] :> Module[{l = ltpLinear[u, k], al, be, f1, f2},
    {al, be} = If[l === $Failed, {0, Expand[u]}, l];
    If[!FreeQ[be, k] || !IntegerQ[Together[al]], Throw[$Failed, ltp]];
    f1 = Floor[ltpNum[be /. tau -> T (a + eps)]];
    f2 = Floor[ltpNum[be /. tau -> T (b - eps)]];
    If[f1 != f2, Throw[$Failed, ltp]];
    al k + f1];
  (* the period index cancels only once each sum carrying it is expanded:
     Sin[t/2 - Floor[t/2]] at t = 2 k + tau is Sin[(2 k + tau)/2 - k], which
     is Sin[tau/2] (issue #281); bottom-up, so arguments of Sin / Cos and
     bases of powers are reached *)
  h1 = MapAll[If[Head[#] === Plus && !FreeQ[#, k], Expand[#], #] &, h1];
  h2 = h1 /.(hd : Sin | Cos)[u_] /; !FreeQ[u, k] :> Module[{l = ltpLinear[u, k], m},
    If[l === $Failed || !FreeQ[l[[2]], k], Throw[$Failed, ltp]];
    m = Together[l[[1]]/Pi];
    If[!IntegerQ[m], Throw[$Failed, ltp]];
    ltpSgn[m k] hd[l[[2]]]];
  (* (-1)^(j k) stays the inert ltpSgn[j k] until the sum: k is not known
     real, and Abs[(-1)^k] would not be 1 *)
  h2 = h2 /. (-1)^e_ /; !FreeQ[e, k] :> ltpSgn[e];
  ltpResolveAS[h2, k, tau, T, a, b]];

(* F, rational in E^w (every exponential of s a power of one), written with
   hyperbolic functions of w: numerator and denominator, polynomials in
   q = E^(w/2), are each divided by q to the power at the centre of their
   exponent range, so a q^j + b q^-j becomes (a + b) Cosh[j w/2] +
   (a - b) Sinh[j w/2]; whatever power of q is left over stays an
   exponential.  1/(E^s - 1) - 1/s ... -> Coth[s/2], E^(s/2)/(E^s - 1) ->
   Csch[s/2]/2.  F itself when it is not of that form. *)
(* {w, the exponents of s in F as integer multiples of w}, or $Failed *)
ltpBase[F_, s_] := Module[{es, r},
  es = Union[Cases[{F}, E^e_ /; !FreeQ[e, s] :> e, Infinity]];
  If[es === {}, Return[$Failed]];
  r = Together[#/es[[1]]] & /@ es;
  If[!AllTrue[r, MatchQ[#, _Integer | _Rational] &], Return[$Failed]];
  (* oriented so that E^w grows with s *)
  With[{w = es[[1]] (GCD @@ Numerator[r])/(LCM @@ Denominator[r])},
    If[TrueQ[Coefficient[Expand[w], s] < 0], -w, w]]];

(* F factored as a rational function of E^w: E^(3 s) - 1 is not split into
   cyclotomic factors, (-1 + E^s)^3 is kept *)
ltpFactor[F_, s_] := Module[{w = ltpBase[F, s], q},
  If[w === $Failed, Return[Factor[F]]];
  Factor[Together[F /. E^e_ /; !FreeQ[e, s] :> q^Together[e/w]]] /. q -> E^w];

ltpHyp[F_, s_] := Module[{w = ltpBase[F, s], q, R, toH, nh, dh},
  If[w === $Failed, Return[F]];
  R = Together[F /. E^e_ /; !FreeQ[e, s] :> q^(2 Together[e/w])];
  If[!PolynomialQ[Numerator[R], q] || !PolynomialQ[Denominator[R], q], Return[F]];
  toH[p_] := Module[{cl = CoefficientList[p, q], nz, c},
    nz = Select[Range[0, Length[cl] - 1], cl[[# + 1]] =!= 0 &];
    c = (Min[nz] + Max[nz])/2;
    {Sum[cl[[j + 1]] (Cosh[(j - c) w/2] + Sinh[(j - c) w/2]), {j, 0, Length[cl] - 1}], c}];
  nh = toH[Numerator[R]]; dh = toH[Denominator[R]];
  (* the hyperbolic factor of the denominator is divided into the numerator
     term by term: Cosh/Sinh -> Coth, 1/Sinh -> Csch *)
  With[{df = Factor[Expand[dh[[1]]]]},
    With[{fs = If[Head[df] === Times, List @@ df, {df}]},
      With[{H = Times @@ Select[fs, !FreeQ[#, Sinh | Cosh] &],
            P = Times @@ Select[fs, FreeQ[#, Sinh | Cosh] &]},
        With[{x = Together[Expand[Expand[nh[[1]]]/H]]},
          (* the numeric content cancels: (2 + 2 s - 2 s Coth[s])/(2 s^2) *)
          With[{n = Expand[Numerator[x]], d = Expand[Denominator[x] P]},
            With[{c = GCD[ltpContent[n], ltpContent[d]]},
              Expand[n/c]/Expand[d/c]]]]]]] E^((nh[[2]] - dh[[2]]) w/2)];

(* the gcd of the rational coefficients of the terms of an expanded p *)
ltpContent[p_] := Module[{ts = If[Head[p] === Plus, List @@ p, {p}]},
  Abs[GCD @@ Map[Which[NumberQ[#], #,
                       Head[#] === Times && NumberQ[First[#]], First[#],
                       True, 1] &, ts]]];

(* Sum_{k >= 0} k^m z^k *)
ltpGeo[m_, z_] := Module[{Z}, Nest[Together[Z D[#, Z]] &, 1/(1 - Z), m] /. Z -> z];

(* Sum_{k >= 0} of the expanded summand e, a sum of c k^m z^k *)
ltpSum[e_, k_] := Total[Map[Function[term, Module[{fs, c = 1, m = 0, z = 1, l},
    fs = If[Head[term] === Times, List @@ term, {term}];
    Do[Which[
         FreeQ[x, k], c = c x,
         x === k, m = m + 1,
         MatchQ[x, k^_Integer?Positive], m = m + x[[2]],
         MatchQ[x, _^_] && FreeQ[x[[1]], k] && (l = ltpLinear[x[[2]], k]) =!= $Failed &&
           FreeQ[l, k],
           c = c x[[1]]^l[[2]]; z = z x[[1]]^l[[1]],
         True, Throw[$Failed, ltp]], {x, fs}];
    c ltpGeo[m, z]]], If[Head[e] === Plus, List @@ e, {e}]]];

$ltpHeads = Floor | Ceiling | Round | IntegerPart | FractionalPart | Mod |
            SawtoothWave | SquareWave | TriangleWave;

Transforms`LTPeriodic[f_, t_Symbol, s_, as_] := Catch[Module[
  {g, fl, tr, pers, T, xs, k, tau, h, pieces, total, F, cands, x, split},
  (* IntegerPart and FractionalPart are Floor forms for a nonnegative argument *)
  Do[If[!TrueQ[Simplify[u >= 0, t > 0 && as]], Throw[$Failed, ltp]],
     {u, Cases[{f}, (IntegerPart | FractionalPart)[u_] :> u, Infinity]}];
  g = f //. ltpRules;
  fl = Union[Cases[{g}, Floor[u_] /; !FreeQ[u, t] :> u, Infinity]];
  tr = Union[Cases[{g}, (hd : Sin | Cos)[u_] /; !FreeQ[u, t] && FreeQ[u, Floor] :> {hd, u},
                   Infinity]];
  (* nothing periodic is left (Ceiling[t] - Floor[t] is 1): the transform of
     what is *)
  If[FreeQ[g, Floor | Abs | Sign] && FreeQ[f, Abs | Sign | Max | Min | UnitStep | HeavisideTheta],
    Throw[If[TrueQ[as], LaplaceTransform[g, t, s],
                        LaplaceTransform[g, t, s, Assumptions -> as]], ltp]];
  If[fl === {} && FreeQ[g, Abs | Sign], Throw[$Failed, ltp]];
  fl = ltpLinear[#, t] & /@ fl;
  tr = With[{l = ltpLinear[#[[2]], t]}, If[l === $Failed, $Failed,
                                              {l, If[#[[1]] === Cos, Pi/2, 0]}]] & /@ tr;
  If[MemberQ[fl, $Failed] || MemberQ[tr, $Failed] || fl === {} && tr === {}, Throw[$Failed, ltp]];
  pers = Join[1/ltpAbs[#[[1]], as] & /@ fl, Pi/ltpAbs[#[[1, 1]], as] & /@ tr];
  (* the least common multiple of commensurable periods *)
  With[{r = Together[#/pers[[1]]] & /@ pers},
    If[!AllTrue[r, MatchQ[#, _Integer | _Rational] &], Throw[$Failed, ltp]];
    T = pers[[1]] (LCM @@ Numerator[r])/(GCD @@ Denominator[r])];
  (* the cuts of (0, 1): Floor jumps and trigonometric zeros *)
  xs = Join[{0, 1},
    Flatten[ltpLattice[#, T, 1, 0] & /@ fl],
    Flatten[ltpLattice[#[[1]], T, Pi, #[[2]]] & /@ tr]];
  h = g /. t -> k T + tau;
  Do[
    xs = SortBy[DeleteDuplicatesBy[xs, Round[ltpNum[#] 10^10] &], ltpNum];
    If[Length[xs] > 400, Throw[$Failed, ltp]];
    split = Catch[
      pieces = Table[{xs[[i]], xs[[i + 1]], ltpPiece[h, k, tau, T, xs[[i]], xs[[i + 1]]]},
                     {i, Length[xs] - 1}];
      None, ltpSplit];
    If[split === None, Break[]];
    AppendTo[xs, split];
    If[it == 40, Throw[$Failed, ltp]],
    {it, 40}];
  If[!FreeQ[pieces[[All, 3]], Floor | Abs | Sign | $ltpHeads | Max | Min | UnitStep | HeavisideTheta | t],
    Throw[$Failed, ltp]];
  total = Total[Map[Function[pc, Module[{v},
      v = Integrate[pc[[3]] E^(-s tau), {tau, T pc[[1]], T pc[[2]]},
                    Assumptions -> s > 0 && as];
      If[Head[v] === ConditionalExpression, v = v[[1]]];
      If[!FreeQ[v, Integrate | Indeterminate | DirectedInfinity | ComplexInfinity],
        Throw[$Failed, ltp]];
      (* Integrate gives Sin[c tau] E^(-s tau) over an interval in complex
         exponentials (E^(I - 2 s)/(-I + 2 s) ...): back to the real form
         when the integrand is real -- free of I, and s, the period index k and every parameter
         real -- so the period factor (1 - E^(-s T)) cancels by Factor *)
      If[!FreeQ[v, Complex] && FreeQ[pc[[3]], Complex] &&
         AllTrue[Complement[Union[Cases[{v}, x_Symbol /; !NumericQ[x], Infinity]], {s, k}],
                 TrueQ[Simplify[Element[#, Reals], as]] &],
        v = ComplexExpand[v]];
      v]], pieces]];
  F = Together[ltpSum[Expand[E^(-s T k) total /. ltpSgn[e_] :> (-1)^e], k]];
  If[!FreeQ[F, k | tau], Throw[$Failed, ltp]];
  (* the exponential form or its hyperbolic rewriting, whichever is smaller *)
  F = ltpFactor[F, s];
  (* the hyperbolic form when it leaves no exponential and is not much
     larger: Coth[s/2] for the sawtooth, 1/((-1 + E^s) s) for Floor[t] *)
  With[{hy = ltpHyp[F, s]},
    If[FreeQ[hy, E^_] && LeafCount[hy] <= 3/2 LeafCount[F], hy, F]]], ltp];

End[];
$ContextPath = Transforms`savedContextPath;
