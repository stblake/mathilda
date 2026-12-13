(* Transforms.m -- InverseLaplaceTransform, FourierTransform and its
   relatives (InverseFourierTransform, FourierSinTransform,
   FourierCosTransform, InverseFourierSinTransform, InverseFourierCosTransform).

   Loaded lazily by src/calculus/transforms_extra.c on the first call of one of
   those heads, which then calls Transforms`ILT[F, s, t] or
   Transforms`FT[f, t, w, {a, b}, kind].  Either returns $Failed for an input
   outside its coverage, and the builtin then stays unevaluated (or, for the
   Fourier family, falls back to the defining integral through Integrate).

   INVERSE LAPLACE.  F is split into terms (linearity, constant factors out).
   A term is inverted, in this order, by
     1. a delay E^(-c s), c >= 0:        HeavisideTheta[t - c] f(t - c);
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
residue[R_, x_, z_, p_, k_] := Module[{g = Cancel[(x - p)^k R]},
  E^(p z) Sum[Binomial[k - 1, j] Together[D[g, {x, j}] /. x -> p] z^(k - 1 - j),
              {j, 0, k - 1}]/(k - 1)!];

(* ---------------------------------------------------- inverse Laplace *)

(* the delay of E^(-c s) factors of r: {c, rest} (c = 0 when none) *)
delay[r_, s_] := Module[{es, c},
  es = Union[Cases[{r}, E^e_ /; !FreeQ[e, s] :> e, Infinity]];
  If[es === {}, Return[{0, r}]];
  If[Length[es] != 1 || !PolynomialQ[es[[1]], s] || Exponent[es[[1]], s] != 1, Return[{0, r}]];
  c = -Coefficient[es[[1]], s];
  If[!TrueQ[Simplify[es[[1]] + c s] == 0], Return[{0, r}]];
  {c, r /. E^e_ /; !FreeQ[e, s] -> 1}];

(* inverse of a rational function of s: the polynomial part gives
   derivatives of DiracDelta[t], the proper part the residues; or $Failed *)
iltRational[R0_, s_, t_] := Module[{R = Together[R0], num, den, roots, res = 0, out, q, poly = 0},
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
  Do[res += residue[R, s, t, q[[1]], q[[2]]], {q, Tally[roots]}];
  If[!FreeQ[res, Limit] || !FreeQ[res, Indeterminate], Return[$Failed]];
  out = If[FreeQ[{num, den}, Complex] && !FreeQ[res, Complex],
    ComplexExpand[res], tsimp[res]];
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
    (k_. s^2 + a2_)^(-1/2) /; FreeQ[{k, a2}, s] :> BesselJ[0, sqrtOf[a2/k] t]/sqrtOf[k],
    s (k_. s^2 + a2_)^(-3/2) /; FreeQ[{k, a2}, s] :> t BesselJ[0, sqrtOf[a2/k] t]/k^(3/2),
    (k_. s^2 + a2_)^(-3/2) /; FreeQ[{k, a2}, s] :>
      t BesselJ[1, sqrtOf[a2/k] t]/(sqrtOf[a2/k] k^(3/2)),
    _ :> Throw[$Failed, tabFail]}];

tabC[F_, s_, t_] := Module[{c, r},
  {c, r} = splitConst[F, s];
  If[r === 1, Throw[$Failed, tabFail]];
  c tab[r, s, t]];

(* the normalisations {kappa, mu} (F(s) = G(kappa s + mu)) worth trying *)
shifts[F_, s_] := Module[{lin, quad},
  lin = Cases[{F}, p_ /; PolynomialQ[p, s] && Exponent[p, s] == 1 :>
               {Coefficient[p, s, 1], Coefficient[p, s, 0]}, Infinity];
  quad = Cases[{F}, p_Plus /; PolynomialQ[p, s] && Exponent[p, s] == 2 &&
                 Coefficient[p, s, 1] =!= 0 && FreeQ[Coefficient[p, s, 2], s] :>
               {1, Coefficient[p, s, 1]/(2 Coefficient[p, s, 2])}, Infinity];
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
   integrand Integrate grinds on must not hold the transform. *)
$IntegrateBudget = 6;
iltIntegrate[expr_, {x_, 0, t_}] := Module[{r, A, lo},
  r = TimeConstrained[Quiet[Integrate[expr, {x, 0, t}]], $IntegrateBudget, $Failed];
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
  (* 1. delay *)
  With[{d = delay[r, s]},
    If[d[[1]] =!= 0,
      If[!FreeQ[d[[1]], s] || TrueQ[Simplify[d[[1]] < 0]], Return[$Failed]];
      g = iltTerm[d[[2]], s, t, depth];
      If[g === $Failed, Return[$Failed]];
      Return[c HeavisideTheta[t - d[[1]]] (g /. t -> t - d[[1]])]]];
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

iltSum[F_, s_, t_, depth_] := Module[{ts, rs, e = F},
  If[!rationalQ[e, s], e = Expand[e]];
  ts = If[rationalQ[e, s], {e}, terms[e]];
  rs = iltTerm[#, s, t, depth] & /@ ts;
  If[MemberQ[rs, $Failed], $Failed, Total[rs]]];

Transforms`ILT[F_, s_Symbol, t_] := Module[{r},
  r = Catch[iltSum[F, s, t, 0]];
  If[r === $Failed || !FreeQ[r, Limit], $Failed, r]];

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

End[];
$ContextPath = Transforms`savedContextPath;
