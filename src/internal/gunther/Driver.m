(* ========================================================================== *)
(* gunther/Driver.m -- Algorithm G (paper Section 6, Theorem 6.5; gunther.py  *)
(* gunther, gunther_type1) and the genus-one variant (Section 7).              *)
(*                                                                            *)
(* type1 integrates f y^-m dx, y^n = r, r n-th-power-free over K0, as a        *)
(* reduced sum of Guenther pullbacks of type 1:                                *)
(*   1. the Hermite step (Hermite.m) gives G and f1 = p1/q1;                   *)
(*   2. f1 = 0: done;                                                          *)
(*   3. a pole of omega1 at infinity (n | deg r): x = c + 1/w and restart;     *)
(*   4. lambda = (n p1)^n/(q1'^n r^m) on each irreducible factor of q1: a value *)
(*      of K0 when the two residues are proportional, else the factors of the   *)
(*      resultant Res_x(q_i, z U - V) (U, V reduced mod q_i: Section 9's        *)
(*      remedy for expression swell);                                          *)
(*   5. rational values grouped into rays (ratios that are n-th powers of       *)
(*      positive rationals), algebraic values one fibre over Q(lambda);         *)
(*      for each fibre candidate the list of N (Order.m) and Theorem 5.1        *)
(*      (Pade.m); a candidate that fails is split into single values of lambda, *)
(*      then into the irreducible factors of q_lambda (Remark (iii): the        *)
(*      order the reference tries, not the full enumeration of partitions);     *)
(*   6. the remainder p1/q1 - Sum c_F (traces over Q(lambda)) must vanish.      *)
(* With elliptic -> True (n = 2, a squarefree cubic: Section 7) a fibre that is *)
(* not realised is kept as a third-kind term and the remainder is the constant  *)
(* a of Theorem 7.2.                                                           *)
(* ========================================================================== *)

nMaxDefault[] := 12;

type1[K0_, f_, r_, n_, m_, mob_, elliptic_] := Module[
  {x = xVar[], R = pDeg[r], G, f1, b2 = 0, out, t, p1, q1, lc, c, den, rt, ft, dq, zf = {}, qi, U, V, l0,
   rs, facs, rat, classes, jobs, pending, K, minpoly, members, Ns, cert, F, zv, eps, qg, qz, QF, Q3 = 1,
   X, cF, total = 0, N3, T3 = 0, rem, placed, ratio, rt1, dn, ints, gc, epss},
  If[TrueQ[elliptic], {G, f1, b2} = stage["hermite", hermite[K0, f, r, n, m, True]], {G, f1} = stage["hermite", hermite[K0, f, r, n, m]]];
  gVerbose[1, "Hermite step (Hermite.m): Integral f dx/y^m = G/y^m + Integral f1 dx/y^m", "r" -> r, "n" -> n, "m" -> m,
    "G" -> G, "f1 (simple poles)" -> f1];
  out = <|"G" -> G, "f" -> f, "f1" -> f1, "r" -> r, "n" -> n, "m" -> m, "second" -> b2, "first" -> 0,
          "third" -> None, "fibres" -> {}, "mobius" -> mob, "certified" -> True|>;
  If[f1 === 0, Return[out, Module]];
  t = Together[f1];
  p1 = kc[K0, Numerator[t]]; q1 = kc[K0, Denominator[t]];
  lc = kInv[K0, pLC[q1]]; p1 = kc[K0, p1 lc]; q1 = kc[K0, q1 lc];
  (* step 3: a pole at infinity *)
  If[Mod[R, n] == 0 && pDeg[p1] - pDeg[q1] == m R/n - 1,
    If[mob =!= None, gNo["pole at infinity persists"]];
    c = 0; den = kc[K0, Denominator[Together[f]] r];
    While[kc[K0, den /. x -> c] === 0, c++];
    gVerbose[1, "a pole at infinity: the Moebius map x = c + 1/w", "c" -> c];
    rt = kc[K0, Together[x^R (r /. x -> c + 1/x)]];
    ft = Together[-(f /. x -> c + 1/x) x^(m R/n - 2)];
    Return[gVerboseNest["after the Moebius map", type1[K0, ft, rt, n, m, {c, R}, elliptic]], Module]];
  dq = pDiff[K0, q1];
  (* step 4: the residue polynomial, factor by factor *)
  $gMemo = KeySelect[$gMemo, !MatchQ[#, {"qzdeg", _}] &];
  Do[qi = fac[[1]];
     U = pMulMod[K0, pPowMod[K0, dq, n, qi], pPowMod[K0, r, m, qi], qi];
     V = pPowMod[K0, kc[K0, n p1], n, qi];
     l0 = If[V =!= 0 && pDeg[U] == pDeg[V], kc[K0, pLC[V] kInv[K0, pLC[U]]], None];
     (* {a, e}: e roots of q_i have lambda equal to each root of a *)
     facs = If[l0 =!= None && kc[K0, V - l0 U] === 0,
       {{gz - l0, pDeg[qi]}},
       rs = resultantK0[K0, qi, kc[K0, gz U - V], x];
       Block[{$gx = gz}, pFactorList[K0, rs]]];
     (* deg q_lambda = the number of roots of q1 with that lambda, kept for   *)
     (* the Riemann-Hurwitz bound (candidateN) so q_lambda need not be formed *)
     (* over a residue field of large degree just to read its degree          *)
     Do[If[!MemberQ[zf, ae[[1]]], AppendTo[zf, ae[[1]]]];
        $gMemo[{"qzdeg", ae[[1]]}] = Lookup[$gMemo, Key[{"qzdeg", ae[[1]]}], 0] + ae[[2]],
        {ae, facs}],
     {fac, pFactorList[K0, q1]}];
  (* step 5: rays of rational values, one job per ray and per algebraic value *)
  rat = Select[zf, Exponent[#, gz] == 1 &];
  gVerbose[1, "residues: the factors a(z) of the residue polynomial (lambda = residue^n)", "factors" -> zf,
    "degrees" -> (Exponent[#, gz] & /@ zf)];
  classes = {};
  Do[zv = kc[K0, -Coefficient[a, gz, 0]/Coefficient[a, gz, 1]];
     placed = False;
     Do[ratio = Together[zv/classes[[i, 1, 1]]];
        rt1 = ratNthRoot[ratio, n];
        If[rt1 =!= None, AppendTo[classes[[i]], {zv, rt1}]; placed = True; Break[]],
        {i, Length[classes]}];
     If[!placed, AppendTo[classes, {{zv, 1}}]],
     {a, rat}];
  jobs = Table[
    epss = cl[[All, 2]];
    dn = LCM @@ (Denominator /@ epss); ints = epss dn; gc = GCD @@ ints;
    {K0, None, MapThread[{#1, #2/gc, None} &, {cl[[All, 1]], ints}]},
    {cl, classes}];
  Do[If[Exponent[a, gz] > 1,
       If[kind[K0] =!= "Q", gDecline["residues algebraic over a parameter or number field"]];
       AppendTo[jobs, {fNF[gz, a], a, {{gz, 1, None}}}]],
     {a, zf}];
  pending = jobs;
  While[pending =!= {},
    {K, minpoly, members} = First[pending]; pending = Rest[pending];
    $gOrders = {};
    {Ns, cert} = stage["candidateN", candidateN[K0, K, p1, q1, r, n, m, members, minpoly, nMaxDefault[]]];
    gVerbose[1, "fibre: the integer N (Order.m)", "residue field degree" -> If[minpoly === None, 1, Exponent[minpoly, gz]],
      "members (lambda, eps)" -> members[[All, {1, 2}]], "N tried" -> Ns, "certified" -> cert];
    If[TrueQ[GeneralisedGunther`$GuntherDebug], WriteString["stderr", "  field degree ", If[minpoly === None, 1, Exponent[minpoly, gz]], ", members ", Length[members], ", N in ", ToString[Ns], ", certified ", cert, "\n"]];
    out["certified"] = out["certified"] && cert;
    F = None;
    Do[If[TrueQ[screenQ[]] && minpoly =!= None && Exponent[minpoly, gz] >= screenMinDegree[] &&
          stage["screen N = " <> ToString[Nn], screenRealisedQ[K0, K, p1, q1, r, n, m, members, minpoly, Nn]] === False,
         out["certified"] = False; Continue[]];
       F = stage["realise N = " <> ToString[Nn], Catch[realiseFibre[K, p1, q1, r, n, m, members, Nn], "GuntherNoInverse", None &]];
       gVerbose[If[F === None, 2, 1], "Pade reconstruction (Pade.m) of u = A/(B y^j) at N = " <> ToString[Nn],
         If[F === None, "no realisation",
           Sequence @@ {"A" -> F["A"], "B" -> F["B"], "beta" -> F["beta"], "deg u" -> F["d"]}]];
       If[F =!= None, Break[]], {Nn, Ns}];
    If[F === None,
      If[Length[members] > 1,
        pending = Join[{K, minpoly, {{#[[1]], 1, #[[3]]}}} & /@ members, pending]; Continue[]];
      {zv, eps, qg} = members[[1]];
      If[qg === None,
        qz = fibreRadical[K, p1, q1, r, n, m, zv];
        facs = First /@ pFactorList[K, qz];
        If[Length[facs] > 1,
          pending = Join[{K, minpoly, {{zv, 1, pMonic[K, #]}}} & /@ facs, pending]; Continue[]]];
      If[TrueQ[elliptic],
        QF = If[K === K0,
          If[qg =!= None, qg, fibreRadical[K0, p1, q1, r, n, m, zv]],
          X = resultantQ[minpoly, kc[K0, gz pMulMod[K0, pPowMod[K0, dq, n, q1], pPowMod[K0, r, m, q1], q1] -
                                         pPowMod[K0, kc[K0, n p1], n, q1]], gz];
          pGCD[K0, q1, X]];
        Q3 = kc[K0, Q3 pMonic[K0, QF]];
        Continue[]];
      gNo["a fibre has no realisation for any N" <> If[cert, " (certified)", " (searched N <= " <> ToString[nMaxDefault[]] <> ")"]]];
    cF = stage["c_F", fibreCF[K, F, r, n, m]];
    cF = stage["trace", If[minpoly === None, Together[cF[[1]]/cF[[2]]], traceRatNF[K, cF[[1]], cF[[2]]]]];
    total = total + cF;
    AppendTo[out["fibres"], <|"K" -> K, "minpoly" -> minpoly, "F" -> F, "orders" -> $gOrders|>]];
  (* the third-kind poles (genus one) *)
  If[pDeg[Q3] > 0,
    N3 = pMulMod[K0, p1, pInvModOrFail[K0, pQuo[K0, q1, Q3], Q3], Q3];
    T3 = N3/Q3; out["third"] = {N3, Q3}];
  (* step 6 *)
  rem = stage["remainder", zeroK0[K0, f1 - total - T3]];
  gVerbose[1, "remainder f1 - Sum c_F (step 6; zero for a reduced sum of pullbacks)", "remainder" -> rem];
  If[TrueQ[elliptic],
    If[!FreeQ[rem, x], gNo["unexpected non-constant remainder"]];
    out["first"] = rem; rem = 0];
  If[rem =!= 0, gNo["holomorphic remainder is non-zero"]];
  out];

(* the canonical form of a rational function over K0 (0 iff zero) *)
zeroK0[K0_, e_] := Module[{t = Together[e], num},
  num = kc[K0, Numerator[t]];
  If[num === 0, 0, Together[num/kc[K0, Denominator[t]]]]];

resultantK0[K0_, a_, b_, v_] := Switch[kind[K0],
  "Q", resultantQ[a, b, v],
  "NF", kc[K0, resultantQ[a, b, v]],
  _, Together[Resultant[a, b, v]]];

(* the positive rational n-th root of a positive rational, else None *)
ratNthRoot[q_, n_] := Module[{a, b},
  If[!MatchQ[q, _Integer | _Rational] || q <= 0, Return[None, Module]];
  a = Round[N[Numerator[q]^(1/n), 30]]; b = Round[N[Denominator[q]^(1/n), 30]];
  If[a^n == Numerator[q] && b^n == Denominator[q], a/b, None]];

unitsModSign[n_] := With[{js = Select[Range[1, Quotient[n, 2]], GCD[#, n] == 1 &]}, If[js === {}, {1}, js]];

(* ---- one eigencomponent: f rho^(-m/n) dx with Y^n = rho (Section 2, 8) ----- *)
(* Returns <|"out" -> type1 result, "Y" -> the radical of out in the user's    *)
(* terms, "j" -> type|>, or throws gNo.                                         *)
guntherComponent[K0_, f0_, rho_, n_, m0_, Yin_] := Module[{f, r, Y, last = None, res, fj, rj, mj, Yj},
  {f, r, Y} = polynomialRadicand[K0, f0, rho, n, m0, Yin];
  Do[
    res = Catch[
      {fj, rj, mj, Yj} = twist[K0, f, r, n, m0, j, Y];
      {fj, rj, mj, Yj} = normalise[K0, fj, rj, n, mj, Yj];
      gVerbose[1, "eigencomponent, twist j = " <> ToString[j] <> " (Hermite.m: polynomial radicand, normalised)",
        "r" -> rj, "m" -> mj, "Y" -> Yj];
      <|"out" -> type1[K0, fj, rj, n, mj, None, False], "Y" -> Yj, "j" -> j|>,
      "GuntherNo", (last = #1; None) &];
    If[res =!= None, Return[res, Module]],
    {j, unitsModSign[n]}];
  Throw[last, "GuntherNo"]];
