(* ::Package:: *)

(* ========================================================================== *)
(* Hermite.m -- Hermite reduction of B(x) w dx on w^2 = f, deg f = 2g + 1,     *)
(*              over the base field F (Q, or Q(theta) for an even-degree      *)
(*              curve moved to an odd model); [T] Ch 4, specialised.          *)
(*                                                                            *)
(* Write B w = P/(D w) (P = N f, D = E for B = N/E).  For a polynomial C and   *)
(*     d/dx (C w / V^k) = (2 f (C' V - k C V') + C f' V) / (2 V^(k+1) w).      *)
(* With D = V^j T, V squarefree and coprime to T:                             *)
(*  - V coprime to f, j >= 2: k = j - 1 and C = -P / (k T f V') mod V remove   *)
(*    one power of V (a pole of order j at each place over V);                *)
(*  - V | f (branch places, local parameter w, x - x0 ~ w^2), j >= 1: the pole *)
(*    of P/(V^j T w) dx has order 2j there, f = V f1 and the derivative is    *)
(*    (2 f1 (C' V - j C V') + C (V' f1 + V f1'))/(2 V^j w), which is           *)
(*    (1 - 2j) f1 V' C mod V: C = 2P / ((1 - 2j) T f1 V') mod V.              *)
(* Afterwards the remainder is P/(Q w), Q squarefree and coprime to f: simple *)
(* poles at finite places.  At infinity (x ~ t^-2, w ~ t^-(2g+1)) x^k dx / w  *)
(* has a pole of order 2(k - g) + 2 for k >= g, and none for k < g.  P = S Q + *)
(* T0 with deg T0 < deg Q; the derivatives d(x^k w) = (2 k x^(k-1) f +         *)
(* x^k f')/(2 w), of degree k + 2g, bring deg S below 2g.  A nonzero          *)
(* coefficient of S in degrees g .. 2g - 1 is then a pole of order 2 .. 2g at  *)
(* infinity that no algebraic part removes (an algebraic part with no finite  *)
(* poles is a polynomial times w, of pole order >= 2g + 1, whose derivative    *)
(* starts at order 2g + 2), and the logarithmic part has only simple poles:   *)
(* the integral is not elementary.                                            *)
(* ========================================================================== *)

btSquareFree::usage = "btSquareFree[F, D, x] is the squarefree decomposition of the monic polynomial D over F (Yun's algorithm with Trager's field layer): the list {{V_1, 1}, {V_2, 2}, ...} of the nonconstant monic V_i with D = Prod V_i^i.";
btSquareFree[F_Association, D0_, x_Symbol] := Module[{dd = kMonic[F, D0, x], a, b, c, d, i = 1, out = {}},
  If[btDeg[dd, x] <= 0, Return[{}, Module]];
  a = kGCD[F, dd, kc[F, D[dd, x]], x];
  b = kExactQuo[F, dd, a, x];
  c = kExactQuo[F, kc[F, D[dd, x]], a, x];
  d = kc[F, c - D[b, x]];
  While[btDeg[b, x] > 0,
    a = kGCD[F, b, d, x];
    If[btDeg[a, x] > 0, AppendTo[out, {a, i}]];
    b = kExactQuo[F, b, a, x];
    c = kExactQuo[F, d, a, x];
    d = kc[F, c - D[b, x]];
    i++];
  out];

btNumDen::usage = "btNumDen[F, r, x] is {N, E} over F with r = N/E, E monic in x: the rational function r normalised (numerator and denominator reduced by kc, the leading coefficient of the denominator moved to the numerator).";
btNumDen[F_Association, r_, x_Symbol] := Module[{t = Together[r], nu, de, lc},
  nu = kc[F, Numerator[t]]; de = kc[F, Denominator[t]];
  lc = kInv[F, kLC[F, de, x]];
  {kc[F, nu lc], kc[F, de lc]}];

btHermiteReduce::usage = "btHermiteReduce[F, B, f, x] performs Hermite reduction of B(x) w dx, w^2 = f (squarefree, deg f = 2g + 1) over F. It returns <|\"U\" -> u, \"P\" -> P, \"Q\" -> Q|> with B w = d(u w)/dx + P/(Q w), Q monic squarefree and coprime to f and to P, u a rational function of x over F, and \"SecondKind\" -> True when P still has a pole of order >= 2 at infinity (deg P >= deg Q + g: an irreducible second-kind part), False when deg P < deg Q + g.";
btHermiteReduce[F_Association, B_, f0_, x_Symbol] := Module[
  {f = kc[F, f0], g, nu, de, P, den, gd, ents, sel, V, j, br, T, k, C, Cp, Vp, inv, Num, f1, U = {}, Q, S, T0, d, lcf, c, sk},
  g = btGenus[f, x];
  {nu, de} = btNumDen[F, B, x];
  If[nu === 0, Return[<|"U" -> 0, "P" -> 0, "Q" -> 1, "SecondKind" -> False|>, Module]];
  P = kc[F, nu f]; den = de;
  gd = kGCD[F, P, den, x];
  If[btDeg[gd, x] > 0, P = kExactQuo[F, P, gd, x]; den = kExactQuo[F, den, gd, x]];
  (* entries {V, j, branch?}: the squarefree factors split at the branch points *)
  ents = Join @@ (Function[vj, Module[{vb = kGCD[F, vj[[1]], f, x], vn},
      vn = kExactQuo[F, vj[[1]], vb, x];
      Select[{{vb, vj[[2]], True}, {vn, vj[[2]], False}}, btDeg[#[[1]], x] > 0 &]]] /@ btSquareFree[F, den, x]);
  While[True,
    sel = SelectFirst[Range[Length[ents]],
      (ents[[#, 3]] && ents[[#, 2]] >= 1) || (!ents[[#, 3]] && ents[[#, 2]] >= 2) &, None];
    If[sel === None, Break[]];
    {V, j, br} = ents[[sel]];
    T = kc[F, Times @@ (#[[1]]^#[[2]] & /@ Delete[ents, sel])];
    Vp = kc[F, D[V, x]];
    If[!br,
      k = j - 1;
      inv = btModInverse[F, kRem[F, kc[F, k T f Vp], V, x], V, x];
      C = kRem[F, kc[F, -P inv], V, x];
      Cp = kc[F, D[C, x]];
      Num = kc[F, 2 f (Cp V - k C Vp) + C D[f, x] V],
      (* branch place *)
      k = j;
      f1 = kExactQuo[F, f, V, x];
      inv = btModInverse[F, kRem[F, kc[F, (1 - 2 j) T f1 Vp], V, x], V, x];
      C = kRem[F, kc[F, 2 P inv], V, x];
      Cp = kc[F, D[C, x]];
      Num = kc[F, 2 f1 (Cp V - j C Vp) + C (Vp f1 + V D[f1, x])]];
    P = kc[F, kExactQuo[F, kc[F, 2 P - T Num], V, x]/2];
    If[C =!= 0, AppendTo[U, C/V^k]];
    ents[[sel, 2]] = j - 1];
  Q = kc[F, Times @@ (#[[1]]^#[[2]] & /@ ents)];
  (* infinity *)
  {S, T0} = kDivRem[F, P, Q, x];
  lcf = kLC[F, f, x];
  While[(d = btDeg[S, x]) >= 2 g,
    sk = d - 2 g;
    c = kc[F, kLC[F, S, x] kInv[F, kc[F, (2 sk + 2 g + 1) lcf/2]]];
    AppendTo[U, c x^sk];
    S = kc[F, S - c (2 sk x^(sk - 1) f + x^sk D[f, x])/2]];
  sk = AnyTrue[Range[g, 2 g - 1], kc[F, Coefficient[S, x, #]] =!= 0 &];
  P = kc[F, S Q + T0];
  gd = kGCD[F, P, Q, x];
  If[P =!= 0 && btDeg[gd, x] > 0, P = kExactQuo[F, P, gd, x]; Q = kExactQuo[F, Q, gd, x]];
  If[P === 0, Q = 1];
  <|"U" -> Total[U], "P" -> P, "Q" -> Q, "SecondKind" -> sk|>];

btHermite::usage = "btHermite[F, B, f, x] is btHermiteReduce[F, B, f, x] (<|\"U\", \"P\", \"Q\"|>), throwing a non-elementarity certificate when the remainder keeps a pole of order >= 2 at infinity.";
btHermite[F_Association, B_, f_, x_Symbol] := Module[{h = btHermiteReduce[F, B, f, x]},
  btVerbose[1, "Hermite reduction (Hermite.m): B w dx = d(U w) + P/(Q w) dx", "U" -> h["U"], "P" -> h["P"], "Q" -> h["Q"],
    "second kind at infinity" -> h["SecondKind"]];
  If[h["SecondKind"],
    throwNonElementary["the Hermite remainder has a pole of order >= 2 at the place at infinity (a differential of the second kind)",
      <|"P" -> h["P"], "Q" -> h["Q"]|>]];
  h];
