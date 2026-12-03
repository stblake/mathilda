(* make_corpus.m -- the synthetic families of benchmark 269 (Bertrand's
   hyperelliptic integration against Trager and GeneralisedGoursat).

   Run by tools/bertrand/bertrand_stress.py (./Mathilda -file); prints one
   line per case:  CASE <tab> id <tab> family <tab> expect <tab> integrand
   (integrand in InputForm, in x).  expect is "elem" when the integrand is the
   derivative of an elementary function by construction, "nonelem" when a
   theorem decides it (a nonzero first-kind differential x^k/y, k < g; a
   second-kind one x^k/y, g <= k <= 2g - 1, alone), "" otherwise.  Seeded:
   the same corpus every run.

   Families
     B1 paper        the examples of Bertrand (ISSAC '94) Sec 3
     B2 constructed  d/dx [ (a/b) y + Sum c_k Log[(u_k + v_k y)/(u_k - v_k y)] ],
                     y^2 = f random squarefree of degree 2g + 1, g = 1..6
     B3 torsion      f = u^2 - c a^n, n deg a = 2g + 1: the divisor [a, u] has
                     order n; d/dx r Log[(u + y)/(u - y)] (+ an algebraic part)
     B4 nonelem      first kind, second kind, and generic third kind P/(Q y)
     B5 even         B2/B3 under x -> 1/x (an even-degree radicand with the
                     root 0 moved), Pell units Log[u + Sqrt[u^2 - c]] whose
                     radicand has no rational root (the Q(theta) path)
     B8 scaling      the torsion family for g = 1..10, and the constructed
                     family with a denominator of growing degree
     B9 nested       B2-style integrands pulled back by u = Sqrt[x], x^(1/3),
                     Sqrt[1 + x^2]: nested radicals, through Unnest.m *)

SeedRandom[269];
btcRP[d_Integer, c_Integer] := Module[{p = Sum[RandomInteger[{-c, c}] x^k, {k, 0, d - 1}]},
  p + RandomChoice[{-1, 1}] RandomInteger[{1, c}] x^d];
btcSqfree[d_Integer, c_Integer] := Module[{f = btcRP[d, c]},
  While[Exponent[f, x] =!= d || Discriminant[f, x] === 0, f = btcRP[d, c]]; f];
btcEmit[id_String, fam_String, expect_String, f_] :=
  Print["CASE\t", id, "\t", fam, "\t", expect, "\t", ToString[InputForm[f]]];
btcD[F_] := Together[D[F, x]];
btcLog[u_, v_, y_] := Log[(u + v y)/(u - v y)];

(* ---- B1 ---- *)
btcEmit["B1-31", "B1 paper", "elem", (2 + 21 x^5 + 12 x^2 + 5 x^4 + 2 x - 3 x^3)/(2 x Sqrt[x^3 + 1])];
btcEmit["B1-32", "B1 paper", "", 1/((x^2 + 1) Sqrt[x^5 - x - 1])];
btcEmit["B1-33a", "B1 paper", "elem", (5 x^9 - 5 x^6 + 9 x^5 - 5 x^4 - x^2 + 1)/((x^5 - x^2 + x - 1) Sqrt[x^5 + x - 1])];
btcEmit["B1-33b", "B1 paper", "elem",
  (29 x^44 - 21 x^40 + 51 x^37 - 35 x^33 + 22 x^30 - 94 x^26 + 39 x^25 - 29 x^23 + 48 x^22 - 23 x^21 -
   66 x^19 + 32 x^18 - 22 x^16 + 34 x^15 - 16 x^14 + 44 x^8 - 42 x^7 + 10 x^6 + 22 x^5 - 22 x^4 +
   10 x^3 - 2 x^2)/((2 x^21 + 2 x^14 - 4 x^3 + 2 x^2 - 2) Sqrt[x^19 + x^12 - 2 x + 1])];
btcEmit["B1-31r", "B1 paper", "elem", 1/(x Sqrt[x^3 + 1])];

(* ---- B2 ---- *)
Do[Module[{f = btcSqfree[2 g + 1, 3], y, F, m},
    y = Sqrt[f];
    m = Mod[k, 3];
    F = If[k > 3, btcRP[RandomInteger[{0, 2}], 3]/btcRP[RandomInteger[{1, 2}], 2] y, 0] +
        Sum[RandomInteger[{1, 3}]/RandomInteger[{1, 3}] btcLog[btcRP[RandomInteger[{0, g + 1}], 3], btcRP[RandomInteger[{0, 1}], 2], y], {j, m}];
    If[F === 0, F = btcRP[2, 3] y];
    btcEmit["B2-g" <> ToString[g] <> "-" <> ToString[k], "B2 constructed", "elem", btcD[F]]],
  {g, 1, 6}, {k, 1, 6}];

(* ---- B3 ---- *)
btcTorsion[id_, g_, n_, da_, alg_, fam_ : "B3 torsion"] := Module[{a, u, c, f, y, F, tries = 0},
  f = 0;
  While[f === 0 || Exponent[f, x] =!= 2 g + 1 || Discriminant[f, x] === 0,
    a = If[da === 1, x - RandomInteger[{-2, 2}], btcRP[da, 2]];
    u = btcRP[RandomInteger[{0, g}], 3];
    c = RandomChoice[{-3, -2, -1, 1, 2, 3}];
    f = Expand[u^2 - c a^n]];
  y = Sqrt[f];
  F = RandomInteger[{1, 4}]/RandomInteger[{1, 3}] btcLog[u, 1, y] + If[alg, btcRP[1, 2] y, 0];
  btcEmit[id, fam, "elem", btcD[F]]];
Do[btcTorsion["B3-g" <> ToString[g] <> "-n" <> ToString[2 g + 1] <> "-" <> ToString[k], g, 2 g + 1, 1, k === 2],
  {g, 1, 6}, {k, 1, 2}];
btcTorsion["B3-g4-n3-a3", 4, 3, 3, False];
btcTorsion["B3-g7-n3-a5", 7, 3, 5, False];
btcTorsion["B3-g7-n5-a3", 7, 5, 3, True];
btcTorsion["B3-g2-n5-a1b", 2, 5, 1, True];

(* ---- B4 ---- *)
Do[Module[{f = btcSqfree[2 g + 1, 3]},
    btcEmit["B4-first-g" <> ToString[g], "B4 nonelem", "nonelem", x^RandomInteger[{0, g - 1}]/Sqrt[f]];
    btcEmit["B4-second-g" <> ToString[g], "B4 nonelem", "nonelem", x^RandomInteger[{g, 2 g - 1}]/Sqrt[f]];
    btcEmit["B4-third-g" <> ToString[g] <> "-a", "B4 nonelem", "", 1/((x - RandomInteger[{-3, 3}]) Sqrt[f])];
    btcEmit["B4-third-g" <> ToString[g] <> "-b", "B4 nonelem", "", btcRP[1, 3]/(btcRP[2, 3] Sqrt[f])]],
  {g, 1, 5}];

(* ---- B5 ---- *)
Do[Module[{f = btcSqfree[2 g + 1, 3], y, F},
    y = Sqrt[f];
    F = btcRP[1, 2] y + btcLog[btcRP[g, 3], 1, y];
    btcEmit["B5-mobius-g" <> ToString[g], "B5 even", "elem", btcD[F /. x -> 1/x]]],
  {g, 1, 4}];
Do[Module[{u, c, f},
    f = 0;
    While[f === 0 || Discriminant[f, x] === 0 ||
          AnyTrue[First /@ FactorList[f], Exponent[#, x] === 1 &],
      u = btcRP[g + 1, 3]; c = RandomChoice[{-3, -2, -1, 1, 2, 3}]; f = Expand[u^2 - c]];
    btcEmit["B5-pell-g" <> ToString[g] <> "-" <> ToString[k], "B5 even", "elem",
      btcD[Log[u + Sqrt[f]] + If[k === 2, btcRP[1, 2] Sqrt[f], 0]]]],
  {g, 1, 4}, {k, 1, 2}];
btcEmit["B5-x4p1", "B5 even", "elem", (x^2 - 1)/((x^2 + 1) Sqrt[x^4 + 1])];
btcEmit["B5-x4x2", "B5 even", "elem", (x^2 - 1)/((x^2 + 1) Sqrt[x^4 + x^2 + 1])];
btcEmit["B5-first", "B5 even", "nonelem", 1/Sqrt[x^4 + 1]];

(* ---- B8 ---- *)
Do[btcTorsion["B8-torsion-g" <> ToString[g], g, 2 g + 1, 1, False, "B8 scaling"], {g, 7, 10}];
Do[Module[{f = btcSqfree[5, 3], y, q = btcSqfree[dq, 3]},
    y = Sqrt[f];
    btcEmit["B8-denom-d" <> ToString[dq], "B8 scaling", "elem",
      btcD[btcRP[2, 3] y/q^2 + btcLog[btcRP[3, 3], 1, y]]]],
  {dq, 1, 6}];

(* ---- B9 ---- *)
(* nested radicals: a hyperelliptic integrand h(u) du pulled back by
   u = Sqrt[x], x^(1/3), Sqrt[1 + x^2] (Unnest's Moebius flattening and conic
   parametrisation undo these), elementary and non-elementary *)
Module[{sub},
  sub = {{"sqrt", Sqrt[x]}, {"cbrt", x^(1/3)}, {"conic", Sqrt[1 + x^2]}};
  Do[Module[{f = btcSqfree[2 g + 1, 3], y, F, H},
      y = Sqrt[f];
      F = btcRP[2, 3] y + btcLog[btcRP[g + 1, 3], 1, y];
      H = btcD[F];
      Do[btcEmit["B9-nested-" <> s[[1]] <> "-g" <> ToString[g], "B9 nested", "elem",
          Together[(H /. x -> s[[2]]) D[s[[2]], x]]], {s, sub}]],
    {g, 1, 3}];
  Do[btcEmit["B9-nested-" <> s[[1]] <> "-first", "B9 nested", "nonelem",
      Together[(1/Sqrt[x^5 + x + 3] /. x -> s[[2]]) D[s[[2]], x]]], {s, sub}];
  btcEmit["B9-nested-paper", "B9 nested", "elem",
    Together[((5 x^9 - 5 x^6 + 9 x^5 - 5 x^4 - x^2 + 1)/((x^5 - x^2 + x - 1) Sqrt[x^5 + x - 1]) /. x -> Sqrt[x])/(2 Sqrt[x])]];
  btcEmit["B9-nested-quartic", "B9 nested", "elem", 1/(2 Sqrt[x^2 + 10 x - 96 Sqrt[x] - 71])];
  btcEmit["B9-nested-genus0", "B9 nested", "elem", 1/(x Sqrt[1 + Sqrt[x]])]];
