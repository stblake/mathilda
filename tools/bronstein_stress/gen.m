(* gen.m -- seeded generator of Shape A stress integrands for the Bronstein
   package (BRONSTEIN_PLAN.md Phase 9).  Every case is f = D[F, x] for a random
   elementary F, so the correct verdict is "elementary": a "not elementary"
   answer is a FALSE CERTIFICATE and a wrong antiderivative is WRONG.

   Run:  SEED=1 COUNT=40 ./Mathilda -file tools/bronstein_stress/gen.m
   Prints one line per case:  CASE<TAB>id<TAB>family<TAB>InputForm[f]          *)
seed = ToExpression[Environment["SEED"]]; count = ToExpression[Environment["COUNT"]];
If[!IntegerQ[seed], seed = 1]; If[!IntegerQ[count], count = 40];
SeedRandom[seed];
Get[FileNameJoin[{DirectoryName[$InputFileName], "..", "integration_shootout", "families.m"}]];
(* FAMILY=param: the parametric families (paramFamilies, elementary over
   Q(a)); FAMILY=prandom: the random/perturbed family with a symbolic parameter
   a in the radicand -- FriCAS, which integrates over Q(a), is the oracle *)
families = If[MemberQ[{"param", "prandom"}, Environment["FAMILY"]], paramFamilies, mixedFamilies];
radicand = If[Environment["FAMILY"] === "prandom", plin, lin];
(* FAMILY=random: random R(x, theta) Y^k, mostly NOT elementary -- the verdicts
   are cross-checked against FriCAS (fricas_check.py), not assumed *)
(* Every other case is PERTURBED: D[F] of a known-elementary F plus a small
   component (x Y, Y/x, theta Y), so the integrand looks like an elementary one
   and the verdict is usually "not elementary" -- the near-miss class a sloppy
   certificate gets wrong. *)
(* FAMILY=c2 (or c2-<area>): the campaign II families (BRONSTEIN_PLAN.md,
   "2027-01-02 -- Campaign II").  One area per constant-field kind and tower
   feature the campaign touches.  "e" cases are D[F] (elementary by
   construction: a certificate is a FALSE_CERT); "n" cases are D[F] + N with N
   known NOT elementary (the only right verdict is a certificate: an answer is
   WRONG, a decline an open case -- the completeness measure).  The id column
   carries the area, the family column "c2e-<area>" or "c2n-<area>". *)
c2Lin[th_] := nz[1, 3] th + r[-2, 2] x + nz[-3, 3];
c2Areas = <|
  "gauss" -> Function[{}, With[{th = RandomChoice[{Log[x + I], Log[x], E^(I x)}]},
     {"e", RandomChoice[{Sqrt[c2Lin[th] + I], Log[x + I Sqrt[c2Lin[th]]], (x + I) Sqrt[c2Lin[th]]}]}]],
  "nf" -> Function[{}, With[{th = theta[], c = RandomChoice[{Sqrt[2], 2^(1/3), Sqrt[3], Sqrt[5]}]},
     {"e", RandomChoice[{Sqrt[c2Lin[th] + c], c x Sqrt[c2Lin[th]], Log[c + Sqrt[c2Lin[th]]]}]}]],
  "paramconst" -> Function[{}, With[{th = theta[], c = RandomChoice[{Sqrt[2], I}]},
     {"e", RandomChoice[{Sqrt[c2Lin[th] + a c], (a + c) Sqrt[c2Lin[th]], Log[a + c Sqrt[c2Lin[th]]]}]}]],
  "transc" -> Function[{}, With[{th = theta[], c = RandomChoice[{Log[2], Log[3], Pi, E, Log[2] + Log[3]}]},
     {"e", RandomChoice[{Sqrt[c2Lin[th] + c], c Sqrt[c2Lin[th]], Log[x + c] Sqrt[c2Lin[th]], E^(c x) Sqrt[1 + E^(c x)]}]}]],
  "tan" -> Function[{}, With[{k = nz[1, 3]}, {"e", RandomChoice[{Sqrt[Tan[k x]], Tan[x] Tan[2 x], Sqrt[1 + Tan[x]^2] Tan[k x],
     Log[Tan[x] + Tanh[x]], Sqrt[Tan[x] + r[1, 3]], Tan[x]^(1/3) Tanh[k x], Log[Cos[x]] Tan[x]}]}]],
  "trig" -> Function[{}, With[{k = nz[1, 3]}, {"e", RandomChoice[{Sqrt[1 + Sin[k x]], Log[2 + Cos[x]], ArcTan[Sin[x]],
     1/(r[2, 4] + Sin[x]), Sin[x] Sqrt[r[2, 4] + Cos[x]], ArcTan[x] Log[1 + x^2], Sqrt[Cos[x]] Sin[x]}]}]],
  "dep" -> Function[{}, {"e", RandomChoice[{Sqrt[Log[x^2] + Log[x] + 1], Sqrt[1 + E^(x/2)] E^x, Log[x] Log[x^3 + x],
     E^(x + Log[x]) Sqrt[x], Sqrt[E^(2 x) + E^x], Log[E^x + 1] Log[E^(2 x) - 1], Sqrt[Log[2 x] + Log[x]]}]}],
  "nested" -> Function[{}, With[{th = theta[]}, {"e", RandomChoice[{Sqrt[1 + Sqrt[c2Lin[th]]], Sqrt[x + Sqrt[x]] Log[x],
     Log[1 + Sqrt[c2Lin[th]]], Sqrt[c2Lin[th]] Sqrt[1 + x], (c2Lin[th])^(1/3) Sqrt[x]}]}]],
  "nonelem" -> Function[{}, With[{th = theta[]}, {"n", RandomChoice[{Sqrt[c2Lin[th]], Sqrt[c2Lin[th]] x}],
     RandomChoice[{E^(x^2), 1/Log[x], E^x/x, Tan[x]/x, Sqrt[Log[x]], Log[Tan[x]], Sin[x]/x, ArcTan[x]/x}]}]]|>;
If[StringQ[Environment["FAMILY"]] && StringStartsQ[Environment["FAMILY"], "c2"],
  Module[{areas = If[Environment["FAMILY"] === "c2", Keys[c2Areas], {StringDrop[Environment["FAMILY"], 3]}]},
    Do[Module[{area = areas[[Mod[i - 1, Length[areas]] + 1]], g, F, f, kind},
       g = c2Areas[area][]; kind = g[[1]]; F = g[[2]];
       f = Together[D[F, x]] + If[kind === "n", g[[3]], 0];
       Print["CASE\t", seed, "-", area, "-", i, "\t", "c2", kind, "-", area, "\t", ToString[InputForm[f]], "\t", ToString[InputForm[F]]]],
      {i, count}]];
  Quit[]];
If[MemberQ[{"random", "prandom"}, Environment["FAMILY"]],
  Do[Module[{th = theta[], n = RandomChoice[{2, 2, 3}], Y, f, fam},
     Y = radicand[th]^(1/n);
     If[OddQ[i],
       f = (r[-2, 2] + r[-1, 1] x + nz[-2, 2] th)/(r[1, 2] x + RandomChoice[{0, 1}] th^r[1, 2] + nz[1, 3]) Y^RandomChoice[{1, -1}],
       fam = RandomChoice[Take[families, UpTo[6]]];
       With[{F = fam[[2]][th, n]},
         (* the perturbation on F's own radical (a second radical is out of scope) *)
         Y = First[Cases[F, Power[b_, q_Rational] :> b^(1/Denominator[q]), {0, Infinity}], Y];
         f = Together[D[F, x] + RandomChoice[{x Y, Y/x, th Y, Y/(x + 1)}]]]];
     Print["CASE\t", seed, "-r", i, "\t", If[OddQ[i], "random", "perturb"], "\t", ToString[InputForm[f]]]],
    {i, count}];
  Quit[]];
Do[Module[{fam = RandomChoice[families], th = theta[], n = RandomChoice[{2, 2, 2, 3, 3, 4}], F, f},
   F = fam[[2]][th, n];
   f = Together[D[F, x]];
   Print["CASE\t", seed, "-", i, "\t", fam[[1]], "\t", ToString[InputForm[f]], "\t", ToString[InputForm[F]]]],
  {i, count}];
