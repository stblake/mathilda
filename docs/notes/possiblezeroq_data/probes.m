(* probes.m -- the defect probes of docs/notes/possiblezeroq_design.tex, Sections 7, 8, 10.
   ./Mathilda -file docs/notes/possiblezeroq_data/probes.m > probes_v0.6955.txt
   PossibleZeroQ[k e] for k = 1..400 asks the same question with 400 draw streams (the
   sampler is seeded from the structural hash of its input). *)
cnt[e_] := Count[Table[PossibleZeroQ[k e], {k, 1, 400}], True];
cntR[e_] := Count[Table[PossibleZeroQ[k e, Element[x, Reals]], {k, 1, 400}], True];
(* 1. The screen sees a non-zero only above 2^-12 of the operand scale: a branch error
      smaller than that on half of the plane is caught by the 4 confirm points alone. *)
Print["half-plane error 1e-3, streams reading True of 400: ", cnt[10^-3 (Sqrt[x^2] - x) + Sin[x]^2 + Cos[x]^2 - 1]];
Print["half-plane error 1e-4, streams reading True of 400: ", cnt[10^-4 (Sqrt[x^2] - x) + Sin[x]^2 + Cos[x]^2 - 1]];
Print["half-plane error 1e-6, streams reading True of 400: ", cnt[10^-6 (Sqrt[x^2] - x) + Sin[x]^2 + Cos[x]^2 - 1]];
Print["half-line error 1e-6 (reals), streams reading True of 400: ", cntR[10^-6 (Sqrt[x^2] - x) + Sin[x]^2 + Cos[x]^2 - 1]];
Print["everywhere 1e-6, streams reading True of 400: ", cnt[10^-6 x + Sin[x]^2 + Cos[x]^2 - 1]];
(* 2. A confirm-phase False under an equation assumption is not downgraded. *)
Print["(a - b) 10^-30 + Sin^2 + Cos^2 - 1 on a == b: ", PossibleZeroQ[(a - b) 10^-30 + Sin[x]^2 + Cos[x]^2 - 1, a == b]];
Print["(a - b) + Sin^2 + Cos^2 - 1 on a == b:        ", PossibleZeroQ[(a - b) + Sin[x]^2 + Cos[x]^2 - 1, a == b]];
(* 3. The inert-integral merge (v0.6949) makes a new atom (fixed by the cancel-only merge, v0.6957). *)
i1 = Inactive[Integrate][Sin[K[1]]/K[1], {K[1], 1, x}];
i2 = Inactive[Integrate][Cos[K[1]]/K[1], {K[1], 1, x}];
Print["Sin[i1 + i2] - Sin[i1] Cos[i2] - Cos[i1] Sin[i2]: ", PossibleZeroQ[Sin[i1 + i2] - Sin[i1] Cos[i2] - Cos[i1] Sin[i2]]];
Print["(i1 + i2)^2 - i1^2 - 2 i1 i2 - i2^2: ", PossibleZeroQ[(i1 + i2)^2 - i1^2 - 2 i1 i2 - i2^2]];
(* 4. Simplify's 0 against the complex contract (corpus cases 3f108690d0ca49de, b75f955a903b2681). *)
Print["Simplify[Sqrt[E^(2 x)] - E^x]: ", Simplify[Sqrt[E^(2 x)] - E^x], "   PossibleZeroQ: ", PossibleZeroQ[Sqrt[E^(2 x)] - E^x]];
Print["N[Sqrt[E^(2 x)] - E^x /. x -> 3/10 + 2 I, 20]: ", N[Sqrt[E^(2 x)] - E^x /. x -> 3/10 + 2 I, 20]];
