(* roach_validate.m -- validate the Roach (Meijer G) definite stage at random
   admissible parameter points.

   Usage:   ./Mathilda -file tools/roach_validate.m
   or set rvOnly = {k, ...} (case indices) / rvShard, rvShards before
   Get["tools/roach_validate.m"].

   Every case is Integrate[f, {x, lo, hi}, Assumptions -> as, Method -> "Roach"]
   with symbolic parameters.  An answer (ConditionalExpression[v, c] or v) is
   evaluated at up to six parameter points drawn at random from real and
   complex values that satisfy as && c, and compared with NIntegrate (machine
   precision, then 30 digits on a split interval when that is unsure).  The
   stage checks its own answer at one or two generic points; this samples
   more widely, including the second sign of a real parameter and complex
   values, which is where its branch bugs lived: Abs[b]/(a^2 + b^2) for
   E^(-a x) Sin[b x] (the G form of an odd function is even in its scale),
   and a wrong G of a^2 for 1/((x^2 + 1) (x - a)) at Im[a] != 0 (Gauss
   multiplication off its sector).

   One line per case:
     @@R  k  verdict  points  agree  disagree  inconclusive  detail
   verdict: WRONG (a numeric disagreement at an admissible point), OK,
   UNCHECKED (no point decided), DECLINED (the stage left it unevaluated),
   TIMEOUT (the stage ran past rvTime seconds, default 90, or its memory
   cap), NOPOINT (no admissible point found).  A summary line @@SUMMARY follows; the
   gate is WRONG == 0.  Ground truth is NIntegrate, never an external system. *)

If[!ValueQ[rvOnly], rvOnly = All];
If[!ValueQ[rvShard], rvShard = 0];
If[!ValueQ[rvShards], rvShards = 1];
If[!ValueQ[rvTime], rvTime = 90];

(* kernels K(b x) of the G-form table, scaled by a free parameter b *)
rvKernels = {Sin[b x], Cos[b x], ArcTan[b x], Erf[b x], Erfc[b x], Erfi[b x], SinIntegral[b x],
  CosIntegral[b x], BesselJ[0, b x], BesselJ[1, b x], BesselJ[1/3, b x], BesselY[0, b x],
  BesselK[0, b x], BesselK[1/3, b x], BesselI[1, b x], StruveH[0, b x], FresnelS[b x],
  FresnelC[b x], Sinh[b x], Log[1 + b x], E^(-b x), (1 + b x)^(-3/2), 1/(x + b), 1/(x - b),
  1/(x^2 + b^2), (x + b)^(-1/2)};
(* weights that make most of them integrable on (0, oo) *)
rvWeights = {E^(-a x), x^(-1/2) E^(-a x), 1/(1 + x^2), x/(1 + x^2)^2, E^(-a x^2)};
rvAssums = {a > 0 && Element[b, Reals], a > 0 && b > 0, a > 0 && b < 0, a > 0 && Re[b] > 0,
  a > 0 && Im[b] > 0};

rvCases = Join[
  Flatten[Table[{k w, {x, 0, Infinity}, as}, {k, rvKernels}, {w, rvWeights}, {as, rvAssums}], 2],
  {{1/((x^2 + 1) (x - b)), {x, -Infinity, Infinity}, Im[b] > 0},
   {1/((x^2 + 1) (x - b)), {x, -Infinity, Infinity}, Im[b] < 0},
   {1/((x^2 + 1) (x - b)), {x, 0, Infinity}, Im[b] > 0},
   {1/((x^2 + 1) (x + b)), {x, 0, Infinity}, b > 0},
   {1/((x^2 + 1) (x + b)), {x, 0, Infinity}, Re[b] > 0},
   {x^(s - 1)/(x + b), {x, 0, Infinity}, 0 < s < 1 && b > 0},
   {x^(s - 1)/(x + b), {x, 0, Infinity}, 0 < s < 1 && Im[b] > 0},
   {x^(s - 1)/(x + b)^c, {x, 0, Infinity}, 0 < s < c && Re[b] > 0},
   {x^(s - 1) E^(-a x) Sin[b x], {x, 0, Infinity}, a > 0 && Element[b, Reals] && 0 < s < 1},
   {Sin[b x]/x, {x, 0, Infinity}, Element[b, Reals] && b != 0},
   {BesselJ[0, b x]/(x^2 + a^2), {x, 0, Infinity}, a > 0 && Element[b, Reals]},
   {Sin[b x] BesselJ[0, x], {x, 0, Infinity}, Element[b, Reals] && Abs[b] != 1},
   {E^(-a x) BesselJ[0, b x]^2, {x, 0, Infinity}, a > 0 && Element[b, Reals]},
   {x^(s - 1) (1 - x)^(c - 1) Sin[b x], {x, 0, 1}, s > 0 && c > 0 && Element[b, Reals]},
   {Erf[b x] E^(-x), {x, 0, Infinity}, Element[b, Reals]},
   {x Sin[b x]/(x^2 + a^2), {x, 0, Infinity}, a > 0 && Element[b, Reals] && b != 0}}];

rvPool = {1/3, 5/7, 6/5, 7/3, -2/7, -4/5, -5/3, 1/2 + 2 I/3, 4/3 - I/2, -3/4 + I/5, -1/3 - 5 I/4, 3 I/4, -6 I/5};
rvSeed[k_] := 7919 k + 13;

(* quadrature: machine NIntegrate, then 30 digits over a split *)
rvSplit[lo_, hi_] := Which[
  lo === -Infinity && hi === Infinity, {-Infinity, -64, -16, -4, -1, 0, 1, 4, 16, 64, Infinity},
  hi === Infinity, Join[{lo}, lo + {1, 4, 16, 64, 256}, {Infinity}],
  True, Subdivide[lo, hi, 4]];
rvQuad1[f_, x_, pts_, tmax_, opts___] := Module[{v = $Failed, msg = True},
  Quiet[TimeConstrained[MemoryConstrained[
    msg = Check[v = Sum[With[{l = pts[[i]], h = pts[[i + 1]]}, NIntegrate[f, {x, l, h}, opts]],
                        {i, Length[pts] - 1}]; False, True], 2 10^9, Null], tmax, Null]];
  Which[!NumberQ[v], {"fail", v}, msg, {"msg", v}, True, {"ok", v}]];
rvClose[u_, w_] := Abs[u - w] <= 10^-6 Max[1, Abs[w]];

rvAt[f_, x_, lo_, hi_, v_, pt_] := Module[{vv, fq = f /. pt, l = lo /. pt, h = hi /. pt, q1, q2},
  vv = Quiet[TimeConstrained[N[v /. pt, 30], 15, $Failed]];
  If[!NumberQ[vv], Return["INCONC"]];
  q1 = rvQuad1[fq, x, {l, h}, 10];
  If[q1[[1]] === "ok" && rvClose[q1[[2]], vv], Return["AGREE"]];
  q2 = rvQuad1[fq, x, rvSplit[l, h], 20, WorkingPrecision -> 30];
  Which[
    q2[[1]] === "ok" && rvClose[q2[[2]], vv], "AGREE",
    q2[[1]] === "ok" && (q1[[1]] =!= "ok" || !rvClose[q1[[2]], vv]), {"DISAGREE", pt, N[vv, 8], N[q2[[2]], 8]},
    q1[[1]] === "ok" && q2[[1]] === "msg" && rvClose[q1[[2]], q2[[2]]], {"DISAGREE", pt, N[vv, 8], q1[[2]]},
    True, "INCONC"]];

rvCase[k_] := Module[{f, rng, as, x, lo, hi, r, v, c, vars, pts = {}, tries = 0, pt, res, first = ""},
  {f, rng, as} = rvCases[[k]];
  {x, lo, hi} = rng;
  r = Quiet[TimeConstrained[MemoryConstrained[
        Integrate[f, rng, Assumptions -> as, Method -> "Roach"], 3 10^9, $Failed], rvTime, $Aborted]];
  If[r === $Aborted || r === $Failed,
    Print["@@R\t", k, "\tTIMEOUT\t0\t0\t0\t0\t", ToString[{f, as}, InputForm]]; Return[]];
  If[!FreeQ[r, Integrate],
    Print["@@R\t", k, "\tDECLINED\t0\t0\t0\t0\t", ToString[{f, as}, InputForm]]; Return[]];
  {v, c} = If[Head[r] === ConditionalExpression, List @@ r, {r, True}];
  vars = Complement[Cases[{f, as, v, c}, s_Symbol /; Context[s] === "Global`", Infinity], {x}];
  SeedRandom[rvSeed[k]];
  While[Length[pts] < 6 && tries < 200,
    tries++;
    pt = Thread[vars -> RandomChoice[rvPool, Length[vars]]];
    If[MemberQ[pts, pt], Continue[]];
    If[TrueQ[Quiet[TimeConstrained[Simplify[(as && c) /. pt], 3, False]]], AppendTo[pts, pt]]];
  If[pts === {},
    Print["@@R\t", k, "\tNOPOINT\t0\t0\t0\t0\t", ToString[{f, as, r}, InputForm]]; Return[]];
  res = rvAt[f, x, lo, hi, v, #] & /@ pts;
  Do[If[MatchQ[q, {"DISAGREE", ___}], first = ToString[{f, as, r, q}, InputForm]; Break[]], {q, res}];
  Print["@@R\t", k, "\t",
    Which[first =!= "", "WRONG", MemberQ[res, "AGREE"], "OK", True, "UNCHECKED"], "\t",
    Length[res], "\t", Count[res, "AGREE"], "\t", Count[res, {"DISAGREE", ___}], "\t",
    Count[res, "INCONC"], "\t", If[first =!= "", first, ToString[{f, as}, InputForm]]]];

rvIdx = If[rvOnly === All, Select[Range[Length[rvCases]], Mod[#, rvShards] == rvShard &], rvOnly];
Scan[Function[k, If[TimeConstrained[Quiet[rvCase[k]]; True, 400, False] =!= True,
                    Print["@@R\t", k, "\tTIMEOUT\t0\t0\t0\t0\t"]]], rvIdx];
Print["@@DONE\t", Length[rvIdx]];
