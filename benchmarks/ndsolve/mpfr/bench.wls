(* Work-precision benchmark of NDSolve at WorkingPrecision 30, 50, 100.
   Run from the repository root:
       wolframscript -file benchmarks/ndsolve/mpfr/bench.wls   (the reference)
   Prints CSV: problem, WP, method, seconds (min of up to 3 runs), steps,
   relative error at T against truth.m.  Each run is capped at $cap s.
   Method "none" means no Method option at all. *)
Get["benchmarks/ndsolve/mpfr/problems.m"];
Get["benchmarks/ndsolve/mpfr/truth.m"];
$cap = If[ValueQ[$benchCap], $benchCap, 120];
methods = If[ValueQ[$benchMethods], $benchMethods,
  {Automatic, "ExplicitRungeKutta", "Extrapolation", "ImplicitRungeKutta",
   {"ImplicitRungeKutta", "Coefficients" -> "ImplicitRungeKuttaRadauIIACoefficients"},
   {"Extrapolation", Method -> "LinearlyImplicitEuler"}, "BDF"}];
wps = If[ValueQ[$benchWP], $benchWP, {30, 50, 100}];
names = If[ValueQ[$benchProblems], $benchProblems, problems[[All, 1]]];
mname[m_] := StringReplace[ToString[m, InputForm], {"\"" -> "", "," -> ";", " " -> ""}];
relerr[vals_, ref_] := Max[MapThread[Abs[#1 - #2]/Max[1, Abs[#2]] &, {vals, ref}]];
runone[p_, wp_, m_] := Module[{ns = 0, sol, tm, vals, best = Infinity, r, k = 0},
  While[k < 3 && (k == 0 || best < 2),
   ns = 0;
   r = TimeConstrained[
     tm = First[AbsoluteTiming[sol = NDSolve[p[[2]], Cases[p[[3]], (f_Symbol)[t] :> f], {t, 0, p[[4]]},
        WorkingPrecision -> wp, Sequence @@ If[m === "none", {}, {Method -> m}], MaxSteps -> 10^6, StepMonitor :> ns++]]], $cap, $Aborted];
   If[r === $Aborted || !ListQ[sol], Return[{p[[1]], wp, mname[m], "timeout/failed", ns, "-"}, Module]];
   best = Min[best, tm]; k++];
  vals = p[[3]] /. t -> p[[4]] /. sol[[1]];
  {p[[1]], wp, mname[m], Round[best, 0.001], ns, ToString[N[relerr[vals, truth[p[[1]]]], 3], InputForm]}];
Do[With[{p = SelectFirst[problems, #[[1]] == nm &]},
   Do[Print[StringRiffle[ToString /@ runone[p, wp, m], ","]], {wp, wps}, {m, methods}]], {nm, names}];
