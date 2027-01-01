(* plot_range_sweep.m -- the automatic vertical PlotRange of ~100 plots a user
   would type, each with the class it is expected to land in.  Run:
       ./Mathilda -file tools/plot_range_sweep.m
   Each line prints  <expected> <verdict> <case> <y-range>.  The verdict is
   decided mathematically by the {lo, hi} bounds written beside each case: the
   automatic y-range must contain the "must show" interval {a, b} (genuine
   features: an extremum, a value at a closed end, growth) and lie inside the
   "must not exceed" interval {c, d} (a singular spike blown up).  A range
   outside {c, d} is BLOWN-UP, one not covering {a, b} is OVER-TRIMMED, a
   failed call is OTHER.  The last line counts the verdicts; every case is
   expected OK.  The casep section at the end checks, for a curve, the
   highest point of its drawn Lines and the number of Line pieces (issue #357:
   a smooth peak above a tiny tail).  Regression: tests/test_graphics.c pins the
   representatives (test_plot_range_sweep_representatives,
   test_plot_tiny_tail_keeps_peak). *)

yr[g_] := Quiet[Check[PlotRange[g][[2]], $Failed]];
verdict[y_, {a_, b_}, {c_, d_}] := Which[
    !MatchQ[y, {_?NumericQ, _?NumericQ}], "OTHER",
    y[[1]] < c || y[[2]] > d, "BLOWN-UP",
    y[[1]] > a || y[[2]] < b, "OVER-TRIMMED",
    True, "OK"];
counts = <|"OK" -> 0, "BLOWN-UP" -> 0, "OVER-TRIMMED" -> 0, "OTHER" -> 0|>;
SetAttributes[case, HoldFirst];
case[plot_, show_, bound_] := Module[{y = yr[plot], v},
    v = verdict[y, show, bound];
    counts[v] = counts[v] + 1;
    Print[StringPadRight[v, 13], " ", StringPadRight[ToString[Unevaluated[plot], InputForm], 52], " ",
          ToString[If[ListQ[y], N[y, 4], y], InputForm]]];

(* ---- poles of every order and parity (show: the visible branches; bound: no spike) ---- *)
case[Plot[1/x, {x, -1, 1}], {-5, 5}, {-60, 60}];
case[Plot[1/x, {x, -1, 2}], {-3, 3}, {-60, 60}];
case[Plot[1/x, {x, 0, 3}], {0.34, 2}, {0, 60}];
case[Plot[1/x^2, {x, -1, 1}], {1, 5}, {0, 200}];
case[Plot[1/(x - 1)^3, {x, -1, 3}], {-1, 1}, {-200, 200}];
case[Plot[1/(x^2 - 1), {x, -3, 3}], {-1, 0.2}, {-60, 60}];
case[Plot[x/(x^2 - 4), {x, -5, 5}], {-1, 1}, {-60, 60}];
case[Plot[(x^2 + 1)/((x - 1) (x + 2) (x - 3)), {x, -4, 5}], {-1, 1}, {-100, 100}];
case[Plot[1/(x - 0.5), {x, 0, 1}], {-2, 2}, {-200, 200}];
case[Plot[1/(x - 1/3), {x, 0, 1}], {-3, 1.5}, {-200, 200}];
case[Plot[1/(x - 0.3)^2, {x, 0, 1}], {2.1, 11}, {0, 500}];
case[Plot[1/x + x, {x, -3, 3}], {-3.3, 3.3}, {-60, 60}];
case[Plot[1/x + Sin[x], {x, -6, 6}], {-1, 1}, {-60, 60}];
case[Plot[1/(x - 2) + x^2, {x, 0, 4}], {0, 16}, {-100, 120}];
case[Plot[1/(1 + x^2), {x, -5, 5}], {0.04, 1}, {0, 1}];
case[Plot[x^2/(x^2 - 1), {x, -3, 3}], {0, 1.12}, {-60, 60}];
case[Plot[1/x^3, {x, -2, 2}], {-1, 1}, {-500, 500}];
(* ---- trig ---- *)
case[Plot[Tan[x], {x, -5, 5}], {-3, 3}, {-60, 60}];
case[Plot[Tan[x], {x, -Pi/2, Pi/2}], {-3, 3}, {-60, 60}];
case[Plot[Tan[x], {x, 0, 2 Pi}], {-3, 3}, {-60, 60}];
case[Plot[Cot[x], {x, -3, 3}], {-3, 3}, {-60, 60}];
case[Plot[Sec[x], {x, -5, 5}], {-1, 1}, {-60, 60}];
case[Plot[Csc[x], {x, -5, 5}], {-1, 1}, {-60, 60}];
case[Plot[Tan[2 x], {x, -3, 3}], {-3, 3}, {-60, 60}];
case[Plot[Tan[x]^2, {x, -3, 3}], {0.01, 3}, {0, 200}];
case[Plot[1/Sin[x]^2, {x, -3, 3}], {1.01, 3}, {0, 200}];
case[Plot[Tan[x] + x, {x, -5, 5}], {-3, 3}, {-60, 60}];
case[Plot[Exp[Tan[x]], {x, -3, 3}], {0, 3}, {0, 200}];
case[Plot[Sin[x], {x, 0, 2 Pi}], {-0.99, 0.99}, {-1, 1}];
(* ---- hyperbolic ---- *)
case[Plot[Coth[x], {x, -3, 3}], {-1.1, 1.1}, {-60, 60}];
case[Plot[Csch[x], {x, -3, 3}], {-0.5, 0.5}, {-60, 60}];
case[Plot[1/Sinh[x], {x, -3, 3}], {-0.5, 0.5}, {-60, 60}];
case[Plot[Tanh[x], {x, -3, 3}], {-0.99, 0.99}, {-1, 1}];
case[Plot[Sinh[x], {x, -5, 5}], {-74, 74}, {-75, 75}];
case[Plot[Cosh[x], {x, -5, 5}], {1.01, 74}, {0, 75}];
(* ---- Gamma family ---- *)
case[Plot[Gamma[x], {x, -4, 4}], {-5, 6}, {-100, 100}];
case[Plot[Gamma[x], {x, -3.5, 3.5}], {-3, 3.3}, {-100, 100}];
case[Plot[Gamma[x], {x, 0.5, 6}], {0.89, 120}, {0, 121}];
case[Plot[Gamma[x]^2, {x, -3, 3}], {0.79, 12.5}, {0, 1000}];
case[Plot[1/Gamma[x], {x, -4, 4}], {-1.1, 4}, {-30, 30}];
case[Plot[LogGamma[x], {x, 0, 5}], {-0.12, 3.17}, {-1, 20}];
case[Plot[Gamma[x] Gamma[1 - x], {x, -2, 2}], {-3, 3}, {-100, 100}];
case[Plot[Pochhammer[x, 3], {x, -4, 2}], {-6, 24}, {-25, 25}];
case[Plot[PolyGamma[0, x], {x, -3, 3}], {-2, 1}, {-60, 60}];
case[Plot[PolyGamma[1, x], {x, -3, 3}], {0.4, 5}, {-1, 400}];
case[Plot[Zeta[x], {x, -2, 4}], {-2, 2}, {-60, 60}];
case[Plot[Factorial[x], {x, 0, 5}], {1, 120}, {0, 121}];
case[Plot[Beta[x, 2], {x, -3, 3}], {-1, 1}, {-100, 100}];
(* ---- logarithms ---- *)
case[Plot[Log[x], {x, 0, 5}], {-4, 1.6}, {-40, 2}];
case[Plot[Log[Abs[x]], {x, -3, 3}], {-3, 1.09}, {-40, 2}];
case[Plot[1/Log[x], {x, 0, 3}], {-3, 3}, {-60, 60}];
case[Plot[x Log[x], {x, 0, 2}], {-0.36, 1.38}, {-0.37, 1.39}];
case[Plot[Log[x]^2, {x, 0, 3}], {0.01, 1.2}, {0, 1600}];
case[Plot[Log[x], {x, 1, 100}], {0, 4.6}, {0, 4.61}];
(* ---- essential singularities ---- *)
case[Plot[Exp[1/x], {x, -2, 2}], {0, 1.6}, {0, 60}];
case[Plot[Exp[-1/x], {x, -2, 2}], {0, 1.6}, {0, 60}];
case[Plot[Exp[1/x^2], {x, -2, 2}], {1.29, 5}, {0, 60}];
case[Plot[Exp[-1/x^2], {x, -2, 2}], {0, 0.77}, {0, 0.78}];
case[Plot[x Exp[1/x], {x, -2, 2}], {-1.2, 3}, {-2, 60}];
case[Plot[Sin[1/x], {x, -1, 1}], {-0.99, 0.99}, {-1, 1}];
case[Plot[Exp[1/(x - 1)], {x, 0, 2}], {0.37, 2.7}, {0, 100}];
case[Plot[x^2 Sin[1/x], {x, -1, 1}], {-0.2, 0.8}, {-1, 1}];
(* ---- branch points ---- *)
case[Plot[1/Sqrt[x], {x, 0, 4}], {0.5, 1.5}, {0, 100}];
case[Plot[1/Sqrt[1 - x^2], {x, -1, 1}], {1.01, 1.5}, {0, 100}];
case[Plot[x^(-1/3), {x, 0, 2}], {0.8, 1.5}, {0, 100}];
case[Plot[ArcTanh[x], {x, -1, 1}], {-2, 2}, {-40, 40}];
case[Plot[ArcCoth[x], {x, 1, 4}], {0.26, 2}, {0, 40}];
case[Plot[Sqrt[x], {x, 0, 4}], {0, 2}, {0, 2}];
case[Plot[Sqrt[1 - x^2], {x, -1, 1}], {0.01, 0.99}, {0, 1}];
case[Plot[ArcSin[x], {x, -1, 1}], {-1.57, 1.57}, {-1.571, 1.571}];
(* ---- genuine growth: must be shown in full ---- *)
case[Plot[Exp[x], {x, 0, 10}], {1, 22026}, {0, 22027}];
case[Plot[x^10, {x, 0, 3}], {0, 59049}, {0, 59050}];
case[Plot[Exp[x^2], {x, -3, 3}], {1.01, 8103}, {0, 8104}];
case[Plot[Exp[-x] , {x, -10, 0}], {1, 22026}, {0, 22027}];
case[Plot[x^3, {x, -10, 10}], {-1000, 1000}, {-1001, 1001}];
case[Plot[2^x, {x, 0, 20}], {1, 1048576}, {0, 1048577}];
case[Plot[Exp[x] Sin[x], {x, 0, 10}], {-3000, 2000}, {-15000, 15000}];
case[Plot[x^2 + 1/1000, {x, -100, 100}], {5, 10000}, {0, 10001}];
(* ---- oscillatory ---- *)
case[Plot[x Sin[x], {x, 0, 20}], {-17, 17}, {-20, 20}];
case[Plot[Sin[x]/x, {x, -20, 20}], {-0.21, 0.99}, {-0.22, 1}];
case[Plot[BesselJ[0, x], {x, 0, 20}], {-0.4, 1}, {-0.41, 1}];
case[Plot[BesselY[0, x], {x, 0, 20}], {-1, 0.5}, {-40, 0.6}];
case[Plot[AiryAi[x], {x, -10, 5}], {-0.4, 0.5}, {-0.5, 0.6}];
case[Plot[AiryBi[x], {x, -10, 3}], {-0.4, 14}, {-0.5, 14.1}];
case[Plot[Sin[x^2], {x, 0, 5}], {-0.99, 0.99}, {-1, 1}];
(* ---- special functions ---- *)
case[Plot[Erf[x], {x, -3, 3}], {-0.99, 0.99}, {-1, 1}];
case[Plot[Erfi[x], {x, -3, 3}], {-1629, 1629}, {-1631, 1631}];
case[Plot[ExpIntegralEi[x], {x, -2, 2}], {-1, 4.9}, {-60, 60}];
case[Plot[LogIntegral[x], {x, 0, 3}], {-1, 2}, {-60, 60}];
case[Plot[SphericalBesselY[0, x], {x, 0, 10}], {-0.2, 0.1}, {-100, 1}];
case[Plot[EllipticK[x], {x, 0, 1}], {1.571, 3}, {0, 60}];
case[Plot[Abs[x - 1] + Abs[x + 1], {x, -3, 3}], {2, 6}, {2, 6}];
case[Plot[1/Abs[x], {x, -2, 2}], {0.5, 3}, {0, 200}];
(* ---- steps and jumps ---- *)
case[Plot[Floor[x], {x, -3, 3}], {-3, 2}, {-3, 3}];
case[Plot[UnitStep[x], {x, -2, 2}], {0, 1}, {0, 1}];
case[Plot[1/Floor[x], {x, 1, 5}], {0.25, 1}, {0, 1}];
case[Plot[Mod[x, 2], {x, -4, 4}], {0, 1.9}, {0, 2}];
case[Plot[Sign[x] + x, {x, -2, 2}], {-3, 3}, {-3, 3}];
case[Plot[Piecewise[{{x^2, x < 1}, {10 - x, x >= 1}}], {x, -2, 3}], {0.01, 8.99}, {0, 9}];
case[Plot[Floor[x/100], {x, -500, 500}], {-5, 4}, {-5, 5}];
(* ---- iterator-less windows (issues #350, #351, #353): the automatic
   horizontal window is judged the same way, per axis, by casex ---- *)
SetAttributes[casex, HoldFirst];
casex[plot_, axis_, show_, bound_] := Module[{y = Quiet[Check[PlotRange[plot][[axis]], $Failed]], v},
    v = verdict[y, show, bound];
    counts[v] = counts[v] + 1;
    Print[StringPadRight[v, 13], " ", StringPadRight[ToString[Unevaluated[plot], InputForm] <> " axis " <> ToString[axis], 52], " ",
          ToString[If[ListQ[y], N[y, 4], y], InputForm]]];
casex[Plot[E^x/(E^x - 0.5)], 1, {-3, 2}, {-100, 100}];                       (* #350 *)
casex[Plot[1/(1 - 0.5 E^(-x))], 1, {-3, 2}, {-100, 100}];                    (* #350 *)
casex[Plot[(10 E^(0.2 x))/(E^(0.2 x) - 0.5)], 1, {-10, 5}, {-500, 500}];     (* #350 *)
case[Plot[E^x/(E^x - 0.5)], {-3, 3}, {-200, 200}];                            (* #350 *)
casex[Plot[Floor[x/100]], 1, {-99, 99}, {-1000, 1000}];                       (* #351 *)
casex[Plot[Ceiling[x/400]], 1, {-399, 399}, {-4000, 4000}];                   (* #351 *)
casex[Plot[Round[x/50]], 1, {-75, 75}, {-500, 500}];                          (* #351 *)
casex[Plot[Floor[x]], 1, {-1, 1}, {-10, 10}];                                 (* #351 *)
casex[RegionPlot[0 < y < Sqrt[x] && x < 4], 2, {0, 2}, {-1, 3}];              (* #353 *)
casex[RegionPlot[0 < y < Sqrt[x] && x < 4], 1, {0, 4}, {-1, 5}];              (* #353 *)
casex[RegionPlot[x^2 < y < 2 x], 1, {0, 2}, {-1, 3}];                         (* #353 *)
casex[RegionPlot[x^2 < y < 2 x], 2, {0, 4}, {-1, 5}];                         (* #353 *)
casex[RegionPlot[x^2 < y && y < 2 x], 2, {0, 4}, {-1, 5}];                    (* #353 *)
casex[RegionPlot[x^2 < y < x + 2], 2, {0, 4}, {-1, 5}];                       (* #353 *)
casex[PolarPlot[2], 1, {-1.99, 1.99}, {-2.5, 2.5}];                           (* #353 *)
casex[PolarPlot[2], 2, {-1.99, 1.99}, {-2.5, 2.5}];                           (* #353 *)

(* ---- the {Cosh[x], E^(-x)/2} family (issue #352): curves that approach each
   other while they grow cancel to machine noise in their difference, which is
   no intersection; the window stays the default ---- *)
casex[Plot[{Cosh[x], E^(-x)/2}], 1, {-9, 9}, {-12, 12}];                       (* #352 *)
casex[Plot[{Sinh[x], -E^(-x)/2}], 1, {-9, 9}, {-12, 12}];                      (* #352 *)
casex[Plot[{E^x/2, -E^(-x)/2, Sinh[x]}], 1, {-9, 9}, {-12, 12}];               (* #352 *)
casex[Plot[{3 Cosh[x], 3 E^(-x)/2 + 1}], 1, {-9, 9}, {-12, 12}];               (* #352 *)
(* ---- points the compiled sampler cannot answer (issues #348, #349, #354): a
   dot product of vectors, an intermediate overflow, a complex intermediate;
   a truncated curve would leave the low end of the range unshown ---- *)
case[Plot[{Sin[x], 2 Cos[x]} . {Sin[x], 2 Cos[x]}, {x, 0, 2}], {1.01, 3.99}, {0.9, 4.1}];   (* #348 *)
case[Plot[Sqrt[{Sin[x], 2 Cos[x]} . {Sin[x], 2 Cos[x]}], {x, 0, 2}], {1.01, 1.99}, {0.9, 2.1}];  (* #348 *)
case[Plot[E^(0.4 x)/(E^(0.4 x) + 1) - x/4000, {x, 0, 4000}], {0.01, 0.99}, {-0.1, 1.1}];  (* #349 *)
case[Plot[E^x/(E^x + 1) - x/4000, {x, 0, 4000}], {0.01, 0.99}, {-0.1, 1.1}];             (* #349 *)
case[Plot[Re[Sqrt[x]] - x, {x, -2, 2}], {-0.58, 1.99}, {-0.7, 2.1}];                     (* #354 *)
case[Plot[Re[Log[x]] + x, {x, -2, 2}], {-1.5, 2.5}, {-60, 3}];                           (* #354 *)
case[Plot[Re[Eigenvalues[{{0, 1}, {-1, x}}][[1]]], {x, -1, 4}], {-0.49, 3.73}, {-0.6, 3.8}];  (* #354 *)

(* ---- a smooth curve whose range is mostly a tiny tail (issue #357): the
   peak must be drawn, in ONE piece.  The singularity test at floating-point
   resolution compared a one-ulp difference with the displayed height, which
   the tail makes tiny, so the slope of a steep continuous stretch read as a
   jump and the peak was cut away.  casep checks the highest point of the
   drawn Lines (within {lo, hi}) and the number of Line pieces; a piece count
   that differs is PIECES.  Poles and jumps keep their breaks: bb[h] hides h
   from the symbolic Exclusions, so only the sampler's own test can see the
   singularity. ---- *)
counts["PIECES"] = 0;
SetAttributes[casep, HoldFirst];
casep[plot_, {lo_, hi_}, n_] := Module[{g = Quiet[plot], ls, top, v},
    ls = Cases[g, Line[l_] :> l, Infinity];
    top = If[ls === {}, $Failed, Max[Flatten[ls, 1][[All, 2]]]];
    v = Which[!NumericQ[top], "OTHER", top < lo, "OVER-TRIMMED", top > hi, "BLOWN-UP",
              Length[ls] =!= n, "PIECES", True, "OK"];
    counts[v] = counts[v] + 1;
    Print[StringPadRight[v, 13], " ", StringPadRight[ToString[Unevaluated[plot], InputForm], 52], " ",
          ToString[{If[NumericQ[top], N[top, 4], top], Length[ls]}, InputForm]]];
bb[h_][x_?NumericQ] := h[x];
casep[Plot[E^(-x^2), {x, -20, 20}], {0.999, 1}, 1];                                 (* #357 *)
casep[Plot[E^(-x), {x, 1, 100}, PlotRange -> All], {0.3678, 0.3679}, 1];           (* #357 *)
casep[Plot[x^3 E^(-x), {x, 0, 100}], {1.344, 1.345}, 1];                            (* #357 *)
casep[Plot[E^(-(x - 10.)^2/(2 0.5^2))/(Sqrt[2 Pi] 0.5), {x, -0.4, 16.4}], {0.7978, 0.7979}, 1];  (* #357 *)
casep[Plot[E^(-x), {x, 1, 70}], {0.3678, 0.3679}, 1];
casep[Plot[E^(-x), {x, 1, 80}], {0.3678, 0.3679}, 1];
casep[Plot[E^(-x^2), {x, -12, 12}], {0.999, 1}, 1];
casep[Plot[E^(-x^2), {x, -14, 14}], {0.999, 1}, 1];
casep[Plot[E^(-x^2), {x, -20, 20}, Exclusions -> None], {0.999, 1}, 1];
casep[Plot[bb[E^(-#^2) &][x], {x, -20, 20}], {0.999, 1}, 1];
casep[Plot[E^(-x^2) Sin[50 x], {x, -20, 20}], {0.96, 0.97}, 1];   (* extrema scatter by ~45 ulps *)
casep[Plot[Exp[x], {x, 0, 700}], {1.01*^304, 1.02*^304}, 1];
casep[Plot[x^20 E^(-x), {x, 0, 200}], {2.16*^17, 2.17*^17}, 1];
casep[Plot[AiryAi[x], {x, -10, 60}], {0.535, 0.536}, 1];
(* breaks kept: poles and jumps, symbolic and hidden, with and without a tail *)
casep[Plot[Tan[x], {x, -5, 5}], {6, Infinity}, 5];
casep[Plot[bb[Tan][x], {x, -5, 5}], {6, Infinity}, 5];
casep[Plot[1/x, {x, -1, 1}], {10, Infinity}, 2];
casep[Plot[bb[1/(# - 0.3001234567) &][x], {x, -1, 1}], {10, Infinity}, 2];
casep[Plot[bb[1/(# - 0.3001234567)^2 &][x], {x, -1, 1}], {20, Infinity}, 2];
casep[Plot[Floor[x], {x, -3, 3}], {2, 2}, 6];
casep[Plot[Sign[x], {x, -1, 1}], {1, 1}, 2];
casep[Plot[UnitStep[x], {x, -1, 1}], {1, 1}, 2];
casep[Plot[bb[Gamma][x], {x, -4, 4}], {16, Infinity}, 5];
casep[Plot[bb[Gamma[#]^2 &][x], {x, -3, 3}], {16, Infinity}, 4];
casep[Plot[bb[PolyGamma[0, #] &][x], {x, -3, 3}], {8, Infinity}, 4];
casep[Plot[bb[PolyGamma[1, #] &][x], {x, -3, 3}], {62, Infinity}, 4];
casep[Plot[1/(x - 1) + E^(-x^2), {x, -20, 20}], {1, Infinity}, 2];
casep[Plot[bb[1/(# - 1.0001234567) + E^(-#^2) &][x], {x, -20, 20}], {1, Infinity}, 2];
casep[Plot[bb[E^(-#^2) + 10^-40/(# - 15.0001234567) &][x], {x, -20, 20}], {0.999, 1}, 2];

Print["SUMMARY ", Normal[counts]];
