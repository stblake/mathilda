(* NDSolveParametric.m -- ParametricNDSolve and ParametricNDSolveValue.

   Loaded lazily by the C builtins (src/numerical_calculus/ndsolve.c) on the
   first call.  All private symbols are qualified in NDSolveParametric`.

   ParametricNDSolveValue[eqns, expr, ranges..., pars, opts] is the
   ParametricFunction pf with pf[v1, ..., vn] = NDSolveValue[eqns, expr,
   ranges..., opts] with the parameters pars = {p1, ..., pn} (or
   {{p1, lo, hi}, ...}) replaced by the numbers v1, ..., vn.
   ParametricNDSolve[eqns, u, ...] gives {u -> pf} (a list of functions gives
   one rule each), where pf[v...] is the InterpolatingFunction for u.

   SENSITIVITIES.  Derivative[0, ..., 1, ..., 0][pf] is the parametric
   function of d expr / d p_j, computed from the forward sensitivity
   (variational) equations, not by differencing two solves: every unknown u
   gets a companion s_u = du/dp_j, the system  E(t, u, u', ..., p) == 0
   adds  dE/de == 0  at e = 0 with u -> u + e s_u and p -> p + e, and the
   initial conditions differentiate the same way.  The augmented system is
   solved once by NDSolve and d expr / d p_j is read off the same way, so the
   sensitivity is as accurate as the solution itself.  First derivatives in one
   parameter only; a WhenEvent in the equations leaves the derivative
   unevaluated (the event time depends on p as well). *)

BeginPackage["NDSolveParametric`"];
Make::usage = "NDSolveParametric`Make[kind, eqns, what, ranges, pars, opts] builds the ParametricFunction.";
Begin["`Private`"];

parSym[{s_, ___}] := s;
parSym[s_] := s;

(* The unknowns: every function the equations differentiate, plus the requested
   ones (an algebraic unknown of a DAE is never differentiated). *)
unknowns[eqns_, what_] := DeleteDuplicates[Join[
    Cases[{eqns}, Derivative[__][f_Symbol][__] :> f, {0, Infinity}, Heads -> True],
    Cases[Flatten[{what}], f_Symbol | f_Symbol[__] :> f]]];

Make[kind_, eqns_, what_, ranges_List, pars_List, opts_List] :=
  ParametricFunction[kind, Hold[eqns], Hold[what], ranges, parSym /@ pars, pars, opts];

numArgsQ[vals_List, ps_List] := Length[vals] == Length[ps] && VectorQ[vals, NumericQ];

solveAt[kind_, eqns_, what_, ranges_, ps_, opts_, vals_List] :=
  Module[{rules = Thread[ps -> vals]},
    Switch[kind,
      "NDSolveValue",
        NDSolveValue[eqns /. rules, what /. rules, Sequence @@ (ranges /. rules),
                     Sequence @@ opts],
      _, $Failed]];

(* forward sensitivity of `what` with respect to the j-th parameter *)
sensitivityAt[eqns_, what_, ranges_, ps_, opts_, vals_List, j_Integer] :=
  Module[{fs, sf, eps, sub, pj = ps[[j]], eqs, aug, wv, rules, res},
    If[!FreeQ[{eqns}, WhenEvent], Return[$Failed, Module]];
    eqs = Flatten[{eqns}];
    fs = unknowns[eqs, what];
    sf = Table[Unique["NDSolveParametric`s"], {Length[fs]}];
    sub = Join[Table[fs[[i]] -> Function[Evaluate[fs[[i]][#] + eps sf[[i]][#]]], {i, Length[fs]}],
               {pj -> pj + eps}];
    aug = Join[eqs, Map[
      Function[e, Equal[(D[(First[e] - Last[e]) /. sub, eps] /. eps -> 0), 0]], eqs]];
    rules = Thread[ps -> vals];
    wv = D[what /. sub, eps] /. eps -> 0;
    res = NDSolveValue[aug /. rules, wv /. rules, Sequence @@ (ranges /. rules),
                       Sequence @@ opts];
    res];

End[];
EndPackage[];

Unprotect[ParametricFunction];
ParametricFunction[k_String, Hold[e_], Hold[w_], r_, ps_, _, o_][vals___] /;
    NDSolveParametric`Private`numArgsQ[{vals}, ps] :=
  NDSolveParametric`Private`solveAt[k, e, w, r, ps, o, {vals}];
ParametricFunction /: Derivative[n__Integer][ParametricFunction[k_, Hold[e_], Hold[w_], r_, ps_, pp_, o_]] /;
    Length[{n}] == Length[ps] && Total[{n}] == 1 && k === "NDSolveValue" :=
  ParametricFunction[{"Sensitivity", First[FirstPosition[{n}, 1]]}, Hold[e], Hold[w], r, ps, pp, o];
ParametricFunction[{"Sensitivity", j_}, Hold[e_], Hold[w_], r_, ps_, _, o_][vals___] /;
    NDSolveParametric`Private`numArgsQ[{vals}, ps] :=
  NDSolveParametric`Private`sensitivityAt[e, w, r, ps, o, {vals}, j];
Format[ParametricFunction[k_, _Hold, _Hold, _, ps_List, __]] :=
  "ParametricFunction"[ps, "<>"];
Protect[ParametricFunction];
