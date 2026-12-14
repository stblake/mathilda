(* classify.m -- the 274-rsolve verdict for one case, computed by Mathilda only.

   clsVerdict[input, mathOut, refOut, refStatus] returns {class, note}:
     SAME                   identical expressions (both unevaluated counts too)
     EQUIVALENT             equal on n = 0..20 for the same constants, or after
                            solving for the reference's constants (a different
                            parametrisation of the same family), and verified
                            by substitution
     DIFFERENT-BUT-CORRECT  verified by substitution, but not the reference's
                            family (fewer constants, another branch)
     WRONG                  Mathilda's answer fails the substitution check
     UNEVALUATED            Mathilda declines where the reference answers
     REF-FAIL               the reference declines, times out or answers only
                            with DifferenceRoot; Mathilda's answer verified
   The substitution check evaluates every equation of the input (chains split)
   with the answer substituted, at n = 0..20 and random rational constants, to
   40 digits; points where either side is singular are skipped. *)

Cls274`savedPath = $ContextPath;
$ContextPath = {"System`"};
Begin["Cls274`"];

clsUneval[e_] := !FreeQ[e, RSolve | RSolveValue | $Failed];

clsEqns[e_] := Module[{l = Flatten[{e /. And -> List}], out = {}},
  Do[If[Head[q] === Equal, Do[AppendTo[out, q[[i]] - q[[i + 1]]], {i, Length[q] - 1}]], {q, l}];
  out];

(* answer -> list of solutions, each a list of {head, pure function} *)
clsSolutions[ans_, funcs_, n_, valueQ_] := Module[{fl = Flatten[{funcs}], vals, hs},
  hs = If[Head[#] === Symbol, #, Head[#]] & /@ fl;
  If[valueQ,
    vals = If[ListQ[funcs], ans, {ans}];
    {Table[{hs[[i]], If[Head[fl[[i]]] === Symbol, vals[[i]], Function @@ {{n}, vals[[i]]}]}, {i, Length[hs]}]},
    Table[Table[{hs[[i]], Module[{r = Select[s, MatchQ[#[[1]], hs[[i]] | hs[[i]][n]] &]},
        If[r === {}, $Failed, If[Head[r[[1, 1]]] === Symbol, r[[1, 2]], Function @@ {{n}, r[[1, 2]]}]]]},
      {i, Length[hs]}], {s, ans}]]];

clsConsts[e_] := Union[Cases[e, C[_Integer], Infinity]];

(* fixed rational values for the constants and parameters.  A literal list,
   not a function mapped by Table: Table auto-compiles a user function's body
   and returned machine reals for g[k_] := 1 + k/(5 + k) (Mathilda v0.7217). *)
clsRandList = {8/3, 7/5, 3/2, 11/7, 13/9, 5/3, 17/11, 19/13, 9/7, 23/17, 25/19, 27/23};
clsRand[k_] := clsRandList[[k]];

clsFinite[v_] := NumericQ[v] && FreeQ[v, ComplexInfinity | Indeterminate | DirectedInfinity | Overflow];

(* the numeric value of the expression e of the solution sol at n = k *)
clsAt[e_, k_, n_] := Quiet[N[e /. n -> k, 40]];

clsVerified[eqs_, sol_, n_] := Module[{rules, cs, vals, ok = True, cnt = 0},
  If[MemberQ[sol[[All, 2]], $Failed], Return[False, Module]];
  rules = (#[[1]] -> #[[2]]) & /@ sol;
  cs = clsConsts[sol];
  vals = Thread[cs -> Take[clsRandList, Length[cs]]];
  Do[Module[{r = (e /. rules) /. vals, ns, v, sc},
      ns = If[FreeQ[r, n], {0}, Range[0, 20]];
      Do[v = clsAt[r, k, n];
        If[clsFinite[v], cnt++;
          sc = Max[1, Abs[clsAt[(e /. rules /. vals) /. Plus -> List, k, n]] /. List -> Max];
          If[!clsFinite[sc], sc = 1];
          If[Abs[v] > 10^-15 Max[1, sc], ok = False]], {k, ns}]],
    {e, eqs}];
  ok && cnt > 0];

(* do the two solutions agree on n = 0..20, possibly after solving for the
   reference's constants? *)
clsAgree[ms_, rs_, n_] := Module[{mc = clsConsts[ms], rc = clsConsts[rs], mv, mf, rf, pts, eqs, s, rs2},
  If[Length[mc] < Length[rc], Return["fewer", Module]];
  mv = Thread[mc -> Take[clsRandList, Length[mc]]];
  mf = Table[ms[[i, 2]] /. mv, {i, Length[ms]}];
  rf = Table[rs[[i, 2]], {i, Length[rs]}];
  (* same constants first *)
  If[clsClose[mf, rf /. mv, n], Return[True, Module]];
  If[rc === {}, Return[False, Module]];
  pts = Select[Range[0, 20], And @@ Table[clsFinite[clsAt[mf[[i]][#], 0, n]] && clsFinite[clsAt[rf[[i]][#] /. Thread[rc -> 1], 0, n]], {i, Length[mf]}] &];
  If[Length[pts] < Length[rc], Return[False, Module]];
  eqs = Flatten[Table[rf[[i]][pts[[j]]] == mf[[i]][pts[[j]]], {j, Length[rc]}, {i, Length[mf]}]];
  s = Quiet[Solve[eqs, rc]];
  If[!ListQ[s] || s === {}, s = Quiet[NSolve[N[eqs, 40], rc]]];
  If[!ListQ[s] || s === {}, Return[False, Module]];
  s = s /. ConditionalExpression[v_, _] :> (v /. C[_] -> 0);
  Do[If[clsClose[mf, rf /. ss, n], Return[True, Module]], {ss, s}];
  False];

clsClose[f_, g_, n_] := Module[{ok = True, cnt = 0},
  Do[Module[{a = clsAt[f[[i]][k], 0, n], b = clsAt[g[[i]][k], 0, n]},
      If[clsFinite[a] && clsFinite[b], cnt++;
        If[Abs[a - b] > 10^-12 Max[1, Abs[a]], ok = False]]],
    {i, Length[f]}, {k, 0, 20}];
  ok && cnt > 0];

Global`clsVerdict[in_String, ms_String, rs_String, rstat_String] := Module[{held, eqs, funcs, n, valueQ, m, r, msols, rsols, ver, note = "", pars, pv},
  held = ToExpression[in, InputForm, Hold];
  valueQ = MatchQ[held, Hold[RSolveValue[___]]];
  eqs = clsEqns[held[[1, 1]]];
  funcs = held[[1, 2]];
  n = held[[1, 3]];
  m = Quiet[ToExpression[ms]];
  (* free parameters of the equations get fixed rational values *)
  pars = Complement[Union[Cases[eqs, s_Symbol /; Context[s] === "Global`", {0, Infinity}, Heads -> True]],
    Join[Flatten[{funcs}] /. f_[n] :> f, {n, C}]];
  pv = Thread[pars -> Take[Reverse[clsRandList], Length[pars]]];
  eqs = eqs /. pv;
  If[clsUneval[m] || m === $TimedOut,
    Return[Which[rstat === "unevaluated", {"SAME", "both unevaluated"},
      rstat === "differenceroot", {"REF-FAIL", "both decline a closed form (reference: DifferenceRoot)"},
      True,
      {"UNEVALUATED", If[m === $TimedOut, "timeout", ""]}], Module]];
  If[m === {}, Return[If[rs === "{}", {"SAME", "no solution"}, {"WRONG", "empty solution list"}], Module]];
  msols = Quiet[clsSolutions[m, funcs, n, valueQ]] /. pv;
  ver = And @@ (clsVerified[eqs, #, n] & /@ msols);
  If[!ver, Return[{"WRONG", "substitution check fails"}, Module]];
  If[rstat =!= "ok", Return[{"REF-FAIL", rstat}, Module]];
  r = Quiet[ToExpression[rs]];
  If[m === r, Return[{"SAME", ""}, Module]];
  If[r === {}, Return[{"DIFFERENT-BUT-CORRECT", "reference: no solution"}, Module]];
  rsols = Quiet[clsSolutions[r, funcs, n, valueQ]] /. pv;
  Module[{res = Table[Module[{ag = clsAgree[ms1, rsols[[1]], n]},
         If[ag === True, True, Or @@ (clsAgree[ms1, #, n] === True & /@ rsols)]], {ms1, msols}]},
    If[And @@ res, {"EQUIVALENT", ""},
      {"DIFFERENT-BUT-CORRECT", If[MemberQ[clsAgree[#, rsols[[1]], n] & /@ msols, "fewer"], "fewer constants", "another family"]}]]];

End[];
$ContextPath = Cls274`savedPath;
