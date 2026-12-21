(* tests/rule_order_soundness.m -- randomised soundness harness for the
   DownValue-order cover test (pattern_subsumes in src/symtab.c, issue #212).

   For a pattern pair (g, s), defining FF[g] := 1 and then FF[s] := 2 lists s
   first exactly when the cover test claimed "g matches every expression s
   matches" (and the two are not the same up to renaming).  Each such claim is
   checked on random instances E of s: every E with MatchQ[E, s] must have
   MatchQ[E, g].  Pairs come from random patterns over Plus, Times, Power and
   user heads that are Orderless, Flat, Flat+Orderless, Flat+OneIdentity+
   Orderless (with a Default) and plain, with typed blanks, sequences,
   defaults and tests; s is mostly a specialisation of g (a blank replaced by
   a sub-pattern, a product -- the Flat grouping case -- a sum, or a typed
   blank), sometimes independent.

   Run standalone, from the repository root:
     ./Mathilda -file tests/rule_order_soundness.m
   with seed / npairs / ninst preset to change the run (defaults 1, 300, 25),
   e.g. a file holding  seed = 7; npairs = 2000; Get["tests/rule_order_soundness.m"].
   The unit test (tests/test_rule_dispatch.c) runs a fixed seed.
   Results: ruleOrderPairs, ruleOrderClaims, ruleOrderInstances, ruleOrderUnsound,
   ruleOrderTimeouts (instances skipped because one MatchQ exceeded 2 s). *)
SetAttributes[or, Orderless]; SetAttributes[fl, Flat]; SetAttributes[fo, {Flat, Orderless}];
SetAttributes[fi, {Flat, OneIdentity, Orderless}]; Default[fi] = 0;
If[!ValueQ[seed], seed = 1]; If[!ValueQ[npairs], npairs = 300]; If[!ValueQ[ninst], ninst = 25];
SeedRandom[seed];
cnt = 0; fresh[] := Symbol["pv" <> ToString[++cnt]];

heads = {Plus, Times, Power, or, fl, fo, fi, kk};
leafPat[h_] := Module[{n = fresh[], r = RandomInteger[{1, 14}]},
  Which[
    r <= 5, Pattern[Evaluate[n], Blank[]],
    r == 6, Pattern[Evaluate[n], Blank[Integer]],
    r == 7, Pattern[Evaluate[n], Blank[Symbol]],
    r == 8, RandomChoice[{2, -1, xx, -2}],
    r == 9, If[MemberQ[{Plus, Times, Power, fi}, h] || RandomInteger[1] == 0,
              Optional[Pattern[Evaluate[n], Blank[]]],     (* no Default for or, fl, fo, kk *)
              Optional[Pattern[Evaluate[n], Blank[]], 0]],
    r == 10, If[MemberQ[{or, fl, fo, kk, Plus, Times}, h], Pattern[Evaluate[n], BlankSequence[]], Pattern[Evaluate[n], Blank[]]],
    r == 11, If[MemberQ[{or, fl, fo, kk, Plus, Times}, h], Pattern[Evaluate[n], BlankNullSequence[]], Pattern[Evaluate[n], Blank[]]],
    r == 12, PatternTest[Pattern[Evaluate[n], Blank[]], IntegerQ],
    r == 13, Pattern[Evaluate[n], Blank[h]],
    True, Pattern[Evaluate[n], Blank[]]]];
genPat[d_, h_:kk] := If[d <= 0 || RandomReal[] < 0.35, leafPat[h],
  Module[{hh = RandomChoice[heads], k},
    If[hh === Power, Power[genPat[d - 1, Power], RandomChoice[{-1, 2, -2, genPat[d - 1, Power]}]],
      k = RandomInteger[{1, 3}]; hh @@ Table[genPat[d - 1, hh], {k}]]]];

(* positions of named untyped blanks in p (Verbatim: the harness's own
   rules take patterns apart, so their left-hand sides must not BE patterns) *)
blankPos[p_] := Position[p, Verbatim[Pattern][_, Verbatim[Blank][]], {0, Infinity}, Heads -> False];
specialise[g_] := Module[{ps = blankPos[g], pos, r = RandomInteger[{1, 4}], n},
  If[ps === {}, Return[g]];
  pos = RandomChoice[ps];
  Switch[r,
    1, ReplacePart[g, pos -> genPat[2]],
    2, n = fresh[]; ReplacePart[g, pos -> Times[Pattern[Evaluate[n], Blank[]], Power[genPat[1], RandomChoice[{-1, 1}]]]],
    3, n = fresh[]; ReplacePart[g, pos -> Plus[Pattern[Evaluate[n], Blank[]], genPat[1]]],
    _, ReplacePart[g, pos -> Pattern[Evaluate[fresh[]], Blank[Integer]]]]];

(* the converse: g made from s by widening one part of it -- a blank, a
   default power b_^n_., an Optional, a sequence, an extra optional or
   sequence argument.  These are the shapes a wrong "covers" would come from. *)
(* argument positions of, and positions of, calls on the generator's heads --
   never inside a Pattern, Blank, Optional or PatternTest *)
headAt[p_, {}] := Head[p];
headAt[p_, pos_] := Head[Extract[p, pos]];
argPos[p_] := Select[Position[p, _, {1, Infinity}, Heads -> False],
  Last[#] =!= 0 && FreeQ[Most[#], 0] && MemberQ[heads, headAt[p, Most[#]]] &&
    AllTrue[Range[Length[#] - 1], Function[k, MemberQ[heads, headAt[p, Take[#, k - 1]]]]] &];
callPos[p_] := Select[Position[p, _[___], {0, Infinity}, Heads -> False],
  FreeQ[#, 0] && MemberQ[heads, headAt[p, #]] &&
    AllTrue[Range[Length[#]], Function[k, MemberQ[heads, headAt[p, Take[#, k - 1]]]]] &];
generalise[s_] := Module[{ps = argPos[s], cs = callPos[s], pos, r = RandomInteger[{1, 7}]},
  Which[
    ps =!= {} && r <= 5, pos = RandomChoice[ps];
      ReplacePart[s, pos -> Switch[r,
        1, Pattern[Evaluate[fresh[]], Blank[]],
        2, Power[Pattern[Evaluate[fresh[]], Blank[]], Optional[Pattern[Evaluate[fresh[]], Blank[]]]],
        3, Optional[Pattern[Evaluate[fresh[]], Blank[]]],
        4, Pattern[Evaluate[fresh[]], BlankNullSequence[]],
        _, Pattern[Evaluate[fresh[]], BlankSequence[]]]],
    cs =!= {}, pos = RandomChoice[cs];
      MapAt[Append[#, If[r == 6, Pattern[Evaluate[fresh[]], BlankNullSequence[]],
                              Optional[Pattern[Evaluate[fresh[]], Blank[]]]]] &, s, pos],
    True, s]];

atoms = {xx, yy, zz, 2, 3, -1, -2, 1/2, 0, 1};
randExpr[] := Module[{r = RandomInteger[{1, 12}]},
  Which[r <= 4, RandomChoice[atoms], r == 5, RandomChoice[atoms] + RandomChoice[{xx, yy, zz}],
    r == 6, RandomChoice[{2, -1, xx}] RandomChoice[{yy, zz, xx}],
    r == 7, RandomChoice[{xx, yy}]^RandomChoice[{2, -1, -2, 1/2}],
    r == 8, kk[RandomChoice[atoms]], r == 9, or[xx, yy], r == 10, fo[xx, RandomChoice[atoms]],
    r == 11, xx yy zz, True, RandomChoice[{xx, yy}]^-1 RandomChoice[{zz, 2}]]];
randSeq[min_] := Sequence @@ Table[randExpr[], {RandomInteger[{min, 3}]}];

(* instantiate a pattern: consistent values for names *)
inst[p_] := Block[{bind = <||>}, instR[p]];
instB[Verbatim[Blank][]] := randExpr[];
instB[Verbatim[Blank][Integer]] := RandomChoice[{2, 3, -1, -2, 0, 1, 5}];
instB[Verbatim[Blank][Symbol]] := RandomChoice[{xx, yy, zz}];
instB[Verbatim[Blank][h_]] := h[randExpr[], randExpr[]];
instB[Verbatim[BlankSequence][]] := randSeq[1];
instB[Verbatim[BlankNullSequence][]] := randSeq[0];
instB[q_] := instR[q];
instR[Verbatim[Pattern][n_, b_]] := If[KeyExistsQ[bind, n], bind[n], With[{v = instB[b]}, bind[n] = v; v]];
instR[Verbatim[Optional][q_, d_]] := If[RandomInteger[2] == 0, Sequence[], instR[q]];
instR[Verbatim[Optional][q_]] := If[RandomInteger[2] == 0, Sequence[], instR[q]];
instR[Verbatim[PatternTest][q_, t_]] := instR[q];
instR[b : Verbatim[Blank][___]] := instB[b];
instR[b : Verbatim[BlankSequence][___]] := instB[b];
instR[b : Verbatim[BlankNullSequence][___]] := instB[b];
(* a blank directly under a Flat head sometimes takes a group of operands *)
flatHeads = {fl, fo, fi, Times, Plus};
instA[f_, p : Verbatim[Pattern][n_, Verbatim[Blank][]]] /; MemberQ[flatHeads, f] && !KeyExistsQ[bind, n] &&
    RandomInteger[2] == 0 := (bind[n] = f[randExpr[], randExpr[]]; bind[n]);
instA[_, p_] := instR[p];
instR[f_[a___]] := With[{h = instR[f]}, h @@ Map[instA[h, #] &, {a}]];
instR[a_] := a;

pairs = 0; claims = 0; instances = 0; fails = 0; timeouts = 0;
check[g_, s_] := Module[{dv, claim},
  ClearAll[FF];
  With[{gg = g}, FF[gg] := 1]; With[{ss = s}, FF[ss] := 2];
  dv = DownValues[FF];
  pairs++;
  claim = Length[dv] == 2 && dv[[1, 2]] === 2 && !FreeQ[s, Pattern | Blank | BlankSequence | BlankNullSequence];
  If[claim, claims++;
    (* a random sequence-heavy pattern can make one MatchQ exponential:
       such an instance is skipped and counted, never taken as a verdict *)
    Do[Module[{e = Quiet[inst[s]], ms, mg},
        ms = TimeConstrained[MatchQ[e, s], 2, $Aborted];
        If[ms === $Aborted, timeouts++];
        If[ms === True,
          mg = TimeConstrained[MatchQ[e, g], 2, $Aborted];
          If[mg === $Aborted, timeouts++,
            instances++;
            If[mg =!= True, fails++;
              If[fails <= 40, Print["UNSOUND: g = ", InputForm[g], "  s = ", InputForm[s], "  E = ", InputForm[e]]]]]]],
      {ninst}]]];

Do[Module[{g, s, r = RandomInteger[{1, 3}]},
    Switch[r,
      1, g = genPat[3]; s = specialise[g]; If[RandomInteger[1] == 0, s = specialise[s]],
      2, s = genPat[3]; g = generalise[s]; If[RandomInteger[1] == 0, g = generalise[g]],
      _, g = genPat[3]; s = If[RandomInteger[1] == 0, genPat[3], generalise[specialise[g]]]];
    check[g, s]], {npairs}];
(* the fixed shapes of issue #212 *)
Do[check[p[[1]], p[[2]]], {p, {{u_/y_, u_/(a_ + b_)}, {u_/y_, u_/(a_ + b_^2)}, {u_/y_, u_/(a_*b_)},
   {u_/y_, u_/y_^2}, {u_/y_, u_/(a_ + b_*x_)}, {u_/y_, u_/(a_. + b_.*x_^n_. + c_.*x_^n2_.)},
   (* shapes the positional test before #212 wrongly took as covers *)
   {fl[b_^n_., k_^m_.], fl[c_, d_]}, {or[x_, y_.], or[a_]}, {kk[x_, y_.], kk[a_]},
   {r___ y_, c_. z_}}}];
ruleOrderPairs = pairs; ruleOrderClaims = claims; ruleOrderInstances = instances; ruleOrderUnsound = fails; ruleOrderTimeouts = timeouts;
If[!ValueQ[quietHarness], Print["seed ", seed, ": pairs ", pairs, ", claims ", claims, ", instances checked ", instances, ", unsound ", fails, ", skipped (timeout) ", timeouts]];
