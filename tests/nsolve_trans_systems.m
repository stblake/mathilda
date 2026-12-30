(* nsolve_trans_systems.m -- NSolve with no domain on transcendental systems
   (issue #318).  Loaded by tests/test_nsolve_trans.c, which runs nstCheck on
   every case of nstCases.

   Each case is {label, equations, variables, kind, truth}:
     kind "finite"    the real solution set is finite.  truth is a held
                      expression giving every real solution as a list of points
                      (40 digits), from an independent method: a closed form
                      (Log, ProductLog branches, the quadratic formula), the
                      intersections of a circle with the lines a periodic
                      equation splits into, or a univariate reduction solved by
                      a dense sign-change grid refined by FindRoot at 40 digits
                      (tangential roots, which do not change sign, are added in
                      closed form).  NSolve's own Reals path is never the oracle.
     kind "infinite"  infinitely many real solutions: NSolve must stay
                      unevaluated with NSolve::infsol (or ::nsing), or return a
                      complete C[k] family -- never a finite list.
   A finite case passes when
     - NSolve returns a list of numeric solutions;
     - its real solutions are exactly the truth: every true root appears to
       within 1e-8 (relative to 1 + |root|), and no other real root appears;
     - every non-real solution is a root: FindRoot at 30 digits started there
       converges to a point within 1e-8 of it.
   A result holding C[k] families passes when the families, for k in -30..30,
   cover every true real root. *)

nstPt[p_] := N[p, 40];

(* real intersections of the circle x^2 + y^2 == r^2 with the lines
   a x + b y == c, for each {a, b, c} *)
nstLinesCircle[lines_, r_] := Module[{pts = {}, a, b, c, n2, p0, d, h},
  Do[{a, b, c} = l; n2 = a^2 + b^2; p0 = c {a, b}/n2; d = {-b, a}/Sqrt[n2];
     h = r^2 - c^2/n2;
     Which[N[h, 50] > 10^-40, pts = Join[pts, {p0 + Sqrt[h] d, p0 - Sqrt[h] d}],
           Abs[N[h, 50]] <= 10^-40, AppendTo[pts, p0]], {l, lines}];
  nstDedup[N[pts, 40]]];

nstDedup[pts_] := Module[{out = {}},
  Do[If[!AnyTrue[out, Max[Abs[# - p]] < 10^-20 &], AppendTo[out, p]], {p, pts}]; out];

(* real roots of g[x] on [a, b]: sign changes on a grid of k cells, each
   refined by bracketed FindRoot at 40 digits; plus the points in extra
   (tangential roots) -- then mapped to points by back[x] *)
nst1D[g_, a_, b_, k_, extra_, back_] := Module[{xs, vs, roots = {}, r},
  xs = Table[a + (b - a) i/k, {i, 0, k}];
  vs = g /@ N[xs, 30];
  Do[If[vs[[i]] == 0, AppendTo[roots, xs[[i]]],
        If[Sign[vs[[i]]] Sign[vs[[i + 1]]] < 0,
           r = FindRoot[g[t], {t, N[xs[[i]], 40], N[xs[[i + 1]], 40]}, WorkingPrecision -> 40];
           AppendTo[roots, t /. r]]], {i, 1, k}];
  nstDedup[back /@ N[Join[roots, extra], 40]]];

nstRealQ[v_] := MatchQ[v, _Real | _Integer | _Rational];
nstNumQ[v_] := NumberQ[v];
nstClose[p_, q_] := Max[Abs[p - q]/(1 + Abs[q])] <= 10^-8;

(* the scalar form for one equation: the system form takes no complex start *)
nstComplexOK[eqs_, vars_, p_] := Module[{r},
  r = Quiet[Check[If[Length[vars] == 1,
                     FindRoot[Evaluate[First[eqs]], Evaluate[{First[vars], SetPrecision[First[p], 30]}],
                              WorkingPrecision -> 30],
                     FindRoot[eqs, Evaluate[Transpose[{vars, SetPrecision[p, 30]}]],
                              WorkingPrecision -> 30]], $Failed]];
  ListQ[r] && nstClose[p, vars /. r]];

nstFamilyPoints[sol_, vars_] := Module[{pts},
  pts = Flatten[Table[vars /. (sol /. ConditionalExpression[e_, _] :> e) /. C[_] -> k,
                      {k, -30, 30}], 1];
  Select[pts, VectorQ[#, NumberQ] && AllTrue[#, Abs[Im[#]] < 10^-12 &] &]];

(* a root of high contact order (order 4) or a singular root of a 3x3
   system: the honest outcome may be to stay unevaluated -- doubles cannot
   isolate it within the search's budget -- but never a wrong list *)
nstCheck[{label_, eqs_, vars_, "finite", truth_, "mayDecline"}] :=
  Module[{r = Quiet[NSolve[eqs, vars]]},
    If[!ListQ[r], {True, "declined (singular beyond machine arithmetic)"},
       nstCheck[{label, eqs, vars, "finite", truth}]]];

nstCheck[{label_, eqs_, vars_, "finite", truth_}] := Module[{r, t, pts, re, cx},
  t = ReleaseHold[truth];
  r = Quiet[NSolve[eqs, vars]];
  If[!ListQ[r], Return[{False, "unevaluated"}]];
  If[!FreeQ[r, C], pts = Re[nstFamilyPoints[r, vars]];
     Return[If[AllTrue[t, Function[q, AnyTrue[pts, nstClose[#, q] &]]], {True, "family"},
               {False, "family misses a real root"}]]];
  pts = (vars /. #) & /@ r;
  If[!AllTrue[pts, VectorQ[#, nstNumQ] &], Return[{False, "non-numeric"}]];
  re = Select[pts, VectorQ[#, nstRealQ] &];
  cx = Select[pts, !VectorQ[#, nstRealQ] &];
  Which[
    Length[re] != Length[t], {False, StringJoin["real count ", ToString[Length[re]], " vs ", ToString[Length[t]]]},
    !AllTrue[t, Function[q, AnyTrue[re, nstClose[#, q] &]]], {False, "a real root is missing or inaccurate"},
    !AllTrue[cx, nstComplexOK[eqs, vars, #] &], {False, "a complex root does not verify"},
    True, {True, StringJoin[ToString[Length[re]], " real + ", ToString[Length[cx]], " complex"]}]];

nstCheck[{label_, eqs_, vars_, "infinite", _}] := Module[{r},
  r = Quiet[Check[NSolve[eqs, vars], "msg", {NSolve::infsol, NSolve::nsing}]];
  Which[r === "msg", {True, "infinite: message"},
        ListQ[r] && !FreeQ[r, C], {True, "infinite: family"},
        True, {False, "neither the message nor a family"}]];

(* ---------------------------------------------------------------------- *)
(* the systems                                                            *)
(* ---------------------------------------------------------------------- *)

W0[z_] := ProductLog[0, z];
Wm[z_] := ProductLog[-1, z];

nstCases = Join[

(* A. x E^y == 1, x + y == k: (k - y) E^y == 1, y = k + W(-E^-k) on branches
   0 and -1; one tangential root at k = 1, none below *)
Table[{"A xEy k=" <> ToString[k, InputForm], {x E^y == 1, x + y == k}, {x, y}, "finite",
       With[{k = k}, Hold[If[k > 1,
         nstPt[{{-W0[-E^-k], k + W0[-E^-k]}, {-Wm[-E^-k], k + Wm[-E^-k]}}],
         If[k == 1, {{1, 0}}, {}]]]]},
      {k, {1, 3/2, 2, 5/2, 3, 4, 5, 1/2, 0, -1, 1 + 10^-4, 1 + 10^-6, 1 + 10^-8}}],

(* B. y E^x == c, x == y: x E^x == c *)
Table[{"B xEx c=" <> ToString[c, InputForm], {y E^x == c, x - y == 0}, {x, y}, "finite",
       With[{c = c}, Hold[Which[
         N[c] >= 0, nstPt[{{W0[c], W0[c]}}],
         N[c] > -1/E, nstPt[{{W0[c], W0[c]}, {Wm[c], Wm[c]}}],
         c === -1/E, {{-1, -1}},
         True, {}]]]},
      {c, {1, 2, 1/10, -1/10, -1/4, -1/3, -1/E, -1/2, -1}}],

(* C. E^x + E^y == c, x - y == d: y = Log[c/(1 + E^d)] for c > 0 *)
Table[{"C ExEy " <> ToString[cd, InputForm], {E^x + E^y == cd[[1]], x - y == cd[[2]]}, {x, y}, "finite",
       With[{c = cd[[1]], d = cd[[2]]}, Hold[If[c > 0,
         nstPt[{{Log[c/(1 + E^d)] + d, Log[c/(1 + E^d)]}}], {}]]]},
      {cd, {{4, 0}, {3, 1}, {10, -2}, {1/2, 3}, {-1, 0}}}],

(* D. Log[x] + Log[y] == a, x + y == b: x y == E^a with x, y > 0 *)
Table[{"D LogLog " <> ToString[ab, InputForm], {Log[x] + Log[y] == ab[[1]], x + y == ab[[2]]}, {x, y}, "finite",
       With[{a = ab[[1]], b = ab[[2]]}, Hold[Which[
         b <= 0 || N[b^2 - 4 E^a, 50] < -10^-40, {},
         Abs[N[b^2 - 4 E^a, 50]] <= 10^-40, nstPt[{{b/2, b/2}}],
         True, nstPt[{{(b + Sqrt[b^2 - 4 E^a])/2, (b - Sqrt[b^2 - 4 E^a])/2},
                      {(b - Sqrt[b^2 - 4 E^a])/2, (b + Sqrt[b^2 - 4 E^a])/2}}]]]]},
      {ab, {{0, 5/2}, {0, 2}, {0, 1}, {1, 4}, {1, 2 Sqrt[E]}, {-1, 1}, {0, -3}}}],

(* E. E^(x y) == c, x + y == s: x y == Log[c] *)
Table[{"E Exy " <> ToString[cs, InputForm], {E^(x y) == cs[[1]], x + y == cs[[2]]}, {x, y}, "finite",
       With[{s = cs[[2]], p = Log[cs[[1]]]}, Hold[Which[
         N[s^2 - 4 p, 50] < -10^-40, {},
         Abs[N[s^2 - 4 p, 50]] <= 10^-40, nstPt[{{s/2, s/2}}],
         True, nstPt[{{(s + Sqrt[s^2 - 4 p])/2, (s - Sqrt[s^2 - 4 p])/2},
                      {(s - Sqrt[s^2 - 4 p])/2, (s + Sqrt[s^2 - 4 p])/2}}]]]]},
      {cs, {{2, 3}, {E, 2}, {E, 1}, {1/2, 1}, {E^2, 4}, {10, 5}}}],

(* F. Sin[x] == Sin[y] on circles: y = x + 2 Pi k, x + y = (2k + 1) Pi;
   tangential at r = Pi/Sqrt[2] (a crossing of two lines on the circle: a
   singular root) and r = Sqrt[2] Pi *)
Table[{"F SinSin r=" <> ToString[r, InputForm], {Sin[x] == Sin[y], x^2 + y^2 == r^2}, {x, y}, "finite",
       With[{r = r}, Hold[nstLinesCircle[Join[Table[{-1, 1, 2 Pi k}, {k, -3, 3}],
                                              Table[{1, 1, (2 k + 1) Pi}, {k, -3, 2}]], r]]]},
      {r, {1, 2, 3, 4, 5, 7, Sqrt[2] Pi, Sqrt[2] Pi (1 + 10^-6), Pi/Sqrt[2] (1 + 10^-3)}}],

(* G. Cos[x] == Cos[y] on circles: y = +-x + 2 Pi k *)
Table[{"G CosCos r=" <> ToString[r, InputForm], {Cos[x] == Cos[y], x^2 + y^2 == r^2}, {x, y}, "finite",
       With[{r = r}, Hold[nstLinesCircle[Join[Table[{-1, 1, 2 Pi k}, {k, -3, 3}],
                                              Table[{1, 1, 2 Pi k}, {k, -3, 3}]], r]]]},
      {r, {1, 2, 4, 6, 7, Sqrt[2] Pi (1 - 10^-6)}}],

(* H. Sin[x] == y on circles: x^2 + Sin[x]^2 == r^2 is monotone in |x| *)
Table[{"H Sin circle r=" <> ToString[r, InputForm], {Sin[x] == y, x^2 + y^2 == r^2}, {x, y}, "finite",
       With[{r = r}, Hold[nst1D[Function[t, t^2 + Sin[t]^2 - r^2], -r - 1, r + 1, 400, {},
                                Function[t, {t, Sin[t]}]]]]},
      {r, {1/2, 1, 2, 3, 5, 10}}],

(* I. Cos[x] == y on ellipses x^2/a^2 + y^2 == 1: x == 0 is tangential for
   every a (order 4 at a = 1), the rest are |Sin[x]| == |x|/a *)
Join[Table[{"I Cos ellipse a=" <> ToString[a, InputForm], {Cos[x] == y, x^2/a^2 + y^2 == 1}, {x, y}, "finite",
       With[{a = a}, Hold[nst1D[Function[t, t^2/a^2 + Cos[t]^2 - 1], -a - 1/7, a + 1/9, 2000, {0},
                                Function[t, {t, Cos[t]}]]]]},
      {a, {1/2, 2, 3, 5}}],
     {{"I Cos ellipse a=1 (order-4 contact)", {Cos[x] == y, x^2 + y^2 == 1}, {x, y}, "finite",
       Hold[{{0, 1}}], "mayDecline"}}],

(* J. E^x == y on circles: tangential at r = Sqrt[2] W(1), x = -W(1) *)
Table[{"J Exp circle r=" <> ToString[r, InputForm], {E^x == y, x^2 + y^2 == r^2}, {x, y}, "finite",
       With[{r = r}, Hold[nst1D[Function[t, E^(2 t) + t^2 - r^2], -r - 1, Log[r] + 1, 2000,
                                If[r === Sqrt[2] ProductLog[1], {-ProductLog[1]}, {}],
                                Function[t, {t, E^t}]]]]},
      {r, {1/2, 1, 2, 3, Sqrt[2] ProductLog[1], Sqrt[2] ProductLog[1] (1 + 10^-6)}}],

(* K. Log[x] == y, Sinh, Tanh, ArcTan with conics *)
Table[{"K Log circle r=" <> ToString[r, InputForm], {Log[x] == y, x^2 + y^2 == r^2}, {x, y}, "finite",
       With[{r = r}, Hold[nst1D[Function[t, t^2 + Log[t]^2 - r^2], E^-r/2, r + 1, 4000, {},
                                Function[t, {t, Log[t]}]]]]},
      {r, {1, 2, 4}}],
{{"K Sinh ellipse", {Sinh[x] == y, x^2/4 + y^2 == 1}, {x, y}, "finite",
  Hold[nst1D[Function[t, t^2/4 + Sinh[t]^2 - 1], -3, 3, 1000, {}, Function[t, {t, Sinh[t]}]]]},
 {"K Tanh circle", {Tanh[x] == y, x^2 + y^2 == 2}, {x, y}, "finite",
  Hold[nst1D[Function[t, t^2 + Tanh[t]^2 - 2], -3, 3, 1000, {}, Function[t, {t, Tanh[t]}]]]},
 {"K ArcTan circle", {ArcTan[x] == y, x^2 + y^2 == 4}, {x, y}, "finite",
  Hold[nst1D[Function[t, t^2 + ArcTan[t]^2 - 4], -3, 3, 1000, {}, Function[t, {t, ArcTan[t]}]]]}},

(* L. Sin[x] == Cos[y] on circles: x = Pi/2 -+ y + 2 Pi k *)
Table[{"L SinCos r=" <> ToString[r, InputForm], {Sin[x] == Cos[y], x^2 + y^2 == r^2}, {x, y}, "finite",
       With[{r = r}, Hold[nstLinesCircle[Join[Table[{1, 1, Pi/2 + 2 Pi k}, {k, -3, 3}],
                                              Table[{1, -1, Pi/2 + 2 Pi k}, {k, -3, 3}]], r]]]},
      {r, {1, 2, 3, 5}}],

(* M. Sin[x + y] == 0 on circles: x + y = k Pi; tangential at r = Pi/Sqrt[2] *)
Table[{"M Sin(x+y) r=" <> ToString[r, InputForm], {Sin[x + y] == 0, x^2 + y^2 == r^2}, {x, y}, "finite",
       With[{r = r}, Hold[nstLinesCircle[Table[{1, 1, k Pi}, {k, -4, 4}], r]]]},
      {r, {1, 3, 5, Pi/Sqrt[2], Pi/Sqrt[2] (1 - 10^-6), Pi/Sqrt[2] (1 + 10^-6)}}],

(* N. Sin[x y] == s on the ellipse x^2 + 4 y^2 == 5 (|x y| <= 5/4):
   x y = c for each c with Sin[c] == s *)
Table[{"N Sin(xy) s=" <> ToString[s, InputForm], {Sin[x y] == s, x^2 + 4 y^2 == 5}, {x, y}, "finite",
       With[{s = s}, Hold[Module[{cs, pts = {}},
         cs = Select[N[Join[Table[ArcSin[s] + 2 Pi k, {k, -2, 2}], Table[Pi - ArcSin[s] + 2 Pi k, {k, -2, 2}]], 50],
                     Abs[#] <= 5/4 &];
         (* x^2 + 4 c^2/x^2 == 5: x^2 = (5 +- Sqrt[25 - 16 c^2])/2 *)
         Do[Do[If[q > 0, pts = Join[pts, {{Sqrt[q], c/Sqrt[q]}, {-Sqrt[q], -c/Sqrt[q]}}]],
               {q, {(5 + Sqrt[25 - 16 c^2])/2, (5 - Sqrt[25 - 16 c^2])/2}}], {c, cs}];
         nstDedup[N[pts, 40]]]]]},
      {s, {1/2, 1/10, -1/3, 1}}],

(* O. E^x + E^y + E^z == c, x + y + z == Log[8], x == y: u = E^x solves
   2 u^3 - c u^2 + 8 == 0 (a double root u = 2 at c = 6) *)
Table[{"O 3var exp c=" <> ToString[c, InputForm], {E^x + E^y + E^z == c, x + y + z == Log[8], x == y},
       {x, y, z}, "finite",
       With[{c = c}, Hold[Module[{us},
         us = If[c === 6, {2}, Select[N[u /. Solve[2 u^3 - c u^2 + 8 == 0, u], 50],
                                     Abs[Im[#]] < 10^-40 && Re[#] > 0 &]];
         us = Re[us];
         nstDedup[N[{Log[#], Log[#], Log[8] - 2 Log[#]} & /@ us, 40]]]]]},
      {c, {6, 7, 8, 10, 5, 6 + 10^-6}}],

(* P. three variables, reduced to one *)
{{"P 3var circle exp", {E^x == 2 y, y^2 + z^2 == 1, z == x}, {x, y, z}, "finite",
  Hold[nst1D[Function[t, E^(2 t)/4 + t^2 - 1], -1, 1, 2000, {}, Function[t, {t, E^t/2, t}]]]},
 {"P 3var xyz log", {x y z == 1, x == y, E^z == x}, {x, y, z}, "finite",
  Hold[nst1D[Function[t, t^2 Log[t] - 1], 1/2, 3, 1000, {}, Function[t, {t, t, Log[t]}]]]},
 {"P 3var all zero", {E^x + E^y + E^z == 3, x == y, y == z}, {x, y, z}, "finite", Hold[{{0, 0, 0}}]},
 {"P 3var sphere", {x^2 + y^2 + z^2 == 3, E^(x - 1) == y, Log[z] == 0}, {x, y, z}, "finite",
  Hold[nst1D[Function[t, t^2 + E^(2 (t - 1)) - 2], -2, 2, 2000, {}, Function[t, {t, E^(t - 1), 1}]]]},
 {"P 3var cosh c=1", {Cosh[x] == y, y == z + 1, z == x^2/2 + 1}, {x, y, z}, "finite",
  Hold[nst1D[Function[t, Cosh[t] - t^2/2 - 2], -4, 4, 2000, {}, Function[t, {t, Cosh[t], Cosh[t] - 1}]]]},
 {"P 3var cosh c=0 (order 4)", {Cosh[x] == y, y == z + 1, z == x^2/2}, {x, y, z}, "finite", Hold[{{0, 1, 0}}], "mayDecline"},
 {"P 3var cosh c=-1", {Cosh[x] == y, y == z + 1, z == x^2/2 - 1}, {x, y, z}, "finite", Hold[{}]},
 {"P 3var sin chain (singular)", {Sin[x] == y, Sin[y] == z, Sin[z] == x}, {x, y, z}, "finite", Hold[{{0, 0, 0}}], "mayDecline"},
 {"P 3var log sphere", {x^2 + y^2 + z^2 == 1, x == y, E^z == 2 x + 1}, {x, y, z}, "finite",
  Hold[nst1D[Function[t, 2 t^2 + Log[2 t + 1]^2 - 1], -1/2 + 10^-6, 1, 4000, {},
             Function[t, {t, t, Log[2 t + 1]}]]]},
 {"P 3var tanh", {Tanh[x] == y/2, y == z, x + z == 1}, {x, y, z}, "finite",
  Hold[nst1D[Function[t, 2 Tanh[t] - 1 + t], -3, 3, 1000, {}, Function[t, {t, 2 Tanh[t], 2 Tanh[t]}]]]}},

(* Q. no real solutions *)
{{"Q no real: ExEy", {E^x + E^y == -1, x == y}, {x, y}, "finite", Hold[{}]},
 {"Q no real: Cosh", {Cosh[x] == 1/2, y == x^2}, {x, y}, "finite", Hold[{}]},
 {"Q no real: Sin 2", {Sin[x] == 2, y == x}, {x, y}, "finite", Hold[{}]},
 {"Q no real: circle -1", {x^2 + y^2 == -1, E^x == y}, {x, y}, "finite", Hold[{}]},
 {"Q no real: Ex", {E^x == -y^2 - 1, x == y}, {x, y}, "finite", Hold[{}]},
 {"Q no real: Gauss", {E^(x^2) == 1/2, y == 1}, {x, y}, "finite", Hold[{}]},
 {"Q no real: Log -1", {Log[x] == y, x == -1}, {x, y}, "finite", Hold[{}]},
 {"Q no real: Sin+Cos", {Sin[x] + Cos[x] == 2, y == x}, {x, y}, "finite", Hold[{}]}},

(* R. many real roots *)
{{"R Sin x/10", {Sin[x] == y, 10 y == x}, {x, y}, "finite",
  Hold[nst1D[Function[t, Sin[t] - t/10], -11, 11, 4000, {}, Function[t, {t, t/10}]]]},
 {"R Sin x/30", {Sin[x] == y, 30 y == x}, {x, y}, "finite",
  Hold[nst1D[Function[t, Sin[t] - t/30], -31, 31, 8000, {}, Function[t, {t, t/30}]]]}},

(* S. the issue's systems *)
{{"S issue: xEy", {x E^y == 1, x + y == 2}, {x, y}, "finite",
  Hold[nstPt[{{-W0[-E^-2], 2 + W0[-E^-2]}, {-Wm[-E^-2], 2 + Wm[-E^-2]}}]]},
 {"S issue: Gauss pair", {2 x E^x^2 == 7 y^2, 3 y E^y^2 == 7 x y}, {x, y}, "finite",
  (* y == 0 gives x == 0; else x = 3 E^(y^2)/7 and 2 x E^(x^2) == 7 y^2 *)
  Hold[Join[{{0, 0}}, nst1D[Function[t, 2 (3 E^(t^2)/7) E^((3 E^(t^2)/7)^2) - 7 t^2], -3, 3, 6000, {},
                            Function[t, {3 E^(t^2)/7, t}]]]]},
 {"S issue: Sin circle", {Sin[x] == y, x^2 + y^2 == 1}, {x, y}, "finite",
  Hold[nst1D[Function[t, t^2 + Sin[t]^2 - 1], -2, 2, 400, {}, Function[t, {t, Sin[t]}]]]}},

(* T. infinitely many real solutions *)
{{"T inf: Sin 0", {Sin[x] == 0, y == 1}, {x, y}, "infinite", Null},
 {"T inf: Tan x", {Tan[x] == y, y == x}, {x, y}, "infinite", Null},
 {"T inf: Sin 1/2", {Sin[x] == y, y == 1/2}, {x, y}, "infinite", Null},
 {"T inf: 3var chain", {x + y + z == 0, E^x == y + 2, Sin[z] == y/2}, {x, y, z}, "infinite", Null},
 {"T inf: 3var sin", {Sin[x] + y == 1, y + z == 2, x z == 1}, {x, y, z}, "infinite", Null},
 {"T inf: Sin^2", {Sin[x]^2 + y^2 == 1, y == 0}, {x, y}, "infinite", Null},
 {"T inf: Exp Sin", {E^x Sin[y] == 0, x == y^2}, {x, y}, "infinite", Null},
 {"T inf: Sin sum", {Sin[x] + Sin[y] == 0, x - y == 1}, {x, y}, "infinite", Null},
 {"T inf: Cos product", {Cos[x] Cos[y] == 1, x == y}, {x, y}, "infinite", Null}},

(* U. the univariate equations, through the same path *)
Table[{"U xEx c=" <> ToString[c, InputForm], {x E^x == c}, {x}, "finite",
       With[{c = c}, Hold[Which[N[c] >= 0, nstPt[{{W0[c]}}],
                                N[c] > -1/E, nstPt[{{W0[c]}, {Wm[c]}}], True, {}]]]},
      {c, {1, -1/4, -1}}],
{{"U Sin x/3", {Sin[x] == x/3}, {x}, "finite",
  Hold[nst1D[Function[t, Sin[t] - t/3], -4, 4, 1000, {}, Function[t, {t}]]]},
 {"U Cos x", {Cos[x] == x}, {x}, "finite",
  Hold[nst1D[Function[t, Cos[t] - t], -2, 2, 1000, {}, Function[t, {t}]]]},
 {"U Exp quad", {E^x == 3 x^2}, {x}, "finite",
  Hold[nst1D[Function[t, E^t - 3 t^2], -2, 5, 1000, {}, Function[t, {t}]]]}}
];
