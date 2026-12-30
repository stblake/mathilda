(* grvalidate.m -- the parameter-point validator of the definite G&R table
   records (src/internal/GRTables/Def*.m).

   Usage (one process; tools/gr/grvalidate.py shards it with a wall-time and
   RSS cap per child):
     ./Mathilda -file tools/gr/grvalidate.m                 every record
   or, from a driver script, set any of these before Get["tools/gr/grvalidate.m"]:
     gvIds = {"GR3.462.12b", ...};     only these records (default All)
     gvShard = k; gvShards = n;        records whose index is k mod n
     gvFiles = {"DefHalfLine.m"};      only these table files

   WHY.  The table (src/internal/GRTable.m) serves a symbolic query whenever
   the call's assumptions do not refute the book's conditions, and its
   run-time numeric self-check (defCheck) can only run when the query has no
   free symbol.  A condition the book (or its transcription) states wrongly is
   then served as a confident wrong value: G&R 3.462.12b,
   Int_0^oo (a x - b)^m E^(-p x) dx, carried Abs[Arg[b/a]] < Pi where the path
   must avoid the zero of a x - b, i.e. Abs[Arg[-b/a]] < Pi, and
   Integrate[E^-x/(x + a), {x, 0, Infinity}, Assumptions -> a < 0] returned
   E^a Gamma[0, a] for a divergent integral.  tools/gr/condaudit.m samples
   admissible points too, but it counts a quadrature that does not converge
   as no verdict, and a divergent integral never converges: that record
   passed it.

   WHAT.  For every definite record with parameters:
     ADMISSIBLE points, where every condition evaluates to True: generic real
       points from a fixed grid, complex points when the conditions allow
       them, and points NEAR THE BOUNDARY of the condition set (each found by
       bisecting one parameter between an admissible and a violating grid
       value).  At each, the record's value must be finite and agree with
       NIntegrate (machine precision first; a disagreement or a quadrature
       message is re-run at WorkingPrecision -> 30, split at the integrand's
       interior singular points).  A quadrature that does not converge is
       tested for DIVERGENCE: a non-integrable singularity (the local power
       |f| ~ |x - s|^-alpha with alpha >= 1 at an end or an interior zero of a
       denominator, or no decay at infinity).  A real integrand on a real
       interval at real parameters must also have a real value.
     VIOLATING points, where some condition is False (the same grid, and the
       outer side of every boundary pair): the integral should diverge or
       differ there.  A violating point where it agrees means the condition
       is stronger than necessary -- reported, never a failure (the table
       then declines a query it could answer, which is sound).

   With gvFix = True, a WRONG record is also re-validated under candidate
   corrections (see AUTOMATIC CORRECTION below), printing an @@F line.

   One line per record:
     @@V  id  verdict  adm  agree  disagree  diverges  complexval  vnf  inconc
          viol  viol-expected  viol-agrees  first-problem
   verdict: WRONG (a disagreement, a divergence or a complex value at an
   admissible point), OK (at least one agreement and nothing wrong), UNCHECKED
   (no admissible point decided), NOPOINT (no admissible point found).

   Ground truth is NIntegrate, never an external system. *)

If[!ValueQ[gvIds], gvIds = All];
If[!ValueQ[gvShard], gvShard = 0];
If[!ValueQ[gvShards], gvShards = 1];
If[!ValueQ[gvFiles], gvFiles = {"DefHalfLine.m", "DefWholeLine.m", "DefUnit.m", "DefTrig.m", "DefOther.m"}];
If[!ValueQ[gvDir], gvDir = FileNameJoin[{Directory[], "src", "internal", "GRTables"}]];

gvReal = {1/7, 1/3, 3/5, 5/6, 1, 7/5, 2, 9/4, 3, 4, 11/2, 0, -1/4, -2/3, -1, -3/2, -7/3, -3};
gvCplx = {1/2 + I/3, 3/4 - I/2, -1/3 + 2 I/3, 2 I/5, 5/4 + I, -1 - I/4};
gvSeed[id_String] := Mod[Total[ToCharacterCode[id] Range[StringLength[id]]], 2^31];

(* ------------------------------------------------------------ records *)

gvRecs = {};
gvCount = 0;
gvWant[id_String] := (gvCount++; If[gvIds === All, Mod[gvCount, gvShards] === gvShard, MemberQ[gvIds, id]]);
GRTable`Private`add[key_, id_String, f_, x_, lim_, v_Hold, ps_List, conds_Hold] :=
  If[lim =!= None && ps =!= {} && gvWant[id],
    AppendTo[gvRecs, {id, f, x, lim, v, ps, conds}]];

(* ---------------------------------------------------------- conditions *)

(* True when every condition holds at pt, False when one fails, else Undecided *)
gvCondAt[conds_Hold, pt_] := Module[{cs = Quiet[ReleaseHold[conds /. pt]], r, und = False},
  If[Head[cs] =!= List, Return[Undecided]];
  Do[r = Quiet[TimeConstrained[Refine[c], 2, c]];
     If[r === False, Return[False, Module]];
     If[r =!= True, und = True],
     {c, cs}];
  If[und, Undecided, True]];

(* ------------------------------------------------------------- numerics *)

(* 30 digits; the extra-precision budget is raised so that a value such as
   (1 - Erf[64]) E^4096 (G&R 6.282.1 near its edge) is not read as 0 *)
gvN[e_] := Quiet[TimeConstrained[MemoryConstrained[
  Block[{$MaxExtraPrecision = 2000}, N[e, 30]], 10^9, $Failed], 4, $Failed]];
gvFinite[z_] := NumberQ[z] && Abs[z] < 10^200;
gvClose[a_, b_] := Abs[a - b] <= 10^-5 Max[1, Abs[b]];

(* the real zeros inside (lo, hi) of the bases of the integrand's negative
   and fractional powers: where it can be singular *)
gvSingular[f_, x_, lo_, hi_] := Module[{bs, rs = {}, l = N[lo], h = N[hi]},
  bs = Cases[{f}, Power[B_, e_] /; !FreeQ[B, x] && FreeQ[e, x] && !TrueQ[IntegerQ[e] && e > 0] :> B,
             {0, Infinity}];
  bs = Join[bs, Cases[{f}, Log[B_] /; !FreeQ[B, x] :> B, {0, Infinity}]];
  bs = DeleteDuplicates[Select[bs, !MatchQ[#, x] &]];
  Do[If[PolynomialQ[b, x] && Exponent[b, x] <= 8,
       rs = Join[rs, Quiet[Cases[x /. NSolve[b == 0, x], z_?NumberQ /; Abs[Im[z]] < 10^-9 :> Re[z]]]]],
     {b, bs}];
  rs = Select[rs, NumberQ[#] && l < # < h &];
  Union[rs, SameTest -> (Abs[#1 - #2] < 10^-8 &)]];

(* NIntegrate with its messages over consecutive pieces of spec = {lo, s1,
   ..., hi}: {status, value}, status "ok" | "msg" | "fail" *)
gvQuad1[f_, x_, spec_List, tmax_, opts___] := Module[{v = $Failed, msg = True},
  Quiet[TimeConstrained[MemoryConstrained[
      msg = Check[v = Sum[With[{l = spec[[i]], h = spec[[i + 1]]}, NIntegrate[f, {x, l, h}, opts]],
                          {i, Length[spec] - 1}]; False, True], 2 10^9, Null], tmax, Null]];
  Which[!NumberQ[v], {"fail", $Failed}, msg, {"msg", v}, True, {"ok", v}]];

(* the integral at a point, cheapest first: {status, value}.  Machine
   precision (8 s); when that is unsure or disagrees with target, 30 digits
   split at the singular points (8 s) *)
gvQuad[f_, x_, lo_, hi_, target_] := Module[{r1, r2, sp},
  r1 = gvQuad1[f, x, {lo, hi}, 8];
  If[r1[[1]] === "ok" && (target === None || gvClose[r1[[2]], target]), Return[r1]];
  sp = gvSingular[f, x, lo, hi];
  r2 = gvQuad1[f, x, Join[{lo}, sp, {hi}], 8, WorkingPrecision -> 30];
  Which[
    r2[[1]] === "ok", r2,
    r1[[1]] === "ok" && r2[[1]] === "msg" && gvClose[r1[[2]], r2[[2]]], r1,
    r1[[1]] === "ok" && r2[[1]] === "fail", {"msg", r1[[2]]},
    True, {"fail", If[NumberQ[r2[[2]]], r2[[2]], r1[[2]]]}]];

(* the local behaviour of |f| near a point, |f| ~ d^-alpha Log[1/d]^k:
   {alpha, k} fitted through three distances d (exactly: three equations in
   alpha, k and the constant), or $Failed when |f| is not finite and nonzero
   there.  The Log term matters near the edge of a condition: x^(nu - 2)
   Log[x] at nu = 383/384 (G&R 4.257.1) has a two-point exponent of 0.94 at
   x ~ 10^5 although it converges; the fit gives alpha = 1.0026. *)
gvFit[gs_List, ds_List] := Module[{y, u, w, a11, a12, a21, a22, b1, b2, det},
  If[!(VectorQ[gs, NumberQ] && And @@ (# > 0 & /@ gs)), Return[$Failed]];
  y = Log[gs]; u = Log[1/ds]; w = Log[u];
  a11 = u[[1]] - u[[2]]; a12 = w[[1]] - w[[2]]; b1 = y[[1]] - y[[2]];
  a21 = u[[2]] - u[[3]]; a22 = w[[2]] - w[[3]]; b2 = y[[2]] - y[[3]];
  det = a11 a22 - a12 a21;
  N[{(b1 a22 - a12 b2)/det, (a11 b2 - a21 b1)/det}]];
gvLocal[f_, x_, s_, side_] := With[{ds = {10^-4, 10^-7, 10^-10}},
  gvFit[Abs[gvN[f /. x -> s + side #]] & /@ ds, ds]];

(* the integral of d^-alpha Log[1/d]^k at d -> 0 diverges when alpha > 1, or
   alpha == 1 and k >= -1; the two-point noise is kept off the edge *)
gvNonIntegrable[{al_, k_}] := al > 1 + 10^-3 || (Abs[al - 1] <= 10^-3 && k > -1.5);
gvNonIntegrable[_] := False;

(* the growth exponent k of the phase of f's oscillating factors at
   e Infinity (Sin[a x^2] -> 2, BesselJ[n, a x] -> 1); 1 when none is found *)
gvPhaseK[f_, x_, e_] := Module[{us, ks},
  us = Join[Cases[{f}, (Sin | Cos | Tan | Sec | Csc | Cot)[u_] /; !FreeQ[u, x] :> u, {0, Infinity}],
            Cases[{f}, (BesselJ | BesselY | StruveH | AiryAi | AiryBi)[___, u_] /; !FreeQ[u, x] :> u,
                  {0, Infinity}],
            Cases[{f}, Power[E, u_] /; !FreeQ[u, x] && !FreeQ[u, Complex] :> Im[u], {0, Infinity}]];
  ks = (Function[u, Module[{a1 = Abs[gvN[u /. x -> e 10^3]], a2 = Abs[gvN[u /. x -> e 10^7]]},
          If[NumberQ[a1] && NumberQ[a2] && a1 > 0 && a2 > 0, Log[a2/a1]/Log[10^4], 1]]] /@ us);
  If[ks === {}, 1, Max[ks]]];

(* True when the integral provably diverges at an end or an interior
   singular point (by the local power of |f|), else False *)
gvDiverges[f_, x_, lo_, hi_] := Module[{pts, al, smp, m1, m2, osc},
  pts = Join[If[NumberQ[N[lo]], {{lo, 1}}, {}], If[NumberQ[N[hi]], {{hi, -1}}, {}],
             Flatten[{{#, 1}, {#, -1}} & /@ gvSingular[f, x, lo, hi], 1]];
  Do[If[gvNonIntegrable[gvLocal[f, x, p[[1]], p[[2]]]], Return[True, Module]], {p, pts}];
  (* an infinite end: no decay, or growth, of the amplitude *)
  (* eleven irregularly spaced samples near R, so an oscillation of any
     frequency shows as a sign (or phase) change; the amplitude is their
     maximum.  A non-oscillating |f| ~ x^-alpha diverges for alpha <= 1.  An
     oscillating one with phase ~ x^k (k from the arguments of its
     oscillating factors, gvPhaseK) converges conditionally exactly when
     alpha > 1 - k: Sin[a x] x^(1 - nu) diverges for nu < 1 (G&R 3.769.3 at
     nu = 1/7), the chirp Sin[a^2 x^2] x^(2 nu - 2) converges for nu < 3/2
     (3.856.1).  The margin 1/20 keeps the noisy amplitude of a few samples
     near the edge from deciding. *)
  Do[smp[R_] := Table[gvN[f /. x -> e R (1 + k/97 + k^2/1013)], {k, 0, 10}];
     m1 = smp[10^3]; m2 = smp[10^7];
     If[!(VectorQ[m1, NumberQ] && VectorQ[m2, NumberQ]), Continue[]];
     osc = Or @@ (If[And @@ (Abs[Im[#]] < 10^-20 Abs[#] & /@ #),
                     Length[Union[Sign[Re[#]]]] > 1,
                     Max[Arg[#]] - Min[Arg[#]] > 1] & /@ {m1, m2});
     m1 = Max[Abs[m1]]; m2 = Max[Abs[m2]];
     If[m2 > 10^50, Return[True, Module]];
     If[m1 == 0 || m2 == 0, Continue[]];
     If[osc,
       al = Log[m1/m2]/Log[10^4];
       If[al < 1 - gvPhaseK[f, x, e] - 1/20, Return[True, Module]],
       (* not oscillating: the fitted power and log at R = 10^3, 10^5, 10^7
          as functions of d = 1/R; x = 1/d turns the end into d -> 0 with
          the extra factor d^-2, so the local exponent there is alpha + 2 *)
       With[{fit = gvFit[Abs[gvN[f /. x -> e #]] & /@ {10^3, 10^5, 10^7}, 1/{10^3, 10^5, 10^7}]},
         If[fit =!= $Failed && gvNonIntegrable[{fit[[1]] + 2, fit[[2]]}], Return[True, Module]]]],
     {e, Join[If[hi === Infinity, {1}, {}], If[lo === -Infinity, {-1}, {}]]}];
  False];

(* a real integrand on a real interval: real at interior sample points *)
gvRealIntegrand[f_, x_, lo_, hi_] := Module[{l = N[lo], h = N[hi], xs, vs},
  If[!(Im[l] == 0 && Im[h] == 0) && !(lo === -Infinity || hi === Infinity) , Return[False]];
  xs = Which[
    lo === -Infinity && hi === Infinity, {-7.3, -2.1, -0.37, 0.41, 1.9, 6.7},
    hi === Infinity, l + {0.013, 0.37, 1.3, 4.1, 17.},
    lo === -Infinity, h - {0.013, 0.37, 1.3, 4.1, 17.},
    True, l + (h - l) {0.013, 0.21, 0.5, 0.77, 0.987}];
  vs = gvN[f /. x -> #] & /@ xs;
  VectorQ[vs, NumberQ] && And @@ (Abs[Im[#]] <= 10^-25 Max[1, Abs[#]] & /@ vs)];

(* ------------------------------------------------------------- points *)

gvPoint[pt_, rec_] := Module[{id, f, x, lim, v, ps, conds, fq, lo, hi, vv, q, realQ},
  {id, f, x, lim, v, ps, conds} = rec;
  fq = f /. pt; lo = lim[[1]] /. pt; hi = lim[[2]] /. pt;
  vv = gvN[ReleaseHold[v /. pt]];
  If[!gvFinite[vv],
    Return[If[gvDiverges[fq, x, lo, hi], "DIVERGES-VNF", "VNF"]]];
  q = gvQuad1[fq, x, {lo, hi}, 8];
  If[q[[1]] === "ok" && gvClose[q[[2]], vv], Return["AGREE"]];
  realQ = (And @@ (Im[#] == 0 & /@ pt[[All, 2]])) && gvRealIntegrand[fq, x, lo, hi];
  If[realQ && Abs[Im[vv]] > 10^-6 Max[1, Abs[vv]], Return[{"COMPLEXVAL", vv}]];
  If[gvDiverges[fq, x, lo, hi], Return[{"DIVERGES", vv}]];
  q = gvQuad[fq, x, lo, hi, vv];
  Which[
    q[[1]] === "ok" && gvClose[q[[2]], vv], "AGREE",
    q[[1]] === "ok" && gvCancels[fq, x, lo, hi, Max[1, Abs[vv], Abs[q[[2]]]]], "INCONC",
    q[[1]] === "ok", {"DISAGREE", vv, q[[2]]},
    q[[1]] === "msg" && gvClose[q[[2]], vv], "AGREE",
    True, "INCONC"]];

(* a quadrature is no verdict when the integrand is 10^8 times larger than
   the integral somewhere: the answer is a cancellation the quadrature cannot
   resolve (G&R 4.141.4, x^2 Sin[x] Sinh[x] E^(-beta x^2) at beta = 1/448,
   peaks near E^112) *)
gvCancels[f_, x_, lo_, hi_, scale_] := Module[{xs, l = N[lo], h = N[hi]},
  xs = Which[
    lo === -Infinity && hi === Infinity, Join[-#, #] &[2^Range[-6, 10]],
    hi === Infinity && NumberQ[l], l + 2^Range[-6, 10],
    lo === -Infinity && NumberQ[h], h - 2^Range[-6, 10],
    NumberQ[l] && NumberQ[h], l + (h - l) Range[1, 63, 2]/64,
    True, Return[False]];
  AnyTrue[Abs[gvN[f /. x -> #]] & /@ xs, NumberQ[#] && # > 10^8 scale &]];

(* at a violating point: does the integral diverge, or differ from the
   value?  Machine precision only: a verdict here is never a failure *)
gvViol[pt_, rec_] := Module[{id, f, x, lim, v, ps, conds, fq, lo, hi, vv, q},
  {id, f, x, lim, v, ps, conds} = rec;
  fq = f /. pt; lo = lim[[1]] /. pt; hi = lim[[2]] /. pt;
  vv = gvN[ReleaseHold[v /. pt]];
  If[!gvFinite[vv], Return["EXPECTED"]];
  If[gvDiverges[fq, x, lo, hi], Return["EXPECTED"]];
  q = gvQuad1[fq, x, {lo, hi}, 8];
  Which[
    q[[1]] === "ok" && gvClose[q[[2]], vv], "AGREES",
    q[[1]] === "ok", "EXPECTED",
    True, "INCONC"]];

(* bisect parameter p between an admissible value a and a violating value b:
   {admissible point, violating point} near the boundary, or $Failed *)
gvBisect[conds_, pt_, p_, a0_, b0_] := Module[{a = a0, b = b0, m, c},
  Do[m = (a + b)/2;
     c = gvCondAt[conds, ReplacePart[pt, Position[pt[[All, 1]], p][[1, 1]] -> (p -> m)]];
     Which[c === True, a = m, c === False, b = m, True, Break[]],
     {6}];
  {ReplacePart[pt, Position[pt[[All, 1]], p][[1, 1]] -> (p -> a)],
   ReplacePart[pt, Position[pt[[All, 1]], p][[1, 1]] -> (p -> b)]}];

gvBoundary[conds_, pt_, ps_] := Module[{out = {}, p0, cand, viol},
  Do[p0 = p /. pt;
     If[!(Im[p0] == 0), Continue[]];
     (* the nearest grid value on either side that violates *)
     Do[cand = SortBy[Select[gvReal, dir (# - p0) > 0 &], Abs[# - p0] &];
        viol = SelectFirst[cand,
          gvCondAt[conds, ReplacePart[pt, Position[pt[[All, 1]], p][[1, 1]] -> (p -> #)]] === False &,
          None];
        If[viol =!= None, AppendTo[out, gvBisect[conds, pt, p, p0, viol]]],
        {dir, {1, -1}}],
     {p, ps}];
  out];

(* the verdict of one record:
   {verdict, adm, agree, disagree, diverges, complexval, vnf, inconc, viol,
    viol-expected, viol-agrees, first-problem, failing points} *)
gvEval[rec_, nadm_ : 3, ncadm_ : 2] := Module[{id, f, x, lim, v, ps, conds, adm = {}, cadm = {}, viol = {}, pt, c, tries,
    bnd = {}, res, vres, cnt, first = "", verdict, bad},
  {id, f, x, lim, v, ps, conds} = rec;
  SeedRandom[gvSeed[id]];
  tries = 0;
  While[(Length[adm] < nadm || Length[viol] < 1) && tries < 400,
    tries++;
    pt = Thread[ps -> RandomChoice[gvReal, Length[ps]]];
    If[MemberQ[adm, pt] || MemberQ[viol, pt], Continue[]];
    c = gvCondAt[conds, pt];
    Which[c === True && Length[adm] < nadm, AppendTo[adm, pt],
          c === False && Length[viol] < 1, AppendTo[viol, pt]]];
  tries = 0;
  While[Length[cadm] < ncadm && tries < 150,
    tries++;
    pt = Thread[ps -> RandomChoice[Join[gvReal, gvCplx, gvCplx], Length[ps]]];
    If[FreeQ[pt, Complex] || MemberQ[cadm, pt], Continue[]];
    If[gvCondAt[conds, pt] === True, AppendTo[cadm, pt]]];
  Do[bnd = Join[bnd, gvBoundary[conds, p, ps]], {p, Take[adm, UpTo[2]]}];
  bnd = Take[DeleteDuplicates[bnd], UpTo[3]];
  If[adm === {} && cadm === {}, Return[{"NOPOINT", 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, "", {}}]];
  res = {#, gvPoint[#, rec]} & /@ Join[adm, cadm, bnd[[All, 1]]];
  vres = gvViol[#, rec] & /@ Join[viol, bnd[[All, 2]]];
  cnt[k_] := Count[res[[All, 2]], k | {k, ___}];
  bad = Select[res, MatchQ[#[[2]], {"DISAGREE" | "DIVERGES" | "COMPLEXVAL", ___} | "DIVERGES-VNF"] &];
  If[bad =!= {}, first = ToString[bad[[1]], InputForm]];
  verdict = Which[first =!= "", "WRONG", cnt["AGREE"] > 0, "OK", True, "UNCHECKED"];
  {verdict, Length[res], cnt["AGREE"], cnt["DISAGREE"], cnt["DIVERGES"] + cnt["DIVERGES-VNF"],
   cnt["COMPLEXVAL"], cnt["VNF"], cnt["INCONC"], Length[vres], Count[vres, "EXPECTED"],
   Count[vres, "AGREES"], first, bad[[All, 1]]}];

gvRecord[rec_] := Module[{r = gvEval[rec]},
  Print["@@V\t", rec[[1]], "\t", StringRiffle[ToString /@ r[[1 ;; 11]], "\t"], "\t", r[[12]]];
  r];

(* AUTOMATIC CORRECTION (gvFix = True).  A WRONG record is re-validated with
   extra conditions, the smallest set first, each a restriction to where the
   formula has been verified, never a guess at a wider domain:
     - the parameters real, when a failing point had a complex one (a formula
       with Abs[b], Sqrt[..] of a parameter or a growing E^(-beta z^k) is
       often stated for real parameters and printed with Re[..] > 0);
     - a parameter nonzero, when it was 0 at a failing point (Abs[Arg[0]]
       is 0, so Abs[Arg[gamma]] < Pi admits gamma = 0);
     - both;
     - one parameter positive, then all of them positive and real.
   The first set under which the record has an agreement and no failure, on
   twice the usual sample of admissible points, is the correction, printed  @@F  id  condition  (plain parameter names, for
   tools/gr/build_table.py --cond-fix); with none,  @@F  id  NONE. *)
gvPlain[e_] := ToString[e /. s_Symbol /; Context[s] === "GRTable`R`" :> Symbol["Global`" <> SymbolName[s]],
                        InputForm];
gvWithConds[rec_, extra_List] := ReplacePart[rec, 7 -> With[{c = ReleaseHold[rec[[7]]]}, Hold[Evaluate[Join[c, extra]]]]];
gvFixOne[rec_] := Module[{r = gvEval[rec], ps = rec[[6]], bad, cplx, zero, cands, fix = None, rr},
  Print["@@V\t", rec[[1]], "\t", StringRiffle[ToString /@ r[[1 ;; 11]], "\t"], "\t", r[[12]]];
  If[r[[1]] =!= "WRONG", Return[]];
  bad = r[[13]];
  cplx = Select[ps, Function[p, AnyTrue[bad, !(Im[p /. #] == 0) &]]];
  zero = Select[ps, Function[p, AnyTrue[bad, (p /. #) === 0 &]]];
  cands = DeleteCases[DeleteDuplicates[Join[
    {If[cplx =!= {}, Element[#, Reals] & /@ ps, {}],
     If[zero =!= {}, (# != 0) & /@ zero, {}],
     If[cplx =!= {} && zero =!= {}, Join[Element[#, Reals] & /@ ps, (# != 0) & /@ zero], {}]},
    {# > 0} & /@ ps,
    {Join[Element[#, Reals] & /@ ps, (# > 0) & /@ ps]}]], {}];
  (* a correction is accepted on twice the sample *)
  Do[rr = gvEval[gvWithConds[rec, cand], 6, 4];
     If[rr[[1]] === "OK", fix = cand; Break[]],
     {cand, cands}];
  Print["@@F\t", rec[[1]], "\t", If[fix === None, "NONE", StringRiffle[gvPlain /@ fix, " && "]]]];

(* ---------------------------------------------------------------- run *)

Scan[Get[FileNameJoin[{gvDir, #}]] &, gvFiles];
(* each record under a time cap of its own: a record that runs out prints
   a TIMEOUT line, and the rest of the shard goes on *)
If[!ValueQ[gvFix], gvFix = False];
If[!ValueQ[gvRecTime], gvRecTime = 100];
Scan[Function[r, If[TimeConstrained[Quiet[If[gvFix, gvFixOne[r], gvRecord[r]]]; True,
                                    If[gvFix, 900, gvRecTime], False] =!= True,
                    Print["@@V\t", r[[1]], "\tTIMEOUT\t0\t0\t0\t0\t0\t0\t0\t0\t0\t0\t"]]],
     gvRecs];
Print["@@DONE\t", Length[gvRecs]];
