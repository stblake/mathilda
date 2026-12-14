(* RSolve.m -- RSolve and RSolveValue (see src/calculus/rsolve.c for the plan).

   Loaded on the first call of RSolve or RSolveValue.  Entry point:

     RSolve`Main[eqns, funcs, n, {opts}, valueQ]

   returns the reference's result form or $Failed (the call then stays
   unevaluated).

   NORMALISATION.  Equations are flattened (lists, And), a chained Equal
   a == b == c is split into a == b, b == c, True is dropped and False makes
   the system inconsistent ({}).  An equation is an initial condition when
   every occurrence of an unknown function has an argument free of n, and a
   recurrence when every argument is n + k with k an integer; anything else
   (a[2 n], a[n^2], a[q n]) declines.

   METHODS (linear first).
     order 1, linear          a(n) = P(n) (C1 + Sum_{k=j0-1}^{n-1} q(k)/P(k+1)),
                              P(n) = Prod_{j=j0}^{n-1} p(j), j0 = 1 or past the
                              last positive integer zero / pole of p
     constant coefficients    characteristic roots with multiplicity; right
                              sides Sum poly(n) b^n (trig through exponentials)
                              by undetermined coefficients n^m Q(n) b^n, any
                              other right side by convolution with the
                              fundamental solution (closed forms only)
     two terms                a(n + d) = p(n) a(n): Gamma functions of (n + a)/d
                              times the d-th roots of unity to the n
     polynomial coefficients  Hyper (Sum`HyperSolutions); reduction of order
                              at order 2 (d'Alembertian solutions); a
                              hypergeometric right side by annihilation
     systems                  constant coefficients: roots of the operator
                              determinant, coefficients by linear algebra,
                              constants = initial values
     nonlinear order 1        c a^k (logarithm); Chebyshev T_k(a); Mobius maps

   SUMS.  Sums are taken term by term (rsSum), with the truncated exponential
   series as incomplete Gamma; a term with no closed form is kept as an inert
   Sum over K[1], as the reference does, and residuals containing such sums
   are verified after rewriting every bound to n - 1 (sumNormalise).

   VERIFICATION.  Each candidate is substituted back: every recurrence
   residual must be zero (Together, the integer-exponent power rules, then
   PossibleZeroQ, last Simplify for integer n and real constants) and also at
   n = 0..5 wherever finite, and every initial condition must hold.  A
   candidate that fails is never returned. *)

RSolve`savedContextPath = $ContextPath;
$ContextPath = {"System`"};
Begin["RSolve`Private`"];

(* ------------------------------------------------------------ helpers *)

(* every decline goes through fail[site]; RSolve`$Debug = True prints the site *)
fail[site_] := (If[TrueQ[RSolve`$Debug], Print["RSolve: declined at ", site]]; Throw[$Failed, rsTag]);

terms[e_] := If[Head[e] === Plus, List @@ e, {e}];

(* TrigToExp with E^(I Pi x) written (-1)^x (an identity for every x):
   Cos[Pi n] is (E^(I n Pi) + E^(-I n Pi))/2, which Sum and the
   undetermined coefficients see as two complex bases *)
trigToExp[e_] := TrigToExp[e] /. Power[E, x_] /; FreeQ[Expand[x/(I Pi)], I | Pi | E] && !FreeQ[x, Pi] :>
  (-1)^Expand[x/(I Pi)];
factors[e_] := If[Head[e] === Times, List @@ e, {e}];

(* Power rules that hold for every integer n (the recurrence's domain):
   (b^a)^e -> b^(a e) (an integer power of exp(a Log b) is exp(e a Log b), any
   a: (E^I)^n is E^(I n)), (b^e)^k -> b^(e k) for an integer k, and
   (x y)^e -> x^e y^e, for an exponent e that takes integer values (an integer
   linear form in n). *)
intValuedQ[e_, n_] := PolynomialQ[e, n] && Exponent[e, n] <= 1 &&
  IntegerQ[Coefficient[e, n, 1]] && IntegerQ[Coefficient[e, n, 0]] && !FreeQ[e, n];
intPow[e_, n_] := e //. {Power[Power[b_, k_], x_] /; intValuedQ[x, n] :> Power[b, Expand[k x]],
    Power[Power[b_, x_], k_Integer] /; intValuedQ[x, n] :> Power[b, Expand[k x]],
    Power[Times[u_, v__], x_] /; intValuedQ[x, n] && !NumericQ[Times[u, v]] :> Power[u, x] Power[Times[v], x]};

(* Gamma-family terms reduced against each other: Factorial, Pochhammer and
   Binomial are written with Gamma, and in each class of Gamma arguments
   differing by integers every Gamma[b + d] (d a positive integer) becomes
   Gamma[b] (b)(b + 1)...(b + d - 1), b the class's least member; Together then
   cancels.  Turns the term ratio of a hypergeometric term into a rational
   function (FunctionExpand leaves Gamma[2 + k]/Gamma[3 + k]). *)
gammaReduce[e0_] := Module[{e, args, reps = {}, done = {}},
  e = e0 /. {Factorial[x_] :> Gamma[x + 1], Pochhammer[a_, b_] :> Gamma[a + b]/Gamma[a],
      Binomial[a_, b_] :> Gamma[a + 1]/(Gamma[b + 1] Gamma[a - b + 1])};
  args = Union[Cases[e, Gamma[x_] :> x, {0, Infinity}]];
  Do[If[!MemberQ[done, u],
      Module[{cls = Select[args, IntegerQ[Expand[# - u]] &], b},
        b = First[SortBy[cls, Expand[# - u] &]];
        done = Join[done, cls];
        Do[With[{d = Expand[v - b]},
            If[d > 0, AppendTo[reps, Gamma[v] -> Gamma[b] Product[b + i, {i, 0, d - 1}]]]],
          {v, cls}]]],
    {u, args}];
  Together[e /. reps]];

(* the term ratio t(k + 1)/t(k), as a rational function where t is
   hypergeometric *)
hratio[t_, k_] := Together[intPow[gammaReduce[intPow[(t /. k -> k + 1)/t, k]], k]];

(* exact zero test of a residual *)
zeroQ[e0_] := Module[{t, e = e0, sums},
  If[!FreeQ[e, Inactive[Sum]],
    e = sumNormalise[e, $n];
    sums = Union[Cases[e, Inactive[Sum][__], {0, Infinity}]];
    e = e /. Thread[sums -> Table[Unique["rsS"], {Length[sums]}]]];
  (* a large residual (radical bases to the power n) goes to PossibleZeroQ
     first: Together on it costs seconds *)
  If[LeafCount[e] > 300 && TrueQ[Quiet[PossibleZeroQ[e]]], Return[True, Module]];
  t = Quiet[Together[e]];
  If[t === 0, Return[True, Module]];
  t = Quiet[Together[intPow[e, $n]]];
  If[t === 0, Return[True, Module]];
  t = Quiet[Together[FunctionExpand[e]]];
  If[t === 0, Return[True, Module]];
  If[TrueQ[Quiet[PossibleZeroQ[e]]], Return[True, Module]];
  (* last: zero for integer n and real constants.  For a residual linear in
     the constants that is zero for every constant; for a nonlinear map's
     family (Sqrt[E^(2^-n C)] = E^(2^(-n-1) C)) it is the family over the
     reals, the reference's answer too. *)
  t = Cases[e, $cname[_], {0, Infinity}] // Union;
  TrueQ[Quiet[TimeConstrained[
    Simplify[e, Element[$n, Integers] && And @@ (Element[#, Reals] & /@ t)], 5, e]] === 0]];

(* The equations as a flat list of Equal[lhs, rhs] pairs; False -> $False. *)
flattenEqns[e_] := Module[{l, out = {}},
  l = Flatten[{e /. And -> List}];
  Do[Which[
      q === True, Null,
      q === False, Return[$False, Module],
      Head[q] === Equal && Length[q] >= 2,
        Do[AppendTo[out, Equal[q[[i]], q[[i + 1]]]], {i, Length[q] - 1}],
      True, Return[$Failed, Module]],
    {q, l}];
  out];

(* the integer shift k of an argument n + k, or $Failed *)
shiftOf[arg_, n_] := Module[{k = Expand[arg - n]}, If[IntegerQ[k], k, $Failed]];

(* occurrences of the unknown heads hs in e *)
occurrences[e_, hs_] := Cases[e, (h_)[_] /; MemberQ[hs, h], {0, Infinity}, Heads -> False];

(* roots of the polynomial chi in x as {{r, m}, ...} in the reference's order,
   or $Failed. *)
charRoots[chi0_, x_] := Module[{chi = Expand[chi0], d, cl, c, r, w, fl, out = {}, sols},
  d = Exponent[chi, x];
  If[d < 1, Return[{}, Module]];
  cl = CoefficientList[chi, x];
  (* binomial c_d x^d + c_0: the principal root times the d-th roots of unity *)
  If[d >= 2 && cl[[1]] =!= 0 && And @@ (# === 0 & /@ cl[[2 ;; d]]),
    c = -cl[[1]]/cl[[d + 1]];
    r = rootPrincipal[c, d];
    If[r =!= $Failed,
      Return[Table[{tidyRoot[r Exp[2 Pi I k/d]], 1}, {k, 0, d - 1}], Module]]];
  fl = FactorList[chi];
  Do[Module[{f = pr[[1]], m = pr[[2]], df},
      df = Exponent[f, x];
      Which[
        df < 1, Null,
        df <= 2 || Complement[Variables[f], {x}] =!= {},
          sols = Quiet[x /. Solve[f == 0, x]];
          sols = If[NumericQ[#], Expand[#], #] & /@ sols;
          If[!ListQ[sols] || Length[sols] != df || !FreeQ[sols, Solve | Root | x],
            fail["charRoots/1"]];
          (* Solve gives each root once per multiplicity of the factor *)
          Do[AppendTo[out, {s, m}], {s, DeleteDuplicates[sols]}];
          If[Length[DeleteDuplicates[sols]] != df, fail["charRoots/2"]],
        True,
          Do[AppendTo[out, {Root[Function @@ {{RSolve`Private`z}, f /. x -> RSolve`Private`z}, k], m}], {k, df}]]],
    {pr, fl}];
  Sort[out, rootOrder[#1[[1]], #2[[1]]] &]];

(* the reference's order: Root objects of one polynomial by index (the real
   ones first), other numeric roots by real then imaginary part, symbolic
   roots canonically *)
rootOrder[a_, b_] := Module[{na = N[a], nb = N[b]},
  Which[
    Head[a] === Root && Head[b] === Root && a[[1]] === b[[1]], a[[2]] <= b[[2]],
    !NumericQ[na] || !NumericQ[nb], OrderedQ[{a, b}],
    Re[na] != Re[nb], Re[na] < Re[nb],
    True, Im[na] <= Im[nb]]];

(* the principal d-th root of c, in a closed form for numeric c *)
rootPrincipal[c_, d_] := Which[
  c === 1, 1,
  NumericQ[c] && FreeQ[c, Complex] && c > 0, c^(1/d),
  NumericQ[c], ComplexExpand[c^(1/d)],
  True, c^(1/d)];

tidyRoot[r_] := Module[{t = r},
  If[NumericQ[t], t = Expand[ComplexExpand[t]]];
  t];

(* ------------------------------------------------------ recurrence form *)

(* For one function h: {d, c (list c_0..c_d), f, eq0} with
   Sum c_k h[n + k] == f, or $Failed / "nonlinear" info. *)
linearForm[eq_, h_, n_] := Module[{e, occ, sh, m, M, y, ex, cs, f, lin},
  e = eq[[1]] - eq[[2]];
  occ = occurrences[e, {h}];
  sh = shiftOf[#[[1]], n] & /@ occ;
  If[MemberQ[sh, $Failed] || sh === {}, Return[$Failed, Module]];
  m = Min[sh]; M = Max[sh];
  e = e /. n -> n - m;
  ex = e /. h[a_] :> y[shiftOf[a, n]];
  If[!FreeQ[ex, h], Return[$Failed, Module]];
  cs = Table[Together[D[ex, y[k]]], {k, 0, M - m}];
  lin = And @@ (FreeQ[#, y] & /@ cs);
  If[!lin, Return[{"nonlinear", M - m, ex, y}, Module]];
  f = Together[-(ex /. y[_] -> 0)];
  If[cs[[-1]] === 0 || cs[[1]] === 0, Return[$Failed, Module]];
  {"linear", M - m, cs, f}];

(* ----------------------------------------------------- order one, linear *)

(* a(n+1) = p(n) a(n) + q(n): general solution with constant c *)
(* The product starts at j0 = 1, or past the last positive integer zero or
   pole of p (n a[n] == (n - 2) a[n - 1] + 2: p = (n - 1)/(n + 1), j0 = 2), and
   the sum at j0 - 1, as the reference's normalisation does. *)
firstOrder[p_, q_, n_, c_] := Module[{j, k, P, S, Pn, j0},
  j0 = Max[1, startIndex[Together[p], n]];
  P = Quiet[Product[p /. n -> j, {j, j0, n - 1}]];
  If[!FreeQ[P, Product], fail["firstOrder/1"]];
  P = rsTidy[P];
  If[q === 0, Return[P c, Module]];
  S = rsSum[(q /. n -> k)/(P /. n -> k + 1), k, j0 - 1, n - 1];
  rsTidy[Expand[P c] + rsTidy[P S]]];

(* Sum_{k=lo}^{hi} f, term by term (Sum is not split over a sum of terms
   with different closed forms), trigonometric terms through their
   exponentials, and the truncated exponential series
   Sum_{k=0}^{m-1} x^k/k! = E^x Gamma[m, x]/Gamma[m].  Terms with no closed
   form are kept as one inert sum. *)
rsSum[f0_, k_, lo_, hi_] := Module[{f, ts, out = 0, open = 0, trig, K1},
  trig = !FreeQ[f0, Sin | Cos | Sinh | Cosh | Tan | Cot];
  f = Expand[If[trig, trigToExp[f0], f0]];
  ts = terms[f];
  Do[Module[{r},
      r = Quiet[Sum[t, {k, lo, hi}]];
      If[!FreeQ[r, Sum], r = expSeriesSum[t, k, lo, hi]];
      If[!FreeQ[r, Sum] || r === $Failed, open = open + t, out = out + r]],
    {t, ts}];
  If[trig && FreeQ[f0, Complex], out = realForm[out, $n]];
  If[open === 0, Return[out, Module]];
  (* no closed form: an inert sum over the reference's dummy K[1], as the
     reference returns (verified through sumNormalise) *)
  K1 = dummyK[];
  If[K1 === $Failed, fail["rsSum/1"]];
  out + Inactive[Sum][Together[open /. k -> K1], {K1, lo, hi}]];

(* K[1] when the user has not given K a value; the inert sums are written
   Inactive[Sum] while the answer is built and verified, and activated at the
   end (an active Sum with a symbolic bound would re-run Sum's cascade at every
   evaluation) *)
dummyK[] := If[ValueQ[Global`K] || DownValues[Global`K] =!= {}, $Failed, Global`K[1]];

(* every inert Sum[g, {k, lo, n + s}] rewritten with the upper bound n - 1 and
   the boundary terms explicit, so that the sums in a residual cancel as
   symbols *)
sumNormalise[e_, n_] := e /. Inactive[Sum][g_, {k_, lo_, hi_}] /; IntegerQ[Expand[hi - n + 1]] :>
  With[{s = Expand[hi - n + 1]},
    Inactive[Sum][g, {k, lo, n - 1}] +
      Which[s > 0, Sum[g /. k -> n - 1 + i, {i, 1, s}],
            s < 0, -Sum[g /. k -> n + i, {i, s, -1}],
            True, 0]];

(* t = c x^k/(k + m)! (c, x free of k, m an integer): with
   E(N) = Sum_{j=0}^{N-1} x^j/j! = E^x Gamma[N, x]/Gamma[N],
   Sum_{k=lo}^{hi} t = c x^-m (E(hi + m + 1) - E(lo + m)), the second term a
   finite sum (lo + m is an integer). *)
expSeriesSum[t_, k_, lo_, hi_] := Module[{r, x, a, m, c, j},
  If[!IntegerQ[lo], Return[$Failed, Module]];
  r = hratio[t, k];
  x = Numerator[r]; a = Denominator[r];
  If[!FreeQ[x, k] || !PolynomialQ[a, k] || Exponent[a, k] != 1, Return[$Failed, Module]];
  x = x/Coefficient[a, k, 1]; a = Expand[a/Coefficient[a, k, 1]];
  m = Coefficient[a, k, 0] - 1;
  If[!IntegerQ[m] || lo + m < 0, Return[$Failed, Module]];
  c = Together[intPow[gammaReduce[t Gamma[k + m + 1]/x^k], k]];
  If[!FreeQ[c, k], Return[$Failed, Module]];
  c x^(-m) (E^x Gamma[hi + m + 1, x]/Gamma[hi + m + 1] - Sum[x^j/j!, {j, 0, lo + m - 1}])];

rsTidy[e0_] := Module[{a, b, cands, e = intPow[e0, $n]},
  cands = {e, Quiet[Together[e]], Quiet[Expand[e]]};
  (* Simplify is no help on Root objects and costs seconds there: their
     coefficients are reduced by RootReduce when the constants are fitted *)
  If[FreeQ[e, Root], AppendTo[cands, Quiet[TimeConstrained[Simplify[e], 5, e]]]];
  First[SortBy[Select[cands, FreeQ[#, $Aborted] &], LeafCount]]];

(* ------------------------------------------------ constant coefficients *)

(* basis of the homogeneous solutions: list of functions of n *)
constBasis[cs_, n_] := Module[{x, chi, rs, d = Length[cs] - 1},
  chi = Sum[cs[[k + 1]] x^k, {k, 0, d}];
  If[d == 2 && zeroQ[cs[[1]] + cs[[3]]] && zeroQ[cs[[2]] + cs[[3]]],
    Return[{Fibonacci[n], LucasL[n]}, Module]];
  rs = charRoots[chi, x];
  If[rs === $Failed || Total[Last /@ rs] != d, fail["constBasis/1"]];
  Flatten[Table[n^j If[r[[1]] === 1, 1, r[[1]]^n], {r, rs}, {j, 0, r[[2]] - 1}]]];

(* f as {{b, P(n)}, ...} with f == Sum P(n) b^n, or $Failed *)
expPolyGroups[f0_, n_] := Module[{f, ts, gs = {}, b, p, pos},
  f = Expand[trigToExp[f0]];
  ts = terms[f];
  Do[Module[{fs = factors[t], bb = 1, pp = 1},
      Do[Which[
          FreeQ[g, n], pp = pp g,
          PolynomialQ[g, n], pp = pp g,
          Head[g] === Power && FreeQ[g[[1]], n] && PolynomialQ[g[[2]], n] && Exponent[g[[2]], n] == 1,
            bb = bb g[[1]]^Coefficient[g[[2]], n, 1];
            pp = pp g[[1]]^Coefficient[g[[2]], n, 0],
          True, fail["expPolyGroups/1"]],
        {g, fs}];
      bb = Together[bb];
      pos = Position[gs[[All, 1]], s_ /; zeroQ[s - bb], {1}, Heads -> False];
      If[pos === {}, AppendTo[gs, {bb, pp}],
        gs[[pos[[1, 1]], 2]] = gs[[pos[[1, 1]], 2]] + pp]],
    {t, ts}];
  gs];

(* multiplicity of b as a root of chi *)
rootMult[chi_, x_, b_] := Module[{m = 0, g = chi},
  While[Exponent[g, x] > 0 && zeroQ[g /. x -> b], m++; g = D[g, x]];
  m];

(* a particular solution of Sum c_k y(n+k) == f by undetermined coefficients *)
constParticular[cs_, f_, n_] := Module[{gs, x, chi, d = Length[cs] - 1, sol = 0},
  If[f === 0, Return[0, Module]];
  gs = Catch[expPolyGroups[f, n], rsTag];
  If[gs === $Failed, Return[convolutionParticular[cs, f, n], Module]];
  chi = Sum[cs[[k + 1]] x^k, {k, 0, d}];
  Do[Module[{b = g[[1]], P = Expand[g[[2]]], m, pd, u, Q, eqn, s, co},
      If[!PolynomialQ[P, n], fail["constParticular/1"]];
      pd = Exponent[P, n];
      If[P === 0, pd = 0];
      m = rootMult[chi, x, b];
      Q = Sum[u[i] n^(i + m), {i, 0, pd}];
      eqn = Expand[Sum[cs[[k + 1]] b^k (Q /. n -> n + k), {k, 0, d}] - P];
      co = CoefficientList[eqn, n];
      s = Quiet[Solve[Thread[co == 0], Table[u[i], {i, 0, pd}]]];
      If[!ListQ[s] || s === {}, fail["constParticular/2"]];
      sol = sol + ((Q /. First[s]) /. u[_] -> 0) If[b === 1, 1, b^n]],
    {g, gs}];
  If[!FreeQ[f, Sin | Cos | Sinh | Cosh] && FreeQ[f, Complex], sol = realForm[sol, n]];
  sol];

(* any other right side: y_p(n) = Sum_{k=0}^{n-1} g(n - 1 - k) f(k), g the
   solution with g(0) = ... = g(d - 2) = 0, g(d - 1) = 1 (cs monic); only a
   closed form is accepted (an inert sum depending on n would not verify) *)
convolutionParticular[cs_, f_, n_] := Module[{d = Length[cs] - 1, basis, w, g, s, k, r},
  basis = constBasis[cs, n];
  g = Sum[w[i] basis[[i]], {i, d}];
  s = Quiet[Solve[Table[(g /. n -> j) == If[j == d - 1, 1, 0], {j, 0, d - 1}], Table[w[i], {i, d}]]];
  If[!ListQ[s] || s === {}, fail["convolution"]];
  g = rsTidy[g /. First[s]];
  r = Block[{$n = n}, rsSum[(g /. n -> n - 1 - k) (f /. n -> k), k, 0, n - 1]];
  If[!FreeQ[r, Inactive], fail["convolution"]];
  rsTidy[r]];

(* a real form of a particular solution of a real trigonometric right side,
   only when it is complex: (-1)^n stays (-1)^n, not Cos[n Pi] *)
realForm[e_, n_] := Module[{r},
  If[FreeQ[intPow[e, n], Complex], Return[e, Module]];
  r = Quiet[ExpToTrig[ComplexExpand[intPow[e, n]]]];
  rsTidy[r]];

(* ------------------------------------------------- polynomial coefficients *)

(* homogeneous basis from Hyper (and reduction of order at order 2) *)
hyperBasis[ps_, n_] := Module[{d = Length[ps] - 1, ys, y1, r, rho, z, j, k, zz, b, j0},
  ys = Sum`HyperSolutions[ps, n];
  If[!ListQ[ys], fail["hyperBasis/1"]];
  ys = rsTidy /@ ys;
  If[Length[ys] >= d, Return[Take[ys, d], Module]];
  If[d != 2 || Length[ys] != 1, fail["hyperBasis/2"]];
  y1 = ys[[1]];
  (* a = y1 b, z = Delta b: z(n+1) = rho(n) z(n) *)
  r = hratio[y1, n];
  If[!FreeQ[r, Gamma | Pochhammer | Factorial | Power[_, n]], fail["hyperBasis/3"]];
  rho = Together[-(ps[[3]] r (r /. n -> n + 1) + ps[[2]] r)/(ps[[3]] r (r /. n -> n + 1))];
  j0 = startIndex[rho, n];
  z = Quiet[Product[rho /. n -> j, {j, j0, n - 1}]];
  If[!FreeQ[z, Product], fail["hyperBasis/4"]];
  b = rsSum[z /. n -> k, k, j0, n - 1];
  {y1, rsTidy[y1 b]}];

(* least nonnegative integer past the integer roots of num and den of rho *)
startIndex[rho_, n_] := Module[{rs, nd = Numerator[rho] Denominator[rho]},
  rs = Quiet[n /. Solve[nd == 0, n]];
  rs = If[ListQ[rs], Select[rs, IntegerQ], {}];
  If[rs === {}, 0, Max[0, Max[rs] + 1]]];

(* particular solution for a hypergeometric right side h by annihilation *)
hyperParticular[ps_, f_, n_] := Module[{rh, d = Length[ps] - 1, ext, den, ys, Lf, k, pick},
  rh = hratio[f, n];
  If[!FreeQ[rh, Gamma | Pochhammer | Factorial | Power[_, n]], fail["hyperParticular/1"]];
  (* L y(n+1) - rh L y(n) = 0 *)
  ext = Together[Join[{0}, ps] - rh Join[ps, {0}]];
  den = PolynomialLCM @@ (Denominator /@ ext);
  ext = Expand[Together[# den]] & /@ ext;
  If[Length[ext] > 5, fail["hyperParticular/2"]];
  ys = Sum`HyperSolutions[ext, n];
  If[!ListQ[ys], fail["hyperParticular/3"]];
  Catch[
    Do[Module[{Ly, lam},
        Ly = Sum[ps[[k + 1]] (y /. n -> n + k), {k, 0, d}];
        lam = Together[intPow[gammaReduce[intPow[Ly/f, n]], n]];
        If[FreeQ[lam, n] && !zeroQ[lam], Throw[rsTidy[y/lam], hpTag]]],
      {y, ys}];
    fail["hyperParticular/4"], hpTag]];

(* -------------------------------------------------- single equation solve *)

(* general solution of one recurrence in h: {expr, constants} *)
solveSingle[eq_, h_, n_, cname_] := Module[{lf, d, cs, f, sol, consts, p, q, basis, part, ps, den},
  lf = linearForm[eq, h, n];
  If[lf === $Failed, fail["solveSingle/1"]];
  If[lf[[1]] === "nonlinear", Return[solveNonlinear[lf, n, cname], Module]];
  {d, cs, f} = Rest[lf];
  consts = Table[cname[i], {i, d}];
  If[d == 1,
    p = Together[-cs[[1]]/cs[[2]]]; q = Together[f/cs[[2]]];
    Return[{firstOrder[p, q, n, cname[1]], consts}, Module]];
  If[And @@ (FreeQ[Together[#/cs[[-1]]], n] & /@ cs),
    f = Together[f/cs[[-1]]];
    cs = Together[#/cs[[-1]]] & /@ cs;
    basis = constBasis[cs, n];
    part = constParticular[cs, f, n];
    Return[{part + basis . consts, consts}, Module]];
  (* two terms a(n + d) = p(n) a(n), p rational: Gamma functions of (n + a)/d *)
  If[f === 0 && And @@ (# === 0 & /@ cs[[2 ;; d]]),
    basis = twoTermBasis[Together[-cs[[1]]/cs[[d + 1]]], n, d];
    Return[{basis . consts, consts}, Module]];
  (* polynomial coefficients *)
  den = PolynomialLCM @@ (Denominator /@ Together[Append[cs, f]]);
  ps = Expand[Together[# den]] & /@ cs;
  f = Together[f den];
  If[!And @@ (PolynomialQ[#, n] & /@ ps), fail["solveSingle/2"]];
  basis = hyperBasis[ps, n];
  part = If[f === 0, 0, hyperParticular[ps, f, n]];
  {part + basis . consts, consts}];

(* a(n + d) = p(n) a(n): with p = c Prod (n + al)^e / Prod (n + be)^e,
   y(n) = (c d^(deg num - deg den))^(n/d) Prod Gamma((n + al)/d)^e /
   Prod Gamma((n + be)/d)^e, normalised by y(0) when that is finite and
   nonzero, times w^n for the d-th roots of unity w (the reference's
   C[1] y + C[2] (-1)^n y at d = 2). *)
twoTermBasis[p_, n_, d_] := Module[{fl, c = 1, g = 1, dg = 0, y, y0, ws, x},
  Do[Module[{num = pr[[1]], ex = pr[[2]], s = pr[[3]], u, v},
      If[FreeQ[num, n], c = c num^(s ex),
        If[Exponent[num, n] != 1, fail["twoTerm"]];
        u = Coefficient[num, n, 1]; v = Coefficient[num, n, 0];
        c = c u^(s ex); dg = dg + s ex;
        g = g Gamma[(n + v/u)/d]^(s ex)]],
    {pr, Join[Append[#, 1] & /@ FactorList[Numerator[p]], Append[#, -1] & /@ FactorList[Denominator[p]]]}];
  y = (c d^dg)^(n/d) g;
  y0 = Quiet[y /. n -> 0];
  If[NumericQ[y0] && FreeQ[y0, ComplexInfinity | Indeterminate | DirectedInfinity] && y0 =!= 0, y = y/y0];
  ws = charRoots[x^d - 1, x];
  Table[If[w[[1]] === 1, y, w[[1]]^n y], {w, ws}]];

(* ------------------------------------------------------------ nonlinear *)

solveNonlinear[lf_, n_, cname_] := Module[{d = lf[[2]], ex = lf[[3]], y = lf[[4]], s, F, c, k, al, be, ga, de, num, dnm, A, sol},
  If[d != 1, fail["solveNonlinear/1"]];
  s = Quiet[Solve[ex == 0, y[1]]];
  If[!ListQ[s] || Length[s] != 1, fail["solveNonlinear/2"]];
  F = Together[y[1] /. s[[1]]];
  If[!FreeQ[F, n], fail["solveNonlinear/3"]];
  (* c y^k *)
  If[MatchQ[F, (cc_.) y[0]^(kk_) /; FreeQ[{cc, kk}, y] && kk =!= 1],
    {c, k} = F /. (cc_.) y[0]^(kk_) :> {cc, kk};
    Return[{c^(1/(1 - k)) Exp[k^n cname[1]], {cname[1]}}, Module]];
  (* Chebyshev maps T_k(a): a = Cos[k^n C] *)
  Do[If[Expand[F - ChebyshevT[kk, y[0]]] === 0,
      Return[{Cos[kk^n cname[1]], {cname[1]}}, Module]], {kk, 2, 6}];
  (* Mobius *)
  num = Numerator[F]; dnm = Denominator[F];
  If[PolynomialQ[num, y[0]] && PolynomialQ[dnm, y[0]] && Exponent[num, y[0]] <= 1 && Exponent[dnm, y[0]] == 1,
    al = Coefficient[num, y[0], 1]; be = Coefficient[num, y[0], 0];
    ga = Coefficient[dnm, y[0], 1]; de = Coefficient[dnm, y[0], 0];
    If[be === 0 && al =!= 0,
      (* b = 1/a: b(n+1) = ga/al + (de/al) b(n) *)
      sol = firstOrder[de/al, ga/al, n, cname[1]];
      Return[{rsTidy[1/sol], {cname[1]}}, Module]];
    (* a = u(n+1)/(ga u(n)) - de/ga, u'' - (al + de) u' + (al de - be ga) u = 0 *)
    With[{basis = constBasis[{al de - be ga, -(al + de), 1}, n]},
      With[{u = basis[[1]] + cname[1] basis[[2]]},
        Return[{rsTidy[(u /. n -> n + 1)/(ga u) - de/ga], {cname[1]}}, Module]]]];
  fail["solveNonlinear/4"]];

(* --------------------------------------------------------------- systems *)

solveSystem[recs_, hs_, n_, cname_] := Module[{es, occ, sh, m, ex, y, x, Mx, chi, rs, basis, nb, u, ans, eqs, s,
    free, ords, ivs, cs, part, rhs, lin, K, sols, cnt},
  If[Length[recs] != Length[hs], fail["solveSystem/1"]];
  es = (#[[1]] - #[[2]]) & /@ recs;
  occ = occurrences[es, hs];
  sh = shiftOf[#[[1]], n] & /@ occ;
  If[MemberQ[sh, $Failed], fail["solveSystem/2"]];
  m = Min[sh];
  es = es /. n -> n - m;
  ex = es /. (h_)[a_] /; MemberQ[hs, h] :> y[h, shiftOf[a, n]];
  If[!FreeQ[ex, Alternatives @@ hs] && !FreeQ[ex /. y[__] -> 0, Alternatives @@ hs], fail["solveSystem/3"]];
  (* linear with constant coefficients *)
  lin = Cases[ex, y[__], Infinity] // DeleteDuplicates;
  Do[If[!FreeQ[D[e, v], y] || !FreeQ[D[e, v], n], fail["solveSystem/4"]], {e, ex}, {v, lin}];
  ords = Table[Max[Append[Cases[lin, y[h, k_] :> k], 0]], {h, hs}];
  Mx = Table[Sum[Coefficient[e, y[h, k]] x^k, {k, 0, Max[ords]}], {e, ex}, {h, hs}];
  chi = Expand[Det[Mx]];
  rs = charRoots[chi, x];
  If[rs === $Failed, fail["solveSystem/5"]];
  basis = Flatten[Table[n^j If[r[[1]] === 1, 1, r[[1]]^n], {r, rs}, {j, 0, r[[2]] - 1}]];
  nb = Length[basis];
  rhs = -(ex /. y[__] -> 0);
  (* particular solution: exp-poly right sides per component *)
  part = sysParticular[ex, hs, y, rhs, chi, x, n];
  ans = Table[Sum[u[h, j] basis[[j]], {j, nb}], {h, hs}] + part;
  (* impose the equations at enough points *)
  (* nb consecutive points determine the coefficient of every basis
     function (the Casoratian of the basis is nonzero) *)
  K = nb + Max[ords];
  eqs = Flatten[Table[(ex /. n -> t) /. y[h_, k_] :> (ans[[First[First[Position[hs, h]]]]] /. n -> t + k), {t, 0, K}]];
  eqs = Together /@ eqs;
  free = Flatten[Table[u[h, j], {h, hs}, {j, nb}]];
  s = Quiet[Solve[Thread[eqs == 0], free]];
  If[!ListQ[s] || s === {}, fail["solveSystem/6"]];
  ans = ans /. First[s];
  free = Select[free, !FreeQ[ans, #] &];
  (* constants: the initial values x_i(0 .. ord_i - 1) *)
  ivs = Flatten[Table[{h, k}, {h, Transpose[{hs, Range[Length[hs]]}]}, {k, 0, ords[[h[[2]]]] - 1}], 1];
  cs = Table[cname[i], {i, Length[ivs]}];
  If[Length[ivs] == Length[free],
    s = Quiet[Solve[Table[(ans[[ivs[[i, 1, 2]]]] /. n -> ivs[[i, 2]]) == cs[[i]], {i, Length[ivs]}], free]];
    If[ListQ[s] && Length[s] == 1, ans = ans /. First[s], ans = ans /. Thread[free -> Take[cs, Length[free]]]],
    cs = Table[cname[i], {i, Length[free]}];
    ans = ans /. Thread[free -> cs]];
  {collectTidy[#, cs] & /@ (ans /. n -> n + m), cs}];

(* an expression linear in the constants cs, tidied coefficient by coefficient *)
collectTidy[e_, cs_] := Module[{ex = Expand[e], rest},
  rest = ex /. Thread[cs -> 0];
  rsTidy[rest] + Sum[rsTidy[Coefficient[ex, c]] c, {c, cs}]];

sysParticular[ex_, hs_, y_, rhs_, chi_, x_, n_] := Module[{gs, all = {}, part, w, eqs, s, vars = {}, cnt = 0},
  If[And @@ (# === 0 & /@ rhs), Return[Table[0, {Length[hs]}], Module]];
  gs = Join @@ (expPolyGroups[#, n] & /@ Select[rhs, # =!= 0 &]);
  gs = DeleteDuplicates[gs[[All, 1]], zeroQ[#1 - #2] &];
  part = Table[0, {Length[hs]}];
  Do[Module[{m = rootMult[chi, x, b], pd},
      pd = Max[0, Max[Exponent[#, n] & /@ (Expand[trigToExp[rhs]] /. Power[_, _. n + _.] -> 1)]] + m;
      Do[Module[{poly = 0},
          Do[cnt++; AppendTo[vars, w[cnt]]; poly = poly + w[cnt] n^i, {i, 0, pd}];
          part[[ih]] = part[[ih]] + poly If[b === 1, 1, b^n]],
        {ih, Length[hs]}]],
    {b, gs}];
  eqs = Flatten[Table[(ex /. n -> t) /. y[h_, k_] :> (part[[First[First[Position[hs, h]]]]] /. n -> t + k), {t, 0, 2 Length[vars] + 4}]];
  s = Quiet[Solve[Thread[Together /@ eqs == 0], vars]];
  If[!ListQ[s] || s === {}, fail["sysParticular/1"]];
  (part /. First[s]) /. w[_] -> 0];

(* ---------------------------------------------------------- verification *)

verify[recs_, ics_, hs_, sols_, n_] := Module[{rules, res, v},
  rules = Table[hs[[i]] -> (Function @@ {{n}, sols[[i]]}), {i, Length[hs]}];
  Do[res = (e[[1]] - e[[2]]) /. rules;
    If[!zeroQ[res], Return[False, Module]];
    (* and at the first integers, where every term is finite: an identity
       for symbolic n can fail at a small n where the formula's product or
       sum starts (reduction of order through a zero of y1) *)
    Do[v = Quiet[Activate[res /. n -> t]];
      If[FreeQ[v, ComplexInfinity | Indeterminate | DirectedInfinity | Gamma[_Integer?NonPositive]] &&
         !zeroQ[v], Return[False, Module]],
      {t, 0, 5}],
    {e, recs}];
  Do[res = Activate[(e[[1]] - e[[2]]) /. rules];
    If[!zeroQ[res], Return[False, Module]], {e, ics}];
  True];

(* ------------------------------------------------------------- the entry *)

RSolve`Main[eqns_, funcs_, n_Symbol, opts_List, valueQ_] :=
  Block[{$n = n, $cname = GeneratedParameters /. opts /. GeneratedParameters -> C},
    Catch[mainImpl[eqns, funcs, n, opts, valueQ], rsTag]];

mainImpl[eqns_, funcs_, n_, opts_, valueQ_] := Module[{eqs, fl, hs, forms, recs, ics, cname, gen, sols, consts, cs, s, res, single},
  cname = GeneratedParameters /. opts /. GeneratedParameters -> C;
  fl = Flatten[{funcs}];
  hs = Table[Which[Head[f] === Symbol, f, MatchQ[f, _Symbol[n]], Head[f], True, fail["mainImpl/1"]], {f, fl}];
  forms = Table[If[Head[f] === Symbol, "pure", "value"], {f, fl}];
  eqs = flattenEqns[eqns];
  If[eqs === $Failed, fail["mainImpl/2"]];
  If[eqs === $False, Return[If[valueQ, $Failed, {}], Module]];
  recs = {}; ics = {};
  Do[Module[{occ = occurrences[e, hs]},
      Which[
        occ === {}, If[!TrueQ[Simplify[e]], fail["mainImpl/3"]],
        And @@ (FreeQ[#[[1]], n] & /@ occ), AppendTo[ics, e],
        True, AppendTo[recs, e]]],
    {e, eqs}];
  If[recs === {}, fail["mainImpl/4"]];
  If[Length[hs] == 1,
    If[Length[recs] != 1, fail["mainImpl/5"]];
    {gen, consts} = solveSingle[recs[[1]], hs[[1]], n, cname];
    gen = {gen},
    {gen, consts} = solveSystem[recs, hs, n, cname]];
  (* initial conditions *)
  If[ics =!= {},
    Module[{ceqs},
      ceqs = Activate[(#[[1]] - #[[2]]) & /@ (ics /. Table[hs[[i]] -> (Function @@ {{n}, gen[[i]]}), {i, Length[hs]}])];
      s = Quiet[Solve[Thread[ceqs == 0], consts]];
      If[!ListQ[s], fail["mainImpl/6"]];
      If[s === {}, Throw[If[valueQ, $Failed, {}], rsTag]];
      (* a logarithm's branch family (E^(k^n C) through a[0] == v): the
         principal branch, the integer parameter Solve introduced set to 0 *)
      s = s /. ConditionalExpression[v_, _] :> (v /. cname[_] -> 0);
      (* an algebraic constant (Root coefficients of the Perrin sequence) as
         one Root object, the reference's form *)
      s = s /. Rule[c_, v_] /; NumericQ[v] && !FreeQ[v, Root] :> Rule[c, RootReduce[v]];
      gen = rsTidy /@ (gen /. First[s]);
      gen = renumber[gen, cname]]];
  If[!verify[recs, ics, hs, gen, n], fail["mainImpl/7"]];
  gen = Activate[gen];
  res = Table[If[forms[[i]] === "pure", Function @@ {{n}, gen[[i]]}, gen[[i]]], {i, Length[hs]}];
  If[valueQ,
    If[ListQ[funcs], res, res[[1]]],
    {Table[If[forms[[i]] === "pure", hs[[i]], hs[[i]][n]] -> res[[i]], {i, Length[hs]}]}]];

(* the constants left after initial conditions, renumbered from 1 *)
renumber[gen_, cname_] := Module[{left},
  left = Union[Cases[gen, cname[_Integer], Infinity]];
  gen /. Thread[left -> Table[cname[i], {i, Length[left]}]]];

End[];
$ContextPath = RSolve`savedContextPath;
